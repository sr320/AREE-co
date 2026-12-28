#!/usr/bin/env python3
"""Ask which Mytilus species a library's reads fit best, on one scale shared with known libraries.

The first reads of mate 1 are cut to one length, then mapped to (1) mitochondrial genomes of several species and
(2) the RefSeq transcripts of M. galloprovincialis and of M. edulis. For each read the best alignment score per
species is compared; equal scores are counted as ties. The nuclear share only means something next to libraries of
known species, so include them. It is not an ancestry estimate: tissue and expression also move it.

usage: check_mytilus_species.py --mito mito.fa --mgal rna.fna.gz --medu rna.fna.gz --output out.tsv NAME=READS_1.fq.gz ...
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

SPECIES = ("galloprovincialis", "edulis", "trossulus", "coruscus")


def best_scores(sam_lines, species_of=None) -> dict[str, dict[str, tuple[int, int, int]]]:
    """Best (score, mismatches, aligned bases) per read and species (or per read, under the key "")."""
    best: dict[str, dict[str, tuple[int, int, int]]] = {}
    for line in sam_lines:
        if line.startswith("@"):
            continue
        fields = line.rstrip("\n").split("\t")
        if int(fields[1]) & (4 | 2048):
            continue
        tags = {tag[:2]: tag[5:] for tag in fields[11:]}
        aligned = sum(int(n) for n in re.findall(r"(\d+)[M=X]", fields[5]))
        hit = (int(tags["AS"]), int(tags["NM"]), aligned)
        key = species_of[fields[2]] if species_of else ""
        hits = best.setdefault(fields[0], {})
        if key not in hits or hit[0] > hits[key][0]:
            hits[key] = hit
    return best


def mito_summary(best) -> dict[str, object]:
    """Share of mitochondrial reads fitting one species strictly best, and share tied."""
    counts: Counter[str] = Counter()
    for hits in best.values():
        top = max(hit[0] for hit in hits.values())
        winners = [name for name, hit in hits.items() if hit[0] == top]
        counts[winners[0] if len(winners) == 1 else "tied"] += 1
    total = sum(counts.values())
    row: dict[str, object] = {"mito_reads": total}
    for name in (*SPECIES, "tied"):
        row[f"mito_{name}"] = f"{counts[name] / total:.4f}" if total else ""
    return row


def nuclear_summary(mgal, medu, min_aligned: int = 80) -> dict[str, object]:
    """Compare reads aligned over at least ``min_aligned`` bases in both species."""
    pairs = [(mgal[r][""], medu[r][""]) for r in mgal.keys() & medu.keys()]
    pairs = [(g, e) for g, e in pairs if g[2] >= min_aligned and e[2] >= min_aligned]
    closer_g = sum(g[0] > e[0] for g, e in pairs)
    closer_e = sum(g[0] < e[0] for g, e in pairs)
    decided = closer_g + closer_e

    def identity(side: int) -> str:
        bases = sum(pair[side][2] for pair in pairs)
        return f"{100 * (1 - sum(pair[side][1] for pair in pairs) / bases):.2f}" if bases else ""

    return {
        "nuclear_reads_in_both": len(pairs),
        "nuclear_reads_decided": decided,
        "nuclear_mgal_share_of_decided": f"{closer_g / decided:.4f}" if decided else "",
        "identity_mgal": identity(0),
        "identity_medu": identity(1),
    }


def write_trimmed(source: Path, target: Path, reads: int, length: int) -> None:
    with gzip.open(source, "rt") as handle, target.open("w") as out:
        try:
            for number in range(reads):
                record = [handle.readline().rstrip("\n") for _ in range(4)]
                if not record[3]:
                    break
                out.write(f"@r{number}\n{record[1][:length]}\n+\n{record[3][:length]}\n")
        except EOFError:
            print(f"{source}: file ends early; using the reads before that", file=sys.stderr)


def run_minimap2(reference: Path, reads: Path, threads: int, *options: str) -> list[str]:
    command = ["minimap2", "-t", str(threads), "-ax", "sr", *options, str(reference), str(reads)]
    result = subprocess.run(command, check=True, text=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    return result.stdout.splitlines()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mito", type=Path, required=True)
    parser.add_argument("--mgal", type=Path, required=True)
    parser.add_argument("--medu", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reads", type=int, default=200_000)
    parser.add_argument("--length", type=int, default=100)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("libraries", nargs="+", metavar="NAME=READS_1.fq.gz")
    args = parser.parse_args()
    with args.mito.open() as handle:
        species_of = {line[1:].split()[0]: line.split()[2] for line in handle if line.startswith(">")}
    rows = []
    for library in args.libraries:
        name, _, path = library.partition("=")
        with tempfile.TemporaryDirectory() as folder:
            reads = Path(folder) / "reads.fq"
            write_trimmed(Path(path), reads, args.reads, args.length)
            mito = best_scores(
                run_minimap2(args.mito, reads, args.threads, "--secondary=yes", "-N", "50"), species_of
            )
            mgal, medu = (best_scores(run_minimap2(ref, reads, args.threads)) for ref in (args.mgal, args.medu))
        rows.append({"library": name, **mito_summary(mito), **nuclear_summary(mgal, medu)})
        print(rows[-1], file=sys.stderr, flush=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
