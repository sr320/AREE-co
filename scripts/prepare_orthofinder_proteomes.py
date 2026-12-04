"""Stage longest-isoform RefSeq proteomes, one FASTA per catalog species, for OrthoFinder.

For every assembly in ``config/references.yaml`` (or the ``--species`` codes given), the
script fetches ``protein.faa`` and ``feature_table.txt`` with checksum verification, keeps
the longest protein per NCBI GeneID (ties broken by lowest protein accession), and writes
``<output-dir>/<species_code>.fa`` with the bare GeneID as each header, so OrthoFinder
species names are catalog species codes and its gene names are GeneIDs. A manifest of
input checksums and output counts is written next to the FASTA files.
"""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path

from aree.raw.reference import download_artifact, list_references


def read_protein_lengths(feature_table: Path):
    """Map protein accession -> (GeneID, length) from CDS rows of a RefSeq feature table."""
    proteins = {}
    with gzip.open(feature_table, "rt", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        col = {name.lstrip("# "): i for i, name in enumerate(header)}
        for row in reader:
            if row[col["feature"]] != "CDS":
                continue
            accession = row[col["product_accession"]]
            gene_id = row[col["GeneID"]]
            if not accession or not gene_id:
                continue
            proteins[accession] = gene_id
    return proteins


def read_fasta(path: Path):
    name, chunks = None, []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            elif line:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def longest_isoforms(protein_faa: Path, feature_table: Path):
    gene_of = read_protein_lengths(feature_table)
    best = {}
    unassigned = 0
    for accession, seq in read_fasta(protein_faa):
        gene_id = gene_of.get(accession)
        if gene_id is None:
            unassigned += 1
            continue
        current = best.get(gene_id)
        if current is None or len(seq) > len(current[1]) or (len(seq) == len(current[1]) and accession < current[0]):
            best[gene_id] = (accession, seq)
    return best, unassigned


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--download-dir", type=Path, required=True, help="Where verified RefSeq files are cached")
    parser.add_argument("--species", nargs="*", help="Catalog species codes (default: all)")
    parser.add_argument("--mirror-dir", type=Path, action="append", default=[], help="Local directories holding RefSeq files")
    args = parser.parse_args()

    refs = [r for r in list_references() if not args.species or r["species_code"] in args.species]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    manifest = []
    for ref in refs:
        code = ref["species_code"]
        staged = {}
        for key in ("protein_faa", "feature_table_txt"):
            artifact = ref["files"][key]
            destination = args.download_dir / artifact["filename"]
            mirror = next((m for m in args.mirror_dir if (m / artifact["filename"]).exists()), None)
            staged[key] = download_artifact(artifact, destination, mirror_dir=mirror)
        best, unassigned = longest_isoforms(staged["protein_faa"], staged["feature_table_txt"])
        out_path = args.output_dir / "{}.fa".format(code)
        with out_path.open("w", encoding="utf-8") as out:
            for gene_id in sorted(best, key=int):
                seq = best[gene_id][1]
                out.write(">{}\n".format(gene_id))
                for i in range(0, len(seq), 60):
                    out.write(seq[i:i + 60] + "\n")
        manifest.append({
            "species_code": code,
            "species": ref["species"],
            "accession": ref["accession"],
            "annotation_release": ref["annotation_release"],
            "protein_faa_md5": ref["files"]["protein_faa"].get("md5", ""),
            "feature_table_md5": ref["files"]["feature_table_txt"].get("md5", ""),
            "genes": len(best),
            "proteins_without_geneid": unassigned,
            "fasta_md5": hashlib.md5(out_path.read_bytes()).hexdigest(),
        })
        print("{}: {} genes ({} proteins without GeneID)".format(code, len(best), unassigned))

    with (args.output_dir / "proteome_manifest.tsv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(manifest[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)


if __name__ == "__main__":
    main()
