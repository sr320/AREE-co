"""Pair Pisaster ochraceus and Pycnopodia helianthoides genes by DIAMOND reciprocal best hits.

The two sea stars are sister species, so a direct gene pairing keeps far more genes
than routing both through Magallana gigas orthologs. The inputs are the longest-protein
FASTA files written by scripts/prepare_poch_augustus_reference.py and
scripts/prepare_phel_augustus_reference.py. A pair is kept when each protein is the
other's best hit by bitscore (ties broken by e-value, then identifier) and the hit passes
the e-value and query-coverage thresholds.
"""

import argparse
import hashlib
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

COLUMNS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"]
DEFAULT_POCH = Path("data/reference/GCA_010994315.2/proteins_longest.fa")
DEFAULT_PHEL = Path("data/reference/GCA_032158295.1/proteins_longest.fa")
DEFAULT_OUTPUT = Path("data/mappings/orthologs/poch_phel_rbh_diamond.tsv")


def md5(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def run_diamond(diamond, query, target, workdir, threads):
    db = workdir / (target.stem + "_" + hashlib.md5(str(target).encode()).hexdigest()[:8])
    subprocess.run([diamond, "makedb", "--in", str(target), "-d", str(db), "--quiet"], check=True)
    out = workdir / "hits.tsv"
    subprocess.run([
        diamond, "blastp", "-q", str(query), "-d", str(db), "-o", str(out),
        "--sensitive", "--evalue", "1e-5", "--max-target-seqs", "5", "--threads", str(threads),
        "--quiet", "--outfmt", "6", *COLUMNS,
    ], check=True)
    return pd.read_csv(out, sep="\t", names=COLUMNS)


def best_hits(hits, max_evalue, min_query_coverage):
    hits = hits.copy()
    hits["query_coverage"] = hits.length / hits.qlen
    hits = hits[(hits.evalue <= max_evalue) & (hits.query_coverage >= min_query_coverage)]
    hits = hits.sort_values(["qseqid", "bitscore", "evalue", "sseqid"],
                            ascending=[True, False, True, True])
    return hits.drop_duplicates("qseqid")


def reciprocal_best_hits(forward, reverse, max_evalue=1e-10, min_query_coverage=0.5):
    """Return POCH-PHEL pairs that are each other's best hit."""
    fwd = best_hits(forward, max_evalue, min_query_coverage)
    rev = best_hits(reverse, max_evalue, min_query_coverage)
    merged = fwd.merge(rev[["qseqid", "sseqid", "bitscore"]], left_on=["qseqid", "sseqid"],
                       right_on=["sseqid", "qseqid"], suffixes=("", "_reverse"))
    pairs = pd.DataFrame({
        "poch_gene": merged.qseqid,
        "phel_gene": merged.sseqid,
        "percent_identity": merged.pident.round(2),
        "alignment_length": merged.length,
        "poch_protein_length": merged.qlen,
        "phel_protein_length": merged.slen,
        "evalue": merged.evalue,
        "bitscore_poch_query": merged.bitscore,
        "bitscore_phel_query": merged.bitscore_reverse,
    })
    if pairs.poch_gene.duplicated().any() or pairs.phel_gene.duplicated().any():
        raise ValueError("reciprocal best hits are not one-to-one")
    return pairs.sort_values("poch_gene").reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--poch", type=Path, default=DEFAULT_POCH)
    parser.add_argument("--phel", type=Path, default=DEFAULT_PHEL)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--diamond", default="diamond")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--max-evalue", type=float, default=1e-10)
    parser.add_argument("--min-query-coverage", type=float, default=0.5)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        workdir = Path(tmp)
        forward = run_diamond(args.diamond, args.poch, args.phel, workdir, args.threads)
        reverse = run_diamond(args.diamond, args.phel, args.poch, workdir, args.threads)
    pairs = reciprocal_best_hits(forward, reverse, args.max_evalue, args.min_query_coverage)
    version = subprocess.run([args.diamond, "version"], capture_output=True, text=True).stdout.strip()
    pairs["method"] = "{}_blastp_sensitive_rbh_evalue{:g}_qcov{:g}".format(
        version.replace(" ", "_"), args.max_evalue, args.min_query_coverage)
    pairs["poch_fasta_md5"] = md5(args.poch)
    pairs["phel_fasta_md5"] = md5(args.phel)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(args.output, sep="\t", index=False)
    print("{:,} reciprocal best-hit pairs; median identity {:.1f}%".format(
        len(pairs), pairs.percent_identity.median()))


if __name__ == "__main__":
    main()
