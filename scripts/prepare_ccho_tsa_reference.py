#!/usr/bin/env python3
"""Build the Choromytilus chorus reference: the authors' TSA contigs grouped by M. edulis homology.

C. chorus has no genome assembly. The authors of PRJNA743852 deposited a de novo transcriptome
shotgun assembly built from those 30 libraries (TSA GJJD01, 98,794 contigs; no CDS or gene
grouping). Reads map to it at about 65%, against under 2% to the M. edulis RefSeq transcripts, so
the contigs are the quantification reference.

Contigs are grouped into genes by homology: each contig is searched against the M. edulis RefSeq
proteome (GCF_963676685.1, RS_2025_02, catalog code medul) with DIAMOND blastx, and a contig whose
best hit has e-value <= 1e-5 is assigned that protein's NCBI GeneID. tximport then sums the
fragments of one gene. Contigs without a hit are left out of tx2gene and so out of the gene-level
counts. The M. edulis GeneIDs reach Magallana gigas through the v3 medul ortholog map.

The assignments are committed as data/mappings/ccho_gjjd01_to_medul_diamond_v1.tsv;
``--reuse-assignments`` rebuilds tx2gene from that table without rerunning DIAMOND.

Outputs in --reference-dir: transcripts.fa.gz (contigs renamed to their accession.version),
tx2gene.tsv, and the verified source files.
"""

import argparse
import csv
import gzip
import subprocess
from pathlib import Path

from aree.raw.reference import download_artifact


TSA = {
    "filename": "GJJD01.fasta.gz",
    "url": "https://ftp.ebi.ac.uk/pub/databases/ena/tsa/public/gjj/GJJD01.fasta.gz",
    "bytes": 26578261,
    "md5": "01606f1869d29ca8780b05801985eb6a",
    "sha256": "503aab2fcc5251d72846ad924fc0939f6cfe1c48a5127aad74b3994b3e520dc1",
}
MEDUL_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/963/676/685/GCF_963676685.1_xbMytEdul2.2/"
MEDUL = {
    "protein": {"filename": "GCF_963676685.1_xbMytEdul2.2_protein.faa.gz", "bytes": 13400523,
                "md5": "9264253c308fa6118379b32d927efb75"},
    "feature_table": {"filename": "GCF_963676685.1_xbMytEdul2.2_feature_table.txt.gz", "bytes": 4095233,
                      "md5": "d9f408a3db11154937af0f14173543e4"},
    "gff": {"filename": "GCF_963676685.1_xbMytEdul2.2_genomic.gff.gz", "bytes": 18935720,
            "md5": "2e4031cb2e926d7b0bf64fb558e3e1e7"},
}
EXPECTED_CONTIGS = 98794
MAX_EVALUE = 1e-5
ASSIGNMENTS = Path("data/mappings/ccho_gjjd01_to_medul_diamond_v1.tsv")
ASSIGNMENT_FIELDS = ["transcript_id", "gene_id", "medul_protein", "pident", "align_length_aa",
                     "contig_length_nt", "protein_length_aa", "evalue", "bitscore"]
DIAMOND_FIELDS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"]


def fetch_sources(reference_dir, mirror_dir=None):
    paths = {"tsa": download_artifact(TSA, reference_dir / TSA["filename"], mirror_dir)}
    for key, spec in MEDUL.items():
        artifact = dict(spec, url=MEDUL_BASE + spec["filename"])
        paths[key] = download_artifact(artifact, reference_dir / spec["filename"], mirror_dir)
    # Named genomic.gff.gz like the RefSeq references so the evidence script finds annotations.
    gff_link = reference_dir / "genomic.gff.gz"
    if not gff_link.exists():
        gff_link.symlink_to(paths["gff"].name)
    return paths


def write_transcripts(tsa_path, output_path):
    """Rename ENA headers (>ENA|GJJD01000001|GJJD01000001.1 TSA: ...) to the accession.version."""
    contigs = []
    with gzip.open(tsa_path, "rt") as source, gzip.open(output_path, "wt", compresslevel=6) as target:
        for line in source:
            if line.startswith(">"):
                accession = line[1:].split()[0].split("|")[2]
                contigs.append(accession)
                target.write(">{}\n".format(accession))
            else:
                target.write(line)
    if len(contigs) != EXPECTED_CONTIGS or len(set(contigs)) != len(contigs):
        raise ValueError("expected {} unique contigs, found {}".format(EXPECTED_CONTIGS, len(contigs)))
    return contigs


def protein_gene_ids(feature_table_path):
    mapping = {}
    with gzip.open(feature_table_path, "rt") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if row[0] == "CDS" and row[10] and row[15]:
                mapping[row[10]] = row[15]
    return mapping


def run_diamond(diamond, transcripts_path, protein_path, work_dir, threads):
    database = work_dir / "medul_protein"
    hits = work_dir / "gjjd01_vs_medul_blastx.tsv"
    subprocess.run([diamond, "makedb", "--in", str(protein_path), "-d", str(database), "--quiet"], check=True)
    subprocess.run([
        diamond, "blastx", "-q", str(transcripts_path), "-d", str(database), "--sensitive",
        "--evalue", str(MAX_EVALUE), "--max-target-seqs", "1", "--max-hsps", "1",
        "--threads", str(threads), "--quiet", "--outfmt", "6", *DIAMOND_FIELDS, "-o", str(hits),
    ], check=True)
    return hits


def assignments_from_hits(hits_path, gene_ids):
    """One assignment per contig: its best DIAMOND hit, if the protein has a GeneID."""
    assignments = {}
    with Path(hits_path).open() as handle:
        for row in csv.DictReader(handle, fieldnames=DIAMOND_FIELDS, delimiter="\t"):
            if row["qseqid"] in assignments or float(row["evalue"]) > MAX_EVALUE:
                continue
            gene = gene_ids.get(row["sseqid"])
            if gene is None:
                raise ValueError("M. edulis protein without a GeneID: {}".format(row["sseqid"]))
            assignments[row["qseqid"]] = {
                "transcript_id": row["qseqid"], "gene_id": "NCBI:GeneID:" + gene,
                "medul_protein": row["sseqid"], "pident": row["pident"], "align_length_aa": row["length"],
                "contig_length_nt": row["qlen"], "protein_length_aa": row["slen"],
                "evalue": row["evalue"], "bitscore": row["bitscore"],
            }
    return [assignments[key] for key in sorted(assignments)]


def write_table(rows, path, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def load_assignments(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference-dir", type=Path, default=Path("data/reference/GJJD01.1"))
    parser.add_argument("--assignments", type=Path, default=ASSIGNMENTS)
    parser.add_argument("--reuse-assignments", action="store_true",
                        help="build tx2gene from the committed assignment table instead of running DIAMOND")
    parser.add_argument("--diamond", default="diamond")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--mirror-dir", type=Path)
    args = parser.parse_args()
    args.reference_dir.mkdir(parents=True, exist_ok=True)
    paths = fetch_sources(args.reference_dir, args.mirror_dir)
    transcripts = args.reference_dir / "transcripts.fa.gz"
    contigs = write_transcripts(paths["tsa"], transcripts)
    if args.reuse_assignments:
        rows = load_assignments(args.assignments)
    else:
        hits = run_diamond(args.diamond, transcripts, paths["protein"], args.reference_dir, args.threads)
        rows = assignments_from_hits(hits, protein_gene_ids(paths["feature_table"]))
        write_table(rows, args.assignments, ASSIGNMENT_FIELDS)
    unknown = {row["transcript_id"] for row in rows} - set(contigs)
    if unknown:
        raise ValueError("assignments name contigs absent from the TSA, e.g. {}".format(sorted(unknown)[0]))
    write_table(rows, args.reference_dir / "tx2gene.tsv", ["transcript_id", "gene_id"])
    print("{} of {} contigs assigned to {} M. edulis genes".format(
        len(rows), len(contigs), len({row["gene_id"] for row in rows})))


if __name__ == "__main__":
    main()
