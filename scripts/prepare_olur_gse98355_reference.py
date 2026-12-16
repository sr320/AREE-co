#!/usr/bin/env python3
"""Build the Ostrea lurida reference: the authors' de novo contigs grouped by O. edulis homology.

O. lurida has genome assemblies in GenBank (v081, PO2457, xbOstLuri2) but no RefSeq or GenBank gene
annotation. Maynard et al. (2018, Mol Ecol 27:4225, doi:10.1111/mec.14863) assembled a de novo
transcriptome from the 36 PRJNA384801 libraries and deposited it only as a GEO supplementary file
(GSE98355_GEO_O.lurida_transcriptome.txt.gz, 51,574 contigs named oystercontig_<N>; no TSA record).
On 2 M read pairs of two libraries (SRR5486512, SRR5486538) Salmon 2.3.4 maps 73.5-73.6% of
fragments to these contigs, against 36.7-39.6% to the O. edulis RefSeq transcripts with a genome
decoy, so the contigs are the quantification reference (the route used for Choromytilus chorus in
scripts/prepare_ccho_tsa_reference.py).

Contigs are grouped into genes by homology: each contig is searched against the O. edulis RefSeq
proteome (GCF_947568905.1, RS_2023_05, catalog code oedul) with DIAMOND blastx, and a contig whose
best hit has e-value <= 1e-5 is assigned that protein's NCBI GeneID. tximport then sums the
fragments of one gene. Contigs without a hit are left out of tx2gene and so out of the gene-level
counts. The O. edulis GeneIDs reach Magallana gigas through the v9 oedul ortholog map.

The assignments are committed as data/mappings/olur_gse98355_to_oedul_diamond_v1.tsv;
``--reuse-assignments`` rebuilds tx2gene from that table without rerunning DIAMOND.

Outputs in --reference-dir: transcripts.fa.gz (contig names unchanged), tx2gene.tsv, and the
verified source files.
"""

import argparse
import csv
import gzip
import subprocess
from pathlib import Path

from aree.raw.reference import download_artifact


ASSEMBLY = {
    "filename": "GSE98355_GEO_O.lurida_transcriptome.txt.gz",
    "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98355/suppl/GSE98355_GEO_O.lurida_transcriptome.txt.gz",
    "bytes": 25216502,
    "md5": "20a9347eca767f644f8f91b8446774f0",
    "sha256": "ebe8697dae6f5c4d4ef0054205c69140ef23252a1092c502896d4a79dd7d5e90",
}
OEDUL_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/947/568/905/GCF_947568905.1_xbOstEdul1.1/"
OEDUL = {
    "protein": {"filename": "GCF_947568905.1_xbOstEdul1.1_protein.faa.gz", "bytes": 12364196,
                "md5": "c282582c14019431d77e62c1a2de0243"},
    "feature_table": {"filename": "GCF_947568905.1_xbOstEdul1.1_feature_table.txt.gz", "bytes": 3651199,
                      "md5": "96b63d503faefd3d1534cb7380280d2b"},
    "gff": {"filename": "GCF_947568905.1_xbOstEdul1.1_genomic.gff.gz", "bytes": 17231737,
            "md5": "a93b7116b982e9aee1d055c863aaabab"},
}
EXPECTED_CONTIGS = 51574
MAX_EVALUE = 1e-5
ASSIGNMENTS = Path("data/mappings/olur_gse98355_to_oedul_diamond_v1.tsv")
ASSIGNMENT_FIELDS = ["transcript_id", "gene_id", "oedul_protein", "pident", "align_length_aa",
                     "contig_length_nt", "protein_length_aa", "evalue", "bitscore"]
DIAMOND_FIELDS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"]


def fetch_sources(reference_dir, mirror_dir=None):
    paths = {"assembly": download_artifact(ASSEMBLY, reference_dir / ASSEMBLY["filename"], mirror_dir)}
    for key, spec in OEDUL.items():
        artifact = dict(spec, url=OEDUL_BASE + spec["filename"])
        paths[key] = download_artifact(artifact, reference_dir / spec["filename"], mirror_dir)
    # Named genomic.gff.gz like the RefSeq references so the evidence script finds annotations.
    gff_link = reference_dir / "genomic.gff.gz"
    if not gff_link.exists():
        gff_link.symlink_to(paths["gff"].name)
    return paths


def write_transcripts(assembly_path, output_path):
    """Copy the contigs, keeping the first header token (oystercontig_<N>)."""
    contigs = []
    with gzip.open(assembly_path, "rt") as source, gzip.open(output_path, "wt", compresslevel=6) as target:
        for line in source:
            if line.startswith(">"):
                name = line[1:].split()[0]
                contigs.append(name)
                target.write(">{}\n".format(name))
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
    database = work_dir / "oedul_protein"
    hits = work_dir / "gse98355_vs_oedul_blastx.tsv"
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
                raise ValueError("O. edulis protein without a GeneID: {}".format(row["sseqid"]))
            assignments[row["qseqid"]] = {
                "transcript_id": row["qseqid"], "gene_id": "NCBI:GeneID:" + gene,
                "oedul_protein": row["sseqid"], "pident": row["pident"], "align_length_aa": row["length"],
                "contig_length_nt": row["qlen"], "protein_length_aa": row["slen"],
                "evalue": row["evalue"], "bitscore": row["bitscore"],
            }
    return [assignments[key] for key in sorted(assignments, key=contig_number)]


def contig_number(name):
    return int(name.rsplit("_", 1)[1])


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
    parser.add_argument("--reference-dir", type=Path, default=Path("data/reference/GSE98355"))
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
    contigs = write_transcripts(paths["assembly"], transcripts)
    if args.reuse_assignments:
        rows = load_assignments(args.assignments)
    else:
        hits = run_diamond(args.diamond, transcripts, paths["protein"], args.reference_dir, args.threads)
        rows = assignments_from_hits(hits, protein_gene_ids(paths["feature_table"]))
        write_table(rows, args.assignments, ASSIGNMENT_FIELDS)
    unknown = {row["transcript_id"] for row in rows} - set(contigs)
    if unknown:
        raise ValueError("assignments name contigs absent from the assembly, e.g. {}".format(sorted(unknown)[0]))
    write_table(rows, args.reference_dir / "tx2gene.tsv", ["transcript_id", "gene_id"])
    print("{} of {} contigs assigned to {} O. edulis genes".format(
        len(rows), len(contigs), len({row["gene_id"] for row in rows})))


if __name__ == "__main__":
    main()
