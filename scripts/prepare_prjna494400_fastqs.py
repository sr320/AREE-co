#!/usr/bin/env python3
"""Validate and stage the 18 PRJNA494400 Argopecten purpuratus paired-end FASTQs.

Adult scallops from Tongoy Bay, Chile (Flores-Herrera et al. 2019, Fish Shellfish Immunol
89:505-515): hemocytes, gill (B) and digestive gland (GD) from scallops injected with Vibrio
splendidus (Vs) or filtered seawater (FSW), plus non-injected animals (NI), two libraries per
tissue and treatment. Hemocyte libraries (A/B, labelled 24 h) carry no animal number and may be
pools; gill and digestive-gland labels carry animal numbers, all distinct.

The primary record compares V. splendidus with seawater injection in hemocytes (2 v 2). Gill and
digestive-gland sheets are written for the same contrast; injection against non-injected sheets
are written for each tissue as well.

Default route: fetch the ``.sra`` archives in ``*_sra_locations.tsv`` from the NCBI Open Data S3
mirror into ``<analysis-root>/sra`` as ``<run>.sra``, check them against NCBI's size and MD5
(``--verify``), then stream each to a gzipped FASTQ pair whose read count must match the manifest
(``--convert``; needs fastq-dump and fastp). ``--download`` instead fetches the ENA FASTQs, each
verified against the ENA size and MD5 in the run manifest.
"""

import argparse
import csv
import sys
from pathlib import Path

from aree.raw.fastq import (download_runs, load_run_manifest, preflight, sample_name,
                            write_design_samplesheet, write_nfcore_samplesheet)
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/APUR_VSPLENDIDUS_RNASEQ_PRJNA494400_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/APUR_VSPLENDIDUS_RNASEQ_PRJNA494400_sra_locations.tsv")
TISSUES = ("hemocytes", "gill", "digestive_gland")
EXPECTED_CONDITIONS = {"{}_{}".format(tissue, treatment): 2 for tissue in TISSUES for treatment in ("ni", "fsw", "vs")}
BLOCK_COLUMNS = ("tissue", "treatment", "animal")
# Libraries left out of the DESeq2 design sheets after QC (none yet).
EXCLUDED_SAMPLES = set()


def load_manifest(path):
    return load_run_manifest(path, EXPECTED_CONDITIONS)


def write_contrast_sheet(rows, conditions, path):
    """Libraries of the listed conditions, keeping manifest sample names and blocking columns."""
    with Path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["sample", "condition", "replicate", "run_accession", *BLOCK_COLUMNS])
        writer.writeheader()
        for row in rows:
            if row["condition"] in conditions and sample_name(row) not in EXCLUDED_SAMPLES:
                record = {"sample": sample_name(row), "condition": row["condition"],
                          "replicate": row["replicate"], "run_accession": row["run_accession"]}
                record.update({column: row[column] for column in BLOCK_COLUMNS})
                writer.writerow(record)
    print("wrote DESeq2 design sheet {}".format(path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--locations", type=Path, default=DEFAULT_LOCATIONS)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--sra-dir", type=Path, help="defaults to <analysis-root>/sra")
    parser.add_argument("--verify", action="store_true", help="check the .sra archives against NCBI MD5s")
    parser.add_argument("--convert", action="store_true", help="stream each .sra to a gzipped FASTQ pair")
    parser.add_argument("--keep-sra", action="store_true", help="retain .sra archives after conversion")
    parser.add_argument("--download", action="store_true", help="fetch the ENA FASTQs instead of using .sra archives")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--retries", type=int, default=12)
    parser.add_argument("--scratch-multiplier", type=float, default=1.25)
    parser.add_argument("--threads", type=int, default=8, help="fastp compression threads")
    parser.add_argument("--fastq-dump", default="fastq-dump")
    parser.add_argument("--fastp", default="fastp")
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    locations = load_locations(args.locations)
    if set(locations) != {row["run_accession"] for row in rows}:
        raise ValueError("SRA locations and manifest name different runs")
    output_dir = args.analysis_root / "fastq"
    output_dir.mkdir(parents=True, exist_ok=True)
    sra_dir = args.sra_dir or args.analysis_root / "sra"
    print("runs: 18 paired-end libraries (hemocytes, gill, digestive gland; NI, FSW and V. splendidus, 2 each)")
    if args.download:
        if not preflight(rows, args.analysis_root, args.scratch_multiplier):
            print("preflight failed: choose a scratch location with more free space", file=sys.stderr)
            return 2
        download_runs(rows, output_dir, workers=args.workers, retries=args.retries, timeout=90)
    if args.verify:
        failures = verify_sra(rows, locations, sra_dir, args.workers)
        if failures:
            print("SRA verification failed for: {}".format(sorted(failures)), file=sys.stderr)
            return 2
        print("all {} SRA archives match the NCBI size and MD5".format(len(rows)))
    if args.convert:
        shortfall = check_free_space(rows, sra_dir, output_dir, args.keep_sra)
        if shortfall:
            print(shortfall, file=sys.stderr)
            return 2
        for row in sorted(rows, key=lambda item: item["run_accession"]):
            convert_run(row, sra_dir, output_dir, args.threads, args.fastq_dump, args.fastp, args.keep_sra)
    write_nfcore_samplesheet(rows, output_dir, args.analysis_root / "nfcore_samplesheet.csv")
    write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet.csv", extra_columns=BLOCK_COLUMNS)
    for tissue in TISSUES:
        write_contrast_sheet(rows, ("{}_fsw".format(tissue), "{}_vs".format(tissue)),
                             args.analysis_root / "deseq2_samplesheet_{}_vibrio.csv".format(tissue))
        write_contrast_sheet(rows, ("{}_ni".format(tissue), "{}_fsw".format(tissue)),
                             args.analysis_root / "deseq2_samplesheet_{}_injection.csv".format(tissue))
    return 0


if __name__ == "__main__":
    sys.exit(main())
