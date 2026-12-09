#!/usr/bin/env python3
"""Validate and stage the 93 PRJNA934423 Pisaster ochraceus epidermal-biopsy FASTQ pairs.

Pespeni & Lloyd (2023, Proc R Soc B 290:20230347) held 24 wild, field-exposed ochre sea stars from
Monterey in individual containers at 12 C and biopsied the epidermis every 3 days for 15 days, in
a May and a June 2016 cohort. Each biopsy is labelled healthy (H) or sick (S) by the star's state at
sampling. The labels come from the paper's Table S1 (rspb20230347_si_001.docx, figshare
10.6084/m9.figshare.23522288), which matches the SRA library names except Po_10_5-20 (H in Table
S1, S in the library name); Table S1 agrees with the paper's 54 asymptomatic and 39 wasting
biopsies and 8 stars that stayed asymptomatic, so it is used.

The ``.sra`` archives in ``*_sra_locations.tsv`` are fetched from the NCBI Open Data S3 mirror into
``<analysis-root>/sra`` as ``<run>.sra``, checked against NCBI's size and MD5 (``--verify``) and
streamed to gzipped FASTQ pairs whose read count must match the manifest (``--convert``; needs
fastq-dump and fastp). The manifest keeps the ENA FASTQ sizes and MD5s for reference.
"""

import argparse
import sys
from collections import Counter
from pathlib import Path

from aree.raw.fastq import load_run_manifest, sample_name, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/POCH_SSWD_RNASEQ_PRJNA934423_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/POCH_SSWD_RNASEQ_PRJNA934423_sra_locations.tsv")
EXPECTED_CONDITIONS = {"asymptomatic": 54, "symptomatic": 39}
DESIGN_COLUMNS = ("individual", "cohort", "final_state", "sampling_date")
# Libraries left out of the primary design sheet after QC; deseq2_samplesheet_all.csv keeps them.
# Each falls below median - 3 x 1.4826 x MAD (0.664) of the median VST correlation with the other
# 92 libraries in the all-libraries fit. Po27_517 (0.616; 10 thousand fragments reach the gene
# models) is also an outlier the authors removed; Po24_520 (0.613) has 60 thousand; Po34_618
# (0.655) has 3.4 million.
EXCLUDED_SAMPLES = {"asymptomatic_Po24_520", "asymptomatic_Po27_517", "asymptomatic_Po34_618"}


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    if Counter(row["final_state"] for row in {row["individual"]: row for row in rows}.values()) != {
            "asymptomatic": 8, "wasted": 16}:
        raise ValueError("Expected 8 stars that stayed asymptomatic and 16 that wasted")
    if max(Counter((row["individual"], row["sampling_date"]) for row in rows).values()) != 1:
        raise ValueError("A star has two biopsies on one date")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--locations", type=Path, default=DEFAULT_LOCATIONS)
    parser.add_argument("--sra-dir", type=Path, help="defaults to <analysis-root>/sra")
    parser.add_argument("--verify", action="store_true", help="check the .sra archives against NCBI MD5s")
    parser.add_argument("--convert", action="store_true", help="stream each .sra to a gzipped FASTQ pair")
    parser.add_argument("--keep-sra", action="store_true", help="retain .sra archives after conversion")
    parser.add_argument("--threads", type=int, default=8, help="fastp compression threads")
    parser.add_argument("--fastq-dump", default="fastq-dump")
    parser.add_argument("--fastp", default="fastp")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    output_dir = args.analysis_root / "fastq"
    print("runs: 93 paired-end epidermal biopsies from 24 stars (54 asymptomatic, 39 symptomatic)")
    if set(load_locations(args.locations)) != {row["run_accession"] for row in rows}:
        raise ValueError("SRA locations and manifest name different runs")
    sra_dir = args.sra_dir or args.analysis_root / "sra"
    if args.verify:
        failures = verify_sra(rows, load_locations(args.locations), sra_dir, args.workers)
        if failures:
            print("SRA verification failed for: {}".format(sorted(failures)), file=sys.stderr)
            return 2
        print("all {} SRA archives match the NCBI size and MD5".format(len(rows)))
    if args.convert:
        output_dir.mkdir(parents=True, exist_ok=True)
        shortfall = check_free_space(rows, sra_dir, output_dir, args.keep_sra)
        if shortfall:
            print(shortfall, file=sys.stderr)
            return 2
        for row in sorted(rows, key=lambda item: item["run_accession"]):
            convert_run(row, sra_dir, output_dir, args.threads, args.fastq_dump, args.fastp, args.keep_sra)
    write_nfcore_samplesheet(rows, output_dir, args.analysis_root / "nfcore_samplesheet.csv")
    write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet_all.csv", extra_columns=DESIGN_COLUMNS)
    write_design_samplesheet([row for row in rows if sample_name(row) not in EXCLUDED_SAMPLES],
                             args.analysis_root / "deseq2_samplesheet.csv", extra_columns=DESIGN_COLUMNS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
