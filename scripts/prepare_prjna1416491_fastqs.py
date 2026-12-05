#!/usr/bin/env python3
"""Validate and stage the 24 PRJNA1416491 Acanthaster planci paired-end FASTQs.

Adult crown-of-thorns starfish from Hainan, China, held starved at low or normal temperature
(South China Sea Institute of Oceanology; no linked publication). Digestive gland (D), stomach (S)
and tube feet (T) were sequenced from 4 replicates per temperature (library names L/N + tissue +
replicate). Whether replicate n is the same animal in all three tissues is not deposited.

The contrasts compare low with normal temperature within each tissue (4 v 4).

Fetch the ``.sra`` archives in ``*_sra_locations.tsv`` from the NCBI Open Data S3 mirror into
``<analysis-root>/sra`` as ``<run>.sra``, check them against NCBI's size and MD5 (``--verify``),
then stream each to a gzipped FASTQ pair whose read count must match the manifest (``--convert``;
needs fastq-dump and fastp). The manifest was built from NCBI run info, so it carries no ENA FASTQ
links.
"""

import argparse
import csv
import sys
from pathlib import Path

from aree.raw.fastq import load_run_manifest, sample_name, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/APLA_COLDSTARV_RNASEQ_PRJNA1416491_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/APLA_COLDSTARV_RNASEQ_PRJNA1416491_sra_locations.tsv")
TISSUES = ("digestive_gland", "stomach", "tube_feet")
TEMPERATURES = ("normal", "low")
EXPECTED_CONDITIONS = {"{}_{}".format(tissue, temperature): 4 for tissue in TISSUES for temperature in TEMPERATURES}
BLOCK_COLUMNS = ("tissue", "temperature", "rep")
# Libraries left out of the per-tissue DESeq2 design sheets after QC: median VST correlation with the
# other libraries of the tissue below the median minus three robust SDs (digestive gland 0.910,
# stomach 0.939). normal_2 is one animal (expressed-SNP genotypes) and falls below in both tissues;
# its tube feet pass. The *_cold_all.csv sheets keep all 8 animals for the sensitivity fits.
EXCLUDED_SAMPLES = {"digestive_gland_normal_2", "stomach_normal_2", "stomach_low_3"}


def load_manifest(path):
    return load_run_manifest(path, EXPECTED_CONDITIONS)


def write_contrast_sheet(rows, conditions, path, excluded=None):
    """Libraries of the listed conditions, keeping manifest sample names and blocking columns."""
    excluded = EXCLUDED_SAMPLES if excluded is None else excluded
    with Path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["sample", "condition", "replicate", "run_accession", *BLOCK_COLUMNS])
        writer.writeheader()
        for row in rows:
            if row["condition"] in conditions and sample_name(row) not in excluded:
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
    parser.add_argument("--workers", type=int, default=2)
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
    print("runs: 24 paired-end libraries (digestive gland, stomach, tube feet; low and normal temperature, 4 each)")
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
        conditions = tuple("{}_{}".format(tissue, t) for t in TEMPERATURES)
        write_contrast_sheet(rows, conditions, args.analysis_root / "deseq2_samplesheet_{}_cold.csv".format(tissue))
        write_contrast_sheet(rows, conditions, args.analysis_root / "deseq2_samplesheet_{}_cold_all.csv".format(tissue),
                             excluded=set())
    return 0


if __name__ == "__main__":
    sys.exit(main())
