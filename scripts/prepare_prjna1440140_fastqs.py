#!/usr/bin/env python3
"""Validate and stage the 28 PRJNA1440140 Pycnopodia helianthoides coelomocyte FASTQ pairs.

Crandall et al. (2026, Ecol Evol, doi:10.1002/ece3.74379) injected wild sunflower sea stars with raw
tissue homogenate from a wasting star (exposed) or the same homogenate heat-killed (control), each
star in its own tank, and sampled coelomocytes when an exposed star dropped an arm, sampling its
size-matched control the same day. Two trials: 2021 adults (8 v 8) and 2022 adults and juveniles
(3 v 3 each). Treatment and age class come from the BioSamples and agree with the authors'
RNAseq_library_metadata.csv (grace-ac/paper-pycno-sswd-2021-2022), which adds sampling day and
disease sign; the replicate name is the library ID because one library's star ID differs between
the two sources (PSC-0230: S55 in the BioSample, 65 in the metadata).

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


DEFAULT_MANIFEST = Path("data/manifests/PHEL_SSWD_RNASEQ_PRJNA1440140_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/PHEL_SSWD_RNASEQ_PRJNA1440140_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control": 14, "exposed": 14}
EXPECTED_COHORTS = {("2021_adult", "control"): 8, ("2021_adult", "exposed"): 8,
                    ("2022_adult", "control"): 3, ("2022_adult", "exposed"): 3,
                    ("2022_juvenile", "control"): 3, ("2022_juvenile", "exposed"): 3}
DESIGN_COLUMNS = ("cohort", "age_class", "individual", "sampling_date", "experiment_day", "disease_sign")
# Libraries left out of the primary design sheet after QC; deseq2_samplesheet_all.csv keeps them.
# Each falls below median - 3 x 1.4826 x MAD (0.706) of the median VST correlation with the other
# 27 libraries in the all-libraries fit: exposed_PSC71 (0.651) and control_PSC56 (0.678) sit apart
# from every other library on PC2, and exposed_PSC78 (0.665) is the exposed star closest to the
# controls on PC1. All three are deep (5.0-8.5 million fragments on the gene models).
EXCLUDED_SAMPLES = {"control_PSC56", "exposed_PSC71", "exposed_PSC78"}


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    if Counter((row["cohort"], row["condition"]) for row in rows) != EXPECTED_COHORTS:
        raise ValueError("Expected 8 v 8 adults in 2021 and 3 v 3 adults and juveniles in 2022")
    if len({row["individual"] for row in rows}) != len(rows):
        raise ValueError("A star has more than one library")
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
    print("runs: 28 paired-end coelomocyte libraries, one star each (14 exposed, 14 control)")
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
