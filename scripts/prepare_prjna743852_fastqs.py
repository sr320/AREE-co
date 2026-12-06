#!/usr/bin/env python3
"""Validate and stage the PRJNA743852 Choromytilus chorus whole-larva single-end FASTQs.

Larvae of the giant mussel from broodstock collected at Coliumo, Concepción, Chile (August 2018;
Núñez-Acuña et al. 2022, Mar Genomics 65:100970). The deposit holds 30 Illumina MiSeq libraries:
control, 10 and 1000 ppb azamethiphos, and 10 and 1000 ppb deltamethrin, each at two stages
(trochophore T1, D larva T2) with 3 replicates. Each library is a pool of larvae. Library names read
Ctrl-Tn-r, ACdTn-r and DCdTn-r, with d = 1 (10 ppb) or 2 (1000 ppb).

The registry record compares 1000 ppb azamethiphos with control, 6 v 6, with stage as a blocking
factor (`~ stage + condition`). Only those 12 runs are downloaded by default; ``--all-runs`` fetches
the other 18.

The runs are single-end, so they are fetched as ENA FASTQs, which are checked against the ENA
size and MD5 (the NCBI ``.sra`` route in aree.raw.sra handles paired-end runs only).
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, write_design_samplesheet, write_nfcore_samplesheet


DEFAULT_MANIFEST = Path("data/manifests/CCHO_AZAMETHIPHOS_RNASEQ_PRJNA743852_runs.tsv")
EXPECTED_CONDITIONS = {"control": 6, "azamethiphos_10ppb": 6, "azamethiphos_1000ppb": 6,
                       "deltamethrin_10ppb": 6, "deltamethrin_1000ppb": 6}
REFERENCE = "control"
TEST = "azamethiphos_1000ppb"
EXTRA_COLUMNS = ("stage", "drug", "dose_ppb")
# Libraries left out of the DESeq2 design sheet after QC (none so far).
EXCLUDED_SAMPLES = set()


def load_manifest(path):
    return load_run_manifest(path, EXPECTED_CONDITIONS)


def record_rows(rows):
    """The runs the registry contrast uses: controls and 1000 ppb azamethiphos at both stages."""
    return [row for row in rows if row["condition"] in (REFERENCE, TEST)]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--download", action="store_true", help="fetch the ENA FASTQs")
    parser.add_argument("--all-runs", action="store_true", help="download all 30 runs, not just the record's 12")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--retries", type=int, default=12)
    parser.add_argument("--scratch-multiplier", type=float, default=1.25)
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    selected = rows if args.all_runs else record_rows(rows)
    output_dir = args.analysis_root / "fastq"
    print("runs: {} single-end whole-larva libraries".format(len(selected)))
    if args.download:
        if not preflight(selected, args.analysis_root, args.scratch_multiplier):
            print("preflight failed: choose a scratch location with more free space", file=sys.stderr)
            return 2
        download_runs(selected, output_dir, workers=args.workers, retries=args.retries, timeout=90)
    record = record_rows(rows)
    write_nfcore_samplesheet(record, output_dir, args.analysis_root / "nfcore_samplesheet.csv")
    write_design_samplesheet(record, args.analysis_root / "deseq2_samplesheet_all.csv", EXTRA_COLUMNS)
    analysed = [row for row in record if "{}_{}".format(row["condition"], row["replicate"]) not in EXCLUDED_SAMPLES]
    write_design_samplesheet(analysed, args.analysis_root / "deseq2_samplesheet.csv", EXTRA_COLUMNS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
