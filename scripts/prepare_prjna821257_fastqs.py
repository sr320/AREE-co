#!/usr/bin/env python3
"""Validate and stage the 42 PRJNA821257 Acanthaster planci coelomocyte CEL-Seq2 FASTQs from ENA.

Morin et al. 2023 (Mol Ecol 32:3541): adult crown-of-thorns starfish from the central Great Barrier
Reef. Coelomocytes were sampled from 13 wild animals on the reef in December 2019 (summer) and from
8 animals held in aquaria at days 0, 15 and 30 (4 fed, 4 unfed; February-March 2020). A further 5
wild coelomocyte libraries come from an August 2019 (winter) collection; they are staged with the
rest but enter no contrast.

The deposited reads are the 35 bp cDNA read of CEL-Seq2 3' tag libraries (one read per spot; no
barcode or UMI read), so they are quantified as single-end tag-seq.

The contrasts compare captive animals at each day with the summer wild animals (8 v 13). Each
captive animal enters a contrast once, so no contrast holds repeated measures of one animal.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, write_design_samplesheet, write_nfcore_samplesheet


DEFAULT_MANIFEST = Path("data/manifests/APLA_CAPTIVITY_RNASEQ_PRJNA821257_runs.tsv")
EXPECTED_CONDITIONS = {"wild_summer": 13, "wild_winter": 5, "captive_day0": 8, "captive_day15": 8, "captive_day30": 8}
REFERENCE = "wild_summer"
CONTRASTS = ("captive_day0", "captive_day15", "captive_day30")
EXTRA_COLUMNS = ("animal", "setting", "season", "sex", "feeding", "day")
# Libraries left out of the DESeq2 design sheets after QC: median VST correlation with the other
# libraries of the contrast below the median minus three robust SDs (cut-offs 0.755, 0.730 and 0.722
# for days 0, 15 and 30). Both are summer wild animals and fall below in all three contrasts. The
# *_all.csv sheets keep every library for the sensitivity fits.
EXCLUDED_SAMPLES = {"wild_summer_s0005", "wild_summer_s0010"}


def load_manifest(path):
    return load_run_manifest(path, EXPECTED_CONDITIONS)


def contrast_rows(rows, test, excluded=None):
    excluded = EXCLUDED_SAMPLES if excluded is None else excluded
    return [row for row in rows if row["condition"] in (REFERENCE, test)
            and "{}_{}".format(row["condition"], row["replicate"]) not in excluded]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--retries", type=int, default=12)
    parser.add_argument("--scratch-multiplier", type=float, default=1.25)
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    output_dir = args.analysis_root / "fastq"
    print("runs: 42 single-end CEL-Seq2 coelomocyte libraries (13 summer wild, 5 winter wild, 8 captive at days 0, 15, 30)")
    if not preflight(rows, args.analysis_root, args.scratch_multiplier):
        print("preflight failed: choose a scratch location with more free space", file=sys.stderr)
        return 2
    if args.download:
        download_runs(rows, output_dir, workers=args.workers, retries=args.retries, timeout=90)
    write_nfcore_samplesheet(rows, output_dir, args.analysis_root / "nfcore_samplesheet.csv")
    write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet.csv", extra_columns=EXTRA_COLUMNS)
    for test in CONTRASTS:
        write_design_samplesheet(contrast_rows(rows, test), args.analysis_root / "deseq2_samplesheet_{}.csv".format(test),
                                 extra_columns=EXTRA_COLUMNS)
        write_design_samplesheet(contrast_rows(rows, test, excluded=set()),
                                 args.analysis_root / "deseq2_samplesheet_{}_all.csv".format(test), extra_columns=EXTRA_COLUMNS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
