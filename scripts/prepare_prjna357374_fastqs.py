#!/usr/bin/env python3
"""Validate and stage the 20 PRJNA357374 Pisaster ochraceus tube-foot paired-end FASTQs.

Chandler & Wares (2017, PeerJ 5:e3696) sampled distal tube feet from 10 wild ochre sea stars
(isolates Po1-Po11, Po4 absent) at ambient sea-table temperature (BioSample temp 12, run label
``_t0``) and again after 8 days at +3 C (temp 15, ``_t3``). Each individual contributes one library
per temperature, so the contrast is paired: ``individual`` is carried into the design sheet and
DESeq2 fits ~ individual + condition.

ENA's FASTQ mirror repeatedly dropped connections and returned corrupt files for this project, so
the reads come from NCBI instead. Fetch the ``.sra`` archives in ``*_sra_locations.tsv`` from the
NCBI Open Data S3 mirror into ``<analysis-root>/sra`` as ``<run>.sra``, check them against NCBI's
size and MD5 (``--verify``), then stream each to a gzipped FASTQ pair whose read count must match
the manifest (``--convert``; needs fastq-dump and fastp). The manifest keeps the ENA FASTQ sizes
and MD5s for reference.
"""

import argparse
import sys
from collections import Counter
from pathlib import Path

from aree.raw.fastq import load_run_manifest, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/POCH_HEAT_RNASEQ_PRJNA357374_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/POCH_HEAT_RNASEQ_PRJNA357374_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control": 10, "heat": 10}
# control_Po8 falls below AREE's outlier rule (median VST correlation 0.915 against a cut-off of
# 0.943) and alone carries PC1. In a paired design heat_Po8 would then have no partner, so the
# whole individual is left out of the primary fit; deseq2_samplesheet_all.csv keeps all 10 pairs.
EXCLUDED_INDIVIDUALS = {"Po8"}


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    per_individual = Counter((row["individual"], row["condition"]) for row in rows)
    individuals = {row["individual"] for row in rows}
    if any(per_individual[(individual, condition)] != 1 for individual in individuals for condition in EXPECTED_CONDITIONS):
        raise ValueError("Every individual needs exactly one control and one heat library")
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
    print("runs: 20 paired-end tube-foot libraries (10 individuals at 12 C and again at 15 C)")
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
    # individual is carried so DESeq2 can pair each animal's two libraries.
    write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet_all.csv", extra_columns=("individual",))
    analysed = [row for row in rows if row["individual"] not in EXCLUDED_INDIVIDUALS]
    write_design_samplesheet(analysed, args.analysis_root / "deseq2_samplesheet.csv", extra_columns=("individual",))
    return 0


if __name__ == "__main__":
    sys.exit(main())
