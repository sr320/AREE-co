#!/usr/bin/env python3
"""Validate and stage the 33 PRJNA1402122 Artemia franciscana paired-end FASTQs.

Farlora et al. (2026, PLOS ONE, doi:10.1371/journal.pone.0348463; Universidad de Valparaíso)
exposed brine shrimp from commercial cysts to a neem kernel extract (NeemAzal, azadirachtin A
25-50%) in 0.5% DMSO; controls got 0.5% DMSO. Juveniles (nauplius instar I-II) were exposed for
24 h at 0, 100, 200, 300 or 400 ppm, three wells of about 50 animals each, one library per well
(library names AFLC1-3, AFLT1_1 to AFLT4_3). Adult males and females were exposed for 7 days at
0, 250 or 500 ppm with daily renewal; each library pools three surviving adults of one sex and dose
(AFAMC/AFAFC, AFAMT1/AFAFT1 = 250 ppm, AFAMT2/AFAFT2 = 500 ppm; "_bup" marks replicate 3 of the
250 ppm groups). Labels come from the BioSample attributes (dev_stage, sex, dose_ppm,
biological_replicate), which agree with the library names.

Conditions are <group>_<dose> (juvenile, male, female; control or neemNppm). Each dose is fitted
against its own group's controls only, so one design sheet is written per contrast:
deseq2_samplesheet_<group>_<dose>.csv, plus _all variants before QC exclusions.

Runs are staged from NCBI: fetch the ``.sra`` archives in ``*_sra_locations.tsv`` into
``<analysis-root>/sra``, check them against NCBI's size and MD5 (``--verify``), then stream each to a
gzipped FASTQ pair whose read count must match the manifest (``--convert``).
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import load_run_manifest, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/AFRA_NEEM_RNASEQ_PRJNA1402122_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/AFRA_NEEM_RNASEQ_PRJNA1402122_sra_locations.tsv")
DOSES = {"juvenile": ["neem100ppm", "neem200ppm", "neem300ppm", "neem400ppm"],
         "male": ["neem250ppm", "neem500ppm"],
         "female": ["neem250ppm", "neem500ppm"]}
EXPECTED_CONDITIONS = {"{}_{}".format(group, level): 3 for group, doses in DOSES.items()
                       for level in ["control"] + doses}
CONTRASTS = [(group, dose) for group, doses in DOSES.items() for dose in doses]
# Libraries left out of the DESeq2 design sheets after QC (none so far).
EXCLUDED_SAMPLES = set()


def load_manifest(path):
    return load_run_manifest(path, EXPECTED_CONDITIONS)


def contrast_rows(rows, group, dose, excluded=frozenset()):
    keep = {"{}_control".format(group), "{}_{}".format(group, dose)}
    return [row for row in rows if row["condition"] in keep
            and "{}_{}".format(row["condition"], row["replicate"]) not in excluded]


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
    print("runs: 33 paired-end libraries (15 juvenile, 9 adult male, 9 adult female)")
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
    write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet_everything.csv")
    for group, dose in CONTRASTS:
        stem = args.analysis_root / "deseq2_samplesheet_{}_{}".format(group, dose)
        write_design_samplesheet(contrast_rows(rows, group, dose), Path(str(stem) + "_all.csv"))
        write_design_samplesheet(contrast_rows(rows, group, dose, EXCLUDED_SAMPLES), Path(str(stem) + ".csv"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
