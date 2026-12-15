#!/usr/bin/env python3
"""Validate and stage the 6 PRJNA1227433 Mytilus galloprovincialis hemocyte paired-end FASTQs.

Adult mussels from Vigo, Galicia, collected in October 2022 (Saco et al. 2025, Fish Shellfish Immunol
165:110443, doi:10.1016/j.fsi.2025.110443). Hemocytes were sequenced 24 h after a waterborne Vibrio
splendidus bath (library names musselI1-3, BioSamples HMI_1-3) or after the same handling without
bacteria (musselC1-3, HMC_1-3), one mussel per library. The BioProject's cockle and clam libraries are
not staged. The expressed-SNP check tests whether the six libraries are distinct mussels.

ENA FASTQ downloads were too slow, so the runs are staged from NCBI: fetch the ``.sra`` archives in
``*_sra_locations.tsv`` from the NCBI Open Data S3 mirror into ``<analysis-root>/sra`` as
``<run>.sra``, check them against NCBI's size and MD5 (``--verify``), then stream each to a
gzipped FASTQ pair whose read count must match the manifest (``--convert``; needs fastq-dump and
fastp). ``--download`` instead fetches the ENA FASTQs listed in the manifest.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/MGAL_VIBRIO_BATH_RNASEQ_PRJNA1227433_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/MGAL_VIBRIO_BATH_RNASEQ_PRJNA1227433_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control": 3, "vibrio": 3}
# Libraries left out of the primary design sheet after QC; deseq2_samplesheet_all.csv keeps them.
# vibrio_I2 falls below median - 3 x 1.4826 x MAD (0.932) of the median VST correlation with the
# other 5 libraries in the all-libraries fit (0.923). It alone carries PC1 (52% of variance), has the
# lowest DESeq2 size factor (0.53) and the highest mapping rate (74.6% against 62.5-66.2%), so the
# all-libraries fit (3 v 3) is reported beside the primary 3 v 2.
EXCLUDED_SAMPLES = {"vibrio_I2"}
DESIGN_COLUMNS = ("individual",)


def load_manifest(path):
    return load_run_manifest(path, EXPECTED_CONDITIONS)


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
    parser.add_argument("--download", action="store_true", help="fetch the ENA FASTQs instead")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--retries", type=int, default=12)
    parser.add_argument("--scratch-multiplier", type=float, default=1.25)
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    output_dir = args.analysis_root / "fastq"
    print("runs: 6 paired-end hemocyte libraries (3 V. splendidus bath, 3 control)")
    if set(load_locations(args.locations)) != {row["run_accession"] for row in rows}:
        raise ValueError("SRA locations and manifest name different runs")
    sra_dir = args.sra_dir or args.analysis_root / "sra"
    if args.download:
        if not preflight(rows, args.analysis_root, args.scratch_multiplier):
            print("preflight failed: choose a scratch location with more free space", file=sys.stderr)
            return 2
        download_runs(rows, output_dir, workers=args.workers, retries=args.retries, timeout=90)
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
    analysed = [row for row in rows if "{}_{}".format(row["condition"], row["replicate"]) not in EXCLUDED_SAMPLES]
    write_design_samplesheet(analysed, args.analysis_root / "deseq2_samplesheet.csv", extra_columns=DESIGN_COLUMNS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
