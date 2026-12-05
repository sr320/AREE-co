#!/usr/bin/env python3
"""Validate and stage the 6 PRJNA1437503 Asterias amurensis tube-foot paired-end FASTQs.

Wild northern Pacific sea stars collected off Qingdao, China (October 2024; Zhejiang Sci-Tech
University; no linked publication). Tube feet were sequenced from 3 buried and 3 control
replicates (library names Asterias_amurensis_burial-n / control-n; BioSample names ABn / ACn).
Whether each library is one animal or a pooled aquarium is not deposited.

The contrast compares burial with control (3 v 3). Expressed-SNP genotypes show that the three
libraries of each arm are one pooled RNA sample, so the study has one pool per arm and is not
harmonized (see the registry record).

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


DEFAULT_MANIFEST = Path("data/manifests/AAMU_BURIAL_RNASEQ_PRJNA1437503_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/AAMU_BURIAL_RNASEQ_PRJNA1437503_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control": 3, "burial": 3}
# Libraries left out of the DESeq2 design sheet after QC (none so far).
EXCLUDED_SAMPLES = set()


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
    print("runs: 6 paired-end tube-foot libraries (3 burial, 3 control)")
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
    write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet_all.csv")
    analysed = [row for row in rows if "{}_{}".format(row["condition"], row["replicate"]) not in EXCLUDED_SAMPLES]
    write_design_samplesheet(analysed, args.analysis_root / "deseq2_samplesheet.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
