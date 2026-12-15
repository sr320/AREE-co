#!/usr/bin/env python3
"""Validate and stage the 36 PRJNA384801 Ostrea lurida whole-oyster paired-end FASTQs.

Maynard et al. (2018, Mol Ecol 27:4225, doi:10.1111/mec.14863; GEO GSE98355): oysters from three
California populations (Marshall in Tomales Bay; Oyster Point and Loch Lomond in San Francisco Bay)
were reared for two generations in a laboratory common garden, then held at 33 ppt (control) or
exposed to 5 ppt (low salinity); six whole oysters per population and salinity, one oyster per
library. Population, salinity and replicate come from the GEO sample titles. For GSM2592650 (TE29C)
and GSM2592657 (TE36C) the GEO population characteristic says Marshall while the title says Oyster
Point; the titles give six oysters per group and are kept (the expressed-SNP check tests them).

The original FASTQ names (TE01A-TE36C) show three HiSeq 4000 lanes. L003 (TE01-TE12) and L005
(TE25-TE36) hold 9.5-41 M read pairs per library, except low_salinity_OP5_1 (4.0 M) and
low_salinity_OP5_3 (2.1 M) on L003; L004 (TE13-TE24) holds 1.3-2.1 M. Lane is a design covariate.

low_salinity_LL5_3 fails AREE's outlier rule on the all-libraries fit and is left out of the
primary design sheet; ``deseq2_samplesheet_all.csv`` keeps all 36.

ENA refuses these FASTQs (HTTP 403), so the runs are staged from NCBI: fetch the ``.sra`` archives
in ``*_sra_locations.tsv`` from the NCBI Open Data S3 mirror into ``<analysis-root>/sra`` as
``<run>.sra``, check them against NCBI's size and MD5 (``--verify``), then stream each to a
gzipped FASTQ pair whose read count must match the manifest (``--convert``; needs fastq-dump and
fastp). ``--download`` instead fetches the ENA FASTQs listed in the manifest.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/OLUR_LOWSALINITY_RNASEQ_PRJNA384801_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/OLUR_LOWSALINITY_RNASEQ_PRJNA384801_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control": 18, "low_salinity": 18}
# Libraries left out of the primary design sheet after QC; deseq2_samplesheet_all.csv keeps them.
EXCLUDED_SAMPLES = {"low_salinity_LL5_3"}
DESIGN_COLUMNS = ("individual", "population", "lane")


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
    print("runs: 36 paired-end whole-oyster libraries (3 populations x 33 or 5 ppt x 6 oysters)")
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
