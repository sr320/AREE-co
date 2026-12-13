#!/usr/bin/env python3
"""Validate and download the 24 PRJNA466718 hemocyte FASTQ pairs (Mytilus galloprovincialis Vibrio priming).

Rey-Campos et al. 2019 (Front Immunol 10:1894) injected marked adult mussels in the adductor muscle with
Vibrio splendidus LGP32 or filtered seawater (FSW), and again 2 weeks later on the same schedule.
Hemolymph was withdrawn from the same individuals before the first injection (t0), 24 h after it (24h),
and 24 h and 7 d after the second (24h2, 7d2). Three mussels per arm were sequenced at every point
(I1, I2, I10 injected with Vibrio; C2, C3, C4 with FSW), one library per mussel per time point.

ENA served this study at under 1 MB/s in December 2026, so every library comes instead from the NCBI
Open Data S3 mirror as an ``.sra`` archive listed in ``*_sra_locations.tsv``. Fetch the archives into
``<analysis-root>/sra`` as ``<run>.sra`` (eight concurrent ``curl -C -`` transfers reached about 3.5 MB/s),
then ``--verify`` checks each against NCBI's published size and MD5 and ``--convert`` streams it to a
gzipped FASTQ pair whose read count must match the manifest. ``--download`` keeps the ENA route.

Conditions are ``<arm>_<timepoint>``. The design sheets carry ``arm``, ``timepoint`` and ``individual``
so the model can block on mussel and test the arm-by-exposure interaction.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/MGAL_VIBRIO_PRIMING_RNASEQ_PRJNA466718_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/MGAL_VIBRIO_PRIMING_RNASEQ_PRJNA466718_sra_locations.tsv")
TIMEPOINTS = ("t0", "24h", "24h2", "7d2")
EXPECTED_CONDITIONS = {"{}_{}".format(arm, t): 3 for arm in ("fsw", "vibrio") for t in TIMEPOINTS}
DESIGN_COLUMNS = ("arm", "timepoint", "individual", "collection_date")
PRIMARY_TIMEPOINTS = ("24h", "24h2")


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    for arm, prefix in (("fsw", "C"), ("vibrio", "I")):
        individuals = {row["individual"] for row in rows if row["arm"] == arm}
        if len(individuals) != 3 or not all(i.startswith("mussel_" + prefix) for i in individuals):
            raise ValueError("Expected 3 {} mussels labelled {}*: {}".format(arm, prefix, sorted(individuals)))
        for individual in individuals:
            points = sorted(row["timepoint"] for row in rows if row["individual"] == individual)
            if points != sorted(TIMEPOINTS):
                raise ValueError("{} lacks a library at each time point: {}".format(individual, points))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--locations", type=Path, default=DEFAULT_LOCATIONS)
    parser.add_argument("--download", action="store_true", help="fetch FASTQs from ENA instead of NCBI .sra")
    parser.add_argument("--sra-dir", type=Path, help="defaults to <analysis-root>/sra")
    parser.add_argument("--verify", action="store_true", help="check the NCBI .sra archives against NCBI MD5s")
    parser.add_argument("--convert", action="store_true", help="stream each NCBI .sra to a gzipped FASTQ pair")
    parser.add_argument("--keep-sra", action="store_true", help="retain .sra archives after conversion")
    parser.add_argument("--threads", type=int, default=8, help="fastp compression threads")
    parser.add_argument("--fastq-dump", default="fastq-dump")
    parser.add_argument("--fastp", default="fastp")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--retries", type=int, default=12)
    parser.add_argument("--scratch-multiplier", type=float, default=1.25)
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    locations = load_locations(args.locations)
    if set(locations) != {row["run_accession"] for row in rows}:
        raise ValueError("SRA locations and manifest name different runs")
    output_dir = args.analysis_root / "fastq"
    output_dir.mkdir(parents=True, exist_ok=True)
    sra_dir = args.sra_dir or args.analysis_root / "sra"
    print("runs: 24 paired-end hemocyte libraries (2 arms x 4 time points x 3 mussels)")
    if not preflight(rows, args.analysis_root, args.scratch_multiplier):
        print("preflight failed: choose a scratch location with more free space", file=sys.stderr)
        return 2
    if args.download:
        download_runs(rows, output_dir, workers=args.workers, retries=args.retries, timeout=90)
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
    write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet.csv", extra_columns=DESIGN_COLUMNS)
    write_design_samplesheet([row for row in rows if row["timepoint"] in PRIMARY_TIMEPOINTS],
                             args.analysis_root / "deseq2_samplesheet_primary.csv", extra_columns=DESIGN_COLUMNS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
