#!/usr/bin/env python3
"""Fetch, verify and stage the 35 gill libraries of the 30 C heat-shock comparison, a few at a time.

Three BioProjects (reports/analysis/heat_shock_30C/PLAN.md), each with its own manifest: PRJEB48959, PRJNA954971 and
PRJEB41447. ``--fetch`` downloads NCBI ``.sra`` archives in manifest order, waiting while ``--ahead`` libraries are
already on disk; an archive gets its final name only once its size and MD5 match NCBI's. ``--convert RUN`` streams one
archive to a FASTQ pair whose read count must match the manifest, then deletes the archive.
"""

import argparse
import fcntl
import sys
import time
from pathlib import Path

from aree.raw.fastq import fastq_path, load_run_manifest, sample_name, write_design_samplesheet
from aree.raw.sra import convert_run, fetch_archive, load_locations, sra_path

STUDIES = {
    "PRJEB48959": ("MEDU_HEAT30_AIR_RNASEQ_PRJEB48959", {"control": 5, "heat30": 5, "heat33": 5, "lowsal": 5}),
    "PRJNA954971": ("MGAL_HEAT30_RNASEQ_PRJNA954971", {"control": 3, "heat30": 3}),
    "PRJEB41447": ("MEDU_HEAT32_AIR_RNASEQ_PRJEB41447", {"control": 5, "heat32": 4}),
}


def load_study(project, manifests=Path("data/manifests")):
    study, expected = STUDIES[project]
    rows = load_run_manifest(manifests / "{}_runs.tsv".format(study), expected)
    locations = load_locations(manifests / "{}_sra_locations.tsv".format(study))
    if set(locations) != {row["run_accession"] for row in rows}:
        raise ValueError("{}: SRA locations and manifest name different runs".format(project))
    return rows, locations


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("project", choices=sorted(STUDIES))
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true", help="download and verify the .sra archives in order")
    parser.add_argument("--ahead", type=int, default=3, help="most libraries waiting on disk")
    parser.add_argument("--convert", metavar="RUN", help="stream one verified archive to a FASTQ pair")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--samplesheet", action="store_true", help="write the design sheet")
    parser.add_argument("--list", action="store_true", help="print run and sample name in processing order")
    args = parser.parse_args()
    rows, locations = load_study(args.project)
    sra_dir, fastq_dir, quant_dir = (args.analysis_root / name for name in ("sra", "fastq", "salmon"))
    for directory in (sra_dir, fastq_dir, quant_dir):
        directory.mkdir(parents=True, exist_ok=True)

    def on_disk(row):
        return (sra_path(sra_dir, row["run_accession"]).exists()
                or fastq_path(fastq_dir, row["run_accession"], "2").exists())

    if args.list:
        for row in rows:
            print("{}\t{}".format(row["run_accession"], sample_name(row)))
    if args.samplesheet:
        write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet.csv",
                                 extra_columns=("temperature_c", "salinity_permille"))
    if args.fetch:
        # One downloader per study: a second one waits here, then finds the finished archives.
        lock = (args.analysis_root / "fetch.lock").open("w")
        fcntl.flock(lock, fcntl.LOCK_EX)
        for row in rows:
            if (quant_dir / sample_name(row) / "quant.sf").exists() or on_disk(row):
                continue
            while sum(map(on_disk, rows)) >= args.ahead:
                time.sleep(10)
            fetch_archive(row, locations[row["run_accession"]], sra_dir)
    if args.convert:
        row = next(row for row in rows if row["run_accession"] == args.convert)
        convert_run(row, sra_dir, fastq_dir, args.threads, "fastq-dump", "fastp", False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
