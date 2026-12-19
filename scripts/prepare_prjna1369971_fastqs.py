#!/usr/bin/env python3
"""Fetch, verify and stage the 61 PRJNA1369971 Mytilus gill libraries, a few at a time.

Clarke 2026 (Dalhousie thesis, Chapter 4) held mussels from Austevoll (AUS) and Innerpollen (INN),
Norway, at 15, 20 and 25 C and sampled gill on day 10 (T1) and day 41 (T2). Conditions are
``<source><temperature><time>``, for example ``AUS25T1``; replicates are the library code, such as
``D3_55``.

The NCBI archives total about 189 GB and the FASTQs about 261 GB, so ``run_prjna1369971_salmon.sh``
keeps only a few libraries on disk. ``--fetch`` downloads the NCBI Open Data ``.sra`` archives in
manifest order (15 and 25 C first, then 20 C), waits while ``--ahead`` libraries are already waiting,
and names a file ``<run>.sra`` only once its size and MD5 match NCBI's. ``--convert RUN`` streams one
archive to a FASTQ pair whose read count must match the manifest and then deletes the archive. (ENA's
copy of the first library failed its MD5 three times, so ENA is not used.) ``--samplesheets`` writes
the design sheets.
"""

import argparse
import subprocess
import sys
import time
from pathlib import Path

from aree.raw.fastq import fastq_path, load_run_manifest, md5sum, sample_name, write_design_samplesheet
from aree.raw.sra import convert_run, load_locations, sra_path


DEFAULT_MANIFEST = Path("data/manifests/MEDU_HEAT_RNASEQ_PRJNA1369971_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/MEDU_HEAT_RNASEQ_PRJNA1369971_sra_locations.tsv")
EXPECTED_CONDITIONS = {
    "AUS15T1": 5, "AUS15T2": 5, "AUS20T1": 6, "AUS20T2": 5, "AUS25T1": 5, "AUS25T2": 5,
    "INN15T1": 5, "INN15T2": 5, "INN20T1": 5, "INN20T2": 5, "INN25T1": 5, "INN25T2": 5,
}
DESIGN_COLUMNS = ("source", "temperature_c", "time", "individual")


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    for row in rows:
        if row["condition"] != row["source"] + row["temperature_c"] + row["time"]:
            raise ValueError("{}: condition does not match its factor columns".format(row["run_accession"]))
        expected = "_".join((row["source"], row["temperature_c"], row["time"], row["replicate"]))
        if row["library_name"] != expected:
            raise ValueError("{}: library name does not match its condition".format(row["run_accession"]))
    if len({row["individual"] for row in rows}) != len(rows):
        raise ValueError("Each library should be a different mussel")
    return rows


def waiting(rows, sra_dir, fastq_dir):
    """Libraries on disk and not yet quantified: verified archives plus FASTQ pairs (Salmon deletes each pair)."""
    return sum(sra_path(sra_dir, row["run_accession"]).exists()
               or fastq_path(fastq_dir, row["run_accession"], "2").exists() for row in rows)


def fetch_one(row, location, sra_dir, attempts=8):
    """Download one archive, resuming partial files, and name it only once its MD5 matches."""
    run = row["run_accession"]
    target = sra_path(sra_dir, run)
    partial = target.with_suffix(".sra.partial")
    size = int(location["sra_size"])
    for _ in range(attempts):
        if not partial.exists() or partial.stat().st_size < size:
            subprocess.run(
                ["curl", "-sS", "-f", "-L", "-C", "-", "--speed-limit", "20000", "--speed-time", "90",
                 "-o", str(partial), location["sra_url"]], check=False)
        if partial.exists() and partial.stat().st_size >= size:
            if partial.stat().st_size == size and md5sum(partial) == location["sra_md5"]:
                partial.rename(target)
                print("verified {}".format(run), flush=True)
                return
            partial.unlink()
    raise RuntimeError("{}: could not fetch a complete archive".format(run))


def fetch(rows, locations, sra_dir, fastq_dir, quant_dir, ahead):
    for row in rows:
        run = row["run_accession"]
        if ((quant_dir / sample_name(row) / "quant.sf").exists() or sra_path(sra_dir, run).exists()
                or fastq_path(fastq_dir, run, "2").exists()):
            continue
        while waiting(rows, sra_dir, fastq_dir) >= ahead:
            time.sleep(20)
        fetch_one(row, locations[run], sra_dir)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--locations", type=Path, default=DEFAULT_LOCATIONS)
    parser.add_argument("--fetch", action="store_true", help="download and verify the .sra archives in order")
    parser.add_argument("--ahead", type=int, default=3, help="most libraries waiting on disk")
    parser.add_argument("--convert", metavar="RUN", help="stream one verified archive to a FASTQ pair")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--samplesheets", action="store_true", help="write the design sheets")
    parser.add_argument("--list", action="store_true", help="print run and sample name in processing order")
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    locations = load_locations(args.locations)
    if set(locations) != {row["run_accession"] for row in rows}:
        raise ValueError("SRA locations and manifest name different runs")
    sra_dir = args.analysis_root / "sra"
    fastq_dir = args.analysis_root / "fastq"
    for directory in (sra_dir, fastq_dir):
        directory.mkdir(parents=True, exist_ok=True)
    if args.list:
        for row in rows:
            print("{}\t{}".format(row["run_accession"], sample_name(row)))
    if args.samplesheets:
        write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet_all.csv",
                                 extra_columns=DESIGN_COLUMNS)
        primary = [row for row in rows if row["temperature_c"] in ("15", "25")]
        write_design_samplesheet(primary, args.analysis_root / "deseq2_samplesheet.csv",
                                 extra_columns=DESIGN_COLUMNS)
    if args.fetch:
        fetch(rows, locations, sra_dir, fastq_dir, args.analysis_root / "salmon", args.ahead)
    if args.convert:
        row = next(row for row in rows if row["run_accession"] == args.convert)
        convert_run(row, sra_dir, fastq_dir, args.threads, "fastq-dump", "fastp", False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
