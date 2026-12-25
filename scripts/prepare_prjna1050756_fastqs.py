#!/usr/bin/env python3
"""Fetch, verify and stage the 58 PRJNA1050756 Mytilus edulis gill libraries, one at a time.

Clarke et al. 2025 (Mar Environ Res 211:107356) held mussels from Nova Scotia (NS) and Prince Edward
Island (PE) at 20, 25 or 30 C and sampled gill when every tank had reached target (T1) and after 34 days
(T2; no 30 C mussels were left). Conditions are ``<source><temperature><time>``, for example ``NS25T1``.

All FASTQs together need about 320 GB, so ``run_prjna1050756_salmon.sh`` keeps only one FASTQ pair on
disk. ``--fetch`` downloads the NCBI Open Data ``.sra`` archives in manifest order (the primary T1
20 and 25 C libraries come first) and checks each against NCBI's size and MD5 before it gets its final
name, so a file called ``<run>.sra`` is always complete. ``--convert RUN`` streams one archive to a
FASTQ pair whose read count must match the manifest. The archives are kept for ancestry checks.
``--samplesheets`` writes the design sheets.
"""

import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from aree.raw.fastq import load_run_manifest, md5sum, sample_name, write_design_samplesheet
from aree.raw.sra import convert_run, load_locations, sra_path


DEFAULT_MANIFEST = Path("data/manifests/MEDU_HEAT_RNASEQ_PRJNA1050756_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/MEDU_HEAT_RNASEQ_PRJNA1050756_sra_locations.tsv")
EXPECTED_CONDITIONS = {
    "NS20T1": 6, "NS25T1": 6, "NS30T1": 6, "NS20T2": 5, "NS25T2": 6,
    "PE20T1": 6, "PE25T1": 6, "PE30T1": 5, "PE20T2": 6, "PE25T2": 6,
}
DESIGN_COLUMNS = ("source", "temperature_c", "time", "individual")


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    for row in rows:
        if row["condition"] != row["source"] + row["temperature_c"] + row["time"]:
            raise ValueError("{}: condition does not match its factor columns".format(row["run_accession"]))
        if row["library_name"] != "{}_{}".format(row["condition"], row["replicate"]):
            raise ValueError("{}: library name does not match its condition".format(row["run_accession"]))
    if len({row["individual"] for row in rows}) != len(rows):
        raise ValueError("Each library should be a different mussel")
    return rows


def fetch(row, location, sra_dir, attempts=8):
    """Download one archive, resuming partial files, and name it only once its MD5 matches."""
    run = row["run_accession"]
    target = sra_path(sra_dir, run)
    if target.exists():
        print("have {}".format(run), flush=True)
        return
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


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--locations", type=Path, default=DEFAULT_LOCATIONS)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true", help="download and verify the .sra archives")
    parser.add_argument("--convert", metavar="RUN", help="stream one verified archive to a FASTQ pair")
    parser.add_argument("--samplesheets", action="store_true", help="write the design sheets")
    parser.add_argument("--list", action="store_true", help="print run and sample name in processing order")
    parser.add_argument("--runs", help="comma-separated run accessions: limit --fetch to these runs")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--fastq-dump", default="fastq-dump")
    parser.add_argument("--fastp", default="fastp")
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
        primary = [row for row in rows if row["time"] == "T1" and row["temperature_c"] in ("20", "25")]
        write_design_samplesheet(primary, args.analysis_root / "deseq2_samplesheet.csv",
                                 extra_columns=DESIGN_COLUMNS)
    if args.fetch:
        with ThreadPoolExecutor(max_workers=args.workers) as executor:
            wanted = set(args.runs.split(",")) if args.runs else None
            jobs = [executor.submit(fetch, row, locations[row["run_accession"]], sra_dir)
                    for row in rows if wanted is None or row["run_accession"] in wanted]
        failures = [str(job.exception()) for job in jobs if job.exception()]
        if failures:
            print("\n".join(failures), file=sys.stderr)
            return 2
    if args.convert:
        row = next(row for row in rows if row["run_accession"] == args.convert)
        convert_run(row, sra_dir, fastq_dir, args.threads, args.fastq_dump, args.fastp, True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
