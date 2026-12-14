#!/usr/bin/env python3
"""Validate and stage the PRJEB91724 / PRJEB91723 gill FASTQ pairs (Mytilus spp. noise, then Vibrio).

Chapuis et al. 2025 (Front Immunol 16:1657667) kept farmed Shetland mussels (M. edulis x
M. galloprovincialis) 7 d in one tank with ship-noise playback and one with a silent speaker, then gave
each group a 24 h V. splendidus or mock bath and sampled gill 24 h after the bath. The manifest holds:

* experiment ``e1`` (PRJEB91724, E-MTAB-15323): the published 2 x 2, 6 mussels per cell, conditions
  ``<silent|noise>_<mock|vibrio>``;
* experiment ``e2`` (PRJEB91723, E-MTAB-15321): the 3-per-cell 2 x 2 of a separate repeat experiment,
  conditions ``e2_<silent|noise>_<mock|vibrio>``. That project's noise time course (T0, T4, T24, T168)
  is not part of this record and is not staged.

ENA served these runs at under 1 MB/s in December 2026, so every library comes from the NCBI Open Data
S3 mirror as an ``.sra`` archive listed in ``*_sra_locations.tsv``. Fetch the archives into
``<analysis-root>/sra`` as ``<run>.sra`` (eight concurrent ``curl -C -`` transfers), then ``--verify``
checks each against NCBI's published size and MD5 and ``--convert`` streams it to a gzipped FASTQ pair
whose read count must match the manifest (NCBI spots; ENA's read_count for these runs counts both
mates). ``--download`` keeps the ENA route.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/MEDU_NOISE_VIBRIO_RNASEQ_PRJEB91724_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/MEDU_NOISE_VIBRIO_RNASEQ_PRJEB91724_sra_locations.tsv")
CELLS = ["{}_{}".format(noise, vibrio) for noise in ("silent", "noise") for vibrio in ("mock", "vibrio")]
EXPECTED_CONDITIONS = {**{cell: 6 for cell in CELLS}, **{"e2_" + cell: 3 for cell in CELLS}}
DESIGN_COLUMNS = ("experiment", "noise", "vibrio", "individual", "arrayexpress")


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    for row in rows:
        expected = "{}_{}".format(row["noise"], row["vibrio"])
        if row["experiment"] == "e2":
            expected = "e2_" + expected
        if row["condition"] != expected:
            raise ValueError("{}: condition {} does not match noise/vibrio columns".format(
                row["run_accession"], row["condition"]))
    if len({row["individual"] for row in rows}) != len(rows):
        raise ValueError("Each library should be a different mussel")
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
    print("runs: {} paired-end gill libraries (e1: 4 cells x 6 mussels; e2: 4 cells x 3)".format(len(rows)))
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
    return 0


if __name__ == "__main__":
    sys.exit(main())
