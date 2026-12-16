#!/usr/bin/env python3
"""Validate and stage the 24 PRJNA289038 Saccostrea glomerata paired-end FASTQs.

Ertl et al. (2019, Mar Genomics 43:19, doi:10.1016/j.margen.2018.10.003; methods in Ertl's thesis,
doi:10.25907/00457): wild adult Sydney rock oysters from Cromarty Bay (Port Stephens, NSW) held for one
week at 22 C and 33 ppt (control), 22 C and 10 ppt (low_salinity), 30 C and 33 ppt (heat) or 30 C and
15 ppt (heat_low_salinity). Six oysters per treatment, two from each of three containers; each library
pools equal amounts of gill, mantle, adductor muscle and digestive tissue from one oyster. Treatment
comes from the BioSample ``treated-control`` attribute. The container of each oyster is not public.
Flow cell and lane come from the original FASTQ names that NCBI's SRA locator lists: one flow cell,
lanes L005-L008, each with controls and at least two of the three treatments.

ENA drops FASTQ connections, so the runs are staged from NCBI: fetch the ``.sra`` archives in
``*_sra_locations.tsv`` from the NCBI Open Data S3 mirror into ``<analysis-root>/sra`` as
``<run>.sra``, check them against NCBI's size and MD5 (``--verify``), then stream each to a
gzipped FASTQ pair whose read count must match the manifest (``--convert``; needs fastq-dump and
fastp). ``--download`` instead fetches the ENA FASTQs listed in the manifest. ``deseq2_samplesheet_all.csv`` keeps all
24 libraries; ``deseq2_samplesheet.csv`` leaves out those named in ``EXCLUDED_SAMPLES``.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/SGLO_SALINITYHEAT_RNASEQ_PRJNA289038_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/SGLO_SALINITYHEAT_RNASEQ_PRJNA289038_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control": 6, "low_salinity": 6, "heat": 6, "heat_low_salinity": 6}
# Libraries left out of the primary design sheet after QC; deseq2_samplesheet_all.csv keeps them.
EXCLUDED_SAMPLES = set()
DESIGN_COLUMNS = ("individual", "lane")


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
    print("runs: 24 paired-end libraries (control, low salinity, heat, heat + low salinity; 6 oysters each)")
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
