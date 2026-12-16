#!/usr/bin/env python3
"""Validate and stage the 12 PRJNA281433 Saccostrea glomerata paired-end FASTQs.

Ertl et al. (2016, Aquat Toxicol 177:136, doi:10.1016/j.aquatox.2016.05.012; husbandry in Ertl's
thesis, doi:10.25907/00457): wild adult Sydney rock oysters from Cromarty Bay (Port Stephens, NSW) fed
rice flour spiked with pyrene and fluoranthene in dichloromethane (pah) or with dichloromethane alone
(control) for one week, then control flour for at least 8 h. One oyster was sampled from each 5 L
container, so oysters are independent replicates of the treatment. Each library pools 5 mg each of
gill, mantle, adductor muscle, gonad and digestive tissue from one oyster. Treatment comes from the
BioSample ``treated-control`` attribute and is confirmed by the ERCC spike-ins (mix 1 in controls, mix 2
in PAH oysters; scripts/check_prjna281433_ercc.py). Flow cell and lane come from the original FASTQ
names that NCBI's SRA locator lists: one flow cell, but only lane L007 holds both treatments.

The runs are staged from NCBI: fetch the ``.sra`` archives in ``*_sra_locations.tsv`` into
``<analysis-root>/sra`` as ``<run>.sra``, check them against NCBI's size and MD5 (``--verify``), then
stream each to a gzipped FASTQ pair whose read count must match the manifest (``--convert``; needs
fastq-dump and fastp). ``--download`` instead fetches the ENA FASTQs listed in the manifest.
``deseq2_samplesheet_all.csv`` keeps all 12 libraries; ``deseq2_samplesheet.csv`` leaves out those named
in ``EXCLUDED_SAMPLES``.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/SGLO_PAH_RNASEQ_PRJNA281433_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/SGLO_PAH_RNASEQ_PRJNA281433_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control": 6, "pah": 6}
# Libraries left out of the primary design sheet after QC; deseq2_samplesheet_all.csv keeps them.
# Median VST correlation below median - 3 x 1.4826 x MAD over all 12 libraries, on both references
# (0.860 v 0.874 on S. cuccullata transcripts; 0.865 v 0.881 on the S. glomerata genome).
EXCLUDED_SAMPLES = {"pah_PAH499"}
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
    print("runs: 12 paired-end libraries (control and pyrene + fluoranthene; 6 oysters each)")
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
