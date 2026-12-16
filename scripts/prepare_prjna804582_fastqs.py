#!/usr/bin/env python3
"""Validate and stage the 24 PRJNA804582 Saccostrea glomerata paired-end FASTQs (12 heart, 12 hemocyte).

Abramov et al. (2022, Front Endocrinol 13:891714, doi:10.3389/fendo.2022.891714, hemocytes; 2023,
14:1020368, doi:10.3389/fendo.2023.1020368, heart): adult female Sydney rock oysters were injected with
5 pmol of teneurin C-terminal associated peptide (tcap) or filtered seawater (sham), then held for 3 h at
15 ppt and 30 C (stress) or 34 ppt and 22 C (control). Each library pools two oysters, with three
libraries per injection and condition in each tissue. Tissue, condition and injection come from the
BioSample attributes and agree with the sample names (A/S ambient or stress, S/T sham or TCAP, Ht/He
heart or hemocytes, library number). Genotypes pair every heart library with the hemocyte library of the
same name, so the tissues share oysters (column ``oyster_pair``; scripts/check_prjna804582_genotypes.py).
The public records give no lane or tub.

The runs are staged from NCBI: fetch the ``.sra`` archives in ``*_sra_locations.tsv`` into
``<analysis-root>/sra`` as ``<run>.sra``, check them against NCBI's size and MD5 (``--verify``), then
stream each to a gzipped FASTQ pair whose read count must match the manifest (``--convert``; needs
fastq-dump and fastp). ``--download`` instead fetches the ENA FASTQs listed in the manifest.
``<tissue>_all.csv`` design sheets hold the 12 libraries of one tissue.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/SGLO_TCAPSTRESS_RNASEQ_PRJNA804582_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/SGLO_TCAPSTRESS_RNASEQ_PRJNA804582_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control": 12, "stress": 12}
TISSUES = ("heart", "hemocyte")
DESIGN_COLUMNS = ("tissue", "injection", "oyster_pair")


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
    print("runs: 24 paired-end libraries (heart and hemocytes; 6 control and 6 stress pools of two oysters each)")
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
    for tissue in TISSUES:
        write_design_samplesheet([row for row in rows if row["tissue"] == tissue],
                                 args.analysis_root / "{}_all.csv".format(tissue), extra_columns=DESIGN_COLUMNS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
