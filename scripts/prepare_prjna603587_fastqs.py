#!/usr/bin/env python3
"""Validate and stage the 50 PRJNA603587 Pisaster ochraceus paired-end FASTQs (GEO GSE144233).

Ruiz-Ramos et al. (2020, Mol Ecol 29:1087) sequenced dermis, pyloric caecum and tube feet from 18
wild ochre sea stars. BioSample ``disease status`` labels 7 libraries symptomatic, but they come
from only three animals: M0D055233U (McClures Beach, three tissues), M0D055236X (Lifeboat House,
three tissues) and M0D055239A (Friday Harbor, tube feet only). M0D055239A also has an asymptomatic
tube-foot library, so it is the one animal sampled in both states.

The ``.sra`` archives in ``*_sra_locations.tsv`` are fetched from the NCBI Open Data S3 mirror into
``<analysis-root>/sra`` as ``<run>.sra``, checked against NCBI's size and MD5 (``--verify``) and
streamed to gzipped FASTQ pairs whose read count must match the manifest (``--convert``; needs
fastq-dump and fastp). The manifest keeps the ENA FASTQ sizes and MD5s for reference.
"""

import argparse
import sys
from collections import Counter
from pathlib import Path

from aree.raw.fastq import load_run_manifest, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/POCH_SSWD_RNASEQ_PRJNA603587_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/POCH_SSWD_RNASEQ_PRJNA603587_sra_locations.tsv")
EXPECTED_CONDITIONS = {"asymptomatic": 43, "symptomatic": 7}
TISSUES = ("dermis", "pyloric_caecum", "tube_feet")
DESIGN_COLUMNS = ("individual", "tissue", "batch")
# No library is left out. AREE's outlier rule (median VST correlation with the other libraries of the
# tissue below the median minus three robust SDs) flags only symptomatic_233U_PC (0.768 against a
# 0.798 cut-off), but the other symptomatic pyloric caecum, 236X_PC from another site and sequencing
# batch, sits beside it on PC1 well apart from all 15 asymptomatic libraries, so its distance is the
# wasting contrast itself rather than a failed library; dropping it would leave one symptomatic animal.


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    if {row["tissue"] for row in rows} != set(TISSUES):
        raise ValueError("Unexpected tissues in {}".format(path))
    per_library = Counter((row["individual"], row["tissue"], row["condition"]) for row in rows)
    if max(per_library.values()) != 1:
        raise ValueError("An individual has two libraries of one tissue in one disease state")
    return rows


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
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    output_dir = args.analysis_root / "fastq"
    print("runs: 50 paired-end libraries (dermis, pyloric caecum, tube feet; 7 symptomatic from 3 animals)")
    if set(load_locations(args.locations)) != {row["run_accession"] for row in rows}:
        raise ValueError("SRA locations and manifest name different runs")
    sra_dir = args.sra_dir or args.analysis_root / "sra"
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
                                 args.analysis_root / "deseq2_samplesheet_{}.csv".format(tissue),
                                 extra_columns=DESIGN_COLUMNS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
