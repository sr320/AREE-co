#!/usr/bin/env python3
"""Validate and stage the 12 PRJNA559846 Caligus rogercresseyi delousing-drug libraries.

Núñez-Acuña et al. (2020, Genes 11:857) raised six laboratory strains of the sea louse from salmon
farms with contrasting delousing-treatment efficacy (Table 1): A and B for azamethiphos, C and D for
deltamethrin, E and F for cypermethrin, the first of each pair from a farm with low efficacy (SRA
"R") and the second from a farm with high efficacy ("S"). Adults from the F1 were exposed in SEARCH
bioassays (30 min azamethiphos at 8 ppb or cypermethrin at 5 ppb, 40 min deltamethrin at 3 ppb),
kept 24 h in clean seawater and fixed; each strain also had an unexposed control. Each library is
one pool of RNA from five adult females. Library names read <Drug>-<R|S>-<exp|Ctrl>_1.

The BioProject holds these 12 pools as NovaSeq 6000 2 x 151 bp mRNA libraries (SRR10011221-
SRR10011232, used here) and again as SRR9951644-SRR9951655 (identical read counts). The rest is
small RNA: 12 libraries named -miRNA (SRR12727687-98) and 36 HiSeq 2000 single-end 51 bp runs named
-1/-2/-3 (SRR12934884-919). The latter are miRNA-Seq in the SRA, and their reads end in the small-RNA
3' adapter after 20-27 nt, so they are not the mRNA "sequencing replicates" the paper mentions and
cannot be quantified against the gene models.

The record compares drug-exposed with unexposed pools within strain (~ strain + condition, 6 v 6);
each strain is a separate farm population with its own bioassay and control, so the strains are the
replicates. The three drugs differ, so the contrast is the shared response to a delousing bath.

ENA serves these FASTQs at about 3 MB/s from here, so the runs are fetched as NCBI ``.sra`` archives
from the SRA open-data bucket (listed with NCBI's size and MD5 in ``*_sra_locations.tsv``), checked
(``--verify``) and converted to gzipped FASTQ pairs whose read count must match the manifest
(``--convert``; needs fastq-dump and fastp). ``--download`` still fetches the ENA FASTQs directly.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, sample_name, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/CROG_DELOUSING_RNASEQ_PRJNA559846_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/CROG_DELOUSING_RNASEQ_PRJNA559846_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control": 6, "exposed": 6}
EXTRA_COLUMNS = ("strain", "drug", "dose_ppb", "sensitivity")
# Libraries left out of the DESeq2 design sheet after QC; a strain loses both its libraries,
# because one library adds nothing to ~ strain + condition. AREE's outlier rule (median VST
# correlation below the median minus 3 x 1.4826 x MAD in the all-libraries fit; median 0.9590,
# threshold 0.9340) catches control_strainD (0.9334). Strain D is the most distinct population on
# PC1 and its exposed library sits next to its control, so this is a narrow, mechanical call; the
# all-libraries fit keeps strain D.
EXCLUDED_SAMPLES = {"control_strainD", "exposed_strainD"}


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    pairs = {}
    for row in rows:
        pairs.setdefault(row["strain"], set()).add(row["condition"])
    if len(pairs) != 6 or any(found != {"control", "exposed"} for found in pairs.values()):
        raise ValueError("expected one control and one exposed library for each of 6 strains")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--download", action="store_true", help="fetch the ENA FASTQs")
    parser.add_argument("--locations", type=Path, default=DEFAULT_LOCATIONS)
    parser.add_argument("--sra-dir", type=Path, help="defaults to <analysis-root>/sra")
    parser.add_argument("--runs", nargs="+", help="limit --verify/--convert to these run accessions")
    parser.add_argument("--verify", action="store_true", help="check the .sra archives against NCBI MD5s")
    parser.add_argument("--convert", action="store_true", help="stream each .sra to a gzipped FASTQ pair")
    parser.add_argument("--keep-sra", action="store_true", help="retain .sra archives after conversion")
    parser.add_argument("--threads", type=int, default=8, help="fastp compression threads")
    parser.add_argument("--fastq-dump", default="fastq-dump")
    parser.add_argument("--fastp", default="fastp")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--retries", type=int, default=12)
    parser.add_argument("--scratch-multiplier", type=float, default=1.25)
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    output_dir = args.analysis_root / "fastq"
    if args.download:
        if not preflight(rows, args.analysis_root, args.scratch_multiplier):
            print("preflight failed: choose a scratch location with more free space", file=sys.stderr)
            return 2
        download_runs(rows, output_dir, workers=args.workers, retries=args.retries, timeout=90)
    selected = rows
    if args.runs:
        unknown = set(args.runs) - {row["run_accession"] for row in rows}
        if unknown:
            raise ValueError("runs not in the manifest: {}".format(sorted(unknown)))
        selected = [row for row in rows if row["run_accession"] in args.runs]
    sra_dir = args.sra_dir or args.analysis_root / "sra"
    if args.verify or args.convert:
        locations = load_locations(args.locations)
        if set(locations) != {row["run_accession"] for row in rows}:
            raise ValueError("SRA locations and manifest name different runs")
    if args.verify:
        failures = verify_sra(selected, locations, sra_dir, args.workers)
        if failures:
            print("SRA verification failed for: {}".format(sorted(failures)), file=sys.stderr)
            return 2
    if args.convert:
        output_dir.mkdir(parents=True, exist_ok=True)
        shortfall = check_free_space(selected, sra_dir, output_dir, args.keep_sra)
        if shortfall:
            print(shortfall, file=sys.stderr)
            return 2
        for row in sorted(selected, key=lambda item: item["run_accession"]):
            convert_run(row, sra_dir, output_dir, args.threads, args.fastq_dump, args.fastp, args.keep_sra)
    write_nfcore_samplesheet(rows, output_dir, args.analysis_root / "nfcore_samplesheet.csv")
    write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet_all.csv", EXTRA_COLUMNS)
    analysed = [row for row in rows if sample_name(row) not in EXCLUDED_SAMPLES]
    write_design_samplesheet(analysed, args.analysis_root / "deseq2_samplesheet.csv", EXTRA_COLUMNS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
