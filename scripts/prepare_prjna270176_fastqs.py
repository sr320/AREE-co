#!/usr/bin/env python3
"""Validate and stage the 6 PRJNA270176 Pycnopodia helianthoides coelomocyte FASTQ pairs.

Fuess et al. (2015, PLoS One 10:e0133053) injected wild sunflower sea stars, each in its own tank,
with the 0.22 um (virus-sized) fraction of tissue homogenate from wasting stars (exposed) or the
same fraction boiled (control), and sampled coelomocytes 9 days later, when all exposed stars had
small lesions. Condition and star come from the BioSample isolate (V_CF<n> virus-sized, HK_CF<n>
heat-killed) and agree with the SRA sample aliases (Phel_Treated_<site>, Phel_Control_<site>); the
replicate name is the collection site code (FHL Friday Harbor, L Langley, PH Port Hadlock, DB
Dabob Bay). SRA holds a seventh run, SRR1708168, a second upload of the exposed Friday Harbor reads
(same BioSample, identical read and base counts); it is left out of the manifest.

ENA FASTQ downloads stalled, so the runs are staged from NCBI: fetch the ``.sra`` archives in
``*_sra_locations.tsv`` from the NCBI Open Data S3 mirror into ``<analysis-root>/sra`` as
``<run>.sra``, check them against NCBI's size and MD5 (``--verify``), then stream each to a gzipped
FASTQ pair whose read count must match the manifest (``--convert``; needs fastq-dump and fastp).
``--download`` instead fetches the ENA FASTQs listed in the manifest.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import download_runs, load_run_manifest, preflight, sample_name, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/PHEL_SSWD_RNASEQ_PRJNA270176_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/PHEL_SSWD_RNASEQ_PRJNA270176_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control": 3, "exposed": 3}
DESIGN_COLUMNS = ("individual", "site")
# Libraries left out of the primary design sheet after QC; deseq2_samplesheet_all.csv keeps them.
# exposed_FHL falls below median - 3 x 1.4826 x MAD (0.549) of the median VST correlation with the
# other 5 libraries in the all-libraries fit (0.528). It is the exposed star furthest from the
# controls on PC1 and alone on PC2, the star the authors describe as responding much more strongly
# than the other two, so the all-libraries fit (3 v 3) is reported beside the primary 2 v 3.
EXCLUDED_SAMPLES = {"exposed_FHL"}


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    if len({row["individual"] for row in rows}) != len(rows):
        raise ValueError("A star has more than one library")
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
    parser.add_argument("--download", action="store_true", help="fetch the ENA FASTQs instead")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--retries", type=int, default=12)
    parser.add_argument("--scratch-multiplier", type=float, default=1.25)
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    output_dir = args.analysis_root / "fastq"
    print("runs: 6 paired-end coelomocyte libraries, one star each (3 exposed, 3 control)")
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
    write_design_samplesheet([row for row in rows if sample_name(row) not in EXCLUDED_SAMPLES],
                             args.analysis_root / "deseq2_samplesheet.csv", extra_columns=DESIGN_COLUMNS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
