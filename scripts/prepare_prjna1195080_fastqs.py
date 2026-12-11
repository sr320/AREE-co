#!/usr/bin/env python3
"""Validate and stage the 27 PRJNA1195080 Pycnopodia helianthoides coelomic-fluid RNA libraries.

Prentice et al. (2025, Nat Ecol Evol 9:1739-1751) exposed sunflower sea stars in experiment E2
(Friday Harbor, August 2022) and deep-sequenced rRNA-depleted total RNA from coelomic fluid to find
the agent of wasting (Vibrio pectenicida FHCF-3). The host reads in these metatranscriptomes give a
coelomic-fluid expression profile. Condition comes from the BioSample attributes
experiment_tretment_group and experiment_sampling_timepoint, which agree with the SRA library names
(PSCF<n>_2022_E2_<group>_<timepoint>):

- control_day0 (7) and exposed_day0 (8): sampled 2022-08-17, before any disease sign;
- exposed_twist (5): exposed stars sampled at the first sign (arm twisting), 2022-08-20/21;
- control_day5 (6): controls sampled 2022-08-22;
- exposed_armdrop (1): one exposed star sampled at arm drop, kept for the genotype check only.

The E2 inoculum library (IN-E2-ECF, SRR31632967) is coelomic fluid from a donor star, not an
experimental animal, and is left out. Sample IDs differ at every time point, so the BioSamples do
not say whether a later sample comes from a star sampled at day 0. The expressed-SNP genotype check
(scripts/check_replicate_genotypes.py) does: 11 stars were sampled twice, 6 controls at day 0 and
day 5 and 5 exposed stars at day 0 and first sign (mean allele-frequency difference 0.062-0.084
against 0.19 or more for every other pair). The manifest's ``individual`` column names each star by
its day-0 sample. The primary fit (exposed at first sign against day-5 controls) compares 11
different stars; the paired fits ask how each group changed within star.

The archives total 169 GB, more than the FASTQs and archives together can occupy here, so
``scripts/run_prjna1195080_salmon.sh`` handles one run at a time with ``--runs``: fetch the ``.sra``
listed in ``*_sra_locations.tsv`` into ``<analysis-root>/sra``, verify it against NCBI's size and MD5
(``--verify``), convert it to a gzipped FASTQ pair whose read count must match the manifest
(``--convert``; needs fastq-dump and fastp), quantify, keep a 4M-pair subsample for the genotype
check, and delete the full FASTQs.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import load_run_manifest, sample_name, write_design_samplesheet, write_nfcore_samplesheet
from aree.raw.sra import check_free_space, convert_run, load_locations, verify_sra


DEFAULT_MANIFEST = Path("data/manifests/PHEL_SSWD_RNASEQ_PRJNA1195080_runs.tsv")
DEFAULT_LOCATIONS = Path("data/manifests/PHEL_SSWD_RNASEQ_PRJNA1195080_sra_locations.tsv")
EXPECTED_CONDITIONS = {"control_day0": 7, "exposed_day0": 8, "exposed_twist": 5,
                       "control_day5": 6, "exposed_armdrop": 1}
DESIGN_COLUMNS = ("individual", "timepoint", "collection_date")
# Each fit's design sheet holds exactly its two conditions (reference, test). Paired fits keep only
# stars sampled under both conditions and are run with --covariate=individual.
CONTRASTS = {
    "twist": ("control_day5", "exposed_twist"),
    "day0": ("control_day0", "exposed_day0"),
}
PAIRED_CONTRASTS = {
    "exposed_within": ("exposed_day0", "exposed_twist"),
    "control_within": ("control_day0", "control_day5"),
}
EXPECTED_PAIRED_STARS = {"exposed_within": 5, "control_within": 6}
# Libraries left out of each fit's primary design sheet after QC; the *_all sheets keep them.
# AREE's outlier rule (median VST correlation below the median minus 3 x 1.4826 x MAD in the
# all-libraries fit): nothing in the twist fit (threshold 0.735, lowest 0.799). The day-0 fit is
# unusually tight (median 0.921, MAD 0.005, threshold 0.898) and five libraries fall below it.
# In the paired fits nothing falls below the exposed threshold (0.786, lowest 0.797); among the
# controls control_day0_PSCF036 does (0.863 against 0.883), and its day-5 partner goes with it
# because a star with one library adds nothing to ~ individual + condition.
EXCLUDED_SAMPLES = {
    "twist": set(),
    "day0": {"control_day0_PSCF036", "control_day0_PSCF040", "exposed_day0_PSCF058",
             "exposed_day0_PSCF062", "exposed_day0_PSCF065"},
    "exposed_within": set(),
    "control_within": {"control_day0_PSCF036", "control_day5_PSCF094"},
}


def load_manifest(path):
    rows = load_run_manifest(path, EXPECTED_CONDITIONS)
    if len({row["replicate"] for row in rows}) != len(rows):
        raise ValueError("A sample ID has more than one library")
    for name, conditions in PAIRED_CONTRASTS.items():
        if len(paired_stars(rows, conditions)) != EXPECTED_PAIRED_STARS[name]:
            raise ValueError("{}: unexpected number of stars sampled twice".format(name))
    for conditions in CONTRASTS.values():
        stars = [row["individual"] for row in rows if row["condition"] in conditions]
        if len(stars) != len(set(stars)):
            raise ValueError("{} compares a star with itself".format(conditions))
    return rows


def paired_stars(rows, conditions):
    seen = {}
    for row in rows:
        if row["condition"] in conditions:
            seen.setdefault(row["individual"], set()).add(row["condition"])
    return {star for star, found in seen.items() if found == set(conditions)}


def write_design_sheets(rows, analysis_root):
    fits = [(name, conditions, None) for name, conditions in CONTRASTS.items()]
    fits += [(name, conditions, paired_stars(rows, conditions)) for name, conditions in PAIRED_CONTRASTS.items()]
    for name, conditions, stars in fits:
        subset = [row for row in rows if row["condition"] in conditions
                  and (stars is None or row["individual"] in stars)]
        write_design_samplesheet(subset, analysis_root / "deseq2_samplesheet_{}_all.csv".format(name),
                                 extra_columns=DESIGN_COLUMNS)
        write_design_samplesheet([row for row in subset if sample_name(row) not in EXCLUDED_SAMPLES[name]],
                                 analysis_root / "deseq2_samplesheet_{}.csv".format(name),
                                 extra_columns=DESIGN_COLUMNS)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--locations", type=Path, default=DEFAULT_LOCATIONS)
    parser.add_argument("--sra-dir", type=Path, help="defaults to <analysis-root>/sra")
    parser.add_argument("--runs", nargs="+", help="limit --verify/--convert to these run accessions")
    parser.add_argument("--verify", action="store_true", help="check the .sra archives against NCBI MD5s")
    parser.add_argument("--convert", action="store_true", help="stream each .sra to a gzipped FASTQ pair")
    parser.add_argument("--keep-sra", action="store_true", help="retain .sra archives after conversion")
    parser.add_argument("--threads", type=int, default=8, help="fastp compression threads")
    parser.add_argument("--fastq-dump", default="fastq-dump")
    parser.add_argument("--fastp", default="fastp")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rows = load_manifest(args.manifest)
    output_dir = args.analysis_root / "fastq"
    locations = load_locations(args.locations)
    if set(locations) != {row["run_accession"] for row in rows}:
        raise ValueError("SRA locations and manifest name different runs")
    selected = rows
    if args.runs:
        unknown = set(args.runs) - {row["run_accession"] for row in rows}
        if unknown:
            raise ValueError("runs not in the manifest: {}".format(sorted(unknown)))
        selected = [row for row in rows if row["run_accession"] in args.runs]
    sra_dir = args.sra_dir or args.analysis_root / "sra"
    if args.verify:
        failures = verify_sra(selected, locations, sra_dir, args.workers)
        if failures:
            print("SRA verification failed for: {}".format(sorted(failures)), file=sys.stderr)
            return 2
        print("{} SRA archive(s) match the NCBI size and MD5".format(len(selected)))
    if args.convert:
        output_dir.mkdir(parents=True, exist_ok=True)
        shortfall = check_free_space(selected, sra_dir, output_dir, args.keep_sra)
        if shortfall:
            print(shortfall, file=sys.stderr)
            return 2
        for row in sorted(selected, key=lambda item: item["run_accession"]):
            convert_run(row, sra_dir, output_dir, args.threads, args.fastq_dump, args.fastp, args.keep_sra)
    write_nfcore_samplesheet(rows, output_dir, args.analysis_root / "nfcore_samplesheet.csv")
    write_design_sheets(rows, args.analysis_root)
    return 0


if __name__ == "__main__":
    sys.exit(main())
