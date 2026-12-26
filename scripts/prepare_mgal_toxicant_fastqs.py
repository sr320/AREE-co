#!/usr/bin/env python3
"""Fetch, verify and stage the Mytilus galloprovincialis toxicant RNA-seq libraries, one at a time.

Eight BioProjects, seven from the Padova and Ancona groups, digestive gland (hepatopancreas) unless noted. Three
are full-length libraries:

``glyphosate``  PRJNA561723, Iori et al. 2020 (Environ Res 182:108984). 100 ug/L glyphosate, 100 ug/L AMPA
                or both, against controls, sampled after 7 and 21 days; 6 mussels per group and day,
                single-end 101 bp. Sex is recorded per mussel and is unbalanced (5 of 6 day-21
                controls are male), so the fits carry it as a covariate.
``cbz_ph``      PRJNA611904, Mezzelani et al. 2021 (Environ Int 146:106269). Carbamazepine (1 ug/L) and
                low pH (7.6) in a 2 x 2 design for 28 days in duplicate tanks; 5 libraries per group, each a pool
                of 5 mussels, single-end 101 bp.
``microplastic`` PRJNA1013380, Limonta et al. 2024 (J Hazard Mater 468:133819), University of Siena.
                Microparticles (0.1 mg/L, 21 days) of biodegradable and conventional polymers, virgin (V) or
                incubated in the sea (I), plus CE, against controls; 5 tanks per group, each library an RNA pool
                of 3 mussels from one tank, paired-end 150 bp. CE is virgin cellulose, the
                natural-polymer control (Limonta et al. 2024).

Five are QuantSeq 3' tag-seq, single-end 75 bp, about 6-7M reads per library, so the fits use counts without
a transcript-length offset. Each has an exposure and a pharmaceutical-free recovery sampling unless noted:

``coc_caf``     PRJNA1018470, Monticelli et al. 2025 (Aquat Toxicol 286:107458). Cocaine and caffeine 0.5 ug/L
                each or mixed, days 28 and 42; 4 single mussels per group and day from duplicate tanks.
``ibu_par``     PRJNA1018856, Mezzelani et al. 2025 (Environ Res 284:122239). Ibuprofen and paroxetine 1 ug/L
                each or mixed, days 30 and 44; 5 pools of 3 per group and day, one tank per treatment.
``four_pharma`` PRJNA1018482, Bernardini et al. 2025 (Aquat Toxicol 279:107255). Gemfibrozil, metformin,
                ramipril and venlafaxine 1 ug/L each or mixed, days 30 and 44; pools of 3, one tank per
                treatment. Day follows the BioSample collection date; rep 5 of each group is dated with day 44
                although the paper gives 5 pools per day, so its day is left unresolved.
``cbz_val``     PRJNA851736, Mezzelani et al. 2023 (Sci Total Environ 860:160465). Carbamazepine and valsartan
                0.5 ug/L each or mixed, days 14 and 28; 5 pools of 3 per group and day from duplicate tanks.
``mp_mixture``  PRJNA1018444, Nardi et al. 2026 (J Hazard Mater 517:143740). 14 days of commercial (VPM),
                environmental (EPM) or trawl-rubber (RTR) microplastic mixtures; gills and digestive gland from
                the same 4 mussels per group, so individuals repeat across tissues and fits stay within a tissue.

Group, replicate, day and sex come from the SRA library names and BioSample attributes; the manifest's
``assignment_evidence`` column quotes them. ``--fetch`` downloads the NCBI Open Data ``.sra`` archives and
names each ``<run>.sra`` only once its size and MD5 match NCBI's. ``--convert RUN`` streams one archive to
gzipped FASTQ whose read count must match the manifest. ``--samplesheets`` writes the design sheets and
``--list`` prints run, sample name and layout in processing order.
"""

import argparse
import sys
from pathlib import Path

from aree.raw.fastq import load_run_manifest, sample_name, write_design_samplesheet
from aree.raw.sra import convert_run, convert_single_end_run, fetch_archive, load_locations


STUDIES = {
    "glyphosate": {
        "study_id": "MGAL_GLYPHOSATE_RNASEQ_PRJNA561723",
        "expected": {"{}_d{}".format(group, day): 6 for group in ("ctrl", "gly", "ampa", "mix") for day in (7, 21)},
        "design_columns": ("treatment", "day", "sex", "individual"),
    },
    "cbz_ph": {
        "study_id": "MGAL_CBZ_PH_RNASEQ_PRJNA611904",
        "expected": {"control": 5, "carbamazepine": 5, "low_ph": 5, "carbamazepine_low_ph": 5},
        "design_columns": ("carbamazepine", "ph", "individual"),
    },
    "microplastic": {
        "study_id": "MGAL_MICROPLASTIC_RNASEQ_PRJNA1013380",
        "expected": {group: 5 for group in ("ctrl", "ce", "mbv", "mbi", "pclv", "pcli", "pev", "pei")},
        "design_columns": ("individual",),
    },
    "coc_caf": {
        "study_id": "MGAL_COCAINE_CAFFEINE_RNASEQ_PRJNA1018470",
        "expected": {"{}_d{}".format(g, d): 4 for g in ("ctl", "cocaine", "caffeine", "mix") for d in (28, 42)},
        "tag_seq": True,
        "design_columns": ("treatment", "day", "phase", "individual"),
    },
    "ibu_par": {
        "study_id": "MGAL_IBU_PAROXETINE_RNASEQ_PRJNA1018856",
        "expected": {"{}_d{}".format(g, d): 5 for g in ("ctl", "ibuprofen", "paroxetine", "mix") for d in (30, 44)},
        "tag_seq": True,
        "design_columns": ("treatment", "day", "phase", "individual"),
    },
    "four_pharma": {
        "study_id": "MGAL_FOUR_PHARMA_RNASEQ_PRJNA1018482",
        "expected": {"{}_{}".format(g, d): n for g in ("ctl", "gemfibrozil", "metformin", "ramipril", "venlafaxine", "mix")
                     for d, n in (("d30", 4), ("d44", 5), ("day_unresolved", 1))},
        "tag_seq": True,
        "design_columns": ("treatment", "day", "phase", "individual"),
    },
    "cbz_val": {
        "study_id": "MGAL_CBZ_VALSARTAN_RNASEQ_PRJNA851736",
        "expected": {"{}_d{}".format(g, d): 5 for g in ("ctl", "carbamazepine", "valsartan", "mix") for d in (14, 28)},
        "tag_seq": True,
        "design_columns": ("treatment", "day", "phase", "individual"),
    },
    "mp_mixture": {
        "study_id": "MGAL_MP_MIXTURE_RNASEQ_PRJNA1018444",
        "expected": {"{}_{}".format(g, t): 4 for g in ("ctl", "vpm", "epm", "rtr") for t in ("dg", "gi")},
        "tag_seq": True,
        "design_columns": ("treatment", "tissue", "individual"),
        "individual_unique_within": "tissue",
    },
}


def manifest_paths(study):
    study_id = STUDIES[study]["study_id"]
    return Path("data/manifests/{}_runs.tsv".format(study_id)), Path("data/manifests/{}_sra_locations.tsv".format(study_id))


def load_manifest(study, path=None):
    config = STUDIES[study]
    rows = load_run_manifest(path or manifest_paths(study)[0], config["expected"])
    for row in rows:
        if row["study_id"] != config["study_id"]:
            raise ValueError("{}: wrong study_id {}".format(row["run_accession"], row["study_id"]))
    within = config.get("individual_unique_within")
    keys = {(row[within] if within else "", row["individual"]) for row in rows}
    if len(keys) != len(rows):
        raise ValueError("Each library should come from a different mussel or pool"
                         + (" within each {}".format(within) if within else ""))
    if len({row["layout"] for row in rows}) != 1:
        raise ValueError("Mixed library layouts in {}".format(config["study_id"]))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--study", choices=sorted(STUDIES), required=True)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true", help="download and verify the .sra archives")
    parser.add_argument("--runs", help="comma-separated run accessions: limit --fetch to these runs")
    parser.add_argument("--convert", metavar="RUN", help="stream one verified archive to FASTQ")
    parser.add_argument("--samplesheets", action="store_true", help="write the design sheets")
    parser.add_argument("--list", action="store_true", help="print run, sample name and layout")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--fastq-dump", default="fastq-dump")
    parser.add_argument("--fastp", default="fastp")
    args = parser.parse_args()
    manifest, locations_path = manifest_paths(args.study)
    rows = load_manifest(args.study, manifest)
    locations = load_locations(locations_path)
    if set(locations) != {row["run_accession"] for row in rows}:
        raise ValueError("SRA locations and manifest name different runs")
    sra_dir = args.analysis_root / "sra"
    fastq_dir = args.analysis_root / "fastq"
    for directory in (sra_dir, fastq_dir):
        directory.mkdir(parents=True, exist_ok=True)
    if args.list:
        for row in rows:
            print("{}\t{}\t{}".format(row["run_accession"], sample_name(row), row["layout"]))
    if args.samplesheets:
        write_design_samplesheet(rows, args.analysis_root / "deseq2_samplesheet_all.csv",
                                 extra_columns=STUDIES[args.study]["design_columns"])
    if args.fetch:
        wanted = set(args.runs.split(",")) if args.runs else None
        for row in rows:
            if wanted is None or row["run_accession"] in wanted:
                fetch_archive(row, locations[row["run_accession"]], sra_dir)
    if args.convert:
        row = next(row for row in rows if row["run_accession"] == args.convert)
        if row["layout"] == "single":
            convert_single_end_run(row, sra_dir, fastq_dir, args.threads, args.fastq_dump, args.fastp)
        else:
            convert_run(row, sra_dir, fastq_dir, args.threads, args.fastq_dump, args.fastp, True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
