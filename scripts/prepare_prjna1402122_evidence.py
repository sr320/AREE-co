"""Build processed evidence for the three PRJNA1402122 Artemia franciscana neem records (Farlora et al. 2026).

Each record compares neem kernel extract (NeemAzal technical, nominal ppm in 0.5% DMSO) with
0.5% DMSO controls, three pooled libraries per arm, from PLOS ONE 21:e0348463:

- juveniles (nauplius instar I-II, about 50 per well, 24 h): 200 ppm, the highest dose below the
  24 h LC50 of 292 ppm; 100, 300 and 400 ppm are secondary contrasts;
- adult males and gravid adult females (3 survivors per library, 7 days): 250 ppm, where survival
  did not differ from controls; 500 ppm (over 80% mortality, survivors only) is secondary.

Libraries are quantified against GCF_032884065.1 (RS_2024_06, catalog code afran). The processed
tables keep A. franciscana GeneIDs; `aree harmonize --mapping
data/mappings/afran_to_mgigas_orthofinder_v9_unique_targets.tsv` translates them to Magallana gigas
GeneIDs. That map (written by --write-unique-target-map) keeps only one-to-one and one-to-many
orthologs whose oyster target no other A. franciscana gene shares.
"""

import argparse
from pathlib import Path

from aree.harmonize.orthologs import write_unique_target_mapping
from aree.raw.deseq2_evidence import export_deseq2_evidence


ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_032884065.1-RS_2024_06"
ORTHOLOG_MAP = Path("data/mappings/orthologs/afran_to_mgigas_orthofinder_v9.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/afran_to_mgigas_orthofinder_v9_unique_targets.tsv")
RESULTS_ROOT = "data/raw/AFRA_NEEM_RNASEQ_PRJNA1402122/deseq2"
COMMON_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "pooled_individuals",
                "botanical_pesticide_neem_extract", "nominal_concentration_unmeasured",
                "dmso_solvent_control", "dependence_group=PRJNA1402122_artemia_lab"]
PRIMARY = {
    "juvenile": {
        "study_id": "AFRA_NEEM_JUVENILE_RNASEQ_PRJNA1402122",
        "dose": "neem200ppm",
        "sample_comparison": "neem_extract_200ppm_vs_dmso_control_24h_nauplius",
        "quality_flags": [*COMMON_FLAGS, "dose_below_lc50", "about_50_nauplii_per_pool",
                          "dead_and_abnormal_animals_in_pool", "tissue=whole_larva"],
    },
    "male": {
        "study_id": "AFRA_NEEM_MALE_RNASEQ_PRJNA1402122",
        "dose": "neem250ppm",
        "sample_comparison": "neem_extract_250ppm_vs_dmso_control_7d_adult_male",
        "quality_flags": [*COMMON_FLAGS, "sublethal_dose", "three_survivors_per_pool",
                          "tissue=whole_body"],
    },
    "female": {
        "study_id": "AFRA_NEEM_FEMALE_RNASEQ_PRJNA1402122",
        "dose": "neem250ppm",
        "sample_comparison": "neem_extract_250ppm_vs_dmso_control_7d_gravid_adult_female",
        "quality_flags": [*COMMON_FLAGS, "sublethal_dose", "three_survivors_per_pool",
                          "gravid_females_whole_body_with_brood", "tissue=whole_body"],
    },
}


def results_path(group, dose=None):
    dose = dose or PRIMARY[group]["dose"]
    return Path("{root}/{g}_{d}/{g}_{d}_vs_{g}_control_deseq2_all_genes.tsv".format(root=RESULTS_ROOT, g=group, d=dose))


def prepare(group, results, gff_path, processed_path, mapping_path, annotation_path):
    spec = PRIMARY[group]
    return export_deseq2_evidence(
        Path(results), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=spec["sample_comparison"], quality_flags=spec["quality_flags"],
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write-unique-target-map", action="store_true",
                        help="write {} from {} and exit".format(UNIQUE_TARGET_MAP, ORTHOLOG_MAP))
    parser.add_argument("--group", choices=sorted(PRIMARY))
    parser.add_argument("--results", type=Path, help="DESeq2 all-genes TSV (default: the group's primary contrast)")
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_032884065.1/genomic.gff.gz"))
    parser.add_argument("--processed", type=Path)
    parser.add_argument("--mapping", type=Path, help="Exact A. franciscana ID mapping to write")
    parser.add_argument("--annotations", type=Path)
    args = parser.parse_args()
    if args.write_unique_target_map:
        rows = write_unique_target_mapping(ORTHOLOG_MAP, UNIQUE_TARGET_MAP)
        print("wrote {} rows to {}".format(rows, UNIQUE_TARGET_MAP))
        raise SystemExit
    if not (args.group and args.mapping and args.annotations):
        parser.error("--group, --mapping and --annotations are required")
    processed = args.processed or Path("data/processed/{}_rnaseq.tsv".format(PRIMARY[args.group]["study_id"]))
    prepare(args.group, args.results or results_path(args.group), args.gff, processed, args.mapping, args.annotations)
