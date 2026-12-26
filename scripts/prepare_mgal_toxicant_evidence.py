"""Build processed evidence for the 13 Mytilus galloprovincialis toxicant records (digestive gland).

One record per treatment, each against the controls sampled with it, from the fits of
scripts/run_mgal_toxicant_deseq2.sh (design sheets with only the two groups):

- PRJNA561723 (Iori et al. 2020): glyphosate, AMPA and their mixture (100 ug/L each) against controls after
  21 days, the end of exposure; 6 v 6 single mussels, ~ sex + condition because sex is unbalanced and
  separates the libraries on PC1. The day-7 fits stay in the analysis directory.
- PRJNA611904 (Mezzelani et al. 2021): carbamazepine (1 ug/L) at pH 8.1, pH 7.6 alone, and both, each against
  controls at pH 8.1 after 28 days; 5 v 5 pools of 5 mussels from duplicate tanks. The carbamazepine-at-low-pH
  against low-pH fit stays in the analysis directory.
- PRJNA1013380 (Limonta et al. 2024): seven microparticle groups (0.1 mg/L for 21 days) against controls; 5 v 5
  RNA pools of 3 mussels, one pool per tank.

Positive effects are genes higher in the treated group. Libraries are quantified with Salmon 2.3.4 against
GCF_965363235.1 (RS_2025_08, catalog code mgall). The processed tables keep M. galloprovincialis GeneIDs;
`aree harmonize --mapping data/mappings/mgall_to_mgigas_orthofinder_v9_unique_targets.tsv` translates them
to Magallana gigas GeneIDs. ``--annotations`` names a scratch file per contrast; the per-BioProject
reports/analysis/<BioProject>/refseq_gene_annotations.tsv files hold their union.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence


ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_965363235.1-RS_2025_08"
RAW = Path("data/raw")
GLYPHOSATE = RAW / "MGAL_GLYPHOSATE_RNASEQ_PRJNA561723" / "deseq2"
CBZ_PH = RAW / "MGAL_CBZ_PH_RNASEQ_PRJNA611904" / "deseq2"
MICROPLASTIC = RAW / "MGAL_MICROPLASTIC_RNASEQ_PRJNA1013380" / "deseq2"
COMMON = ["raw_reanalysis", "orthology_mapped_to_mgigas", "tissue=digestive_gland"]
GLYPHOSATE_FLAGS = [*COMMON, "pollutant_exposure_response", "sex_covariate", "sex_unbalanced_in_controls",
                    "tank_structure_unreported", "shared_control_group",
                    "dependence_group=PRJNA561723_padova_glyphosate"]
CBZ_PH_FLAGS = [*COMMON, "pooled_individuals", "duplicate_tanks_unmodelled", "low_mapping_mitochondrial_rrna",
                "shared_control_group", "dependence_group=PRJNA611904_ancona_carbamazepine_ph"]
MICROPLASTIC_FLAGS = [*COMMON, "pollutant_exposure_response", "pooled_individuals", "one_pool_per_tank",
                      "shared_control_group", "dependence_group=PRJNA1013380_siena_microparticles"]

CONTRASTS = {
    "MGAL_GLYPHOSATE_D21_RNASEQ_PRJNA561723": (
        GLYPHOSATE / "gly_d21" / "gly_d21_vs_ctrl_d21_deseq2_all_genes.tsv",
        "glyphosate_100ug_per_L_vs_control_day21_digestive_gland", GLYPHOSATE_FLAGS),
    "MGAL_AMPA_D21_RNASEQ_PRJNA561723": (
        GLYPHOSATE / "ampa_d21" / "ampa_d21_vs_ctrl_d21_deseq2_all_genes.tsv",
        "AMPA_100ug_per_L_vs_control_day21_digestive_gland", GLYPHOSATE_FLAGS),
    "MGAL_GLYPHOSATE_AMPA_D21_RNASEQ_PRJNA561723": (
        GLYPHOSATE / "mix_d21" / "mix_d21_vs_ctrl_d21_deseq2_all_genes.tsv",
        "glyphosate_plus_AMPA_vs_control_day21_digestive_gland", [*GLYPHOSATE_FLAGS, "chemical_mixture"]),
    "MGAL_CBZ_RNASEQ_PRJNA611904": (
        CBZ_PH / "carbamazepine" / "carbamazepine_vs_control_deseq2_all_genes.tsv",
        "carbamazepine_1ug_per_L_vs_control_pH8.1_day28_digestive_gland",
        [*CBZ_PH_FLAGS, "pollutant_exposure_response"]),
    "MGAL_LOW_PH_RNASEQ_PRJNA611904": (
        CBZ_PH / "low_ph" / "low_ph_vs_control_deseq2_all_genes.tsv",
        "pH7.6_vs_pH8.1_day28_digestive_gland", [*CBZ_PH_FLAGS, "ocean_acidification_response"]),
    "MGAL_CBZ_LOW_PH_RNASEQ_PRJNA611904": (
        CBZ_PH / "carbamazepine_low_ph" / "carbamazepine_low_ph_vs_control_deseq2_all_genes.tsv",
        "carbamazepine_at_pH7.6_vs_control_pH8.1_day28_digestive_gland",
        [*CBZ_PH_FLAGS, "combined_stressors"]),
}
POLYMERS = {
    "ce": "virgin_cellulose", "mbv": "virgin_Mater-Bi", "mbi": "sea_incubated_Mater-Bi",
    "pclv": "virgin_polycaprolactone", "pcli": "sea_incubated_polycaprolactone",
    "pev": "virgin_polyethylene", "pei": "sea_incubated_polyethylene",
}
for _code, _name in POLYMERS.items():
    CONTRASTS["MGAL_MP_{}_RNASEQ_PRJNA1013380".format(_code.upper())] = (
        MICROPLASTIC / _code / "{}_vs_ctrl_deseq2_all_genes.tsv".format(_code),
        "{}_microparticles_0.1mg_per_L_vs_control_day21_digestive_gland".format(_name), MICROPLASTIC_FLAGS)


def prepare(study_id, gff_path, mapping_path, annotation_path, results_path=None, processed_path=None):
    results, comparison, flags = CONTRASTS[study_id]
    processed = processed_path or Path("data/processed/{}_rnaseq.tsv".format(study_id))
    return export_deseq2_evidence(
        Path(results_path or results), Path(gff_path), Path(processed), Path(mapping_path), Path(annotation_path),
        sample_comparison=comparison, quality_flags=flags,
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--study", choices=sorted(CONTRASTS), required=True)
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_965363235.1/genomic.gff.gz"))
    parser.add_argument("--mapping", type=Path, required=True, help="Exact M. galloprovincialis ID mapping to write")
    parser.add_argument("--annotations", type=Path, required=True, help="Annotation table for this contrast")
    args = parser.parse_args()
    prepare(args.study, args.gff, args.mapping, args.annotations)
