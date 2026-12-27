"""Build processed evidence for the 24 Mytilus galloprovincialis toxicant records (digestive gland).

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

Three of the five QuantSeq 3' tag-seq projects give 11 more records, each treatment against the controls sampled with it
at the end of exposure (the recovery-phase fits stay in the analysis directories). Salmon ran with
--noLengthCorrection and DESeq2 without a transcript-length offset (--tag-seq=yes):

- PRJNA1018856 (Mezzelani et al. 2025): ibuprofen, paroxetine and both (1 ug/L each) for 30 days; 5 v 5 pools of
  3 mussels, one tank per treatment.
- PRJNA1018482 (Bernardini et al. 2025): gemfibrozil, metformin, ramipril, venlafaxine and all four (1 ug/L each)
  for 30 days; 4 v 4 pools of 3 mussels, one tank per treatment.
- PRJNA851736 (Mezzelani et al. 2023): carbamazepine, valsartan and both (0.5 ug/L each) for 14 days; 5 v 5 pools
  of 3 mussels from duplicate tanks.

Two tag-seq projects are fitted but held because expressed SNPs show libraries that are not the animals their
labels say: PRJNA1018444 (Nardi et al. 2026, microplastic mixtures in digestive gland and gill of the same mussels;
two VPM digestive gland libraries from one mussel and two gill-gland pairs that cross treatment labels) and
PRJNA1018470 (Monticelli et al. 2025, cocaine and caffeine; two day-28 cocaine libraries are the same RNA as two
controls). See reports/analysis/<BioProject>/README.md.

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
TAG_SEQ_METHOD = "QuantSeq_3prime_Salmon_2.3.4_noLengthCorrection_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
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

TAG_COMMON = ["raw_reanalysis", "orthology_mapped_to_mgigas", "tag_seq_3prime", "pollutant_exposure_response",
              "shared_control_group", "end_of_exposure"]
TAG_SEQ = {
    # BioProject: (study directory, fit day or tissues, flags, {record code: (fit group, comparison)})
    "PRJNA1018856": ("MGAL_IBU_PAROXETINE_RNASEQ_PRJNA1018856",
                     ["tissue=digestive_gland", "pooled_individuals", "one_tank_per_treatment",
                      "dependence_group=PRJNA1018856_ancona_ibuprofen_paroxetine"],
                     {"IBUPROFEN_D30": ("ibuprofen_d30", "ibuprofen_1ug_per_L_vs_control_day30_digestive_gland"),
                      "PAROXETINE_D30": ("paroxetine_d30", "paroxetine_1ug_per_L_vs_control_day30_digestive_gland"),
                      "IBUPROFEN_PAROXETINE_D30": ("mix_d30",
                                                   "ibuprofen_plus_paroxetine_vs_control_day30_digestive_gland")}),
    "PRJNA1018482": ("MGAL_FOUR_PHARMA_RNASEQ_PRJNA1018482",
                     ["tissue=digestive_gland", "pooled_individuals", "one_tank_per_treatment",
                      "dependence_group=PRJNA1018482_ancona_four_pharmaceuticals"],
                     {"GEMFIBROZIL_D30": ("gemfibrozil_d30", "gemfibrozil_1ug_per_L_vs_control_day30_digestive_gland"),
                      "METFORMIN_D30": ("metformin_d30", "metformin_1ug_per_L_vs_control_day30_digestive_gland"),
                      "RAMIPRIL_D30": ("ramipril_d30", "ramipril_1ug_per_L_vs_control_day30_digestive_gland"),
                      "VENLAFAXINE_D30": ("venlafaxine_d30", "venlafaxine_1ug_per_L_vs_control_day30_digestive_gland"),
                      "FOUR_PHARMA_MIX_D30": ("mix_d30",
                                              "four_pharmaceuticals_mixture_vs_control_day30_digestive_gland")}),
    "PRJNA851736": ("MGAL_CBZ_VALSARTAN_RNASEQ_PRJNA851736",
                    ["tissue=digestive_gland", "pooled_individuals", "duplicate_tanks_unmodelled",
                     "dependence_group=PRJNA851736_ancona_carbamazepine_valsartan"],
                    {"CBZ_D14": ("carbamazepine_d14", "carbamazepine_0.5ug_per_L_vs_control_day14_digestive_gland"),
                     "VALSARTAN_D14": ("valsartan_d14", "valsartan_0.5ug_per_L_vs_control_day14_digestive_gland"),
                     "CBZ_VALSARTAN_D14": ("mix_d14", "carbamazepine_plus_valsartan_vs_control_day14_digestive_gland")}),
}
for _bioproject, (_study_dir, _flags, _records) in TAG_SEQ.items():
    for _code, (_fit, _comparison) in _records.items():
        _extra = []
        if _fit.startswith("mix_"):
            _extra.append("chemical_mixture")
        CONTRASTS["MGAL_{}_RNASEQ_{}".format(_code, _bioproject)] = (
            RAW / _study_dir / "deseq2" / _fit / "{}_vs_ctl_{}_deseq2_all_genes.tsv".format(_fit, _fit.split("_")[-1]),
            _comparison, [*TAG_COMMON, *_flags, *_extra])


def analysis_method(study_id):
    return TAG_SEQ_METHOD if "tag_seq_3prime" in CONTRASTS[study_id][2] else ANALYSIS_METHOD


def prepare(study_id, gff_path, mapping_path, annotation_path, results_path=None, processed_path=None):
    results, comparison, flags = CONTRASTS[study_id]
    processed = processed_path or Path("data/processed/{}_rnaseq.tsv".format(study_id))
    return export_deseq2_evidence(
        Path(results_path or results), Path(gff_path), Path(processed), Path(mapping_path), Path(annotation_path),
        sample_comparison=comparison, quality_flags=flags,
        reference_release=REFERENCE_RELEASE, analysis_method=analysis_method(study_id),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--study", choices=sorted(CONTRASTS), required=True)
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_965363235.1/genomic.gff.gz"))
    parser.add_argument("--mapping", type=Path, required=True, help="Exact M. galloprovincialis ID mapping to write")
    parser.add_argument("--annotations", type=Path, required=True, help="Annotation table for this contrast")
    args = parser.parse_args()
    prepare(args.study, args.gff, args.mapping, args.annotations)
