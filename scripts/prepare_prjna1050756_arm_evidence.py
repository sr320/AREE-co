"""Build processed evidence for the two PRJNA1050756 arms outside the primary contrast (Clarke et al. 2025).

Both compare blue mussel (Mytilus edulis) gill with mussels kept at 20 C, ~ source + condition over the
Nova Scotia and Prince Edward Island sources (scripts/run_prjna1050756_other_arms_deseq2.sh):

- MEDU_HEAT_34D_RNASEQ_PRJNA1050756: 25 v 20 C at T2, 34 days after the tanks reached target (12 v 10;
  NS20T2_S49 is left out because it fails the outlier rule and its expressed SNPs set it apart).
- MEDU_HEAT_30C_RNASEQ_PRJNA1050756: 30 v 20 C at T1, the day the tanks reached target (11 v 12). Its 20 C
  mussels are the controls of the primary record MEDU_HEAT_RNASEQ_PRJNA1050756.

Positive effects are genes higher at the warmer temperature. These libraries were quantified with Salmon 2.3.4
against the current decoy index of GCF_963676685.1 (RS_2025_02, catalog code medul); the primary record used
Salmon 2.8.0 against an earlier build of the same index. The processed tables keep M. edulis GeneIDs;
`aree harmonize --mapping data/mappings/medul_to_mgigas_orthofinder_v9_unique_targets.tsv` translates them to
Magallana gigas GeneIDs.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence


ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_963676685.1-RS_2025_02"
RESULTS_ROOT = Path("data/raw/MEDU_HEAT_RNASEQ_PRJNA1050756/deseq2_other_arms")
COMMON_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "temperature_exposure", "source_blocked",
                "two_libraries_per_tank_unmodelled", "six_tanks_per_temperature",
                "dependence_group=PRJNA1050756_dalhousie_heat", "tissue=gill"]
ARMS = {
    "34d": {
        "study_id": "MEDU_HEAT_34D_RNASEQ_PRJNA1050756",
        "results": RESULTS_ROOT / "T2_both_without_S49" / "T25_vs_T20_deseq2_all_genes.tsv",
        "sample_comparison": "25C_vs_20C_after_34_days_gill",
        "quality_flags": [*COMMON_FLAGS, "chronic_heat_exposure", "survivors_sampled",
                          "outlier_library_removed", "mapping_rate_confounded_with_temperature"],
    },
    "30c": {
        "study_id": "MEDU_HEAT_30C_RNASEQ_PRJNA1050756",
        "results": RESULTS_ROOT / "T1_30_both" / "T30_vs_T20_deseq2_all_genes.tsv",
        "sample_comparison": "30C_vs_20C_at_target_temperature_gill",
        "quality_flags": [*COMMON_FLAGS, "acute_heat_response", "near_lethal_temperature",
                          "shared_control_group"],
    },
}


def prepare(arm, gff_path, mapping_path, annotation_path, results_path=None, processed_path=None):
    spec = ARMS[arm]
    processed = processed_path or Path("data/processed/{}_rnaseq.tsv".format(spec["study_id"]))
    return export_deseq2_evidence(
        Path(results_path or spec["results"]), Path(gff_path), Path(processed), Path(mapping_path),
        Path(annotation_path), sample_comparison=spec["sample_comparison"], quality_flags=spec["quality_flags"],
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--arm", choices=sorted(ARMS), required=True)
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_963676685.1/genomic.gff.gz"))
    parser.add_argument("--mapping", type=Path, required=True, help="Exact M. edulis ID mapping to write")
    parser.add_argument("--annotations", type=Path, default=Path("reports/analysis/PRJNA1050756/refseq_gene_annotations.tsv"))
    args = parser.parse_args()
    prepare(args.arm, args.gff, args.mapping, args.annotations)
