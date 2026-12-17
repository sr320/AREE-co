"""Build processed evidence for PRJNA1050756 (Mytilus edulis gill, 25 v 20 C on the day of reaching target).

The record's contrast is the gill response at T1 of mussels warmed from 20 to 25 C against mussels kept
at 20 C, over both sources (~ source + condition, 12 v 12 libraries; scripts/run_prjna1050756_deseq2.sh).
Positive effects are genes higher at 25 C. The single-source fits (6 v 6, one mussel per tank) and the
sensitivity fits are kept beside it in the analysis directory.

Libraries are quantified against GCF_963676685.1 (RS_2025_02, catalog code medul). The processed table
keeps M. edulis GeneIDs; `aree harmonize --mapping
data/mappings/medul_to_mgigas_orthofinder_v9_unique_targets.tsv` translates them to Magallana gigas
GeneIDs. That map keeps only orthologs whose oyster target no other M. edulis gene shares.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence


STUDY_ID = "MEDU_HEAT_RNASEQ_PRJNA1050756"
ANALYSIS_METHOD = "Salmon_2.8.0_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_963676685.1-RS_2025_02"
RESULTS = Path("data/raw/{}/deseq2/T1_both/T25_vs_T20_deseq2_all_genes.tsv".format(STUDY_ID))
SAMPLE_COMPARISON = "25C_vs_20C_at_target_temperature_gill"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "acute_heat_response",
                 "source_blocked", "two_libraries_per_tank_unmodelled", "six_tanks_per_temperature",
                 "dependence_group=PRJNA1050756_dalhousie_heat", "tissue=gill"]


def prepare(results_path, gff_path, processed_path, mapping_path, annotation_path):
    return export_deseq2_evidence(
        Path(results_path), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=SAMPLE_COMPARISON, quality_flags=QUALITY_FLAGS,
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_963676685.1/genomic.gff.gz"))
    parser.add_argument("--processed", type=Path, default=Path("data/processed/{}_rnaseq.tsv".format(STUDY_ID)))
    parser.add_argument("--mapping", type=Path, required=True, help="Exact M. edulis ID mapping to write")
    parser.add_argument("--annotations", type=Path, default=Path("reports/analysis/PRJNA1050756/refseq_gene_annotations.tsv"))
    args = parser.parse_args()
    prepare(args.results, args.gff, args.processed, args.mapping, args.annotations)
