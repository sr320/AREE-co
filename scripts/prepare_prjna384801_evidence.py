"""Build processed evidence for PRJNA384801 (Ostrea lurida whole adults, 5 ppt v 33 ppt).

The record's contrast is the whole-oyster response to low salinity (a five-day ramp to 5 ppt, then
four days there) against oysters held at 33-34 ppt, in F2 Olympia oysters of three populations (Marshall, Tomales Bay; Oyster Point and Loch
Lomond, San Francisco Bay) reared in a common garden (~ lane + population + condition;
scripts/run_prjna384801_salmon.sh). The libraries were sequenced on three HiSeq lanes of very
different depth, so lane is blocked; the QC outlier low_salinity_LL5_3 is left out (18 v 17 oysters); the within-population fits are kept beside the primary fit in
the analysis directory. Positive effects are genes higher at 5 ppt.

O. lurida has no annotated genome. Libraries are quantified against the authors' de novo
transcriptome (GEO GSE98355) and contigs are grouped by best DIAMOND blastx hit to Ostrea edulis
RefSeq proteins (GCF_947568905.1, RS_2023_05; scripts/prepare_olur_gse98355_reference.py and
data/mappings/olur_gse98355_to_oedul_diamond_v1.tsv). The processed table keeps O. edulis GeneIDs;
`aree harmonize --mapping data/mappings/oedul_to_mgigas_orthofinder_v9_unique_targets.tsv`
translates them to Magallana gigas GeneIDs.
"""

import argparse
from pathlib import Path

from aree.harmonize.orthologs import write_unique_target_mapping as _write_unique_target_mapping
from aree.raw.deseq2_evidence import export_deseq2_evidence


STUDY_ID = "OLUR_LOWSALINITY_RNASEQ_PRJNA384801"
ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_947568905.1-RS_2023_05"
MAPPING_EVIDENCE = "gse98355_contigs_summed_by_best_diamond_blastx_hit_to_oedul_refseq_protein"
RESULTS = Path("data/raw/{}/deseq2/low_salinity/low_salinity_vs_control_deseq2_all_genes.tsv".format(STUDY_ID))
SAMPLE_COMPARISON = "5ppt_vs_33ppt_whole_oyster_lane_and_population_blocked"
QUALITY_FLAGS = ["raw_reanalysis", "de_novo_transcriptome_reference", "diamond_assigned_to_oedul",
                 "orthology_mapped_to_mgigas", "salinity_exposure", "common_garden_f2",
                 "three_populations_pooled_population_blocked", "sequencing_lane_blocked",
                 "qc_outlier_excluded=low_salinity_LL5_3",
                 "dependence_group=PRJNA384801_oysters", "tissue=whole_organism"]
ORTHOLOG_MAP = Path("data/mappings/orthologs/oedul_to_mgigas_orthofinder_v9.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/oedul_to_mgigas_orthofinder_v9_unique_targets.tsv")


def write_unique_target_mapping(ortholog_map=ORTHOLOG_MAP, output=UNIQUE_TARGET_MAP):
    """Keep the ortholog rows whose M. gigas target no other O. edulis gene shares; return the row count."""
    return _write_unique_target_mapping(ortholog_map, output)


def prepare(results_path, gff_path, processed_path, mapping_path, annotation_path):
    return export_deseq2_evidence(
        Path(results_path), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=SAMPLE_COMPARISON, quality_flags=QUALITY_FLAGS,
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
        mapping_evidence=MAPPING_EVIDENCE,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_947568905.1/genomic.gff.gz"))
    parser.add_argument("--processed", type=Path, default=Path("data/processed/{}_rnaseq.tsv".format(STUDY_ID)))
    parser.add_argument("--mapping", type=Path, help="Exact O. edulis ID mapping to write")
    parser.add_argument("--annotations", type=Path, default=Path("reports/analysis/PRJNA384801/refseq_gene_annotations.tsv"))
    parser.add_argument("--write-unique-target-map", action="store_true",
                        help="instead of exporting, write {} from {}".format(UNIQUE_TARGET_MAP, ORTHOLOG_MAP))
    args = parser.parse_args()
    if args.write_unique_target_map:
        print("{} rows".format(write_unique_target_mapping()))
    elif args.mapping is None:
        parser.error("--mapping is required when exporting")
    else:
        prepare(args.results, args.gff, args.processed, args.mapping, args.annotations)
