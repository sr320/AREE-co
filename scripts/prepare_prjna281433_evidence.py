"""Build processed evidence for PRJNA281433 (Saccostrea glomerata fed pyrene and fluoranthene for one week).

One contrast: six wild adult oysters fed PAH-spiked rice flour against six fed solvent-treated flour
(~ condition; scripts/run_prjna281433_salmon.sh). Positive effects are genes higher in PAH oysters.

S. glomerata has no public gene models. Reads are quantified against the RefSeq transcripts of its
sister species Saccostrea cuccullata (GCF_032062105.1, RS_2024_01), and the processed table keeps
S. cuccullata GeneIDs; `aree harmonize --mapping
data/mappings/scucc_to_mgigas_orthofinder_v9_unique_targets.tsv` translates them to Magallana gigas.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence


STUDY_ID = "SGLO_PAH_RNASEQ_PRJNA281433"
ANALYSIS_ROOT = Path("data/raw") / STUDY_ID
ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_032062105.1-RS_2024_01"
MAPPING_EVIDENCE = "sglo_reads_quantified_against_scucc_refseq_transcripts"
SAMPLE_COMPARISON = "pyrene_fluoranthene_diet_vs_solvent_diet_7d"
QUALITY_FLAGS = ["raw_reanalysis", "pollutant_exposure", "cross_species_reference=Saccostrea_cuccullata",
                 "orthology_mapped_to_mgigas", "wild_collected", "lane_partly_confounded_with_treatment",
                 "labels_confirmed_by_ercc_mix", "not_distinguishable_from_shuffled_labels",
                 "tissue=gill_mantle_adductor_gonad_digestive_pool"]
UNIQUE_TARGET_MAP = Path("data/mappings/scucc_to_mgigas_orthofinder_v9_unique_targets.tsv")


def prepare(results, gff_path, processed_path, mapping_path, annotation_path):
    return export_deseq2_evidence(
        Path(results), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=SAMPLE_COMPARISON, quality_flags=QUALITY_FLAGS, reference_release=REFERENCE_RELEASE,
        analysis_method=ANALYSIS_METHOD, mapping_evidence=MAPPING_EVIDENCE,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=ANALYSIS_ROOT / "deseq2/pah/pah_vs_control_deseq2_all_genes.tsv")
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_032062105.1/genomic.gff.gz"))
    parser.add_argument("--processed", type=Path, default=Path("data/processed/{}_rnaseq.tsv".format(STUDY_ID)))
    parser.add_argument("--mapping", type=Path, required=True, help="Scratch path for the exact S. cuccullata ID mapping")
    parser.add_argument("--annotations", type=Path, default=Path("reports/analysis/PRJNA281433/refseq_gene_annotations.tsv"))
    args = parser.parse_args()
    args.annotations.parent.mkdir(parents=True, exist_ok=True)
    args.mapping.parent.mkdir(parents=True, exist_ok=True)
    prepare(args.results, args.gff, args.processed, args.mapping, args.annotations)
    print("exported {}".format(STUDY_ID))
