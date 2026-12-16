"""Build processed evidence for PRJNA1227433 (Mytilus galloprovincialis hemocytes, V. splendidus bath).

The record's contrast is the hemocyte response 24 h after a waterborne Vibrio splendidus bath against
mussels handled the same way without bacteria (~ condition; scripts/run_prjna1227433_salmon.sh). The
primary fit leaves out the QC outlier vibrio_I2 (3 controls v 2 infected mussels); the 3 v 3 fit and
its leave-one-out refits are kept beside it in the analysis directory. Positive effects are genes
higher after infection.

Libraries are quantified against GCF_965363235.1 (RS_2025_08, catalog code mgall). The processed table
keeps M. galloprovincialis GeneIDs; `aree harmonize --mapping
data/mappings/mgall_to_mgigas_orthofinder_v9_unique_targets.tsv` translates them to Magallana gigas
GeneIDs. That map keeps only orthologs whose oyster target no other M. galloprovincialis gene shares.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence


STUDY_ID = "MGAL_VIBRIO_BATH_RNASEQ_PRJNA1227433"
ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_965363235.1-RS_2025_08"
RESULTS = Path("data/raw/{}/deseq2/vibrio_bath/vibrio_vs_control_deseq2_all_genes.tsv".format(STUDY_ID))
SAMPLE_COMPARISON = "vibrio_splendidus_bath_24h_vs_handled_controls_hemocytes"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "pathogen_challenge_response",
                 "waterborne_bath_exposure", "qc_outlier_excluded=vibrio_I2", "two_v_three_mussels",
                 "dependence_group=PRJNA1227433_mussels", "tissue=hemocytes"]


def prepare(results_path, gff_path, processed_path, mapping_path, annotation_path):
    return export_deseq2_evidence(
        Path(results_path), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=SAMPLE_COMPARISON, quality_flags=QUALITY_FLAGS,
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_965363235.1/genomic.gff.gz"))
    parser.add_argument("--processed", type=Path, default=Path("data/processed/{}_rnaseq.tsv".format(STUDY_ID)))
    parser.add_argument("--mapping", type=Path, required=True, help="Exact M. galloprovincialis ID mapping to write")
    parser.add_argument("--annotations", type=Path, default=Path("reports/analysis/PRJNA1227433/refseq_gene_annotations.tsv"))
    args = parser.parse_args()
    prepare(args.results, args.gff, args.processed, args.mapping, args.annotations)
