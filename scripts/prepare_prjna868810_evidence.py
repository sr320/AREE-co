"""Build processed evidence for APLA_STARVATION_RNASEQ_PRJNA868810 (crown-of-thorns starfish stomach).

The record compares the starved with the fed libraries, quantified against the species' own
reference GCF_054643075.1 (RS_2026_08, catalog code aplan). The processed table keeps A. planci
GeneIDs; `aree harmonize --mapping data/mappings/aplan_to_mgigas_orthofinder_v5_unique_targets.tsv`
translates them to Magallana gigas GeneIDs, as for the other A. planci records.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence


STUDY_ID = "APLA_STARVATION_RNASEQ_PRJNA868810"
ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.30.0_DESeq2_1.42.1_unshrunk_effect"
REFERENCE_RELEASE = "GCF_054643075.1-RS_2026_08"
RESULTS = Path("data/raw/APLA_STARVATION_RNASEQ_PRJNA868810/deseq2/starvation/starved_vs_fed_deseq2_all_genes.tsv")
SAMPLE_COMPARISON = "starved_vs_fed_stomach"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "two_control_libraries",
                 "starvation_regime_not_deposited", "tissue=stomach"]


def prepare(results_path, gff_path, processed_path, mapping_path, annotation_path):
    export_deseq2_evidence(
        Path(results_path), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=SAMPLE_COMPARISON, quality_flags=QUALITY_FLAGS,
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_054643075.1/genomic.gff.gz"))
    parser.add_argument("--processed", type=Path, default=Path("data/processed/{}_rnaseq.tsv".format(STUDY_ID)))
    parser.add_argument("--mapping", type=Path, required=True, help="Exact A. planci ID mapping to write")
    parser.add_argument("--annotations", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.results, args.gff, args.processed, args.mapping, args.annotations)
