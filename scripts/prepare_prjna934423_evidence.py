"""Build processed evidence for PRJNA934423 (ochre sea star wasting, epidermal biopsies).

The contrast compares epidermal biopsies taken while a star was wasting with biopsies taken while
it was asymptomatic, within star (~ individual + condition, the authors' model). Disease state
labels come from Pespeni & Lloyd 2023 Table S1. Libraries are quantified against the authors'
AUGUSTUS gene models on GCA_010994315.2 (scripts/prepare_poch_augustus_reference.py). The processed
table keeps POCH_M3ND50_ gene IDs;
`aree harmonize --mapping data/mappings/poch_to_mgigas_orthofinder_v9_unique_targets.tsv`
translates them to Magallana gigas GeneIDs.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence
from aree.raw.poch_augustus import (
    ANALYSIS_METHOD, GENE_ID_PATTERN, MAPPING_EVIDENCE, REFERENCE_RELEASE, TX2GENE, augustus_annotations)


STUDY_ID = "POCH_SSWD_RNASEQ_PRJNA934423"
RESULTS = "data/raw/{}/deseq2/wasting/symptomatic_vs_asymptomatic_deseq2_all_genes.tsv".format(STUDY_ID)
SAMPLE_COMPARISON = "wasting_symptomatic_vs_asymptomatic_epidermis_within_individual"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "observational_lab_disease_progression",
                 "within_individual_repeated_biopsies", "disease_state_confounded_with_time_in_captivity",
                 "augustus_models_no_utr", "not_distinguishable_from_shuffled_labels", "tissue=epidermis"]


def prepare(results_path, tx2gene_path, processed_path, mapping_path, annotation_path):
    return export_deseq2_evidence(
        Path(results_path), None, Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=SAMPLE_COMPARISON, quality_flags=QUALITY_FLAGS,
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
        identifier_pattern=GENE_ID_PATTERN, annotations=augustus_annotations(tx2gene_path),
        mapping_evidence=MAPPING_EVIDENCE,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=Path(RESULTS))
    parser.add_argument("--tx2gene", type=Path, default=TX2GENE)
    parser.add_argument("--processed", type=Path, default=Path("data/processed/{}_rnaseq.tsv".format(STUDY_ID)))
    parser.add_argument("--mapping", type=Path, required=True, help="Exact P. ochraceus ID mapping to write")
    parser.add_argument("--annotations", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.results, args.tx2gene, args.processed, args.mapping, args.annotations)
