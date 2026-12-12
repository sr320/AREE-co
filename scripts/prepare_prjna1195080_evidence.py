"""Build processed evidence for PRJNA1195080 (sunflower sea star wasting exposure E2, coelomic fluid).

The contrast compares coelomic fluid of exposed stars sampled at the first sign of wasting (arm
twisting, 3-4 days after exposure) with control stars sampled at day 5 (~ condition), from
experiment E2 of Prentice et al. (2025), which identified Vibrio pectenicida FHCF-3 as a causative
agent. The libraries are rRNA-depleted total-RNA metatranscriptomes; host reads are quantified
against AUGUSTUS gene models on GCA_032158295.1 (scripts/prepare_phel_augustus_reference.py). The
day-0 contrast (exposed against control before any sign) and the paired within-star fits
(exposed_within, control_within) are checks and are not exported.
The processed table keeps PHEL_51C59ZWFD_ gene IDs;
`aree harmonize --mapping data/mappings/phel_to_mgigas_orthofinder_v6_unique_targets.tsv`
translates them to Magallana gigas GeneIDs.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence
from aree.raw.phel_augustus import (
    ANALYSIS_METHOD, GENE_ID_PATTERN, MAPPING_EVIDENCE, REFERENCE_RELEASE, TX2GENE, augustus_annotations)


STUDY_ID = "PHEL_SSWD_RNASEQ_PRJNA1195080"
RESULTS = "data/raw/{}/deseq2/twist/exposed_twist_vs_control_day5_deseq2_all_genes.tsv".format(STUDY_ID)
SAMPLE_COMPARISON = "wasting_exposed_first_sign_vs_day5_control_coelomic_fluid"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "experimental_inoculation",
                 "metatranscriptome_rrna_depleted", "sampling_day_differs_between_groups",
                 "augustus_models_no_utr", "tissue=coelomic_fluid"]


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
    parser.add_argument("--mapping", type=Path, required=True, help="Exact P. helianthoides ID mapping to write")
    parser.add_argument("--annotations", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.results, args.tx2gene, args.processed, args.mapping, args.annotations)
