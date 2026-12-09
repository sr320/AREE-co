"""Build processed evidence for PRJNA1440140 (sunflower sea star wasting challenge, coelomocytes).

The contrast compares coelomocytes of stars injected with raw tissue homogenate from a wasting star
(later shown to carry Vibrio pectenicida) with stars injected with the same homogenate heat-killed,
with trial and age class blocked (~ cohort + condition; 12 exposed v 13 control stars after three QC
outliers are left out). Libraries are quantified
against AUGUSTUS gene models on GCA_032158295.1 (scripts/prepare_phel_augustus_reference.py). The
processed table keeps PHEL_51C59ZWFD_ gene IDs;
`aree harmonize --mapping data/mappings/phel_to_mgigas_orthofinder_v5_unique_targets.tsv`
translates them to Magallana gigas GeneIDs.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence
from aree.raw.phel_augustus import (
    ANALYSIS_METHOD, GENE_ID_PATTERN, MAPPING_EVIDENCE, REFERENCE_RELEASE, TX2GENE, augustus_annotations)


STUDY_ID = "PHEL_SSWD_RNASEQ_PRJNA1440140"
RESULTS = "data/raw/{}/deseq2/exposure/exposed_vs_control_deseq2_all_genes.tsv".format(STUDY_ID)
SAMPLE_COMPARISON = "wasting_homogenate_exposed_vs_heat_killed_control_coelomocytes"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "experimental_inoculation",
                 "trial_and_age_class_blocked", "sampled_at_first_arm_drop_not_fixed_time",
                 "augustus_models_no_utr", "tissue=coelomocytes"]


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
