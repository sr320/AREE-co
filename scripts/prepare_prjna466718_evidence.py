"""Build processed evidence for PRJNA466718 (Mytilus galloprovincialis hemocytes, repeated V. splendidus).

The record's contrast is the priming effect: the hemocyte response 24 h after a second V. splendidus
injection minus the response 24 h after the first, each against seawater-injected mussels on the same
schedule, with mussels nested in arm and t0 as each mussel's baseline
(scripts/run_prjna466718_priming_deseq2.R). Positive effects are genes that respond more on
re-exposure; negative effects respond less.

Libraries are quantified against GCF_965363235.1 (RS_2025_08, catalog code mgall). The processed table
keeps M. galloprovincialis GeneIDs; `aree harmonize --mapping
data/mappings/mgall_to_mgigas_orthofinder_v8_unique_targets.tsv` translates them to Magallana gigas
GeneIDs. That map keeps only orthologs whose oyster target no other M. galloprovincialis gene shares.
"""

import argparse
from pathlib import Path

from aree.harmonize.orthologs import write_unique_target_mapping as _write_unique_target_mapping
from aree.raw.deseq2_evidence import export_deseq2_evidence


STUDY_ID = "MGAL_VIBRIO_PRIMING_RNASEQ_PRJNA466718"
ANALYSIS_METHOD = "Salmon_2.8.0_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_965363235.1-RS_2025_08"
RESULTS = Path("data/raw/{}/deseq2/priming/second_vs_first_infection_response_deseq2_all_genes.tsv".format(STUDY_ID))
SAMPLE_COMPARISON = "vibrio_response_after_second_vs_first_injection_hemocytes_vs_seawater_controls"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "pathogen_challenge_response",
                 "priming_repeat_vs_first_exposure", "within_individual_repeated_hemolymph_sampling",
                 "second_dose_10x_first", "sequenced_mussels_selected_for_rna_quality",
                 "three_mussels_per_arm", "dependence_group=PRJNA466718_mussels", "tissue=hemocytes"]
ORTHOLOG_MAP = Path("data/mappings/orthologs/mgall_to_mgigas_orthofinder_v8.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/mgall_to_mgigas_orthofinder_v8_unique_targets.tsv")


def write_unique_target_mapping(ortholog_map=ORTHOLOG_MAP, output=UNIQUE_TARGET_MAP):
    """Keep the ortholog rows whose M. gigas target no other M. galloprovincialis gene shares; return the row count."""
    return _write_unique_target_mapping(ortholog_map, output)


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
    parser.add_argument("--mapping", type=Path, help="Exact M. galloprovincialis ID mapping to write")
    parser.add_argument("--annotations", type=Path)
    parser.add_argument("--write-unique-target-map", action="store_true",
                        help="instead of exporting, write {} from {}".format(UNIQUE_TARGET_MAP, ORTHOLOG_MAP))
    args = parser.parse_args()
    if args.write_unique_target_map:
        print("{} rows".format(write_unique_target_mapping()))
    else:
        if not (args.mapping and args.annotations):
            parser.error("--mapping and --annotations are required to export evidence")
        prepare(args.results, args.gff, args.processed, args.mapping, args.annotations)
