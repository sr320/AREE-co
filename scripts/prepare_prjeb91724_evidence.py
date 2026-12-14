"""Build processed evidence for PRJEB91724 (Mytilus spp. gill, ship noise then V. splendidus).

The record's contrast is the cross-stress priming effect: the gill response to a 24 h V. splendidus
bath in mussels kept 7 d with ship-noise playback, minus the response in mussels kept with a silent
speaker (the noise:vibrio interaction of ~ noise + vibrio + noise:vibrio,
scripts/run_prjeb91724_noise_vibrio_deseq2.R, experiment e1 = E-MTAB-15323). Positive effects are
genes that respond more after noise; negative effects respond less.

Libraries are quantified against GCF_963676685.1 (RS_2025_02, catalog code medul). The processed
table keeps M. edulis GeneIDs; `aree harmonize --mapping
data/mappings/medul_to_mgigas_orthofinder_v6_unique_targets.tsv` translates them to Magallana gigas
GeneIDs. That map keeps only orthologs whose oyster target no other M. edulis gene shares.
"""

import argparse
from pathlib import Path

from aree.harmonize.orthologs import write_unique_target_mapping as _write_unique_target_mapping
from aree.raw.deseq2_evidence import export_deseq2_evidence


STUDY_ID = "MEDU_NOISE_VIBRIO_RNASEQ_PRJEB91724"
ANALYSIS_METHOD = "Salmon_2.8.0_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_963676685.1-RS_2025_02"
RESULTS = Path("data/raw/{}/deseq2/noise_vibrio_e1/vibrio_response_after_noise_vs_silent_deseq2_all_genes.tsv".format(STUDY_ID))
SAMPLE_COMPARISON = "vibrio_response_after_7d_ship_noise_vs_silent_tank_gill"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "pathogen_challenge_response",
                 "priming_cross_stress", "prime=anthropogenic_noise", "one_tank_per_treatment_cell",
                 "hybrid_mytilus_on_medulis_reference", "low_dose_nonpathogenic_vibrio",
                 "six_mussels_per_cell", "dependence_group=PRJEB91724_roslin_noise", "tissue=gill"]
ORTHOLOG_MAP = Path("data/mappings/orthologs/medul_to_mgigas_orthofinder_v6.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/medul_to_mgigas_orthofinder_v6_unique_targets.tsv")


def write_unique_target_mapping(ortholog_map=ORTHOLOG_MAP, output=UNIQUE_TARGET_MAP):
    """Keep the ortholog rows whose M. gigas target no other M. edulis gene shares; return the row count."""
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
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_963676685.1/genomic.gff.gz"))
    parser.add_argument("--processed", type=Path, default=Path("data/processed/{}_rnaseq.tsv".format(STUDY_ID)))
    parser.add_argument("--mapping", type=Path, help="Exact M. edulis ID mapping to write")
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
