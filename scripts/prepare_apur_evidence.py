"""Build processed evidence for the two Argopecten purpuratus records, quantified against A. irradians.

Both studies were cross-mapped to the bay scallop reference GCF_041381155.1 (RS_2024_10, catalog code
airra). The processed tables keep A. irradians GeneIDs; `aree harmonize --mapping data/mappings/airra_to_mgigas_orthofinder_v3_unique_targets.tsv`
then translates them to Magallana gigas GeneIDs. That map (written by --write-unique-target-map) keeps
only one-to-one and one-to-many orthologs, so each oyster gene carries at most one effect per study;
other genes stay as unresolved A. irradians IDs.
"""

import argparse
import csv
from collections import Counter
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence


ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.30.0_DESeq2_1.42.1_unshrunk_effect"
REFERENCE_RELEASE = "GCF_041381155.1-RS_2024_10"
COMMON_FLAGS = ["raw_reanalysis", "cross_species_reference_airra", "orthology_mapped_to_mgigas"]
CONTRASTS = {
    # Flask pools within a family are near-identical, so flasks are summed per family and the record
    # tests the independent units: 2 resistant against 2 susceptible families (each class one sire).
    "resistance_0h_by_family": {
        "study_id": "APUR_VIBRIO_RESIST_RNASEQ_PRJNA891447",
        "results": "data/raw/APUR_VIBRIO_RESIST_RNASEQ_PRJNA891447/deseq2/resistance_0h_by_family/"
                   "resistant_0h_vs_susceptible_0h_deseq2_all_genes.tsv",
        "sample_comparison": "resistant_vs_susceptible_families_uninfected_larvae",
        "quality_flags": [*COMMON_FLAGS, "family_level_replication", "flasks_summed_per_family",
                          "resistance_confounded_with_sire", "dependence_group=PRJNA891447_families"],
    },
    # Primary hemocyte contrast; gill is excluded for uneven rRNA content, digestive gland is not exported.
    "hemocytes_vibrio": {
        "study_id": "APUR_VSPLENDIDUS_RNASEQ_PRJNA494400",
        "results": "data/raw/APUR_VSPLENDIDUS_RNASEQ_PRJNA494400/deseq2/hemocytes_vibrio/"
                   "hemocytes_vs_vs_hemocytes_fsw_deseq2_all_genes.tsv",
        "sample_comparison": "vibrio_splendidus_vs_seawater_injection_hemocytes",
        "quality_flags": [*COMMON_FLAGS, "pathogen_challenge_response", "two_libraries_per_group",
                          "injection_response_partly_shared", "dependence_group=PRJNA494400_animals"],
    },
}


ORTHOLOG_MAP = Path("data/mappings/orthologs/airra_to_mgigas_orthofinder_v3.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/airra_to_mgigas_orthofinder_v3_unique_targets.tsv")
# Many-to-one and inferred (M:N) rows send several scallop genes to one oyster gene, which would give a
# study two effects for one feature. One-to-many rows take the lowest M. gigas GeneID of their
# orthologue, and in large orthogroups separate scallop genes can land on the same one; those are dropped.
UNIQUE_TARGET_CONFIDENCE = ("one-to-one ortholog", "one-to-many ortholog")


def write_unique_target_mapping(ortholog_map=ORTHOLOG_MAP, output=UNIQUE_TARGET_MAP):
    """Keep the ortholog rows whose M. gigas target no other A. irradians gene shares; return the row count."""
    with Path(ortholog_map).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames
        rows = [row for row in reader if row["mapping_confidence"] in UNIQUE_TARGET_CONFIDENCE]
    counts = Counter(row["feature_id_standardized"] for row in rows)
    rows = [row for row in rows if counts[row["feature_id_standardized"]] == 1]
    with Path(output).open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def prepare(contrast, results_path, gff_path, processed_path, mapping_path, annotation_path):
    spec = CONTRASTS[contrast]
    export_deseq2_evidence(
        Path(results_path), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=spec["sample_comparison"], quality_flags=spec["quality_flags"],
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-unique-target-map", action="store_true",
                        help="write {} from {} and exit".format(UNIQUE_TARGET_MAP, ORTHOLOG_MAP))
    parser.add_argument("--contrast", choices=sorted(CONTRASTS))
    parser.add_argument("--results", type=Path, help="DESeq2 all-genes TSV (default: the contrast's own)")
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_041381155.1/genomic.gff.gz"))
    parser.add_argument("--processed", type=Path)
    parser.add_argument("--mapping", type=Path, help="Exact A. irradians ID mapping to write")
    parser.add_argument("--annotations", type=Path)
    args = parser.parse_args()
    if args.write_unique_target_map:
        print("wrote {} rows to {}".format(write_unique_target_mapping(), UNIQUE_TARGET_MAP))
        raise SystemExit
    if not (args.contrast and args.processed and args.mapping and args.annotations):
        parser.error("--contrast, --processed, --mapping and --annotations are required")
    prepare(args.contrast, args.results or CONTRASTS[args.contrast]["results"], args.gff,
            args.processed, args.mapping, args.annotations)
