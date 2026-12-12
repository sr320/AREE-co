"""Build processed evidence for PRJNA559846 (sea louse Caligus rogercresseyi, delousing-drug baths).

The contrast compares adult female lice 24 h after a SEARCH bioassay exposure to their strain's
delousing drug (azamethiphos 8 ppb, deltamethrin 3 ppb or cypermethrin 5 ppb) with unexposed lice of
the same strain, within strain (~ strain + condition), from Núñez-Acuña et al. (2020, Genes
11:857). Strain D is left out by AREE's outlier rule, so the primary fit has 5 strains. Each library is one pool of five females. Reads are quantified against the submitters'
gene models on GCA_013387185.1 (scripts/prepare_crog_reference.py). The processed table keeps FKW44_
locus tags; `aree harmonize --mapping data/mappings/crog_to_mgigas_orthofinder_v6_unique_targets.tsv`
translates them to Magallana gigas GeneIDs. That map (written by --write-unique-target-map) keeps
only one-to-one and one-to-many orthologs whose oyster target no other C. rogercresseyi gene shares.
"""

import argparse
from pathlib import Path

from aree.harmonize.orthologs import write_unique_target_mapping
from aree.raw.crog_genbank import (
    ANALYSIS_METHOD, GENE_ID_PATTERN, MAPPING_EVIDENCE, ORTHOLOG_MAP, REFERENCE_RELEASE, UNIQUE_TARGET_MAP,
    genbank_annotations)
from aree.raw.deseq2_evidence import export_deseq2_evidence


STUDY_ID = "CROG_DELOUSING_RNASEQ_PRJNA559846"
RESULTS = "data/raw/{}/deseq2/exposed/exposed_vs_control_deseq2_all_genes.tsv".format(STUDY_ID)
SAMPLE_COMPARISON = "delousing_drug_exposed_vs_unexposed_within_strain_adult_female"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "pooled_individuals",
                 "drug_differs_between_strains", "fragmentary_gene_models",
                 "one_library_per_strain_and_condition", "tissue=whole_body"]


def prepare(results_path, processed_path, mapping_path, annotation_path):
    return export_deseq2_evidence(
        Path(results_path), None, Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=SAMPLE_COMPARISON, quality_flags=QUALITY_FLAGS,
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
        identifier_pattern=GENE_ID_PATTERN, annotations=genbank_annotations(),
        mapping_evidence=MAPPING_EVIDENCE,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write-unique-target-map", action="store_true",
                        help="write {} from {} and exit".format(UNIQUE_TARGET_MAP, ORTHOLOG_MAP))
    parser.add_argument("--results", type=Path, default=Path(RESULTS))
    parser.add_argument("--processed", type=Path, default=Path("data/processed/{}_rnaseq.tsv".format(STUDY_ID)))
    parser.add_argument("--mapping", type=Path, help="Exact C. rogercresseyi ID mapping to write")
    parser.add_argument("--annotations", type=Path)
    args = parser.parse_args()
    if args.write_unique_target_map:
        rows = write_unique_target_mapping(ORTHOLOG_MAP, UNIQUE_TARGET_MAP)
        print("wrote {} rows to {}".format(rows, UNIQUE_TARGET_MAP))
    else:
        if not (args.mapping and args.annotations):
            parser.error("--mapping and --annotations are required unless --write-unique-target-map is given")
        prepare(args.results, args.processed, args.mapping, args.annotations)
