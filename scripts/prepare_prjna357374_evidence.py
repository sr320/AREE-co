"""Build processed evidence for POCH_HEAT_RNASEQ_PRJNA357374 (ochre sea star tube feet, +3 C).

The record compares each animal's tube feet after 8 days at 15 C with the same animal at ambient
12 C (~ individual + condition; 9 of the 10 individuals, since control_Po8 fails the outlier
rule, see prepare_prjna357374_fastqs.py), quantified against the authors' AUGUSTUS gene
models on GCA_010994315.2 (scripts/prepare_poch_augustus_reference.py). The processed table keeps
POCH_M3ND50_ gene IDs; `aree harmonize --mapping
data/mappings/poch_to_mgigas_orthofinder_v4_unique_targets.tsv` translates them to Magallana gigas
GeneIDs. That map (written by --write-unique-target-map) keeps only one-to-one and one-to-many
orthologs whose oyster target no other P. ochraceus gene shares.

The AUGUSTUS models carry no gene names or products, so the annotation table records only the
model ID.
"""

import argparse
import csv
from pathlib import Path

from aree.harmonize.orthologs import write_unique_target_mapping
from aree.raw.deseq2_evidence import export_deseq2_evidence


STUDY_ID = "POCH_HEAT_RNASEQ_PRJNA357374"
ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.30.0_DESeq2_1.42.1_unshrunk_effect"
REFERENCE_RELEASE = "GCA_010994315.2-AUGUSTUS_doi:10.6071/M3ND50"
GENE_ID_PATTERN = r"POCH_M3ND50_g\d+"
MAPPING_EVIDENCE = "direct_gene_id_from_augustus_tx2gene"
RESULTS = Path("data/raw/POCH_HEAT_RNASEQ_PRJNA357374/deseq2/warming/heat_vs_control_deseq2_all_genes.tsv")
TX2GENE = Path("data/reference/GCA_010994315.2/tx2gene.tsv")
SAMPLE_COMPARISON = "warming_15C_8d_vs_ambient_12C_tube_feet"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "paired_by_individual",
                 "temperature_confounded_with_time_in_captivity", "single_sea_table_system",
                 "augustus_models_no_utr", "one_outlier_individual_excluded", "tissue=tube_feet"]
ORTHOLOG_MAP = Path("data/mappings/orthologs/poch_to_mgigas_orthofinder_v4.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/poch_to_mgigas_orthofinder_v4_unique_targets.tsv")


def augustus_annotations(tx2gene_path):
    """One annotation row per AUGUSTUS gene, keyed by its POCH_M3ND50_ ID."""
    with Path(tx2gene_path).open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        genes = {row[1] for row in reader if row and row[1] != "gene_id"}
    return {
        gene: {
            "feature_id_standardized": gene,
            "gene_symbol": gene.rsplit("_", 1)[-1],
            "description": "AUGUSTUS gene model (no functional annotation)",
            "gene_biotype": "protein_coding",
            "annotation_release": REFERENCE_RELEASE,
        }
        for gene in genes
    }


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
    parser.add_argument("--write-unique-target-map", action="store_true",
                        help="write {} from {} and exit".format(UNIQUE_TARGET_MAP, ORTHOLOG_MAP))
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--tx2gene", type=Path, default=TX2GENE)
    parser.add_argument("--processed", type=Path, default=Path("data/processed/{}_rnaseq.tsv".format(STUDY_ID)))
    parser.add_argument("--mapping", type=Path, help="Exact P. ochraceus ID mapping to write")
    parser.add_argument("--annotations", type=Path)
    args = parser.parse_args()
    if args.write_unique_target_map:
        rows = write_unique_target_mapping(ORTHOLOG_MAP, UNIQUE_TARGET_MAP)
        print("wrote {} rows to {}".format(rows, UNIQUE_TARGET_MAP))
    else:
        if not (args.mapping and args.annotations):
            parser.error("--mapping and --annotations are required unless --write-unique-target-map is given")
        prepare(args.results, args.tx2gene, args.processed, args.mapping, args.annotations)
