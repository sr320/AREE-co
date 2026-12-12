"""Build processed evidence for the three PRJNA1416491 Acanthaster planci cold records (one per tissue).

Each record compares 4 starved animals held at low temperature with 4 held at normal temperature,
quantified against the species' own reference GCF_054643075.1 (RS_2026_08, catalog code aplan).
Expressed-SNP genotypes show that replicate n is the same animal in digestive gland, stomach and
tube feet, so the three records share the dependence group PRJNA1416491_animals.

The processed tables keep A. planci GeneIDs; `aree harmonize --mapping
data/mappings/aplan_to_mgigas_orthofinder_v6_unique_targets.tsv` translates them to Magallana gigas
GeneIDs. That map (written by --write-unique-target-map) keeps only one-to-one and one-to-many
orthologs whose oyster target no other A. planci gene shares, so each oyster gene carries at most
one effect per record; other genes stay as unresolved A. planci IDs.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence
from aree.harmonize.orthologs import write_unique_target_mapping


ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.30.0_DESeq2_1.42.1_unshrunk_effect"
REFERENCE_RELEASE = "GCF_054643075.1-RS_2026_08"
ORTHOLOG_MAP = Path("data/mappings/orthologs/aplan_to_mgigas_orthofinder_v6.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/aplan_to_mgigas_orthofinder_v6_unique_targets.tsv")
RESULTS_ROOT = "data/raw/APLA_COLDSTARV_RNASEQ_PRJNA1416491/deseq2"
COMMON_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "starved_both_arms",
                "temperatures_not_deposited", "dependence_group=PRJNA1416491_animals"]
TISSUE_CODES = {"digestive_gland": "DIGESTIVE", "stomach": "STOMACH", "tube_feet": "TUBEFEET"}
CONTRASTS = {
    tissue: {
        "study_id": "APLA_COLDSTARV_{}_RNASEQ_PRJNA1416491".format(code),
        "results": "{root}/{t}_cold/{t}_low_vs_{t}_normal_deseq2_all_genes.tsv".format(root=RESULTS_ROOT, t=tissue),
        "sample_comparison": "low_vs_normal_temperature_starved_{}".format(tissue),
        "quality_flags": [*COMMON_FLAGS, "tissue={}".format(tissue)],
    }
    for tissue, code in TISSUE_CODES.items()
}


def prepare(contrast, results_path, gff_path, processed_path, mapping_path, annotation_path):
    spec = CONTRASTS[contrast]
    export_deseq2_evidence(
        Path(results_path), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=spec["sample_comparison"], quality_flags=spec["quality_flags"],
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write-unique-target-map", action="store_true",
                        help="write {} from {} and exit".format(UNIQUE_TARGET_MAP, ORTHOLOG_MAP))
    parser.add_argument("--contrast", choices=sorted(CONTRASTS))
    parser.add_argument("--results", type=Path, help="DESeq2 all-genes TSV (default: the contrast's own)")
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_054643075.1/genomic.gff.gz"))
    parser.add_argument("--processed", type=Path)
    parser.add_argument("--mapping", type=Path, help="Exact A. planci ID mapping to write")
    parser.add_argument("--annotations", type=Path)
    args = parser.parse_args()
    if args.write_unique_target_map:
        rows = write_unique_target_mapping(ORTHOLOG_MAP, UNIQUE_TARGET_MAP)
        print("wrote {} rows to {}".format(rows, UNIQUE_TARGET_MAP))
        raise SystemExit
    if not (args.contrast and args.processed and args.mapping and args.annotations):
        parser.error("--contrast, --processed, --mapping and --annotations are required")
    prepare(args.contrast, args.results or CONTRASTS[args.contrast]["results"], args.gff,
            args.processed, args.mapping, args.annotations)
