"""Build processed evidence for the three PRJNA603587 ochre sea star wasting records (one per tissue).

Each record compares wasting-symptomatic with asymptomatic wild Pisaster ochraceus within one tissue
(~ condition; dermis 2 v 14 animals, pyloric caecum 2 v 15, tube feet 3 v 14), quantified against
the authors' AUGUSTUS gene models on GCA_010994315.2 (scripts/prepare_poch_augustus_reference.py).
Expressed-SNP genotypes show that the three tissues of each animal come from it, so the records
share the dependence group PRJNA603587_animals. The processed tables keep POCH_M3ND50_ gene IDs;
`aree harmonize --mapping data/mappings/poch_to_mgigas_orthofinder_v9_unique_targets.tsv`
translates them to Magallana gigas GeneIDs.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence
from aree.raw.poch_augustus import (
    ANALYSIS_METHOD, GENE_ID_PATTERN, MAPPING_EVIDENCE, REFERENCE_RELEASE, TX2GENE, augustus_annotations)


RESULTS_ROOT = "data/raw/POCH_SSWD_RNASEQ_PRJNA603587/deseq2"
COMMON_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "observational_field_disease_status",
                "symptomatic_animals_confounded_with_site_and_batch", "augustus_models_no_utr",
                "dependence_group=PRJNA603587_animals"]
# scripts/check_label_shuffles.R: 7 of 40 groups of three asymptomatic libraries give as many genes as the true labels.
TISSUE_FLAGS = {"tube_feet": ["borderline_against_shuffled_labels"]}
TISSUE_CODES = {"dermis": "DERMIS", "pyloric_caecum": "PYLORIC", "tube_feet": "TUBEFEET"}
CONTRASTS = {
    tissue: {
        "study_id": "POCH_SSWD_{}_RNASEQ_PRJNA603587".format(code),
        "results": "{}/{}_wasting/symptomatic_vs_asymptomatic_deseq2_all_genes.tsv".format(RESULTS_ROOT, tissue),
        "sample_comparison": "wasting_symptomatic_vs_asymptomatic_{}".format(tissue),
        "quality_flags": [*COMMON_FLAGS, *TISSUE_FLAGS.get(tissue, []), "tissue={}".format(tissue)],
    }
    for tissue, code in TISSUE_CODES.items()
}


def prepare(contrast, results_path, tx2gene_path, processed_path, mapping_path, annotation_path):
    spec = CONTRASTS[contrast]
    return export_deseq2_evidence(
        Path(results_path), None, Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=spec["sample_comparison"], quality_flags=spec["quality_flags"],
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
        identifier_pattern=GENE_ID_PATTERN, annotations=augustus_annotations(tx2gene_path),
        mapping_evidence=MAPPING_EVIDENCE,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--contrast", choices=sorted(CONTRASTS), required=True)
    parser.add_argument("--results", type=Path, help="DESeq2 all-genes TSV (default: the contrast's own)")
    parser.add_argument("--tx2gene", type=Path, default=TX2GENE)
    parser.add_argument("--processed", type=Path, help="default: data/processed/<study_id>_rnaseq.tsv")
    parser.add_argument("--mapping", type=Path, required=True, help="Exact P. ochraceus ID mapping to write")
    parser.add_argument("--annotations", type=Path, required=True)
    args = parser.parse_args()
    spec = CONTRASTS[args.contrast]
    prepare(args.contrast, args.results or spec["results"], args.tx2gene,
            args.processed or Path("data/processed/{}_rnaseq.tsv".format(spec["study_id"])),
            args.mapping, args.annotations)
