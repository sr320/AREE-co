"""Build processed evidence for APLA_CAPTIVITY_RNASEQ_PRJNA821257 (crown-of-thorns starfish coelomocytes).

The record compares the 8 captive animals at day 30 with the 13 summer wild animals, quantified as
35 bp single-end CEL-Seq2 3' tag reads against the species' own reference GCF_054643075.1
(RS_2026_08, catalog code aplan). The day 0 and day 15 fits are kept beside it in the DESeq2
output directory as supporting contrasts; they share both the wild arm and the captive animals with
this record, so they are not harmonized as records of their own.

The processed table keeps A. planci GeneIDs; `aree harmonize --mapping
data/mappings/aplan_to_mgigas_orthofinder_v4_unique_targets.tsv` translates them to Magallana gigas
GeneIDs, as for the PRJNA1416491 records.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence


STUDY_ID = "APLA_CAPTIVITY_RNASEQ_PRJNA821257"
ANALYSIS_METHOD = "Salmon_2.3.4_noLengthCorrection_tximport_1.30.0_DESeq2_1.42.1_tagseq_counts_unshrunk_effect"
REFERENCE_RELEASE = "GCF_054643075.1-RS_2026_08"
RESULTS = Path("data/raw/APLA_CAPTIVITY_RNASEQ_PRJNA821257/deseq2/captive_day30/"
               "captive_day30_vs_wild_summer_deseq2_all_genes.tsv")
SAMPLE_COMPARISON = "captive_day30_vs_wild_summer_coelomocytes"
QUALITY_FLAGS = ["raw_reanalysis", "orthology_mapped_to_mgigas", "celseq2_3prime_tag_single_end",
                 "site_and_date_confounded_with_captivity", "fed_and_unfed_pooled", "tissue=coelomocytes"]


def prepare(results_path, gff_path, processed_path, mapping_path, annotation_path):
    export_deseq2_evidence(
        Path(results_path), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=SAMPLE_COMPARISON, quality_flags=QUALITY_FLAGS,
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_054643075.1/genomic.gff.gz"))
    parser.add_argument("--processed", type=Path, default=Path("data/processed/{}_rnaseq.tsv".format(STUDY_ID)))
    parser.add_argument("--mapping", type=Path, required=True, help="Exact A. planci ID mapping to write")
    parser.add_argument("--annotations", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.results, args.gff, args.processed, args.mapping, args.annotations)
