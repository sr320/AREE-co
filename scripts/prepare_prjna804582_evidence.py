"""Build processed evidence for PRJNA804582 (Saccostrea glomerata, 3 h at 30 C and 15 ppt).

One contrast in each of two tissues, heart and hemocytes: six pools of two female oysters under stress
against six at 22 C and 34 ppt (~ injection + condition; scripts/run_prjna804582_salmon.sh). Half of each
group was injected with the TCAP peptide and half with seawater. Both tissues come from the same oysters, so
the two records share a dependence group. Positive effects are genes higher under stress.

S. glomerata has no public gene models. Reads are quantified against the RefSeq transcripts of its
sister species Saccostrea cuccullata (GCF_032062105.1, RS_2024_01), and the processed tables keep
S. cuccullata GeneIDs; `aree harmonize --mapping
data/mappings/scucc_to_mgigas_orthofinder_v9_unique_targets.tsv` translates them to Magallana gigas.
"""

import argparse
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence, merge_annotations


ANALYSIS_ROOT = Path("data/raw/SGLO_TCAPSTRESS_RNASEQ_PRJNA804582")
ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_032062105.1-RS_2024_01"
MAPPING_EVIDENCE = "sglo_reads_quantified_against_scucc_refseq_transcripts"
COMMON_FLAGS = ["raw_reanalysis", "temperature_exposure", "salinity_exposure", "combined_stressors", "acute_3h_exposure",
                "all_oysters_injected_half_with_tcap_peptide", "pools_of_two_oysters",
                "cross_species_reference=Saccostrea_cuccullata", "orthology_mapped_to_mgigas",
                "dependence_group=PRJNA804582_oysters"]
STUDIES = {tissue: {"study_id": "SGLO_MULTISTRESS_{}_RNASEQ_PRJNA804582".format(tissue.upper()),
                    "sample_comparison": "30C_15ppt_vs_22C_34ppt_3h_{}".format(tissue),
                    "quality_flags": [*COMMON_FLAGS, "tissue={}".format(tissue)]}
           for tissue in ("heart", "hemocyte")}
# Three of the six hemocyte controls fail the outlier rule (they differ from stressed and from other controls);
# all are kept, but the number of significant genes depends on them (fit_checks.tsv).
STUDIES["hemocyte"]["quality_flags"].append("gene_count_depends_on_three_control_libraries")
UNIQUE_TARGET_MAP = Path("data/mappings/scucc_to_mgigas_orthofinder_v9_unique_targets.tsv")


def prepare(tissue, results, gff_path, processed_path, mapping_path, annotation_path):
    spec = STUDIES[tissue]
    return export_deseq2_evidence(
        Path(results), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=spec["sample_comparison"], quality_flags=spec["quality_flags"],
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD, mapping_evidence=MAPPING_EVIDENCE,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--analysis-root", type=Path, default=ANALYSIS_ROOT)
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_032062105.1/genomic.gff.gz"))
    parser.add_argument("--processed-dir", type=Path, default=Path("data/processed"))
    parser.add_argument("--scratch", type=Path, required=True, help="directory for the exact S. cuccullata ID mappings")
    parser.add_argument("--annotations", type=Path, default=Path("reports/analysis/PRJNA804582/refseq_gene_annotations.tsv"))
    args = parser.parse_args()
    args.scratch.mkdir(parents=True, exist_ok=True)
    args.annotations.parent.mkdir(parents=True, exist_ok=True)
    tables = []
    for tissue, spec in STUDIES.items():
        tables.append(args.scratch / "{}_annotations.tsv".format(tissue))
        prepare(tissue, args.analysis_root / "deseq2" / tissue / "stress_vs_control_deseq2_all_genes.tsv", args.gff,
                args.processed_dir / "{}_rnaseq.tsv".format(spec["study_id"]), args.scratch / "{}_map.tsv".format(tissue), tables[-1])
        print("exported {}".format(spec["study_id"]))
    merge_annotations(tables, args.annotations)
