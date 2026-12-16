"""Build processed evidence for PRJNA289038 (Saccostrea glomerata, one week of low salinity, heat or both).

Three records share one control group (22 C, 33 ppt; six wild adult oysters): low salinity (22 C,
10 ppt), heat (30 C, 33 ppt) and both together (30 C, 15 ppt). Each is fitted against the controls
on its own (~ condition; scripts/run_prjna289038_salmon.sh). Their errors are correlated through the
controls, so they carry one dependence group. The combined treatment is milder in salinity than the
low-salinity one (15 v 10 ppt), so the three do not form a factorial and no interaction is tested.
Positive effects are genes higher in the treated oysters.

S. glomerata has no public gene models. Reads are quantified against the RefSeq transcripts of its
sister species Saccostrea cuccullata (GCF_032062105.1, RS_2024_01), and the processed tables keep
S. cuccullata GeneIDs; `aree harmonize --mapping
data/mappings/scucc_to_mgigas_orthofinder_v9_unique_targets.tsv` translates them to Magallana gigas.
"""

import argparse
from pathlib import Path

from aree.harmonize.orthologs import write_unique_target_mapping as _write_unique_target_mapping
from aree.raw.deseq2_evidence import export_deseq2_evidence


BIOPROJECT = "PRJNA289038"
ANALYSIS_ROOT = Path("data/raw/SGLO_SALINITYHEAT_RNASEQ_PRJNA289038")
ANALYSIS_METHOD = "Salmon_2.3.4_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
REFERENCE_RELEASE = "GCF_032062105.1-RS_2024_01"
MAPPING_EVIDENCE = "sglo_reads_quantified_against_scucc_refseq_transcripts"
COMMON_FLAGS = ["raw_reanalysis", "cross_species_reference=Saccostrea_cuccullata", "orthology_mapped_to_mgigas",
                "wild_collected", "shared_control_group", "dependence_group=PRJNA289038_controls",
                "tissue=gill_mantle_adductor_digestive_pool"]
# study ID -> (treatment, sample comparison, extra quality flags)
CONTRASTS = {
    "SGLO_LOWSALINITY_RNASEQ_PRJNA289038": (
        "low_salinity", "10ppt_22C_vs_33ppt_22C_7d", ["salinity_exposure"]),
    "SGLO_HEAT_RNASEQ_PRJNA289038": (
        "heat", "30C_33ppt_vs_22C_33ppt_7d", ["temperature_exposure"]),
    "SGLO_MULTISTRESS_RNASEQ_PRJNA289038": (
        "heat_low_salinity", "30C_15ppt_vs_22C_33ppt_7d",
        ["temperature_exposure", "salinity_exposure", "combined_stressors", "survivors_only_30.8pct_mortality"]),
}
ORTHOLOG_MAP = Path("data/mappings/orthologs/scucc_to_mgigas_orthofinder_v9.tsv")
UNIQUE_TARGET_MAP = Path("data/mappings/scucc_to_mgigas_orthofinder_v9_unique_targets.tsv")


def write_unique_target_mapping(ortholog_map=ORTHOLOG_MAP, output=UNIQUE_TARGET_MAP):
    """Keep the ortholog rows whose M. gigas target no other S. cuccullata gene shares; return the row count."""
    return _write_unique_target_mapping(ortholog_map, output)


def results_path(treatment, root=ANALYSIS_ROOT):
    return root / "deseq2" / treatment / "{}_vs_control_deseq2_all_genes.tsv".format(treatment)


def prepare(study_id, results, gff_path, processed_path, mapping_path, annotation_path):
    _, comparison, flags = CONTRASTS[study_id]
    return export_deseq2_evidence(
        Path(results), Path(gff_path), Path(processed_path), Path(mapping_path), Path(annotation_path),
        sample_comparison=comparison, quality_flags=COMMON_FLAGS[:1] + flags + COMMON_FLAGS[1:],
        reference_release=REFERENCE_RELEASE, analysis_method=ANALYSIS_METHOD, mapping_evidence=MAPPING_EVIDENCE,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--analysis-root", type=Path, default=ANALYSIS_ROOT)
    parser.add_argument("--gff", type=Path, default=Path("data/reference/GCF_032062105.1/genomic.gff.gz"))
    parser.add_argument("--mapping-dir", type=Path, help="Scratch directory for the exact S. cuccullata ID mappings")
    parser.add_argument("--annotations", type=Path, default=Path("reports/analysis/PRJNA289038/refseq_gene_annotations.tsv"))
    parser.add_argument("--write-unique-target-map", action="store_true",
                        help="instead of exporting, write {} from {}".format(UNIQUE_TARGET_MAP, ORTHOLOG_MAP))
    args = parser.parse_args()
    if args.write_unique_target_map:
        print("{} rows".format(write_unique_target_mapping()))
    elif args.mapping_dir is None:
        parser.error("--mapping-dir is required when exporting")
    else:
        args.mapping_dir.mkdir(parents=True, exist_ok=True)
        annotations = {}
        for study_id, (treatment, _, _) in CONTRASTS.items():
            part = args.mapping_dir / "{}_annotations.tsv".format(study_id)
            prepare(study_id, results_path(treatment, args.analysis_root), args.gff,
                    Path("data/processed/{}_rnaseq.tsv".format(study_id)),
                    args.mapping_dir / "{}.tsv".format(study_id), part)
            header, *lines = part.read_text(encoding="utf-8").splitlines()
            annotations.update((line.split("\t", 1)[0], line) for line in lines)
            print("exported {}".format(study_id))
        # The three contrasts test nearly the same genes, so their annotations are kept once.
        args.annotations.parent.mkdir(parents=True, exist_ok=True)
        args.annotations.write_text("\n".join([header] + [annotations[key] for key in sorted(annotations)]) + "\n", encoding="utf-8")
