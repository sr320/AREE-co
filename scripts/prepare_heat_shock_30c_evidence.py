"""Build the processed evidence tables for the 30 C heat-shock comparison (reports/analysis/heat_shock_30C/PLAN.md).

Reads the DESeq2 results of scripts/run_heat_shock_30c_deseq2.sh. Positive effects are genes higher in the treated
mussels. The tables keep mussel GeneIDs; harmonizing with the OrthoFinder v9 unique-target maps in data/mappings/
translates them to Magallana gigas GeneIDs.

usage: prepare_heat_shock_30c_evidence.py --root ROOT   (ROOT holds the three project folders and reference/)
"""

import argparse
import tempfile
from pathlib import Path

from aree.raw.deseq2_evidence import export_deseq2_evidence

ANALYSIS_METHOD = "Salmon_2.8.0_tximport_1.38.2_DESeq2_1.50.2_unshrunk_effect"
MEDU, MGAL = "GCF_963676685.1", "GCF_965363235.1"
RELEASES = {MEDU: "GCF_963676685.1-RS_2025_02", MGAL: "GCF_965363235.1-RS_2025_08"}
COMMON = ["raw_reanalysis", "orthology_mapped_to_mgigas", "tissue=gill"]
GREENLAND = [*COMMON, "dependence_group=PRJEB48959_greenland_air_heat", "shared_control_group", "tank_unmodelled",
             "low_mapping_rate"]
AIR = ["temperature_exposure", "aerial_exposure"]
RECORDS = {
    "MEDU_HEAT30_AIR_RNASEQ_PRJEB48959": {
        "results": "PRJEB48959/deseq2/heat30/heat30_vs_control", "reference": MEDU,
        "sample_comparison": "30C_vs_5C_repeated_air_exposure_6d_gill",
        "quality_flags": [*GREENLAND, *AIR, "repeated_heat_exposure"]},
    "MEDU_HEAT33_AIR_RNASEQ_PRJEB48959": {
        "results": "PRJEB48959/deseq2/heat33/heat33_vs_control", "reference": MEDU,
        "sample_comparison": "33C_vs_5C_repeated_air_exposure_6d_gill",
        "quality_flags": [*GREENLAND, *AIR, "repeated_heat_exposure", "low_depth_library_removed"]},
    "MEDU_LOWSAL_RNASEQ_PRJEB48959": {
        "results": "PRJEB48959/deseq2/lowsal/lowsal_vs_control", "reference": MEDU,
        "sample_comparison": "15ppt_vs_23ppt_salinity_6d_gill",
        "quality_flags": [*GREENLAND, "salinity_exposure"]},
    "MGAL_HEAT30_RNASEQ_PRJNA954971": {
        "results": "PRJNA954971/deseq2/heat30/heat30_vs_control", "reference": MGAL,
        "sample_comparison": "30C_vs_18C_gill",
        "quality_flags": [*COMMON, "dependence_group=PRJNA954971_zhoushan_heat", "temperature_exposure",
                          "acute_heat_response", "small_sample_size", "exposure_duration_unconfirmed"]},
    "MEDU_HEAT32_AIR_RNASEQ_PRJEB41447": {
        "results": "PRJEB41447/deseq2/heat32/heat32_vs_control", "reference": MEDU,
        "sample_comparison": "32C_air_2h_vs_field_control_gill",
        "quality_flags": [*COMMON, *AIR, "dependence_group=PRJEB41447_greenland_heat_shock", "acute_heat_response",
                          "field_control_laboratory_treatment_confounded"]},
}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        for study_id, spec in RECORDS.items():
            export_deseq2_evidence(
                args.root / (spec["results"] + "_deseq2_all_genes.tsv"),
                args.root / "reference" / spec["reference"] / "genomic.gff.gz",
                Path("data/processed") / (study_id + "_rnaseq.tsv"),
                Path(folder) / "exact_ids.tsv", Path(folder) / "annotations.tsv",
                sample_comparison=spec["sample_comparison"], quality_flags=spec["quality_flags"],
                reference_release=RELEASES[spec["reference"]], analysis_method=ANALYSIS_METHOD)
            print("wrote", study_id)


if __name__ == "__main__":
    main()
