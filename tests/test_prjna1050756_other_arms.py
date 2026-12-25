import csv

import yaml

from scripts.prepare_prjna1050756_arm_evidence import ANALYSIS_METHOD, ARMS


EXPECTED = {
    # arm: (sample size, rows, significant, mapped to M. gigas)
    "34d": (22, 26235, 3525, 9564),
    "30c": (23, 26254, 15501, 9583),
}


def _rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _record(study_id):
    with open("registry/studies/{}.yaml".format(study_id)) as handle:
        return yaml.safe_load(handle)


def test_arms_are_separate_unpooled_records_in_one_dependence_group():
    with open("config/synthesis_strata.yaml") as handle:
        strata = yaml.safe_load(handle)
    unpooled = {entry["study_id"] for entry in strata["unpooled_contrasts"]}
    for arm, spec in ARMS.items():
        record = _record(spec["study_id"])
        assert record["accessions"]["bioproject"] == "PRJNA1050756"
        assert record["analysis_status"] == "raw_reanalysis_harmonized"
        assert record["sample_size"] == EXPECTED[arm][0]
        assert spec["study_id"] in unpooled
        assert all(spec["study_id"] not in stratum["study_ids"] for stratum in strata["strata"])
        assert "dependence_group=PRJNA1050756_dalhousie_heat" in spec["quality_flags"]
    # The 34-day fit leaves out the outlier NS20T2_S49; the 30 C arm shares the T1 record's 20 C controls.
    assert "without_S49" in str(ARMS["34d"]["results"])
    assert "shared_control_group" in ARMS["30c"]["quality_flags"]
    assert ANALYSIS_METHOD.startswith("Salmon_2.3.4_")


def test_harmonized_counts_and_heat_shock_direction():
    for arm, (sample_size, count, significant_count, mapped_count) in EXPECTED.items():
        study_id = ARMS[arm]["study_id"]
        rows = _rows("data/harmonized/{}.tsv".format(study_id))
        assert len(rows) == count
        assert {row["sample_comparison"] for row in rows} == {ARMS[arm]["sample_comparison"]}
        assert all(int(row["sample_size"]) == sample_size for row in rows)
        assert all(row["analysis_method"] == ANALYSIS_METHOD for row in rows)
        significant = [row for row in rows if row["adjusted_p_value"] and float(row["adjusted_p_value"]) < 0.05]
        assert len(significant) == significant_count
        assert len([row for row in rows if row["mapping_confidence"] != "unresolved"]) == mapped_count
        # Positive effects are higher at the warmer temperature: BiP (GeneID 139485962) is induced in both arms.
        bip = [row for row in rows if row["feature_id_original"] == "NCBI:GeneID:139485962"]
        assert len(bip) == 1 and float(bip[0]["effect_size"]) > 2
