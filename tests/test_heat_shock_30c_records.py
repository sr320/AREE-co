import csv
import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_heat_shock_families import classic_response  # noqa: E402
from prepare_heat_shock_30c_evidence import ANALYSIS_METHOD, RECORDS  # noqa: E402

REPORT = Path("reports/analysis/heat_shock_30C")
EXPECTED = {
    # study: (rows, mapped to M. gigas, FDR < 0.05)
    "MEDU_HEAT30_AIR_RNASEQ_PRJEB48959": (18458, 8616, 979),
    "MEDU_HEAT33_AIR_RNASEQ_PRJEB48959": (18754, 8619, 3557),
    "MEDU_LOWSAL_RNASEQ_PRJEB48959": (18412, 8593, 182),
    "MEDU_HEAT32_AIR_RNASEQ_PRJEB41447": (20178, 9432, 14596),
    "MGAL_HEAT30_RNASEQ_PRJNA954971": (19733, 9281, 2373),
}


@pytest.mark.parametrize("study_id", sorted(EXPECTED))
def test_record_counts_flags_and_registry_agree(study_id):
    with open("data/harmonized/{}.tsv".format(study_id)) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    registry = yaml.safe_load(Path("registry/studies/{}.yaml".format(study_id)).read_text())
    significant = [r for r in rows if r["adjusted_p_value"] and float(r["adjusted_p_value"]) < 0.05]
    mapped = [r for r in rows if r["mapping_confidence"] != "unresolved"]
    assert (len(rows), len(mapped), len(significant)) == EXPECTED[study_id]
    assert {r["sample_comparison"] for r in rows} == {RECORDS[study_id]["sample_comparison"]}
    assert {r["analysis_method"] for r in rows} == {ANALYSIS_METHOD}
    assert {int(r["sample_size"]) for r in rows} == {registry["sample_size"]}


def test_records_stay_unpooled():
    strata = yaml.safe_load(Path("config/synthesis_strata.yaml").read_text())
    assert set(RECORDS) == set(EXPECTED) <= {entry["study_id"] for entry in strata["unpooled_contrasts"]}
    assert not set(RECORDS) & {s for stratum in strata["strata"] for s in stratum["study_ids"]}


def test_reported_calls_match_the_plan_rule_and_hold_in_every_variation():
    calls = pd.read_csv(REPORT / "family_tests.tsv", sep="\t", index_col=0)
    called = ["HSP70 inducible", "BAG3", "small HSP"]
    assert calls.call.eq("shared rise").to_dict() == {**dict.fromkeys(called, True), "HSP90": False}
    assert classic_response(calls)
    sensitivity = pd.read_csv(REPORT / "sensitivity.tsv", sep="\t", index_col=0)
    assert sensitivity.shape == (4, 6)
    assert (sensitivity.loc[called] < 0.05).all().all() and (sensitivity.loc["HSP90"] >= 0.05).all()
