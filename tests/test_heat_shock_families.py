import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


families = _load("compare_heat_shock_families")
prepare = _load("prepare_heat_shock_30c_fastqs")


@pytest.mark.parametrize("text, expected", [
    ("heat shock protein 68-like", "HSP70 inducible"), ("heat shock protein 70 B2", "HSP70 inducible"),
    ("heat shock protein 70 A1-like", "HSP70 inducible"), ("heat shock 70 kDa protein-like", "HSP70 ambiguous"),
    ("heat shock 70 kDa protein cognate 4", "HSP70 other (BiP, mitochondrial, constitutive)"),
    ("heat shock cognate 71 kDa protein", "HSP70 other (BiP, mitochondrial, constitutive)"),
    ("endoplasmic reticulum chaperone BiP-like", "HSP70 other (BiP, mitochondrial, constitutive)"),
    ("stress-70 protein, mitochondrial", "HSP70 other (BiP, mitochondrial, constitutive)")])
def test_hsp70_members_are_split_by_annotation(text, expected):
    assert families.classify("OG0000360", text) == expected


def test_other_families_follow_the_orthogroup():
    assert families.classify("OG0001015", "uncharacterized LOC143054807") == "BAG3"
    assert families.classify("OG9999999", "heat shock protein 68") is None


def test_holm_counts_untestable_families():
    adjusted = families.holm([0.01, 0.04, np.nan, 0.02])
    assert adjusted[0] == pytest.approx(0.04) and adjusted[3] == pytest.approx(0.06)
    assert adjusted[1] == pytest.approx(0.08) and np.isnan(adjusted[2])


def series(*values):
    return pd.Series(values, index=families.TESTED)


def test_every_study_must_support_the_rise():
    strong = series(1e-6, 1e-6, 1e-6, 1e-6)
    result = families.call_families({"a": strong, "b": series(1e-6, 1e-6, 1e-6, 0.07)},
                                    {"c": strong, "d": series(1e-6, 0.5, np.nan, 1e-6)})
    assert result.call.tolist() == ["shared rise", "unresolved", "unresolved", "unresolved"]
    assert not families.classic_response(result)


def test_response_needs_inducible_hsp70_and_another_family():
    strong, no_hsp70 = series(1e-6, 1e-6, 0.9, 0.9), series(0.9, 1e-6, 1e-6, 1e-6)
    assert families.classic_response(families.call_families({"a": strong}, {"b": strong}))
    assert not families.classic_response(families.call_families({"a": no_hsp70}, {"b": no_hsp70}))


def test_a_fall_is_never_called_a_rise():
    genes = pd.Series({"g1": "BAG3", "g2": "HSP90"})
    table = pd.DataFrame({"effect_size": [-8.0, 8.0], "standard_error": 1.0}, index=["g1", "g2"])
    p = families.family_rise(table, genes)
    assert p["BAG3"] > 0.99 and p["HSP90"] < 1e-10


def test_false_positive_rate_under_the_null():
    """With no real change, the chance of any shared call must stay below 5%."""
    rng = np.random.default_rng(7)
    genes = pd.Series(np.repeat(families.TESTED, [7, 4, 10, 2]), index=["g%d" % i for i in range(23)])

    def study():
        return families.family_rise(pd.DataFrame({"effect_size": rng.normal(size=23), "standard_error": 1.0},
                                                 index=genes.index), genes)
    strong = series(1e-9, 1e-9, 1e-9, 1e-9)
    # Worst case: oyster and one mussel study are real, the other mussel study shows nothing.
    hits = [(families.call_families({"a": strong}, {"b": strong, "c": study()}).call == "shared rise").any()
            for _ in range(1000)]
    assert np.mean(hits) < 0.07


def test_manifests_match_the_planned_design():
    sizes = {project: len(prepare.load_study(project, ROOT / "data" / "manifests")[0]) for project in prepare.STUDIES}
    assert sizes == {"PRJEB48959": 20, "PRJNA954971": 6, "PRJEB41447": 9}


def test_committed_gene_list_matches_the_plan():
    table = pd.read_csv(ROOT / "reports/analysis/heat_shock_30C/family_genes.tsv", sep="\t")
    counts = table.groupby(["family", "species"]).size()
    expected = {"HSP70 inducible": (7, 5, 7), "BAG3": (4, 4, 4), "small HSP": (10, 5, 5), "HSP90": (2, 2, 2)}
    for family, sizes in expected.items():
        assert tuple(counts[family][s] for s in ("oyster", "medul", "mgall")) == sizes
