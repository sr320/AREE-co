import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from aree.meta_analysis.random_effects import _collapse_dependent_groups

ROOT = Path(__file__).resolve().parents[1]


def _load():
    path = ROOT / "scripts" / "compare_cross_species_heat.py"
    spec = importlib.util.spec_from_file_location("compare_cross_species_heat", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


heat = _load()


def table(effects, error=1.0):
    return pd.DataFrame({"effect_size": np.asarray(effects, float), "standard_error": error},
                        index=["g{}".format(i) for i in range(len(effects))])


@pytest.mark.parametrize("rho", [0.0, 0.5, 0.8])
def test_collapse_matches_the_meta_analysis_engine(rho):
    rng = np.random.default_rng(1)
    first, second = table(rng.normal(size=30)), table(rng.normal(size=30))
    first["standard_error"], second["standard_error"] = rng.uniform(0.1, 1, 30), rng.uniform(0.1, 1, 30)
    result = heat.collapse_pair(first, second, rho)
    for gene in first.index:
        effect, variance, _ = _collapse_dependent_groups(
            [first.effect_size[gene], second.effect_size[gene]],
            [first.standard_error[gene], second.standard_error[gene]], ["x", "x"], rho)
        assert result.effect_size[gene] == pytest.approx(effect[0])
        assert result.standard_error[gene] ** 2 == pytest.approx(variance[0])


def test_collapse_keeps_a_gene_tested_once():
    result = heat.collapse_pair(table([1.0, 2.0], 0.5), table([3.0], 0.5), 0.5)
    assert tuple(result.loc["g1"]) == (2.0, 0.5)


def test_at_least_two_needs_two_supporting_studies():
    p = pd.DataFrame([[1e-9, 0.9, 0.9], [1e-9, 0.001, 0.9], [1e-9, 0.02, np.nan], [1e-9, np.nan, np.nan]])
    result = heat.at_least_two(p)
    assert result[:3].tolist() == pytest.approx([1.0, 0.002, 0.02])
    assert np.isnan(result[3])


def test_calls_follow_direction():
    #          shared up, shared down, opposite, oyster only, one oyster study, one mussel study
    oyster = {"a": table([9, -9, 9, 9, 9, 9]), "b": table([9, -9, 9, 9, 0, 9]), "c": table([0, 0, 0, 0, 0, 0])}
    mussel = {"m": table([9, -9, -9, 0, 9, 9]), "n": table([9, -9, -9, 0, 9, 0])}
    calls = heat.gene_calls(oyster, mussel)
    assert calls.call.tolist() == ["shared_up", "shared_down", "opposite", "unresolved", "unresolved", "unresolved"]


def test_no_shared_calls_when_only_one_species_responds():
    rng = np.random.default_rng(2)
    signal = np.where(np.arange(4000) < 1000, 6, 0) * rng.choice([-1, 1], 4000)
    oyster = {k: table(signal + rng.normal(size=4000)) for k in "abc"}
    mussel = {k: table(rng.normal(size=4000)) for k in "mn"}
    calls = heat.gene_calls(oyster, mussel)
    assert (calls.call != "unresolved").sum() <= 2


def test_shared_signal_is_recovered_with_few_errors():
    rng = np.random.default_rng(3)
    signal = np.where(np.arange(4000) < 400, 6, 0) * rng.choice([-1, 1], 4000)
    oyster = {k: table(signal + rng.normal(size=4000)) for k in "abc"}
    mussel = {k: table(signal + rng.normal(size=4000)) for k in "mn"}
    shared = heat.gene_calls(oyster, mussel).call.str.startswith("shared").to_numpy()
    assert shared[:400].mean() > 0.9 and shared[400:].sum() <= 0.1 * shared.sum()


def test_simes_by_group():
    result = heat.simes([0.01, 0.5, 0.04, 0.04], ["x", "x", "y", "y"])
    assert result["x"] == pytest.approx(0.02) and result["y"] == pytest.approx(0.04)


def test_family_is_found_through_different_members_and_can_be_mixed():
    families = pd.Series(["A", "A", "B", "B"], index=["g0", "g1", "g2", "g3"])
    oyster = {k: table([9, 0, 9, -9]) for k in "abc"}
    mussel = {k: table([0, 9, 9, -9]) for k in "mn"}
    assert heat.gene_calls(oyster, mussel).call["g0"] == "unresolved"
    calls = heat.family_calls(oyster, mussel, families, families).call
    assert calls["A"] == "shared_up" and calls["B"] == "shared_mixed"


def _counts(rng, shift):
    names = ["{}{}T1_S{}".format(s, t, i) for s in ("NS", "PE") for t in (20, 25) for i in range(6)]
    hot = np.array(["25" == name[2:4] for name in names])
    log = 8 + rng.normal(size=(600, 24)) + np.outer(shift, hot)
    return pd.DataFrame(2 ** log, columns=names, index=["g{}".format(i) for i in range(600)])


def test_permutation_detects_agreement_and_not_noise():
    rng = np.random.default_rng(4)
    effect = pd.Series(rng.normal(size=600), index=["g{}".format(i) for i in range(600)])
    found = heat.permutation(_counts(rng, effect.to_numpy()), effect, relabelings=300)
    noise = heat.permutation(_counts(rng, np.zeros(600)), effect, relabelings=300)
    assert found["observed"] > 0.5 and found["p"] < 0.01
    assert noise["p"] > 0.05


def test_robust_needs_direction_and_three_checks():
    def calls(directions, fdr):
        return pd.DataFrame({"shared_direction": directions, "shared_fdr": fdr,
                             "call": ["shared_" + d for d in directions]}, index=["g0", "g1", "g2"])
    primary = calls(["up"] * 3, [0.01] * 3)
    good, weak = calls(["up"] * 3, [0.01] * 3), calls(["up"] * 3, [0.01, 0.2, 0.01])
    flipped = calls(["up", "up", "down"], [0.01] * 3)
    result = heat.robustness(primary, {"1": [good, weak], "2": [weak], "3": [flipped], "4": [good]})
    assert result.robust.tolist() == [True, False, False]


def test_committed_results_match_the_readme():
    out = ROOT / "reports" / "analysis" / "cross_species_heat"
    genes = pd.read_csv(out / "gene_calls.tsv", sep="\t")
    assert len(genes) == 8553 and set(genes.call) == {"unresolved"}
    families = pd.read_csv(out / "family_calls.tsv", sep="\t", index_col=0)
    assert set(families.index[families.call == "shared_up"]) == {"OG0000360", "OG0000035", "OG0009253"}
    versions = pd.read_csv(out / "sensitivity.tsv", sep="\t").set_index("version")
    assert (versions.fdr_OG0000360.dropna() < 0.05).all() and versions.shared_up["30C"] == 9
    table = pd.read_csv(out / "concordance.tsv", sep="\t")
    assert table.permutation_p[0] == pytest.approx(11 / 2001, rel=1e-3)
    by_kind = table[table.analysis == 4].groupby(["mussel", "kind"]).spearman
    assert (by_kind.mean().xs("heat", level="kind") < by_kind.max().xs("non-heat", level="kind")).all()
