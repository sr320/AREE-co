import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "analysis" / "medu_heat_cross_study"


def _load():
    spec = importlib.util.spec_from_file_location("compare_medu_heat_records", ROOT / "scripts" / "compare_medu_heat_records.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


cmp_mod = _load()


def test_relabelings_keep_counts_per_source_and_start_with_truth():
    sources = np.array(["AUS"] * 5 + ["INN"] * 4)
    truth = np.array([1, 1, 0, 0, 0, 1, 1, 0, 0], dtype=bool)
    labels = cmp_mod.source_relabelings(sources, truth, 50, np.random.default_rng(0))
    assert (labels[0] == truth).all() and labels.shape == (51, 9)
    assert (labels[:, :5].sum(axis=1) == 2).all() and (labels[:, 5:].sum(axis=1) == 2).all()


def test_blocked_changes_average_within_source_differences():
    sources = np.array(["A", "A", "B", "B"])
    labels = np.array([[1, 0, 1, 0]], dtype=float)
    log_counts = np.array([[3.0, 1.0, 10.0, 6.0]])
    assert cmp_mod.blocked_changes(log_counts, sources, labels)[0, 0] == 3.0


def test_committed_comparison_shows_replication():
    table = pd.read_csv(OUT / "cross_study_comparison.tsv", sep="\t").set_index("norway_fit")
    assert list(table.index) == ["arm20_T1", "arm20_25_v_20", "primary", "T2"]
    matched = table.loc["arm20_T1"]
    assert (matched.significant_both, matched.same_direction) == (740, 734)
    assert matched.relabelings_at_least_as_correlated == 0
    assert matched.balanced_relabeling_spearman_max < matched.spearman_mean_log_counts
    assert (table.same_direction / table.significant_both > 0.99).all()
    genes = pd.read_csv(OUT / "repeated_genes.tsv", sep="\t")
    assert len(genes) == 740 and genes.same_direction.sum() == 734
    bip = genes[genes.feature_id == "NCBI:GeneID:139513054"]
    assert len(bip) == 1 and bip.lfc_atlantic.iloc[0] > 1 and bip.lfc_norway_t1.iloc[0] > 1
