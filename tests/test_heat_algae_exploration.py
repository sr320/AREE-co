import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "analysis" / "cross_species_heat"


def _load():
    path = ROOT / "scripts" / "explore_heat_algae_similarity.py"
    spec = importlib.util.spec_from_file_location("explore_heat_algae_similarity", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


explore = _load()


def test_each_gene_gets_one_group():
    text = pd.Series(["calreticulin", "tektin-3", "heat shock protein 83-like", "splicing factor", "actin", None])
    assert explore.assign_groups(text).tolist() == [
        "ER folding and secretion", "cilia and microtubules", "mitochondrial and cytosolic chaperones",
        "RNA processing and translation", "other", "other"]


def test_noise_correction_recovers_the_true_correlation():
    rng = np.random.default_rng(5)
    signal = rng.normal(size=20000)
    a, b = (pd.Series(signal + rng.normal(size=20000)) for _ in range(2))
    error = pd.Series(1.0, index=a.index)
    ra, rb = explore.reliability(a, error), explore.reliability(b, error)
    assert a.corr(b) == pytest.approx(0.5, abs=0.03)
    assert a.corr(b) / np.sqrt(ra * rb) == pytest.approx(1.0, abs=0.2)


def test_partial_correlation_removes_a_common_cause():
    rng = np.random.default_rng(6)
    cause = pd.Series(rng.normal(size=5000))
    a, b = cause + rng.normal(size=5000), cause + rng.normal(size=5000)
    assert a.corr(b) > 0.4
    assert abs(explore.partial_spearman(a, b, [cause])) < 0.1


def test_committed_tables_support_the_readme():
    table = pd.read_csv(OUT / "exploratory_similarity.tsv", sep="\t").set_index(["mussel", "oyster"])
    for mussel, algae, heat in (("mussel_atlantic_25C", 0.35, 0.35), ("mussel_norway_25C", 0.34, 0.38)):
        assert table.noise_corrected[mussel, "oyster_algae"] == pytest.approx(algae, abs=0.006)
        assert table.noise_corrected[mussel, "oyster_30C"] == pytest.approx(heat, abs=0.006)
    genes = pd.read_csv(OUT / "exploratory_heat_shock.tsv", sep="\t", index_col="gene_id")
    bag3 = genes.loc["NCBI:GeneID:105334580"]
    assert bag3.lfc_oyster_35C_6h > 5 and abs(bag3.lfc_oyster_algae) < 0.1
    # The Atlantic 25 C side of the HSP70 call rests on BiP, mitochondrial and cognate genes, not inducible ones.
    hsp70 = genes[(genes.orthogroup == "OG0000360") & (genes.species == "mussel")]
    significant = hsp70.description[hsp70.fdr_mussel_atlantic_25C < 0.05]
    assert len(significant) == 3 and significant.str.contains("BiP|stress-70|cognate").all()
