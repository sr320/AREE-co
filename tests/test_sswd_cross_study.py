import importlib.util
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / "{}.py".format(name))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


rbh_mod = _load("build_poch_phel_rbh")
cmp_mod = _load("compare_sswd_records")


def _hits(rows):
    return pd.DataFrame(rows, columns=rbh_mod.COLUMNS)


def test_reciprocal_best_hits_keeps_only_mutual_pairs():
    forward = _hits([
        ("p1", "h1", 90, 100, 100, 100, 1e-50, 200),
        ("p1", "h2", 80, 100, 100, 100, 1e-40, 150),
        ("p2", "h2", 70, 100, 100, 100, 1e-30, 120),
        ("p3", "h3", 95, 20, 100, 100, 1e-20, 90),  # fails query coverage
    ])
    reverse = _hits([
        ("h1", "p1", 90, 100, 100, 100, 1e-50, 200),
        ("h2", "p1", 80, 100, 100, 100, 1e-40, 160),  # h2's best is p1, so p2-h2 is not mutual
        ("h3", "p3", 95, 100, 100, 100, 1e-20, 90),
    ])
    pairs = rbh_mod.reciprocal_best_hits(forward, reverse)
    assert pairs[["poch_gene", "phel_gene"]].values.tolist() == [["p1", "h1"]]


def _record(genes, lfc, padj):
    return pd.DataFrame({"gene": genes, "lfc": lfc, "se": 0.5, "padj": padj})


def test_classify_marks_core_genes_and_conflicts():
    rbh = pd.DataFrame({"poch_gene": ["a", "b", "c"], "phel_gene": ["A", "B", "C"]})
    poch_genes = ["a", "b", "c"]
    records = {
        "POCH_dermis": _record(poch_genes, [2, -1, 1], [0.01, 0.01, 0.5]),
        "POCH_pyloric": _record(poch_genes, [1, -2, 1], [0.5, 0.01, 0.5]),
        "POCH_tubefeet": _record(poch_genes, [0.1, 0.1, 0.1], [0.9, 0.9, 0.9]),
        "POCH_epidermis": _record(poch_genes, [0.1, 1.5, 0.1], [0.9, 0.01, 0.9]),
        "PHEL_homogenate": _record(["A", "B", "C"], [3, -1, 2], [0.001, 0.01, 0.01]),
        "PHEL_filtrate": _record(["A", "B", "C"], [2, -1, 2], [0.01, 0.01, 0.9]),
        # The replication record does not define the core, but it may not oppose it.
        "PHEL_coelomic": _record(["A", "B", "C"], [1, 1, 0.1], [0.01, 0.9, 0.9]),
    }
    m = cmp_mod.classify(cmp_mod.build_matrix(records, rbh)).set_index("poch_gene")
    assert m.loc["a", "core_wasting_gene"] == "core_up"
    assert m.loc["a", "cross_species_call"] == "shared_up"
    # b falls in dermis and pyloric but rises in epidermis: a within-species conflict, not core.
    assert m.loc["b", "cross_species_call"] == "conflict_within_species"
    assert m.loc["b", "core_wasting_gene"] == ""
    assert m.loc["c", "cross_species_call"] == "phel_only"
    rep = cmp_mod.replication(m.reset_index())
    assert (rep["core"], rep["tested"], rep["sig"], rep["sig_same"]) == (1, 1, 1, 1)
    # The three PRJNA603587 tissues count as one experiment.
    assert m.loc["b", "n_records_sig_down"] == 4
    assert m.loc["b", "n_experiments_sig_down"] == 3


def test_committed_sswd_outputs():
    rbh = pd.read_csv(ROOT / "data/mappings/orthologs/poch_phel_rbh_diamond.tsv", sep="\t")
    assert len(rbh) == 11960
    assert not rbh.poch_gene.duplicated().any() and not rbh.phel_gene.duplicated().any()
    out = ROOT / "reports/analysis/sswd_cross_study"
    pw = pd.read_csv(out / "pairwise_concordance.tsv", sep="\t").set_index(["record_a", "record_b"])
    assert len(pw) == 21
    phel = pw.loc[("PHEL_homogenate", "PHEL_filtrate")]
    assert (phel.genes_sig_both, phel.sig_both_same_direction) == (519, 499)
    dermis = pw.loc[("POCH_dermis", "PHEL_homogenate")]
    assert (dermis.genes_sig_both, dermis.sig_both_same_direction) == (643, 535)
    coelomic = pw.loc[("PHEL_homogenate", "PHEL_coelomic")]
    assert (coelomic.genes_sig_both, coelomic.sig_both_same_direction) == (3476, 3356)
    core = pd.read_csv(out / "core_wasting_genes.tsv", sep="\t")
    assert core.core_wasting_gene.value_counts().to_dict() == {"core_up": 151, "core_down": 47}
    # The Vibrio study's coelomic fluid does not define the core but replicates it.
    rep = cmp_mod.replication(core)
    assert (rep["tested"], rep["sig"], rep["sig_same"]) == (197, 185, 185)
    # MIF, a core gene by its sea star pair; ortholog release v9 gives it no M. gigas match.
    assert "POCH_M3ND50_g17246" in set(core.poch_gene)
    report = (ROOT / "reports/synthesis/synthesis_report.md").read_text()
    assert "Sea Star Wasting Records (Not Pooled)" in report
