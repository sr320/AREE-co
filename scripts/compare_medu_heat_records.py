"""Does the Atlantic Canada blue mussel heat response (PRJNA1050756) repeat in Norwegian mussels (PRJNA1369971)?

Both records are Mytilus gill from the same laboratory, quantified on the same M. edulis reference
(GCF_963676685.1), so genes pair by GeneID without orthology. The Atlantic contrast is 25 v 20 C on the
day the tanks reached 25 C (T1, ~ source + condition, 12 v 12). It is compared with four Norwegian fits:

  arm20_T1        25 v 20 C at T1, about 3 days at 25 C (~ source + condition, 10 v 11): the matched contrast
  arm20_25_v_20   25 v 20 C over both time points (~ block + condition, 20 v 21)
  primary         25 v 15 C over both time points, the record's harmonized contrast (20 v 20)
  T2              25 v 15 C at T2, about 34 days at 25 C (~ source + condition, 10 v 10)

For each: Spearman correlation of log2 fold changes over genes tested in both, and the direction of genes
at FDR < 0.05 in both. For the matched contrast the library stays the unit: temperature labels are permuted
within each Norwegian source (2,000 random relabelings of the 116,424 possible) and the correlation with
the Atlantic fold changes recomputed; relabelings that keep most true labels still carry the signal, so
the balanced ones (4-6 of the 10 mussels at 25 C keep their label) are also summarized. Fold changes for that test are the mean over sources of differences
of mean log2(normalized count + 1), over genes with mean normalized count >= 10.

Writes cross_study_comparison.tsv and repeated_genes.tsv (genes significant in both matched contrasts).
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ATLANTIC = "MEDU_HEAT_RNASEQ_PRJNA1050756"
NORWAY = "MEDU_HEAT_RNASEQ_PRJNA1369971"
FITS = {"arm20_T1": "T25_vs_T20", "arm20_25_v_20": "T25_vs_T20", "primary": "T25_vs_T15", "T2": "T25_vs_T15"}
MATCHED = "arm20_T1"
FDR = 0.05
RELABELINGS = 2000
SEED = 1369971


def load_atlantic():
    table = pd.read_csv("data/processed/{}_rnaseq.tsv".format(ATLANTIC), sep="\t")
    return table.set_index("feature_id_original")[["effect_size", "adjusted_p_value"]]


def load_fit(deseq2_dir, fit):
    table = pd.read_csv(deseq2_dir / fit / "{}_deseq2_all_genes.tsv".format(FITS[fit]), sep="\t")
    table = table.set_index("feature_id_standardized")[["log2FoldChange", "padj"]]
    return table.set_axis(["effect_size", "adjusted_p_value"], axis=1)


def concordance(atlantic, norway):
    shared = atlantic.index.intersection(norway.index[norway.effect_size.notna()])
    a, n = atlantic.loc[shared], norway.loc[shared]
    both = ((a.adjusted_p_value < FDR) & (n.adjusted_p_value < FDR)).to_numpy()
    same = (np.sign(a.effect_size) == np.sign(n.effect_size)).to_numpy()
    return {"shared_genes": len(shared), "spearman": a.effect_size.corr(n.effect_size, method="spearman"),
            "significant_atlantic": int((a.adjusted_p_value < FDR).sum()),
            "significant_norway": int((n.adjusted_p_value < FDR).sum()), "significant_both": int(both.sum()),
            "same_direction": int((both & same).sum())}, shared[both]


def source_relabelings(sources, truth, count, rng):
    """The true labels first, then ``count`` random relabelings that keep each source's number at 25 C."""
    labels = [truth.copy()]
    groups = [np.flatnonzero(sources == source) for source in np.unique(sources)]
    for _ in range(count):
        new = np.zeros_like(truth)
        for group in groups:
            new[rng.choice(group, truth[group].sum(), replace=False)] = True
        labels.append(new)
    return np.array(labels)


def blocked_changes(log_counts, sources, labels):
    """Mean over sources of mean(25 C) - mean(20 C), for each gene and labeling."""
    changes = 0
    for source in np.unique(sources):
        member = (sources == source).astype(float)
        hot = labels * member
        cold = (1 - labels) * member
        changes = changes + log_counts @ (hot / hot.sum(axis=1, keepdims=True) - cold / cold.sum(axis=1, keepdims=True)).T
    return changes / len(np.unique(sources))


def ranks(values):
    ranked = pd.DataFrame(values).rank().to_numpy()
    ranked = ranked - ranked.mean(axis=0)
    return ranked / np.sqrt((ranked ** 2).sum(axis=0))


def permutation_test(deseq2_dir, atlantic, relabelings=RELABELINGS, seed=SEED):
    counts = pd.read_csv(deseq2_dir / MATCHED / "T25_vs_T20_normalized_counts.tsv", sep="\t", index_col=0)
    counts = counts[counts.mean(axis=1) >= 10]
    genes = counts.index.intersection(atlantic.index)
    names = np.array(counts.columns)
    sources = np.array([name[:3] for name in names])
    truth = np.array([name[3:5] == "25" for name in names])
    labels = source_relabelings(sources, truth, relabelings, np.random.default_rng(seed))
    changes = blocked_changes(np.log2(counts.loc[genes].to_numpy() + 1), sources, labels.astype(float))
    null = (ranks(atlantic.effect_size[genes].to_numpy()).T @ ranks(changes))[0]
    observed, null = null[0], null[1:]
    # Relabelings that keep most true labels still carry the signal; balanced ones keep 4-6 of the 10.
    kept = (labels[1:] & truth).sum(axis=1)
    balanced = null[(kept >= 4) & (kept <= 6)]
    return {"genes_in_test": len(genes), "spearman_mean_log_counts": observed, "relabelings": len(null),
            "relabelings_at_least_as_correlated": int((np.abs(null) >= abs(observed) - 1e-12).sum()),
            "relabeling_spearman_max": null.max(), "balanced_relabelings": len(balanced),
            "balanced_relabeling_spearman_mean": balanced.mean(), "balanced_relabeling_spearman_max": balanced.max()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--deseq2-dir", type=Path, default=Path("data/raw/{}/deseq2".format(NORWAY)))
    parser.add_argument("--output-dir", type=Path, default=Path("reports/analysis/medu_heat_cross_study"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    atlantic = load_atlantic()
    rows = []
    for fit in FITS:
        norway = load_fit(args.deseq2_dir, fit)
        row, both = concordance(atlantic, norway)
        rows.append({"norway_fit": fit, "norway_contrast": FITS[fit], **row})
        if fit == MATCHED:
            rows[-1].update(permutation_test(args.deseq2_dir, atlantic))
            matched, repeated = norway, both
    table = pd.DataFrame(rows)
    table.to_csv(args.output_dir / "cross_study_comparison.tsv", sep="\t", index=False, float_format="%.4g")
    annotations = pd.read_csv("reports/analysis/PRJNA1050756/refseq_gene_annotations.tsv", sep="\t", dtype=str)
    annotations = annotations.set_index("feature_id_standardized").description
    genes = pd.DataFrame({"feature_id": repeated, "description": annotations.reindex(repeated).values,
                          "lfc_atlantic": atlantic.effect_size[repeated].values,
                          "padj_atlantic": atlantic.adjusted_p_value[repeated].values,
                          "lfc_norway_t1": matched.effect_size[repeated].values,
                          "padj_norway_t1": matched.adjusted_p_value[repeated].values})
    genes["same_direction"] = np.sign(genes.lfc_atlantic) == np.sign(genes.lfc_norway_t1)
    genes.sort_values("padj_norway_t1").to_csv(args.output_dir / "repeated_genes.tsv", sep="\t", index=False,
                                               float_format="%.4g")
    print(table.T.to_string())


if __name__ == "__main__":
    main()
