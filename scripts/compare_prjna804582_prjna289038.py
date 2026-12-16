"""Does the 3 h heat plus low-salinity response of PRJNA804582 repeat the one-week response of PRJNA289038?

Both studies held Saccostrea glomerata at 30 C and 15 ppt, in different oysters, tissues and years. For heart
and for hemocytes, the fold changes are correlated with the PRJNA289038 combined-stress fold changes over
shared genes. The test keeps the library as the unit: stress labels are permuted within each injection group
(20 x 20 = 400 relabelings) and the correlation recomputed. Fold changes for that test are differences of
mean log2(normalized count + 1) over genes with mean count >= 10. Genes significant in both records are
counted by direction. Writes prjna289038_comparison.tsv and repeated_genes.tsv.
"""

import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

RECORDS = {"heart": "SGLO_MULTISTRESS_HEART_RNASEQ_PRJNA804582",
           "hemocyte": "SGLO_MULTISTRESS_HEMOCYTE_RNASEQ_PRJNA804582"}
EARLIER = "SGLO_MULTISTRESS_RNASEQ_PRJNA289038"
FDR = 0.05


def load_effects(study_id):
    return pd.read_csv("data/processed/{}_rnaseq.tsv".format(study_id), sep="\t").set_index("feature_id_original")


def relabelings(names):
    """All stress labelings with three stress libraries per injection; names end in e.g. ASHe1 or STHt3."""
    groups = [[i for i, name in enumerate(names) if name[-4] == injection] for injection in "ST"]
    for chosen in itertools.product(*(itertools.combinations(group, 3) for group in groups)):
        yield np.array([i in chosen[0] + chosen[1] for i in range(len(names))])


def ranks(values):
    ranked = pd.DataFrame(values).rank().to_numpy()
    ranked -= ranked.mean(axis=0)
    return ranked / np.sqrt((ranked ** 2).sum(axis=0))


def compare(tissue, root, earlier, annotations):
    effects = load_effects(RECORDS[tissue])
    shared = effects.index.intersection(earlier.index)
    now, then = effects.loc[shared], earlier.loc[shared]
    both = (now.adjusted_p_value < FDR) & (then.adjusted_p_value < FDR)
    same = np.sign(now.effect_size) == np.sign(then.effect_size)
    counts = pd.read_csv(root / "deseq2" / tissue / "stress_vs_control_normalized_counts.tsv", sep="\t")
    counts = counts.set_index(counts.columns[0]).select_dtypes("number")
    counts = np.log2(counts[counts.mean(axis=1) >= 10] + 1)
    genes = counts.index.intersection(earlier.index)
    truth = np.array([name.startswith("stress") for name in counts])
    labels = np.array(list(relabelings(list(counts))), dtype=float)
    changes = counts.loc[genes].to_numpy() @ (labels / 6 - (1 - labels) / 6).T
    null = (ranks(earlier.effect_size[genes].to_numpy()).T @ ranks(changes))[0]
    observed = null[(labels == truth).all(axis=1)][0]
    significant_then = then.adjusted_p_value < FDR
    row = {"tissue": tissue, "shared_genes": len(shared), "genes_in_test": len(genes), "significant_both": int(both.sum()),
           "same_direction": int((both & same).sum()), "significant_prjna289038": int(significant_then.sum()),
           "of_those_same_direction": int((significant_then & same).sum()), "spearman": observed,
           "relabelings": len(null), "relabelings_at_least_as_correlated": int((np.abs(null) >= abs(observed) - 1e-12).sum())}
    repeated = pd.DataFrame({"tissue": tissue, "scucc_gene": shared, "description": annotations.reindex(shared).values,
                             "lfc_3h": now.effect_size.values, "padj_3h": now.adjusted_p_value.values,
                             "lfc_7d": then.effect_size.values, "padj_7d": then.adjusted_p_value.values,
                             "same_direction": same.values})[both.values]
    return row, repeated.sort_values("padj_3h")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--analysis-root", type=Path, default=Path("data/raw/SGLO_TCAPSTRESS_RNASEQ_PRJNA804582"))
    parser.add_argument("--output-dir", type=Path, default=Path("reports/analysis/PRJNA804582"))
    args = parser.parse_args()
    annotations = pd.read_csv("reports/analysis/PRJNA289038/refseq_gene_annotations.tsv", sep="\t", dtype=str).set_index(
        "feature_id_standardized").description
    earlier = load_effects(EARLIER)
    rows, repeated = zip(*(compare(tissue, args.analysis_root, earlier, annotations) for tissue in RECORDS))
    table = pd.DataFrame(list(rows))
    table.to_csv(args.output_dir / "prjna289038_comparison.tsv", sep="\t", index=False, float_format="%.4g")
    pd.concat(repeated).to_csv(args.output_dir / "repeated_genes.tsv", sep="\t", index=False, float_format="%.4g")
    print(table.T.to_string())


if __name__ == "__main__":
    main()
