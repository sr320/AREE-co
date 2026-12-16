"""Compare the PRJNA289038 Saccostrea glomerata responses with each other and with Ostrea lurida at 5 ppt.

Two checks keep the oyster, not the gene, as the unit:
- treatment pairs share one control group, which alone makes their fold changes correlate. Each pair is
  also correlated with the six controls split 3 v 3 between the two treatments, over all 20 splits.
- the correlation of each S. glomerata response with the O. lurida low-salinity response
  (OLUR_LOWSALINITY_RNASEQ_PRJNA384801, joined through unique M. gigas orthologs) is tested against
  all 924 relabelings of the 12 oysters.
Fold changes here are differences of mean log2(normalized count + 1) over genes with mean count >= 10.
Writes treatment_pairs.tsv, olurida_comparison.tsv and olurida_opposed_genes.tsv.
"""

import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

TREATMENTS = {"low_salinity": "SGLO_LOWSALINITY_RNASEQ_PRJNA289038", "heat": "SGLO_HEAT_RNASEQ_PRJNA289038",
              "heat_low_salinity": "SGLO_MULTISTRESS_RNASEQ_PRJNA289038"}
OLUR = "OLUR_LOWSALINITY_RNASEQ_PRJNA384801"
MAPPING = Path("data/mappings/scucc_to_mgigas_orthofinder_v9_unique_targets.tsv")
FDR = 0.05


def ranks(values):
    ranked = pd.DataFrame(values).rank().to_numpy()
    ranked -= ranked.mean(axis=0)
    return ranked / np.sqrt((ranked ** 2).sum(axis=0))


def load_counts(root, treatment):
    table = pd.read_csv(root / "deseq2" / treatment / "{}_vs_control_normalized_counts.tsv".format(treatment), sep="\t")
    table = table.set_index(table.columns[0]).select_dtypes("number")
    return np.log2(table[table.mean(axis=1) >= 10] + 1)


def load_effects(study_id):
    return pd.read_csv("data/processed/{}_rnaseq.tsv".format(study_id), sep="\t").set_index("feature_id_original")


def treatment_pairs(counts, effects):
    rows = []
    for first, second in itertools.combinations(TREATMENTS, 2):
        a, b = effects[first], effects[second]
        shared = a.index.intersection(b.index)
        both = shared[(a.adjusted_p_value[shared] < FDR) & (b.adjusted_p_value[shared] < FDR)]
        genes = counts[first].index.intersection(counts[second].index)
        one, two = counts[first].loc[genes], counts[second].loc[genes]
        controls = [name for name in one if name.startswith("control")]
        means = [frame[[c for c in frame if not c.startswith("control")]].mean(axis=1) for frame in (one, two)]
        split = []
        for half in itertools.combinations(controls, 3):
            rest = [c for c in controls if c not in half]
            split.append(np.corrcoef(means[0] - one[list(half)].mean(axis=1), means[1] - two[rest].mean(axis=1))[0, 1])
        rows.append({"first": first, "second": second, "significant_in_both": len(both),
                     "same_direction": int((np.sign(a.effect_size[both]) == np.sign(b.effect_size[both])).sum()),
                     "lfc_correlation_shared_controls": np.corrcoef(
                         means[0] - one[controls].mean(axis=1), means[1] - two[controls].mean(axis=1))[0, 1],
                     "lfc_correlation_split_controls": np.mean(split)})
    return pd.DataFrame(rows)


def compare_olurida(counts, effects, annotations):
    target = pd.read_csv(MAPPING, sep="\t").set_index("feature_id_original").feature_id_standardized
    olur = pd.read_csv("data/harmonized/{}.tsv".format(OLUR), sep="\t", low_memory=False)
    olur = olur[olur.mapping_confidence != "unresolved"].set_index("feature_id_standardized")
    rows, opposed = [], None
    for treatment, effect in effects.items():
        joined = effect.assign(mgigas=target.reindex(effect.index)).dropna(subset=["mgigas"])
        joined = joined[joined.mgigas.isin(olur.index)]
        other = olur.loc[joined.mgigas].set_index(joined.index)
        both = (joined.adjusted_p_value < FDR) & (other.adjusted_p_value < FDR)
        same = np.sign(joined.effect_size) == np.sign(other.effect_size)
        matrix = counts[treatment]
        genes = joined.index.intersection(matrix.index)
        values = matrix.loc[genes].to_numpy()
        treated = np.array([not name.startswith("control") for name in matrix])
        labels = np.array([[i in chosen for i in range(12)] for chosen in itertools.combinations(range(12), 6)], dtype=float)
        null = ranks(other.effect_size[genes].to_numpy()).T @ ranks(values @ (labels / 6 - (1 - labels) / 6).T)
        observed = null[0][(labels == treated).all(axis=1)][0]
        rows.append({"treatment": treatment, "shared_genes": len(joined), "significant_sglo": int((joined.adjusted_p_value < FDR).sum()),
                     "significant_both": int(both.sum()), "same_direction": int((same & both).sum()),
                     "spearman": observed, "relabelings": null.size,
                     "exact_p_two_sided": float((np.abs(null[0]) >= abs(observed) - 1e-12).mean())})
        if treatment == "low_salinity":
            opposed = pd.DataFrame({"scucc_gene": joined.index, "mgigas_gene": joined.mgigas.values,
                                    "description": annotations.reindex(joined.index).values,
                                    "lfc_sglo_10ppt": joined.effect_size.values, "padj_sglo": joined.adjusted_p_value.values,
                                    "lfc_olur_5ppt": other.effect_size.values, "padj_olur": other.adjusted_p_value.values})
            opposed = opposed[(both & ~same).values].sort_values("padj_sglo")
    return pd.DataFrame(rows), opposed


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--analysis-root", type=Path, default=Path("data/raw/SGLO_SALINITYHEAT_RNASEQ_PRJNA289038"))
    parser.add_argument("--output-dir", type=Path, default=Path("reports/analysis/PRJNA289038"))
    args = parser.parse_args()
    counts = {treatment: load_counts(args.analysis_root, treatment) for treatment in TREATMENTS}
    effects = {treatment: load_effects(study_id) for treatment, study_id in TREATMENTS.items()}
    annotations = pd.read_csv(args.output_dir / "refseq_gene_annotations.tsv", sep="\t", dtype=str).set_index(
        "feature_id_standardized").description
    pairs = treatment_pairs(counts, effects)
    summary, opposed = compare_olurida(counts, effects, annotations)
    for name, table in (("treatment_pairs", pairs), ("olurida_comparison", summary), ("olurida_opposed_genes", opposed)):
        table.to_csv(args.output_dir / "{}.tsv".format(name), sep="\t", index=False, float_format="%.4g")
    print(pairs.to_string(index=False), summary.to_string(index=False), "{} opposed genes".format(len(opposed)), sep="\n\n")


if __name__ == "__main__":
    main()
