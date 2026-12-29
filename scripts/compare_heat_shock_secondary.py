"""Secondary analyses of the 30 C heat-shock comparison (reports/analysis/heat_shock_30C/PLAN.md).

  similarity.tsv      Spearman correlation of each new mussel contrast with the pooled oyster 35 C effect over one-to-one
                      orthologs; PRJEB48959 at 30 C also against all 252 relabelings of its 10 mussels
  gene_groups.tsv     exploratory: median z of ER, cilia and other gene groups in each contrast
  family_counts.tsv   normalized counts summed per tested family in every mussel, to see whether one animal drives a call

usage: compare_heat_shock_secondary.py --root ROOT   (ROOT holds the three project folders)
"""

import argparse
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_cross_species_heat as heat  # noqa: E402
from compare_heat_shock_families import CONTEXT, HARMONIZED, HEAT33, MUSSEL, OUTPUT, TESTED, oyster_tables  # noqa: E402
from compare_medu_heat_records import ranks  # noqa: E402
from explore_heat_algae_similarity import assign_groups  # noqa: E402

COUNTS = {"PRJEB48959 30 C": "PRJEB48959/deseq2/heat30/heat30_vs_control_normalized_counts.tsv",
          "PRJNA954971 30 C": "PRJNA954971/deseq2/heat30/heat30_vs_control_normalized_counts.tsv",
          "PRJEB41447 32 C": "PRJEB41447/deseq2/heat32/heat32_vs_control_normalized_counts.tsv"}


def all_relabelings(treated):
    """Every way to pick as many treated libraries as ``treated`` marks; the true labels come first."""
    treated = np.asarray(treated, dtype=bool)
    truth = tuple(np.flatnonzero(treated))
    others = [c for c in combinations(range(len(treated)), len(truth)) if c != truth]
    labels = np.zeros((len(others) + 1, len(treated)), dtype=bool)
    for row, chosen in enumerate([truth, *others]):
        labels[row, list(chosen)] = True
    return labels


def exact_permutation(counts, reference, treated):
    """Two-sided exact p for the correlation of mean log-count change with ``reference``."""
    genes = counts.index.intersection(reference.index)
    logs = np.log2(counts.loc[genes].to_numpy() + 1)
    labels = all_relabelings(treated).astype(float)
    changes = logs @ (labels / labels.sum(1, keepdims=True) - (1 - labels) / (1 - labels).sum(1, keepdims=True)).T
    rho = (ranks(reference[genes].to_numpy()).T @ ranks(changes))[0]
    return {"permutation_spearman": rho[0], "relabelings": len(rho),
            "as_extreme": int((np.abs(rho) >= abs(rho[0]) - 1e-12).sum()),
            "permutation_p": float((np.abs(rho) >= abs(rho[0]) - 1e-12).mean())}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    effects, errors = heat.study_matrix(oyster_tables(heat.RHO))
    both = effects.notna().all(axis=1)
    pooled = heat.pooled_oyster_effect(effects[both], errors[both])

    contrasts = {"PRJEB48959 30 C": MUSSEL["PRJEB48959"], "PRJNA954971 30 C": MUSSEL["PRJNA954971"],
                 "PRJEB48959 33 C": HEAT33, "PRJEB41447 32 C": CONTEXT["PRJEB41447 32 C (counterexample)"],
                 "PRJNA1050756 30 C": CONTEXT["PRJNA1050756 30 C (seen before)"],
                 "PRJEB48959 low salinity": CONTEXT["PRJEB48959 low salinity"]}
    records = {name: heat.load_record(HARMONIZED / (record + ".tsv")) for name, record in contrasts.items()}
    tables = {name: heat.one_to_one(record) for name, record in records.items()}
    rows = []
    for name, table in tables.items():
        rho, genes = heat.spearman(table.effect_size, pooled)
        rows.append({"contrast": name, "spearman": rho, "genes": genes})
    counts = pd.read_csv(args.root / COUNTS["PRJEB48959 30 C"], sep="\t", index_col=0)
    names = records["PRJEB48959 30 C"]
    names = names[names.mapping_confidence == "one-to-one ortholog"].set_index("feature_id_original")
    counts = counts[counts.index.isin(names.index)]
    counts.index = names.feature_id_standardized[counts.index].to_numpy()
    rows[0].update(exact_permutation(counts, pooled, [c.startswith("heat30") for c in counts]))
    similarity = pd.DataFrame(rows)
    similarity.to_csv(OUTPUT / "similarity.tsv", sep="\t", index=False, float_format="%.4g")

    calls = pd.read_csv("reports/analysis/cross_species_heat/gene_calls.tsv", sep="\t", index_col=0)
    group = assign_groups(calls.description)
    z = pd.DataFrame({n: (t.effect_size / t.standard_error).reindex(group.index) for n, t in tables.items()})
    medians = z.groupby(group).median()
    medians.insert(0, "genes", group.value_counts())
    medians.to_csv(OUTPUT / "gene_groups.tsv", sep="\t", float_format="%.3f", index_label="group")

    family = pd.read_csv(OUTPUT / "family_genes.tsv", sep="\t").set_index("gene_id").family
    family = family[family.isin(TESTED)]
    parts = []
    for name, path in COUNTS.items():
        table = pd.read_csv(args.root / path, sep="\t", index_col=0)
        table = table[table.index.isin(family.index)]
        table = table.groupby(family[table.index]).sum().stack().rename("normalized_count").reset_index()
        table.columns = ["family", "library", "normalized_count"]
        table.insert(0, "contrast", name)
        parts.append(table)
    pd.concat(parts).to_csv(OUTPUT / "family_counts.tsv", sep="\t", index=False, float_format="%.1f")
    print(similarity.round(4).to_string(), medians.round(2).T.to_string(), sep="\n\n")


if __name__ == "__main__":
    main()
