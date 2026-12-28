"""Why does the oyster harmful-algae response resemble mussel heat? Exploratory, post hoc.

Follows up Analysis 4 of compare_cross_species_heat.py; none of this was planned in advance.

  exploratory_similarity.tsv    correlation of each oyster gill contrast with mussel heat: raw, corrected for
                                sampling noise, without four gene groups, and given expression, length and mapping rate
  exploratory_gene_groups.tsv   median z per gene group and contrast
  exploratory_heat_shock.tsv    classic heat-shock genes, every paralog, by contrast
  exploratory_permutation.tsv   Atlantic mussel label shuffles: algae correlation, and ER and cilia group shifts

usage: explore_heat_algae_similarity.py --atlantic-dir PRJNA1050756 --reference-dir GCF_963676685.1
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_cross_species_heat as heat  # noqa: E402

HARMONIZED = Path("data/harmonized")
OYSTER = {
    "oyster_35C_2h": "CGIG_HEAT_RNASEQ_PRJNA516762", "oyster_35C_6h": "CGIG_HEAT6H_RNASEQ_PRJNA407831",
    "oyster_35C_24h": "CGIG_HEAT24H_RNASEQ_PRJNA407831", "oyster_30C": "CGIG_HEAT_RNASEQ_PRJNA913164",
    "oyster_algae": "CGIG_HAB_RNASEQ_PRJEB18614", "oyster_salinity": "CGIG_SALINITY_RNASEQ_PRJNA756710",
}
MUSSEL = {
    "mussel_atlantic_25C": heat.MUSSEL[heat.ATLANTIC], "mussel_norway_25C": heat.MUSSEL[heat.NORWAY],
    "mussel_atlantic_30C": heat.ATLANTIC_ALTERNATIVES["30C"],
}
PRIMARY = ["mussel_atlantic_25C", "mussel_norway_25C"]
# First match wins, so each gene has one group.
GROUPS = {
    "ER folding and secretion": r"endoplasmic|disulfide|calreticulin|calnexin|sec6[123]|translocon|"
                                r"glycosyltransferase subunit|signal peptid|signal recognition|astrocyte-derived|"
                                r"hypoxia up-reg|canopy|glucose-regulated|dnaj homolog subfamily (?:b member 11|"
                                r"c member 3)|sel-1|neutral alpha-gluc|stromal cell-derived factor 2|derlin",
    "RNA processing and translation": r"ribonucleoprotein|splicing|ribosom|rrna|trna|translation initiation|"
                                      r"elongation factor|rna helicase|exportin|nucleolar|exosome",
    "mitochondrial and cytosolic chaperones": r"heat shock|t-complex protein|chaperonin|stress-70|"
                                              r"stress-induced-phos|import inner|bag family|hsp90",
    "cilia and microtubules": r"cili|flagell|dynein|tektin|tubulin|radial spoke|intraflagell|enkurin|centrosom|"
                              r"kinesin|doublecortin|axonem|sperm-associated|basal body|spag",
}
HEAT_SHOCK = r"heat shock|alpha-crystallin|BAG family molecular chaperone regulator 3|chaperone BiP|stress-70"
MIN_RELIABILITY = 0.2


def assign_groups(descriptions):
    group = pd.Series("other", index=descriptions.index)
    for name, pattern in GROUPS.items():
        hit = descriptions.fillna("").str.contains(pattern, case=False)
        group[(group == "other") & hit] = name
    return group


def reliability(effect, error):
    """Share of the variance in fold changes that is not sampling error, within the 1st-99th percentiles."""
    low, high = effect.quantile([0.01, 0.99])
    kept = effect.between(low, high)
    return 1 - (error[kept] ** 2).mean() / effect[kept].var()


def partial_spearman(a, b, covariates):
    ranked = pd.concat([a, b] + covariates, axis=1).dropna().rank().to_numpy()
    design = np.column_stack([np.ones(len(ranked)), ranked[:, 2:]])
    residual = ranked[:, :2] - design @ np.linalg.lstsq(design, ranked[:, :2], rcond=None)[0]
    return np.corrcoef(residual.T)[0, 1]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--atlantic-dir", type=Path, required=True, help="PRJNA1050756 analysis directory")
    parser.add_argument("--reference-dir", type=Path, required=True, help="holds tx2gene.tsv for GCF_963676685.1")
    parser.add_argument("--output-dir", type=Path, default=Path("reports/analysis/cross_species_heat"))
    args = parser.parse_args()

    calls = pd.read_csv(args.output_dir / "gene_calls.tsv", sep="\t", index_col=0)
    genes = calls.index
    records = {name: heat.load_record(HARMONIZED / (record + ".tsv")) for name, record in {**OYSTER, **MUSSEL}.items()}
    tables = {name: heat.one_to_one(r) if name in MUSSEL else r.set_index("feature_id_standardized")
              for name, r in records.items()}
    effect = pd.DataFrame({name: t.effect_size.reindex(genes) for name, t in tables.items()})
    error = pd.DataFrame({name: t.standard_error.reindex(genes) for name, t in tables.items()})

    group = assign_groups(calls.description)
    medians = (effect / error).groupby(group).median()
    medians.insert(0, "genes", group.value_counts())
    medians.to_csv(args.output_dir / "exploratory_gene_groups.tsv", sep="\t", float_format="%.3f", index_label="group")

    # Atlantic counts, renamed to M. gigas GeneIDs, and gene covariates from them.
    counts = pd.read_csv(args.atlantic_dir / "deseq2/T1_both/T25_vs_T20_normalized_counts.tsv", sep="\t", index_col=0)
    names = records[PRIMARY[0]]
    names = names[names.mapping_confidence == "one-to-one ortholog"].set_index("feature_id_original")
    names = names.feature_id_standardized
    names = names[names.isin(genes)]
    counts = counts.loc[counts.index.intersection(names.index)]
    counts.index = names[counts.index].to_numpy()
    logs = np.log2(counts + 1)
    cell = pd.Series([c[:4] for c in logs], index=logs.columns)
    qc = pd.read_csv("reports/analysis/PRJNA1050756/salmon_qc_T1.tsv", sep="\t").set_index("sample")
    rate = qc.mapping_rate_percent.reindex(logs.columns)
    rate = rate - rate.groupby(cell).transform("mean")
    centred = logs - logs.T.groupby(cell).transform("mean").T
    mapping = (centred @ rate / (rate @ rate)).reindex(genes)
    tx2gene = pd.read_csv(args.reference_dir / "tx2gene.tsv", sep="\t", header=None, usecols=[0, 1], names=["Name", "gene"])
    quant = sorted((args.atlantic_dir / "salmon").glob("*/quant.sf"))[0]
    length = pd.read_csv(quant, sep="\t", usecols=["Name", "Length"]).merge(tx2gene, on="Name").groupby("gene").Length.max()
    length.index = ["NCBI:GeneID:" + str(g).split(":")[-1].replace("LOC", "") for g in length.index]
    length = length[length.index.isin(names.index)]
    length.index = names[length.index].to_numpy()
    covariates = [logs.mean(axis=1).reindex(genes), length.reindex(genes), mapping]
    if covariates[1].notna().mean() < 0.9:
        raise ValueError("Transcript lengths matched too few genes")

    rows = []
    for mussel in PRIMARY:
        for oyster in OYSTER:
            a, b = effect[oyster], effect[mussel]
            ra, rb = reliability(a, error[oyster]), reliability(b, error[mussel])
            raw = a.corr(b, method="spearman")
            other = group == "other"
            rows.append({"mussel": mussel, "oyster": oyster, "spearman": raw, "oyster_reliability": ra,
                         "noise_corrected": raw / np.sqrt(ra * rb) if min(ra, rb) >= MIN_RELIABILITY else np.nan,
                         "spearman_without_four_groups": a[other].corr(b[other], method="spearman"),
                         "partial_expression_length_mapping": partial_spearman(a, b, covariates)})
    similarity = pd.DataFrame(rows)
    similarity.to_csv(args.output_dir / "exploratory_similarity.tsv", sep="\t", float_format="%.3f", index=False)

    # Classic heat-shock genes keep every paralog, so each species is listed by its own gene.
    text = pd.concat([pd.read_csv(p, sep="\t", usecols=["feature_id_standardized", "description"])
                      for p in sorted(Path("reports/analysis").glob("PRJ*/refseq_gene_annotations.tsv"))]).dropna()
    text = text.drop_duplicates("feature_id_standardized").set_index("feature_id_standardized").description
    text = text[text.str.contains(HEAT_SHOCK, case=False)]
    parts = []
    for contrasts, key in ((OYSTER, "feature_id_standardized"), (MUSSEL, "feature_id_original")):
        columns = {}
        for name in contrasts:
            record = records[name].set_index(key)
            record = record[record.index.isin(text.index)]
            columns["lfc_" + name], columns["fdr_" + name] = record.effect_size, record.adjusted_p_value
        part = pd.DataFrame(columns)
        part.insert(0, "species", "oyster" if contrasts is OYSTER else "mussel")
        parts.append(part)
    table = pd.concat(parts)
    table.insert(1, "description", text.reindex(table.index))
    families = pd.concat(heat.load_families("data/mappings/orthologs/mgigas_orthogroups_v9.tsv.gz"))
    table.insert(2, "orthogroup", families.reindex(table.index))
    table.sort_values(["orthogroup", "species"]).to_csv(args.output_dir / "exploratory_heat_shock.tsv", sep="\t",
                                                        float_format="%.3g", index_label="gene_id")

    algae = heat.permutation(counts, effect.oyster_algae.dropna())
    shuffles = [{"statistic": "spearman with oyster algae", "observed": algae["observed"], "p": algae["p"]}]
    sources = np.array([c[:2] for c in logs])
    truth = np.array([c[2:4] == "25" for c in logs])
    labels = heat.source_relabelings(sources, truth, heat.RELABELINGS, np.random.default_rng(heat.SEED))
    changes = heat.blocked_changes(logs.to_numpy(), sources, labels.astype(float))
    for name in ("ER folding and secretion", "cilia and microtubules"):
        member = (group.reindex(logs.index) == name).to_numpy()
        shift = np.median(changes[member], axis=0) - np.median(changes[~member], axis=0)
        shuffles.append({"statistic": name + ": median log2 change against other genes", "observed": shift[0],
                         "p": ((np.abs(shift[1:]) >= abs(shift[0])).sum() + 1) / len(shift)})
    shuffles = pd.DataFrame(shuffles)
    shuffles.to_csv(args.output_dir / "exploratory_permutation.tsv", sep="\t", float_format="%.4g", index=False)
    print(similarity.round(3).to_string(), medians.round(2).T.to_string(), shuffles.to_string(), sep="\n\n")


if __name__ == "__main__":
    main()
