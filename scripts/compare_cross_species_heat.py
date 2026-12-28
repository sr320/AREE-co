"""Which gill heat responses are shared by Pacific oyster and blue mussel?

Implements reports/analysis/cross_species_heat/PLAN.md, which was committed before this script was run.
Direction and overlap are compared; fold changes are never pooled across species. The BioProject is the
independent unit: three for oyster (PRJNA407831's 6 h and 24 h contrasts are collapsed with their
shared-control covariance) and two for mussel.

  concordance.tsv   Analyses 1 and 4: correlations of mussel heat with oyster heat and non-heat records,
                    and the permutation of Atlantic mussel temperature labels
  gene_calls.tsv    Analysis 2: every gene of the primary one-to-one set, with its shared/opposite call
  family_calls.tsv  Analysis 3: the same rules applied to orthogroups
  sensitivity.tsv   number of shared genes and families under each sensitivity version
  sensitivity_shared_genes.tsv  the genes called shared in any version

usage: compare_cross_species_heat.py --atlantic-counts T25_vs_T20_normalized_counts.tsv
"""

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_medu_heat_records import blocked_changes, ranks, source_relabelings  # noqa: E402

from aree.meta_analysis.random_effects import _pool  # noqa: E402
from aree.meta_analysis.synthesis import benjamini_hochberg  # noqa: E402

OYSTER = {
    "PRJNA407831": ["CGIG_HEAT6H_RNASEQ_PRJNA407831", "CGIG_HEAT24H_RNASEQ_PRJNA407831"],
    "PRJNA516762": ["CGIG_HEAT_RNASEQ_PRJNA516762"],
    "PRJNA913164": ["CGIG_HEAT_RNASEQ_PRJNA913164"],
}
ATLANTIC, NORWAY = "PRJNA1050756", "PRJNA1369971"
MUSSEL = {ATLANTIC: "MEDU_HEAT_RNASEQ_PRJNA1050756", NORWAY: "MEDU_HEAT_RNASEQ_PRJNA1369971"}
ATLANTIC_ALTERNATIVES = {"30C": "MEDU_HEAT_30C_RNASEQ_PRJNA1050756", "34d": "MEDU_HEAT_34D_RNASEQ_PRJNA1050756"}
NON_HEAT = {
    "PRJNA756710 salinity": ["CGIG_SALINITY_RNASEQ_PRJNA756710"],
    "PRJEB18614 harmful algae": ["CGIG_HAB_RNASEQ_PRJEB18614"],
    "PRJNA856813 tire": ["CGIG_TIRELEACHATE_RNASEQ_PRJNA856813", "CGIG_TIREPARTICLE_RNASEQ_PRJNA856813"],
}
ROCK_OYSTER = "SGLO_HEAT_RNASEQ_PRJNA289038"
NAMED_FAMILIES = {
    "HSP70": r"heat shock (?:protein )?(?:cognate )?(?:70|68|71)|hsp70|heat shock 70",
    "HSP90": r"heat shock protein (?:hsp )?(?:83|90)|endoplasmin",
    "small HSP/crystallin": r"alpha-crystallin|hsp-?1[26]|small heat shock|heat shock protein (?:beta|hsp-?16|27)",
    "ER chaperones": r"\bbip\b|endoplasmic reticulum chaperone|calreticulin|protein disulfide|astrocyte-derived",
}
FDR = 0.05
RHO = 0.5
RELABELINGS = 2000
SEED = 20261228


def upper_p(z):
    """One-sided P(Z >= z)."""
    return np.array([0.5 * math.erfc(value / math.sqrt(2)) if value == value else np.nan for value in z])


def load_record(path):
    """Tested rows of a harmonized record: adjusted p-value and standard error present."""
    table = pd.read_csv(path, sep="\t", usecols=["feature_id_original", "feature_id_standardized", "mapping_confidence",
                                                 "effect_size", "standard_error", "adjusted_p_value"], low_memory=False)
    return table[table.adjusted_p_value.notna() & (table.standard_error > 0)]


def one_to_one(record):
    kept = record[record.mapping_confidence == "one-to-one ortholog"]
    return kept.set_index("feature_id_standardized")[["effect_size", "standard_error"]]


def collapse_pair(first, second, rho):
    """GLS mean of two contrasts that share controls; a gene tested in only one keeps that contrast.

    Weights are held nonnegative, as in aree.meta_analysis: otherwise the noisier contrast can get a
    negative weight and push the estimate outside the two it summarizes.
    """
    joined = first.join(second, how="outer", lsuffix="_a", rsuffix="_b")
    ya, yb = joined.effect_size_a, joined.effect_size_b
    sa, sb = joined.standard_error_a, joined.standard_error_b
    cov = rho * sa * sb
    wa, wb = (sb ** 2 - cov).clip(lower=0), (sa ** 2 - cov).clip(lower=0)
    total = wa + wb
    wa, wb = wa / total, wb / total
    effect = wa * ya + wb * yb
    variance = wa ** 2 * sa ** 2 + wb ** 2 * sb ** 2 + 2 * wa * wb * cov
    effect = effect.where(ya.notna() & yb.notna(), ya.fillna(yb))
    error = np.sqrt(variance).where(ya.notna() & yb.notna(), sa.fillna(sb))
    return pd.DataFrame({"effect_size": effect, "standard_error": error})


def study_matrix(studies):
    """Effects and standard errors, one column per BioProject, over the union of tested genes."""
    effects = pd.DataFrame({name: table.effect_size for name, table in studies.items()})
    errors = pd.DataFrame({name: table.standard_error for name, table in studies.items()})
    return effects, errors


def directional_p(effects, errors):
    z = effects / errors
    up = z.apply(upper_p)
    down = (-z).apply(upper_p)
    return up, down


def at_least_two(p):
    """Partial conjunction p: support from two or more studies. NaN when fewer than two were tested.

    With n tested studies this is (n - 1) times the second-smallest p-value (Bonferroni), so two
    studies must both support the gene and three need any two.
    """
    values = np.sort(p.to_numpy(float), axis=1)  # NaN sorts last
    n = p.notna().sum(axis=1).to_numpy()
    second = values[:, 1]
    return pd.Series(np.where(n >= 2, np.minimum(1, (n - 1) * second), np.nan), index=p.index)


def every_study(p):
    return p.max(axis=1).where(p.notna().all(axis=1))


def conjunction(oyster_up, oyster_down, mussel_up, mussel_down):
    """Shared and opposite calls from the species-level directional p-values, over a common index."""
    out = pd.DataFrame({"oyster_p_up": oyster_up, "oyster_p_down": oyster_down,
                        "mussel_p_up": mussel_up, "mussel_p_down": mussel_down}).dropna()
    both_up = out[["oyster_p_up", "mussel_p_up"]].max(axis=1)
    both_down = out[["oyster_p_down", "mussel_p_down"]].max(axis=1)
    oyster_up_only = out[["oyster_p_up", "mussel_p_down"]].max(axis=1)
    oyster_down_only = out[["oyster_p_down", "mussel_p_up"]].max(axis=1)
    out["shared_direction"] = np.where(both_up <= both_down, "up", "down")
    out["shared_fdr"] = benjamini_hochberg((2 * np.minimum(both_up, both_down)).clip(upper=1).tolist())
    out["opposite_fdr"] = benjamini_hochberg((2 * np.minimum(oyster_up_only, oyster_down_only)).clip(upper=1).tolist())
    out["shared_up_p"], out["shared_down_p"] = both_up, both_down
    out["call"] = "unresolved"
    out.loc[out.opposite_fdr < FDR, "call"] = "opposite"
    out.loc[out.shared_fdr < FDR, "call"] = "shared_" + out.shared_direction
    return out


def gene_calls(oyster, mussel):
    """Analysis 2 on ``{BioProject: table}`` for each species."""
    o_up, o_down = directional_p(*study_matrix(oyster))
    m_up, m_down = directional_p(*study_matrix(mussel))
    return conjunction(at_least_two(o_up), at_least_two(o_down), every_study(m_up), every_study(m_down))


def simes(p_values, groups):
    """Simes p per group."""
    frame = pd.DataFrame({"p": np.asarray(p_values, float), "g": np.asarray(groups)}).dropna().sort_values(["g", "p"])
    by = frame.groupby("g").p
    frame["s"] = frame.p * by.transform("size") / (by.cumcount() + 1)
    return frame.groupby("g").s.min().clip(upper=1)


def family_p(studies, families):
    """Simes p per orthogroup and study, up and down. ``families`` maps gene ID to orthogroup."""
    up, down = {}, {}
    for name, table in studies.items():
        table = table[table.index.isin(families.index)]
        groups = families[table.index].to_numpy()
        z = table.effect_size / table.standard_error
        up[name], down[name] = simes(upper_p(z), groups), simes(upper_p(-z), groups)
    return pd.DataFrame(up), pd.DataFrame(down)


def family_calls(oyster, mussel, oyster_families, mussel_families):
    o_up, o_down = family_p(oyster, oyster_families)
    m_up, m_down = family_p(mussel, mussel_families)
    out = conjunction(at_least_two(o_up), at_least_two(o_down), every_study(m_up), every_study(m_down))
    # Different members can move in opposite directions, so each direction is tested on its own as well.
    up = pd.Series(benjamini_hochberg((2 * out.shared_up_p).clip(upper=1).tolist()), index=out.index) < FDR
    down = pd.Series(benjamini_hochberg((2 * out.shared_down_p).clip(upper=1).tolist()), index=out.index) < FDR
    out.loc[up & down, "call"] = "shared_mixed"
    return out


def spearman(a, b):
    shared = a.index.intersection(b.index)
    return a[shared].corr(b[shared], method="spearman"), len(shared)


def pooled_oyster_effect(effects, errors):
    """REML pooled effect per gene, from the engine used by the committed oyster strata."""
    names = list(effects.columns)
    pooled = [_pool(y, s, names, method="reml")["pooled_effect"]
              for y, s in zip(effects.to_numpy().tolist(), errors.to_numpy().tolist())]
    return pd.Series(pooled, index=effects.index)


def permutation(counts, reference, relabelings=RELABELINGS, seed=SEED):
    """Correlation of blocked log-count changes with ``reference`` under shuffled temperature labels.

    ``counts`` has gene rows and library columns named like NS25T1_S19 (source, temperature, time).
    """
    genes = counts.index.intersection(reference.index)
    sources = np.array([name[:2] for name in counts.columns])
    truth = np.array([name[2:4] != "20" for name in counts.columns])
    labels = source_relabelings(sources, truth, relabelings, np.random.default_rng(seed))
    changes = blocked_changes(np.log2(counts.loc[genes].to_numpy() + 1), sources, labels.astype(float))
    rho = (ranks(reference[genes].to_numpy()).T @ ranks(changes))[0]
    observed, null = rho[0], rho[1:]
    extreme = int((np.abs(null) >= abs(observed) - 1e-12).sum())
    return {"genes": len(genes), "observed": observed, "relabelings": len(null), "as_extreme": extreme,
            "p": (extreme + 1) / (len(null) + 1), "null_mean": null.mean(), "null_max_abs": np.abs(null).max(),
            "null_q95_abs": np.quantile(np.abs(null), 0.95)}


def load_oyster(harmonized, rho=RHO, by="feature_id_standardized"):
    studies = {}
    for project, records in OYSTER.items():
        tables = [load_record(harmonized / (r + ".tsv")).set_index(by)[["effect_size", "standard_error"]]
                  for r in records]
        studies[project] = tables[0] if len(tables) == 1 else collapse_pair(*tables, rho=rho)
    return studies


def load_families(path):
    table = pd.read_csv(path, sep="\t", usecols=["feature_id_standardized", "ortholog_reference", "medul_genes"])
    table = table.dropna(subset=["ortholog_reference"])
    oyster = table.drop_duplicates("feature_id_standardized").set_index("feature_id_standardized").ortholog_reference
    mussel = table.dropna(subset=["medul_genes"]).assign(gene=lambda t: t.medul_genes.str.split(";")).explode("gene")
    mussel = mussel.drop_duplicates("gene").set_index("gene").ortholog_reference
    return oyster, mussel


def robustness(primary, versions):
    """PLAN.md rule: direction kept in every version, and FDR < 0.05 in at least three of four checks.

    ``versions`` maps check name to a list of call tables; a check passes only if all its versions do.
    A gene that cannot be tested in a version fails that check but does not count as reversed.
    """
    shared = primary[primary.call.str.startswith("shared")]
    passed = pd.Series(0, index=shared.index)
    kept = pd.Series(True, index=shared.index)
    for tables in versions.values():
        ok = pd.Series(True, index=shared.index)
        for table in tables:
            row = table.reindex(shared.index)
            same = row.shared_direction == shared.shared_direction
            kept &= same | row.shared_direction.isna()
            ok &= same & (row.shared_fdr < FDR)
        passed += ok.astype(int)
    return pd.DataFrame({"checks_passed": passed, "direction_kept": kept, "robust": kept & (passed >= 3)})


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--atlantic-counts", type=Path, required=True,
                        help="DESeq2 normalized counts of the PRJNA1050756 T1 25 v 20 C fit")
    parser.add_argument("--harmonized", type=Path, default=Path("data/harmonized"))
    parser.add_argument("--orthogroups", type=Path, default=Path("data/mappings/orthologs/mgigas_orthogroups_v9.tsv.gz"))
    parser.add_argument("--output-dir", type=Path, default=Path("reports/analysis/cross_species_heat"))
    args = parser.parse_args()

    def harmonized(record):
        return load_record(args.harmonized / (record + ".tsv"))

    oyster = load_oyster(args.harmonized)
    mussel_records = {project: harmonized(record) for project, record in MUSSEL.items()}
    mussel = {project: one_to_one(record) for project, record in mussel_records.items()}
    alternatives = {name: one_to_one(harmonized(record)) for name, record in ATLANTIC_ALTERNATIVES.items()}

    # Analysis 2
    genes = gene_calls(oyster, mussel)
    o_effect, o_error = study_matrix(oyster)
    m_effect, _ = study_matrix(mussel)

    # Sensitivity
    without = {project: {k: v for k, v in oyster.items() if k != project} for project in OYSTER}
    in_all = genes.index[o_effect.loc[genes.index].notna().all(axis=1)]
    restricted = {k: v[v.index.isin(in_all)] for k, v in oyster.items()}
    versions = {
        "leave one oyster study out": {"without " + p: gene_calls(s, mussel) for p, s in without.items()},
        "other Atlantic contrast": {name: gene_calls(oyster, {ATLANTIC: table, NORWAY: mussel[NORWAY]})
                                    for name, table in alternatives.items()},
        "genes tested in all five studies": {"all five": gene_calls(restricted, mussel)},
        "shared-control rho": {"rho {}".format(r): gene_calls(load_oyster(args.harmonized, r), mussel)
                               for r in (0.0, 0.8)},
    }
    robust = robustness(genes, {check: list(tables.values()) for check, tables in versions.items()})
    rows = []
    for check, tables in {"primary": {"primary": genes}, **versions}.items():
        for name, table in tables.items():
            common = genes.index[genes.call.str.startswith("shared")].intersection(table.index)
            rows.append({"check": check, "version": name, "genes_tested": len(table),
                         "shared_up": int((table.call == "shared_up").sum()),
                         "shared_down": int((table.call == "shared_down").sum()),
                         "opposite": int((table.call == "opposite").sum()),
                         "primary_shared_testable": len(common),
                         "primary_shared_same_direction": int((table.shared_direction[common]
                                                               == genes.shared_direction[common]).sum()),
                         "primary_shared_still_shared": int((table.call[common] == genes.call[common]).sum())})
    sensitivity = pd.DataFrame(rows)

    # Analysis 1
    index = genes.index
    pooled = pooled_oyster_effect(o_effect.loc[index], o_error.loc[index])
    concordance = []
    for project in MUSSEL:
        rho, n = spearman(m_effect[project][index], pooled)
        concordance.append({"analysis": 1, "mussel": project, "oyster": "pooled heat", "kind": "heat",
                            "spearman": rho, "genes": n})
    for name, table in alternatives.items():
        rho, n = spearman(table.effect_size[table.index.isin(index)], pooled)
        concordance.append({"analysis": 1, "mussel": ATLANTIC + " " + name, "oyster": "pooled heat", "kind": "heat",
                            "spearman": rho, "genes": n})
    counts = pd.read_csv(args.atlantic_counts, sep="\t", index_col=0)
    names = mussel_records[ATLANTIC]
    names = names[names.mapping_confidence == "one-to-one ortholog"].set_index("feature_id_original")
    counts = counts[counts.index.isin(names.index)]
    counts.index = names.feature_id_standardized[counts.index].to_numpy()
    counts = counts[counts.index.isin(index)]
    perm = permutation(counts, pooled)

    # Analysis 4
    non_heat = {name: [harmonized(r).set_index("feature_id_standardized").effect_size for r in records]
                for name, records in NON_HEAT.items()}
    for project in MUSSEL:
        for name, table in oyster.items():
            rho, n = spearman(m_effect[project][index], table.effect_size[table.index.isin(index)])
            concordance.append({"analysis": 4, "mussel": project, "oyster": name, "kind": "heat", "spearman": rho,
                                "genes": n})
        for name, effects in non_heat.items():
            pairs = [spearman(m_effect[project][index], effect[effect.index.isin(index)]) for effect in effects]
            concordance.append({"analysis": 4, "mussel": project, "oyster": name, "kind": "non-heat",
                                "spearman": float(np.mean([p[0] for p in pairs])),
                                "genes": int(np.mean([p[1] for p in pairs]))})
    concordance = pd.DataFrame(concordance)
    for key, value in perm.items():
        concordance.loc[0, "permutation_" + key] = value

    # Analysis 3
    o_family, m_family = load_families(args.orthogroups)
    m_all = {project: record.set_index("feature_id_original")[["effect_size", "standard_error"]]
             for project, record in mussel_records.items()}
    families = family_calls(oyster, m_all, o_family, m_family)

    alternative_all = {name: harmonized(record).set_index("feature_id_original")[["effect_size", "standard_error"]]
                       for name, record in ATLANTIC_ALTERNATIVES.items()}
    family_versions = {"primary": families}
    for project, studies in without.items():
        family_versions["without " + project] = family_calls(studies, m_all, o_family, m_family)
    for name, table in alternative_all.items():
        family_versions[name] = family_calls(oyster, {ATLANTIC: table, NORWAY: m_all[NORWAY]}, o_family, m_family)
    for r in (0.0, 0.8):
        family_versions["rho {}".format(r)] = family_calls(load_oyster(args.harmonized, r), m_all, o_family, m_family)
    shared_families = families.index[families.call.str.startswith("shared")]
    sensitivity["shared_families"] = sensitivity.version.map(
        {v: int(t.call.str.startswith("shared").sum()) for v, t in family_versions.items()}).astype("Int64")
    for family in shared_families:
        sensitivity["fdr_" + family] = sensitivity.version.map(
            {v: t.shared_fdr.get(family) for v, t in family_versions.items()})

    # Annotation
    o_text = pd.concat([pd.read_csv(p, sep="\t", usecols=["feature_id_standardized", "description"]) for p in
                        sorted(Path("reports/analysis").glob("PRJ*/refseq_gene_annotations.tsv"))])
    text = o_text.dropna().drop_duplicates("feature_id_standardized").set_index("feature_id_standardized").description
    everything = {"primary": genes, **{name: t for tables in versions.values() for name, t in tables.items()}}
    listed = pd.concat([t[t.call.str.startswith("shared")].assign(version=v) for v, t in everything.items()])
    listed = listed[["version", "call", "shared_fdr"]]
    listed.insert(1, "description", text.reindex(listed.index))
    genes = genes.join(robust)
    genes.insert(0, "description", text.reindex(genes.index))
    for project in OYSTER:
        genes["oyster_lfc_" + project] = o_effect[project].reindex(genes.index)
    for project in MUSSEL:
        genes["mussel_lfc_" + project] = m_effect[project].reindex(genes.index)
    rock = one_to_one(harmonized(ROCK_OYSTER)).effect_size
    genes["rock_oyster_lfc_exploratory"] = rock.reindex(genes.index)
    genes["orthogroup"] = o_family.reindex(genes.index)

    members = pd.concat([o_family, m_family])
    described = pd.DataFrame({"orthogroup": members, "description": text.reindex(members.index)}).dropna()
    families.insert(0, "description", described.groupby("orthogroup").description.agg(lambda d: d.value_counts().index[0])
                    .reindex(families.index))
    for name, pattern in NAMED_FAMILIES.items():
        hits = described[described.description.str.contains(pattern, case=False, regex=True)].groupby("orthogroup").size()
        share = hits / described.groupby("orthogroup").size()
        families.loc[families.index.isin(share.index[share >= 0.5]), "named_family"] = name
    tested_oyster = o_family[o_family.index.isin(o_effect.index)].value_counts()
    tested_mussel = m_family[m_family.index.isin(m_all[ATLANTIC].index)].value_counts()
    families["oyster_genes_tested"] = tested_oyster.reindex(families.index).fillna(0).astype(int)
    families["mussel_genes_tested"] = tested_mussel.reindex(families.index).fillna(0).astype(int)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    genes.sort_values("shared_fdr").to_csv(args.output_dir / "gene_calls.tsv", sep="\t", float_format="%.4g",
                                           index_label="feature_id_standardized")
    families.sort_values("shared_fdr").to_csv(args.output_dir / "family_calls.tsv", sep="\t", float_format="%.4g",
                                              index_label="orthogroup")
    concordance.to_csv(args.output_dir / "concordance.tsv", sep="\t", float_format="%.4g", index=False)
    sensitivity.to_csv(args.output_dir / "sensitivity.tsv", sep="\t", float_format="%.4g", index=False)
    listed.to_csv(args.output_dir / "sensitivity_shared_genes.tsv", sep="\t", float_format="%.4g",
                  index_label="feature_id_standardized")
    print(concordance.to_string(), sensitivity.to_string(), sep="\n\n")
    print("\nrobust shared genes:", int((genes.robust == True).sum()))  # noqa: E712
    print(families.call.value_counts().to_string())
    print(families[families.named_family.notna()][["named_family", "description", "call", "shared_fdr",
                                                   "oyster_genes_tested", "mussel_genes_tested"]].to_string())


if __name__ == "__main__":
    main()
