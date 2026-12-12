"""Compare the seven sea star wasting records gene by gene, without pooling them.

The records cover two species. Pisaster ochraceus (POCH) contributes three field tissues
from one set of animals (PRJNA603587: dermis, pyloric caecum, tube feet) and laboratory
epidermal biopsies (PRJNA934423). Pycnopodia helianthoides (PHEL) contributes two
coelomocyte challenges (PRJNA1440140 with whole homogenate, PRJNA270176 with the
0.22 um filtrate) and coelomic fluid from the exposure experiment that identified
Vibrio pectenicida (PRJNA1195080, experiment E2). Genes are compared within species directly and across species through
the DIAMOND reciprocal-best-hit pairs from scripts/build_poch_phel_rbh.py, which avoids
the phylum-distant M. gigas orthology used for harmonization.

The three PRJNA603587 tissues share animals, so they count as one dependence group when
the script asks how many independent experiments agree on a gene. Core genes are defined
on the two coelomocyte challenges (CORE_PHEL) and at least one POCH record, so the
PRJNA1195080 record tests whether the core replicates in a third, independent challenge.
"""

import argparse
import glob
import itertools
import math
from pathlib import Path

import numpy as np
import pandas as pd

FDR = 0.05
RECORDS = [
    # (short label, study_id, species, dependence group)
    ("POCH_dermis", "POCH_SSWD_DERMIS_RNASEQ_PRJNA603587", "POCH", "PRJNA603587"),
    ("POCH_pyloric", "POCH_SSWD_PYLORIC_RNASEQ_PRJNA603587", "POCH", "PRJNA603587"),
    ("POCH_tubefeet", "POCH_SSWD_TUBEFEET_RNASEQ_PRJNA603587", "POCH", "PRJNA603587"),
    ("POCH_epidermis", "POCH_SSWD_RNASEQ_PRJNA934423", "POCH", "PRJNA934423"),
    ("PHEL_homogenate", "PHEL_SSWD_RNASEQ_PRJNA1440140", "PHEL", "PRJNA1440140"),
    ("PHEL_filtrate", "PHEL_SSWD_RNASEQ_PRJNA270176", "PHEL", "PRJNA270176"),
    ("PHEL_coelomic", "PHEL_SSWD_RNASEQ_PRJNA1195080", "PHEL", "PRJNA1195080"),
]
CORE_PHEL = ["PHEL_homogenate", "PHEL_filtrate"]
REPLICATION = "PHEL_coelomic"
LABELS = [r[0] for r in RECORDS]
GROUPS = {r[0]: r[3] for r in RECORDS}
DEFAULT_RBH = Path("data/mappings/orthologs/poch_phel_rbh_diamond.tsv")
DEFAULT_OUTPUT = Path("reports/analysis/sswd_cross_study")


def load_record(processed_dir, study_id):
    table = pd.read_csv(Path(processed_dir) / "{}_rnaseq.tsv".format(study_id), sep="\t")
    table = table[["feature_id_original", "effect_size", "standard_error", "adjusted_p_value"]]
    if table.feature_id_original.duplicated().any():
        raise ValueError("{} has duplicate genes".format(study_id))
    return table.rename(columns={"feature_id_original": "gene", "effect_size": "lfc",
                                 "standard_error": "se", "adjusted_p_value": "padj"})


def build_matrix(records, rbh):
    """Return one row per POCH-anchored gene pair with every record's LFC and padj.

    records maps label -> table (gene, lfc, se, padj). POCH genes key the rows; PHEL
    genes join through the reciprocal-best-hit pairs, so PHEL genes without a POCH
    partner are dropped and POCH genes without a PHEL partner keep blank PHEL columns.
    """
    phel_to_poch = dict(zip(rbh.phel_gene, rbh.poch_gene))
    frames = []
    for label, species, _ in [(r[0], r[2], r[3]) for r in RECORDS]:
        t = records[label].copy()
        if species == "PHEL":
            t["poch_gene"] = t.gene.map(phel_to_poch)
            t = t.dropna(subset=["poch_gene"]).rename(columns={"gene": "phel_gene"})
            t = t[["poch_gene", "phel_gene", "lfc", "padj"]]
        else:
            t = t.rename(columns={"gene": "poch_gene"})[["poch_gene", "lfc", "padj"]]
        t = t.set_index("poch_gene")
        t = t.drop(columns="phel_gene", errors="ignore")  # rebuilt from the RBH pairs below
        t.columns = ["lfc_" + label, "padj_" + label]
        frames.append(t)
    matrix = pd.concat(frames, axis=1, join="outer")
    matrix.index.name = "poch_gene"
    matrix.insert(0, "phel_gene", matrix.index.map(dict(zip(rbh.poch_gene, rbh.phel_gene))))
    return matrix.reset_index()


def classify(matrix):
    """Add per-gene counts of significant records and a cross-species call."""
    m = matrix.copy()
    sig_up, sig_down = {}, {}
    for label in LABELS:
        sig = m["padj_" + label] < FDR
        sig_up[label] = sig & (m["lfc_" + label] > 0)
        sig_down[label] = sig & (m["lfc_" + label] < 0)
    up = pd.DataFrame(sig_up)
    down = pd.DataFrame(sig_down)
    m["n_records_tested"] = m[["lfc_" + lab for lab in LABELS]].notna().sum(axis=1)
    m["n_records_sig_up"] = up.sum(axis=1)
    m["n_records_sig_down"] = down.sum(axis=1)
    groups = sorted(set(GROUPS.values()))
    up_g = pd.DataFrame({g: up[[lab for lab in LABELS if GROUPS[lab] == g]].any(axis=1) for g in groups})
    down_g = pd.DataFrame({g: down[[lab for lab in LABELS if GROUPS[lab] == g]].any(axis=1) for g in groups})
    m["n_experiments_sig_up"] = up_g.sum(axis=1)
    m["n_experiments_sig_down"] = down_g.sum(axis=1)
    poch = [lab for lab in LABELS if lab.startswith("POCH")]
    phel = [lab for lab in LABELS if lab.startswith("PHEL")]
    calls = []
    for i in range(len(m)):
        pu, pd_ = up.loc[i, poch].any(), down.loc[i, poch].any()
        hu, hd = up.loc[i, phel].any(), down.loc[i, phel].any()
        if (pu and pd_) or (hu and hd):
            calls.append("conflict_within_species")
        elif pu and hu:
            calls.append("shared_up")
        elif pd_ and hd:
            calls.append("shared_down")
        elif (pu and hd) or (pd_ and hu):
            calls.append("opposite_between_species")
        elif pu or pd_:
            calls.append("poch_only")
        elif hu or hd:
            calls.append("phel_only")
        else:
            calls.append("not_significant")
    m["cross_species_call"] = calls
    # Core: both coelomocyte challenges agree, at least one POCH record agrees, nothing opposes.
    both_phel_up = up[CORE_PHEL].all(axis=1)
    both_phel_down = down[CORE_PHEL].all(axis=1)
    m["core_wasting_gene"] = np.where(
        both_phel_up & up[poch].any(axis=1) & ~down.any(axis=1), "core_up",
        np.where(both_phel_down & down[poch].any(axis=1) & ~up.any(axis=1), "core_down", ""))
    return m


def replication(m):
    """Count how the replication record behaves on the core genes."""
    core = m[m.core_wasting_gene != ""]
    sign = np.where(core.core_wasting_gene == "core_up", 1, -1)
    lfc, padj = core["lfc_" + REPLICATION], core["padj_" + REPLICATION]
    tested = lfc.notna()
    sig = tested & (padj < FDR)
    same = np.sign(lfc) == sign
    return {"core": len(core), "tested": int(tested.sum()), "sig": int(sig.sum()),
            "sig_same": int((sig & same).sum()), "same": int((tested & same).sum())}


def binom_two_sided(k, n):
    """Two-sided exact binomial p-value against p = 0.5, in exact integer arithmetic."""
    tail = sum(math.comb(n, i) for i in range(min(k, n - k) + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def spearman(a, b):
    """Spearman correlation: Pearson correlation of average ranks, as scipy.stats.spearmanr."""
    return a.rank().corr(b.rank())


def pairwise(matrix):
    rows = []
    for a, b in itertools.combinations(LABELS, 2):
        la, lb = matrix["lfc_" + a], matrix["lfc_" + b]
        tested = la.notna() & lb.notna()
        sig = tested & (matrix["padj_" + a] < FDR) & (matrix["padj_" + b] < FDR)
        same = int((np.sign(la[sig]) == np.sign(lb[sig])).sum())
        n_sig = int(sig.sum())
        rho = spearman(la[tested], lb[tested]) if tested.sum() > 2 else np.nan
        either = tested & ((matrix["padj_" + a] < FDR) | (matrix["padj_" + b] < FDR))
        rho_either = (spearman(la[either], lb[either])
                      if either.sum() > 2 else np.nan)
        rows.append({
            "record_a": a, "record_b": b,
            "comparison": ("same_animals" if GROUPS[a] == GROUPS[b]
                           else "same_species" if a[:4] == b[:4] else "cross_species"),
            "genes_tested_both": int(tested.sum()),
            "spearman_lfc_all_tested": round(rho, 3),
            "genes_sig_either": int(either.sum()),
            "spearman_lfc_sig_either": round(rho_either, 3),
            "genes_sig_both": n_sig,
            "sig_both_same_direction": same,
            "fraction_same_direction": round(same / n_sig, 3) if n_sig else np.nan,
            "binomial_p_same_direction": (binom_two_sided(same, n_sig)
                                          if n_sig else np.nan),
        })
    return pd.DataFrame(rows)


def load_mgigas_annotation(rbh_matrix, poch_map_path, annotation_glob):
    poch_map = pd.read_csv(poch_map_path, sep="\t",
                           usecols=["feature_id_original", "feature_id_standardized",
                                    "mapping_confidence"])
    ann = []
    for path in sorted(glob.glob(annotation_glob)):
        a = pd.read_csv(path, sep="\t", dtype=str)
        a = a[a.annotation_release.str.startswith("GCF_963853765.1", na=False)]
        ann.append(a[["feature_id_standardized", "gene_symbol", "description"]])
    ann = pd.concat(ann).drop_duplicates("feature_id_standardized") if ann else pd.DataFrame(
        columns=["feature_id_standardized", "gene_symbol", "description"])
    poch_map = poch_map.merge(ann, on="feature_id_standardized", how="left")
    poch_map = poch_map.rename(columns={"feature_id_original": "poch_gene",
                                        "feature_id_standardized": "mgigas_gene",
                                        "mapping_confidence": "mgigas_mapping",
                                        "gene_symbol": "mgigas_symbol",
                                        "description": "mgigas_description"})
    return rbh_matrix.merge(poch_map, on="poch_gene", how="left")


def write_summary(m, pw, output_dir, rbh):
    paired = m[m.phel_gene.notna()]
    calls = paired.cross_species_call.value_counts()
    core = m[m.core_wasting_gene != ""]
    cross = pw[pw.comparison == "cross_species"]
    lines = [
        "# Sea star wasting across seven records", "",
        "Generated by `scripts/compare_sswd_records.py`. Effect sizes are DESeq2 log2 fold "
        "changes (wasting or challenged against control) from each record's primary fit; "
        "significance is FDR < 0.05 within the record. Nothing is pooled: the records differ "
        "in species, tissue, how disease arose and what was compared.", "",
        "Genes are paired across species by DIAMOND reciprocal best hits between the two "
        "AUGUSTUS proteomes ({:,} pairs, median identity {:.1f}%). The three PRJNA603587 "
        "tissues come from the same animals and count as one experiment.".format(
            len(rbh), rbh.percent_identity.median()), "",
        "## Pairwise agreement", "",
        "| Record A | Record B | Relation | Tested both | Spearman (all) | Sig both | Same direction |",
        "|---|---|---|---:|---:|---:|---:|",
    ]
    for r in pw.itertuples():
        frac = "" if pd.isna(r.fraction_same_direction) else " ({:.1%})".format(
            r.fraction_same_direction)
        lines.append("| {} | {} | {} | {:,} | {:.2f} | {:,} | {:,}{} |".format(
            r.record_a, r.record_b, r.comparison.replace("_", " "), r.genes_tested_both,
            r.spearman_lfc_all_tested, r.genes_sig_both, r.sig_both_same_direction, frac))
    n_cross_sig = int(cross.genes_sig_both.sum())
    n_cross_same = int(cross.sig_both_same_direction.sum())
    lines += [
        "", "## Cross-species calls on paired genes", "",
        "Of {:,} paired genes, {:,} are significant in at least one record of each species."
        " {:,} move the same way in both species ({:,} up, {:,} down) and {:,} move in "
        "opposite directions; {:,} are significant in only POCH and {:,} only in PHEL. "
        "{:,} conflict within a species.".format(
            len(paired),
            int(calls.reindex(["shared_up", "shared_down", "opposite_between_species"]).fillna(0).sum()),
            int(calls.get("shared_up", 0) + calls.get("shared_down", 0)),
            int(calls.get("shared_up", 0)), int(calls.get("shared_down", 0)),
            int(calls.get("opposite_between_species", 0)), int(calls.get("poch_only", 0)),
            int(calls.get("phel_only", 0)), int(calls.get("conflict_within_species", 0))),
        "", "Across all cross-species record pairs, {:,} of {:,} gene-by-pair tests "
        "significant in both records agree in direction ({:.1%}).".format(
            n_cross_same, n_cross_sig, n_cross_same / n_cross_sig if n_cross_sig else np.nan),
        "", "## Core wasting genes", "",
        "A core gene is significant in the same direction in both Pycnopodia coelomocyte "
        "challenges ({}) and in at least one Pisaster record, with no record significant the "
        "other way: {:,} up and {:,} down. The 25 with the largest median fold change each way "
        "are listed below; `core_wasting_genes.tsv` has all of them.".format(
            " and ".join(CORE_PHEL),
            int((core.core_wasting_gene == "core_up").sum()),
            int((core.core_wasting_gene == "core_down").sum())), "",
    ]
    rep = replication(m)
    lines += [
        "### Replication in {}".format(REPLICATION), "",
        "{} does not enter the core definition except that it may not oppose a core gene. Of the "
        "{:,} core genes, {:,} are tested there and {:,} reach FDR < 0.05, {:,} of them in the "
        "core direction ({}); {:,} of the {:,} tested move in the core direction at any "
        "significance.".format(
            REPLICATION, rep["core"], rep["tested"], rep["sig"], rep["sig_same"],
            "{:.1%}".format(rep["sig_same"] / rep["sig"]) if rep["sig"] else "n/a",
            rep["same"], rep["tested"]), "",
    ]
    lfc_cols = ["lfc_" + lab for lab in LABELS]
    for direction, asc in (("core_up", False), ("core_down", True)):
        sub = core[core.core_wasting_gene == direction].copy()
        sub["median_lfc"] = sub[lfc_cols].median(axis=1)
        sub = sub.sort_values("median_lfc", ascending=asc).head(25)
        lines += ["### {}".format("Up in wasting" if direction == "core_up" else "Down in wasting"),
                  "", "| POCH gene | PHEL gene | M. gigas ortholog | Median LFC | Sig records |",
                  "|---|---|---|---:|---:|"]
        for r in sub.itertuples():
            desc = r.mgigas_description if isinstance(r.mgigas_description, str) else "no M. gigas ortholog"
            lines.append("| {} | {} | {} | {:.2f} | {} |".format(
                r.poch_gene, r.phel_gene, desc, r.median_lfc,
                int(r.n_records_sig_up + r.n_records_sig_down)))
        lines.append("")
    (output_dir / "README.md").write_text("\n".join(lines))


def run(processed_dir, rbh_path, poch_map_path, annotation_glob, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rbh = pd.read_csv(rbh_path, sep="\t")
    records = {label: load_record(processed_dir, sid) for label, sid, _, _ in RECORDS}
    matrix = classify(build_matrix(records, rbh))
    matrix = load_mgigas_annotation(matrix, poch_map_path, annotation_glob)
    pw = pairwise(matrix)
    matrix.to_csv(output_dir / "gene_matrix.tsv", sep="\t", index=False)
    pw.to_csv(output_dir / "pairwise_concordance.tsv", sep="\t", index=False)
    core = matrix[matrix.core_wasting_gene != ""].copy()
    core["median_lfc"] = core[["lfc_" + lab for lab in LABELS]].median(axis=1)
    core.sort_values(["core_wasting_gene", "median_lfc"], ascending=[False, False]).to_csv(
        output_dir / "core_wasting_genes.tsv", sep="\t", index=False)
    write_summary(matrix, pw, output_dir, rbh)
    return matrix, pw


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--processed-dir", default="data/processed")
    parser.add_argument("--rbh", type=Path, default=DEFAULT_RBH)
    parser.add_argument("--poch-map", type=Path,
                        default=Path("data/mappings/orthologs/poch_to_mgigas_orthofinder_v6.tsv"))
    parser.add_argument("--annotation-glob", default="reports/analysis/*/refseq_gene_annotations.tsv")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    matrix, pw = run(args.processed_dir, args.rbh, args.poch_map, args.annotation_glob,
                     args.output_dir)
    print(pw.to_string(index=False))
    print(matrix.cross_species_call.value_counts().to_string())
    print(matrix.core_wasting_gene.value_counts().to_string())


if __name__ == "__main__":
    main()
