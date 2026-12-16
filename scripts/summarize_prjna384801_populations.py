"""Summarize how three Olympia oyster populations differ in their response to 5 ppt (PRJNA384801).

Reads the fits of scripts/run_prjna384801_population_deseq2.R and writes to reports/analysis/PRJNA384801:

- population_contrasts.tsv: genes at FDR < 0.05 per contrast, in the primary fit and two sensitivity fits;
- population_response_genes.tsv: genes whose response in one population differs from the mean of the other two;
- population_gene_sets.tsv: gene sets tested with one score per oyster. Genes in a set are co-expressed, so
  a test across genes would overstate the evidence; the oyster is the unit here.

A set's score is the mean z-scored log2 normalized count of its genes, modelled as ~ lane + population * salinity.
"""

import argparse
import csv
import re
from pathlib import Path

import numpy as np
import pandas as pd

from aree.harmonize.identifiers import load_mapping, map_identifiers
from aree.raw.gff import gene_annotations


ANALYSIS_ROOT = Path("data/raw/OLUR_LOWSALINITY_RNASEQ_PRJNA384801")
OUTPUT_DIR = Path("reports/analysis/PRJNA384801")
MAPPING = Path("data/mappings/oedul_to_mgigas_orthofinder_v9_unique_targets.tsv")
GFF = Path("data/reference/GSE98355/genomic.gff.gz")
CODES = {"Loch Lomond": "LL", "Marshall": "MA", "Oyster Point": "OP"}
FITS = {"primary": "population", "all_libraries": "population_all_libraries", "deep_libraries": "population_deep_libraries"}
SHALLOW = ("low_salinity_OP5_1", "low_salinity_OP5_3")
GENE_SETS = {
    "cilia": r"axonemal|cili(a|ary|um)|flagell|tektin|radial spoke|intraflagellar|outer dynein arm|sperm-associated antigen",
    "germline": r"testis|spermato|synaptonemal|meio(sis|tic)|sperm (surface|motility)|vitellogenin|protamine",
    "apoptosis": r"apopto|caspase|BIRC|baculoviral IAP|bcl-?2|tumor necrosis factor receptor|death domain",
    "chaperone": r"heat shock|dnaJ|chaperon|BAG family",
}


def read_fit(root, fit, contrast):
    path = Path(root) / "deseq2" / FITS[fit] / "{}_deseq2_all_genes.tsv".format(contrast)
    return pd.read_csv(path, sep="\t").set_index("feature_id_standardized")


def design_matrix(samples, covariate=None):
    """Columns for ~ lane + population * salinity, Loch Lomond as the reference population."""
    low = (samples.condition == "low_salinity").astype(float)
    columns = {"intercept": np.ones(len(samples))}
    for lane in sorted(samples.lane.unique())[1:]:
        columns["lane_" + lane] = (samples.lane == lane).astype(float)
    for code in ("MA", "OP"):
        columns[code] = (samples.code == code).astype(float)
    columns["low"] = low
    for code in ("MA", "OP"):
        columns[code + ":low"] = columns[code] * low
    if covariate is not None:
        columns["covariate"] = covariate
    return pd.DataFrame(columns, index=samples.index)


def linear_contrast(y, design, weights):
    """Ordinary least squares estimate and two-sided p-value for one weighted sum of coefficients."""
    from scipy import stats  # not a project dependency; needed only to rebuild the tables

    x = design.to_numpy(dtype=float)
    beta, _, rank, _ = np.linalg.lstsq(x, np.asarray(y, dtype=float), rcond=None)
    if rank < x.shape[1]:
        raise ValueError("design is not full rank")
    freedom = len(x) - rank
    residual = np.asarray(y, dtype=float) - x @ beta
    w = np.array([weights.get(name, 0.0) for name in design.columns])
    error = np.sqrt(residual @ residual / freedom * (w @ np.linalg.inv(x.T @ x) @ w))
    return float(w @ beta), float(2 * stats.t.sf(abs(w @ beta) / error, freedom))


# Loch Lomond minus the mean of Marshall and Oyster Point.
LL_CONTRASTS = {
    "difference_at_33ppt": {"MA": -0.5, "OP": -0.5},
    "difference_in_response": {"MA:low": -0.5, "OP:low": -0.5},
    "difference_at_5ppt": {"MA": -0.5, "OP": -0.5, "MA:low": -0.5, "OP:low": -0.5},
}


def set_scores(normalized, descriptions):
    log_counts = np.log2(normalized + 1)
    z = log_counts.sub(log_counts.mean(axis=1), axis=0).div(log_counts.std(axis=1), axis=0)
    members = {name: [gene for gene in z.index if re.search(pattern, descriptions[gene], re.IGNORECASE)]
               for name, pattern in GENE_SETS.items()}
    return pd.DataFrame({name: z.loc[genes].mean() for name, genes in members.items()}), members


def gene_set_tests(scores, samples, members):
    deep = samples[(samples.lane != "L004") & ~samples.index.isin(SHALLOW)]
    rows = []
    for name in GENE_SETS:
        for label, subset in (("primary", samples), ("deep_libraries", deep)):
            row = {"gene_set": name, "genes": len(members[name]), "libraries": label, "n": len(subset)}
            for contrast, weights in LL_CONTRASTS.items():
                row[contrast], row[contrast + "_p"] = linear_contrast(scores.loc[subset.index, name], design_matrix(subset), weights)
            rows.append(row)
    adjusted = dict(gene_set="cilia (germline score as covariate)", genes=len(members["cilia"]), libraries="primary", n=len(samples))
    for contrast, weights in LL_CONTRASTS.items():
        adjusted[contrast], adjusted[contrast + "_p"] = linear_contrast(
            scores["cilia"], design_matrix(samples, scores["germline"]), weights)
    return pd.DataFrame(rows + [adjusted])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--analysis-root", type=Path, default=ANALYSIS_ROOT)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    args = parser.parse_args()
    root, out = args.analysis_root, args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    write = dict(sep="\t", index=False, float_format="%.4g")

    summaries = [pd.read_csv(root / "deseq2" / folder / "contrast_summary.tsv", sep="\t").assign(fit=fit) for fit, folder in FITS.items()]
    table = pd.concat(summaries)[["fit", "contrast", "genes_with_pvalue", "significant_padj_lt_0.05", "higher", "lower"]]
    for column in ("higher", "lower"):
        table[column] = table[column].astype("Int64")
    table.to_csv(out / "population_contrasts.tsv", **write)

    annotations = gene_annotations(GFF, "GCF_947568905.1-RS_2023_05")
    responses = {code: read_fit(root, "primary", "response_" + code).log2FoldChange for code in CODES.values()}
    mapping = load_mapping(MAPPING)
    parts = []
    for code in CODES.values():
        primary = read_fit(root, "primary", "response_{}_minus_others".format(code))
        deep = read_fit(root, "deep_libraries", "response_{}_minus_others".format(code))
        chosen = primary[primary.padj < 0.05]
        mapped = map_identifiers(pd.Series(chosen.index), mapping)
        parts.append(pd.DataFrame({
            "population": code, "oedul_gene": chosen.index,
            "mgigas_gene": [m["feature_id_standardized"] if m["mapping_confidence"] != "unresolved" else "" for m in mapped],
            "description": [annotations[gene]["description"] for gene in chosen.index],
            "response_minus_others": chosen.log2FoldChange.values, "pvalue": chosen.pvalue.values, "padj": chosen.padj.values,
            "deep_response_minus_others": deep.log2FoldChange.reindex(chosen.index).values,
            "deep_pvalue": deep.pvalue.reindex(chosen.index).values,
            **{"response_" + other: responses[other].reindex(chosen.index).values for other in CODES.values()},
        }))
    pd.concat(parts).to_csv(out / "population_response_genes.tsv", quoting=csv.QUOTE_MINIMAL, **write)

    normalized = pd.read_csv(root / "deseq2/low_salinity/low_salinity_vs_control_normalized_counts.tsv", sep="\t")
    normalized = normalized.set_index(normalized.columns[0])
    normalized = normalized.loc[normalized.index.isin(read_fit(root, "primary", "omnibus_population_by_salinity").index)]
    samples = pd.read_csv(root / "deseq2_samplesheet.csv").set_index("sample").loc[normalized.columns]
    samples["code"] = samples.population.map(CODES)
    scores, members = set_scores(normalized, {gene: annotations[gene]["description"] or "" for gene in normalized.index})
    tests = gene_set_tests(scores, samples, members)
    tests.to_csv(out / "population_gene_sets.tsv", **write)
    print(tests.to_string())
    print("cilia-germline correlation across oysters: {:.2f}".format(scores.cilia.corr(scores.germline)))


if __name__ == "__main__":
    main()
