"""Do oyster and mussel gill share the classic heat-shock response? (reports/analysis/heat_shock_30C/PLAN.md)

Four gene families, fixed from orthogroups and annotation before any new reads were downloaded, are each tested for a
rise in both 35 C oyster BioProjects and both new ~30 C mussel BioProjects.

  family_genes.tsv   the fixed gene list (written by --genes)
  family_tests.tsv   one-sided p per family and study, the species-level p and the Holm-adjusted call
  gene_effects.tsv   every listed gene in every contrast
  sensitivity.tsv    the calls under each planned variation

usage: compare_heat_shock_families.py --genes --reference-root DIR   (once, before the results exist)
       compare_heat_shock_families.py --summed-root DIR              (after the records are harmonized)
"""

import argparse
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_cross_species_heat import collapse_pair, load_record, simes, upper_p  # noqa: E402

HARMONIZED = Path("data/harmonized")
OUTPUT = Path("reports/analysis/heat_shock_30C")
ORTHOGROUPS = Path("data/mappings/orthologs/mgigas_orthogroups_v9.tsv.gz")
ANNOTATIONS = {"medul": "GCF_963676685.1", "mgall": "GCF_965363235.1"}
HSP70 = "OG0000360"
FAMILIES = {"OG0001015": "BAG3", "OG0001513": "small HSP", "OG0001523": "small HSP", "OG0001764": "small HSP",
            "OG0001872": "HSP90"}
TESTED = ["HSP70 inducible", "BAG3", "small HSP", "HSP90"]
OYSTER = {"PRJNA407831": ["CGIG_HEAT6H_RNASEQ_PRJNA407831", "CGIG_HEAT24H_RNASEQ_PRJNA407831"],
          "PRJNA516762": ["CGIG_HEAT_RNASEQ_PRJNA516762"]}
MUSSEL = {"PRJEB48959": "MEDU_HEAT30_AIR_RNASEQ_PRJEB48959", "PRJNA954971": "MGAL_HEAT30_RNASEQ_PRJNA954971"}
HEAT33 = "MEDU_HEAT33_AIR_RNASEQ_PRJEB48959"
CONTEXT = {"PRJEB41447 32 C (counterexample)": "MEDU_HEAT32_AIR_RNASEQ_PRJEB41447",
           "PRJEB48959 33 C": HEAT33,
           "PRJNA1050756 30 C (seen before)": "MEDU_HEAT_30C_RNASEQ_PRJNA1050756",
           "PRJEB48959 low salinity": "MEDU_LOWSAL_RNASEQ_PRJEB48959",
           "PRJNA756710 oyster low salinity + Vibrio": "CGIG_SALINITY_RNASEQ_PRJNA756710"}
ALPHA = 0.05
RHO = 0.5


def classify(orthogroup, description):
    """Family label of one gene: a tested family, or why it is only reported."""
    if orthogroup in FAMILIES:
        return FAMILIES[orthogroup]
    if orthogroup != HSP70:
        return None
    if re.search(r"heat shock protein (68|70 B2|70 A1)", description, re.I):
        return "HSP70 inducible"
    if re.search(r"heat shock 70 kDa protein(-like)?$", description, re.I):
        return "HSP70 ambiguous"
    return "HSP70 other (BiP, mitochondrial, constitutive)"


def gene_list(orthogroups, descriptions):
    """One row per listed gene. ``orthogroups`` is the v9 table; ``descriptions`` maps species to {gene ID: text}."""
    rows = []
    wanted = orthogroups[orthogroups.ortholog_reference.isin([HSP70, *FAMILIES])]
    for group, table in wanted.groupby("ortholog_reference"):
        members = {"oyster": set(table.feature_id_standardized)}
        for species in ("medul", "mgall"):
            members[species] = {g for genes in table[species + "_genes"].dropna() for g in genes.split(";")}
        for species, genes in members.items():
            for gene in sorted(genes):
                text = descriptions[species].get(gene, "")
                rows.append((species, gene, group, classify(group, text), text))
    return pd.DataFrame(rows, columns=["species", "gene_id", "orthogroup", "family", "description"])


def gtf_descriptions(path):
    out = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if "\tgene\t" in line:
                gene, text = re.search(r'GeneID:(\d+)', line), re.search(r'description "([^"]*)"', line)
                if gene:
                    out["NCBI:GeneID:" + gene.group(1)] = text.group(1) if text else ""
    return out


def family_rise(table, genes):
    """One-sided Simes p for a rise in each family. ``genes`` maps gene ID to family; ``table`` is indexed by gene ID."""
    table = table[table.index.isin(genes.index)]
    if table.empty:
        return pd.Series(dtype=float)
    return simes(upper_p(table.effect_size / table.standard_error), genes[table.index].to_numpy())


def holm(p_values):
    """Holm-adjusted p over all planned families; an untestable family counts toward the total and stays NaN."""
    p = pd.Series(p_values, dtype=float)
    ranked = p.dropna().sort_values()
    adjusted = (ranked * (len(p) - np.arange(len(ranked)))).cummax().clip(upper=1)
    return adjusted.reindex(p.index)


def call_families(oyster, mussel):
    """Species-level and combined p per family. Every study in each species must support the rise.

    ``oyster`` and ``mussel`` map BioProject to a Series of one-sided family p-values.
    """
    table = pd.DataFrame({**oyster, **mussel}).reindex(TESTED)
    for name, studies in (("oyster_p", oyster), ("mussel_p", mussel)):
        part = table[list(studies)]
        table[name] = part.max(axis=1).where(part.notna().all(axis=1))
    both = table[["oyster_p", "mussel_p"]]
    table["both_p"] = both.max(axis=1).where(both.notna().all(axis=1))
    table["holm_p"] = holm(table.both_p)
    table["call"] = np.where(table.holm_p < ALPHA, "shared rise", "unresolved")
    return table


def classic_response(calls):
    """PLAN.md rule: inducible HSP70 and at least one other family."""
    called = calls.index[calls.call == "shared rise"]
    return "HSP70 inducible" in called and len(called) >= 2


def load(record, mussel=False):
    table = load_record(HARMONIZED / (record + ".tsv"))
    column = "feature_id_original" if mussel else "feature_id_standardized"
    return table.drop_duplicates(column).set_index(column)[["effect_size", "standard_error"]]


def oyster_tables(rho):
    out = {}
    for project, records in OYSTER.items():
        tables = [load(record) for record in records]
        out[project] = tables[0] if len(tables) == 1 else collapse_pair(*tables, rho=rho)
    return out


def summed_family_p(path):
    """One-sided p from a DESeq2 table in which each family's counts were summed into one feature."""
    table = pd.read_csv(path, sep="\t").set_index("feature_id_standardized").reindex(TESTED)
    return pd.Series(upper_p(table.log2FoldChange / table.lfcSE), index=TESTED)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genes", action="store_true", help="write the fixed gene list and stop")
    parser.add_argument("--reference-root", type=Path, help="folder holding the mussel reference directories")
    parser.add_argument("--summed-root", type=Path, help="folder with <BioProject>/deseq2/summed/*_all_genes.tsv")
    args = parser.parse_args()
    if args.genes:
        orthogroups = pd.read_csv(ORTHOGROUPS, sep="\t", dtype=str)
        text = {s: gtf_descriptions(args.reference_root / ANNOTATIONS[s] / "genomic.gtf.gz") for s in ("medul", "mgall")}
        known = pd.concat([pd.read_csv(p, sep="\t", usecols=["feature_id_standardized", "description"])
                           for p in sorted(Path("reports/analysis").glob("*/refseq_gene_annotations.tsv"))])
        known = known.dropna().drop_duplicates("feature_id_standardized")
        text["oyster"] = known.set_index("feature_id_standardized").description.to_dict()
        table = gene_list(orthogroups, text)
        table.to_csv(OUTPUT / "family_genes.tsv", sep="\t", index=False)
        print(table.groupby(["family", "species"]).size().unstack(fill_value=0).to_string())
        return 0

    listed = pd.read_csv(OUTPUT / "family_genes.tsv", sep="\t")
    everything = listed.set_index("gene_id").family
    primary = everything[everything.isin(TESTED)]
    wider = everything.replace({"HSP70 ambiguous": "HSP70 inducible"})
    wider = wider[wider.isin(TESTED)]

    def calls(genes=primary, rho=RHO, mussel_records=MUSSEL, mussel_p=None):
        oyster = {name: family_rise(table, genes) for name, table in oyster_tables(rho).items()}
        mussel = mussel_p or {name: family_rise(load(r, True), genes) for name, r in mussel_records.items()}
        return call_families(oyster, mussel)

    main_calls = calls()
    context = pd.DataFrame({name: family_rise(load(record, record.startswith("M")), primary)
                            for name, record in CONTEXT.items()}).reindex(TESTED)
    main_calls.join(context.add_prefix("context: ")).to_csv(OUTPUT / "family_tests.tsv", sep="\t",
                                                            index_label="family", float_format="%.4g")
    versions = {"PRJEB48959 at 33 C": calls(mussel_records={**MUSSEL, "PRJEB48959": HEAT33}),
                "with ambiguous HSP70 genes": calls(genes=wider),
                "shared-control rho 0": calls(rho=0.0), "shared-control rho 0.8": calls(rho=0.8)}
    if args.summed_root:
        paths = {p: next((args.summed_root / p / "deseq2" / "summed").glob("*_all_genes.tsv")) for p in MUSSEL}
        versions["mussel counts summed per family"] = calls(mussel_p={p: summed_family_p(f) for p, f in paths.items()})
    sensitivity = pd.DataFrame({"primary": main_calls.holm_p, **{name: v.holm_p for name, v in versions.items()}})
    sensitivity.to_csv(OUTPUT / "sensitivity.tsv", sep="\t", index_label="family", float_format="%.4g")

    effects = listed.set_index("gene_id")
    for name, table in {**{k + " 35 C": v for k, v in oyster_tables(RHO).items()},
                        **{k + " 30 C": load(r, True) for k, r in MUSSEL.items()},
                        **{k: load(r, r.startswith("M")) for k, r in CONTEXT.items()}}.items():
        effects = effects.join(table.effect_size.rename("lfc " + name)).join(table.standard_error.rename("se " + name))
    effects.sort_values(["family", "species"]).to_csv(OUTPUT / "gene_effects.tsv", sep="\t", index_label="gene_id",
                                                      float_format="%.4g")
    print(main_calls.to_string(), context.to_string(), sensitivity.to_string(), sep="\n\n")
    print("\nclassic heat-shock response shared:", classic_response(main_calls))
    return 0


if __name__ == "__main__":
    sys.exit(main())
