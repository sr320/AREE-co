"""Assemble the AREC progress website from committed registry, reports, and docs.

Writes a Quarto website project to ``_site_src/``; render it with
``quarto render _site_src`` (output lands in ``_site/``). The site is rebuilt
from whatever is committed, so new studies, reanalyses, and evidence cards
appear automatically once they reach ``main``.
"""

import argparse
import datetime
import shutil
import subprocess
from pathlib import Path

import pandas as pd
import yaml

from aree.attribution import (
    load_contributors,
    load_primary_studies,
    render_contributors_markdown,
    render_plain_citation,
)
from aree.reporting.site_findings import load_findings, write_query_parquet, write_real_findings
from aree.reporting.evidence_cards import card_filename
from aree.intake.registry import flatten_for_registry, REGISTRY_COLUMNS
from aree.validation.schemas import validate_study_file

ROOT = Path(__file__).resolve().parents[1]
REPO_URL = "https://github.com/sr320/AREE-co"

STYLES = """
.stats { display: grid; grid-template-columns: repeat(auto-fit, minmax(10rem, 1fr)); gap: .75rem; margin: 1.25rem 0 1.5rem; }
.stat { border: 1px solid rgba(127,127,127,.3); border-left: 4px solid var(--bs-primary); border-radius: .4rem; padding: .7rem .9rem; }
.stat-value { font-size: 1.9rem; font-weight: 600; line-height: 1.1; font-variant-numeric: tabular-nums; }
.stat-label { font-size: .85rem; opacity: .75; }
.progress-table td:last-child { white-space: nowrap; }
main table { display: block; max-width: 100%; overflow-x: auto; }
"""

DOC_PAGES = [
    ("why-this-matters.md", "Why this matters"),
    ("methods.md", "Methods"),
    ("interpreting-evidence.md", "Interpreting evidence"),
    ("adding-a-study.md", "Adding a study"),
    ("species-and-genomes.md", "Species and genomes"),
    ("architecture.md", "Architecture"),
    ("design.md", "Design"),
    ("governance.md", "Governance"),
    ("roadmap.md", "Roadmap"),
]


def safe_name(value):
    """File-safe stem; ':' in a relative link would be parsed as a URL scheme."""
    return str(value).replace(":", "_").replace("/", "_")


def md_escape(value):
    if pd.isna(value):
        return ""
    return str(value).replace("|", "\\|").replace("\n", " ")


def md_table(df):
    header = "| " + " | ".join(df.columns) + " |"
    rule = "| " + " | ".join("---" for _ in df.columns) + " |"
    rows = ["| " + " | ".join(md_escape(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join([header, rule] + rows)


def git(*args):
    try:
        return subprocess.run(
            ["git", *args], cwd=ROOT, capture_output=True, text=True, check=True
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def is_simulated(status):
    return str(status).startswith("simulated")


def load_registry():
    registry = pd.read_csv(ROOT / "registry" / "study_registry.csv", dtype=str)
    extra = {}
    for path in sorted((ROOT / "registry" / "studies").glob("*.yaml")):
        record = validate_study_file(path)
        extra[record.get("study_id", path.stem)] = record
    expected = pd.DataFrame([flatten_for_registry(study) for study in extra.values()], columns=REGISTRY_COLUMNS)
    def normalized(frame):
        return frame[REGISTRY_COLUMNS].fillna("").astype(str).sort_values("study_id").reset_index(drop=True)
    if not set(REGISTRY_COLUMNS).issubset(registry.columns) or not normalized(expected).equals(normalized(registry)):
        raise ValueError("Registry CSV is stale or inconsistent with study YAML files; regenerate it before building the site")
    return registry, extra


def analysis_dirs():
    base = ROOT / "reports" / "analysis"
    return sorted(p for p in base.iterdir() if p.is_dir()) if base.exists() else []


def bioproject_for(study_id, extra):
    return (extra.get(study_id, {}).get("accessions") or {}).get("bioproject", "")


def with_title(text):
    """Promote a leading '# Heading' to front matter so Quarto uses it as the page title."""
    lines = text.splitlines()
    if lines and lines[0].startswith("# ") and not text.startswith("---"):
        title = lines[0][2:].strip().replace('"', '\\"')
        return '---\ntitle: "{}"\n---\n'.format(title) + "\n".join(lines[1:]) + "\n"
    return text


def copy_md(src, dst):
    write(dst, with_title(src.read_text()))


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def quarto_config(analyses, cards, queryable):
    analysis_menu = [
        {"text": d.name, "href": "analysis/{}/analysis_report.md".format(d.name)}
        for d in analyses
        if (d / "analysis_report.md").exists()
    ]
    config = {
        "project": {
            "type": "website",
            "output-dir": "../_site",
            "resources": ["analysis/**", "downloads/**", "evidence_cards/plots/**", "synthesis_plots/**"],
        },
        "website": {
            "title": "AREC",
            "site-url": "https://sr320.github.io/AREE-co/",
            "repo-url": REPO_URL,
            # Pages are generated outside the checkout, so Quarto's default source URLs
            # point at files that do not exist in the repository. Keep the repository icon
            # and issue action; cards carry explicit links to their committed inputs.
            "repo-actions": ["issue"],
            "page-footer": {
                "left": "Aquaculture Resilience Evidence Companion · association evidence only, not validated biomarkers",
                "right": [{"text": "Cite & contributors", "href": "citation.qmd"}]
                if (ROOT / "contributors.yaml").exists()
                else [],
            },
            "navbar": {
                "left": [
                    {"text": "Progress", "href": "index.qmd"},
                    {"text": "Studies", "href": "studies.qmd"},
                    {"text": "Real-study findings", "href": "candidates.qmd"},
                ] + ([{"text": "Query", "href": "query.qmd"}] if queryable else []) + [
                    {"text": "Cross-study synthesis", "href": "meta-analysis.qmd"},
                    {"text": "Reanalyses", "menu": [{"text": "All reanalyses", "href": "analyses.qmd"}] + analysis_menu},
                    {"text": "Real evidence cards ({})".format(len(cards)), "href": "evidence_cards/index.qmd"},
                    {"text": "Synthetic demo", "href": "demo/index.qmd"},
                    {
                        "text": "Docs",
                        "menu": [{"text": title, "href": "docs/" + name} for name, title in DOC_PAGES]
                        + ([{"text": "Citation & contributors", "href": "citation.qmd"}] if (ROOT / "contributors.yaml").exists() else []),
                    },
                ],
                "right": [{"icon": "github", "href": REPO_URL}],
            },
        },
        "format": {"html": {"theme": {"light": "cosmo", "dark": "darkly"}, "css": "styles.css", "toc": True}},
    }
    return yaml.safe_dump(config, sort_keys=False)


def collection_notes(real, summaries, extra):
    """Describe the species with harmonized evidence and the BioProjects that supply several contrasts.

    Both are computed from the registry and evidence so the home page cannot fall behind the collection.
    """
    harmonized = set(summaries.loc[summaries["records"].gt(0), "study_id"])
    counts = real[real["study_id"].isin(harmonized)]["species"].value_counts()
    counts = counts.sort_values(ascending=False, kind="mergesort")
    parts = ["*{}* ({:,})".format(name, n) for name, n in counts.items()]
    listed = parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " and " + parts[-1]
    species = "Harmonized evidence currently covers {} species, with contrasts per species in parentheses: {}.".format(
        len(parts), listed)
    per_project = real["study_id"].map(lambda study: bioproject_for(study, extra)).value_counts()
    multi = per_project[per_project.gt(1)]
    if multi.empty:
        note = "Each BioProject contributes one contrast."
    else:
        note = ("{:,} of {:,} BioProjects contribute more than one contrast (up to {:,}); contrasts from one "
                "project often share controls or animals.").format(len(multi), len(per_project), int(multi.max()))
    return species, note


def progress_page(registry, extra, summaries, cards, highlights, evidence):
    real = registry[~registry["data_status"].map(is_simulated)]
    reanalyzed = real[real["data_status"].str.contains("reanalysis_complete", na=False)]
    sha = git("rev-parse", "--short", "HEAD")
    commit_date = git("log", "-1", "--format=%cd", "--date=format:%Y-%m-%d %H:%M %Z")
    built = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    tiles = [
        ("Real public BioProjects", real["study_id"].map(lambda study: bioproject_for(study, extra)).nunique()),
        ("Registered real-study contrasts", len(real)),
        ("BioProjects reanalysed", reanalyzed["study_id"].map(lambda study: bioproject_for(study, extra)).nunique()),
        ("Contrasts with harmonized evidence", int(summaries["records"].gt(0).sum())),
        ("Real harmonized evidence records", len(evidence)),
        ("Real evidence cards", len(cards)),
    ]
    species_md, multi_md = collection_notes(real, summaries, extra)
    tile_md = "\n".join(
        '<div class="stat"><div class="stat-value">{:,}</div><div class="stat-label">{}</div></div>'.format(value, label)
        for label, value in tiles
    )

    rows = []
    for rec in real.itertuples(index=False):
        bp = bioproject_for(rec.study_id, extra)
        analysis = ROOT / "reports" / "analysis" / str(bp) / "analysis_report.md"
        intake = ROOT / "reports" / "intake" / "{}.md".format(rec.study_id)
        links = []
        if isinstance(rec.doi, str) and rec.doi:
            links.append("[paper](https://doi.org/{})".format(rec.doi))
        if intake.exists():
            links.append("[intake](intake/{}.md)".format(rec.study_id))
        if bp and analysis.exists():
            links.append("[reanalysis](analysis/{}/analysis_report.md)".format(bp))
        links.insert(0, "[design and limitations](studies/{}.qmd)".format(rec.study_id))
        rows.append([rec.study_id, bp, "{} / {}".format(rec.stressor_class, rec.phenotype), str(rec.analysis_status).replace("_", " "), " · ".join(links)])
    real_table = md_table(pd.DataFrame(rows, columns=[
        "Study", "BioProject", "Stressor / phenotype", "Analysis status", "Links"
    ])) if rows else "_No real studies registered yet._"

    log = git("log", "-15", "--no-merges", "--format=%cd\t%h\t%s", "--date=short")
    activity = []
    for line in filter(None, log.splitlines()):
        date, short, subject = line.split("\t", 2)
        activity.append("- {} · [`{}`]({}/commit/{}) {}".format(date, short, REPO_URL, short, subject))

    examples = []
    for rec in highlights.groupby("study_id", sort=True).head(1).itertuples(index=False):
        examples.append([bioproject_for(rec.study_id, extra),
                         "[{}](evidence_cards/{})".format(rec.feature_id_standardized, card_filename(rec.feature_id_standardized)),
                         rec.sample_comparison, rec.description, rec.inference_status])
    top = md_table(pd.DataFrame(examples, columns=["BioProject", "Feature / real evidence card", "Contrast", "RefSeq description", "Interpretation"])) if examples else "_No real findings available yet._"

    citation_section = ""
    contributors_file = ROOT / "contributors.yaml"
    if contributors_file.exists():
        plain_cite = render_plain_citation(load_contributors(contributors_file))
        citation_section = (
            "\n## How to cite AREC\n\n"
            "::: {{.callout-note appearance=\"simple\"}}\n"
            "{cite}\n\n"
            "See [Citation & contributors](citation.qmd) for BibTeX, contributor credits, and primary study citations.\n"
            ":::\n"
        ).format(cite=plain_cite)

    return """---
title: "Aquaculture Resilience Evidence Companion"
subtitle: "Results to date"
toc: false
page-layout: full
---

AREC re-examines public gene-expression experiments on aquaculture and marine invertebrates to help researchers investigate how animals respond to stress and disease and what may contribute to survival, growth or recovery. It brings the results into a common format while keeping each experiment's biological context and limitations. {species} This page is rebuilt automatically every time results are pushed to `main`.

::: {{.callout-tip appearance="simple"}}
Last updated from commit [`{sha}`]({repo}/commit/{sha}) ({commit_date}); site built {built}.
:::

```{{=html}}
<div class="stats">
{tiles}
</div>
```

[Browse real-study findings](candidates.qmd) · [Browse cross-study synthesis](meta-analysis.qmd) · [Sea star wasting across species](meta-analysis.qmd#sea-star-wasting) · [Browse real evidence cards](evidence_cards/index.qmd)

Findings retain study-specific contrasts, gene descriptions, uncertainty and design limitations. They describe molecular associations, not validated predictors of resilience. Shared controls are not independent replication; [cross-study synthesis](meta-analysis.qmd) pools only comparability-reviewed strata with shared-control covariance modeling and tank-aware inference.

Counts distinguish public BioProjects from registered contrasts. {multi} Neither the contrast count nor the BioProject count establishes independent replication.

[How do expression findings relate to resilience?](docs/interpreting-evidence.md#how-expression-findings-relate-to-resilience) Learn what the comparison supports, why higher expression does not necessarily mean greater resilience, and what validation is needed.

## What the work involves

For each experiment, we check which animals were compared, recover the public RNA-sequencing data, estimate gene activity using a documented genome reference, and assess the quality of the samples and the experimental design. We then record expression differences, their uncertainty, and the reasons to treat a result cautiously. Some comparisons are withheld when treatment cannot be separated from parentage, developmental stage or inadequate replication.

The result is a resource for choosing follow-up experiments. A gene that changes after heat exposure may reflect protection, damage or both. Showing that it predicts survival requires independent animals with measured outcomes.

**Reading the counts:** A BioProject is a public dataset collection. A contrast is one treatment-versus-control comparison; a single project can supply several. An evidence record is one gene's result in one comparison, including results without a statistically supported difference. Records are neither unique genes nor validated biomarkers. An evidence card collects available results for one displayed gene.

[Read the biological overview](docs/why-this-matters.md) · [Understand the methods and terms](docs/methods.md)

## Real-study progress

::: {{.progress-table}}
{real_table}
:::

## One displayed finding per harmonized study

{top}

Each row is the first finding from its own study's selection; rows are ordered by study ID, not a global biomarker score. See [all displayed findings and full-study downloads](candidates.qmd).

## Workflow demonstration

The [synthetic demo](demo/index.qmd) contains simulated studies, scores, meta-analysis and cards for testing the workflow. It is separate from the real findings above.
{citation_section}
## Recent activity

{activity}
""".format(
        sha=sha or "unknown",
        repo=REPO_URL,
        commit_date=commit_date or "unknown",
        built=built,
        tiles=tile_md,
        species=species_md,
        multi=multi_md,
        real_table=real_table,
        top=top,
        citation_section=citation_section,
        activity="\n".join(activity) or "_No history available._",
    )


def studies_page(registry):
    table = registry[[
        "study_id", "species", "assay_type", "tissue", "life_stage", "stressor_class",
        "phenotype", "resilience_classification", "sample_size", "data_status", "analysis_status",
    ]].copy()
    table["study_id"] = [
        "[{0}](studies/{0}.qmd)".format(s)
        for s in table["study_id"]
    ]
    return '---\ntitle: "Registered studies"\n---\n\nFrom `registry/study_registry.csv`. Studies whose data status begins with `simulated` are MVP demo data.\n\n' + md_table(table) + "\n"


def candidates_page(scores, cards):
    table = scores.copy()
    table["candidate_id"] = [
        "[{}](evidence_cards/{}.md)".format(c, safe_name(c)) if safe_name(c) in cards else c
        for c in table["candidate_id"]
    ]
    return (
        '---\ntitle: "Simulated demo candidate scores"\n---\n\n'
        "**Simulated data:** These scores demonstrate the workflow; they are not results from real public studies.\n\n"
        "Transparent candidate prioritization from `data/demo/candidate_scores.tsv` "
        "([download]({}/raw/main/data/demo/candidate_scores.tsv)). Scores rank evidence convergence; "
        "they are not validation.\n\n".format(REPO_URL)
        + md_table(table) + "\n"
    )


def study_detail_page(study):
    parts = ['---\ntitle: "{}"\n---\n'.format(study["study_id"])]
    if is_simulated(study["data_availability"]["status"]):
        parts.append("**Simulated demo study:** All observations are synthetic.\n")
    parts.append("**Primary-analysis sample count:** {}. The counted unit and independent experimental units "
                 "are described under Biological replication; counts may represent animals, pools or libraries.\n"
                 .format(study["sample_size"]))
    if "tank_clustering_unmodeled" in study["analysis_status"]:
        parts.append("::: {.callout-warning}\n**Exploratory analysis: tank clustering is not modeled.** "
                     "Reported p-values, FDR values and standard errors assume independent samples "
                     "and may overstate precision (see Biological replication below). "
                     "A tank-aware reanalysis is required before inferential use. "
                     "These p-values receive no significance reward in candidate scoring.\n:::\n")
    for label, field in [("Treatment", "experimental_treatment"), ("Control", "control_condition"),
                         ("Biological replication", "biological_replication"),
                         ("Phenotype interpretation", "phenotype_direction"),
                         ("Analysis status", "analysis_status"), ("Quality control and results", "quality_control_status")]:
        parts.append("## {}\n\n{}\n".format(label, study[field]))
    parts.append("## Limitations\n")
    parts.extend("- " + limitation for limitation in study["limitations"])
    parts.append("\n## Sources\n")
    parts.extend("- [Source {}]({})".format(i, url)
                 for i, url in enumerate(study["provenance"]["source_links"], 1))
    return "\n".join(parts) + "\n"


def meta_page(meta):
    return (
        '---\ntitle: "Simulated demo meta-analysis"\n---\n\n'
        "**Simulated data:** These effects are synthetic; they are not results from real public studies.\n\n"
        "Random-effects meta-analysis results from `data/demo/meta_analysis.tsv` "
        "([download]({}/raw/main/data/demo/meta_analysis.tsv)).\n\n".format(REPO_URL)
        + md_table(meta) + "\n"
    )


def synthesis_page(out, real_cards):
    """Build the comparability-reviewed real cross-study synthesis page."""
    config_path = ROOT / "config" / "synthesis_strata.yaml"
    synth_dir = ROOT / "reports" / "synthesis"
    summary_path = synth_dir / "stratum_summary.tsv"
    if not config_path.exists() or not summary_path.exists():
        return (
            '---\ntitle: "Cross-study synthesis"\n---\n\n'
            'The primary site reports [real study-level findings](candidates.qmd) and [real evidence cards](evidence_cards/index.qmd). '
            'Run `aree synthesize-real` to generate comparability-reviewed synthesis tables. '
            'The earlier synthetic results are available in [demo meta-analysis](demo/meta-analysis.qmd).\n'
        )
    config = yaml.safe_load(config_path.read_text())
    summary = pd.read_csv(summary_path, sep="\t")
    sensitivity = pd.read_csv(synth_dir / "sensitivity_summary.tsv", sep="\t") if (synth_dir / "sensitivity_summary.tsv").exists() else pd.DataFrame()
    top_all = pd.read_csv(synth_dir / "top_pooled_associations.tsv", sep="\t") if (synth_dir / "top_pooled_associations.tsv").exists() else pd.DataFrame()
    heat_cmp_path = synth_dir / "acute_heat_vs_prjna694496_concordant.tsv"
    crosscheck_path = synth_dir / "metafor_crosscheck.md"

    dl_dir = out / "downloads" / "synthesis"
    dl_dir.mkdir(parents=True, exist_ok=True)
    for name in ("stratum_summary.tsv", "sensitivity_summary.tsv", "top_pooled_associations.tsv", "metafor_crosscheck.tsv", "scoring_weight_audit.tsv"):
        src = synth_dir / name
        if src.exists():
            shutil.copy(src, dl_dir / name)

    exports_src = ROOT / "reports" / "exports"
    exports_dl = out / "downloads" / "exports"
    exports_dl.mkdir(parents=True, exist_ok=True)
    for ename in ("schema.sql", "aree_catalog.jsonld"):
        esrc = exports_src / ename
        if esrc.exists():
            shutil.copy(esrc, exports_dl / ename)

    card_set = set(real_cards)
    parts = [
        '---\ntitle: "Cross-study synthesis"\n---\n',
        '::: {.callout-warning appearance="simple"}\n'
        '**Real-study synthesis — association evidence only; not validated biomarkers.** '
        'Cross-study random-effects pooling is restricted to comparability-reviewed strata with at least two independent BioProjects and two independent replication groups, '
        'using REML estimation and shared-control block-covariance GLS (`rho = 0.5`). No global cross-context biomarker score is presented.\n:::\n',
        '**Two significance calls.** Pooled p-values and 95% intervals use the Knapp-Hartung t-test on (independent groups − 1) degrees of freedom. '
        'With the two or three independent groups each stratum has, that test has almost no power, so the pooled FDR count is expected to be zero. '
        '*Replicated* features are those where every independent group is significant on its own (max-p conjunction test, FDR < 0.05 within the stratum) '
        'and all groups share a direction: evidence of a reproducible association between these particular studies, not of generality.\n',
        '[Download stratum summary](downloads/synthesis/stratum_summary.tsv) · '
        '[Download sensitivity summary](downloads/synthesis/sensitivity_summary.tsv) · '
        '[Download top pooled associations](downloads/synthesis/top_pooled_associations.tsv) · '
        '[SQL schema](downloads/exports/schema.sql) · '
        '[Catalog JSON-LD](downloads/exports/aree_catalog.jsonld)\n',
        '## Comparability-reviewed synthesis strata\n',
    ]
    summary_display = summary[[
        "stratum_id", "title", "phenotype", "stressor", "n_contrasts", "n_bioprojects",
        "n_independent_groups", "multi_group_pooled_features", "replicated",
        "pooled_fdr_lt_0_05", "median_i2_percent",
    ]].copy()
    summary_display["stratum_id"] = ["[{}](#{})".format(s, s.lower()) for s in summary_display["stratum_id"]]
    parts.append(md_table(summary_display) + "\n")

    if not sensitivity.empty:
        parts.append("## Estimator and shared-control covariance sensitivity\n")
        parts.append(
            "Each stratum is evaluated under REML and DerSimonian-Laird (DL), and across shared-control correlations `rho` in `{0.0, 0.5, 0.8}`.\n"
        )
        parts.append(md_table(sensitivity[[
            "stratum_id", "method", "shared_control_rho", "n_replicated",
            "n_pooled_fdr_lt_0_05", "median_i2_percent", "pearson_r_vs_primary", "jaccard_replicated_vs_primary",
        ]]) + "\n")

    if crosscheck_path.exists():
        parts.append("## Validation against R `metafor`\n")
        parts.append(
            "Python DL, REML, and block-covariance pooling match R `metafor::rma.uni` and `metafor::rma.mv`. "
            "See [metafor cross-check table](downloads/synthesis/metafor_crosscheck.tsv).\n"
        )

    for stratum in config.get("strata", []):
        sid = stratum["id"]
        parts.extend([
            "## {} {{#{}}}\n".format(stratum["title"], sid.lower()),
            stratum["comparability_rationale"] + "\n",
            "**Included contrasts:** " + ", ".join("[{}](studies/{}.qmd)".format(s, s) for s in stratum["study_ids"]) + "\n",
            "**Full pooled table:** [Download `{}_meta.tsv`]({}/raw/main/data/synthesis/{}_meta.tsv)\n".format(sid, REPO_URL, sid),
            "**Limitations:**\n",
            *("- " + lim for lim in stratum["limitations"]),
            "",
        ])
        if not top_all.empty:
            from aree.reporting.forest_plot import write_forest_plot_svg

            sub = top_all[top_all["stratum_id"] == sid].head(15).copy()
            if not sub.empty:
                plot_rows = []
                rows = []
                for r in sub.itertuples(index=False):
                    feat = "[{}](evidence_cards/{})".format(r.feature_id_standardized, card_filename(r.feature_id_standardized)) if r.feature_id_standardized in card_set else r.feature_id_standardized
                    rows.append([
                        feat, r.description, int(r.n_studies), int(r.n_independent_groups),
                        "{:.4g}".format(r.pooled_effect),
                        "{:.3g} to {:.3g}".format(r.pooled_ci_low, r.pooled_ci_high),
                        "{:.3g}".format(r.replication_adjusted_p_value), "{:.1f}".format(r.i2_percent),
                        "yes" if str(r.replicated).lower() == "true" else "no",
                    ])
                    if len(plot_rows) < 10:
                        plot_rows.append({
                            "label": "{} ({})".format(r.feature_id_standardized, str(r.description)[:18]),
                            "effect": float(r.pooled_effect),
                            "se": float(r.pooled_standard_error),
                            "ci_low": float(r.pooled_ci_low),
                            "ci_high": float(r.pooled_ci_high),
                            "subtext": "I2={:.0f}% repl. FDR={:.2g}".format(
                                float(r.i2_percent), float(r.replication_adjusted_p_value)),
                        })
                if plot_rows:
                    svg_rel = "synthesis_plots/{}_top_pooled.svg".format(sid)
                    write_forest_plot_svg(
                        out / svg_rel,
                        rows=plot_rows,
                        title="{} — Top pooled RE effects".format(sid),
                        xlabel="Pooled log2 fold change (REML / block-GLS)",
                    )
                    parts.append("![Top pooled RE effects for {}]({})\n".format(sid, svg_rel))
                parts.append(md_table(pd.DataFrame(rows, columns=[
                    "Feature", "RefSeq description", "Contrasts", "Indep. groups",
                    "Pooled log2FC", "95% CI (Knapp-Hartung)", "Replication adj. p", "I2 (%)", "Replicated",
                ])) + "\n")

    if heat_cmp_path.exists():
        heat_cmp = pd.read_csv(heat_cmp_path, sep="\t")
        parts.extend([
            "## Cross-context comparison: acute gill heat vs constitutive selection (`PRJNA694496`)\n",
            "Constitutive larval expression in thermotolerance-selected oysters ([CGIG_THERMOTOL_RNASEQ_PRJNA694496](studies/CGIG_THERMOTOL_RNASEQ_PRJNA694496.qmd)) "
            "is **not** pooled with acute gill heat shock. Genes replicated in the acute stratum that also reach FDR < 0.05 in the selection study with the same direction ({:,} highlighted below) represent cross-context convergence hypotheses, not a pooled heat effect.\n".format(len(heat_cmp)),
        ])
        if not heat_cmp.empty:
            parts.append(md_table(heat_cmp[[
                "feature_id_standardized", "description", "pooled_effect", "replication_adjusted_p_value",
                "selection_log2fc", "selection_padj",
            ]].head(10)) + "\n")

    parts.extend(sswd_section(out))

    unpooled = config.get("unpooled_contrasts", [])
    if unpooled:
        parts.append("## Harmonized contrasts withheld from cross-study pooling\n")
        unpooled_rows = [
            ["[{}](studies/{}.qmd)".format(item["study_id"], item["study_id"]), item["reason"]]
            for item in unpooled
        ]
        parts.append(md_table(pd.DataFrame(unpooled_rows, columns=["Contrast", "Rationale for withholding from pooling"])) + "\n")

    parts.append("The earlier synthetic demonstration remains available in [demo meta-analysis](demo/meta-analysis.qmd).\n")
    return "\n".join(parts)



SSWD_LABELS = {
    "POCH_dermis": ("Pisaster dermis", "POCH_SSWD_DERMIS_RNASEQ_PRJNA603587"),
    "POCH_pyloric": ("Pisaster pyloric caecum", "POCH_SSWD_PYLORIC_RNASEQ_PRJNA603587"),
    "POCH_tubefeet": ("Pisaster tube feet", "POCH_SSWD_TUBEFEET_RNASEQ_PRJNA603587"),
    "POCH_epidermis": ("Pisaster epidermis (lab)", "POCH_SSWD_RNASEQ_PRJNA934423"),
    "PHEL_homogenate": ("Pycnopodia homogenate", "PHEL_SSWD_RNASEQ_PRJNA1440140"),
    "PHEL_filtrate": ("Pycnopodia 0.22 um filtrate", "PHEL_SSWD_RNASEQ_PRJNA270176"),
    "PHEL_coelomic": ("Pycnopodia coelomic fluid (Vibrio study)", "PHEL_SSWD_RNASEQ_PRJNA1195080"),
}


def core_replication(core, label="PHEL_coelomic"):
    """(significant, tested, significant in the core direction) for the replication record."""
    if "lfc_" + label not in core:
        return 0, 0, 0
    lfc, padj = core["lfc_" + label], core["padj_" + label]
    sign = (core.core_wasting_gene == "core_up").map({True: 1, False: -1})
    tested = lfc.notna()
    sig = tested & (padj < 0.05)
    return int(sig.sum()), int(tested.sum()), int((sig & (lfc * sign > 0)).sum())


def sswd_section(out):
    """Unpooled gene-level comparison of the sea star wasting records, if committed."""
    src = ROOT / "reports" / "analysis" / "sswd_cross_study"
    pw_path, core_path = src / "pairwise_concordance.tsv", src / "core_wasting_genes.tsv"
    if not (pw_path.exists() and core_path.exists()):
        return []
    # build() already copies reports/analysis/* to analysis/, so the downloads link there.
    pw = pd.read_csv(pw_path, sep="\t")
    core = pd.read_csv(core_path, sep="\t")

    def label(code):
        name, study = SSWD_LABELS.get(code, (code, None))
        return "[{}](studies/{}.qmd)".format(name, study) if study else name

    keep = pw[pw.comparison != "same_animals"].copy()
    keep["order"] = keep.comparison.map({"same_species": 1, "cross_species": 0})
    keep = keep.sort_values(["order", "genes_sig_both"], ascending=[False, False])
    rows = []
    for r in keep.itertuples(index=False):
        frac = "" if pd.isna(r.fraction_same_direction) else "{:.1%}".format(r.fraction_same_direction)
        rows.append([label(r.record_a), label(r.record_b), r.comparison.replace("_", " "),
                     "{:,}".format(int(r.genes_tested_both)), "{:.2f}".format(r.spearman_lfc_all_tested),
                     "{:,}".format(int(r.genes_sig_both)), frac])
    gene_rows = []
    for direction in ("core_up", "core_down"):
        sub = core[core.core_wasting_gene == direction].copy()
        sub = sub.sort_values("median_lfc", ascending=(direction == "core_down")).head(10)
        for r in sub.itertuples(index=False):
            desc = r.mgigas_description if isinstance(r.mgigas_description, str) else "no M. gigas ortholog"
            gene_rows.append(["up" if direction == "core_up" else "down", r.poch_gene, r.phel_gene, desc,
                              "{:.2f}".format(r.median_lfc),
                              int(r.n_records_sig_up + r.n_records_sig_down)])
    n_up = int((core.core_wasting_gene == "core_up").sum())
    n_down = int((core.core_wasting_gene == "core_down").sum())
    return [
        "## Cross-study comparison: sea star wasting (not pooled) {#sea-star-wasting}\n",
        "Seven harmonized records describe sea star wasting in two species: three field tissues from the same "
        "ochre sea stars (PRJNA603587), laboratory epidermal biopsies (PRJNA934423), two sunflower sea star "
        "coelomocyte challenges (PRJNA1440140, whole homogenate; PRJNA270176, 0.22 um filtrate) and sunflower sea "
        "star coelomic fluid from the exposure experiment that identified *Vibrio pectenicida* (PRJNA1195080). They are compared "
        "gene by gene, with *Pisaster* and *Pycnopodia* genes paired directly by DIAMOND reciprocal best hits "
        "rather than through *M. gigas*. Effect sizes are not pooled: species, tissue, how disease arose and "
        "the comparison all differ, and the three PRJNA603587 tissues share animals.\n",
        "[Download pairwise agreement](analysis/sswd_cross_study/pairwise_concordance.tsv) · "
        "[Download core genes](analysis/sswd_cross_study/core_wasting_genes.tsv) · "
        "[Download gene matrix](analysis/sswd_cross_study/gene_matrix.tsv) · "
        "[Method and full tables](analysis/sswd_cross_study/README.md)\n",
        "### Agreement between records\n",
        "*Same direction* is the share of genes significant (FDR < 0.05) in both records whose log2 fold "
        "changes have the same sign; Spearman is over all genes tested in both. Pairs of PRJNA603587 tissues "
        "are left out because they share animals.\n",
        md_table(pd.DataFrame(rows, columns=["Record A", "Record B", "Relation", "Genes tested in both",
                                             "Spearman", "Significant in both", "Same direction"])) + "\n",
        "### Core wasting genes\n",
        "{:,} genes rise and {:,} fall in both *Pycnopodia* coelomocyte challenges and in at least one *Pisaster* "
        "record, with no record significant the other way. The *Vibrio* study's coelomic fluid, which does not "
        "define the core, replicates it: {:,} of the {:,} core genes tested there are significant, {:,} in the core "
        "direction. The ten with the largest median fold change in each direction:\n".format(
            n_up, n_down, *core_replication(core)),
        md_table(pd.DataFrame(gene_rows, columns=["Direction", "Pisaster gene", "Pycnopodia gene",
                                                  "M. gigas ortholog", "Median log2FC",
                                                  "Significant records"])) + "\n",
    ]

def analyses_page(analyses):
    parts = ['---\ntitle: "Raw-data reanalyses"\n---\n']
    if not analyses:
        parts.append("_No reanalyses committed yet._")
    for d in analyses:
        parts.append("## {}\n".format(d.name))
        reports = sorted(d.rglob("*.md"))
        for r in reports:
            parts.append("- [{}](analysis/{}/{})".format(r.stem.replace("_", " "), d.name, r.relative_to(d)))
        files = sorted(p for p in d.rglob("*") if p.is_file() and p.suffix != ".md")
        if files:
            parts.append("\n**Data files**\n")
            for f in files:
                rel = f.relative_to(d)
                parts.append("- [`{}`](analysis/{}/{}) ({:,} KB)".format(rel, d.name, rel, max(1, f.stat().st_size // 1024)))
        parts.append("")
    return "\n".join(parts) + "\n"


def build(out):
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)

    registry, extra = load_registry()
    analyses = analysis_dirs()
    scores = pd.read_csv(ROOT / "data" / "demo" / "candidate_scores.tsv", sep="\t", dtype=str)
    meta = pd.read_csv(ROOT / "data" / "demo" / "meta_analysis.tsv", sep="\t", dtype=str)
    real_evidence, summaries, highlights = load_findings(ROOT, extra)
    real_cards = write_real_findings(out, real_evidence, summaries, highlights, extra, md_table, write)
    queryable = write_query_parquet(out, real_evidence, extra)
    if queryable:
        shutil.copy(ROOT / "site_assets" / "query.qmd", out / "query.qmd")
        shutil.copy(ROOT / "site_assets" / "query.js", out / "query.js")
    else:
        print("pyarrow unavailable; skipping the query page (install the 'site' extra to publish it)")

    cards = {}
    for card in sorted((ROOT / "reports" / "evidence_cards").glob("*.md")):
        name = safe_name(card.stem)
        cards[name] = card.stem
        text = with_title(card.read_text())
        # Put the simulation label after front matter so it is visible on each card.
        title_end = text.index("---", 3) + 3
        text = text[:title_end] + "\n\n**Simulated demo evidence:** This card does not describe real-study findings.\n" + text[title_end:]
        write(out / "demo" / "evidence_cards" / (name + ".md"), text)
        # Keep previously published demo-card URLs usable after the move.
        write(out / "evidence_cards" / (name + ".qmd"),
              '---\ntitle: "Synthetic demo card moved"\n---\n\n'
              'This is a synthetic workflow example. [View the demo card](../demo/evidence_cards/{}.md) '
              'or [browse real evidence cards](index.qmd).\n'.format(name))
    card_list = "\n".join("- [{}]({}.md)".format(orig, name) for name, orig in cards.items())
    write(out / "demo" / "evidence_cards" / "index.qmd",
          '---\ntitle: "Simulated demo evidence cards"\n---\n\nThese cards use synthetic observations, not real-study findings. Association evidence only, not validated biomarkers.\n\n'
          + (card_list or "_No evidence cards yet._") + "\n")

    for d in analyses:
        shutil.copytree(d, out / "analysis" / d.name)
    for md in (out / "analysis").rglob("*.md"):
        md.write_text(with_title(md.read_text()))
    for intake in sorted((ROOT / "reports" / "intake").glob("*.md")):
        copy_md(intake, out / "intake" / intake.name)
    copy_md(ROOT / "reports" / "demo_report.md", out / "demo" / "demo_report.md")
    write(out / "demo_report.md", '---\ntitle: "Synthetic demo report moved"\n---\n\n'
          '[View the synthetic demo report](demo/demo_report.md) or [browse real-study findings](candidates.qmd).\n')
    for name, _ in DOC_PAGES:
        if (ROOT / "docs" / name).exists():
            copy_md(ROOT / "docs" / name, out / "docs" / name)
    for study_id, study in extra.items():
        base = out / "demo" if is_simulated(study["data_availability"]["status"]) else out
        write(base / "studies" / (study_id + ".qmd"), study_detail_page(study))

    write(out / "_quarto.yml", quarto_config(analyses, real_cards, queryable))
    write(out / "styles.css", STYLES)
    write(out / "index.qmd", progress_page(registry, extra, summaries, real_cards, highlights, real_evidence))
    write(out / "studies.qmd", studies_page(registry[~registry["data_status"].map(is_simulated)]))
    write(out / "demo/studies.qmd", studies_page(registry[registry["data_status"].map(is_simulated)]))
    write(out / "demo/candidates.qmd", candidates_page(scores, cards))
    write(out / "demo/meta-analysis.qmd", meta_page(meta))
    write(out / "demo/index.qmd", '---\ntitle: "Synthetic workflow demonstration"\n---\n\n'
          '**All evidence, scores, effects and cards in this section are simulated.** They are not findings from the real public studies.\n\n'
          '- [Simulated studies](studies.qmd)\n- [Demo candidate scores](candidates.qmd)\n'
          '- [Demo meta-analysis](meta-analysis.qmd)\n- [Demo evidence cards](evidence_cards/index.qmd)\n'
          '- [Demo report](demo_report.md)\n\n[Return to real-study findings](../candidates.qmd)\n')
    write(out / "meta-analysis.qmd", synthesis_page(out, real_cards))
    write(out / "analyses.qmd", analyses_page(analyses))
    contributors_file = ROOT / "contributors.yaml"
    if contributors_file.exists():
        primary_studies = load_primary_studies(ROOT / "registry" / "studies")
        write(
            out / "citation.qmd",
            render_contributors_markdown(
                load_contributors(contributors_file),
                include_front_matter=True,
                primary_studies=primary_studies,
            ),
        )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=str(ROOT / "_site_src"))
    args = parser.parse_args()
    print("site source written to {}".format(build(Path(args.out))))


if __name__ == "__main__":
    main()
