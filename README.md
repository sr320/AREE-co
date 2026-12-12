# Aquaculture Resilience Evidence Companion (AREC)

AREC is an open, reproducible evidence-generation system for aquaculture resilience biomarker discovery. It began with Pacific oyster (*Crassostrea gigas*), which still supplies most of the real studies; sea stars, scallops, mussels and a salmon sea louse have since been added without changing the core model, with other species mapped to *C. gigas* through versioned ortholog releases.

AREC is not a static list of papers. It provides a versioned path from public study registration, through harmonized processed-result intake or raw RNA-seq reanalysis, into cross-study evidence tables, meta-analysis summaries, transparent candidate prioritization, evidence cards, and user-facing reports.

**Results to date:** <https://sr320.github.io/AREE-co/>. The site rebuilds automatically on every push to `main` (`.github/workflows/pages.yml`) from the committed registry, real `data/harmonized/` evidence, versioned annotations in `reports/`, and a separate synthetic demo. To preview locally:

```bash
python scripts/build_site.py && quarto render _site_src
```

The site's Query page loads every harmonized evidence record into an in-browser DuckDB instance (from a Parquet file regenerated on each build), so visitors can search any gene, stressor or tissue across all studies without a server; the same Parquet download works in pandas, DuckDB or an AI assistant. The site leads with real-study findings, comparability-reviewed cross-study synthesis (`meta-analysis.qmd`), and real evidence cards, derived from committed harmonized tables on every build. Real-study findings display up to ten associations per study ordered by adjusted p-value. Cross-study synthesis restricts random-effects pooling (REML with shared-control block covariance) to five comparability-reviewed strata with at least two independent BioProjects and two independent replication groups, leaving constitutive thermal selection (`PRJNA694496`) and single-project contrasts unpooled. Cards show all available study rows for each selected gene, including nonsignificant observations, design limitations and provenance. Full-study and per-stratum downloads remain available. Synthetic rankings, meta-analysis and cards are confined to the secondary `demo/` section. No global cross-context biomarker ranking is presented on the primary site. Study detail pages expose the treatment, replication, QC and limitations. `PRJNA735889` is reanalysed with a tank-aware mixed model (`variancePartition::dream`, `~ gametogenesis + condition + (1 | tank)` with Satterthwaite degrees of freedom).

## For biologists

AREC asks which genes differ between oyster groups exposed to stress, or between populations with different performance. It checks the original experimental design, reprocesses public RNA-sequencing data, and puts the results into a consistent format with gene descriptions, uncertainty and limitations. This helps researchers choose genes and biological processes for follow-up experiments.

A change in RNA abundance can indicate a protective response or damage. It does not establish that a gene predicts survival or causes greater resilience. The public findings and comparability-reviewed stratum pools are transcriptional associations; global cross-context candidate scoring is demonstrated separately with synthetic data. See the [biological overview](docs/why-this-matters.md) and [guide to reading results](docs/methods.md#reading-the-results).

## What Is Runnable Now

Website counts distinguish public BioProjects from registered study contrasts: one BioProject can contribute multiple contrasts, and shared controls constrain independent replication. The site build checks the registry CSV against the study YAML files to prevent stale metadata from being published.

- Study registration validation against JSON Schema.
- Registry ingestion from YAML into `registry/study_registry.csv`.
- Processed-result harmonization for RNA-seq, methylation, proteomics, and metabolomics-style tables.
- Covariance-aware random-effects meta-analysis (DerSimonian-Laird and REML with shared-control block GLS, cross-checked against R `metafor`) and comparability-reviewed real synthesis (`aree synthesize-real`).
- Transparent biomarker candidate scoring.
- Markdown evidence-card generation.
- An in-browser website query page over all harmonized evidence (DuckDB-WASM reading a build-generated Parquet; requires the `site` extra at build time).
- Demo report generation.
- A Streamlit browser for studies, evidence, and candidate cards.
- Nextflow reanalysis pipelines for RNA-seq (`workflows/rnaseq`, supporting in-pipeline `--reference_accession` fetching), DNA methylation (`workflows/methylation`), proteomics (`workflows/proteomics`), and metabolomics (`workflows/metabolomics`), backed by container definitions in `containers/` and OrthoFinder ortholog releases (9 bivalves, 4 sea stars, 1 copepod) in `data/mappings/orthologs/`.
- Database export CLI (`aree export-db --format sqlite|parquet|jsonld`) and standalone SVG forest plots (`--plots` on `aree build-evidence-cards` plus primary website plots).

Synthetic demo data are clearly labeled as simulated and exercise the analysis and reporting workflow alongside the separately curated real public datasets.

## Install

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev,app]"
```

If you prefer to use an existing Python environment:

```bash
python3 -m pip install -e ".[dev,app]"
```

AREC supports Python 3.8 and newer; CI tests Python 3.8 with the lowest dependency versions `pyproject.toml` allows and Python 3.13 with the highest compatible dependency versions.

Commands read and write project files (`registry/`, `data/`, `reports/`). With an editable install from this checkout they use the checkout. With a regular install (`pip install .`), run `aree` from inside the project directory (any subdirectory works) or set `AREE_ROOT=/path/to/project`.

## Demo Commands

```bash
aree validate-study registry/studies/CGIG_HEAT_RNASEQ_001.yaml
aree register-study registry/studies/CGIG_HEAT_RNASEQ_001.yaml
aree harmonize --study CGIG_HEAT_RNASEQ_001 --input data/demo/processed/CGIG_HEAT_RNASEQ_001_rnaseq.tsv
aree harmonize-demo
aree meta-analyze --phenotype thermal_tolerance --feature-type gene
aree score-candidates
aree build-evidence-cards
aree build-demo-report
```

For real studies, keep evidence separate from the synthetic demo table:

```bash
aree harmonize --study STUDY_ID --input data/processed/STUDY_ID_rnaseq.tsv --mapping data/mappings/MAPPING_RELEASE.tsv --output data/harmonized
```

`--output` is required for any study whose `data_availability.status` is not `simulated_*`, so real evidence cannot land in the demo table by accident. Given a directory, `harmonize` writes one `STUDY_ID.tsv` per study (rerunning a study replaces only its own file), which keeps every committed file well under GitHub's 50 MB warning and 100 MB limit. Point the downstream commands at the same directory; they concatenate every `*.tsv` in it (a single TSV also works). Without `--evidence` they read the demo data:

```bash
aree meta-analyze --evidence data/harmonized --output results/meta_analysis.tsv
aree score-candidates --evidence data/harmonized --output results/candidate_scores.tsv
aree build-evidence-cards --evidence data/harmonized --scores results/candidate_scores.tsv --output-dir results/evidence_cards
```

Before pooling real evidence, review biological comparability and shared samples: by default `meta-analyze` fails closed on shared controls unless `--shared-control-rho` is supplied to model block covariance. The primary website publishes comparability-reviewed per-stratum synthesis without a global cross-context biomarker score.

Scoring recomputes heterogeneity from the evidence it scores, so `meta_analysis.tsv` is for inspection only and a filtered or stale copy cannot change the ranking. Effects are pooled and summarized only within one `effect_size_type`; candidates remain one row per feature so cross-context and multi-omics convergence still count. Use `--phenotype`/`--stressor` on `score-candidates` for a context-specific ranking.

Studies sharing controls must carry the same `dependence_group=GROUP_ID` quality flag on every evidence row. `n_studies` preserves the registered-study count; `n_independent_studies` counts these groups once for scoring and high-priority classification. Shared groups use a conservative sample-count lower bound rather than summed totals, labeled by `sample_size_status`. The DECICOMP temperature and starvation contrasts already carry their shared-control group.

`aree build-evidence-cards --phenotype PHENOTYPE` builds cards for one phenotype only. Card filenames are made safe for every OS (e.g. `NCBI:LOC105317001` → `NCBI_LOC105317001.md`), and each build removes previously generated cards that are no longer in scope, so the directory always matches its evidence.

Rerunning `aree harmonize` on unchanged inputs leaves the evidence table byte-identical (`date_generated` is kept); it only changes when the records do.

Optional interfaces:

```bash
streamlit run app/main.py
quarto render docs/
```

`quarto render docs/` is scaffolded for users with Quarto installed. The runnable Python report generator is `aree build-demo-report`.

## Repository Tree

```text
AREE/
├── README.md
├── LICENSE
├── CITATION.cff
├── CONTRIBUTORS.md
├── contributors.yaml
├── CONTRIBUTING.md
├── CODE_OF_CONDUCT.md
├── docs/
├── registry/
│   ├── studies/
│   ├── controlled_vocabularies/
│   └── study_registry.csv
├── workflows/
│   └── rnaseq/        # Nextflow RNA-seq reanalysis pipeline
├── modules/
├── containers/
├── config/
├── data/
│   ├── demo/
│   ├── reference/
│   └── mappings/
├── src/
│   └── aree/
│       └── schemas/   # study and evidence JSON schemas, shipped with the package
├── app/
├── reports/
├── tests/
├── notebooks/
└── .github/
    └── workflows/
```

## Objective 1 Component Map

| AREC component | Objective 1 function |
|---|---|
| Study registry | Standardizes public dataset intake and study characterization. |
| Controlled vocabularies | Normalizes phenotype, stressor, assay, tissue, and quality labels. |
| JSON schemas (`src/aree/schemas/`) | Makes dataset metadata and evidence tables machine-validatable. |
| Nextflow RNA-seq pipeline | Reproducible raw-read reanalysis into harmonizable evidence. |
| Processed-result harmonizers | Allows studies without raw data to contribute transparent evidence. |
| Identifier mapping | Preserves original IDs while assigning comparable reference identifiers and mapping confidence. |
| Evidence schema | Converts assay-specific outputs into shared biomarker evidence. |
| Meta-analysis code | Pools comparable effects and reports heterogeneity. |
| Candidate scoring | Prioritizes repeated, interpretable, quality-aware biomarker associations without claiming validation. |
| Evidence cards | Produces database-ready summaries with limitations and recommended validation steps. |
| Streamlit/report outputs | Gives researchers and breeders a practical way to inspect and download evidence. |

## Production Status

The meta-analysis engine retains correlated feature/context groups as `dependent_effects_require_covariance` without a pooled estimate or heterogeneity penalty. Shared-sample covariance and biological comparability require review before real synthesis.

| Area | Status |
|---|---|
| Study schema validation | Complete and runnable. |
| Demo registry and synthetic processed results | Complete and runnable. |
| Processed-result harmonization | Complete for MVP input schemas; production importers need assay-specific expansion. |
| Meta-analysis | Complete DL and REML with shared-control block-GLS covariance, cross-checked against R `metafor`. |
| Candidate scoring | Complete transparent framework, audited across weight perturbations. |
| Evidence cards | Complete Markdown output; plots are textual summaries in MVP. |
| Streamlit app | Complete lightweight browser with Real public studies (study-level guardrails) and Synthetic demo modes. |
| Raw RNA-seq Nextflow pipeline | Runnable; tested end to end on synthetic reads in CI. Other assays enter as processed results. |
| Containers | Scaffolded. |
| CI | Python compatibility tests, lint, wheel installation, demo reproducibility and a synthetic Nextflow pipeline run. A separate Pages workflow builds and deploys the website. |

## First Curation Targets

Suggested first public *C. gigas* dataset classes to curate:

1. RNA-seq thermal challenge study with survival or heat-tolerance phenotype.
2. RNA-seq ocean acidification exposure study with growth or shell-formation phenotype.
3. RNA-seq pathogen challenge study with disease resistance or pathogen-load phenotype.
4. WGBS or EM-seq temperature or acidification study with methylation changes linked to resilience.
5. Proteomics heat or pathogen challenge study with tissue-specific abundance changes.
6. Metabolomics hypoxia or salinity exposure study with survival or recovery outcomes.
7. Larval viability study under acidification or temperature stress.
8. Family or breeding-line comparison under thermal challenge.
9. Salinity or freshwater exposure study with recovery following stress.
10. Multi-stressor exposure study combining temperature with pH, hypoxia, or pathogen challenge.

Do not invent accession numbers during curation. Add only accessions verified from primary repositories or publications.

## Citation and Contributors

Contributor attribution and citation metadata are maintained in [`contributors.yaml`](contributors.yaml) and synced to [`CITATION.cff`](CITATION.cff) and [`CONTRIBUTORS.md`](CONTRIBUTORS.md).

- Add a contributor: `aree add-contributor --given-name "Jane" --family-name "Doe" --affiliation "..." --role "Data curation"`
- Regenerate citation files after manual edits: `aree sync-attribution`
- Print a ready-to-paste citation: `aree cite --format text` (or `bibtex` / `cff`)

See [`CONTRIBUTORS.md`](CONTRIBUTORS.md) for the full contributor table, BibTeX entry, and primary dataset citation guidance.

