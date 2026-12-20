# Contributors & Citation

This file is generated from [`contributors.yaml`](contributors.yaml). To add or update a contributor, see [Adding a contributor](#adding-a-contributor) below.

## How to Cite

If you use AREC, please cite this repository and the underlying public datasets.

**Plain text**

> Roberts, S. (2026). Aquaculture Resilience Evidence Companion (Version 0.2.0) [Computer software]. https://doi.org/10.5281/zenodo.25161827

**BibTeX**

```bibtex
@software{arec_2026,
  author  = {Roberts, Steven},
  title   = {{Aquaculture Resilience Evidence Companion}},
  version = {0.2.0},
  year    = {2026},
  url     = {https://github.com/sr320/AREE-co},
  doi     = {10.5281/zenodo.25161827},
}
```

Machine-readable citation metadata is also provided in `CITATION.cff` (used automatically by GitHub's **Cite this repository** button), which lists the results dataset and the primary studies as references.

### Citing AREC results

The software citation above covers the code. When you use AREC's findings (harmonized differential-expression evidence, candidate scores, cross-study syntheses or evidence cards), cite the results as a dataset and give the version you used: these results are regenerated when studies are added or the ortholog map changes, so a finding may differ between versions.

Harmonized per-study differential-expression evidence from public raw-data reanalyses, translated to M. gigas genes through the OrthoFinder v9 ortholog map, with the candidate scores, cross-study syntheses and evidence cards built from it.

**Plain text**

> Roberts, S. (2026). AREC cross-study reanalysis results: harmonized differential expression evidence, candidate scores and syntheses (Version ortholog-release-v9) [Data set]. https://doi.org/10.5281/zenodo.25161827

**BibTeX**

```bibtex
@misc{arec_results_2026,
  author       = {Roberts, Steven},
  title        = {{AREC cross-study reanalysis results: harmonized differential expression evidence, candidate scores and syntheses}},
  year         = {2026},
  howpublished = {\url{https://sr320.github.io/AREE-co/}},
  note         = {Data set, version ortholog-release-v9},
  doi          = {10.5281/zenodo.25161827},
}
```

When reporting results derived from AREC, please also cite the primary public studies behind them, listed in `registry/study_registry.csv`.

## Contributors

| Name | Affiliation | Roles | ORCID | GitHub |
|---|---|---|---|---|
| Steven Roberts | University of Washington | Conceptualization, Methodology, Software, Data curation, Project administration |  | [@sr320](https://github.com/sr320) |

## Acknowledgments

- AI-assisted software development: Claude (Anthropic), Antigravity / Gemini (Google), and GitHub Copilot were used to assist with code generation, refactoring, testing, documentation, and workflow/website scaffolding. All scientific interpretations were directed, reviewed, and verified by human contributors, who take full responsibility for the repository and its outputs.

## Adding a Contributor

Add a contributor from the command line (this updates `contributors.yaml`, `CITATION.cff`, and `CONTRIBUTORS.md` together):

```bash
aree add-contributor --given-name "Jane" --family-name "Doe" \
  --affiliation "University of Example" \
  --orcid "0000-0000-0000-0000" \
  --github "janedoe" \
  --role "Data curation" --role "Software"
```

Or edit `contributors.yaml` directly and run:

```bash
aree sync-attribution
```

Standard [CRediT](https://credit.niso.org/) roles are recommended (e.g., `Conceptualization`, `Data curation`, `Formal analysis`, `Methodology`, `Software`, `Validation`, `Visualization`, `Writing - review & editing`), though custom role descriptions are also accepted.
