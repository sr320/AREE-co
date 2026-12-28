# Plan: shared gill heat response in Pacific oyster and blue mussel

Status: **approved 2026-12-28, before any cross-species result was computed.** Later changes are listed under "Deviations".

## Question

Which genes respond to warming in the same direction in Pacific oyster (*Crassostrea gigas*) and blue mussel (*Mytilus edulis*) gill, and is that agreement specific to heat rather than general stress?

This asks about direction and overlap. Fold changes are not pooled across species, because temperature, duration and controls differ too much for an average to mean anything.

## What we already know

The plan is not blind. These within-species results have been seen:

- **Oyster:** two small heat shock protein / crystallin genes replicate in the existing gill heat stratum.
- **Mussel:** 740 genes are significant in both studies in the matched 25 v 20 °C contrast, 99.2% in the same direction. Endoplasmic reticulum (ER) chaperones rise and C1q-domain genes fall.

Finding these genes again within a species is not new evidence. The new evidence is agreement between species.

## Studies

### Included (gill, harmonized)

| Species | BioProject | Contrast | Libraries | Role |
|---|---|---|---|---|
| Oyster | PRJNA407831 | 35 °C for 6 h and 24 h v 0 h | 12 and 12 v 11 pools | Primary; two times combined into one study |
| Oyster | PRJNA516762 | 35 °C for 2 h v 12 °C | 3 v 3 pools | Primary |
| Oyster | PRJNA913164 | 30 v 20 °C | 21 v 23 | Primary |
| Mussel | PRJNA1050756 | 25 v 20 °C on reaching target | 12 v 12 | Primary |
| Mussel | PRJNA1369971 | 25 v 15 °C, about 3 and 34 days | 20 v 20 | Primary |
| Mussel | PRJNA1050756 | 30 v 20 °C on reaching target | 11 v 12 | Sensitivity: replaces the 25 °C contrast, never added to it |
| Mussel | PRJNA1050756 | 25 v 20 °C after 34 days | 12 v 10 | Sensitivity: replaces the 25 °C contrast |
| Sydney rock oyster | PRJNA289038 | 30 v 22 °C for one week | 6 v 6 | Exploratory only: pooled tissues, not gill |

The independent unit is the BioProject: three for oyster and two for mussel.

### Excluded

| BioProject | Reason |
|---|---|
| PRJNA1244231 | Each group is one RNA pool sequenced three times |
| PRJNA1511593 | Heat is confounded with genetically distinct groups |
| PRJEB86646, PRJNA593309 | Whole-animal tissue, warm acclimation |
| PRJNA298285 | Larvae |
| PRJNA694496 | Selected lines, not a heat exposure |

## Genes compared

- **Primary set:** one-to-one oyster-mussel orthologs (OrthoFinder v9) tested in at least two oyster BioProjects and both mussel studies. About **8,550 genes**; about 7,700 are tested in all three oyster projects. "Tested" means the record has an adjusted p-value.
- **Gene families:** one-to-one filtering removes most HSP70 genes. Of 158 mussel genes annotated to the HSP70 family, 11 are one-to-one. A gene-level analysis alone would therefore miss the best-known heat response, so orthogroups are tested separately (Analysis 3).

## Analyses

### 1. Does the overall response agree? (primary)

- **Statistic:** Spearman correlation, over the primary set, between the PRJNA1050756 25 v 20 °C log2 fold changes and the pooled oyster effect from the existing REML model.
- **Null:** shuffle mussel temperature labels within source, 2,000 times, and recompute. The Salmon counts are on ST5. Shuffling genes instead would ignore gene-gene correlation and overstate significance.
- **Replication:** the same correlation with PRJNA1369971, reported without a permutation p-value unless its counts are found.
- **Agreement:** permutation p < 0.05, positive correlation, and a positive correlation in PRJNA1369971.

### 2. Which genes are shared? (primary)

For each gene and each direction, using one-sided p-values:

1. **Oyster:** combine the 6 h and 24 h contrasts with the existing shared-control covariance (rho 0.5), then require support from at least two BioProjects (partial conjunction test: twice the second-smallest of three p-values; the larger p-value when only two are tested).
2. **Mussel:** require both studies (larger p-value).
3. **Both species:** take the larger of the two species p-values.
4. Double the smaller of the up and down p-values, then apply Benjamini-Hochberg across the primary set.

| Call | Rule |
|---|---|
| Shared | FDR < 0.05 in the same direction in both species |
| Opposite | The same test with the mussel direction reversed, FDR < 0.05 |
| Unresolved | Everything else |

"Unresolved" does not mean species-specific. A gene missing from one species' list may only reflect low power, so no species-specific list will be reported.

### 3. Do gene families respond together? (secondary)

- Test each orthogroup with at least one tested gene in both species. Combine member genes within a study with Simes' method per direction, then apply the rules of Analysis 2.
- A family may be called both up and down if different members move in opposite directions; report it as mixed.
- Report four families whatever the result: HSP70, HSP90, small HSP/crystallin and ER chaperones.

### 4. Is it heat, or general stress? (secondary)

- Compare the six oyster-heat by mussel-heat correlations with correlations between mussel heat and non-heat oyster gill records: salinity (PRJNA756710), harmful algae (PRJEB18614) and tire leachate and particles (PRJNA856813, averaged as one project).
- Call the agreement heat-associated only if, for **both** mussel studies, the mean correlation with oyster heat exceeds the correlation with every non-heat project.
- PRJNA913164's heat-plus-emersion record is left out because it includes heat and shares controls.
- With three non-heat projects this is a check, not a formal test.

## Sensitivity checks

1. Leave out each oyster BioProject in turn. PRJNA516762 is small, and PRJNA913164 is 3' tag-seq with low mapping.
2. Replace the mussel 25 °C contrast with the 30 °C one, then with the 34-day one.
3. Use only genes tested in all five studies.
4. Shared-control rho of 0 and 0.8.

A shared gene is **robust** if it keeps its direction in every check and stays at FDR < 0.05 in at least three of the four checks. For a check with several versions, it must pass all of them.

## Limits to state with any result

- Doses differ: oysters had 30-35 °C for hours, while primary mussels had 25 °C for up to weeks.
- PRJNA407831 has no time-matched control, so heat is confounded with time since the start.
- PRJNA1369971 has one header tank per temperature, so its temperature effect is not replicated at that level.
- Mapping rate is higher at 25 °C in both mussel studies, so a shared technical effect is possible there.
- Both mussel studies come from one laboratory.
- Two species cannot show that a response is ancestral or general to bivalves.
- These are expression responses, not evidence of heat tolerance.

## Reading the outcome

| Result | Conclusion |
|---|---|
| Analysis 1 agrees, shared genes found, heat-associated | A shared heat response; the robust genes are candidates for follow-up |
| Analysis 1 agrees, not heat-associated | A shared stress response; do not call it heat-specific |
| Analysis 1 agrees, few or no shared genes | Broad similarity, too little power to name genes |
| Analysis 1 does not agree | No detectable shared response at these doses; report it as such |

## Outputs

- `scripts/compare_cross_species_heat.py`, with tests on simulated data for the conjunction, direction and Simes steps, written before the real run.
- In this folder: `README.md`, `concordance.tsv`, `gene_calls.tsv`, `family_calls.tsv` and `sensitivity.tsv`.
- No change to `config/synthesis_strata.yaml`; the mussel records stay unpooled.

## Decisions for review

1. **Main mussel contrast: 25 °C (proposed) or 30 °C.** 25 °C has a second mussel study to replicate it. 30 °C is closer to the oyster doses but near-lethal, and only one study has it.
2. **Oyster evidence: two of three BioProjects (proposed) or all three.** Requiring all three would let the smallest study (3 v 3) decide most genes.
3. **Sydney rock oyster: exploratory only (proposed) or left out.**

## Deviations

All were made after the first run. None changes a gene call or any planned test.

1. **Family labels corrected.** The text patterns for the named families missed the HSP90 orthogroup (annotated "heat shock protein 83" in oyster) and matched some unrelated genes (Cdc37, mu-crystallin, crystallin J1A). Only the labels in `family_calls.tsv` changed.
2. **Sensitivity checks added for families.** The plan specified them only for genes. The version limited to genes tested in all five studies was not applied to families.
3. **Exploratory follow-up added.** Section 5 of the README examines the harmful-algae result with checks chosen after seeing it. It changes no planned analysis or call.
