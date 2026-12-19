# Interpreting Evidence

AREC separates resilience-associated, stress-response, disease-associated, environmental exposure, and suggestive evidence. This distinction prevents overclaiming.

## How expression findings relate to resilience

**Differentially expressed genes are potential clues to resilience; differential expression alone does not establish a resilience marker.** It shows that RNA abundance differs between the groups being compared. The biological interpretation depends on the comparison and whether resilience was measured.

In aquaculture, resilience needs an observable outcome, such as survival during a challenge, maintained growth, lower disease burden, or recovery afterward. Expression becomes evidence for resilience when it is associated with that outcome. A marker can track an outcome without causing it; a causal claim requires additional experiments. The [FDA–NIH biomarker framework](https://pmc.ncbi.nlm.nih.gov/articles/PMC5813875/) distinguishes biological indicators from biomarkers associated with outcomes and specific uses.

| Comparison | What the expression difference supports |
| --- | --- |
| Heat-exposed versus unexposed oysters | A **heat-response marker**. The difference could reflect protection, damage, or both. |
| A thermotolerance-selected population versus controls, with better survival demonstrated | A **candidate resilience-associated marker**. Other differences between the populations could also explain expression. |
| Expression measured before challenge that consistently forecasts subsequent survival in independent animals | Stronger evidence for a **marker useful for forecasting resilience** in that tested context. This is a validation target, not a claim about the current cards. |

The current studies illustrate these distinctions. PRJNA516762 compares heat exposure with an untreated control; its released contrast measures a molecular heat response without an organism-level thermal-tolerance outcome. PRJNA694496 compares larvae from a thermotolerance-selected population with controls at ambient conditions. The selected population had better heat-challenge and summer survival in the [original study](https://www.frontiersin.org/journals/physiology/articles/10.3389/fphys.2021.663023/full). AREC interprets its expression differences as candidates associated with a more tolerant population; they have not been shown to predict each individual oyster's survival.

## Expression direction and statistical significance

**Higher expression does not automatically mean greater resilience.** For example, high expression of a heat-shock gene could indicate an effective protective response or severe cellular stress. A tolerant oyster might need less induction because it experiences less damage. This is an illustrative possibility, not a conclusion about a particular gene in the evidence cards.

Sampling time changes the interpretation: baseline preparedness, acute response, and recovery represent different biological states. Tissue, life stage, family, exposure intensity and cell composition can also affect measured expression. On the findings pages, a positive effect means higher expression in the stated treatment relative to its control; it does not mean a favorable effect on resilience.

A small adjusted p-value supports an expression difference under the statistical model. It does not measure how well a gene forecasts survival or establish that changing its expression improves tolerance. Large expression changes and plausible gene functions can guide follow-up, but they do not replace outcome evidence.

## From a finding to a useful resilience marker

1. **Connect expression to a measured outcome**, ideally in the same animals or clearly defined families and experimental units. Specify whether the intended marker measures current response, future performance, or recovery.
2. **Validate the relationship independently**, with tissue, life stage, exposure and sampling time specified and experimental dependence accounted for.
3. **Test practical performance**, including whether expression adds useful information about outcomes beyond factors such as family, size and environment. An assay intended for use before a challenge must be validated at that sampling time.
4. **Test causality separately** if claiming that a gene contributes to resilience, rather than serving as an indicator.

The current real evidence cards are **study-specific molecular findings with varying relevance to resilience**. Read their phenotype interpretation and study limitations to see whether survival, performance or recovery was measured and how it relates to the expression samples. The ten-per-study selection is a browsing choice based on statistical evidence or descriptive effect size; it does not identify the ten best resilience markers. Presence in multiple cards or studies is not sufficient validation when contrasts differ or samples are shared.

## Meta-analysis

The primary website presents real study-level findings alongside [comparability-reviewed cross-study synthesis](../meta-analysis.qmd) for five curated biological strata (`config/synthesis_strata.yaml`). Synthetic pooled results remain available in the secondary demo section.

By default, if multiple usable effects in a feature/context group share a replication group, the engine retains the group with `pooling_status=dependent_effects_require_covariance` and no pooled effect, standard error or heterogeneity estimate. When a shared-control sampling correlation (`--shared-control-rho`, defaulting to `0.5` in `synthesize-real` with sensitivity checks across `0.0`, `0.5`, and `0.8`) is explicitly modeled, contrasts within a dependence group are combined via block-covariance GLS before random-effects pooling across independent groups, leaving out any contrast that GLS would weight negatively so that the group summary stays within the range of its contrasts; single-group-only cases are labeled `single_independent_group` without between-study heterogeneity or directional replication claims.

Each pooled row carries two significance calls. `p_value`, `adjusted_p_value` and `pooled_ci_low`/`pooled_ci_high` come from the Knapp-Hartung t-test on (independent groups − 1) degrees of freedom; with two or three groups the interval is wide and the pooled test is rarely significant, which is the honest reading of so few studies. `replicated` marks features where every independent group is significant on its own (`replication_adjusted_p_value` < 0.05) and all groups agree in direction. Read a replicated feature as "seen in each of these studies", and the pooled interval as how little two or three studies pin down the average effect.

Comparable effects are pooled only within the same `effect_size_type`; effects on different scales are never pooled. Effects without usable uncertainty or marked as exploratory because tank clustering is unmodeled cannot be pooled. They remain in the meta-analysis table with a `pooling_status` (`pooled`, `pooled_covariance_adjusted`, `single_independent_group`, `single_effect`, `no_standard_errors`, or `no_inference_eligible_effects`) and are counted in `n_effects_excluded`/`excluded_study_ids`; the report lists per-study coverage. Random-effects summaries report heterogeneity so contradictory findings remain visible.

## Candidate Scores

The primary real-study findings and cards do not use a global candidate score. Synthetic scores demonstrate the scoring workflow in the secondary demo section.

Candidate scores are prioritization aids. High-scoring candidates should be treated as targets for follow-up validation, not confirmed biomarkers.

`n_studies` counts registered study IDs; `n_independent_studies` counts replication groups. Evidence with a shared `dependence_group=GROUP_ID` quality flag counts as one group for the replication reward and ranking category. Directional consistency is computed after averaging correlated contrasts within each group and effect-size type. For shared samples, `total_biological_sample_size` is a conservative lower bound (the largest study total per group), identified by `sample_size_status`; it is not the exact number of unique animals or libraries. Reported sample sizes may describe animals or pooled libraries, so biological replication must also be checked on the study detail page.

PRJEB86646 and PRJEB86618 share six DECICOMP control libraries and carry the same dependence group. Their agreement alone cannot establish independent cross-study replication.

The two PRJNA913164 records (30 C seawater, and 30 C followed by 44 C emersion) share the same 23 diploid and triploid 20 C control oysters and carry the dependence group `PRJNA913164_20C_controls`, so they too count as one replication group.

The PRJNA593309 records (OsHV-1 at 21 C, and 29 C versus 21 C during infection) use different oysters from the same three 21 C tanks and carry `PRJNA593309_21C_tanks`. The two PRJNA856813 tire records (high leachate and high microparticles) test against the same six gill control oysters and carry `PRJNA856813_gill_controls`.

The two PRJNA515169 Vibrio records (virulent V. crassostreae J2-9 and V. tasmaniensis LGP32) test against the same three mock-injected pools and carry `PRJNA515169_mock_pools`.

The two PRJNA407831 heat records (35 C for 6 h and for 24 h) test against the same twelve 0 h gill pools and carry `PRJNA407831_0h_pools`.

The PRJNA298285 larval records (acidified, warmed, and acidified + warmed) test against the same six ambient larval libraries; only the acidification record is harmonized, with the dependence group `PRJNA298285_ambient_larvae`, because warming accelerates development and the warming contrasts mostly measure developmental stage.

The PRJEB58194 F1 records (offspring exposed to the pesticide mixture, TE, and control offspring of exposed parents, ET) test against the same six TT libraries with the dependence group `PRJEB58194_F1_TT`; only the direct-exposure record is harmonized, because the parental contrast compares offspring of genetically distinct parents. The F0 record uses separate F0 animals.

The two PRJNA852380 Vibrio records (12 h and 24 h after exposure) test against the same three control digestive glands and carry `PRJNA852380_controls`.

PRJNA735889 is now reanalysed with a tank-aware mixed model (`variancePartition::dream`, `~ gametogenesis + condition + (1 | tank)` with Satterthwaite degrees of freedom), removing the unmodeled-tank exploratory flag while keeping its design caveats (pH band contrast without an ambient pH 8.0 reference, one tank per pH level, and a transcriptional gametogenesis proxy). Any future evidence marked `exploratory_tank_clustering_unmodeled` receives no significance reward, cannot promote a candidate to the high-priority cross-study category, and remains visible with its limitations. `best_adjusted_p_value` in scores excludes any exploratory values; original nominal values remain in the evidence for provenance.

## Contradictory Findings

Contradictions are retained in evidence rows, meta-analysis summaries, and evidence cards. A context-dependent candidate can be biologically important but needs careful validation.
