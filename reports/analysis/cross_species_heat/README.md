# Gill heat response: Pacific oyster against blue mussel

`scripts/compare_cross_species_heat.py`, following [PLAN.md](PLAN.md), which was committed before the comparison was run. Three oyster BioProjects (PRJNA407831, PRJNA516762, PRJNA913164) and two mussel BioProjects (PRJNA1050756, PRJNA1369971) are compared over 8,553 one-to-one orthologs. Fold changes are not pooled across species.

## Result

- **The overall responses agree weakly.** Spearman 0.20 (Atlantic mussel) and 0.27 (Norwegian mussel) against the pooled oyster effect. Shuffling Atlantic temperature labels gives a correlation this strong in 10 of 2,000 relabelings (p = 0.005).
- **The agreement cannot be called heat-specific.** Mussel heat matches the oyster response to harmful algae at least as well as it matches oyster heat.
- **No single gene is called shared**, and none is called opposite.
- **Three gene families are called shared, all rising:** HSP70, BIRC7-like inhibitors of apoptosis and ERp29. Only HSP70 holds in every sensitivity version. That orthogroup mixes inducible, constitutive, endoplasmic reticulum (ER) and mitochondrial members, so the call is not evidence of a shared classic heat-shock response (section 3).

In the plan's terms: broad similarity that may be general stress, with too little power to name genes.

## 1. Overall agreement

| Mussel contrast | Spearman with pooled oyster heat | Genes |
|---|---:|---:|
| PRJNA1050756, 25 v 20 °C (primary) | 0.20 | 8,553 |
| PRJNA1369971, 25 v 15 °C (replication) | 0.27 | 8,553 |
| PRJNA1050756, 30 v 20 °C (sensitivity) | 0.23 | 8,480 |
| PRJNA1050756, 25 v 20 °C after 34 days (sensitivity) | 0.11 | 8,516 |

The permutation test uses mean log-count changes blocked by source (observed 0.21; 95% of relabelings are below 0.17 in absolute value).

## 2. Shared genes

None of 8,553 genes reaches FDR < 0.05. This is mostly a limit of the oyster evidence: 50 genes pass its two-of-three rule on their own, against 779 for the two mussel studies. The oyster studies correlate at only 0.02-0.12 with each other (mussel studies: 0.58), and PRJNA516762 (3 v 3 pools) has 12 significant genes in this set.

The closest genes are mostly chaperones, all rising in both species: ERp29 (FDR 0.103), HSC70/HSP70 cognate 4 (0.104), stress-induced-phosphoprotein 1 (0.30) and MANF (0.45). These are not calls.

## 3. Gene families

| Orthogroup | Family | Direction | FDR | Sensitivity versions passed (of 7) |
|---|---|---|---:|---:|
| OG0000360 | HSP70, mixed types (10 oyster and 10 mussel genes) | up | 0.0007 | 7 |
| OG0000035 | BIRC7-like inhibitors of apoptosis (27 and 40 genes) | up | 0.024 | 6 (not the 34-day contrast) |
| OG0009253 | ERp29 (1 and 1 gene) | up | 0.036 | 4 (fails without PRJNA407831, without PRJNA913164, and at rho 0.8) |

The other families named in the plan are unresolved: HSP90 (FDR 0.12, rising in both species), ER chaperones (BiP 0.34, MANF 0.23, the rest higher) and small HSP/crystallin (1.0). A family call means that some member rises in each species, not that the same member does.

This matters for HSP70. In oyster the call comes from inducible genes at 35 °C (heat shock protein 68 and 70 B2, log2 change 5-8). In Atlantic mussels at 25 °C the significant members are one BiP copy, the mitochondrial stress-70 protein and the constitutive cognate 71 kDa protein; the inducible genes (log2 change 0.8-1.4) are not significant there, though they rise in Norwegian mussels and in Atlantic mussels at 30 °C. Without the BiP and mitochondrial genes the family is still called shared (FDR 0.0005, checked after the fact), with the cognate protein carrying the Atlantic side.

## 4. Heat or general stress?

| Oyster gill contrast | Atlantic mussel heat | Norwegian mussel heat |
|---|---:|---:|
| Heat, PRJNA407831 | 0.12 | 0.16 |
| Heat, PRJNA516762 | -0.05 | -0.02 |
| Heat, PRJNA913164 | 0.22 | 0.29 |
| **Mean of the heat projects** | **0.10** | **0.14** |
| Harmful algae, PRJEB18614 | 0.24 | 0.28 |
| Salinity, PRJNA756710 | 0.04 | 0.01 |
| Tire leachate and particles, PRJNA856813 | -0.03 | -0.05 |

The plan required the heat mean to exceed every non-heat project for both mussel studies. Harmful algae breaks that. The agreement is not universal, since salinity and tire exposure do not show it. Section 5 looks at why.

## 5. Why does harmful algae resemble mussel heat? (exploratory)

**Not planned in advance:** these checks were chosen after seeing section 4 and are a hypothesis, not a test. `scripts/explore_heat_algae_similarity.py`.

**Reading:** the responses mix a general stress pattern, which algae shares, with the classic heat-shock response, which it does not. The primary mussel contrasts are mild (25 °C) and show mostly the first.

| Median z by gene group | Genes | Algae | Atlantic 25 °C | Norway 25 °C | Atlantic 30 °C | Oyster 30 °C | Oyster 35 °C, 24 h |
|---|---:|---:|---:|---:|---:|---:|---:|
| ER folding and secretion | 66 | 4.4 | 2.4 | 3.0 | 3.9 | 2.6 | 2.3 |
| RNA processing and translation | 474 | 3.5 | 0.9 | 1.9 | 4.8 | 0.8 | 1.9 |
| Cilia and microtubules | 267 | -0.4 | -1.5 | -2.6 | -2.5 | -2.0 | -0.6 |
| All other genes | 7,707 | 0.5 | 0.2 | 0.3 | 0.2 | 0.1 | 0.1 |

- **Classic heat shock is absent under algae.** Inducible HSP70 genes are flat or lower, BAG3 is flat and small HSPs fall. They rise strongly at 35 °C in oyster and at 30 °C in mussel (`exploratory_heat_shock.tsv`).
- **The similarity is broad.** Without the four gene groups the correlations with algae are still 0.23 and 0.26.
- **Study noise explains part of the ranking in section 4.** Corrected for sampling error, algae (0.35 Atlantic, 0.34 Norway) and the 30 °C oyster study (0.35, 0.38) match mussel heat about equally. "Not heat-specific" stands; "closer to algae than to heat" does not. The 35 °C contrasts at 2 h and 6 h are too noisy to correct.
- **No technical cause was found.** Expression level, transcript length and mapping rate leave the correlations at 0.25 and 0.27. Shuffled Atlantic labels match the algae correlation in 8 of 2,000 relabelings (p = 0.0045).
- **Not ruled out:** diet is partly confounded with sequencing pool in PRJEB18614, whose counts are no longer available to test it. Lower cilia expression could mean fewer ciliated cells. Gene groups come from annotation text, not a curated ontology.

A sharper test would compare mussel at about 30 °C with oyster at 35 °C on the classic heat-shock genes. It needs a second mussel study near 30 °C. That test is now in [heat_shock_30C](../heat_shock_30C/README.md).

## Sensitivity (`sensitivity.tsv`)

| Version | Shared genes |
|---|---:|
| Primary | 0 |
| Without PRJNA407831, or without PRJNA913164 | 0 |
| Without PRJNA516762 | 2 (ERp29, HSC70) |
| Atlantic mussel at 30 °C | 11 (9 up, 2 down) |
| Atlantic mussel after 34 days | 0 |
| Genes tested in all five studies | 0 |
| Shared-control rho 0 / 0.8 | 6 / 0 |

The 30 °C mussel contrast is nearer the oyster doses and gives the most genes, among them HSC70, HSP90 (heat shock protein 83-like), stress-induced-phosphoprotein 1, BAG3 and MafK. It is near-lethal, only one study has it, and it was not the primary contrast, so these are leads for a new study and not findings. `sensitivity_shared_genes.tsv` lists every gene called in any version.

## Limits

- Doses differ: oysters had 30-35 °C for hours; the primary mussel contrasts had 25 °C, for up to weeks.
- PRJNA407831 has no time-matched control, so heat is confounded with time.
- PRJNA1369971 has one header tank per temperature, so temperature is not replicated at that level.
- Mapping rate is higher at 25 °C in both mussel studies, and both come from one laboratory.
- Atlantic libraries share tanks (one per source), which the label shuffling cannot account for because tank labels are not published.
- "Unresolved" does not mean species-specific.
- These are expression responses, not evidence of heat tolerance.

## Files

`concordance.tsv` (analyses 1 and 4), `gene_calls.tsv` (every tested gene), `family_calls.tsv` (every tested orthogroup), `sensitivity.tsv`, `sensitivity_shared_genes.tsv`, and `exploratory_*.tsv` (section 5). The permutations need the DESeq2 normalized counts of the PRJNA1050756 T1 fit (`scripts/run_prjna1050756_deseq2.sh`), which are kept outside the repository.
