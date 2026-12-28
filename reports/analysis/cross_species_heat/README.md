# Gill heat response: Pacific oyster against blue mussel

`scripts/compare_cross_species_heat.py`, following [PLAN.md](PLAN.md), which was committed before the comparison was run. Three oyster BioProjects (PRJNA407831, PRJNA516762, PRJNA913164) and two mussel BioProjects (PRJNA1050756, PRJNA1369971) are compared over 8,553 one-to-one orthologs. Fold changes are not pooled across species.

## Result

- **The overall responses agree weakly.** Spearman 0.20 (Atlantic mussel) and 0.27 (Norwegian mussel) against the pooled oyster effect. Shuffling Atlantic temperature labels gives a correlation this strong in 10 of 2,000 relabelings (p = 0.005).
- **The agreement cannot be called heat-specific.** Mussel heat matches the oyster response to harmful algae at least as well as it matches oyster heat.
- **No single gene is called shared**, and none is called opposite.
- **Three gene families are called shared, all rising:** inducible HSP70, BIRC7-like inhibitors of apoptosis and ERp29. Only HSP70 holds in every sensitivity version.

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
| OG0000360 | HSP70, inducible type (10 oyster and 10 mussel genes) | up | 0.0007 | 7 |
| OG0000035 | BIRC7-like inhibitors of apoptosis (27 and 40 genes) | up | 0.024 | 6 (not the 34-day contrast) |
| OG0009253 | ERp29 (1 and 1 gene) | up | 0.036 | 4 (fails without PRJNA407831, without PRJNA913164, and at rho 0.8) |

The other families named in the plan are unresolved: HSP90 (FDR 0.12, rising in both species), ER chaperones (BiP 0.34, MANF 0.23, the rest higher) and small HSP/crystallin (1.0). A family call means that some member rises in each species, not that the same member does.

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

The plan required the heat mean to exceed every non-heat project for both mussel studies. Harmful algae breaks that. The agreement is not universal, since salinity and tire exposure do not show it. Why the algal response resembles mussel heat was not examined.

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

`concordance.tsv` (analyses 1 and 4), `gene_calls.tsv` (every tested gene), `family_calls.tsv` (every tested orthogroup), `sensitivity.tsv`, `sensitivity_shared_genes.tsv`. The permutation needs the DESeq2 normalized counts of the PRJNA1050756 T1 fit (`scripts/run_prjna1050756_deseq2.sh`), which are kept outside the repository.
