# Do oyster and mussel gill share the classic heat-shock response?

**Yes, under severe heat.** Inducible HSP70, small HSPs and BAG3 rise in oyster gill at 35 °C and in mussel gill at 30 °C, in every study required by the plan. HSP90 is unresolved. The rest of the gill response does not agree between the species.

The test followed [PLAN.md](PLAN.md), which fixed the gene families and rules before any new reads were downloaded. It is not blind: the oyster results were already known.

## Main result (`family_tests.tsv`)

One-sided p-values for a rise. A family is called when the largest of the four, after Holm's correction, is below 0.05.

| Family | Oyster PRJNA407831 | Oyster PRJNA516762 | Mussel PRJEB48959 | Mussel PRJNA954971 | Holm p | Call |
|---|---:|---:|---:|---:|---:|---|
| Inducible HSP70 | 1e-71 | 9e-39 | 8e-53 | 1e-159 | 4e-38 | **Shared rise** |
| Small HSP | 4e-33 | 3e-36 | 5e-132 | < 1e-300 | 1e-32 | **Shared rise** |
| BAG3 | 4e-50 | 2e-05 | 4e-14 | 2e-157 | 4e-05 | **Shared rise** |
| HSP90 | 2e-05 | 0.15 | 1e-04 | 2e-14 | 0.15 | Unresolved |

- **The plan's rule is met:** inducible HSP70 plus at least one other family.
- **All three calls are robust.** They hold in every planned variation (`sensitivity.tsv`): 33 °C instead of 30 °C, with ambiguous HSP70 genes, with mussel counts summed per family, and with other shared-control correlations.
- **HSP90 rises in both mussel studies.** Only oyster at 2 h fails to show it, so this is missing evidence, not a species difference.

## How large are the rises? (`family_counts.tsv`)

Median normalized counts, summed over each family.

| Family | PRJEB48959, 5 to 30 °C | PRJNA954971, 18 to 30 °C | PRJEB41447, field to 32 °C |
|---|---:|---:|---:|
| Inducible HSP70 | 79 to 17,318 | 70 to 805,856 | 167 to 645 |
| Small HSP | 737 to 243,852 | 2,446 to 1,085,792 | 586 to 1,649 |
| BAG3 | 1,100 to 1,529 | 1,418 to 117,156 | 1,529 to 5,471 |
| HSP90 | 46,276 to 78,852 | 60,414 to 400,563 | 21,757 to 65,458 |

- **No single animal drives the HSP70 and small HSP calls.** In both primary studies every heated library is above every control.
- **BAG3 is weak in PRJEB48959.** One of its four genes rises (3.3 log2); the family total rises 1.4-fold and the groups overlap.

## The counterexample: PRJEB41447

[Clark et al. 2021](https://doi.org/10.1016/j.scitotenv.2020.144366) reported no enrichment of the classical stress response in these mussels, which spent 2 h in 32 °C air. Here all four families pass the same test (p = 9e-14 for HSP70, 5e-09 BAG3, 1e-08 HSP90, 0.002 small HSP), so by the plan's rule it does not limit the conclusion.

**The rises are small, though.** Inducible HSP70 increases about 4-fold, against more than 200-fold in the primary studies, and heated and control mussels overlap for HSP70 and small HSPs. Two hours without recovery may be too short, or these mussels may respond less. The controls were also sampled in the field, so handling is mixed with heat. This study is weak support, not a replication.

## Is it specific to heat?

No claim is made. In PRJEB48959, 15‰ salinity barely moves these families: small HSPs rise about 2 log2 (p = 0.002), against 6-11 log2 for most members at 30 °C, and HSP70 and BAG3 do not rise. Four of the five inducible HSP70 genes had too few reads to test there. In oyster, inducible HSP70, small HSPs and BAG3 do rise at low salinity combined with *Vibrio* injection (PRJNA756710).

## Overall similarity (`similarity.tsv`)

Spearman correlation with the pooled oyster 35 °C effect over one-to-one orthologs.

| Mussel contrast | Spearman | Genes |
|---|---:|---:|
| PRJEB48959, 30 v 5 °C | -0.08 | 7,212 |
| PRJNA954971, 30 v 18 °C | 0.03 | 8,573 |
| PRJEB48959, 33 v 5 °C | 0.12 | 7,781 |
| PRJEB41447, 32 °C v field | 0.18 | 8,513 |
| PRJNA1050756, 30 v 20 °C (seen before) | 0.13 | 8,607 |
| PRJEB48959, 15 v 23‰ | -0.07 | 6,929 |

Across all 252 relabelings of the PRJEB48959 mussels, 42 are as extreme as the true one (p = 0.17). So the species share a small set of heat-shock genes, not a similar gill-wide response.

**Exploratory (`gene_groups.tsv`):** ER folding genes lean upward in every heat contrast (median z 0.7 to 3.9). Cilia genes do not behave consistently: lower in PRJEB48959 and PRJNA1050756, slightly higher in PRJNA954971 and higher in PRJEB41447. The earlier suggestion that heat lowers cilia expression in mussels does not generalize.

## Data quality

| Study | Group | Libraries | Mapping rate |
|---|---|---:|---|
| PRJEB48959 | 5 °C | 5 | 24.4-30.9% |
| | 30 °C | 5 | 28.0-46.0% |
| | 33 °C | 5, one dropped | 22.8-44.8% |
| | 15‰ | 5 | 25.0-47.2% |
| PRJNA954971 | 18 °C | 3 | 51.6-59.1% |
| | 30 °C | 3 | 61.4-63.9% |
| PRJEB41447 | field | 5 | 62.4-80.9% |
| | 32 °C | 4 | 57.5-71.4% |

- One 33 °C library had 4.90 million mapped fragments, below the 5 million minimum, and was dropped before testing.
- PRJEB48959 maps poorly. About half the reads in a sample of one control library were mitochondrial.
- PRJNA954971 passed its [species check](species_check.md).
- No mussel was sequenced twice in any of the three studies (`genotype_*.txt`). The closest two libraries differ by 0.22 in allele frequency, against 0.04-0.10 for one animal sequenced twice.

## What was settled, and what was not

| Question in the plan | Answer |
|---|---|
| PRJEB48959: individuals or pools? | Individuals; at least one from each of four tanks per treatment |
| PRJEB41447: 1 h or 2 h? | 2 h, from the ArrayExpress protocol |
| PRJEB48959: time from last warm spell to sampling | Not reported |
| PRJNA954971: duration, air or water, pooling | Not in the archive, and no paper could be tied to the accession |

## Limits

- **Heat differs in kind.** Repeated warm air, an undescribed 30 °C exposure and hours at 35 °C are not the same dose. The PRJEB48959 control is 25 °C cooler than its treatment.
- **PRJNA954971 is thinly documented** and has three libraries per group. Its heated libraries map better than its controls, and small ancestry differences between groups cannot be excluded.
- **A family call means some member rises in each study**, not that the same gene does.
- Tanks are not published for PRJEB48959, and PRJNA407831 has no time-matched control.
- These are expression changes, not evidence of heat tolerance.

## Reproduce

`run_heat_shock_30c_salmon.sh` per study, `run_heat_shock_30c_deseq2.sh ROOT`, `prepare_heat_shock_30c_evidence.py --root ROOT`, `aree harmonize`, then `compare_heat_shock_families.py --summed-root ROOT` and `compare_heat_shock_secondary.py --root ROOT` (all in `scripts/`).

PRJEB48959 is described in [Barrett et al. 2022](https://doi.org/10.3390/genes13010155). Article details for both papers are from PubMed.
