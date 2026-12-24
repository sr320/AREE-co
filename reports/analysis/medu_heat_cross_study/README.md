# Blue mussel gill heat response: Atlantic Canada (PRJNA1050756) against Norway (PRJNA1369971)

`scripts/compare_medu_heat_records.py`. Both studies come from the same laboratory and were quantified on the same *M. edulis* reference (GCF_963676685.1), so genes pair by GeneID without orthology. The mussels, sites, years and tanks differ. The Atlantic contrast is 25 v 20 °C on the day the tanks reached 25 °C (T1, ~ source + condition, 12 v 12). Effect sizes are not pooled.

| Norwegian fit | Mussels | Shared genes | Spearman | Significant: Atlantic / Norway / both | Same direction |
|---|---|---:|---:|---|---:|
| 25 v 20 °C at T1 (about 3 days at 25 °C), matched | 10 v 11 | 24,733 | 0.31 | 2,370 / 2,081 / 740 | 734 (99.2%) |
| 25 v 20 °C, both time points | 20 v 21 | 25,511 | 0.34 | 2,388 / 4,423 / 1,229 | 1,218 (99.1%) |
| 25 v 15 °C, both time points (the record's contrast) | 20 v 20 | 25,484 | 0.36 | 2,387 / 6,186 / 1,466 | 1,460 (99.6%) |
| 25 v 15 °C at T2 (about 34 days at 25 °C) | 10 v 10 | 24,556 | 0.30 | 2,370 / 3,727 / 956 | 950 (99.4%) |

- **Overlap:** in the matched contrast, 740 genes are significant in both, against about 200 expected if the two lists were independent.
- **Library as the unit:** with Norwegian temperature labels permuted within source (2,000 relabelings), none correlates with the Atlantic fold changes as strongly as the true labels (0.31). Relabelings that keep most true labels still carry the signal (up to 0.29 when 9 of 10 are kept). The 1,587 balanced relabelings (4-6 of 10 kept) average 0.01, with a maximum of 0.21.
- **Shared response, up in both:** endoplasmic reticulum chaperones and folding enzymes (BiP, calreticulin, PDI-A3, PDI-A6, MANF), alpha-crystallin A chain-like, ATF3-like, BIRC7-like, MyD88-like and zinc transporter ZIP12-like.
- **Shared response, down in both:** complement C1q-like and C1q/TNF-related genes, heavy metal-binding protein HIP-like, fibrinogen C domain-containing and microfibril-associated glycoprotein 4-like.
- **Six genes disagree** (of 740), including cis-aconitate decarboxylase-like and toll-like receptor 4.
- **Duration:** the response after about 34 days at 25 °C (T2) agrees with the Atlantic day-of-arrival response as well as the 3-day response does, so the shared genes do not fade with longer exposure.
- **Limits:** a common laboratory protocol, the same reference and annotation, and shared analysis choices can all raise agreement, so this is replication across populations and experiments, not across laboratories. The Norwegian 20 °C group had been at 20 °C for about 6 days at T1; the Atlantic 20 °C group had been held at 20 °C for two weeks.

Files: `cross_study_comparison.tsv` (one row per Norwegian fit, with the permutation summary on the matched row) and `repeated_genes.tsv` (the 740 genes significant in both matched contrasts, with annotation and both fold changes).
