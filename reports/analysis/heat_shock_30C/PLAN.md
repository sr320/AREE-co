# Plan: do oysters and mussels share the classic heat-shock response?

Status: **approved 2026-12-28, before any reads from the three new studies were downloaded.** Later changes are listed under "Deviations".

## Question

Do the classic heat-shock genes rise in both Pacific oyster (*Crassostrea gigas*) and mussel (*Mytilus*) gill when the heat is severe: about 35 °C for oyster and 30 °C for mussel?

[The earlier comparison](../cross_species_heat/README.md) could not answer this. Its main mussel contrasts were mild (25 °C), and only one mussel study reached 30 °C.

## What we already know

This plan is not blind.

- **Oyster, 35 °C:** three of the four families below rise strongly in both BioProjects. HSP90 does not reach p < 0.05 at 2 h (p = 0.15).
- **Mussel, 30 °C, PRJNA1050756:** all four families rise.
- **PRJEB48959:** its paper reports more HSP68, HSP70B2 and small HSP transcripts at 30 and 33 °C. That is part of why it was chosen, so a rise there is expected.
- **PRJEB41447:** its paper reports no classic heat-shock response at 32 °C.
- **PRJNA954971:** its heat-shock genes have not been looked at. The search summary of a matching preprint mentions protein processing in the endoplasmic reticulum.

The new evidence is therefore whether the *same families*, processed one way, pass in independent mussel studies, and how that compares with another stress. PRJNA954971 is the least predictable test.

## Studies

| BioProject | Species | Contrast | Libraries | Role |
|---|---|---|---|---|
| PRJEB48959 | *M. edulis*, Greenland | 30 v 5 °C air, 1.5 h every 12 h for 6 days, 23‰ | 5 v 5 | **Primary, new** |
| PRJNA954971 | *M. galloprovincialis*, Zhoushan | 30 v 18 °C, reported as 24 h | 3 v 3 | **Primary, new** |
| PRJEB41447 | *M. edulis*, Greenland, subtidal | 32 °C air for 1-2 h v unheated | 4 v 5 | **Counterexample, new; always reported** |
| PRJEB48959 | as above | 33 v 5 °C | 5 v 5 | Sensitivity: replaces 30 °C, never added to it |
| PRJEB48959 | as above | 15‰ v 23‰ salinity, both at 5 °C | 5 v 5 | Specificity |
| PRJNA1050756 | *M. edulis*, Atlantic Canada | 30 v 20 °C | 11 v 12 | Supporting only: result already seen |
| PRJNA407831 | Oyster | 35 °C for 6 h and 24 h v 0 h | 12 and 12 v 11 pools | Oyster evidence, already harmonized |
| PRJNA516762 | Oyster | 35 °C for 2 h v 12 °C | 3 v 3 pools | Oyster evidence, already harmonized |

Not used: PRJNA770496 (one library per temperature), PRJNA1377038 (26 °C), PRJNA955399 and PRJNA1510489 (heat hardening in *M. coruscus*; no reference genome set up here), the PRJNA954971 mantle libraries, and the remaining arms of PRJEB48959 and PRJEB41447.

## Gene families

Fixed now, from orthogroups (OrthoFinder v9) and annotation, not from fold changes.

| Family | Orthogroups | Oyster | *M. edulis* | *M. galloprovincialis* |
|---|---|---:|---:|---:|
| Inducible HSP70 | OG0000360, only genes annotated HSP68, HSP70 B2 or HSP70 A1 | 7 | 5 | 7 |
| BAG3 | OG0001015 | 4 | 4 | 4 |
| Small HSP | OG0001513, OG0001523, OG0001764 | 10 | 5 | 5 |
| HSP90, cytosolic | OG0001872 | 2 | 2 | 2 |

- BiP, mitochondrial stress-70 and the constitutive HSC70 genes are left out of the HSP70 family. Mixing them in is what made the earlier HSP70 call hard to interpret. They are reported separately.
- Genes annotated only "heat shock 70 kDa protein-like" are ambiguous. They are left out and added back in a sensitivity check.
- Some members, including all four *M. galloprovincialis* BAG3 genes, are "uncharacterized" and belong by orthology alone.
- HSPA12 genes are reported but not tested. The family is greatly expanded in mussels and is not a classic heat-shock family.

## Primary test

For each family, using one-sided p-values for a rise:

1. **Within a study:** combine member genes with Simes' method.
2. **Oyster:** both 35 °C BioProjects must support the rise (larger p-value). The 6 h and 24 h contrasts are first combined with shared-control rho 0.5.
3. **Mussel:** both new studies must support it (larger p-value). PRJNA1050756 is not used here.
4. **Both species:** take the larger p-value, then apply Holm's correction across the four families.

| Call | Rule |
|---|---|
| Shared rise | Holm-adjusted p < 0.05 |
| Unresolved | Anything else, including a family with no testable member in a study |

**A shared classic heat-shock response is claimed only if inducible HSP70 and at least one other family are called.** HSP90 is unlikely to pass because of the 2 h oyster result. It stays in so that families are not picked by outcome.

"Unresolved" is not evidence of a species difference. With 3 v 3 libraries, PRJNA954971 can only be expected to detect large changes.

## Secondary analyses

1. **Counterexample.** Run the same family test on PRJEB41447. If its families do not rise, the claim becomes "shared under some heat exposures", whatever the primary result.
2. **Is it specific to heat?** Compare each family's rise under heat with its rise at low salinity in PRJEB48959. Oyster inducible HSP70 and BAG3 already rise at low salinity (PRJNA756710, where all oysters were also injected with *Vibrio*), so **no result here will be called heat-specific**. The question is only whether heat has the larger effect.
3. **Overall similarity.** Spearman correlation of each new mussel contrast with pooled oyster 35 °C effects over one-to-one orthologs. PRJEB48959 gets a label-permutation p-value (all 252 relabelings). PRJNA954971 has only 20, too few for a test.
4. **ER chaperones and cilia.** Report the gene-group medians from the earlier exploratory section, labelled exploratory.

## Sensitivity checks

1. PRJEB48959 at 33 °C instead of 30 °C.
2. Add the ambiguous HSP70 genes.
3. Sum counts over each family before testing, because reads from near-identical copies are hard to assign.
4. Shared-control rho of 0 and 0.8.

A call is **robust** if it holds in all four.

## Processing and quality rules

- Same pipeline as the existing mussel records: Salmon with genome decoys, tximport, DESeq2. *M. edulis* uses GCF_963676685.1 and *M. galloprovincialis* GCF_965363235.1. Both indexes are on ST5.
- Drop a library only for failed file checks or fewer than 5 million mapped fragments, decided before testing. Report mapping rate by group.
- **Check species first** from the reads, because *Mytilus* species hybridize and *M. coruscus* is also farmed near Zhoushan. If PRJNA954971 is not mainly *M. galloprovincialis*, stop and report before testing.
- 35 libraries, about 260 Gb of sequence, one at a time, deleting reads after each. ST5 has 891 GB free.

## To confirm before testing

| Unknown | Why it matters | Where to look |
|---|---|---|
| PRJEB48959: time from last warm spell to sampling | Heat-shock transcripts can fade within hours | Nielsen et al. 2021 methods, or the authors |
| PRJEB48959: individuals or pools of 10 | The archive and the paper disagree; it changes what a replicate is | The authors |
| PRJNA954971: air or water, duration, pooling | Only a search summary was readable; the paper's site blocked access | The published paper |
| PRJEB41447: 1 h or 2 h | Sources disagree | Clark et al. 2021 |

If these stay unknown, run the analysis and list them as limits.

## Limits to state with any result

- Heat differs in kind: repeated warm air in PRJEB48959, and hours at 35 °C in oyster. A match shows a shared response to severe heat, not to the same dose.
- The PRJEB48959 control is 25 °C cooler than its treatment, so it measures a large temperature step.
- Tank labels are not published for PRJEB48959.
- PRJNA407831 has no time-matched control.
- The unheated PRJEB41447 mussels were sampled in the field and the heated ones in the laboratory.
- Results are expression changes, not evidence of heat tolerance.

## Reading the outcome

| Result | Conclusion |
|---|---|
| Inducible HSP70 and another family called; PRJEB41447 also rises | A shared classic heat-shock response under severe heat |
| Same, but PRJEB41447 does not rise | Shared under some exposures; dose or timing matters |
| Only one family called | Report that family; no claim about the whole response |
| None called | Not established. Say which study failed and whether it had power |

## Outputs

- Registry entries, harmonized records and run scripts for the three new BioProjects.
- `scripts/compare_heat_shock_families.py`, with simulated-data tests written before the real run.
- In this folder: `README.md`, `family_tests.tsv`, `gene_effects.tsv` and `sensitivity.tsv`.
- No change to `config/synthesis_strata.yaml`; mussel records stay unpooled.

## Decisions (approved as proposed)

1. **Main PRJEB48959 contrast: 30 °C (proposed) or 33 °C.** 30 °C matches the other mussel studies.
2. **PRJEB41447: always reported beside the result (proposed), or a third required study.** Requiring it would probably rule out any call, given its published result.
3. **Mussel evidence: both new studies (proposed) or two of three including PRJNA1050756.** The second is easier to pass but counts a result already seen.

## Deviations

1. **Family sizes corrected before any library was quantified.** The rule (whole orthogroups) is unchanged. The first table counted only oyster and *M. edulis* genes with a heat-shock name, giving 6/5, 1/1, 7/4 and 1/1. The full lists are in `family_genes.tsv`. The same three oyster families still rise at 35 °C in both BioProjects, and the HSP90 p-value at 2 h changes from 0.07 to 0.15.
2. **Summed counts apply to mussel only** (sensitivity check 3). The oyster counts are no longer on disk, so the oyster side keeps its gene-level test.
3. **One library dropped under the quality rule, before any test.** `heat33_C4` (ERR7422738) has 4,895,026 mapped fragments, below 5 million. It is used only in the 33 °C sensitivity check, which becomes 4 v 5. Every library in the primary contrasts, the counterexample and the salinity contrast passes.
4. **Known-species libraries added to the species check.** Small read samples of three *M. galloprovincialis* libraries from Vigo (PRJNA466718; one download failed) and one PRJEB48959 control give the scale for judging PRJNA954971. See `species_check.md`.
5. **Two open questions were settled before testing.** The ArrayExpress protocols say PRJEB48959 sequenced individual mussels and PRJEB41447 used 2 h. The other unknowns remain and are listed as limits.
6. **`config/synthesis_strata.yaml` did change.** Validation requires every harmonized record to be listed there, so the five new records were added as unpooled. No stratum changed.
7. **Added outputs:** `similarity.tsv`, `gene_groups.tsv` and `family_counts.tsv`. The counts per library were not planned; they were added after the main result to check whether one animal drove a call.
