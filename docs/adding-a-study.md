# Adding a Study

1. Create `registry/studies/STUDY_ID.yaml` from `registry/study_template.yaml`.
2. Use controlled vocabulary terms for `phenotype` and `stressor_class`.
3. Preserve original treatment and control labels.
4. Record raw and processed data availability separately.
5. Add caveats instead of hiding missing metadata.
6. If an earlier exposure is part of the design, add a `priming` block (see [Priming designs](#priming-designs)).
7. Validate the file:

```bash
aree validate-study registry/studies/STUDY_ID.yaml
```

8. Add it to the registry:

```bash
aree register-study registry/studies/STUDY_ID.yaml
```

## Priming Designs

Some studies ask how an earlier exposure changes the response to a later one: heat hardening, immune priming with a pathogen, a first stressor followed by a different one, parental exposure, or field thermal history before a common challenge. Record that structure in the optional `priming` block so these studies can be found and compared as a group. Terms come from `registry/controlled_vocabularies/priming.yaml`; both stressor fields use `stressors.yaml`.

| Field | Meaning |
|---|---|
| `design` | `hardening`, `repeated_exposure`, `cross_stress`, `intergenerational`, `transgenerational`, `acclimatization_history` or `fluctuating_exposure` |
| `priming_stressor` | Stressor class of the prime |
| `priming_exposure` | Dose, duration and life stage of the prime |
| `challenge_stressor` | Stressor class of the later challenge, or `null` when no challenge was applied or sampled |
| `interval` | Time or generations between prime and challenge (or sampling) |
| `sampling` | When tissue was taken relative to the prime and the challenge |
| `contrast` | What the record's primary contrast compares: `primed_vs_unprimed_after_challenge`, `primed_vs_unprimed_without_challenge`, `repeat_vs_first_exposure` or `prime_vs_control` |
| `reported_effect` | The source's reported effect of the prime: `protective`, `detrimental`, `tolerance_dampened`, `no_detectable_effect` or `not_assessed` |
| `notes` | Anything the terms cannot carry |

`stressor_class` stays the stressor of the record's primary contrast; for a hardening study with a heat challenge both are `temperature`. Validation rejects a `cross_stress` design whose two stressors match, and a `primed_vs_unprimed_after_challenge` contrast with no challenge stressor. The registry CSV carries `priming_design`, and database exports carry the block as `priming_design` and `priming_json`.

A record may hold one contrast from a larger priming experiment. When several contrasts of one experiment are registered (for example, the response to the first exposure and the response to the repeat), give each its own record and note the shared samples in `limitations`, as for any shared control.

## Raw Reanalysis Versus Processed Harmonization

Set `sample_size` to the count included in the final primary analysis, after sample exclusions or technical-replicate collapse. Use `biological_replication` to identify the counted unit (individual animals, pools or libraries), counts per group, exclusions, and the independent experimental units. For example, PRJEB18614 uses 24 pools after excluding two of 26 libraries; PRJNA735889 uses 50 animals after excluding the resequenced 13Ebis library. A pooled-library count is not an individual-animal or independent-tank count.

After changing the primary analysis or its registry count, rerun harmonization with the matching mapping release before scoring. The committed-evidence consistency tests compare every row's count with both YAML and CSV metadata, and scoring rejects conflicting counts within a study rather than choosing one silently.

Use raw-data reanalysis when public FASTQ, spectra, or feature-level raw files are available and licensing permits reuse. Use processed-results harmonization when only publication supplements or repository-derived result tables are available.

Studies from one BioProject usually share animals, controls or pools, so give them the same `dependence_group=NAME` quality flag; otherwise they count as independent replication. `tests/test_dependence_groups.py` fails when harmonized studies in one BioProject are in different groups, unless `config/bioproject_dependence_exceptions.yaml` names them and states why their samples are disjoint.

Each evidence row's `analysis_method` names the tool versions that produced it. The Nextflow workflow fills it in from the versions that ran. A per-study `prepare_*_evidence.py` script types it by hand, so the export checks it: `run_salmon_tximport_deseq2.R` writes `tool_versions.tsv` (Salmon, tximport, DESeq2, R) and `sessionInfo.txt` beside the DESeq2 results, and the export stops if the string names a different Salmon, tximport, DESeq2 or limma version. Runs made before `tool_versions.tsv` existed have only `sessionInfo.txt`, so their Salmon version is not checked.

The mapping and annotation tables record the assembly and annotation release of the reference the reads were quantified against. There is no default: `aree export-deseq2-evidence`, `export_deseq2_evidence(...)` and the Nextflow workflows all require `reference_release` to be named, so a run on one species cannot be labelled with another species' release. The RNA-seq workflow fills it in from `config/references.yaml` only when `--reference_accession` supplies both the tx2gene map and the GFF.

Write real-study evidence outside the synthetic demo directory:

```bash
aree harmonize --study STUDY_ID --input data/processed/STUDY_ID_rnaseq.tsv --mapping data/mappings/MAPPING_RELEASE.tsv --output data/harmonized
```

`--output` is required for any study whose `data_availability.status` is not `simulated_*`, so real evidence cannot land in the demo table by accident. Given a directory, `harmonize` writes one `STUDY_ID.tsv` per study (rerunning a study replaces only its own file), which keeps every committed file well under GitHub's 50 MB warning and 100 MB limit. Point the downstream commands at the same directory; they concatenate every `*.tsv` in it (a single TSV also works). Without `--evidence` they read the demo data:

```bash
aree meta-analyze --evidence data/harmonized --output results/meta_analysis.tsv
aree score-candidates --evidence data/harmonized --output results/candidate_scores.tsv
aree build-evidence-cards --evidence data/harmonized --scores results/candidate_scores.tsv --output-dir results/evidence_cards
```

Before using these commands on real evidence, review contrast comparability and shared samples. The meta-analysis engine groups by feature, scale, phenotype and stressor; contrasts that share controls are pooled only when a shared-control correlation is supplied (`--shared-control-rho`). The public real-study site therefore presents study-level results without a global score, and pools effects only within the comparability-reviewed strata listed in `config/synthesis_strata.yaml`.

Scoring recomputes heterogeneity from the evidence it scores, so `meta_analysis.tsv` is for inspection only and a filtered or stale copy cannot change the ranking. Effects are pooled and summarized only within one `effect_size_type`; candidates remain one row per feature so cross-context and multi-omics convergence still count. Use `--phenotype`/`--stressor` on `score-candidates` for a context-specific ranking.

Rerunning `aree harmonize` on unchanged inputs leaves the evidence table byte-identical (`date_generated` is kept); it only changes when the records do.
