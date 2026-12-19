# WGBS / Methylation Differential Pipeline

Nextflow DSL2 workflow fitting empirical-Bayes M-value linear models (`limma`) on Bismark CpG coverage (`_M`/`_U` counts or beta matrices) and exporting AREE-validated methylation evidence (`hypermethylated` / `hypomethylated`).

## Coverage filtering

With `_M`/`_U` counts, a sample whose total coverage at a site is below `--min_coverage` (default 5) is treated as missing at that site rather than given a pseudocount-only value. A site is tested when at least `--min_samples` samples (default 3) are covered overall and at least `--min_per_group` (default 2) in each condition. The result table reports the covered sample counts as `n_reference` and `n_test`.

## Quick Test

```bash
python3 workflows/methylation/tests/make_test_data.py --output /tmp/aree_meth_test
nextflow run workflows/methylation/main.nf -profile test \
  --study_id SYNTH_METH_TEST \
  --coverage_table /tmp/aree_meth_test/methylation_coverage.tsv \
  --design /tmp/aree_meth_test/design.csv \
  --test_level heat --reference_level control \
  --reference_release synthetic_test_release \
  --outdir /tmp/aree_meth_out
```
