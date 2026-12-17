#!/usr/bin/env bash
# Fit the PRJNA1050756 T1 contrast (25 v 20 C on the day of reaching target) from finished Salmon output.
# usage: run_prjna1050756_deseq2.sh ANALYSIS_ROOT [REFERENCE_DIR]
# Fits: T1_both/ (primary, ~ source + condition, 12 v 12 libraries); T1_NS/ and T1_PE/ (one source, 6 v 6,
# one mussel per tank); T1_NS_without_S24/ (NS25T1_S24 is just below the outlier rule in the NS fit only).
# T2 and 30 C libraries are not used here. Run scripts/run_prjna1050756_salmon.sh first.
set -euo pipefail
ANALYSIS_ROOT="${1:?usage: run_prjna1050756_deseq2.sh ANALYSIS_ROOT [REFERENCE_DIR]}"
REFERENCE_DIR="${2:-data/reference/GCF_963676685.1}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
RESULTS="$ANALYSIS_ROOT/deseq2"
mkdir -p "$RESULTS"

# The fits compare temperatures, so condition becomes T20 or T25 and source stays a column of its own.
awk -F, -v OFS=, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; print; next} {$c["condition"]="T" $c["temperature_c"]; print}' \
  <(tr -d '\r' < "$ANALYSIS_ROOT/deseq2_samplesheet.csv") > "$RESULTS/design_T1.csv"
for source in NS PE; do
  awk -F, -v s="$source" 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; print; next} $c["source"]==s' "$RESULTS/design_T1.csv" > "$RESULTS/design_T1_$source.csv"
done
grep -v '^NS25T1_S24,' "$RESULTS/design_T1_NS.csv" > "$RESULTS/design_T1_NS_without_S24.csv"

python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$ANALYSIS_ROOT/salmon" --design-sheet "$RESULTS/design_T1.csv" \
  --output "$RESULTS/salmon_qc_T1.tsv"
fit() { # NAME REPLICATES [extra options]
  local name="$1" replicates="$2"; shift 2
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$ANALYSIS_ROOT/salmon" "$RESULTS/design_$name.csv" "$REFERENCE_DIR/tx2gene.tsv" \
    "$RESULTS/$name" --reference=T20 --test=T25 --replicates="$replicates" --min-samples=6 "--ma-title=M. edulis gill $name: 25 v 20 C" "$@"
}
cp "$RESULTS/design_T1.csv" "$RESULTS/design_T1_both.csv"
fit T1_both 12 --covariate=source
fit T1_NS 6
fit T1_PE 6
fit T1_NS_without_S24 0
Rscript "$SCRIPT_DIR/check_prjna1050756_sensitivity.R" "$RESULTS" | tee "$RESULTS/sensitivity_T1.txt"
