#!/usr/bin/env bash
# Fit the PRJNA1050756 arms outside the primary contrast from scripts/run_prjna1050756_other_arms.sh output.
# usage: run_prjna1050756_other_arms_deseq2.sh ANALYSIS_ROOT [REFERENCE_DIR]
# Fits (each ~ source + condition when both sources are in it):
#   T2_both/  25 v 20 C after 34 days (12 v 11 libraries); T2_NS/ and T2_PE/ one source each.
#   T2_both_without_S49/ and T2_NS_without_S49/ (the record's fits): NS20T2_S49 fails the outlier rule and its
#   expressed SNPs set it apart from every other library (twice the fixed non-reference sites, see
#   run_prjna1050756_other_arms_ancestry.sh), so it is left out (12 v 10).
#   T1_30_both/  30 v 20 C on the day of reaching target (11 v 12); T1_30_NS/ and T1_30_PE/ one source each.
# The 20 C T1 libraries here were quantified again with Salmon 2.3.4; the primary T1 25 v 20 C fit used 2.8.0.
set -euo pipefail
ANALYSIS_ROOT="${1:?usage: run_prjna1050756_other_arms_deseq2.sh ANALYSIS_ROOT [REFERENCE_DIR]}"
REFERENCE_DIR="${2:-data/reference/GCF_963676685.1}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
RESULTS="$ANALYSIS_ROOT/deseq2_other_arms"
mkdir -p "$RESULTS"

# condition becomes T20, T25 or T30; source, time and the other columns stay.
awk -F, -v OFS=, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; print; next} {$c["condition"]="T" $c["temperature_c"]; print}' \
  <(tr -d '\r' < "$ANALYSIS_ROOT/deseq2_samplesheet_all.csv") > "$RESULTS/design_all.csv"
pick() { # NAME AWK_CONDITION
  awk -F, "NR==1{for(i=1;i<=NF;i++)c[\$i]=i; print; next} $2" "$RESULTS/design_all.csv" > "$RESULTS/design_$1.csv"
}
pick T2_both '$c["time"]=="T2"'
pick T1_30_both '$c["time"]=="T1" && $c["condition"]!="T25"'
for source in NS PE; do
  pick "T2_$source" '$c["time"]=="T2" && $c["source"]=="'"$source"'"'
  pick "T1_30_$source" '$c["time"]=="T1" && $c["condition"]!="T25" && $c["source"]=="'"$source"'"'
done
grep -v '^NS20T2_S49,' "$RESULTS/design_T2_both.csv" > "$RESULTS/design_T2_both_without_S49.csv"
grep -v '^NS20T2_S49,' "$RESULTS/design_T2_NS.csv" > "$RESULTS/design_T2_NS_without_S49.csv"
# Salmon QC for every library these fits use (T1 25 C has no output here and is skipped).
cp "$RESULTS/design_T2_both.csv" "$RESULTS/design_qc.csv"
tail -n +2 "$RESULTS/design_T1_30_both.csv" >> "$RESULTS/design_qc.csv"
python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$ANALYSIS_ROOT/salmon" --design-sheet "$RESULTS/design_qc.csv" \
  --output "$RESULTS/salmon_qc_other_arms.tsv"

fit() { # NAME TEST [extra options]
  local name="$1" test="$2"; shift 2
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$ANALYSIS_ROOT/salmon" "$RESULTS/design_$name.csv" "$REFERENCE_DIR/tx2gene.tsv" \
    "$RESULTS/$name" --reference=T20 --test="$test" --replicates=0 --min-samples=5 \
    "--ma-title=M. edulis gill $name: ${test#T} v 20 C" "$@"
}
fit T2_both T25 --covariate=source
fit T2_NS T25
fit T2_PE T25
fit T2_both_without_S49 T25 --covariate=source
fit T2_NS_without_S49 T25
fit T1_30_both T30 --covariate=source
fit T1_30_NS T30
fit T1_30_PE T30
for name in T2_both:T25 T2_both_without_S49:T25 T1_30_both:T30; do
  Rscript "$SCRIPT_DIR/check_prjna1050756_arm_sensitivity.R" "$RESULTS" "${name%%:*}" "${name#*:}" |
    tee "$RESULTS/sensitivity_${name%%:*}.txt"
done
