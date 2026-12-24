#!/usr/bin/env bash
# Fit the PRJNA1369971 contrasts from finished Salmon output.
# usage: run_prjna1369971_deseq2.sh ANALYSIS_ROOT [REFERENCE_DIR]
# Fits (condition T15/T20/T25; block = source x time point, four levels):
#   primary/            25 v 15 C, ~ block + condition, 20 v 20 libraries
#   T1/ and T2/         25 v 15 C at one time point, ~ source + condition, 10 v 10
#   AUS_T1/ ... INN_T2/ 25 v 15 C in one source x time point, 5 v 5
#   without_hybrids/    primary without the three Austevoll libraries the expressed-SNP check sets apart
#                       (AUS_15_T2_A3_103, AUS_25_T1_E5_81, AUS_25_T2_C3_127)
#   arm20_25_v_20/      25 v 20 C, ~ block + condition, 20 v 21 (the contrast of MEDU_HEAT_RNASEQ_PRJNA1050756)
#   arm20_T1/           25 v 20 C at T1 only, ~ source + condition, 10 v 11 (for scripts/compare_medu_heat_records.py)
# Run scripts/run_prjna1369971_salmon.sh first.
set -euo pipefail
ANALYSIS_ROOT="${1:?usage: run_prjna1369971_deseq2.sh ANALYSIS_ROOT [REFERENCE_DIR]}"
REFERENCE_DIR="${2:-data/reference/GCF_963676685.1}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
RESULTS="$ANALYSIS_ROOT/deseq2"
mkdir -p "$RESULTS"

# condition becomes T15/T20/T25 and a block column joins source and time point.
awk -F, -v OFS=, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; print $0,"block"; next}
  {$c["condition"]="T" $c["temperature_c"]; print $0,$c["source"] "_" $c["time"]}' \
  <(tr -d '\r' < "$ANALYSIS_ROOT/deseq2_samplesheet_all.csv") > "$RESULTS/design_all.csv"
pick() { # NAME AWK_CONDITION
  awk -F, -v OFS=, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; print; next} '"$2" "$RESULTS/design_all.csv" > "$RESULTS/design_$1.csv"
}
pick primary '$c["condition"]!="T20"'
pick T1 '$c["condition"]!="T20" && $c["time"]=="T1"'
pick T2 '$c["condition"]!="T20" && $c["time"]=="T2"'
for block in AUS_T1 AUS_T2 INN_T1 INN_T2; do pick "$block" '$c["condition"]!="T20" && $c["block"]=="'"$block"'"'; done
grep -vE '^(AUS15T2_A3_103|AUS25T1_E5_81|AUS25T2_C3_127),' "$RESULTS/design_primary.csv" > "$RESULTS/design_without_hybrids.csv"
pick arm20_25_v_20 '$c["condition"]!="T15"'
pick arm20_T1 '$c["condition"]!="T15" && $c["time"]=="T1"'

python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$ANALYSIS_ROOT/salmon" --design-sheet "$RESULTS/design_all.csv" \
  --output "$RESULTS/salmon_qc.tsv"
fit() { # NAME REFERENCE REPLICATES [extra options]
  local name="$1" reference="$2" replicates="$3"; shift 3
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$ANALYSIS_ROOT/salmon" "$RESULTS/design_$name.csv" \
    "$REFERENCE_DIR/tx2gene.tsv" "$RESULTS/$name" --reference="$reference" --test=T25 --replicates="$replicates" \
    --min-samples=5 "--ma-title=Norwegian Mytilus gill $name: 25 v ${reference#T} C" "$@"
}
fit primary T15 20 --covariate=block
fit T1 T15 10 --covariate=source
fit T2 T15 10 --covariate=source
for block in AUS_T1 AUS_T2 INN_T1 INN_T2; do fit "$block" T15 5; done
fit without_hybrids T15 0 --covariate=block
fit arm20_25_v_20 T20 0 --covariate=block
fit arm20_T1 T20 0 --covariate=source
Rscript "$SCRIPT_DIR/check_prjna1369971_sensitivity.R" "$RESULTS" | tee "$RESULTS/sensitivity.txt"
