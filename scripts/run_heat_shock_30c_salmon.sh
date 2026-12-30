#!/usr/bin/env bash
# Quantify one BioProject of the 30 C heat-shock comparison with Salmon (genome decoys), one library at a time.
# The next archives download in the background. Each library's reads are deleted once it is quantified, except the
# first 500,000 pairs, which are kept in subsample/ for the species check. Rerunning skips finished libraries.
# usage: run_heat_shock_30c_salmon.sh PROJECT ANALYSIS_ROOT REFERENCE_DIR [THREADS]
set -euo pipefail
[[ $# -ge 3 && $# -le 4 ]] || { sed -n 5p "$0" >&2; exit 2; }
PROJECT=$1 ROOT=$2 REFERENCE_DIR=$3 THREADS=${4:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PREPARE=(python "$SCRIPT_DIR/prepare_heat_shock_30c_fastqs.py" "$PROJECT" --analysis-root "$ROOT")
INDEX="$REFERENCE_DIR/salmon_index_decoy"
for executable in salmon python fastq-dump fastp curl; do
  command -v "$executable" >/dev/null || { echo "missing required executable: $executable" >&2; exit 1; }
done
[[ -s "$INDEX/versionInfo.json" || -s "$INDEX/info.json" ]] || { echo "missing Salmon index: $INDEX" >&2; exit 1; }
mkdir -p "$ROOT/subsample"
"${PREPARE[@]}" --samplesheet
"${PREPARE[@]}" --list > "$ROOT/run_order.tsv"
"${PREPARE[@]}" --fetch > "$ROOT/fetch.log" 2>&1 &
FETCH_PID=$!
trap 'kill "$FETCH_PID" 2>/dev/null || true' EXIT

finished() {
  [[ -s "$1/quant.sf" && -s "$1/aux_info/meta_info.json" ]] &&
    python -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$1/aux_info/meta_info.json"
}

while IFS=$'\t' read -r run sample <&3; do
  if finished "$ROOT/salmon/$sample"; then echo "verified existing Salmon result: $sample"; continue; fi
  until [[ -s "$ROOT/sra/$run.sra" || -s "$ROOT/fastq/${run}_2.fastq.gz" ]]; do
    if ! kill -0 "$FETCH_PID" 2>/dev/null && [[ ! -s "$ROOT/sra/$run.sra" ]]; then
      echo "download stopped before $run was complete; see $ROOT/fetch.log" >&2; exit 1
    fi
    sleep 5
  done
  "${PREPARE[@]}" --convert "$run" --threads "$THREADS" 2> "$ROOT/convert.log"
  for mate in 1 2; do
    # head closes the pipe early, so gzip's SIGPIPE is expected here.
    { gzip -dc "$ROOT/fastq/${run}_$mate.fastq.gz" 2>/dev/null || true; } | head -n 2000000 | gzip -1 > "$ROOT/subsample/${sample}_$mate.fq.gz"
  done
  salmon quant --index "$INDEX" --libType A --mates1 "$ROOT/fastq/${run}_1.fastq.gz" \
    --mates2 "$ROOT/fastq/${run}_2.fastq.gz" --threads "$THREADS" --seqBias --gcBias \
    --output "$ROOT/salmon/$sample" 2> "$ROOT/salmon_$sample.log"
  finished "$ROOT/salmon/$sample" || { echo "Salmon did not finish: $sample" >&2; exit 1; }
  rm -f "$ROOT/fastq/${run}_1.fastq.gz" "$ROOT/fastq/${run}_2.fastq.gz"
  echo "$(date '+%F %T') quantified $sample"
done 3< "$ROOT/run_order.tsv"
echo "$(date '+%F %T') finished $PROJECT"
