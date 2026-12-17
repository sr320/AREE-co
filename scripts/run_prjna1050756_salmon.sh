#!/usr/bin/env bash
# Quantify the 58 PRJNA1050756 Mytilus edulis gill libraries against the GCF_963676685.1 RefSeq gentrome
# with genome decoys, one library at a time in manifest order (T1 20 and 25 C first).
#
# Archives download in the background. Each FASTQ pair is made from its verified .sra, quantified and
# deleted; the .sra stays. Rerunning skips finished libraries. An optional fourth argument stops after
# that many libraries (24 = the primary contrast).
set -euo pipefail

if [[ $# -lt 1 || $# -gt 4 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR] [LIBRARIES]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCF_963676685.1"}
LIBRARIES=${4:-58}
PREPARE=(python "$SCRIPT_DIR/prepare_prjna1050756_fastqs.py" --analysis-root "$ANALYSIS_ROOT")
QUANT_DIR="$ANALYSIS_ROOT/salmon"
SALMON_INDEX="$REFERENCE_DIR/salmon_index_decoy"

for executable in salmon python fastq-dump fastp curl; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
[[ -s "$SALMON_INDEX/versionInfo.json" || -s "$SALMON_INDEX/info.json" ]] || { echo "missing index: $SALMON_INDEX" >&2; exit 1; }

mkdir -p "$QUANT_DIR"
"${PREPARE[@]}" --samplesheets
"${PREPARE[@]}" --list > "$ANALYSIS_ROOT/run_order.tsv"
"${PREPARE[@]}" --fetch > "$ANALYSIS_ROOT/fetch.log" 2>&1 &
FETCH_PID=$!
trap 'kill "$FETCH_PID" 2>/dev/null || true' EXIT

finished() {
  [[ -s "$1/quant.sf" && -s "$1/aux_info/meta_info.json" ]] &&
    python -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$1/aux_info/meta_info.json"
}

while IFS=$'\t' read -r run sample <&3; do
  if finished "$QUANT_DIR/$sample"; then
    echo "verified existing Salmon result: $sample"
    continue
  fi
  until [[ -s "$ANALYSIS_ROOT/sra/$run.sra" ]]; do
    if ! kill -0 "$FETCH_PID" 2>/dev/null && [[ ! -s "$ANALYSIS_ROOT/sra/$run.sra" ]]; then
      echo "download stopped before $run was complete; see $ANALYSIS_ROOT/fetch.log" >&2
      exit 1
    fi
    sleep 15
  done
  "${PREPARE[@]}" --convert "$run" --threads "$THREADS" 2> "$ANALYSIS_ROOT/convert.log"
  salmon quant --index "$SALMON_INDEX" --libType A --mates1 "$ANALYSIS_ROOT/fastq/${run}_1.fastq.gz" \
    --mates2 "$ANALYSIS_ROOT/fastq/${run}_2.fastq.gz" --threads "$THREADS" --seqBias --gcBias \
    --output "$QUANT_DIR/$sample" 2> "$ANALYSIS_ROOT/salmon_$sample.log"
  finished "$QUANT_DIR/$sample" || { echo "Salmon did not finish: $sample" >&2; exit 1; }
  rm -f "$ANALYSIS_ROOT/fastq/${run}_1.fastq.gz" "$ANALYSIS_ROOT/fastq/${run}_2.fastq.gz"
  echo "$(date '+%F %T') quantified $sample"
done 3< <(head -n "$LIBRARIES" "$ANALYSIS_ROOT/run_order.tsv")
echo "ALL DONE"
