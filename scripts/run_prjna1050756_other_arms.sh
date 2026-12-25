#!/usr/bin/env bash
# Quantify the PRJNA1050756 libraries outside the primary T1 25 v 20 C contrast: the 23 T2 libraries (20 and
# 25 C after 34 days), the 11 T1 30 C libraries, and the 12 T1 20 C libraries the 30 C arm is compared with
# (their earlier Salmon output was deleted). 46 libraries, about 180 GB of archives, so only one or two are on
# disk at a time: each archive is fetched and MD5-checked, converted, quantified with the Salmon that built the
# decoy index and the same options as the primary contrast, subsampled to 1M read pairs for the expressed-SNP ancestry check,
# and deleted with its FASTQs. The primary contrast used Salmon 2.8.0 against an earlier build of the same index;
# that build was replaced on 2026-12-18 by one from Salmon 2.3.4, which these libraries use (as PRJNA1369971 does).
# The next archive downloads while the current one is quantified.
#
# usage: run_prjna1050756_other_arms.sh ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]
# Needs salmon on PATH (conda env aree-rnaseq) plus python, fastq-dump, fastp and curl.
# Rerunning skips libraries whose Salmon output and subsample are finished.
set -euo pipefail

ANALYSIS_ROOT=${1:?usage: run_prjna1050756_other_arms.sh ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]}
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCF_963676685.1"}
PREPARE=(python "$SCRIPT_DIR/prepare_prjna1050756_fastqs.py" --analysis-root "$ANALYSIS_ROOT")
SALMON_INDEX="$REFERENCE_DIR/salmon_index_decoy"
SUBSAMPLE_PAIRS=1000000

for executable in salmon python fastq-dump fastp curl; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
INDEX_VERSION=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["salmon_version"])' "$SALMON_INDEX/versionInfo.json" 2>/dev/null ||
  grep -ho '"salmon_version": *"[^"]*"' "$SALMON_INDEX"/*.json | head -1 | sed 's/.*"\([^"]*\)"$/\1/')
salmon --version 2>&1 | grep -qF "salmon $INDEX_VERSION" || { echo "salmon on PATH is not the $INDEX_VERSION that built the index" >&2; exit 1; }
mkdir -p "$ANALYSIS_ROOT/salmon" "$ANALYSIS_ROOT/subsample"
"${PREPARE[@]}" --samplesheets
# T2 first, then T1 30 C, then T1 20 C; T1 25 C is not needed.
"${PREPARE[@]}" --list | awk -F'\t' '$2 ~ /T2_/' > "$ANALYSIS_ROOT/other_arms_order.tsv"
"${PREPARE[@]}" --list | awk -F'\t' '$2 ~ /30T1_/' >> "$ANALYSIS_ROOT/other_arms_order.tsv"
"${PREPARE[@]}" --list | awk -F'\t' '$2 ~ /20T1_/' >> "$ANALYSIS_ROOT/other_arms_order.tsv"
[[ $(wc -l < "$ANALYSIS_ROOT/other_arms_order.tsv") -eq 46 ]] || { echo "expected 46 libraries" >&2; exit 1; }

finished() {
  [[ -s "$1/quant.sf" && -s "$1/aux_info/meta_info.json" ]] &&
    python -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$1/aux_info/meta_info.json"
}
done_library() { finished "$ANALYSIS_ROOT/salmon/$1" && [[ -s "$ANALYSIS_ROOT/subsample/${1}_2.fq.gz" ]]; }

PENDING=()
while IFS= read -r line; do
  done_library "${line#*$'\t'}" || PENDING+=("$line")
done < "$ANALYSIS_ROOT/other_arms_order.tsv"
[[ ${#PENDING[@]} -gt 0 ]] || { echo "ALL DONE"; exit 0; }
echo "$(date '+%F %T') ${#PENDING[@]} of 46 libraries to do"

FETCH_PID=""
start_fetch() { # RUN
  "${PREPARE[@]}" --fetch --runs "$1" --workers 1 >> "$ANALYSIS_ROOT/fetch.log" 2>&1 &
  FETCH_PID=$!
}
trap '[[ -n "$FETCH_PID" ]] && kill "$FETCH_PID" 2>/dev/null || true' EXIT

start_fetch "${PENDING[0]%%$'\t'*}"
for i in "${!PENDING[@]}"; do
  run=${PENDING[$i]%%$'\t'*}; sample=${PENDING[$i]#*$'\t'}
  wait "$FETCH_PID" || { echo "download failed for $run; see $ANALYSIS_ROOT/fetch.log" >&2; exit 1; }
  [[ -s "$ANALYSIS_ROOT/sra/$run.sra" ]] || { echo "no verified archive for $run" >&2; exit 1; }
  if (( i + 1 < ${#PENDING[@]} )); then start_fetch "${PENDING[$((i + 1))]%%$'\t'*}"; else FETCH_PID=""; fi

  "${PREPARE[@]}" --convert "$run" --threads "$THREADS" 2> "$ANALYSIS_ROOT/convert.log"
  fq1="$ANALYSIS_ROOT/fastq/${run}_1.fastq.gz"; fq2="$ANALYSIS_ROOT/fastq/${run}_2.fastq.gz"
  if ! finished "$ANALYSIS_ROOT/salmon/$sample"; then
    salmon quant --index "$SALMON_INDEX" --libType A --mates1 "$fq1" --mates2 "$fq2" --threads "$THREADS" \
      --seqBias --gcBias --output "$ANALYSIS_ROOT/salmon/$sample" 2> "$ANALYSIS_ROOT/salmon_$sample.log"
    finished "$ANALYSIS_ROOT/salmon/$sample" || { echo "Salmon did not finish: $sample" >&2; exit 1; }
  fi
  # Subsample for the ancestry check (first 1M pairs; the reads are not sorted by position).
  for mate in 1 2; do
    src=$fq1; [[ $mate == 2 ]] && src=$fq2
    { gzip -dc "$src" || true; } | head -n $((SUBSAMPLE_PAIRS * 4)) | gzip -c > "$ANALYSIS_ROOT/subsample/${sample}_$mate.fq.gz.partial"
    mv "$ANALYSIS_ROOT/subsample/${sample}_$mate.fq.gz.partial" "$ANALYSIS_ROOT/subsample/${sample}_$mate.fq.gz"
  done
  rm -f "$fq1" "$fq2" "$ANALYSIS_ROOT/sra/$run.sra"
  echo "$(date '+%F %T') quantified $sample ($((i + 1))/${#PENDING[@]})"
done
echo "ALL DONE"
