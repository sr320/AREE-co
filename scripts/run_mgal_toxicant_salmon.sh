#!/usr/bin/env bash
# Quantify the Mytilus galloprovincialis toxicant libraries (see prepare_mgal_toxicant_fastqs.py) against the
# GCF_965363235.1 RefSeq gentrome with genome decoys. By default the full-length libraries: PRJNA611904 (20,
# carbamazepine x low pH), PRJNA561723 (48, glyphosate and AMPA) and PRJNA1013380 (40, microplastics), about
# 124 GB of archives; name the 3' tag-seq studies (coc_caf ibu_par four_pharma cbz_val mp_mixture) to run them,
# so only one or two are on disk at a time: each is fetched and MD5-checked, converted, quantified with the
# Salmon that built the decoy index, subsampled to its first 1M reads (pairs) for the expressed-SNP replicate
# check, and deleted with its FASTQs. The next archive downloads while the current one is quantified.
# Single-end libraries get --seqBias only (Salmon's GC model needs fragment lengths); paired-end get --gcBias too.
# 3' tag-seq libraries get --noLengthCorrection and no bias models, since one read marks one transcript.
#
# usage: run_mgal_toxicant_salmon.sh RAW_ROOT [THREADS] [REFERENCE_DIR] [STUDY ...]
# RAW_ROOT holds one analysis directory per study, named by study_id. Needs salmon on PATH (conda env
# aree-rnaseq) plus python, fastq-dump, fastp and curl. Rerunning skips finished libraries.
set -euo pipefail

RAW_ROOT=${1:?usage: run_mgal_toxicant_salmon.sh RAW_ROOT [THREADS] [REFERENCE_DIR] [STUDY ...]}
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCF_965363235.1"}
shift $(( $# < 3 ? $# : 3 ))
STUDIES=("$@")
[[ ${#STUDIES[@]} -gt 0 ]] || STUDIES=(cbz_ph glyphosate microplastic)
SALMON_INDEX="$REFERENCE_DIR/salmon_index_decoy"
SUBSAMPLE_READS=1000000

for executable in salmon python fastq-dump fastp curl; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
INDEX_VERSION=$(grep -ho '"salmon_version": *"[^"]*"' "$SALMON_INDEX"/*.json | head -1 | sed 's/.*"\([^"]*\)"$/\1/')
salmon --version 2>&1 | grep -qF "salmon $INDEX_VERSION" || { echo "salmon on PATH is not the $INDEX_VERSION that built the index" >&2; exit 1; }

finished() {
  [[ -s "$1/quant.sf" && -s "$1/aux_info/meta_info.json" ]] &&
    python -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$1/aux_info/meta_info.json"
}

FETCH_PID=""
trap '[[ -n "$FETCH_PID" ]] && kill "$FETCH_PID" 2>/dev/null || true' EXIT

for study in "${STUDIES[@]}"; do
  read -r study_id tag_seq < <(cd "$SCRIPT_DIR/.." && PYTHONPATH=src:. python -c 'import sys; from scripts.prepare_mgal_toxicant_fastqs import STUDIES; c=STUDIES[sys.argv[1]]; print(c["study_id"], "yes" if c.get("tag_seq") else "no")' "$study")
  ROOT="$RAW_ROOT/$study_id"
  PREPARE=(env PYTHONPATH="$SCRIPT_DIR/../src:$SCRIPT_DIR/.." python "$SCRIPT_DIR/prepare_mgal_toxicant_fastqs.py" --study "$study" --analysis-root "$ROOT")
  mkdir -p "$ROOT/salmon" "$ROOT/subsample"
  (cd "$SCRIPT_DIR/.." && "${PREPARE[@]}" --samplesheets && "${PREPARE[@]}" --list > "$ROOT/order.tsv")
  done_library() { finished "$ROOT/salmon/$1" && [[ -s "$ROOT/subsample/${1}_1.fq.gz" ]]; }
  PENDING=()
  while IFS= read -r line; do
    sample=$(cut -f2 <<< "$line")
    done_library "$sample" || PENDING+=("$line")
  done < "$ROOT/order.tsv"
  echo "$(date '+%F %T') $study_id: ${#PENDING[@]} of $(wc -l < "$ROOT/order.tsv" | tr -d ' ') libraries to do"
  [[ ${#PENDING[@]} -gt 0 ]] || continue

  start_fetch() { (cd "$SCRIPT_DIR/.." && "${PREPARE[@]}" --fetch --runs "$1" >> "$ROOT/fetch.log" 2>&1) & FETCH_PID=$!; }
  start_fetch "$(cut -f1 <<< "${PENDING[0]}")"
  for i in "${!PENDING[@]}"; do
    run=$(cut -f1 <<< "${PENDING[$i]}"); sample=$(cut -f2 <<< "${PENDING[$i]}"); layout=$(cut -f3 <<< "${PENDING[$i]}")
    wait "$FETCH_PID" || { echo "download failed for $run; see $ROOT/fetch.log" >&2; exit 1; }
    [[ -s "$ROOT/sra/$run.sra" ]] || { echo "no verified archive for $run" >&2; exit 1; }
    if (( i + 1 < ${#PENDING[@]} )); then start_fetch "$(cut -f1 <<< "${PENDING[$((i + 1))]}")"; else FETCH_PID=""; fi

    (cd "$SCRIPT_DIR/.." && "${PREPARE[@]}" --convert "$run" --threads "$THREADS") 2> "$ROOT/convert.log"
    fq1="$ROOT/fastq/${run}_1.fastq.gz"; fq2="$ROOT/fastq/${run}_2.fastq.gz"
    if [[ $layout == paired ]]; then reads=(--mates1 "$fq1" --mates2 "$fq2" --gcBias); mates=(1 2)
    else reads=(--unmatedReads "$fq1"); mates=(1); fi
    if [[ $tag_seq == yes ]]; then bias=(--noLengthCorrection); else bias=(--seqBias); fi
    if ! finished "$ROOT/salmon/$sample"; then
      salmon quant --index "$SALMON_INDEX" --libType A "${reads[@]}" --threads "$THREADS" \
        --validateMappings "${bias[@]}" --output "$ROOT/salmon/$sample" 2> "$ROOT/salmon_$sample.log"
      finished "$ROOT/salmon/$sample" || { echo "Salmon did not finish: $sample" >&2; exit 1; }
    fi
    for mate in "${mates[@]}"; do
      src=$fq1; [[ $mate == 2 ]] && src=$fq2
      { gzip -dc "$src" || true; } | head -n $((SUBSAMPLE_READS * 4)) | gzip -c > "$ROOT/subsample/${sample}_$mate.fq.gz.partial"
      mv "$ROOT/subsample/${sample}_$mate.fq.gz.partial" "$ROOT/subsample/${sample}_$mate.fq.gz"
    done
    rm -f "$fq1" "$fq2" "$ROOT/sra/$run.sra"
    echo "$(date '+%F %T') $study_id: quantified $sample ($((i + 1))/${#PENDING[@]})"
  done
done
echo "ALL DONE"
