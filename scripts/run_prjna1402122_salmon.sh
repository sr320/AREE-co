#!/usr/bin/env bash
# Quantify the 33 PRJNA1402122 Artemia franciscana libraries (15 juvenile, 9 adult male, 9 adult
# female) against the RefSeq brine shrimp reference GCF_032884065.1 (RS_2024_06, catalog code afran),
# built with `aree fetch-reference --reference afran --include-genome`, then fit each neem dose
# against the controls of its own group (scripts/prepare_prjna1402122_fastqs.py writes one design
# sheet per contrast).
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCF_032884065.1"}
SAMPLESHEET="$ANALYSIS_ROOT/nfcore_samplesheet.csv"
QUANT_DIR="$ANALYSIS_ROOT/salmon"
RESULTS_DIR="$ANALYSIS_ROOT/deseq2"
TX2GENE="$REFERENCE_DIR/tx2gene.tsv"
GENTROME="$REFERENCE_DIR/gentrome.fa.gz"
DECOYS="$REFERENCE_DIR/decoys.txt"
SALMON_INDEX="$REFERENCE_DIR/salmon_index_decoy"

for executable in salmon Rscript python; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
for input_path in "$SAMPLESHEET" "$ANALYSIS_ROOT/deseq2_samplesheet_everything.csv" \
  "$TX2GENE" "$GENTROME" "$DECOYS"; do
  [[ -s "$input_path" ]] || { echo "missing required input: $input_path" >&2; exit 1; }
done

mkdir -p "$QUANT_DIR" "$RESULTS_DIR"
if [[ ! -s "$SALMON_INDEX/versionInfo.json" && ! -s "$SALMON_INDEX/info.json" ]]; then
  salmon index --transcripts "$GENTROME" --decoys "$DECOYS" --keepDuplicates \
    --index "$SALMON_INDEX" --threads "$THREADS"
fi

tail -n +2 "$SAMPLESHEET" | while IFS=, read -r sample fastq_1 fastq_2 strandedness; do
  for fastq_path in "$fastq_1" "$fastq_2"; do
    [[ -s "$fastq_path" ]] || { echo "missing FASTQ: $fastq_path" >&2; exit 1; }
  done
  sample_quant="$QUANT_DIR/$sample"
  if [[ -s "$sample_quant/quant.sf" && -s "$sample_quant/aux_info/meta_info.json" ]] &&
    python -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$sample_quant/aux_info/meta_info.json"; then
    echo "verified existing Salmon result: $sample"
    continue
  fi
  salmon quant --index "$SALMON_INDEX" --libType A --mates1 "$fastq_1" --mates2 "$fastq_2" \
    --threads "$THREADS" --validateMappings --seqBias --gcBias --output "$sample_quant"
done

python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$QUANT_DIR" \
  --design-sheet "$ANALYSIS_ROOT/deseq2_samplesheet_everything.csv" --output "$QUANT_DIR/salmon_qc_summary.tsv"
# Each dose against its own group's controls; the primary fit leaves out the QC outliers named in
# prepare_prjna1402122_fastqs.py, the _all_libraries fit keeps all 3 v 3.
for contrast in juvenile:neem100ppm juvenile:neem200ppm juvenile:neem300ppm juvenile:neem400ppm \
  male:neem250ppm male:neem500ppm female:neem250ppm female:neem500ppm; do
  group=${contrast%%:*}
  dose=${contrast#*:}
  for variant in "" "_all"; do
    Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" \
      "$ANALYSIS_ROOT/deseq2_samplesheet_${group}_${dose}${variant}.csv" "$TX2GENE" \
      "$RESULTS_DIR/${group}_${dose}${variant:+_all_libraries}" --reference="${group}_control" \
      --test="${group}_${dose}" --replicates=0 "--ma-title=Neem extract ${dose#neem} versus control, ${group}"
  done
done
