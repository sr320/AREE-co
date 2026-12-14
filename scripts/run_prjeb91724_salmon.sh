#!/usr/bin/env bash
# Quantify the 36 PRJEB91724 / PRJEB91723 Mytilus spp. gill libraries (ship noise or silence for 7 d,
# then a 24 h V. splendidus or mock bath) against the GCF_963676685.1 RefSeq gentrome with genome
# decoys, then fit the noise x Vibrio model in scripts/run_prjeb91724_noise_vibrio_deseq2.R.
#
# Fits: noise_vibrio_e1/ (primary: the published experiment, E-MTAB-15323, 6 mussels per cell);
# noise_vibrio_e2/ (the separate repeat experiment, E-MTAB-15321, 3 per cell, as a replication check);
# noise_vibrio_e1_e2/ (both, with experiment as a block).
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCF_963676685.1"}
SAMPLESHEET="$ANALYSIS_ROOT/nfcore_samplesheet.csv"
DESIGN_SHEET="$ANALYSIS_ROOT/deseq2_samplesheet.csv"
QUANT_DIR="$ANALYSIS_ROOT/salmon"
RESULTS_DIR="$ANALYSIS_ROOT/deseq2"
TX2GENE="$REFERENCE_DIR/tx2gene.tsv"
GENTROME="$REFERENCE_DIR/gentrome.fa.gz"
DECOYS="$REFERENCE_DIR/decoys.txt"
SALMON_INDEX="$REFERENCE_DIR/salmon_index_decoy"

for executable in salmon Rscript python; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
for input_path in "$SAMPLESHEET" "$DESIGN_SHEET" "$TX2GENE" "$GENTROME" "$DECOYS"; do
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
  # Reuse a result only if it finished and was made from this sample's current FASTQ, so a relabelled
  # library is requantified under its corrected name.
  if [[ -s "$sample_quant/quant.sf" && -s "$sample_quant/aux_info/meta_info.json" && -s "$sample_quant/cmd_info.json" ]] &&
    python -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$sample_quant/aux_info/meta_info.json" &&
    python -c 'import json,sys; c=json.load(open(sys.argv[1])); m=c.get("mates1"); m=m[0] if isinstance(m,list) else m; sys.exit(0 if m==sys.argv[2] else 1)' "$sample_quant/cmd_info.json" "$fastq_1"; then
    echo "verified existing Salmon result: $sample"
    continue
  fi
  salmon quant --index "$SALMON_INDEX" --libType A --mates1 "$fastq_1" --mates2 "$fastq_2" \
    --threads "$THREADS" --seqBias --gcBias --output "$sample_quant"
done

python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$QUANT_DIR" \
  --design-sheet "$DESIGN_SHEET" --output "$QUANT_DIR/salmon_qc_summary.tsv"
for experiments in e1 e2 e1+e2; do
  Rscript "$SCRIPT_DIR/run_prjeb91724_noise_vibrio_deseq2.R" "$QUANT_DIR" "$DESIGN_SHEET" "$TX2GENE" \
    "$RESULTS_DIR/noise_vibrio_${experiments//+/_}" --experiments="$experiments"
done
# Sensitivity fits. PC1 of e1 tracks Salmon mapping rate (mussels 1-3 of both uninfected cells map
# 40-49%), and AREE's VST-correlation outlier rule flags 1N and 3C in e1 and the 6.7 M-pair NV2 in e2.
Rscript "$SCRIPT_DIR/run_prjeb91724_noise_vibrio_deseq2.R" "$QUANT_DIR" "$DESIGN_SHEET" "$TX2GENE" \
  "$RESULTS_DIR/noise_vibrio_e1_maprate" --experiments=e1 --covariate=mapping_rate_percent
Rscript "$SCRIPT_DIR/run_prjeb91724_noise_vibrio_deseq2.R" "$QUANT_DIR" "$DESIGN_SHEET" "$TX2GENE" \
  "$RESULTS_DIR/noise_vibrio_e1_without_1N_3C" --experiments=e1 --exclude=1N+3C
Rscript "$SCRIPT_DIR/run_prjeb91724_noise_vibrio_deseq2.R" "$QUANT_DIR" "$DESIGN_SHEET" "$TX2GENE" \
  "$RESULTS_DIR/noise_vibrio_e2_without_NV2" --experiments=e2 --exclude=NV2
