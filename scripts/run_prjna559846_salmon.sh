#!/usr/bin/env bash
# Quantify the 12 PRJNA559846 Caligus rogercresseyi libraries (Núñez-Acuña et al. 2020: six strains,
# each exposed to its delousing drug or not) against the submitters' gene models on GCA_013387185.1
# built by scripts/prepare_crog_reference.py, then fit drug-exposed against unexposed pools within
# strain (~ strain + condition).
#
# Each run is fetched from the SRA open-data bucket, verified against NCBI's size and MD5, converted,
# quantified, subsampled (first 4M read pairs, kept under genotype_reads/ for
# scripts/check_replicate_genotypes.py) and its full FASTQs deleted. A run whose Salmon result and
# subsample both exist is skipped, so the script can be rerun.
#
# Tools: salmon and Rscript (aree-rnaseq), fastq-dump and fastp (aree-sra) and a python with pandas;
# set FASTQ_DUMP, FASTP and PYTHON to override the names on PATH. Run from the repo root with
# PYTHONPATH=src.
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCA_013387185.1"}
FASTQ_DUMP=${FASTQ_DUMP:-fastq-dump}
FASTP=${FASTP:-fastp}
PYTHON=${PYTHON:-python}
LOCATIONS="$SCRIPT_DIR/../data/manifests/CROG_DELOUSING_RNASEQ_PRJNA559846_sra_locations.tsv"
SAMPLESHEET="$ANALYSIS_ROOT/nfcore_samplesheet.csv"
QUANT_DIR="$ANALYSIS_ROOT/salmon"
RESULTS_DIR="$ANALYSIS_ROOT/deseq2"
SUBSAMPLE_DIR="$ANALYSIS_ROOT/genotype_reads"
SRA_DIR="$ANALYSIS_ROOT/sra"
TX2GENE="$REFERENCE_DIR/tx2gene.tsv"
SALMON_INDEX="$REFERENCE_DIR/salmon_index_decoy"
SUBSAMPLE_LINES=16000000

for executable in salmon Rscript "$PYTHON" "$FASTQ_DUMP" "$FASTP" curl; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
if [[ ! -s "$SALMON_INDEX/versionInfo.json" && ! -s "$SALMON_INDEX/info.json" ]]; then
  salmon index -t "$REFERENCE_DIR/gentrome.fa.gz" -d "$REFERENCE_DIR/decoys.txt" -i "$SALMON_INDEX" \
    -k 31 -p "$THREADS" > "$REFERENCE_DIR/salmon_index.log" 2>&1
fi

mkdir -p "$QUANT_DIR" "$RESULTS_DIR" "$SUBSAMPLE_DIR" "$SRA_DIR"
"$PYTHON" "$SCRIPT_DIR/prepare_prjna559846_fastqs.py" --analysis-root "$ANALYSIS_ROOT"

quant_ok() {
  [[ -s "$1/quant.sf" && -s "$1/aux_info/meta_info.json" ]] &&
    "$PYTHON" -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$1/aux_info/meta_info.json"
}

tail -n +2 "$SAMPLESHEET" | while IFS=, read -r sample fastq_1 fastq_2 strandedness; do
  run=$(basename "$fastq_1" _1.fastq.gz)
  sample_quant="$QUANT_DIR/$sample"
  sub_1="$SUBSAMPLE_DIR/${sample}_1.fastq.gz"
  sub_2="$SUBSAMPLE_DIR/${sample}_2.fastq.gz"
  if quant_ok "$sample_quant" && [[ -s "$sub_1" && -s "$sub_2" ]]; then
    echo "verified existing result: $sample ($run)"
    continue
  fi
  if [[ ! -s "$fastq_1" || ! -s "$fastq_2" ]]; then
    url=$(awk -F'\t' -v r="$run" '$1 == r {print $4}' "$LOCATIONS")
    [[ -n "$url" ]] || { echo "no SRA location for $run" >&2; exit 1; }
    curl -fsSL --retry 10 --retry-delay 20 -C - -o "$SRA_DIR/$run.sra" "$url"
    "$PYTHON" "$SCRIPT_DIR/prepare_prjna559846_fastqs.py" --analysis-root "$ANALYSIS_ROOT" \
      --runs "$run" --verify --convert --threads "$THREADS" --fastq-dump "$FASTQ_DUMP" --fastp "$FASTP"
  fi
  if ! quant_ok "$sample_quant"; then
    salmon quant --index "$SALMON_INDEX" --libType A --mates1 "$fastq_1" --mates2 "$fastq_2" \
      --threads "$THREADS" --seqBias --gcBias --output "$sample_quant"
  fi
  gzip -dc "$fastq_1" | head -n "$SUBSAMPLE_LINES" | gzip -1 > "$sub_1.partial" || true
  gzip -dc "$fastq_2" | head -n "$SUBSAMPLE_LINES" | gzip -1 > "$sub_2.partial" || true
  for mate in 1 2; do
    partial="$SUBSAMPLE_DIR/${sample}_${mate}.fastq.gz.partial"
    lines=$(gzip -dc "$partial" | wc -l | tr -d ' ')
    [[ "$lines" == "$SUBSAMPLE_LINES" ]] || { echo "short subsample for $sample mate $mate: $lines lines" >&2; exit 1; }
    mv "$partial" "${partial%.partial}"
  done
  rm -f -- "$fastq_1" "$fastq_2"
  echo "done $sample ($run)"
done

"$PYTHON" "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$QUANT_DIR" \
  --design-sheet "$ANALYSIS_ROOT/deseq2_samplesheet_all.csv" --output "$QUANT_DIR/salmon_qc_summary.tsv"
# Each library is one pool of five adult females; strain (farm population) is the replicate.
for variant in "" "_all"; do
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$QUANT_DIR" "$ANALYSIS_ROOT/deseq2_samplesheet${variant}.csv" \
    "$TX2GENE" "$RESULTS_DIR/exposed${variant:+_all_libraries}" --reference=control --test=exposed \
    --covariate=strain --replicates=0 \
    "--ma-title=Sea lice 24 h after a delousing bath versus unexposed lice of the same strain"
done
