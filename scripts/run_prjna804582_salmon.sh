#!/usr/bin/env bash
# Quantify the 24 PRJNA804582 Saccostrea glomerata libraries (Abramov et al. 2022, 2023; 12 heart and 12
# hemocyte pools of two oysters) and fit 3 h at 15 ppt and 30 C against 34 ppt and 22 C in each tissue.
# S. glomerata has a genome but no public gene models, so the reference is the sister species'
# S. cuccullata RefSeq annotation (GCF_032062105.1, catalog code scucc) with its genome as decoy:
#   aree fetch-reference --reference scucc --include-genome
# rRNA genes stay in the index, so their reads are not forced elsewhere, but are left out of the gene counts.
#
# Fits for each tissue (heart, hemocyte):
#   <tissue>/       primary, ~ injection + condition, 6 v 6 (half of each group had the TCAP peptide)
#   <tissue>_sham/  ~ condition, seawater-injected oysters only (3 v 3)
#   <tissue>_tcap/  ~ condition, peptide-injected oysters only (3 v 3)
# An optional fourth argument names a second reference (transcripts.fa, tx2gene.tsv) to quantify as a
# cross-check: S. cuccullata genes lifted to the S. glomerata genome by scripts/prepare_sglo_liftoff_reference.sh.
set -euo pipefail

if [[ $# -lt 1 || $# -gt 4 ]]; then
  echo "usage: $0 ANALYSIS_ROOT [THREADS] [REFERENCE_DIR] [LIFTED_REFERENCE_DIR]" >&2
  exit 2
fi

ANALYSIS_ROOT=$1
THREADS=${2:-8}
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REFERENCE_DIR=${3:-"$SCRIPT_DIR/../data/reference/GCF_032062105.1"}
LIFTED_DIR=${4:-}
SAMPLESHEET="$ANALYSIS_ROOT/nfcore_samplesheet.csv"

for executable in salmon Rscript python; do
  command -v "$executable" >/dev/null 2>&1 || { echo "missing required executable: $executable" >&2; exit 1; }
done
for input_path in "$SAMPLESHEET" "$ANALYSIS_ROOT/heart_all.csv" "$ANALYSIS_ROOT/hemocyte_all.csv" \
  "$ANALYSIS_ROOT/deseq2_samplesheet_all.csv" \
  "$REFERENCE_DIR/tx2gene.tsv" "$REFERENCE_DIR/gentrome.fa.gz" "$REFERENCE_DIR/decoys.txt" "$REFERENCE_DIR/genomic.gff.gz"; do
  [[ -s "$input_path" ]] || { echo "missing required input: $input_path" >&2; exit 1; }
done

quantify() {  # index quant_dir
  mkdir -p "$2"
  tail -n +2 "$SAMPLESHEET" | while IFS=, read -r sample fastq_1 fastq_2 strandedness; do
    for fastq_path in "$fastq_1" "$fastq_2"; do
      [[ -s "$fastq_path" ]] || { echo "missing FASTQ: $fastq_path" >&2; exit 1; }
    done
    local_quant="$2/$sample"
    if [[ -s "$local_quant/quant.sf" && -s "$local_quant/aux_info/meta_info.json" ]] &&
      python -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("end_time") and not m.get("quant_errors") and m.get("num_processed",0)>0 else 1)' "$local_quant/aux_info/meta_info.json"; then
      echo "verified existing Salmon result: $sample"
      continue
    fi
    salmon quant --index "$1" --libType A --mates1 "$fastq_1" --mates2 "$fastq_2" \
      --threads "$THREADS" --validateMappings --seqBias --gcBias --output "$local_quant"
  done
  python "$SCRIPT_DIR/summarize_salmon_qc.py" --quant-dir "$2" \
    --design-sheet "$ANALYSIS_ROOT/deseq2_samplesheet_all.csv" --output "$2/salmon_qc_summary.tsv"
}

fit() {  # quant_dir tx2gene tissue injection(all|sham|tcap) output_dir
  local quant=$1 tx2gene=$2 tissue=$3 injection=$4 output=$5 covariate=()
  local subset="$ANALYSIS_ROOT/$(basename "$output").samplesheet.csv"
  [[ "$injection" == all ]] && covariate=(--covariate=injection)
  python - "$ANALYSIS_ROOT/${tissue}_all.csv" "$injection" "$subset" <<'PY'
import csv, sys
source, injection, target = sys.argv[1:]
with open(source, newline="") as handle:
    reader = csv.DictReader(handle)
    rows = [row for row in reader if injection in ("all", row["injection"])]
with open(target, "w", newline="") as handle:
    writer = csv.DictWriter(handle, reader.fieldnames, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
PY
  Rscript "$SCRIPT_DIR/run_salmon_tximport_deseq2.R" "$quant" "$subset" "$tx2gene" "$output" \
    --reference=control --test=stress --replicates=0 \
    "--ma-title=15 ppt and 30 C versus control, S. glomerata $tissue, 3 h" ${covariate[@]+"${covariate[@]}"}
}

drop_rrna() {  # gff.gz tx2gene output
  python - "$1" "$2" "$3" <<'PY'
import csv, gzip, re, sys
gff, tx2gene, output = sys.argv[1:]
rrna = set()
with gzip.open(gff, "rt") as handle:
    for line in handle:
        fields = line.split("\t")
        if len(fields) == 9 and fields[2] in ("gene", "pseudogene") and re.search(r"gene_biotype=rRNA(;|$)", fields[8].strip()):
            rrna.add("NCBI:GeneID:" + re.search(r"GeneID:(\d+)", fields[8]).group(1))
with open(tx2gene, newline="") as source, open(output, "w", newline="") as target:
    reader = csv.DictReader(source, delimiter="\t")
    writer = csv.DictWriter(target, reader.fieldnames, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    kept = [row for row in reader if row["gene_id"] not in rrna]
    writer.writerows(kept)
print("{} rRNA genes left out; {} transcripts kept".format(len(rrna), len(kept)))
PY
}

INDEX="$REFERENCE_DIR/salmon_index_decoy"
if [[ ! -s "$INDEX/versionInfo.json" && ! -s "$INDEX/info.json" ]]; then
  salmon index --transcripts "$REFERENCE_DIR/gentrome.fa.gz" --decoys "$REFERENCE_DIR/decoys.txt" --keepDuplicates \
    --index "$INDEX" --threads "$THREADS"
fi
quantify "$INDEX" "$ANALYSIS_ROOT/salmon"
TX2GENE="$ANALYSIS_ROOT/tx2gene_no_rrna.tsv"
drop_rrna "$REFERENCE_DIR/genomic.gff.gz" "$REFERENCE_DIR/tx2gene.tsv" "$TX2GENE"

for tissue in heart hemocyte; do
  fit "$ANALYSIS_ROOT/salmon" "$TX2GENE" "$tissue" all "$ANALYSIS_ROOT/deseq2/$tissue"
  fit "$ANALYSIS_ROOT/salmon" "$TX2GENE" "$tissue" sham "$ANALYSIS_ROOT/deseq2/${tissue}_sham"
  fit "$ANALYSIS_ROOT/salmon" "$TX2GENE" "$tissue" tcap "$ANALYSIS_ROOT/deseq2/${tissue}_tcap"
done

if [[ -n "$LIFTED_DIR" ]]; then
  LIFTED_INDEX="$LIFTED_DIR/salmon_index"
  if [[ ! -s "$LIFTED_INDEX/versionInfo.json" && ! -s "$LIFTED_INDEX/info.json" ]]; then
    salmon index --transcripts "$LIFTED_DIR/transcripts.fa" --index "$LIFTED_INDEX" --threads "$THREADS"
  fi
  quantify "$LIFTED_INDEX" "$ANALYSIS_ROOT/salmon_lifted"
  drop_rrna "$REFERENCE_DIR/genomic.gff.gz" "$LIFTED_DIR/tx2gene.tsv" "$ANALYSIS_ROOT/tx2gene_lifted_no_rrna.tsv"
  for tissue in heart hemocyte; do
    fit "$ANALYSIS_ROOT/salmon_lifted" "$ANALYSIS_ROOT/tx2gene_lifted_no_rrna.tsv" "$tissue" all \
      "$ANALYSIS_ROOT/deseq2/${tissue}_lifted_reference"
  done
fi
