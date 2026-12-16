#!/usr/bin/env bash
# Build the cross-check reference for Saccostrea glomerata: S. cuccullata RefSeq gene models
# (GCF_032062105.1-RS_2024_01) lifted to the S. glomerata genome (GCA_003671525.1, Sgl1.0; Powell et al.
# 2018) with Liftoff 1.6.3, and their spliced S. glomerata sequences extracted with gffread.
# S. glomerata's own gene models were described in 2018 but never deposited at NCBI.
#
# Needs liftoff, minimap2 and gffread on PATH, and both genomes under data/reference (scucc from the
# catalog; GCA_003671525.1_Sgl1.0_genomic.fna.gz from the NCBI genomes FTP site).
# Writes transcripts.fa and tx2gene.tsv (S. cuccullata GeneIDs; extra gene copies share their source gene).
set -euo pipefail
REFERENCE=${1:-data/reference}
THREADS=${2:-6}
SOURCE="$REFERENCE/GCF_032062105.1"
TARGET="$REFERENCE/GCA_003671525.1"
OUT="$TARGET/liftoff_scucc"
mkdir -p "$OUT"
if [[ ! -s "$OUT/lifted.gff" ]]; then
  gzip -dc "$TARGET"/GCA_003671525.1_Sgl1.0_genomic.fna.gz > "$OUT/sglo.fa"
  gzip -dc "$SOURCE/genomic.fna.gz" > "$OUT/scucc.fa"
  gzip -dc "$SOURCE/genomic.gff.gz" > "$OUT/scucc.gff"
  liftoff -g "$OUT/scucc.gff" -o "$OUT/lifted.gff" -u "$OUT/unmapped_features.txt" -dir "$OUT/intermediate" \
    -p "$THREADS" -a 0.5 -s 0.5 -copies -sc 0.95 "$OUT/sglo.fa" "$OUT/scucc.fa"
  rm -rf "$OUT/scucc.fa" "$OUT/scucc.gff" "$OUT/scucc.gff_db" "$OUT/intermediate"
fi
gffread "$OUT/lifted.gff" -g "$OUT/sglo.fa" -w "$OUT/transcripts.raw.fa" --table @id,@geneid
# gffread's headers hold the transcript ID, an optional " CDS=a-b", a tab and the gene ID.
awk -v tx="$OUT/tx2gene.tsv" 'BEGIN { print "transcript_id\tgene_id" > tx } /^>/ {
       n = split(substr($0, 2), part, "\t"); split(part[1], id, " "); gene = part[n]
       if (!match(gene, /LOC[0-9]+/)) { keep = 0; skipped++; next }
       keep = 1; print id[1] "\tNCBI:GeneID:" substr(gene, RSTART + 3, RLENGTH - 3) > tx; print ">" id[1]; next }
     keep { print } END { print skipped + 0 " transcripts without a LOC gene skipped" > "/dev/stderr" }' \
  "$OUT/transcripts.raw.fa" > "$OUT/transcripts.fa"
rm "$OUT/transcripts.raw.fa"
