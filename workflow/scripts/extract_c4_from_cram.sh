#!/usr/bin/env bash
# Usage: extract_c4_from_cram.sh <SAMPLE> <CRAM_URL>
# Streams the C4 locus (chr6:31972046-32055647) from a remote CRAM and
# writes paired FASTQ files into /lustre/scratch127/qpg/schizophrenia/data/reads/<SAMPLE>/
set -euo pipefail

SAMPLE=$1
CRAM_URL=$2

REF=/lustre/scratch127/qpg/schizophrenia/data/GRCh38/chr6.fa
REGION="chr6:31972046-32055647"
OUTDIR=/lustre/scratch127/qpg/schizophrenia/data/reads/${SAMPLE}
R1=${OUTDIR}/${SAMPLE}_c4_R1.fastq.gz
R2=${OUTDIR}/${SAMPLE}_c4_R2.fastq.gz

echo "[$(date)] Streaming ${CRAM_URL} region ${REGION}"
samtools view -b -T "$REF" "$CRAM_URL" "$REGION" \
  | samtools sort -n -@ 4 \
  | samtools fastq \
      -1 "$R1" \
      -2 "$R2" \
      -0 /dev/null -s /dev/null

echo "[$(date)] Coverage check"
bwa mem -t 4 "$REF" "$R1" "$R2" 2>/dev/null \
  | samtools sort -@ 4 \
  | samtools coverage

echo "[$(date)] Done — $(zcat "$R1" | awk 'NR%4==2' | wc -l) read pairs written"
