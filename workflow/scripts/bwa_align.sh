#!/usr/bin/env bash
# bwa_align.sh
# Runs bwa index and bwa mem in both directions, writing two SAM files.

set -euo pipefail

truth="${snakemake_input[truth]}"
candidate="${snakemake_input[candidate]}"

BWA=${BWA:-bwa}
BWA_OPTS=${BWA_OPTS:-"-B4 -O4 -E2"}

(
"$BWA" mem $BWA_OPTS "$truth" "$candidate" \
    | samtools sort -O sam \
    > "${snakemake_output[qt]}"

"$BWA" mem $BWA_OPTS "$candidate" "$truth" \
    | samtools sort -O sam \
    > "${snakemake_output[tq]}"
) 2> "${snakemake_log[0]}"