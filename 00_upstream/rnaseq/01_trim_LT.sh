#!/usr/bin/env bash
# Lake trout RNA-seq, step 1: adapter and quality trimming (Trimmomatic 0.39, conda env: trimmomatic).
# Input:  PROJECT_DIR/<sample>_R1.fastq.gz and _R2.fastq.gz (25 libraries)
# Output: PROJECT_DIR/trimmomatic_output_corrected/<sample>_R{1,2}_paired.fastq.gz
# Usage:  PROJECT_DIR=/path/to/lt_rnaseq bash 01_trim_LT.sh
# Adapters: adapters_GQ_PE.fa (this folder); ILLUMINACLIP:2:30:10, LEADING:20,
#           TRAILING:20, SLIDINGWINDOW:4:20, MINLEN:36.
set -euo pipefail
shopt -s nullglob

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="${PROJECT_DIR:?Set PROJECT_DIR to the lake trout RNA-seq working folder}"
cd "$PROJECT_DIR"

ADAPTERS="$SCRIPT_DIR/adapters_GQ_PE.fa"     # adapter file in this folder
OUT="$PWD/trimmomatic_output_corrected"

test -s "$ADAPTERS"
mkdir -p "$OUT"

files=(*_R1.fastq.gz)

if (( ${#files[@]} == 0 )); then
    echo "No R1 FASTQ files found."
    exit 1
fi

# Check all input pairs before starting.
for R1 in "${files[@]}"; do
    test -s "$R1"
    test -s "${R1%_R1.fastq.gz}_R2.fastq.gz"
done

for R1 in "${files[@]}"; do
    base="${R1%_R1.fastq.gz}"
    R2="${base}_R2.fastq.gz"

    echo "$(date): Starting $base"

    trimmomatic PE -threads 10 -phred33 \
        "$R1" "$R2" \
        "$OUT/${base}_R1_paired.fastq.gz" \
        "$OUT/${base}_R1_unpaired.fastq.gz" \
        "$OUT/${base}_R2_paired.fastq.gz" \
        "$OUT/${base}_R2_unpaired.fastq.gz" \
        "ILLUMINACLIP:${ADAPTERS}:2:30:10" \
        LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:36

    echo "$(date): Finished $base"
done

echo "All ${#files[@]} samples trimmed successfully."
