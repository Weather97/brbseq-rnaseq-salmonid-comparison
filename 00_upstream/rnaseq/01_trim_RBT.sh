#!/usr/bin/env bash
# Rainbow trout RNA-seq, step 1: adapter trimming (Trimmomatic 0.39, conda env: trimmomatic).
# Input:  PROJECT_DIR/<sample>_R1.fastq.gz and _R2.fastq.gz (26 libraries)
# Output: PROJECT_DIR/trimmomatic_output/<sample>_R{1,2}_paired.fastq.gz
# Usage:  PROJECT_DIR=/path/to/rbt_rnaseq bash 01_trim_RBT.sh > PROJECT_DIR/trimming_run.log
# Adapters: TruSeq3-PE-2.fa shipped with Trimmomatic; ILLUMINACLIP:2:30:10, MINLEN:36.
set -euo pipefail
shopt -s nullglob

PROJECT_DIR="${PROJECT_DIR:?Set PROJECT_DIR to the rainbow trout RNA-seq working folder}"
cd "$PROJECT_DIR"

ADAPTERS="$CONDA_PREFIX/share/trimmomatic-0.39-2/adapters/TruSeq3-PE-2.fa"
[[ -s "$ADAPTERS" ]] || {
    echo "Adapter file missing: $ADAPTERS" >&2
    exit 1
}

R1_FILES=( *_R1.fastq.gz )
(( ${#R1_FILES[@]} == 26 )) || {
    echo "Expected 26 R1 files, found ${#R1_FILES[@]}" >&2
    exit 1
}

mkdir -p trimmomatic_output trimming_logs

for R1 in "${R1_FILES[@]}"; do
    sample=${R1%_R1.fastq.gz}
    R2="${sample}_R2.fastq.gz"

    [[ -s "$R2" ]] || {
        echo "Missing R2: $R2" >&2
        exit 1
    }

    echo "$(date): Starting $sample"

    trimmomatic PE -threads 16 -phred33 \
        "$R1" "$R2" \
        "trimmomatic_output/${sample}_R1_paired.fastq.gz" \
        "trimmomatic_output/${sample}_R1_unpaired.fastq.gz" \
        "trimmomatic_output/${sample}_R2_paired.fastq.gz" \
        "trimmomatic_output/${sample}_R2_unpaired.fastq.gz" \
        "ILLUMINACLIP:${ADAPTERS}:2:30:10" \
        MINLEN:36 \
        > "trimming_logs/${sample}.log" 2>&1

    echo "$(date): Finished $sample"
done

echo "All samples trimmed successfully."
