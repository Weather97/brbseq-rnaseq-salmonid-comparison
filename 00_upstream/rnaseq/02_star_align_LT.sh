#!/usr/bin/env bash
# Lake trout RNA-seq, step 2: alignment with STAR 2.7.11b (conda env: brbseq_v1).
# Rebuilt from the run log (../logs/rnaseq_star_align_LT.log); the STAR options
# are exactly those recorded there.
# Input:  PROJECT_DIR/trimmomatic_output_corrected/*_paired.fastq.gz (from 01_trim_LT.sh)
#         PROJECT_DIR/star_index_ncbi (see ../reference/build_star_index.sh)
# Output: PROJECT_DIR/star_output_ncbi_corrected/<sample>/Aligned.sortedByCoord.out.bam
# Usage:  PROJECT_DIR=/path/to/lt_rnaseq bash 02_star_align_LT.sh
set -euo pipefail
shopt -s nullglob

PROJECT_DIR="${PROJECT_DIR:?Set PROJECT_DIR to the lake trout RNA-seq working folder}"
READ_DIR="$PROJECT_DIR/trimmomatic_output_corrected"
INDEX_DIR="$PROJECT_DIR/star_index_ncbi"
OUT_DIR="$PROJECT_DIR/star_output_ncbi_corrected"

command -v STAR >/dev/null || {
    echo "STAR not found. Activate brbseq_v1." >&2
    exit 1
}

for file in Genome SA SAindex; do
    [[ -s "$INDEX_DIR/$file" ]] || {
        echo "Missing index file: $INDEX_DIR/$file" >&2
        exit 1
    }
done

R1_FILES=( "$READ_DIR"/*_R1_paired.fastq.gz )
(( ${#R1_FILES[@]} > 0 )) || { echo "No paired R1 files in $READ_DIR" >&2; exit 1; }

mkdir -p "$OUT_DIR"

for R1 in "${R1_FILES[@]}"; do
    filename=${R1##*/}
    sample=${filename%_R1_paired.fastq.gz}
    R2="$READ_DIR/${sample}_R2_paired.fastq.gz"
    SAMPLE_OUT="$OUT_DIR/$sample"

    [[ -s "$R2" ]] || { echo "Missing R2: $R2" >&2; exit 1; }
    if [[ -e "$SAMPLE_OUT" ]]; then
        echo "Output already exists: $SAMPLE_OUT" >&2
        exit 1
    fi

    mkdir -p "$SAMPLE_OUT"
    echo "$(date): Starting $sample"

    STAR \
        --runMode alignReads \
        --runThreadN 16 \
        --genomeDir "$INDEX_DIR" \
        --readFilesIn "$R1" "$R2" \
        --readFilesCommand zcat \
        --outFileNamePrefix "$SAMPLE_OUT/" \
        --outSAMtype BAM SortedByCoordinate \
        --outBAMsortingThreadN 8 \
        --limitBAMsortRAM 16000000000 \
        --outFilterMultimapNmax 10 \
        --outSAMattributes NH HI AS nM \
        --quantMode GeneCounts

    echo "$(date): Finished $sample"
done

echo "All ${#R1_FILES[@]} samples aligned successfully."
