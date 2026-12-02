#!/usr/bin/env bash
# Rainbow trout RNA-seq, step 2: alignment with STAR 2.7.11b (conda env: brbseq_v1).
# Input:  PROJECT_DIR/trimmomatic_output/*_paired.fastq.gz (from 01_trim_RBT.sh)
#         PROJECT_DIR/star_index_ncbi (see ../reference/build_star_index.sh)
# Output: PROJECT_DIR/star_output_ncbi/<sample>/Aligned.sortedByCoord.out.bam
# Usage:  PROJECT_DIR=/path/to/rbt_rnaseq bash 02_star_align_RBT.sh
set -euo pipefail
shopt -s nullglob

PROJECT_DIR="${PROJECT_DIR:?Set PROJECT_DIR to the rainbow trout RNA-seq working folder}"
READ_DIR="$PROJECT_DIR/trimmomatic_output"

command -v STAR >/dev/null || {
    echo "STAR not found. Activate brbseq_v1." >&2
    exit 1
}

# Prevent alignment before the trimming loop has completed.
grep -q '^All samples trimmed successfully\.$' \
    "$PROJECT_DIR/trimming_run.log" || {
    echo "Trimming has not completed successfully." >&2
    exit 1
}

R1_FILES=( "$READ_DIR"/*_R1_paired.fastq.gz )

if (( ${#R1_FILES[@]} != 26 )); then
    echo "Expected 26 paired R1 files, found ${#R1_FILES[@]}" >&2
    exit 1
fi

# Check paired reads.
for R1 in "${R1_FILES[@]}"; do
    R2="${R1%_R1_paired.fastq.gz}_R2_paired.fastq.gz"

    [[ -s "$R1" && -s "$R2" ]] || {
        echo "Missing or empty read file: $R1 or $R2" >&2
        exit 1
    }
done

# Check the index.
for reference in ncbi; do
    INDEX_DIR="$PROJECT_DIR/star_index_${reference}"

    for file in Genome SA SAindex; do
        [[ -s "$INDEX_DIR/$file" ]] || {
            echo "Missing index file: $INDEX_DIR/$file" >&2
            exit 1
        }
    done
done

# Align samples sequentially.
for reference in ncbi; do
    INDEX_DIR="$PROJECT_DIR/star_index_${reference}"
    OUT_DIR="$PROJECT_DIR/star_output_${reference}"

    mkdir -p "$OUT_DIR"

    for R1 in "${R1_FILES[@]}"; do
        filename=${R1##*/}
        sample=${filename%_R1_paired.fastq.gz}
        R2="$READ_DIR/${sample}_R2_paired.fastq.gz"
        SAMPLE_OUT="$OUT_DIR/$sample"

        if [[ -e "$SAMPLE_OUT" ]]; then
            echo "Output already exists: $SAMPLE_OUT" >&2
            exit 1
        fi

        mkdir -p "$SAMPLE_OUT"
        echo "$(date): Starting $reference / $sample"

        STAR \
            --runMode alignReads \
            --runThreadN 16 \
            --genomeDir "$INDEX_DIR" \
            --readFilesIn "$R1" "$R2" \
            --readFilesCommand zcat \
            --outFilterMultimapNmax 10 \
            --outSAMtype BAM SortedByCoordinate \
            --limitBAMsortRAM 16000000000 \
            --outFileNamePrefix "$SAMPLE_OUT/" \
            > "$SAMPLE_OUT/star_console.log" 2>&1

        echo "$(date): Finished $reference / $sample"
    done
done

echo "All 26 samples aligned successfully."
