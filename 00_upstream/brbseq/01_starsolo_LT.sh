#!/usr/bin/env bash
# BRB-seq, lake trout (6PPD-Q ELS; plate pool MQ_UDI_4): STARsolo with STAR 2.7.11b (conda env: brbseq_v1).
# Usage:  PROJECT_DIR=/path/to/brbseq GENOME_DIR=/path/to/lt/star_index_ncbi bash 01_starsolo_LT.sh
#         FASTQs expected in PROJECT_DIR/01_inputs/01a_fastq/
# Read structure: R1 = 14 nt sample barcode + 14 nt UMI; R2 = cDNA (passed first to STAR).
# UMI deduplication: 1MM_Directional (the matrix used downstream; NoDedup is also written).
# Only uniquely mapped reads are counted (--soloMultiMappers Unique).
# Output: OUTPUT_DIR/Solo.out/Gene/raw/ (umiDedup-1MM_Directional.mtx, features.tsv, barcodes.tsv)
#         -> converted to a sample-level count matrix by build_count_matrix_*.R
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="${PROJECT_DIR:?Set PROJECT_DIR to the BRB-seq working folder}"
cd "$PROJECT_DIR"

GENOME_DIR="${GENOME_DIR:?Set GENOME_DIR to the lake trout NCBI STAR index}"
WHITELIST="$SCRIPT_DIR/whitelists/MQ_UDI_4_barcodes.txt"

R1_FASTQ="$PROJECT_DIR/01_inputs/01a_fastq/LT_ELS_6ppdq_S4_R1_001.fastq.gz"
R2_FASTQ="$PROJECT_DIR/01_inputs/01a_fastq/LT_ELS_6ppdq_S4_R2_001.fastq.gz"

OUTPUT_DIR="$PROJECT_DIR/04_intermediate/04c_alignment_ncbi/MQ_UDI_4"
LOG_DIR="$PROJECT_DIR/04_intermediate/04e_logs"

for file in "$R1_FASTQ" "$R2_FASTQ" "$WHITELIST" \
    "$GENOME_DIR/Genome" "$GENOME_DIR/SA" "$GENOME_DIR/SAindex"; do
    test -s "$file" || {
        echo "Missing or empty file: $file"
        exit 1
    }
done

if [[ -e "$OUTPUT_DIR" ]]; then
    echo "Output directory already exists: $OUTPUT_DIR"
    echo "Check its contents before rerunning."
    exit 1
fi

mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

STAR \
    --runMode alignReads \
    --runThreadN 16 \
    --outBAMsortingThreadN 8 \
    --limitBAMsortRAM 16000000000 \
    --genomeDir "$GENOME_DIR" \
    --readFilesIn "$R2_FASTQ" "$R1_FASTQ" \
    --readFilesCommand zcat \
    --outFileNamePrefix "$OUTPUT_DIR/" \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMunmapped Within \
    --outSAMmapqUnique 60 \
    --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM \
    --outFilterMultimapNmax 10 \
    --quantMode GeneCounts \
    --soloType CB_UMI_Simple \
    --soloCBwhitelist "$WHITELIST" \
    --soloCBstart 1 \
    --soloCBlen 14 \
    --soloUMIstart 15 \
    --soloUMIlen 14 \
    --soloBarcodeReadLength 0 \
    --soloStrand Forward \
    --soloFeatures Gene \
    --soloUMIdedup NoDedup 1MM_Directional \
    --soloMultiMappers Unique \
    --soloCellFilter None \
    2>&1 | tee "$LOG_DIR/MQ_UDI_4_STARsolo_ncbi.log"

echo "Lake trout STARsolo completed successfully."
