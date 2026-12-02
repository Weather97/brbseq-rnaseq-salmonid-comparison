#!/usr/bin/env bash
# BRB-seq, rainbow trout (B[a]P ELS; plate pool MQ_UDI_3): STARsolo with STAR 2.7.11b (conda env: brbseq_v1).
# Note: the sequencer named this FASTQ pair "RT_ELS_6ppdq_S3", but it holds the
# rainbow trout B[a]P libraries (the metadata is authoritative).
# Usage:  PROJECT_DIR=/path/to/brbseq GENOME_DIR=/path/to/rbt/star_index_ncbi bash 01_starsolo_RBT.sh
#         FASTQs expected in PROJECT_DIR/01_inputs/01a_fastq/
# Read structure: R1 = 14 nt sample barcode + 14 nt UMI; R2 = cDNA (passed first to STAR).
# UMI deduplication: 1MM_Directional (the matrix used downstream; NoDedup is also written).
# Only uniquely mapped reads are counted (--soloMultiMappers Unique).
# Output: OUTPUT_DIR/Solo.out/Gene/raw/ (umiDedup-1MM_Directional.mtx, features.tsv, barcodes.tsv)
#         -> converted to a sample-level count matrix by build_count_matrix_*.R
set -euo pipefail

THREADS=16
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="${PROJECT_DIR:?Set PROJECT_DIR to the BRB-seq working folder}"
cd "$PROJECT_DIR"

GENOME_DIR="${GENOME_DIR:?Set GENOME_DIR to the rainbow trout NCBI STAR index}"
WHITELIST="$SCRIPT_DIR/whitelists/MQ_UDI_3_barcodes.txt"

R1_FASTQ="01_inputs/01a_fastq/RT_ELS_6ppdq_S3_R1_001.fastq.gz"
R2_FASTQ="01_inputs/01a_fastq/RT_ELS_6ppdq_S3_R2_001.fastq.gz"

OUTPUT_DIR="04_intermediate/04c_alignment_ncbi/MQ_UDI_3"
LOG_DIR="04_intermediate/04e_logs"

mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

test -s "$R1_FASTQ"
test -s "$R2_FASTQ"
test -s "$WHITELIST"
test -s "$GENOME_DIR/Genome"

if [ -f "$OUTPUT_DIR/Aligned.sortedByCoord.out.bam" ]; then
  echo "MQ.UDI.3 alignment output already exists."
  exit 1
fi

STAR \
  --runMode alignReads \
  --runThreadN "$THREADS" \
  --outBAMsortingThreadN "$THREADS" \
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
  2>&1 | tee "$LOG_DIR/MQ_UDI_3_STARsolo_ncbi.log"
