#!/usr/bin/env bash
# Build the STAR genome index (STAR 2.7.11b, conda env: brbseq_v1).
# The same index is used for the RNA-seq alignment and for BRB-seq (STARsolo).
#
# References (NCBI RefSeq; download the genomic .fna and .gtf for each):
#   Lake trout    GCF_016432855.1  SaNama_1.0       NCBI Annotation Release 100
#   Rainbow trout GCF_013265735.2  USDA_OmykA_1.1   NCBI Annotation Release 101
#
# The exact commands that were run are recorded on the first line of
# genomeParameters_LT.txt and genomeParameters_RBT.txt in this folder.
#
# Usage (lake trout):
#   GENOME_FA=GCF_016432855.1_SaNama_1.0_genomic.fna \
#   GTF_FILE=GCF_016432855.1_SaNama_1.0_genomic.gtf \
#   INDEX_DIR=star_index_ncbi  bash build_star_index.sh
# Usage (rainbow trout):
#   GENOME_FA=GCF_013265735.2_USDA_OmykA_1.1_genomic.fna \
#   GTF_FILE=RBT_genomic.gtf \
#   INDEX_DIR=star_index_ncbi  bash build_star_index.sh
set -euo pipefail

GENOME_FA="${GENOME_FA:?Set GENOME_FA to the genome FASTA (.fna)}"
GTF_FILE="${GTF_FILE:?Set GTF_FILE to the matching annotation (.gtf)}"
INDEX_DIR="${INDEX_DIR:?Set INDEX_DIR to the output folder for the index}"

test -s "$GENOME_FA"
test -s "$GTF_FILE"

if [[ -e "$INDEX_DIR" ]]; then
    echo "Index directory already exists. Check it before rebuilding."
    exit 1
fi

mkdir -p "$INDEX_DIR"

STAR \
    --runMode genomeGenerate \
    --runThreadN 16 \
    --genomeDir "$INDEX_DIR" \
    --genomeFastaFiles "$GENOME_FA" \
    --sjdbGTFfile "$GTF_FILE" \
    --sjdbOverhang 99 \
    --limitGenomeGenerateRAM 64000000000 \
    --outFileNamePrefix "$INDEX_DIR/build_"

echo "STAR index completed successfully."
