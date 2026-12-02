#!/usr/bin/env bash
# Lake trout RNA-seq, step 3: gene counts with featureCounts (subread 2.0.6, conda env: featurecounts).
# Same settings as the rainbow trout run: -p --countReadPairs -s 2 -t exon -g gene_id.
# Input:  PROJECT_DIR/star_output_ncbi_corrected/*/Aligned.sortedByCoord.out.bam (from 02_star_align_LT.sh)
#         PROJECT_DIR/GCF_016432855.1_SaNama_1.0_genomic.gtf (NCBI Annotation Release 100)
# Output: PROJECT_DIR/featurecounts_ncbi_corrected/gene_counts.txt
# Usage:  PROJECT_DIR=/path/to/lt_rnaseq bash 03_featurecounts_LT.sh
set -euo pipefail
shopt -s nullglob

PROJECT_DIR="${PROJECT_DIR:?Set PROJECT_DIR to the lake trout RNA-seq working folder}"
GTF="$PROJECT_DIR/GCF_016432855.1_SaNama_1.0_genomic.gtf"
OUT_DIR="$PROJECT_DIR/featurecounts_ncbi_corrected"

BAMS=("$PROJECT_DIR"/star_output_ncbi_corrected/*/Aligned.sortedByCoord.out.bam)

test -s "$GTF"

if (( ${#BAMS[@]} != 25 )); then
    echo "Expected 25 BAM files; found ${#BAMS[@]}."
    exit 1
fi

for bam in "${BAMS[@]}"; do
    test -s "$bam"
done

if [[ -e "$OUT_DIR/gene_counts.txt" ]]; then
    echo "Count output already exists. Check before rerunning."
    exit 1
fi

mkdir -p "$OUT_DIR"
echo "$(date): Starting featureCounts"

featureCounts \
    -T 12 \
    -p --countReadPairs \
    -s 2 \
    -t exon \
    -g gene_id \
    -a "$GTF" \
    -o "$OUT_DIR/gene_counts.txt" \
    "${BAMS[@]}" \
    > "$OUT_DIR/featurecounts.log" 2>&1

echo "$(date): All 25 samples counted successfully."
