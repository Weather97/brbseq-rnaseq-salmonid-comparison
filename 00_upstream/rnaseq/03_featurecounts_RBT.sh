#!/usr/bin/env bash
# Rainbow trout RNA-seq, step 3: gene counts with featureCounts (subread 2.0.6, conda env: featurecounts).
# Counts read pairs as fragments (-p --countReadPairs), reverse-stranded (-s 2),
# exon features summarised by gene_id. Multimapping and multi-overlapping
# fragments are not counted (no -M, -O).
# Input:  PROJECT_DIR/star_output_ncbi/*/Aligned.sortedByCoord.out.bam
#         PROJECT_DIR/reference_ncbi/RBT_genomic.gtf (GCF_013265735.2, NCBI Annotation Release 101)
# Output: PROJECT_DIR/featurecounts_ncbi/gene_counts.txt
# Usage:  PROJECT_DIR=/path/to/rbt_rnaseq bash 03_featurecounts_RBT.sh
set -euo pipefail
shopt -s nullglob

PROJECT_DIR="${PROJECT_DIR:?Set PROJECT_DIR to the rainbow trout RNA-seq working folder}"
cd "$PROJECT_DIR"

for reference in ncbi; do
    case "$reference" in
        ncbi)
            GTF="$PROJECT_DIR/reference_ncbi/RBT_genomic.gtf"
            ;;
    esac

    BAMS=( "$PROJECT_DIR/star_output_${reference}"/*/Aligned.sortedByCoord.out.bam )
    OUT_DIR="$PROJECT_DIR/featurecounts_${reference}"

    [[ -s "$GTF" ]] || {
        echo "Missing annotation: $GTF" >&2
        exit 1
    }

    if (( ${#BAMS[@]} != 26 )); then
        echo "Expected 26 BAMs for $reference, found ${#BAMS[@]}" >&2
        exit 1
    fi

    mkdir -p "$OUT_DIR"

    [[ ! -e "$OUT_DIR/gene_counts.txt" ]] || {
        echo "Count output already exists: $OUT_DIR/gene_counts.txt" >&2
        exit 1
    }

    echo "$(date): Starting $reference"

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

    echo "$(date): Finished $reference"
done

echo "featureCounts completed successfully."
