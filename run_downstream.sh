#!/usr/bin/env bash
# =============================================================================
# Runs the whole downstream analysis, from the upstream outputs to every
# manuscript table and figure, in order. Run from the repository root:
#
#     bash run_downstream.sh
#
# Before running: copy the six upstream outputs into data/upstream/ (names in
# 00_upstream/03_build_count_matrices.R) and install the R packages listed in
# each folder's README. Each step writes a log to logs/; the script stops at
# the first failing step.
#
#   step                         reads                         writes
#   00 build count matrices      data/upstream/                data/counts/, data/samples/
#   01 global structure          data/                         01_global_structure/results/
#   02 differential expression   data/                         02_DEG/results/
#   03 gene set enrichment       02_DEG/results/*/deg_concordance/2b_platform_*.csv
#                                                              03_GSEA/results/ (Figure 3: results/figures/presentation/pathways_*.png)
#   04 tPOD                      data/                         04_tPOD/results/, 04_tPOD/figures/
#
# Runtime on 2 cores: about 30 min, plus the one-time download of the NCBI and
# KEGG annotation files used by 03_GSEA (gene2go is about 1.4 GB).
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
export LANG=C.UTF-8 LC_ALL=C.UTF-8      # Greek letters and the micro sign in labels
mkdir -p logs

step() {   # step <log name> <folder> <command ...>
  local name=$1 dir=$2; shift 2
  echo "$(date +%H:%M:%S)  $name"
  if ! ( cd "$dir" && "$@" ) > "logs/$name.log" 2>&1; then
    echo "FAILED: $name  (see logs/$name.log)"; exit 1
  fi
}

step 00_build_count_matrices   .                    Rscript 00_upstream/03_build_count_matrices.R

step 01_global_structure_lt    01_global_structure  env SPECIES=lt  Rscript scripts/01_global_structure.R
step 01_global_structure_rbt   01_global_structure  env SPECIES=rbt Rscript scripts/01_global_structure.R
step 01_figure1                01_global_structure  Rscript scripts/02_figure1.R

step 02_lt_deseq2_agreement    02_DEG  Rscript scripts/01_lt_deseq2_agreement.R
step 02_lt_deg_concordance     02_DEG  Rscript scripts/02_lt_deg_concordance.R
step 02_rbt_deseq2_agreement   02_DEG  Rscript scripts/03_rbt_deseq2_agreement.R
step 02_rbt_deg_concordance    02_DEG  Rscript scripts/04_rbt_deg_concordance.R

step 03_gsea                   03_GSEA Rscript scripts/01_gsea_platform_comparison.R
step 03_gsea_followup          03_GSEA Rscript scripts/02_followup_analyses.R
step 03_gsea_figures           03_GSEA Rscript scripts/03_presentation_figures.R

step 04_tPOD                   04_tPOD bash run_all.sh

echo "$(date +%H:%M:%S)  Done. Logs in logs/."
