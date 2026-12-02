#!/usr/bin/env bash
# Reproduces the tPOD results in the manuscript and SI.
# Run from this folder:  bash run_all.sh     (TCPL_CORES=8 bash run_all.sh for more cores)
set -euo pipefail
cd "$(dirname "$0")"
export LANG=C.UTF-8 LC_ALL=C.UTF-8          # Greek letters and symbols in figure labels
export TCPL_CORES="${TCPL_CORES:-2}"
mkdir -p logs
run() { echo "== $1"; Rscript "scripts/$1" > "logs/${1%.R}.log" 2>&1; }

# 1. Input files, expression filter, DESeq2 prefilter, tcplfit2 fits, BMC filters,
#    tPODs (Table 1) and the tPOD figure (Figure 4)  ->  results/main, figures/main
run 01_tpod_tcplfit2.R
# 2. SI: genes with a BMC on one platform only (Table S2, Figures S7-S8) and BMC
#    agreement for shared genes (Figure S6)  ->  results/si_unique_genes, figures/si
run 02_si_unique_genes.R

echo "Done. See results/, figures/ and logs/."
