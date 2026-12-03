# 01 Global expression structure and gene-detection coverage

Author of the analysis: Alper James Alcaraz. The scripts were converted from Quarto (`.qmd`) to R; the original text is kept as `#'` comments. File names and input/output paths were harmonized for this repository; the analysis code is unchanged.

## Run

From the `01_global_structure` folder, after `00_upstream/03_build_count_matrices.R`. Script `01` is run once per species; script `02` combines both species into Figure 1.

```bash
SPECIES=lt  Rscript scripts/01_global_structure.R
SPECIES=rbt Rscript scripts/01_global_structure.R
Rscript scripts/02_figure1.R
```

(In RStudio: `Sys.setenv(SPECIES = "lt")`, set the working directory to this folder, then Source the script.)

## Scripts

| Script | Was | What it does | Output folder |
|---|---|---|---|
| `scripts/01_global_structure.R` | `01_global_expression_structure_and_coverage.qmd` | One species: gene detection, PCA, Procrustes tests, sample-matching correlations, gene-detection overlap, abundance-dependent gene recovery and retention | `results/<species>/figures/`, `results/<species>/tables/` |
| `scripts/02_figure1.R` | `02_manuscript_figure1.qmd` | Figure 1 (A–F) and the BRB-seq recovery sensitivity figure, from both species' tables | `results/figure1/figures/`, `results/figure1/tables/` |

`00_setup.qmd` (folder setup for the original project layout) is no longer needed; its input checks are done by `00_upstream/03_build_count_matrices.R`.

## Inputs (from `00_upstream`)

`../data/counts/<species>_rnaseq_counts.csv`, `../data/counts/<species>_brbseq_counts.csv` and `../data/samples/<species>_samples.csv`. Samples with `analysed = TRUE` are used. Samples are paired across platforms by `pair_key` (group and replicate, e.g. `C2_R1`); samples present on one platform only are used in the platform-level summaries but not in the paired comparisons (listed in `results/<species>/tables/gene_detection_concordance/unpaired_samples.csv`). Concentrations are the measured concentrations from the sample sheet.

## Packages

tidyverse, patchwork, DESeq2, SummarizedExperiment, vegan, permute, ggrepel, scales, knitr.

Figure 1C: the BRB-seq-only colour was changed from light grey to orange, and its percentage is printed at the end of each bar, so the small (<1%) BRB-seq-only share is visible (requested in co-author review). No values changed.
