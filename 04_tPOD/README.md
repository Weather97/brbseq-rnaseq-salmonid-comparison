# Transcriptomic points of departure (tPODs): BRB-seq vs conventional RNA-seq

Author of the analysis: Junyi Lin.

Code for the tPOD analysis in:

> da Silva F, Alcaraz AJ, Lin J, Roberts C, Borsa J, Hecker M. *Comparative evaluation of highly multiplexed 3′ RNA sequencing and conventional RNA-seq for quantitative hazard assessment in two salmonid species.* (submitted to ACS ES&T Toxicology)

Two early-life-stage exposure studies were sequenced with both platforms from the same RNA:

| Species | Chemical | Concentrations (µg/L, measured) | Reference group |
|---|---|---|---|
| Rainbow trout (*Oncorhynchus mykiss*) | benzo[a]pyrene (B[a]P) | 0.064, 0.22, 1, 5.5, 17 | solvent control |
| Lake trout (*Salvelinus namaycush*) | 6PPD-quinone | 0.58, 1.3, 3.4, 7.6 | 0.22 µg/L |

For each species × platform, gene concentration–response curves are fitted with tcplfit2, and three tPODs are derived from the distribution of gene benchmark concentrations (BMCs).

## Quick start

```bash
# R >= 4.3
Rscript -e 'install.packages(c("tcplfit2","dplyr","tidyr","readr","ggplot2","ragg","systemfonts","patchwork"))'
Rscript -e 'if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager"); BiocManager::install("DESeq2")'

bash run_all.sh                 # about 6 min on 2 cores
TCPL_CORES=8 bash run_all.sh    # faster
```

The two scripts can also be run on their own from this folder, in the order below.

## Folder layout

```
annotation/   DAVID gene-name conversions (figure labels only)
scripts/      the two analysis scripts
results/      tables
figures/      figures (PDF, PNG, TIFF 600 dpi)
input/, logs/ created when the scripts run
```

## Scripts and outputs

| Step | Script | Output | Manuscript item |
|---|---|---|---|
| 1 | `scripts/01_tpod_tcplfit2.R` | `results/main/tPOD_summary.csv`, `tPOD_ratio_BRB_over_RNA.csv`, `genes_per_step.csv`, `gene_bmc_kept.csv`, `gene_overlap.csv` | Table 1 and the gene counts and tPOD values in the text |
| | | `figures/main/tPOD_distribution_combined` | Figure 4 (A rainbow trout, B lake trout) |
| 2 | `scripts/02_si_unique_genes.R` | `results/si_unique_genes/table_S2_unique_genes.csv` | Table S2 |
| | | `results/si_unique_genes/gene_level_agreement.csv`, `figures/si/figure_S6_bmc_agreement` | Figure S6 (BMC ratio, Spearman ρ, Bland–Altman) |
| | | `figures/si/figure_S7_unique_gene_trends`, `figures/si/figure_S8_example_responses` | Figures S7–S8 |

Step 1 also writes every fit (`tcplfit2_all_fits.csv`), the DESeq2 results (`deseq2_vs_reference.csv.gz`) and the settings with package versions (`settings_and_sessionInfo.txt`).

## Settings

| Step | Setting |
|---|---|
| Expression filter (same as the differential expression analysis) | A gene is kept if at least one group, including the reference group, passes: RNA-seq ≥ 5 CPM calculated from counts pooled across the group's replicates; BRB-seq ≥ 2 UMI counts in every replicate. |
| DESeq2 prefilter | `~ group`, each concentration vs reference; size factors `poscounts`; `independentFiltering = FALSE`, `cooksCutoff = FALSE`. A gene is fitted if BH-adjusted p ≤ 0.05 and ≥ 1.5-fold at ≥ 1 concentration. |
| Response | log2(DESeq2-normalized count + 1) minus the reference-group mean, per sample |
| tcplfit2 models | cnst, hill, poly1, poly2 (monotonic), pow, exp2, exp3, exp4; best by AIC; `errfun = "dt4"` |
| Benchmark response | 1 pooled within-group SD (also the hit-call cutoff) |
| BMC filters | hit call ≥ 0.9; BMCU/BMCL < 40; lowest tested concentration ÷ 10 ≤ BMC ≤ highest tested concentration |
| tPODs | tPOD₁₀th = 10th percentile of BMCs; tPOD₂₀ = median of the 20 lowest BMCs; tPOD_mode = first peak of the log10-BMC kernel density (peaks below 1% of the maximum ignored) |

## Software

Results were produced with R 4.6.1 (macOS, Apple silicon), tcplfit2 0.1.9, DESeq2 1.52.0, dplyr 1.2.1, ggplot2 4.0.4 and patchwork; full package versions are in `results/main/settings_and_sessionInfo.txt`. Other versions may change results slightly.

## Data

Raw reads: BRB-seq, NCBI BioProject PRJNA1566741; conventional RNA-seq, PRJNA1288517 (lake trout) and PRJNA1000951 (rainbow trout).

The count matrices are not included in this repository. They are made from the raw reads with `../00_upstream`; its last step, `03_build_count_matrices.R`, writes the files this analysis reads: `../data/counts/<species>_<platform>_counts.csv` and `../data/samples/<species>_samples.csv`. Step 1 of `scripts/01_tpod_tcplfit2.R` keeps the samples marked `analysed` and writes one count file and one sample sheet per data set to `input/`. Set `DATA_DIR` to read the data from another folder.

## References

- Sheffield T, et al. 2022. tcplfit2: an R-language general purpose concentration–response modeling package. *Bioinformatics* 38:1157–1158.
- Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550.
- National Toxicology Program. 2018. NTP Research Report on National Toxicology Program Approach to Genomic Dose-Response Modeling. RR-5.

## Contact

Junyi Lin, Toxicology Centre, University of Saskatchewan: jul252@usask.ca
