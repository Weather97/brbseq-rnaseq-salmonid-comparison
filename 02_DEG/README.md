# 02 Differential expression: BRB-seq vs conventional RNA-seq

Author of the analysis: Francisco da Silva. File names and input/output paths were harmonized for this repository; the analysis code is unchanged (see "Changes from the original scripts").

DESeq2 is run separately for each platform, each exposure group against the reference group, and the two platforms are compared gene by gene.

## Run

From the `02_DEG` folder, after `00_upstream/03_build_count_matrices.R`:

```bash
Rscript scripts/01_lt_deseq2_agreement.R
Rscript scripts/02_lt_deg_concordance.R
Rscript scripts/03_rbt_deseq2_agreement.R
Rscript scripts/04_rbt_deg_concordance.R
```

Each script runs top to bottom (1–2 min each). The scripts do not depend on each other; `02`/`04` repeat the filtering and DESeq2 step of `01`/`03`.

## Scripts

| Script | Was | What it does | Output folder |
|---|---|---|---|
| `scripts/01_lt_deseq2_agreement.R` | `Lake_Trout_Part_2A.R` | Lake trout: expression filter, DESeq2 per platform, gene-level log2FC agreement between platforms | `results/lt/deseq2_agreement/` |
| `scripts/02_lt_deg_concordance.R` | `Lake_Part_2B.R` | Lake trout: DEG calls, DEG overlap (Jaccard), threshold sensitivity, platform-specific genes | `results/lt/deg_concordance/` |
| `scripts/03_rbt_deseq2_agreement.R` | `RBT_Part_2A.R` | Rainbow trout: as 01 | `results/rbt/deseq2_agreement/` |
| `scripts/04_rbt_deg_concordance.R` | `RBT_Part_2B.R` | Rainbow trout: as 02 | `results/rbt/deg_concordance/` |

FDR-based results are in each output folder; the same tables based on unadjusted p-values are in its `Nominal/` subfolder.

## Inputs (from `00_upstream`)

`../data/counts/<species>_rnaseq_counts.csv`, `../data/counts/<species>_brbseq_counts.csv` and `../data/samples/<species>_samples.csv` (`<species>` = `lt` or `rbt`). Only samples with `analysed = TRUE` are used: lake trout C2–C6 (20 fish per platform); rainbow trout solvent control and the five B[a]P groups (24 libraries per platform; water controls not used). Set `DATA_DIR` to read the files from another folder.

## Outputs used by other sections

`results/<species>/deg_concordance/2b_platform_RNAseq_all_fitted_genes.csv` and `2b_platform_BRBseq_all_fitted_genes.csv` (every gene and concentration: log2 fold change, SE, p, adjusted p, base mean, dispersion) are the inputs of `../03_GSEA`.

## Settings

| Step | Setting |
|---|---|
| Reference group | Lake trout: C6 (0.22 µg/L); rainbow trout: solvent control (S) |
| Expression filter | A gene is kept if at least one group, including the reference group, passes: RNA-seq ≥ 5 CPM calculated from counts pooled across the group's replicates; BRB-seq ≥ 2 UMI counts in every replicate. Platforms are compared on the genes that pass on both |
| DESeq2 | `~ condition`; size factors `poscounts`; `independentFiltering = FALSE`, `cooksCutoff = FALSE`; unshrunk log2 fold changes |
| DEG | BH-adjusted p ≤ 0.05 and \|fold change\| ≥ 1.5 |

## Changes from the original scripts

- Inputs: read from the standard count matrices and sample sheets instead of hand-made CSV files; `file.choose()` replaced by the sample sheet. Lake trout RNA-seq samples are named `RNA_C2_R1` instead of `C2R1`.
- Outputs: written to `results/<species>/<analysis>/` instead of `Part_2A`, `Part_2B` and `LT_6PPDQ_Part_2*_C6_reference_results`.
- Lake trout labels: the reference was labelled "SC (0.01% DMSO)"; it is the 0.22 µg/L group (C6) and is now labelled so.
- `04_rbt_deg_concordance.R`: added the line `summary_fdr <- deg_counts %>% mutate(mode=mode)`, which was missing (the lake trout script has it), so the script runs top to bottom.
- Four rainbow trout gene IDs had been converted to dates by Excel in the original input files (`march5`, `march4`, `oct2`, `marc1` → `05-Mar`, …); the standard matrices keep the correct IDs.

Run on the same counts, the harmonized scripts give the same gene sets, DEG calls and counts as the original scripts. DESeq2 dispersion estimates differ in the 4th significant digit for a few genes because the sample columns are in a different order; no DEG call changes.
