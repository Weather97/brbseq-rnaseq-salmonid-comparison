#!/usr/bin/env Rscript
# =============================================================================
# 00_prepare_input_from_deseq2.R  (optional helper)
# Writes the input table that script 01 expects, from a fitted DESeq2 object.
# Run once per species x platform, then list the output files in config.R.
#
# What the table contains: one row per gene per contrast, with columns
#   gene_id, dose, lfc, se, pvalue, padj, baseMean, dispersion
# taken from DESeq2::results() for each contrast "<level> vs <reference>".
# The fold changes are the UNSHRUNKEN maximum-likelihood estimates (do not use
# lfcShrink() here; the pipeline ranks genes by lfc / se, the Wald statistic).
#
# Before running:
#   - fit DESeq2 as usual (apply your low-count filter, then DESeq()) and save
#     the object with saveRDS(dds, "my_dds.rds")
#   - make sure rownames(dds) are NCBI gene identifiers (LOC names, Gene IDs or
#     NCBI gene symbols); Ensembl IDs must be converted first
#   - edit section 1 below
#
# HOW TO RUN: edit section 1, then click "Source" in RStudio/Positron
# (or in a terminal: Rscript "<path to>/00_prepare_input_from_deseq2.R").
# =============================================================================

## ---- 1. Edit these ------------------------------------------------------------
DDS_FILE  <- "path/to/my_dds.rds"   # saved DESeqDataSet, after DESeq()
FACTOR    <- "dose"                 # column of colData(dds) holding the groups
REFERENCE <- "control"              # reference group every contrast is compared to
LEVELS    <- NULL                   # groups to compare with REFERENCE; NULL = all other levels
OUT_FILE  <- "path/to/species_platform_deseq2_results.csv"


## ---- 2. Function (no need to edit) ---------------------------------------------
export_deseq2_for_gsea <- function(dds, factor, reference, levels = NULL) {
  suppressPackageStartupMessages({ library(DESeq2); library(data.table) })
  if (!factor %in% names(colData(dds))) stop("'", factor, "' is not a column of colData(dds)")
  all_levels <- unique(as.character(colData(dds)[[factor]]))
  if (!reference %in% all_levels) stop("reference '", reference, "' not found; levels: ", paste(all_levels, collapse = ", "))
  if (is.null(levels)) levels <- setdiff(all_levels, reference)
  if (is.null(mcols(dds)$dispGeneEst)) stop("dds has not been fitted: run DESeq(dds) first")
  disp <- dispersions(dds)                       # final (shrunken) dispersions used in the Wald test
  out <- rbindlist(lapply(levels, function(lv) {
    res <- results(dds, contrast = c(factor, lv, reference))   # unshrunken Wald results
    data.table(gene_id    = rownames(res),
               dose       = lv,
               lfc        = res$log2FoldChange,
               se         = res$lfcSE,
               pvalue     = res$pvalue,
               padj       = res$padj,
               baseMean   = res$baseMean,
               dispersion = disp)
  }))
  out
}


## ---- 3. Run ------------------------------------------------------------------------
if (sys.nframe() == 0L || interactive()) {      # skipped when this file is source()d for the function only
  if (!file.exists(DDS_FILE)) stop("Edit section 1 first: DDS_FILE not found (", DDS_FILE, ")")
  dds <- readRDS(DDS_FILE)
  tab <- export_deseq2_for_gsea(dds, FACTOR, REFERENCE, LEVELS)
  data.table::fwrite(tab, OUT_FILE)
  message("Wrote ", nrow(tab), " rows (", length(unique(tab$dose)), " contrasts) to ", OUT_FILE,
          "\nList this file in config.R (SPECIES$...$files) and the contrasts in dose_order: ",
          paste(unique(tab$dose), collapse = ", "))
}
