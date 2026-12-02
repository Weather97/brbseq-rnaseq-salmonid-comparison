#!/usr/bin/env Rscript
# =============================================================================
# 02_followup_analyses.R
# Follow-up summaries of the platform comparison. Run after script 01; reads its
# tables (OUTPUT_DIR/tables) plus the input DESeq2 tables, and writes one CSV per
# analysis to OUTPUT_DIR/followup. All settings are in config.R.
#
#   A. Recovery: share of reference-platform (RNA-seq) enriched gene sets that the
#      evaluated platform (BRB-seq) also finds, overall and for strong sets
#   B. Platform-unique gene sets: direction and strength on the other platform
#   C. Response strength vs agreement: DEG count per contrast vs NES correlation
#   D. Precision gap: ratio of DESeq2 standard errors between platforms
#   E. P-value check: share of gene sets with raw p < 0.05 (5% expected with no effect)
#   F. Recurring vs sporadic reference-only KEGG pathways      (config: RECURRING_SPECIES)
#   G. One pathway examined gene by gene                       (config: FOLLOWUP_PATHWAY)
#   H. Pathways from an earlier publication, both platforms    (config: PUBLISHED_PATHWAYS)
#   I. Sensitivity of the overlap to the enrichment cutoff
#   J. Ranking-metric comparison
#   K. DESeq2 standard errors vs the two-group approximation   (config: SE_CHECK)
# Sections F, G, H and K are study-specific and are skipped when their setting
# in config.R is NULL.
#
# HOW TO RUN
#   1. Edit config.R (in the 03_GSEA folder): the only file you change.
#   2. Open this script in RStudio or Positron and click "Source"
#      (Ctrl+Shift+S on Windows, Cmd+Shift+S on Mac). Nothing else to set up.
#      Or from a terminal:  Rscript "<path to>/03_GSEA/scripts/02_followup_analyses.R"
#   Run the scripts in order: 01, then 02, then 03.
# =============================================================================

## ---- 0. Find the analysis folder and load config.R (no need to edit) ----------
# The script works out where it is saved, so it runs from anywhere: the Source
# button in RStudio/Positron, line by line (Ctrl+Enter), or Rscript in a terminal.
.find_analysis_dir <- function() {
  here <- character(0)
  # (a) run with Rscript <file>
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) here <- c(here, dirname(normalizePath(f)))
  # (b) run with source() or the Source button; RStudio and Positron wrap
  #     source() in their own function, so every call frame is checked
  for (fr in rev(sys.frames())) {
    v <- tryCatch(get0("ofile", envir = fr, inherits = FALSE), error = function(e) NULL)
    if (is.character(v) && length(v) == 1L && file.exists(v)) { here <- c(here, dirname(normalizePath(v))); break }
  }
  # (c) run line by line in RStudio/Positron: use the file open in the editor
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (length(p) == 1L && nzchar(p)) here <- c(here, dirname(normalizePath(p)))
  }
  cand <- c(Sys.getenv("GSEA_DIR"), here, file.path(here, ".."),
            getwd(), file.path(getwd(), ".."), file.path(getwd(), "03_GSEA"))
  for (d in cand[nzchar(cand)]) {
    d <- normalizePath(path.expand(d), mustWork = FALSE)
    if (file.exists(file.path(d, "config.R")) && file.exists(file.path(d, "scripts", "utils.R"))) return(d)
  }
  stop("Can't tell where this script is saved, so config.R can't be found.
",
       "Open the script in RStudio or Positron and click 'Source', or run in a terminal:
",
       "  Rscript \"<path to>/03_GSEA/scripts/02_followup_analyses.R\"
",
       "If that still fails, run this once and try again:
",
       "  Sys.setenv(GSEA_DIR = \"<path to>/03_GSEA\")", call. = FALSE)
}
.analysis_dir <- .find_analysis_dir()
source(file.path(.analysis_dir, "scripts", "utils.R"))
load_config(.analysis_dir)

suppressPackageStartupMessages(library(data.table))
dir.create(FOLLOWUP_DIR, recursive = TRUE, showWarnings = FALSE)
save <- function(x, name) { fwrite(x, file.path(FOLLOWUP_DIR, name)); cat("\n==", name, "\n"); print(x) }
pct  <- function(x) round(100 * x, 1)
DOSES <- lapply(SPECIES, `[[`, "dose_order")
ord_dose <- function(dt) {
  dt[, dose := factor(dose, levels = unique(unlist(DOSES)))]
  setorderv(dt, intersect(c("species", "database", "dose"), names(dt)))
  dt
}

for (f in c("01_gsea_results_all.csv.gz", "02_platform_pathway_pairs.csv.gz", "03_platform_concordance.csv"))
  if (!file.exists(file.path(TAB_DIR, f))) stop_clean(f, " not found in ", TAB_DIR, ". Run script 01 first.")
R    <- fread(file.path(TAB_DIR, "01_gsea_results_all.csv.gz"))
PAIR <- fread(file.path(TAB_DIR, "02_platform_pathway_pairs.csv.gz"))
CONC <- fread(file.path(TAB_DIR, "03_platform_concordance.csv"))
R[, enriched := padj < ALPHA & abs(NES) >= NES_MIN]
W <- PAIR[metric == PRIMARY_METRIC & universe == "own"]   # primary metric, each platform's own genes

# Input DESeq2 tables (padj also needed here for DEG counts)
INPUT <- lapply(setNames(names(SPECIES), names(SPECIES)), function(sp)
  list(RNA = read_platform_table(sp, "RNA-seq", c("gene_id", "dose", "lfc", "se", "pvalue", "padj")),
       BRB = read_platform_table(sp, "BRB-seq", c("gene_id", "dose", "lfc", "se", "pvalue", "padj"))))


## ---- A. Recovery of reference-platform gene sets ---------------------------------
# Of the sets enriched in RNA-seq, the share also enriched in BRB-seq in the same
# direction; also for strong RNA-seq sets (|NES| >= NES_STRONG), and the share
# that at least points the same way in BRB-seq.
A <- W[sig_RNA == TRUE, .(
  rna_enriched        = .N,
  recovered           = sum(sig_BRB & same_dir),
  recovery_pct        = pct(mean(sig_BRB & same_dir)),
  rna_strong          = sum(abs(NES_RNA) >= NES_STRONG),
  strong_recovery_pct = pct(mean((sig_BRB & same_dir)[abs(NES_RNA) >= NES_STRONG])),
  same_direction_pct  = pct(mean(same_dir))
), by = .(species, database, dose)]
save(ord_dose(A), "A_recovery_of_rnaseq_pathways.csv")


## ---- B. Platform-unique gene sets ------------------------------------------------
# Sets enriched on one platform only: how often they point the same way on the
# other platform, and how strong they are there (median |NES|).
B <- rbind(
  W[class == "RNA-seq only", .(unique_to = "RNA-seq", n = .N,
      same_direction_on_other_pct = pct(mean(same_dir)),
      median_absNES_on_other = round(median(abs(NES_BRB)), 2)), by = .(species, database)],
  W[class == "BRB-seq only", .(unique_to = "BRB-seq", n = .N,
      same_direction_on_other_pct = pct(mean(same_dir)),
      median_absNES_on_other = round(median(abs(NES_RNA)), 2)), by = .(species, database)])
save(B[order(species, database, unique_to)], "B_platform_unique_pathways.csv")
B_opp <- merge(W[class == "Both, opposite direction", .(opposite_direction = .N), by = .(species, database)],
               W[sig_RNA | sig_BRB, .(enriched_either = .N), by = .(species, database)],
               by = c("species", "database"), all.y = TRUE)
B_opp[is.na(opposite_direction), opposite_direction := 0L]
save(B_opp, "B_opposite_direction_counts.csv")


## ---- C/D. Response strength and precision gap ----------------------------------------
# Response strength = number of RNA-seq DEGs per contrast (padj < DEG_PADJ and
# |log2FC| >= DEG_LFC). Precision gap = median BRB-seq SE / median RNA-seq SE.
dq <- rbindlist(lapply(names(SPECIES), function(sp) {
  r <- INPUT[[sp]]$RNA; b <- INPUT[[sp]]$BRB
  rbindlist(lapply(DOSES[[sp]], function(d) {
    rr <- r[dose == d]; bb <- b[dose == d]
    m <- merge(rr, bb, by = "gene_id", suffixes = c("_r", "_b"))
    data.table(species = sp, dose = d,
               DEG_RNA = sum(rr$padj < DEG_PADJ & abs(rr$lfc) >= DEG_LFC, na.rm = TRUE),
               DEG_BRB = sum(bb$padj < DEG_PADJ & abs(bb$lfc) >= DEG_LFC, na.rm = TRUE),
               median_SE_RNA = median(rr$se), median_SE_BRB = median(bb$se),
               gene_lfc_r = cor(m$lfc_r, m$lfc_b))
  }))
}))
dq[, SE_ratio_BRB_RNA := round(median_SE_BRB / median_SE_RNA, 2)]
nes_r <- dcast(CONC[metric == PRIMARY_METRIC & universe == "own"], species + dose ~ database, value.var = "NES_pearson")
setnames(nes_r, intersect(c("GO_BP", "KEGG"), names(nes_r)), paste0("NES_r_", intersect(c("GO_BP", "KEGG"), names(nes_r))))
C <- merge(dq, nes_r, by = c("species", "dose"))
save(ord_dose(C)[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], "C_response_strength_vs_agreement.csv")
C_test <- rbindlist(lapply(grep("^NES_r_", names(C), value = TRUE), function(v) {
  ct <- suppressWarnings(cor.test(log10(C$DEG_RNA + 1), C[[v]], method = "spearman"))
  data.table(measure = v, spearman_rho = round(ct$estimate, 2), p_value = signif(ct$p.value, 2), n_contrasts = nrow(C))
}))
save(C_test, "C_spearman_DEGs_vs_agreement.csv")
D <- C[, .(SE_ratio_median = round(median(SE_ratio_BRB_RNA), 2),
           SE_ratio_range = paste(range(SE_ratio_BRB_RNA), collapse = "-")), by = species]
save(D, "D_precision_gap_SE_ratio.csv")


## ---- E. P-value check ------------------------------------------------------------------
# With no real effect, about 5% of gene sets should reach raw p < 0.05. Much
# higher values at contrasts with few DEGs suggest anti-conservative p-values
# (preranked GSEA permutes genes, not samples).
E <- R[metric == PRIMARY_METRIC & universe == "own", .(pct_sets_raw_p_lt_0.05 = pct(mean(pval < 0.05))),
       by = .(species, database, platform, dose)]
E <- dcast(E, species + database + dose ~ platform, value.var = "pct_sets_raw_p_lt_0.05")
save(ord_dose(E), "E_pvalue_inflation.csv")


## ---- F. Recurring vs sporadic reference-only KEGG pathways ---------------------------------
# For one species: KEGG pathways enriched in RNA-seq at one or more contrasts but
# never in BRB-seq, with the number of contrasts and the mean NES on each platform.
if (!is.null(RECURRING_SPECIES) && "KEGG" %in% R$database) {
  rb <- R[metric == PRIMARY_METRIC & universe == "own" & species == RECURRING_SPECIES & database == "KEGG"]
  F <- rb[, .(doses_enriched_RNA = sum(enriched[platform == "RNA-seq"]),
              doses_enriched_BRB = sum(enriched[platform == "BRB-seq"]),
              mean_NES_RNA = round(mean(NES[platform == "RNA-seq"]), 2),
              mean_NES_BRB = round(mean(NES[platform == "BRB-seq"]), 2)), by = .(pathway, name)]
  F <- F[doses_enriched_RNA >= 1 & doses_enriched_BRB == 0][order(-doses_enriched_RNA, -abs(mean_NES_RNA))]
  F[, sign_agrees := sign(mean_NES_RNA) == sign(mean_NES_BRB)]
  save(F, "F_kegg_rnaseq_only_by_dose_count.csv")
  # values for a chosen list of pathways (counts every contrast enriched in RNA-seq)
  if (length(RECURRING_SHOW)) {
    F2 <- rb[name %in% RECURRING_SHOW, .(doses_enriched_RNA = sum(enriched[platform == "RNA-seq"]),
                                         mean_NES_RNA = round(mean(NES[platform == "RNA-seq"]), 2),
                                         mean_NES_BRB = round(mean(NES[platform == "BRB-seq"]), 2)), by = name]
    save(F2[match(RECURRING_SHOW, name)][!is.na(name)], "F2_recurring_vs_sporadic_selected.csv")
  }
}


## ---- G. One pathway examined gene by gene -------------------------------------------------
# For each contrast: median log2FC of the pathway's genes on each platform and
# the gene-level correlation between platforms. A uniform shift on one platform
# with a high gene-level correlation points to a technical (e.g. normalization)
# difference rather than a different biological response.
if (!is.null(FOLLOWUP_PATHWAY)) {
  fp <- FOLLOWUP_PATHWAY
  gmt_file <- file.path(ANNOTATION_DIR, sprintf("%s_%s_entrez.gmt", fp$species, fp$database))
  gmt <- strsplit(readLines(gmt_file), "\t")
  hit <- which(vapply(gmt, `[`, "", 2) == fp$name)
  if (!length(hit)) stop_clean("FOLLOWUP_PATHWAY: '", fp$name, "' not found in ", basename(gmt_file))
  ids <- gmt[[hit[1]]][-(1:2)]                       # NCBI Gene IDs
  # baseMean (expression level) is added when the input tables have it
  cols <- c("gene_id", "dose", "lfc", "se", "pvalue")
  rd <- function(p) tryCatch(read_platform_table(fp$species, p, c(cols, "baseMean")),
                             error = function(e) read_platform_table(fp$species, p, cols))
  r <- rd("RNA-seq"); b <- rd("BRB-seq")
  in_set <- function(x) sub("^LOC", "", x) %in% ids  # input IDs given as LOC names or Gene IDs
  G <- rbindlist(lapply(DOSES[[fp$species]], function(d) {
    m <- merge(r[dose == d & in_set(gene_id)], b[dose == d], by = "gene_id", suffixes = c("_r", "_b"))
    out <- data.table(pathway = fp$name, dose = d, genes = nrow(m),
                      median_lfc_RNA = round(median(m$lfc_r), 3), median_lfc_BRB = round(median(m$lfc_b), 3),
                      gene_lfc_correlation = round(cor(m$lfc_r, m$lfc_b), 2))
    if ("baseMean_r" %in% names(m))
      out[, `:=`(median_baseMean_RNA = round(median(m$baseMean_r)), median_baseMean_BRB = round(median(m$baseMean_b)))]
    out
  }))
  save(G, "G_followup_pathway.csv")
}


## ---- H. Pathways from an earlier publication, on both platforms -----------------------------
# NES per contrast and platform; * = enriched (padj < ALPHA and |NES| >= NES_MIN).
if (!is.null(PUBLISHED_PATHWAYS)) {
  pp <- PUBLISHED_PATHWAYS
  H <- R[metric == PRIMARY_METRIC & universe == "own" & species == pp$species & database == pp$database & name %in% pp$names]
  missing <- setdiff(pp$names, H$name)
  if (length(missing)) message("PUBLISHED_PATHWAYS not found (renamed in KEGG/GO?): ", paste(missing, collapse = "; "))
  H[, cell := sprintf("%+.2f%s", NES, ifelse(enriched, "*", ""))]
  H <- dcast(H, name ~ dose + platform, value.var = "cell")
  setcolorder(H, c("name", intersect(unlist(lapply(DOSES[[pp$species]], function(d) paste0(d, c("_RNA-seq", "_BRB-seq")))), names(H))))
  save(H[match(intersect(pp$names, H$name), name)], "H_published_pathways.csv")
}


## ---- I. Sensitivity to the enrichment cutoff -----------------------------------------------
# Jaccard overlap (range over contrasts) and opposite-direction calls for several
# padj and |NES| cutoffs.
I <- rbindlist(lapply(list(c(0.01, 0), c(0.05, 0), c(0.25, 0), c(0.05, 1), c(ALPHA, NES_MIN)), function(cut) {
  x <- copy(W)
  x[, `:=`(b = padj_BRB < cut[1] & abs(NES_BRB) >= cut[2], r = padj_RNA < cut[1] & abs(NES_RNA) >= cut[2])]
  x[, .(jaccard = sum(b & r & same_dir) / max(sum(b | r), 1), opposite = sum(b & r & !same_dir)),
    by = .(species, database, dose)][
    , .(padj_cut = cut[1], absNES_cut = cut[2],
        jaccard_min = round(min(jaccard), 2), jaccard_max = round(max(jaccard), 2),
        opposite_total = sum(opposite)), by = .(species, database)]
}))
save(unique(I), "I_cutoff_sensitivity.csv")


## ---- J. Ranking-metric comparison ----------------------------------------------------------
# Only when more than one ranking metric was run (METRICS in config.R).
if (uniqueN(CONC$metric) > 1) {
J <- CONC[universe == "own", .(enriched_RNA_total = sum(sig_RNA), enriched_BRB_total = sum(sig_BRB),
                               mean_NES_r = round(mean(NES_pearson), 2), mean_jaccard = round(mean(jaccard, na.rm = TRUE), 2)),
          by = .(species, database, metric)]
save(J, "J_ranking_metric_comparison.csv")
} else message("Skipping J: only one ranking metric was run.")


## ---- K. DESeq2 standard errors vs the two-group approximation -------------------------------
# For a contrast with n samples per group: SE(log2FC) ~ sqrt(2 * (1/baseMean + dispersion) / n) / ln(2).
# Also confirms the inputs are unshrunken Wald results (log2FC/SE reproduces DESeq2's p-values).
if (!is.null(SE_CHECK)) {
  K <- rbindlist(lapply(c("RNA-seq", "BRB-seq"), function(p) {
    d <- read_platform_table(SE_CHECK$species, p, c("gene_id", "dose", "lfc", "se", "pvalue", "baseMean", "dispersion"))
    d <- d[dose == SE_CHECK$dose]
    approx <- sqrt(2 * (1 / d$baseMean + d$dispersion) / SE_CHECK$n_per_group) / log(2)
    data.table(platform = p, median_ratio_approx_to_reported = round(median(approx / d$se), 3),
               wald_reproduces_pvalue_maxdiff = signif(max(abs(2 * pnorm(-abs(d$lfc / d$se)) - d$pvalue)), 2))
  }))
  save(K, "K_deseq2_se_check.csv")
}

writeLines(capture.output(sessionInfo()), file.path(FOLLOWUP_DIR, "sessionInfo.txt"))
msg("done. Tables in ", FOLLOWUP_DIR)
