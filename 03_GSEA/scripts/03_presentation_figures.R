#!/usr/bin/env Rscript
# =============================================================================
# 03_presentation_figures.R
# Figures used in the presentation (and suitable for a manuscript), written to
# OUTPUT_DIR/figures/presentation. Run after scripts 01 and 02. Settings: config.R.
#
#   scatter_<species>.png             NES, BRB-seq vs RNA-seq, one panel per database x contrast
#   go_top_<species>.png              the 16 GO BP terms with the smallest padj, both platforms
#   deg_vs_agreement.png              response strength (RNA-seq DEGs) vs NES correlation
#   metric_comparison.png             enriched GO BP terms per ranking metric (needs >1 metric)
#   overlap_<species>_<db>.png        enriched sets per contrast: both platforms / one platform only
#   pathways_<species>.png            NES of selected pathways at one contrast (config: SELECTED_PATHWAYS)
#   followup_pathway_lfc.png          median log2FC of one pathway's genes (config: FOLLOWUP_PATHWAY)
#   recurring_pathways.png            RNA-seq-only KEGG pathways, mean NES (config: RECURRING_SPECIES)
#   pvalue_check.png                  % of GO BP sets with raw p < 0.05 per contrast
#   recovery.png                      % of RNA-seq-enriched sets also enriched in BRB-seq (table A)
#   platform_only_sets.png            sets enriched on one platform only: NES on the other (table B)
#   se_ratio.png                      gene-level standard errors, BRB-seq / RNA-seq (table D)
#   published_pathways.png            pathways from an earlier paper (config: PUBLISHED_PATHWAYS)
#   shared_genes_sensitivity.png      agreement with all genes vs genes measured on both platforms
#   cutoff_sensitivity.png            overlap of enriched sets across padj and |NES| cutoffs
# README.md has a figure guide: which question each figure answers.
# Each chart's numbers are also written next to it as a .csv file.
#
# HOW TO RUN
#   1. Edit config.R (in the 03_GSEA folder): the only file you change.
#   2. Open this script in RStudio or Positron and click "Source"
#      (Ctrl+Shift+S on Windows, Cmd+Shift+S on Mac). Nothing else to set up.
#      Or from a terminal:  Rscript "<path to>/03_GSEA/scripts/03_presentation_figures.R"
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
       "  Rscript \"<path to>/03_GSEA/scripts/03_presentation_figures.R\"
",
       "If that still fails, run this once and try again:
",
       "  Sys.setenv(GSEA_DIR = \"<path to>/03_GSEA\")", call. = FALSE)
}
.analysis_dir <- .find_analysis_dir()
source(file.path(.analysis_dir, "scripts", "utils.R"))
load_config(.analysis_dir)

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
O <- file.path(FIG_DIR, "presentation")
dir.create(O, recursive = TRUE, showWarnings = FALSE)

W <- fread(file.path(TAB_DIR, "02_platform_pathway_pairs.csv.gz"))[metric == PRIMARY_METRIC & universe == "own"]
cls <- c("Both, same direction" = "#1F4E79", "RNA-seq only" = "#0072B2", "BRB-seq only" = "#E69F00",
         "Both, opposite direction" = "#C0392B", "Neither" = "grey82")
th <- theme_bw(base_size = 15, base_family = "sans") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey93"),
        strip.background = element_rect(fill = "#EEF3F8", colour = "grey70"),
        strip.text = element_text(colour = "#1F4E79", face = "bold"),
        legend.position = "bottom", legend.text = element_text(size = 13), legend.title = element_blank(),
        plot.margin = margin(4, 8, 2, 4))
dose_factor <- function(x, sp) factor(x, levels = SPECIES[[sp]]$dose_order,
                                      labels = SPECIES[[sp]]$dose_label[SPECIES[[sp]]$dose_order])

## ---- 1. NES scatter, BRB-seq vs RNA-seq ----------------------------------------------
# Points coloured by where each gene set is enriched; dashed line = equal NES;
# r = Pearson correlation of NES across all gene sets in the panel.
for (sp in names(SPECIES)) {
  x <- W[species == sp]
  x[, dose := dose_factor(dose, sp)]
  x[, database := factor(database, levels = c("GO_BP", "KEGG"), labels = c("GO BP", "KEGG"))]
  x[, class := factor(class, levels = names(cls))]; setorder(x, -class)
  r <- x[, .(r = sprintf("r = %.2f", cor(NES_BRB, NES_RNA))), by = .(database, dose)]
  p <- ggplot(x, aes(NES_RNA, NES_BRB)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = .3) + geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
    geom_abline(linetype = 2, colour = "grey45", linewidth = .4) +
    geom_point(aes(colour = class), size = 1.1, alpha = .85) +
    geom_label(data = r, aes(x = -Inf, y = Inf, label = r), hjust = -.08, vjust = 1.25, size = 4.6,
               fontface = "bold", linewidth = 0, fill = "white", colour = "#1F4E79") +
    scale_colour_manual(values = cls, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
    facet_grid(database ~ dose) + coord_cartesian(xlim = c(-3.6, 3.6), ylim = c(-3.6, 3.6)) +
    scale_x_continuous(breaks = c(-2, 0, 2)) + scale_y_continuous(breaks = c(-2, 0, 2)) +
    labs(x = "NES, conventional RNA-seq", y = "NES, BRB-seq") + th
  ggsave(file.path(O, sprintf("scatter_%s.png", sp)), p,
         width = 1.9 * length(SPECIES[[sp]]$dose_order) + 2, height = 5.1, dpi = 220)
}

## ---- 2. Top GO BP terms on both platforms --------------------------------------------
# The 16 terms with the smallest padj on either platform; filled = enriched.
if (file.exists(file.path(TAB_DIR, "01_gsea_results_all.csv.gz"))) {
  R <- fread(file.path(TAB_DIR, "01_gsea_results_all.csv.gz"))[metric == PRIMARY_METRIC & universe == "own" & database == "GO_BP"]
  for (sp in intersect(names(SPECIES), unique(R$species))) {
    y <- R[species == sp]; top <- y[, .(m = min(padj)), by = .(pathway, name)][order(m)][1:min(16, .N)]
    y <- y[pathway %in% top$pathway]; y[, name := factor(name, levels = rev(top$name))]
    y[, dose := dose_factor(dose, sp)]; lim <- max(abs(y$NES))
    p <- ggplot(y, aes(dose, name)) +
      geom_point(aes(colour = NES, size = pmin(-log10(padj), 10), shape = padj < ALPHA & abs(NES) >= NES_MIN)) +
      scale_colour_gradient2(low = "#2166ac", mid = "grey92", high = "#b2182b", limits = c(-lim, lim)) +
      scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), name = paste0("Enriched\n(", sub(", ", ",\n", SIG_LABEL), ")")) +
      scale_size_continuous(range = c(1, 5.5), name = "-log10 padj") +
      facet_wrap(~platform) + labs(x = NULL, y = NULL) + th +
      theme(legend.position = "right", legend.title = element_text(size = 12), legend.text = element_text(size = 11),
            axis.text.x = element_text(angle = 30, hjust = 1), axis.text.y = element_text(size = 12.5))
    ggsave(file.path(O, sprintf("go_top_%s.png", sp)), p, width = 12, height = 5.6, dpi = 200)
  }
}

## ---- 3. Response strength vs platform agreement --------------------------------------
# Uses table C from script 02. x = RNA-seq DEGs per contrast (log scale), y = NES
# correlation between platforms (GO BP); one point per contrast.
cfile <- file.path(FOLLOWUP_DIR, "C_response_strength_vs_agreement.csv")
if (file.exists(cfile) && "NES_r_GO_BP" %in% names(fread(cfile, nrows = 1))) {
  C <- fread(cfile)
  C[, sp := factor(species, levels = names(SPECIES), labels = vapply(SPECIES, `[[`, "", "label"))]
  C[, lab := mapply(function(s, d) sub(" \\(.*", "", SPECIES[[s]]$dose_label[[d]]), species, dose)]
  pal <- setNames(c("#1F4E79", "#E69F00", "#2a9d8f", "#7b3294")[seq_along(SPECIES)], vapply(SPECIES, `[[`, "", "label"))
  rcols <- intersect(c("NES_r_GO_BP", "NES_r_KEGG"), names(C))
  C <- melt(C, id.vars = c("sp", "lab", "DEG_RNA"), measure.vars = rcols, variable.name = "database", value.name = "NES_r")
  C[, database := factor(sub("NES_r_", "", database), levels = c("GO_BP", "KEGG"), labels = c("GO BP", "KEGG"))]
  p <- ggplot(C, aes(DEG_RNA + 1, NES_r, colour = sp, shape = sp)) +
    geom_point(size = 4.2) +
    geom_text(aes(label = lab), nudge_x = 0.12, hjust = 0, size = 4.3, show.legend = FALSE, colour = "grey25") +
    scale_x_log10(breaks = c(1, 10, 100, 1000, 10000), labels = c("1", "10", "100", "1,000", "10,000"), limits = c(1, 20000)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .2)) +
    scale_colour_manual(values = pal, name = NULL) + scale_shape_manual(values = c(16, 18, 17, 15)[seq_along(SPECIES)], name = NULL) +
    facet_wrap(~database) +
    labs(x = "RNA-seq DEGs + 1 (log scale)", y = "NES correlation\n(BRB-seq vs RNA-seq)") +
    theme_bw(base_size = 15) + theme(panel.grid.minor = element_blank(), legend.position = "bottom", legend.text = element_text(size = 13),
                                     strip.background = element_rect(fill = "#EEF3F8", colour = "grey70"),
                                     strip.text = element_text(colour = "#1F4E79", face = "bold"))
  ggsave(file.path(O, "deg_vs_agreement.png"), p, width = 10, height = 4.6, dpi = 220)
} else message("Skipping deg_vs_agreement.png: run script 02 first (needs GO_BP results).")

## ---- 4. Shared helpers for the bar charts --------------------------------------------
pf_col <- c("RNA-seq" = "#0072B2", "BRB-seq" = "#E69F00")
thb <- theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 13),
        strip.background = element_rect(fill = "#EEF3F8", colour = "grey70"),
        strip.text = element_text(colour = "#1F4E79", face = "bold"))
save_chart <- function(p, data, name, w, h) {          # figure + the numbers behind it
  ggsave(file.path(O, paste0(name, ".png")), p, width = w, height = h, dpi = 220)
  fwrite(data, file.path(O, paste0(name, ".csv")))
}
# horizontal paired bars, RNA-seq vs BRB-seq; d needs columns label, platform, value
paired_hbar <- function(d, xlab, xlim = NULL) {
  d[, platform := factor(platform, levels = c("RNA-seq", "BRB-seq"))]   # BRB-seq drawn above RNA-seq
  p <- ggplot(d, aes(value, label, fill = platform)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.4) +
    scale_fill_manual(values = pf_col, breaks = c("BRB-seq", "RNA-seq")) +
    labs(x = xlab, y = NULL) + thb + theme(axis.text.y = element_text(size = 13))
  if (!is.null(xlim)) p <- p + coord_cartesian(xlim = xlim)
  p
}
sp_lab <- function(sp) SPECIES[[sp]]$label
`%||%` <- function(a, b) if (is.null(a)) b else a

## ---- 5. Ranking metric comparison (enriched GO BP terms per metric) -------------------
jfile <- file.path(FOLLOWUP_DIR, "J_ranking_metric_comparison.csv")
if (file.exists(jfile)) {
  J <- fread(jfile)[database == "GO_BP"]
  mlab <- c(raw_lfc = "Raw log2FC", shrunk_lfc = "Shrunken", signed_logp = "Signed p", wald = "Wald")
  J <- melt(J, id.vars = c("species", "metric"), measure.vars = c("enriched_RNA_total", "enriched_BRB_total"),
            variable.name = "platform", value.name = "enriched")
  J[, platform := factor(ifelse(platform == "enriched_RNA_total", "RNA-seq", "BRB-seq"), levels = c("RNA-seq", "BRB-seq"))]
  J[, metric := factor(mlab[metric], levels = mlab[intersect(names(mlab), unique(metric))])]
  J[, species := factor(species, levels = names(SPECIES), labels = vapply(SPECIES, `[[`, "", "label"))]
  p <- ggplot(J, aes(metric, enriched, fill = platform)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_text(aes(label = format(enriched, big.mark = ",")), position = position_dodge(width = 0.8), vjust = -0.3, size = 3.6) +
    facet_wrap(~species) + scale_fill_manual(values = pf_col) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08)), labels = scales::comma) +
    labs(x = NULL, y = "Enriched GO BP terms\n(summed over contrasts)") + thb +
    theme(panel.grid.major.y = element_line(colour = "grey93"), panel.grid.major.x = element_blank())
  save_chart(p, J, "metric_comparison", 10, 4.6)
} else message("Skipping metric_comparison.png: only one ranking metric was run.")

## ---- 6. Overlap of enriched sets per contrast (both / RNA-seq only / BRB-seq only) ----
ov_cls <- c("Both, same direction" = "#1F4E79", "RNA-seq only" = "#0072B2",
            "BRB-seq only" = "#E69F00", "Both, opposite direction" = "#C0392B")
for (sp in names(SPECIES)) for (db in intersect(c("GO_BP", "KEGG"), unique(W$database))) {
  x <- W[species == sp & database == db & class != "Neither", .N, by = .(dose, class)]
  x <- x[CJ(dose = SPECIES[[sp]]$dose_order, class = names(ov_cls)), on = .(dose, class)][is.na(N), N := 0L]
  x[, `:=`(dose = dose_factor(dose, sp), class = factor(class, levels = rev(names(ov_cls))))]
  p <- ggplot(x, aes(dose, N, fill = class)) +
    geom_col(width = 0.65) +
    geom_text(aes(label = ifelse(N >= 0.03 * max(x[, sum(N), by = dose]$V1), N, "")),
              position = position_stack(vjust = 0.5), colour = "white", size = 3.8) +
    scale_fill_manual(values = ov_cls, breaks = names(ov_cls)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
    guides(fill = guide_legend(nrow = 2)) +
    labs(x = NULL, y = sprintf("Enriched %s gene sets", db_label(db)), title = sp_lab(sp)) + thb +
    theme(panel.grid.major.y = element_line(colour = "grey93"), panel.grid.major.x = element_blank(),
          plot.title = element_text(size = 14, colour = "#1F4E79"), axis.text.x = element_text(angle = 20, hjust = 1))
  save_chart(p, dcast(x, dose ~ class, value.var = "N"), sprintf("overlap_%s_%s", sp, db), 6.2, 4.6)
}

## ---- 7. Selected pathways at one contrast (config: SELECTED_PATHWAYS) ------------------
if (exists("SELECTED_PATHWAYS") && length(SELECTED_PATHWAYS) &&
    file.exists(file.path(TAB_DIR, "01_gsea_results_all.csv.gz"))) {
  RR <- fread(file.path(TAB_DIR, "01_gsea_results_all.csv.gz"))[metric == PRIMARY_METRIC & universe == "own"]
  for (sp in intersect(names(SELECTED_PATHWAYS), names(SPECIES))) {
    sel <- SELECTED_PATHWAYS[[sp]]
    x <- RR[species == sp & database == sel$database & dose == sel$dose & name %in% names(sel$pathways),
            .(name, platform, value = NES, padj)]
    miss <- setdiff(names(sel$pathways), x$name)
    if (length(miss)) message("SELECTED_PATHWAYS$", sp, ": not found in the results: ", paste(miss, collapse = "; "))
    if (!nrow(x)) next
    x[, label := factor(sel$pathways[name], levels = rev(unname(sel$pathways)))]
    lim <- ceiling(max(abs(x$value)) * 2) / 2
    p <- paired_hbar(copy(x), sprintf("NES (%s), %s", db_label(sel$database),
                                      sel$contrast_label %||% sel$dose), xlim = c(-lim, lim)) +
      ggtitle(sp_lab(sp)) + theme(plot.title = element_text(size = 14, colour = "#1F4E79"))
    save_chart(p, dcast(x, name + label ~ platform, value.var = c("value", "padj")),
               sprintf("pathways_%s", sp), 7.6, 0.38 * length(sel$pathways) + 1.6)
  }
}

## ---- 8. One pathway gene by gene: median log2FC (config: FOLLOWUP_PATHWAY) ------------
gfile <- file.path(FOLLOWUP_DIR, "G_followup_pathway.csv")
if (file.exists(gfile)) {
  G <- fread(gfile); sp <- FOLLOWUP_PATHWAY$species
  x <- melt(G, id.vars = c("dose", "genes"), measure.vars = c("median_lfc_RNA", "median_lfc_BRB"),
            variable.name = "platform", value.name = "median_lfc")
  x[, platform := factor(ifelse(grepl("RNA", platform), "RNA-seq", "BRB-seq"), levels = c("RNA-seq", "BRB-seq"))]
  x[, dose := dose_factor(dose, sp)]
  p <- ggplot(x, aes(dose, median_lfc, fill = platform)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
    scale_fill_manual(values = pf_col) +
    labs(x = NULL, y = sprintf("Median log2FC\n(%d %s genes)", G$genes[1], FOLLOWUP_PATHWAY$name),
         title = sp_lab(sp)) + thb +
    theme(panel.grid.major.y = element_line(colour = "grey93"), panel.grid.major.x = element_blank(),
          plot.title = element_text(size = 14, colour = "#1F4E79"), axis.title.y = element_text(size = 11))
  save_chart(p, x, "followup_pathway_lfc", 6.2, 4.4)
}

## ---- 9. Recurring vs sporadic RNA-seq-only KEGG pathways (config: RECURRING_SPECIES) ---
ffile <- file.path(FOLLOWUP_DIR, "F2_recurring_vs_sporadic_selected.csv")
if (file.exists(ffile)) {
  F2 <- fread(ffile); nd <- length(SPECIES[[RECURRING_SPECIES]]$dose_order)
  F2[, label := sprintf("%s (%d/%d)", name, doses_enriched_RNA, nd)]
  x <- melt(F2, id.vars = "label", measure.vars = c("mean_NES_RNA", "mean_NES_BRB"),
            variable.name = "platform", value.name = "value")
  x[, platform := ifelse(grepl("RNA", platform), "RNA-seq", "BRB-seq")]
  x[, label := factor(label, levels = rev(F2$label))]
  p <- paired_hbar(x, sprintf("Mean NES across the %d contrasts (KEGG)", nd)) +
    ggtitle(sp_lab(RECURRING_SPECIES), subtitle = "(n/N) = contrasts at which RNA-seq calls the pathway enriched") +
    theme(plot.title = element_text(size = 14, colour = "#1F4E79"), plot.subtitle = element_text(size = 11, colour = "grey35"))
  save_chart(p, F2, "recurring_pathways", 8.2, 0.42 * nrow(F2) + 1.9)
}

## ---- 10. P-value check: % of GO BP sets with raw p < 0.05 per contrast -----------------
efile <- file.path(FOLLOWUP_DIR, "E_pvalue_inflation.csv")
if (file.exists(efile)) {
  E <- fread(efile)[database == "GO_BP"]
  x <- melt(E, id.vars = c("species", "dose"), measure.vars = c("RNA-seq", "BRB-seq"),
            variable.name = "platform", value.name = "pct")
  abbr <- function(s) toupper(paste(substr(strsplit(s, "_")[[1]], 1, 1), collapse = ""))   # lake_trout -> LT
  x[, label := factor(paste(vapply(species, abbr, ""), dose),
                      levels = unlist(lapply(names(SPECIES), function(s) paste(abbr(s), SPECIES[[s]]$dose_order))))]
  x[, platform := factor(platform, levels = c("RNA-seq", "BRB-seq"))]
  p <- ggplot(x, aes(label, pct, fill = platform)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_hline(yintercept = 5, linetype = 2, colour = "grey30") +
    scale_fill_manual(values = pf_col) + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "% of GO BP sets with raw p < 0.05",
         caption = "Dashed line: 5% expected when nothing changes") + thb +
    theme(panel.grid.major.y = element_line(colour = "grey93"), panel.grid.major.x = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1))
  save_chart(p, x, "pvalue_check", 7.4, 4.4)
}

## ---- 11. Recovery of RNA-seq pathways by BRB-seq (table A) ---------------------------
afile <- file.path(FOLLOWUP_DIR, "A_recovery_of_rnaseq_pathways.csv")
if (file.exists(afile)) {
  A <- fread(afile)
  x <- melt(A, id.vars = c("species", "database", "dose", "rna_enriched", "rna_strong"),
            measure.vars = c("recovery_pct", "strong_recovery_pct"), variable.name = "set", value.name = "pct")
  x[, set := factor(set, levels = c("recovery_pct", "strong_recovery_pct"),
                    labels = c("All RNA-seq-enriched sets", sprintf("Strong sets (|NES| ≥ %g)", NES_STRONG)))]
  x[, n := ifelse(grepl("^All", set), rna_enriched, rna_strong)]
  x[, dose := factor(mapply(function(s, d) SPECIES[[s]]$dose_label[[d]], species, dose),
                     levels = unique(unlist(lapply(names(SPECIES), function(s) SPECIES[[s]]$dose_label[SPECIES[[s]]$dose_order]))))]
  x[, species := factor(species, levels = names(SPECIES), labels = vapply(SPECIES, `[[`, "", "label"))]
  x[, database := factor(database, levels = c("GO_BP", "KEGG"), labels = c("GO BP", "KEGG"))]
  p <- ggplot(x, aes(dose, pct, fill = set)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_text(aes(label = sprintf("%.0f", pct)), position = position_dodge(width = 0.8), vjust = -0.3, size = 3.3) +
    facet_grid(database ~ species, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = c("#9ECAE1", "#1F4E79")) +
    scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = "% of RNA-seq-enriched sets also\nenriched in BRB-seq (same direction)") + thb +
    theme(panel.grid.major.y = element_line(colour = "grey93"), panel.grid.major.x = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1))
  save_chart(p, x, "recovery", 10, 6)
}

## ---- 12. Platform-only gene sets: how they look on the other platform (table B) ------
# For each set enriched on one platform only: its NES on the other platform, signed
# so that positive = same direction as on the platform where it is enriched.
x <- W[class %in% c("RNA-seq only", "BRB-seq only")]
if (nrow(x)) {
  x[, other_NES := fifelse(class == "RNA-seq only", NES_BRB * sign(NES_RNA), NES_RNA * sign(NES_BRB))]
  x[, class := factor(class, levels = c("RNA-seq only", "BRB-seq only"),
                      labels = c("RNA-seq only\n(NES in BRB-seq)", "BRB-seq only\n(NES in RNA-seq)"))]
  x[, species := factor(species, levels = names(SPECIES), labels = vapply(SPECIES, `[[`, "", "label"))]
  x[, database := factor(database, levels = c("GO_BP", "KEGG"), labels = c("GO BP", "KEGG"))]
  nlab <- x[, .(n = sprintf("n = %d\n%.0f%% same dir.", .N, 100 * mean(other_NES > 0))), by = .(species, database, class)]
  p <- ggplot(x, aes(class, other_NES, fill = class)) +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_hline(yintercept = NES_MIN, linetype = 2, colour = "grey50") +
    geom_violin(scale = "width", colour = NA, alpha = 0.55) +
    geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white") +
    geom_text(data = nlab, aes(class, -3.2, label = n), inherit.aes = FALSE, size = 3.2, vjust = 0) +
    facet_grid(database ~ species) +
    scale_fill_manual(values = unname(pf_col), guide = "none") +
    coord_cartesian(ylim = c(-3.3, 3)) +
    labs(x = NULL, y = "NES on the other platform\n(positive = same direction)",
         caption = sprintf("Dashed line: |NES| = %g, the enrichment cutoff", NES_MIN)) + thb +
    theme(panel.grid.major.y = element_line(colour = "grey93"), axis.text.x = element_text(size = 11))
  save_chart(p, x[, .(species, database, dose, pathway, name, class, NES_RNA, NES_BRB, other_NES)],
             "platform_only_sets", 9, 7)
}

## ---- 13. Precision gap: gene-level DESeq2 standard errors, BRB-seq / RNA-seq (table D) --
se <- rbindlist(lapply(names(SPECIES), function(sp) {
  r <- read_platform_table(sp, "RNA-seq", c("gene_id", "dose", "se"))[, .(gene_id, dose, se_RNA = se)]
  b <- read_platform_table(sp, "BRB-seq", c("gene_id", "dose", "se"))[, .(gene_id, dose, se_BRB = se)]
  m <- merge(r, b, by = c("gene_id", "dose"))[is.finite(se_RNA) & is.finite(se_BRB) & se_RNA > 0]
  m[, `:=`(species = sp, ratio = se_BRB / se_RNA)]
}))
se[, dose := factor(mapply(function(s, d) SPECIES[[s]]$dose_label[[d]], species, dose),
                    levels = unique(unlist(lapply(names(SPECIES), function(s) SPECIES[[s]]$dose_label[SPECIES[[s]]$dose_order]))))]
se[, species := factor(species, levels = names(SPECIES), labels = vapply(SPECIES, `[[`, "", "label"))]
med <- se[, .(median_ratio = median(ratio), genes = .N), by = .(species, dose)]
p <- ggplot(se, aes(dose, ratio)) +
  geom_hline(yintercept = 1, colour = "grey40") +
  geom_boxplot(fill = "#E69F00", alpha = 0.6, outlier.shape = NA, width = 0.6) +
  geom_text(data = med, aes(dose, 9, label = sprintf("%.1f×", median_ratio)), size = 3.6, colour = "#1F4E79") +
  facet_grid(~species, scales = "free_x", space = "free_x") +
  scale_y_continuous(trans = "log2", breaks = c(0.5, 1, 2, 4, 8)) +
  coord_cartesian(ylim = c(0.5, 10)) +
  labs(x = NULL, y = "Standard error of log2FC,\nBRB-seq / RNA-seq (per gene)",
       caption = paste("Genes tested on both platforms; numbers are medians of the per-gene ratio. 1 = equal precision.",
                       "(Table D reports the ratio of the median SEs instead.)", sep = "\n")) + thb +
  theme(panel.grid.major.y = element_line(colour = "grey93"), axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(O, "se_ratio.png"), p, width = 9, height = 4.6, dpi = 220)
fwrite(med, file.path(O, "se_ratio.csv"))

## ---- 14. Pathways from an earlier publication on both platforms (config: PUBLISHED_PATHWAYS)
if (!is.null(PUBLISHED_PATHWAYS) && file.exists(file.path(TAB_DIR, "01_gsea_results_all.csv.gz"))) {
  pp <- PUBLISHED_PATHWAYS
  RR <- fread(file.path(TAB_DIR, "01_gsea_results_all.csv.gz"))[
    metric == PRIMARY_METRIC & universe == "own" & species == pp$species & database == pp$database & name %in% pp$names]
  if (nrow(RR)) {
    RR[, enriched := padj < ALPHA & abs(NES) >= NES_MIN]
    RR[, `:=`(dose = dose_factor(dose, pp$species), name = factor(name, levels = rev(pp$names)),
              platform = factor(platform, levels = c("RNA-seq", "BRB-seq")))]
    lim <- max(abs(RR$NES))
    p <- ggplot(RR, aes(dose, name, fill = NES)) +
      geom_tile(colour = "white") +
      geom_text(aes(label = sprintf("%.1f%s", NES, ifelse(enriched, "*", ""))), size = 3.4) +
      scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim)) +
      facet_wrap(~platform) +
      labs(x = NULL, y = NULL, title = sp_lab(pp$species),
           caption = sprintf("* enriched (%s). Pathways discussed in the earlier publication (config: PUBLISHED_PATHWAYS).", SIG_LABEL)) +
      thb + theme(legend.position = "right", legend.title = element_text(size = 12),
                  axis.text.x = element_text(angle = 30, hjust = 1), plot.title = element_text(size = 14, colour = "#1F4E79"))
    save_chart(p, RR[, .(name, platform, dose, NES, padj, enriched)], "published_pathways", 10, 0.32 * length(pp$names) + 2.2)
  }
}

## ---- 15. Sensitivity: all genes vs genes measured on both platforms ---------------------
CC <- fread(file.path(TAB_DIR, "03_platform_concordance.csv"))[metric == PRIMARY_METRIC]
if (uniqueN(CC$universe) > 1) {
  x <- CC[, .(species, database, dose, universe, NES_pearson, jaccard)]
  x <- melt(x, id.vars = c("species", "database", "dose", "universe"), variable.name = "measure")
  x[, measure := factor(measure, levels = c("NES_pearson", "jaccard"), labels = c("NES correlation", "Jaccard of enriched sets"))]
  x[, universe := factor(universe, levels = c("own", "shared"), labels = c("Each platform's own genes", "Genes measured on both platforms"))]
  x[, dose := factor(mapply(function(s, d) SPECIES[[s]]$dose_label[[d]], species, dose),
                     levels = unique(unlist(lapply(names(SPECIES), function(s) SPECIES[[s]]$dose_label[SPECIES[[s]]$dose_order]))))]
  x[, panel := paste(vapply(as.character(species), function(s) SPECIES[[s]]$label, ""), ifelse(database == "GO_BP", "GO BP", "KEGG"), sep = "\n")]
  p <- ggplot(x, aes(dose, value, colour = universe, group = universe)) +
    geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
    facet_grid(measure ~ panel, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = c("#1F4E79", "#E69F00"), name = NULL) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = NULL, y = NULL) + thb +
    theme(panel.grid.major.y = element_line(colour = "grey93"), axis.text.x = element_text(angle = 30, hjust = 1),
          strip.text = element_text(size = 10), plot.margin = margin(5, 5, 5, 25))
  save_chart(p, x, "shared_genes_sensitivity", 11, 5.4)
}

## ---- 16. Sensitivity: enrichment cutoff -------------------------------------------------
# Jaccard overlap of enriched sets (mean over contrasts) for a grid of padj and |NES| cutoffs.
grid <- CJ(padj_cut = c(0.01, 0.05, 0.1, 0.25), nes_cut = c(0, 1, 1.5, 2))
x <- rbindlist(lapply(seq_len(nrow(grid)), function(i) {
  pc <- grid$padj_cut[i]; nc <- grid$nes_cut[i]
  W[, .(b = padj_BRB < pc & abs(NES_BRB) >= nc, r = padj_RNA < pc & abs(NES_RNA) >= nc, same_dir, species, database, dose)][
    , .(jaccard = sum(b & r & same_dir) / max(sum(b | r), 1)), by = .(species, database, dose)][
    , .(padj_cut = pc, nes_cut = nc, mean_jaccard = mean(jaccard)), by = .(species, database)]
}))
x[, species := factor(species, levels = names(SPECIES), labels = vapply(SPECIES, `[[`, "", "label"))]
x[, database := factor(database, levels = c("GO_BP", "KEGG"), labels = c("GO BP", "KEGG"))]
p <- ggplot(x, aes(nes_cut, mean_jaccard, colour = factor(padj_cut), group = factor(padj_cut))) +
  geom_line(linewidth = 0.6) + geom_point(size = 2) +
  geom_vline(xintercept = NES_MIN, linetype = 2, colour = "grey50") +
  facet_grid(database ~ species) +
  scale_colour_manual(values = c("#9ECAE1", "#1F4E79", "#E69F00", "#C0392B"), name = "padj cutoff") +
  scale_x_continuous(breaks = c(0, 1, 1.5, 2)) + scale_y_continuous(limits = c(0, NA)) +
  labs(x = "|NES| cutoff", y = "Jaccard of enriched sets\n(mean over contrasts)",
       caption = sprintf("Dashed line: cutoff used (padj < %g, |NES| ≥ %g)", ALPHA, NES_MIN)) + thb +
  theme(panel.grid.major.y = element_line(colour = "grey93"), legend.title = element_text(size = 12))
save_chart(p, x, "cutoff_sensitivity", 8.5, 5.6)

msg("figures written to ", O)
