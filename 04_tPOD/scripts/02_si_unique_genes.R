# =============================================================================
#  SI: platform-unique genes and gene-level BMC agreement (BRB-seq vs RNA-seq)
#  Author : Junyi Lin, Toxicology Centre, University of Saskatchewan
#  Version 1.3 (2026-11-26), run after 01_tpod_tcplfit2.R v1.7
#
#  Shows whether genes with a BMC on only one platform follow the same trend on
#  the other platform, and how well gene BMCs agree for genes shared by both.
#  Manuscript SI: Table S2 (table_S2), Figure S6 (figure_S6, BMC agreement incl.
#  Bland-Altman), Figures S7-S8 (figure_S7 trends, figure_S8 example genes).
#
#  Reads only files written by 01_tpod_tcplfit2.R (no refitting):
#    input/<sp>_<platform>_counts.csv.gz, input/<sp>_<platform>_samples.csv
#    results/main/deseq2_vs_reference.csv.gz   (log2FC per concentration vs reference)
#    results/main/gene_bmc_kept.csv            (genes with a BMC, tcplfit2)
#
#  Writes:
#    results/si_unique_genes/table_S2_unique_genes.csv     (SI table)
#    results/si_unique_genes/gene_level_agreement.csv      (shared-gene BMC agreement)
#    results/si_unique_genes/unique_gene_classes.csv       (one row per unique gene)
#    results/si_unique_genes/example_genes.csv             (genes shown in Figure S8)
#    figures/si/figure_S7_unique_gene_trends.{pdf,png,tiff}
#    figures/si/figure_S8_example_responses.{pdf,png,tiff}
#    figures/si/figure_S6_bmc_agreement.{pdf,png,tiff}  (shared-gene BMC agreement)
#
#  Definitions (same for both species and both directions):
#    unique gene   = BMC on one platform only (the "source" platform)
#    test conc.    = the concentration with the largest |log2FC| on the source platform
#    too few counts= gene absent from the other platform's DESeq2 table, i.e. it did
#                    not pass the pipeline's expression filter there
#    same / opposite direction = sign of the other platform's log2FC at the test conc.
#
#  Run from the project folder (the one holding input/, results/ and scripts/):
#    Rscript scripts/02_si_unique_genes.R
#  Packages: dplyr, tidyr, readr, ggplot2, patchwork, ragg
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork)
})

ROOT  <- Sys.getenv("BRBSEQ_ROOT", ".")
OUT_R <- file.path(ROOT, "results/si_unique_genes")
OUT_F <- file.path(ROOT, "figures/si")
dir.create(OUT_R, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_F, recursive = TRUE, showWarnings = FALSE)

FONT  <- Sys.getenv("SI_FONT", "sans")
MICRO <- intToUtf8(181)

# PDF device that keeps Unicode labels (micro sign, minus, rho). Uses cairo if it
# actually opens (CRAN R on macOS needs XQuartz for it), otherwise the macOS
# Quartz device (with Arial/Helvetica registered), otherwise the base pdf device.
.cairo_works <- function() {
  if (!isTRUE(suppressWarnings(capabilities("cairo")))) return(FALSE)
  tryCatch({
    grDevices::cairo_pdf(tempfile(fileext = ".pdf")); grDevices::dev.off(); TRUE
  }, warning = function(w) FALSE, error = function(e) FALSE)
}
PDF_DEV <- if (.cairo_works()) {
  grDevices::cairo_pdf
} else if (isTRUE(capabilities("aqua"))) {
  grDevices::quartzFonts(
    Arial     = grDevices::quartzFont(c("ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT")),
    Helvetica = grDevices::quartzFont(c("Helvetica", "Helvetica-Bold", "Helvetica-Oblique", "Helvetica-BoldOblique")))
  function(filename, width, height, bg = "white", ...)
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height, bg = bg)
} else {
  grDevices::pdf
}
PM    <- intToUtf8(177)   # plus-minus sign
RHO   <- intToUtf8(961); NDASH <- intToUtf8(8211); MINUS <- intToUtf8(8722)
PAL   <- list("Lake trout"    = c("RNA-seq" = "#08306B", "BRB-seq" = "#6BAED6"),
              "Rainbow trout" = c("RNA-seq" = "#67000D", "BRB-seq" = "#E31A1C"))
SPECIES <- c("Rainbow trout" = "rbt", "Lake trout" = "lt")   # figure order: rainbow trout first
PLATF   <- c("RNA-seq" = "rnaseq", "BRB-seq" = "brbseq")
N_EXAMPLE <- 3   # example genes per category and species in Figure S8

deg <- read_csv(file.path(ROOT, "results/main/deseq2_vs_reference.csv.gz"), show_col_types = FALSE)
bmc <- read_csv(file.path(ROOT, "results/main/gene_bmc_kept.csv"), show_col_types = FALSE)
if ("keep" %in% names(bmc)) bmc <- filter(bmc, keep)

# ---- 1. Classify platform-unique genes ---------------------------------------
classify <- function(sp, src, oth) {
  g_src <- bmc$gene[bmc$species == sp & bmc$platform == src]
  g_oth <- bmc$gene[bmc$species == sp & bmc$platform == oth]
  uniq  <- setdiff(g_src, g_oth)
  s <- deg %>% filter(species == sp, platform == src, gene %in% uniq) %>%
    group_by(gene) %>% slice_max(abs(log2fc), n = 1, with_ties = FALSE) %>% ungroup() %>%
    select(gene, conc, log2fc_src = log2fc)
  o <- deg %>% filter(species == sp, platform == oth, gene %in% uniq) %>%
    select(gene, conc, log2fc_oth = log2fc, padj_oth = padj)
  s %>% left_join(o, by = c("gene", "conc")) %>%
    left_join(bmc %>% filter(species == sp, platform == src) %>% select(gene, bmc_src = bmd), by = "gene") %>%
    mutate(species = sp, unique_to = src, other = oth,
           class = case_when(is.na(log2fc_oth) ~ "Too few counts",
                             sign(log2fc_oth) == sign(log2fc_src) ~ "Same direction",
                             TRUE ~ "Opposite direction"))
}
cls <- bind_rows(lapply(names(SPECIES), function(sp) bind_rows(
  classify(sp, "RNA-seq", "BRB-seq"), classify(sp, "BRB-seq", "RNA-seq"))))
write_csv(cls, file.path(OUT_R, "unique_gene_classes.csv"))

shared_bmc <- bmc %>% select(species, platform, gene, bmd) %>%
  pivot_wider(names_from = platform, values_from = bmd) %>%
  filter(!is.na(`RNA-seq`), !is.na(`BRB-seq`))

tab <- cls %>% group_by(species, unique_to) %>%
  summarise(genes = n(),
            too_few_counts = sum(class == "Too few counts"),
            same_direction = sum(class == "Same direction"),
            opposite_direction = sum(class == "Opposite direction"),
            median_bmc_ug_per_L = median(bmc_src), .groups = "drop") %>%
  mutate(pct_too_few = round(100 * too_few_counts / genes),
         pct_same = round(100 * same_direction / genes),
         pct_opposite = round(100 * opposite_direction / genes),
         pct_same_of_measurable = round(100 * same_direction / (same_direction + opposite_direction))) %>%
  left_join(shared_bmc %>% group_by(species) %>%
              summarise(shared_genes = n(),
                        shared_median_bmc_rnaseq = median(`RNA-seq`),
                        shared_median_bmc_brbseq = median(`BRB-seq`)), by = "species")
write_csv(tab, file.path(OUT_R, "table_S2_unique_genes.csv"))

# ---- 2. Gene-level BMC agreement for shared genes ----------------------------
agr <- shared_bmc %>% group_by(species) %>%
  summarise(shared_genes = n(),
            median_ratio_brb_over_rna = 2^median(log2(`BRB-seq` / `RNA-seq`)),
            median_abs_fold_difference = 2^median(abs(log2(`BRB-seq` / `RNA-seq`))),
            pct_within_2fold = round(100 * mean(abs(log2(`BRB-seq` / `RNA-seq`)) <= 1)),
            spearman_rho = cor(`RNA-seq`, `BRB-seq`, method = "spearman"),
            spearman_p = cor.test(`RNA-seq`, `BRB-seq`, method = "spearman", exact = FALSE)$p.value,
            bland_altman_bias_log10 = mean(log10(`BRB-seq`) - log10(`RNA-seq`)),
            bland_altman_loa_low  = mean(log10(`BRB-seq`) - log10(`RNA-seq`)) - 1.96 * sd(log10(`BRB-seq`) - log10(`RNA-seq`)),
            bland_altman_loa_high = mean(log10(`BRB-seq`) - log10(`RNA-seq`)) + 1.96 * sd(log10(`BRB-seq`) - log10(`RNA-seq`)),
            .groups = "drop")
write_csv(agr, file.path(OUT_R, "gene_level_agreement.csv"))

# ---- 3. Figure S7: trends of RNA-seq-only genes in BRB-seq --------------------
theme_si <- theme_classic(base_size = 7, base_family = FONT) +
  theme(plot.title = element_text(size = 7, face = "bold"),
        legend.title = element_blank(), legend.key.size = unit(8, "pt"),
        plot.tag = element_text(face = "bold", size = 9))

conc_lab <- function(x) format(x, drop0trailing = TRUE, trim = TRUE, scientific = FALSE)

panel_scatter <- function(sp) {
  d <- cls %>% filter(species == sp, unique_to == "RNA-seq", class != "Too few counts")
  lim <- quantile(abs(c(d$log2fc_src, d$log2fc_oth)), 0.995, na.rm = TRUE) * 1.05
  n_same <- sum(d$class == "Same direction")
  ggplot(d, aes(log2fc_src, log2fc_oth)) +
    annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = "grey93") +
    annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = "grey93") +
    geom_hline(yintercept = 0, linewidth = 0.3) + geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_abline(slope = 1, linetype = "22", linewidth = 0.3, colour = "grey40") +
    geom_point(colour = PAL[[sp]][["BRB-seq"]], alpha = if (nrow(d) > 500) 0.25 else 0.8,
               size = if (nrow(d) > 500) 0.4 else 1.2, stroke = 0) +
    annotate("text", x = -lim, y = lim, hjust = 0, vjust = 1, size = 2.3, family = FONT,
             label = sprintf("%s of %s genes\nsame direction", format(n_same, big.mark = ","), format(nrow(d), big.mark = ","))) +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    labs(title = sprintf("%s: genes with a BMC only in RNA-seq", sp),
         x = "RNA-seq log2 fold change", y = "BRB-seq log2 fold change") + theme_si
}

panel_profile <- function(sp) {
  ids <- cls %>% filter(species == sp, unique_to == "RNA-seq", class != "Too few counts") %>%
    select(gene, log2fc_src)
  sgn <- setNames(sign(ids$log2fc_src), ids$gene)
  d <- deg %>% filter(species == sp, gene %in% ids$gene) %>%
    mutate(signed = log2fc * sgn[gene]) %>%
    group_by(platform, conc) %>%
    summarise(mean = mean(signed, na.rm = TRUE), se = sd(signed, na.rm = TRUE) / sqrt(sum(!is.na(signed))),
              .groups = "drop") %>%
    mutate(platform = factor(platform, levels = c("RNA-seq", "BRB-seq")),
           conc_f = factor(conc_lab(conc), levels = conc_lab(sort(unique(conc)))))
  ggplot(d, aes(conc_f, mean, colour = platform, group = platform, linetype = platform)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.15, linewidth = 0.35, linetype = "solid") +
    geom_line(linewidth = 0.6) + geom_point(size = 1.3) +
    scale_colour_manual(values = PAL[[sp]]) +
    scale_linetype_manual(values = c("RNA-seq" = "solid", "BRB-seq" = "22")) +
    labs(title = sprintf("%s: average response of the same genes", sp),
         x = sprintf("Measured concentration (%sg/L)", MICRO),
         y = paste0("Mean log2 FC (sign of RNA-seq response) ", PM, " SE")) +
    theme_si + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
                     legend.background = element_blank())
}

fig_sx <- (panel_scatter("Rainbow trout") | panel_profile("Rainbow trout")) /
          (panel_scatter("Lake trout") | panel_profile("Lake trout")) +
  plot_annotation(tag_levels = "A")
save_fig <- function(p, f, w, h) {
  ggsave(paste0(f, ".pdf"),  p, width = w, height = h, device = PDF_DEV)
  ggsave(paste0(f, ".png"),  p, width = w, height = h, dpi = 600, device = ragg::agg_png)
  ggsave(paste0(f, ".tiff"), p, width = w, height = h, dpi = 600, device = ragg::agg_tiff, compression = "lzw")
}
save_fig(fig_sx, file.path(OUT_F, "figure_S7_unique_gene_trends"), 7, 6.4)

# ---- 4. Figure S8: example concentration-response data, both platforms --------
# Expression per sample: log2(median-of-ratios normalized counts + 1) minus the
# reference-group mean (the same scale tcplfit2 fitted), for the genes chosen below.
norm_expr <- function(sp, pl) {
  stem <- file.path(ROOT, "input", paste0(SPECIES[[sp]], "_", PLATF[[pl]]))
  cnt <- read_csv(paste0(stem, "_counts.csv.gz"), show_col_types = FALSE)
  smp <- read_csv(paste0(stem, "_samples.csv"), show_col_types = FALSE)
  m <- as.matrix(cnt[, smp$sample]); rownames(m) <- cnt$gene
  ok <- rowSums(m > 0) == ncol(m)
  geo <- exp(rowMeans(log(m[ok, , drop = FALSE])))
  sf <- apply(m[ok, , drop = FALSE], 2, function(x) median(x / geo))
  list(expr = log2(sweep(m, 2, sf, "/") + 1), smp = smp)
}
named <- function(g) !grepl("^(LOC|si:|zgc:)", g)
pick <- function(sp) {
  sh <- shared_bmc %>% filter(species == sp)
  top_rna <- deg %>% filter(species == sp, platform == "RNA-seq") %>%
    group_by(gene) %>% summarise(maxabs = max(abs(log2fc)), .groups = "drop")
  a <- top_rna %>% filter(gene %in% sh$gene, named(gene)) %>% arrange(desc(maxabs)) %>% head(N_EXAMPLE) %>%
    mutate(category = "Shared")
  u <- cls %>% filter(species == sp, unique_to == "RNA-seq", class == "Same direction", named(gene)) %>%
    left_join(top_rna, by = "gene") %>% arrange(desc(maxabs)) %>% head(N_EXAMPLE) %>%
    select(gene, maxabs) %>% mutate(category = "RNA-seq only")
  bind_rows(a, u) %>% mutate(species = sp)
}
ex <- bind_rows(lapply(names(SPECIES), pick))
write_csv(ex, file.path(OUT_R, "example_genes.csv"))

ex_data <- bind_rows(lapply(names(SPECIES), function(sp) bind_rows(lapply(names(PLATF), function(pl) {
  ne <- norm_expr(sp, pl); g <- intersect(ex$gene[ex$species == sp], rownames(ne$expr))
  ref <- ne$smp$reference
  as_tibble(ne$expr[g, , drop = FALSE], rownames = "gene") %>%
    pivot_longer(-gene, names_to = "sample", values_to = "y") %>%
    left_join(ne$smp, by = "sample") %>%
    group_by(gene) %>% mutate(y = y - mean(y[reference])) %>% ungroup() %>%
    mutate(species = sp, platform = pl)
}))))

panel_gene <- function(sp, g) {
  d <- ex_data %>% filter(species == sp, gene == g) %>%
    mutate(platform = factor(platform, levels = c("RNA-seq", "BRB-seq")),
           conc_f = factor(conc_lab(conc), levels = conc_lab(sort(unique(conc)))))
  m <- d %>% group_by(platform, conc_f) %>%
    summarise(mean = mean(y), se = sd(y) / sqrt(n()), .groups = "drop")
  b <- bmc %>% filter(species == sp, gene == g) %>% select(platform, bmd)
  cat_lab <- ex$category[ex$species == sp & ex$gene == g]
  bv <- setNames(signif(b$bmd, 2), b$platform)
  sub <- sprintf("BMC %s / %s", ifelse(is.na(bv["RNA-seq"]), "none", bv["RNA-seq"]),
                 ifelse(is.na(bv["BRB-seq"]), "none", bv["BRB-seq"]))
  ggplot(m, aes(conc_f, mean, colour = platform, group = platform, linetype = platform)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_point(data = d, mapping = aes(conc_f, y, colour = platform, group = platform),
               position = position_dodge(width = 0.35), size = 0.7, alpha = 0.5, inherit.aes = FALSE) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2, linewidth = 0.35,
                  linetype = "solid", position = position_dodge(width = 0.35)) +
    geom_line(linewidth = 0.55, position = position_dodge(width = 0.35)) +
    scale_colour_manual(values = PAL[[sp]]) +
    scale_linetype_manual(values = c("RNA-seq" = "solid", "BRB-seq" = "22")) +
    labs(title = g, subtitle = paste0(cat_lab, "\n", sub), x = NULL, y = NULL) +
    theme_si + theme(plot.title = element_text(face = "bold.italic"),
                     plot.subtitle = element_text(size = 5.5), legend.position = "none",
                     axis.text.x = element_text(size = 5, angle = 45, hjust = 1))
}
rows <- lapply(names(SPECIES), function(sp) {
  gs <- ex$gene[ex$species == sp]
  wrap_plots(lapply(gs, function(g) panel_gene(sp, g)), nrow = 1) +
    plot_annotation(title = sp, theme = theme(plot.title = element_text(size = 8, face = "bold", family = FONT)))
})
fig_sy <- wrap_elements(rows[[1]]) / wrap_elements(rows[[2]])   # legend text lives in the Word caption
save_fig(fig_sy, file.path(OUT_F, "figure_S8_example_responses"), 7, 4.3)


# ---- 5. Figure S6: gene-level BMC agreement for shared genes -------------------
panel_bmc_scatter <- function(sp) {
  d <- shared_bmc %>% filter(species == sp)
  a <- agr %>% filter(species == sp)
  rng <- range(c(d$`RNA-seq`, d$`BRB-seq`)); rng <- c(rng[1] / 1.3, rng[2] * 1.3)
  band <- tibble(x = 10^seq(log10(rng[1]), log10(rng[2]), length.out = 50)) %>%
    mutate(lo = x / 2, hi = x * 2)
  ggplot(d, aes(`RNA-seq`, `BRB-seq`)) +
    geom_ribbon(data = band, aes(x = x, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey90") +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.35, colour = "grey30") +
    geom_point(colour = PAL[[sp]][["BRB-seq"]], alpha = if (nrow(d) > 500) 0.3 else 0.85,
               size = if (nrow(d) > 500) 0.5 else 1.4, stroke = 0) +
    annotate("text", x = rng[1] * 1.15, y = rng[2] / 1.1, hjust = 0, vjust = 1, size = 2.3, family = FONT,
             label = sprintf("n = %s\n%d%% within 2-fold\nSpearman ρ = %.2f",
                             format(a$shared_genes, big.mark = ","), a$pct_within_2fold, a$spearman_rho)) +
    scale_x_log10() + scale_y_log10() + coord_equal(xlim = rng, ylim = rng, expand = FALSE) +
    labs(title = sprintf("%s: shared genes", sp),
         x = sprintf("RNA-seq BMC (%sg/L)", MICRO), y = sprintf("BRB-seq BMC (%sg/L)", MICRO)) + theme_si
}
panel_bland_altman <- function(sp) {
  d <- shared_bmc %>% filter(species == sp) %>%
    mutate(mean_log = (log10(`RNA-seq`) + log10(`BRB-seq`)) / 2,
           diff_log = log10(`BRB-seq`) - log10(`RNA-seq`))
  a <- agr %>% filter(species == sp)
  lines <- tibble(y = c(a$bland_altman_loa_low, a$bland_altman_bias_log10, a$bland_altman_loa_high),
                  lt = c("22", "solid", "22"))
  xr <- range(d$mean_log)
  ggplot(d, aes(mean_log, diff_log)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -log10(2), ymax = log10(2), fill = "grey90") +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_point(colour = PAL[[sp]][["BRB-seq"]], alpha = if (nrow(d) > 500) 0.3 else 0.85,
               size = if (nrow(d) > 500) 0.5 else 1.4, stroke = 0) +
    geom_hline(data = lines, aes(yintercept = y, linetype = lt), colour = PAL[[sp]][["RNA-seq"]],
               linewidth = 0.45, show.legend = FALSE) +
    scale_linetype_identity() +
    annotate("text", x = xr[2], y = lines$y, hjust = 1, vjust = -0.4, size = 2.1, family = FONT,
             colour = PAL[[sp]][["RNA-seq"]],
             label = sprintf(c("lower limit %.2f", "bias %.2f", "upper limit %.2f"), lines$y)) +
    labs(title = sprintf("%s: Bland–Altman", sp),
         x = "Mean of log10 BMCs", y = "log10 BMC (BRB-seq − RNA-seq)") + theme_si
}
fig_sz <- (panel_bmc_scatter("Rainbow trout") | panel_bland_altman("Rainbow trout")) /
          (panel_bmc_scatter("Lake trout") | panel_bland_altman("Lake trout")) +
  plot_annotation(tag_levels = "A")
save_fig(fig_sz, file.path(OUT_F, "figure_S6_bmc_agreement"), 7, 6.4)

cat("Done.\n"); print(tab); print(agr)
