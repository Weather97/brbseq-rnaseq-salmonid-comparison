################################################################################
#                                                                              #
#   Transcriptomic points of departure (tPODs): BRB-seq vs conventional        #
#   RNA-seq, fitted with tcplfit2                                              #
#                                                                              #
#   Lake trout (Salvelinus namaycush) early life stages, 6PPD-quinone          #
#   Rainbow trout (Oncorhynchus mykiss) early life stages, benzo[a]pyrene      #
#                                                                              #
#   Author : Junyi Lin, Toxicology Centre, University of Saskatchewan          #
#   Version: 1.7 (2026-11-26)                                                  #
#                                                                              #
################################################################################
#
# This version (1.7) produced the tPOD values, Table 1 and Figure 4 of the
# manuscript. The gene expression filter and DESeq2 settings are the same as in
# the manuscript's differential expression analysis.
#
# WHAT THIS SCRIPT DOES
# ---------------------
# For each species (2) x sequencing platform (2) = 4 data sets, with IDENTICAL
# settings, the script:
#
#   Step 1  Reads the gene x sample count matrix and the sample sheet.
#   Step 2  Expression filter (same as the DEG analysis), >= 1 group (reference
#           included) passing: RNA-seq pooled CPM >= 5; BRB-seq >= 2 UMIs in
#           every replicate.
#   Step 3  DESeq2: compares every exposure concentration with the reference
#           group. A gene goes on to curve fitting if, for at least one
#           concentration, Benjamini-Hochberg adjusted p <= 0.05 AND
#           |fold change| >= 1.5.
#   Step 4  tcplfit2 (US EPA) concentration-response fitting of each of those
#           genes; benchmark concentration (BMC) at a benchmark response (BMR)
#           of 1 standard deviation.
#   Step 5  Quality filters on each gene BMC.
#   Step 6  tPODs from the distribution of gene BMCs: 10th percentile, median
#           of the 20 lowest BMCs, and first peak (first mode) of the BMC
#           density. Ratios BRB-seq / RNA-seq.
#   Step 7  One manuscript figure per species.
#   Step 8  Saves all tables plus the settings and package versions used.
#
# HOW TO RUN
# ----------
#   One-time installation (R >= 4.3):
#     install.packages(c("tcplfit2", "dplyr", "tidyr", "readr", "ggplot2",
#                        "ragg", "systemfonts", "patchwork"))
#     if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#     BiocManager::install("DESeq2")
#
#   a) RStudio / Positron: set PROJECT_DIR below, then Source the script.
#   b) Terminal, from the project folder:
#        Rscript scripts/01_tpod_tcplfit2.R
#      Optional environment variables:
#        TCPL_CORES=8              number of CPU cores for fitting
#
#   Runtime: about 5 min on 2 cores (lake trout RNA-seq has ~5,000 genes to
#   fit); about 2 min on 8 cores.
#
# FOLDER LAYOUT EXPECTED (PROJECT_DIR)
# ------------------------------------
#   ../data/counts, ../data/samples   standard count matrices and sample
#               sheets from 00_upstream/03_build_count_matrices.R
#   scripts/    this script
#   Created by the script:
#   input/      one count matrix (.csv.gz) + one sample sheet (.csv) per data set
#   results/main/    tables (see Step 8)
#   figures/main/    figures (PDF, PNG, TIFF; 600 dpi)
#
# VERSIONS USED FOR THE MANUSCRIPT RESULTS
# ----------------------------------------
#   R 4.3.3, tcplfit2 0.1.9, DESeq2 1.42.0, dplyr 1.1.4, ggplot2 3.5.2.
#   The versions of each run are written to
#   results/main/settings_and_sessionInfo.txt. Different tcplfit2 or DESeq2
#   versions may change results slightly; to freeze versions use renv
#   (renv::init(); renv::snapshot()).
#
# KEY REFERENCES
# --------------
#   Sheffield T et al. 2022. tcplfit2: an R-language general purpose
#     concentration-response modeling package. Bioinformatics 38:1157-1158.
#   Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and
#     dispersion for RNA-seq data with DESeq2. Genome Biology 15:550.
#   National Toxicology Program. 2018. NTP Research Report on National
#     Toxicology Program Approach to Genomic Dose-Response Modeling. RR-5.
################################################################################


# ==============================================================================
# 0. PROJECT FOLDER AND PACKAGES
# ==============================================================================

# EDIT if needed: the folder that holds scripts/ (04_tPOD).
# When run with Rscript from the project folder, the current folder is used.
PROJECT_DIR <- Sys.getenv("TPOD_PROJECT_DIR", ".")
if (!dir.exists("scripts") && dir.exists(PROJECT_DIR)) setwd(PROJECT_DIR)
# The standard count matrices and sample sheets (00_upstream/03_build_count_matrices.R)
DATA_DIR <- Sys.getenv("DATA_DIR", "../data")
if (!dir.exists(file.path(DATA_DIR, "counts")))
  stop("Folder ", DATA_DIR, "/counts not found: run 00_upstream/03_build_count_matrices.R first, or set DATA_DIR")

suppressPackageStartupMessages({
  library(DESeq2)     # normalization and differential expression (Step 3)
  library(tcplfit2)   # concentration-response modelling (Step 4)
  library(dplyr)      # data handling
  library(tidyr)
  library(readr)
  library(ggplot2)    # figures (Step 7)
  library(parallel)   # fits genes on several cores (not on Windows)
})


# ==============================================================================
# 1. SETTINGS  (identical for every species and platform)
# ==============================================================================
# Every number used in the analysis is set here, so the methods section can be
# checked against one place.

SET <- list(
  # --- Step 2: expression filter ---------------------------------------------
  # A gene is kept if at least one group (reference group included) passes:
  # RNA-seq pooled CPM >= cpm_min; BRB-seq >= umi_min UMIs in every replicate.
  # Same filter as the manuscript's differential expression analysis.
  cpm_min       = 5,
  umi_min       = 2,

  # --- Step 3: DESeq2 prefilter ------------------------------------------------
  # Gene goes to curve fitting if, for >= 1 concentration vs reference,
  # BH-adjusted p <= padj_max AND |fold change| >= fold_min.
  # 1.5-fold = |log2FC| >= 0.585. Same cutoff for both species.
  padj_max      = 0.05,
  fold_min      = 1.5,

  # --- Step 4: tcplfit2 --------------------------------------------------------
  # BMR = bmr_sd x the gene's SD (tcplfit2: BMR = onesd x bmr_scale). Here the SD
  # is the pooled within-group SD (Step 4). NTP 2018, ExpressAnalyst and
  # BMDExpress also use a 1 SD BMR, but each estimates the SD differently, so
  # the BMR is the same in definition, not numerically identical across tools.
  # The same SD is the hit-call cutoff.
  bmr_sd        = 1,

  # --- Step 5: BMC quality filters --------------------------------------------
  hitcall_min   = 0.9,   # tcplfit2 continuous hit call (probability the gene
                         # truly responds); 0.9 is the usual EPA cutoff
  bmcu_bmcl_max = 40,    # BMC confidence interval (BMCU / BMCL) narrower than
                         # 40-fold (NTP 2018 precision filter)
  low_fold      = 10,    # BMC >= lowest tested concentration / 10 (limits
                         # extrapolation below the tested range)

  # --- Step 6: tPODs -----------------------------------------------------------
  n_low         = 20,    # "median of the 20 lowest gene BMCs"
  peak_min      = 0.01,  # first peak: ignore density maxima below 1% of the
                         # highest density (numerical noise in empty tails)

  seed          = 20261030   # fixed seed; tcplfit2 fitting is deterministic,
                             # set only so any future random step is repeatable
)

# Models offered to tcplfit2. The best one per gene is chosen by AIC.
#   cnst  : flat line (no response); needed for the hit call
#   hill  : sigmoid Hill model
#   poly1 : straight line
#   poly2 : quadratic, restricted to monotonic shapes (poly2.biphasic = FALSE)
#   pow   : power model
#   exp2, exp3, exp4 : exponential models
# exp5 is NOT offered. tcplfit2's exp5, tp*(1 - 2^(-(x/ga)^p)), is a
# steep sigmoid (not the BMDS Exp5 of ExpressAnalyst/BMDExpress); it was picked
# for the most sensitive genes and pulled their BMCs down, and Hill already
# covers sigmoid shapes. The gain-loss model (gnls) is not offered because it
# is non-monotonic.
SET$models <- c("cnst", "hill", "poly1", "poly2", "pow", "exp2", "exp3", "exp4")
SET$gene_filter <- ">=1 group (reference included): RNA-seq pooled CPM >=5 / BRB-seq >=2 UMI in every replicate"
SET$deseq2 <- "sfType=poscounts; independentFiltering=FALSE; cooksCutoff=FALSE"
CORES <- as.integer(Sys.getenv("TCPL_CORES", "2"))
set.seed(SET$seed)

# Prefilter: BH-adjusted p (DESeq2 column "padj") <= 0.05 and >= 1.5-fold,
# for at least one concentration.
CUTOFFS <- data.frame(name = "fdr_fc1.5", label = "FDR, 1.5-fold", pcol = "padj",
                      fold = SET$fold_min)
MAIN_CUTOFF <- "fdr_fc1.5"

# The four data sets. `file` is the name stem of the files in input/.
DATASETS <- data.frame(
  species  = c("Lake trout",   "Lake trout",   "Rainbow trout", "Rainbow trout"),
  chemical = c("6PPD-quinone", "6PPD-quinone", "B[a]P",         "B[a]P"),
  platform = c("RNA-seq",      "BRB-seq",      "RNA-seq",       "BRB-seq"),
  file     = c("lt_rnaseq",    "lt_brbseq",    "rbt_rnaseq",    "rbt_brbseq"))

OUT_DIR <- "main"
OUT_T <- file.path("results", OUT_DIR)
OUT_F <- file.path("figures", OUT_DIR)
dir.create("input", showWarnings = FALSE)
dir.create(OUT_T, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_F, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# 2. INPUT FILES: one count matrix + one sample sheet per data set
# ==============================================================================
# Reads the standard count matrices and sample sheets made by
# 00_upstream/03_build_count_matrices.R (DATA_DIR = ../data), keeps the samples
# marked `analysed`, and writes one file pair per data set:
#   input/<file>_counts.csv.gz : column "gene", then one column per sample
#   input/<file>_samples.csv   : sample, group, conc (ug/L, measured), reference
#                                (TRUE for the reference group)
#
# Study design
#   Lake trout, 6PPD-quinone, 96 h: the same 20 fish were sequenced on both
#     platforms. Groups C2-C6 (4 fish each), measured 7.6, 3.4, 1.3, 0.58 and
#     0.22 ug/L. REFERENCE = C6 (0.22 ug/L): the BRB-seq solvent-control wells
#     do not match the RNA-seq solvent controls (PCMX), so no shared control
#     exists; C6 is used as the reference on both platforms and is fitted as a
#     data point at 0.22 ug/L. PCMX (RNA-seq) and SC wells (BRB-seq) are dropped.
#     INTERPRETATION: lake trout BMCs and tPODs are therefore relative to the
#     0.22 ug/L group, not to an unexposed control. They are valid for comparing
#     the two platforms (both use the same reference), but they are not
#     conventional control-based tPODs and should not be compared directly with
#     them. Setting C6 to 0 is NOT done: it would claim C6 is unexposed.
#   Rainbow trout, B[a]P: solvent control (0) and 0.064, 0.22, 1.0, 5.5 and
#     17 ug/L (measured). REFERENCE = solvent control. Water controls dropped.
#     3-5 fish per group (a few libraries failed QC upstream).

write_set <- function(counts, samples, name) {
  stopifnot(identical(colnames(counts), samples$sample))
  write.csv(data.frame(gene = rownames(counts), counts, check.names = FALSE),
            gzfile(file.path("input", paste0(name, "_counts.csv.gz"))), row.names = FALSE)
  write.csv(samples, file.path("input", paste0(name, "_samples.csv")), row.names = FALSE)
}

# Standard count matrices and sample sheets from 00_upstream/03_build_count_matrices.R
read_std <- function(sp, platform) {
  cts <- read.csv(file.path(DATA_DIR, "counts", paste0(sp, "_", platform, "_counts.csv")),
                  check.names = FALSE)
  m <- as.matrix(cts[, -1]); rownames(m) <- cts$gene_id
  smp <- read.csv(file.path(DATA_DIR, "samples", paste0(sp, "_samples.csv")))
  smp <- smp[smp$platform == platform, ]
  stopifnot(setequal(colnames(m), smp$sample_id))
  dropped <- smp$sample_id[!smp$analysed]
  message(sp, " ", platform, ": ", sum(smp$analysed), " samples analysed",
          if (length(dropped)) paste0("; not analysed: ", paste(dropped, collapse = ", ")))
  smp <- smp[smp$analysed, ]
  smp <- smp[order(-smp$measured_conc_ug_L * (sp == "lt"), smp$measured_conc_ug_L * (sp == "rbt"),
                   smp$sample_id), ]           # lake trout: high to low; rainbow trout: low to high
  m <- m[, smp$sample_id]
  sheet <- data.frame(sample = smp$sample_id,
                      # group label: lake trout C2-C6; rainbow trout SC or the concentration
                      group = if (sp == "lt") smp$group else
                              ifelse(smp$is_reference, "SC", paste0(smp$measured_conc_ug_L)),
                      conc = smp$measured_conc_ug_L, reference = smp$is_reference)
  list(m = m, s = sheet)
}
for (sp in c("lt", "rbt")) {
  x <- lapply(c(rnaseq = "rnaseq", brbseq = "brbseq"), function(p) read_std(sp, p))
  stopifnot(identical(rownames(x$rnaseq$m), rownames(x$brbseq$m)))   # same genes, same order
  for (p in names(x)) write_set(x[[p]]$m, x[[p]]$s, paste0(sp, "_", p))
}
rm(x)


# ==============================================================================
# 3. ANALYSIS OF ONE DATA SET (Steps 1-5)
# ==============================================================================

run_dataset <- function(ds) {
  message("== ", ds$species, " ", ds$platform)

  # ---- Step 1: read counts and sample sheet ---------------------------------
  cts <- read_csv(file.path("input", paste0(ds$file, "_counts.csv.gz")), show_col_types = FALSE)
  m <- as.matrix(cts[, -1]); rownames(m) <- cts$gene
  smp <- read_csv(file.path("input", paste0(ds$file, "_samples.csv")), show_col_types = FALSE)
  stopifnot(identical(colnames(m), smp$sample))
  ref <- unique(smp$group[smp$reference]); stopifnot(length(ref) == 1)
  grp <- relevel(factor(smp$group), ref)      # reference group = baseline level
  steps <- c(genes_in_annotation = nrow(m))   # genes left after each step

  # ---- Step 2: expression filter ---------------------------------------------
  # A gene is kept if at least one group (reference group included) passes:
  # RNA-seq: pooled CPM >= 5, i.e. the gene's counts summed over the group's
  #          replicates / the group's summed library size x 1e6;
  # BRB-seq: >= 2 UMIs in EVERY replicate of the group.
  # Including the reference keeps genes that are switched off by the exposure
  # (expressed in the reference, lost in the exposed groups). Same rule as the
  # manuscript's differential expression analysis.
  ok <- sapply(levels(grp), function(gg) {
    x <- m[, grp == gg, drop = FALSE]
    if (ds$platform == "RNA-seq") rowSums(x) / sum(x) * 1e6 >= SET$cpm_min
    else rowSums(x >= SET$umi_min) == ncol(x)
  })
  keep <- rowSums(ok) > 0
  m <- m[keep, ]
  steps["expressed"] <- nrow(m)

  # ---- Step 3: DESeq2 prefilter ----------------------------------------------
  # Model ~ group (each concentration its own level). DESeq2 normalizes for
  # library size (poscounts size factors: median of ratios using positive
  # counts only, robust to the zeros common in BRB-seq) and models counts with a
  # negative binomial distribution, so the low counts of BRB-seq are handled
  # directly. results() gives log2 fold change and Wald-test p-values for each
  # concentration vs the reference; padj = Benjamini-Hochberg across genes,
  # done separately for each concentration. Independent filtering and the
  # Cook's distance outlier check are off, as in the DEG analysis.
  dds <- DESeqDataSetFromMatrix(m, data.frame(grp, row.names = smp$sample), ~ grp)
  dds <- DESeq(dds, sfType = "poscounts", quiet = TRUE)
  de <- bind_rows(lapply(setdiff(levels(grp), ref), function(g) {
    r <- results(dds, contrast = c("grp", g, ref),
                 independentFiltering = FALSE, cooksCutoff = FALSE)
    tibble(gene = rownames(r), group = g, conc = smp$conc[match(g, smp$group)],
           log2fc = r$log2FoldChange, pvalue = r$pvalue, padj = r$padj)
  }))
  # One TRUE/FALSE column per cutoff: did the gene pass it for >= 1 concentration?
  flags <- tibble(gene = rownames(m))
  for (k in seq_len(nrow(CUTOFFS))) {
    pk <- de[[CUTOFFS$pcol[k]]]
    ok <- !is.na(pk) & pk <= SET$padj_max & abs(de$log2fc) >= log2(CUTOFFS$fold[k])
    flags[[paste0("pf_", CUTOFFS$name[k])]] <- flags$gene %in% de$gene[ok]
  }
  pass <- flags$gene[rowSums(as.matrix(flags[, -1])) > 0]   # genes to fit
  steps["pass_prefilter"] <- sum(flags[[paste0("pf_", MAIN_CUTOFF)]])

  # ---- Step 4: tcplfit2 concentration-response fits --------------------------
  # Response per sample = log2(DESeq2-normalized count + 1) minus the mean of the
  # reference group, so the reference sits at 0 and the response is a log2
  # fold change. Samples, not group means, are fitted (all replicates used).
  expr   <- log2(counts(dds, normalized = TRUE) + 1)
  is_ref <- smp$reference
  conc   <- smp$conc                      # measured concentrations (ug/L)
  g      <- as.character(grp)
  df_res <- length(g) - length(unique(g)) # residual df for the pooled SD

  fit_one <- function(gene) {
    y <- expr[gene, ]
    # Noise estimate: pooled within-group SD over all groups (sqrt of the
    # residual mean square of a one-way ANOVA; constant variance, as in
    # BMDExpress). With 3-5 fish per group, the SD of the reference group alone
    # is unstable (3-4 df) and can be tiny by chance, which gives tiny BMRs and
    # BMCs far below the tested range.
    sd1 <- sqrt(sum(tapply(y, g, function(v) sum((v - mean(v))^2))) / df_res)
    if (!is.finite(sd1) || sd1 <= 0) return(NULL)

    row <- list(conc   = conc,
                resp   = unname(y - mean(y[is_ref])),
                bmed   = 0,                     # baseline (reference = 0)
                cutoff = sd1 * SET$bmr_sd,      # hit-call threshold: 1 SD
                onesd  = sd1,                   # 1 SD, used for the BMR
                name   = gene)
    # concRespCore = tcplfit2's one-call wrapper: fits every model in
    # `fitmodels`, picks the best by AIC (aicc = FALSE), computes the
    # continuous hit call (conthits = TRUE), and the BMC with its confidence
    # interval at BMR = bmr_scale x onesd. errfun = "dt4": Student t errors
    # with 4 df (tcplfit2 default; robust to outlying samples).
    # poly2.biphasic = FALSE: the quadratic may not change direction.
    r <- tryCatch(
      concRespCore(row, fitmodels = SET$models, conthits = TRUE, aicc = FALSE,
                   bmr_scale = SET$bmr_sd, errfun = "dt4", poly2.biphasic = FALSE),
      error = function(e) data.frame(name = gene, fit_error = conditionMessage(e)))
    if ("fit_error" %in% names(r)) return(r)            # failed fits are kept and reported
    r <- as.data.frame(r[, intersect(names(r), c("name", "fit_method", "hitcall", "top", "ac50",
                                                  "bmd", "bmdl", "bmdu", "bmr", "cutoff"))])
    as.data.frame(lapply(r, function(c) if (is.list(c)) unlist(c) else c))
  }
  # Genes are independent, so they are fitted in parallel (forked processes;
  # Windows falls back to one core). Results do not depend on the core count.
  fits <- if (.Platform$OS.type == "windows" || CORES < 2) lapply(pass, fit_one) else
    mclapply(pass, fit_one, mc.cores = CORES, mc.set.seed = FALSE)
  # empty template, so a data set with no prefiltered genes still gives tables
  tmpl <- tibble(name = character(), fit_method = character(), hitcall = numeric(),
                 top = numeric(), ac50 = numeric(), bmd = numeric(), bmdl = numeric(),
                 bmdu = numeric(), bmr = numeric(), cutoff = numeric(), fit_error = character())
  fits <- bind_rows(tmpl, fits[!vapply(fits, is.null, TRUE)]) %>% rename(gene = name)
  n_err <- sum(!is.na(fits$fit_error))
  if (n_err) warning(ds$species, " ", ds$platform, ": ", n_err, " fits failed (see fit_error column)")
  fits <- left_join(fits, flags, by = "gene")
  is_main <- fits[[paste0("pf_", MAIN_CUTOFF)]]
  steps["fitted"] <- sum(is.na(fits$fit_error) & is_main)

  # ---- Step 5: BMC quality filters -------------------------------------------
  # tcplfit2 calls the benchmark concentration "bmd"; bmdl/bmdu = its lower and
  # upper confidence bounds (BMCL/BMCU in the text).
  lo <- min(conc[conc > 0]) / SET$low_fold     # lowest tested conc / 10
  hi <- max(conc)                              # highest tested conc
  fits <- fits %>% mutate(
    direction      = ifelse(top > 0, "up", "down"),
    pass_hitcall   = !is.na(hitcall) & hitcall >= SET$hitcall_min,
    pass_range     = is.finite(bmd) & bmd > 0 & bmd <= hi & bmd >= lo,
    pass_precision = is.finite(bmdl) & is.finite(bmdu) & bmdl > 0 &
                     bmdu / bmdl < SET$bmcu_bmcl_max,
    keep           = is.na(fit_error) & pass_hitcall & pass_range & pass_precision)
  steps["pass_hitcall"]   <- sum(fits$pass_hitcall & is_main)
  steps["genes_with_bmc"] <- sum(fits$keep & is_main)

  info <- tibble(species = ds$species, chemical = ds$chemical, platform = ds$platform)
  list(fits  = bind_cols(info, fits),
       deseq = bind_cols(info, de),
       steps = bind_cols(info, tibble(step = names(steps), genes = unname(steps))))
}

# Run all four data sets
res   <- lapply(seq_len(nrow(DATASETS)), function(i) run_dataset(DATASETS[i, ]))
fits  <- bind_rows(lapply(res, `[[`, "fits"))
steps <- bind_rows(lapply(res, `[[`, "steps"))
bmc   <- fits %>% filter(keep, .data[[paste0("pf_", MAIN_CUTOFF)]])   # gene BMCs for the main tPODs

# Genes with a BMC on each platform and on both
overlap <- bmc %>% group_by(species) %>% summarise(
  rnaseq = n_distinct(gene[platform == "RNA-seq"]),
  brbseq = n_distinct(gene[platform == "BRB-seq"]),
  shared = length(intersect(gene[platform == "RNA-seq"], gene[platform == "BRB-seq"])),
  .groups = "drop")


# ==============================================================================
# 4. tPODs (Step 6)
# ==============================================================================
# Three tPODs from each set of gene BMCs:
#   p10        : 10th percentile of all gene BMCs (R quantile type 7)
#   median20   : median of the 20 lowest gene BMCs
#   first_peak : first local maximum (from low to high concentration) of a
#                Gaussian kernel density of log10(BMC), Scott's bandwidth
#                (sd x n^(-1/5)); maxima below 1% of the highest density are
#                ignored (numerical noise where there are no genes)
# Only point estimates are reported (no bounds or confidence intervals).

kde_log <- function(x, from, to, n = 4096) {
  lx <- log10(x[is.finite(x) & x > 0])
  if (length(lx) < 3 || sd(lx) == 0) return(tibble(x = numeric(), y = numeric()))  # too few to smooth
  d  <- density(lx, bw = sd(lx) * length(lx)^(-1 / 5), n = n, from = from, to = to)
  tibble(x = 10^d$x, y = d$y)
}
first_peak <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (length(x) < 3) return(NA_real_)
  d  <- kde_log(x, log10(min(x)) - 1, log10(max(x)) + 1)
  if (!nrow(d)) return(NA_real_)
  pk <- which(diff(sign(diff(d$y))) == -2) + 1          # local maxima
  pk <- pk[d$y[pk] >= SET$peak_min * max(d$y)]
  if (length(pk)) d$x[pk[1]] else NA_real_
}
tpod_stats <- function(x) {
  x <- sort(x[is.finite(x)])
  if (!length(x)) return(c(p10 = NA_real_, median20 = NA_real_, first_peak = NA_real_))
  c(p10        = unname(quantile(x, 0.10, type = 7)),
    median20   = if (length(x) >= SET$n_low) median(x[seq_len(SET$n_low)]) else NA,
    first_peak = first_peak(x))
}

tp <- bmc %>% group_by(species, chemical, platform) %>% group_modify(function(d, k) {
  e <- tpod_stats(d$bmd)
  tibble(tpod = names(e), n_genes = nrow(d), estimate = e)
}) %>% ungroup()

ratio <- tp %>% select(species, tpod, platform, estimate) %>%
  pivot_wider(names_from = platform, values_from = estimate) %>%
  mutate(BRB_over_RNA = `BRB-seq` / `RNA-seq`)


# ==============================================================================
# 5. SAVE RESULTS (Step 8) -- before the figures, so a plotting problem
#    cannot lose the tables after the long fitting step
# ==============================================================================
#   tPOD_summary.csv            tPOD estimates, per species x platform
#   tPOD_ratio_BRB_over_RNA.csv BRB-seq / RNA-seq for each tPOD
#   genes_per_step.csv          genes left after each step
#   gene_bmc_kept.csv           every gene BMC used for the tPODs
#   tcplfit2_all_fits.csv       every fitted gene, with the filter flags
#   gene_overlap.csv            genes with a BMC on each platform / on both
#   deseq2_vs_reference.csv.gz  DESeq2 log2FC, p, adjusted p per concentration
#   settings_and_sessionInfo.txt  settings of this run and package versions
write_csv(tp,      file.path(OUT_T, "tPOD_summary.csv"))
write_csv(ratio,   file.path(OUT_T, "tPOD_ratio_BRB_over_RNA.csv"))
write_csv(steps,   file.path(OUT_T, "genes_per_step.csv"))
write_csv(bmc,     file.path(OUT_T, "gene_bmc_kept.csv"))
write_csv(fits,    file.path(OUT_T, "tcplfit2_all_fits.csv"))
write_csv(overlap, file.path(OUT_T, "gene_overlap.csv"))
write_csv(bind_rows(lapply(res, `[[`, "deseq")), file.path(OUT_T, "deseq2_vs_reference.csv.gz"))
writeLines(c(paste("Run: main   Date:", format(Sys.time())), "",
             capture.output(str(SET)), "", capture.output(sessionInfo())),
           file.path(OUT_T, "settings_and_sessionInfo.txt"))

# ==============================================================================
# 6. FIGURES (Step 7): one per species
# ==============================================================================
# Style A (chosen 2026-10-31): kernel density of log10 gene BMCs for both
# platforms (same bandwidth rule as the first-peak tPOD), filled under each
# curve, with each tPOD as a vertical line. Colour = platform (dark = RNA-seq,
# light = BRB-seq; lake trout in blues, rainbow trout in reds); line type =
# tPOD (solid = 10th percentile, dashed = median of 20 lowest, dotted = first
# peak). The other styles tried (B-D) are in scripts/archive_style_options.R.
# Size 3.5 x 2.6 in (ES&T single column), Arial (or its metric twin).

PAL  <- list("Lake trout"    = c("RNA-seq" = "#08306B", "BRB-seq" = "#6BAED6"),
             "Rainbow trout" = c("RNA-seq" = "#67000D", "BRB-seq" = "#E31A1C"))
MICRO <- intToUtf8(181)   # the micro sign as a UTF-8 character (works in any locale)
TLAB <- c(p10 = "10th percentile", median20 = "Median of 20 lowest", first_peak = "First peak")
TLTY <- setNames(c("solid", "22", "11"), TLAB)   # line type per tPOD
num  <- function(v) sub("\\.$", "", formatC(signif(v, 2), format = "fg", digits = 2, flag = "#"))
fams <- unique(systemfonts::system_fonts()$family)
FONT <- c("Arial", "Liberation Sans", "Helvetica")[c("Arial", "Liberation Sans", "Helvetica") %in% fams][1]
if (is.na(FONT)) FONT <- "sans"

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
TH <- theme_classic(base_size = 8, base_family = FONT) +
  theme(axis.text = element_text(colour = "black"), axis.line = element_line(linewidth = 0.4),
        axis.ticks = element_line(linewidth = 0.4))

conc_of <- function(sp) {                 # tested concentrations, from a sample sheet
  f <- c("Lake trout" = "lt_rnaseq", "Rainbow trout" = "rbt_rnaseq")[[sp]]
  sort(unique(read_csv(file.path("input", paste0(f, "_samples.csv")), show_col_types = FALSE)$conc))
}

species_figure <- function(sp) {
  pal  <- PAL[[sp]]
  tick <- conc_of(sp); tick <- tick[tick > 0]          # x-axis ticks = tested concentrations
  b <- bmc %>% filter(species == sp) %>% mutate(platform = factor(platform, names(pal)))
  t <- tp %>% filter(species == sp, !is.na(estimate)) %>%
    mutate(platform = factor(platform, names(pal)), tpod = factor(TLAB[tpod], TLAB))
  lim <- 10^(log10(range(c(b$bmd, tick), na.rm = TRUE)) + c(-0.15, 0.15))
  n <- b %>% count(platform)
  plab <- setNames(sprintf("%s (n = %s)", n$platform, format(n$n, big.mark = ",", trim = TRUE)),
                   as.character(n$platform))
  dens <- b %>% group_by(platform) %>%
    group_modify(~ kde_log(.x$bmd, log10(lim[1]), log10(lim[2]), 1024)) %>% ungroup()

  p <- ggplot() +
    geom_area(data = dens, aes(x, y, fill = platform), alpha = 0.15, position = "identity") +
    geom_line(data = dens, aes(x, y, colour = platform), linewidth = 0.7) +
    # tPOD lines: shown in the line-type legend only (horizontal key), so the
    # platform keys are plain lines instead of a "+" (curve + vertical line)
    geom_vline(data = t, aes(xintercept = estimate, colour = platform, linetype = tpod), linewidth = 0.55,
               key_glyph = "path", show.legend = c(colour = FALSE, fill = FALSE, linetype = TRUE)) +
    scale_x_log10(limits = lim, breaks = tick, labels = num(tick), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
    scale_colour_manual(values = pal, labels = plab, name = NULL) +
    scale_fill_manual(values = pal, labels = plab, name = NULL) +
    scale_linetype_manual(values = TLTY, name = NULL) +
    labs(x = paste0(unique(b$chemical), " (", MICRO, "g/L)"), y = "Probability Density Function") + TH +
    theme(legend.position = "top", legend.box = "vertical", legend.box.just = "left",
          legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"), legend.spacing.y = unit(0, "pt"),
          legend.spacing.x = unit(1, "pt"),
          legend.key.width = unit(14, "pt"), legend.key.height = unit(7, "pt"),
          legend.text = element_text(size = 6.5, margin = margin(l = 1.5, r = 4))) +
    guides(colour = guide_legend(order = 1), fill = guide_legend(order = 1),
           linetype = guide_legend(order = 2, override.aes = list(colour = "grey20")))

  f <- file.path(OUT_F, paste0("tPOD_distribution_", gsub(" ", "_", tolower(sp))))
  ggsave(paste0(f, ".pdf"),  p, width = 3.5, height = 2.6, device = PDF_DEV)
  ggsave(paste0(f, ".png"),  p, width = 3.5, height = 2.6, dpi = 600, device = ragg::agg_png)
  ggsave(paste0(f, ".tiff"), p, width = 3.5, height = 2.6, dpi = 600, device = ragg::agg_tiff,
         compression = "lzw")
  p
}
panels <- list()
for (sp in unique(bmc$species)) {
  panels[[sp]] <- tryCatch(species_figure(sp), error = function(e) {
    message("ERROR: figure for ", sp, " failed: ", conditionMessage(e)); NULL })
}

# Combined manuscript figure: (A) rainbow trout, (B) lake trout, side by side
# at ES&T double-column width (7 in). Needs the patchwork package.
sp_order <- intersect(c("Rainbow trout", "Lake trout"), names(panels))
if (requireNamespace("patchwork", quietly = TRUE) && length(sp_order) == 2 &&
    !any(vapply(panels[sp_order], is.null, logical(1)))) {
  pc <- patchwork::wrap_plots(panels[sp_order], nrow = 1) +
    patchwork::plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(family = FONT, face = "bold", size = 10),
          plot.margin = margin(4, 8, 2, 4))
  f <- file.path(OUT_F, "tPOD_distribution_combined")
  ggsave(paste0(f, ".pdf"),  pc, width = 7, height = 2.8, device = PDF_DEV)
  ggsave(paste0(f, ".png"),  pc, width = 7, height = 2.8, dpi = 600, device = ragg::agg_png)
  ggsave(paste0(f, ".tiff"), pc, width = 7, height = 2.8, dpi = 600, device = ragg::agg_tiff,
         compression = "lzw")
}


# Short summary in the console
print(steps %>% select(-chemical) %>%
        pivot_wider(names_from = c(species, platform), values_from = genes), width = 200)
print(tp, n = 50)
print(ratio)
print(overlap)
message("Done. Tables: ", normalizePath(OUT_T), "   Figures: ", normalizePath(OUT_F))
