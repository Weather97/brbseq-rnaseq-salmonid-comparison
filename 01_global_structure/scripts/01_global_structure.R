# =============================================================================
# 01_global_structure / 01_global_structure.R
# Author of the analysis: Alper James Alcaraz
# (was 01_global_expression_structure_and_coverage.qmd; converted to R, with the
#  input and output paths harmonized for the repository. Analysis code unchanged.)
#
# Run once per species, from the 01_global_structure folder:
#   SPECIES=lt  Rscript scripts/01_global_structure.R
#   SPECIES=rbt Rscript scripts/01_global_structure.R
#
# INPUTS  (from 00_upstream/03_build_count_matrices.R; DATA_DIR defaults to ../data)
#   data/counts/<species>_rnaseq_counts.csv, data/counts/<species>_brbseq_counts.csv
#   data/samples/<species>_samples.csv   (samples with analysed = TRUE)
#
# OUTPUTS
#   results/<species>/figures/   gene detection, PCA, Procrustes, sample matching
#   results/<species>/tables/    procrustes_*.csv, sample_matching_*.csv,
#                                gene_detection_concordance/*.csv (read by 02_figure1.R)
# =============================================================================
#' ----------------------------------------------------------------------
#' title: "BRBSeq and RNASeq concordance analysis (one species per run)"
#' subtitle: "1. Global expression structure and coverage"
#' author: "Alper James Alcaraz"
#' date: last-modified
#' format: html
#' params:
#'   data_dir: "data/raw"
#'   metadata_dir: "data/metadata"
#'   processed_dir: "data/processed"
#'   figure_dir: "results/figures"
#'   tables_dir: "results/tables"
#'   logs_dir: "logs"
#' ----------------------------------------------------------------------
#'
#' ## Load packages
#'
#' **Purpose:** Load the packages used for data import, wrangling, plotting, and plot composition.
#'
#' **Inputs:** Installed R packages.
#'
#' **Outputs:** Attached tidyverse and patchwork packages.
#'
#' **Packages:** tidyverse, patchwork.
#'
#' **Assumptions:** Both packages are already installed in the active R environment.
#'

# chunk label: load-packages
library(tidyverse)
library(patchwork)

#'
#' ## Project paths
#'
#' **Purpose:** Define input and output paths for this analysis.
#'
#' **Inputs:** Quarto path parameters or default project paths.
#'
#' **Outputs:** project_root, input_files, and output_dirs.
#'
#' **Packages:** None.
#'
#' **Assumptions:** The working directory is the project root.
#'

# chunk label: define-project-paths
# Harmonized for the repository: one species per run, chosen with SPECIES (lt or rbt).
# Run from the 01_global_structure folder:  SPECIES=lt Rscript scripts/01_global_structure.R
species <- Sys.getenv("SPECIES", "lt")
if (!species %in% c("lt", "rbt")) stop("Set SPECIES to lt or rbt")
data_root <- Sys.getenv("DATA_DIR", "../data")   # standard files from 00_upstream

project_root <- getwd()

processed_dir <- file.path(project_root, "results", species, "processed")
figure_dir <- file.path(project_root, "results", species, "figures")
tables_dir <- file.path(project_root, "results", species, "tables")
gene_detection_tables_dir <- file.path(tables_dir, "gene_detection_concordance")
logs_dir <- file.path(project_root, "results", species, "logs")

input_files <- list(
  rnaseq_counts = file.path(data_root, "counts", paste0(species, "_rnaseq_counts.csv")),
  brbseq_counts = file.path(data_root, "counts", paste0(species, "_brbseq_counts.csv")),
  metadata = file.path(data_root, "samples", paste0(species, "_samples.csv"))
)

output_dirs <- list(
  processed = processed_dir,
  figures = figure_dir,
  tables = tables_dir,
  gene_detection_tables = gene_detection_tables_dir,
  logs = logs_dir
)

walk(output_dirs, dir.create, recursive = TRUE, showWarnings = FALSE)

#'
#' ## Load metadata and count matrices
#'
#' **Purpose:** Load sample metadata and raw counts from the supplied no-control matrices for both platforms.
#'
#' **Inputs:** Original, unnormalized count tables in `data/raw/` and metadata in `data/metadata/`.
#'
#' **Outputs:** sample_metadata, rnaseq_counts_raw, and brbseq_counts_raw.
#'
#' **Packages:** readr.
#'
#' **Assumptions:** The original no-control count matrices contain `geneid`. RNASeq sample headers are harmonized with the metadata in the next chunk; BRBSeq headers already match.
#'

# chunk label: load-input-data
# Standard sample sheet -> the columns this analysis uses. Only samples marked
# analysed = TRUE are used (lake trout: C2-C6 fish; rainbow trout: solvent
# control and the five B[a]P groups; water controls not used).
sample_metadata <- read_csv(input_files$metadata, show_col_types = FALSE) |>
  filter(analysed) |>
  transmute(
    sample_id,
    platform = if_else(platform == "rnaseq", "RNASeq", "BRBSeq"),
    pair_key,
    group,
    replicate,
    analysis_concentration_ug_L = measured_conc_ug_L
  ) |>
  group_by(pair_key) |>
  mutate(pair_status = if (n_distinct(platform) == 2) "shared" else paste(platform, "only")) |>
  ungroup()

read_standard_counts <- function(path) {
  read_csv(path, name_repair = "minimal", show_col_types = FALSE) |>
    rename(geneid = gene_id) |>
    select(geneid, any_of(sample_metadata$sample_id))
}
rnaseq_counts_raw <- read_standard_counts(input_files$rnaseq_counts)
brbseq_counts_raw <- read_standard_counts(input_files$brbseq_counts)

#'
#' ## Harmonize sample headers
#'
#' **Purpose:** Check that the count-matrix sample IDs match the sample sheet (no renaming is needed with the standard files).
#'
#' **Inputs:** `rnaseq_counts_raw` and `sample_metadata`.
#'
#' **Outputs:** `rnaseq_counts_raw` with metadata-aligned sample column names.
#'
#' **Packages:** dplyr.
#'
#' **Assumptions:** Original RNASeq headers (for example, `C6R1`) match metadata `pair_key`. BRBSeq headers already match metadata `sample_id`. The gene identifier column remains `geneid`.
#'

# chunk label: harmonize-sample-headers
# Not needed: the standard count matrices already use the sample IDs of the
# sample sheet (RNA_<group>_<replicate>, BRB_<group>_<replicate>).
stopifnot(
  setequal(names(rnaseq_counts_raw)[-1], sample_metadata$sample_id[sample_metadata$platform == "RNASeq"]),
  setequal(names(brbseq_counts_raw)[-1], sample_metadata$sample_id[sample_metadata$platform == "BRBSeq"])
)

#'
#' ## Figures set up
#'
#' **Purpose:** Set shared figure dimensions and visual mappings.
#'
#' **Inputs:** sample_metadata with `analysis_concentration_ug_L` values.
#'
#' **Outputs:** Shared concentration levels, platform colors and shapes, concentration opacity, and figure defaults.
#'
#' **Packages:** ggplot2, knitr.
#'
#' **Assumptions:** Concentrations are the measured concentrations in the standard sample sheet (lake trout: C2 = 7.6, C3 = 3.4, C4 = 1.3, C5 = 0.58, C6 = 0.22 µg/L).
#'

# chunk label: set-figure-conventions
concentration_levels <- as.character(sort(unique(sample_metadata$analysis_concentration_ug_L))) 

platform_colors <- c(
  "BRBSeq" = "#2166AC",
  "RNASeq" = "#B2182B"
)

platform_shapes <- c(
  "RNASeq" = 16,
  "BRBSeq" = 17
)

concentration_alpha <- setNames( 
  seq(0.35, 1.00, length.out = length(concentration_levels)),
  concentration_levels
)

figure_width <- 8
figure_height <- 6
figure_dpi <- 300

knitr::opts_chunk$set(
  fig.width = figure_width,
  fig.height = figure_height,
  dpi = figure_dpi
)

#'
#' ## Gene-detection coverage
#' This figure shows detected genes per sample and genes detected in every replicate within each platform–concentration group. Concentrations are categorical on the x-axis. Blue and red identify BRBSeq and RNASeq; symbol shape reinforces platform, and opacity increases with concentration. Both panels share the same y-axis scale and 10,000-gene breaks.
#'
#' **Purpose:** Compare gene detection across platforms and concentration groups.
#'
#' **Inputs:** rnaseq_counts_raw, brbseq_counts_raw, sample_metadata, figure_dir
#'
#' **Outputs:** A displayed figure saved under figure_dir.
#'
#' **Packages:** tidyverse, patchwork
#'
#' **Assumptions:** Counts greater than zero define detection. There are no controls. All-replicate detection is calculated separately for each platform and measured-concentration group.
#'

# chunk label: plot-gene-detection-by-concentration
counts_long <- bind_rows(
  rnaseq_counts_raw %>%
    pivot_longer(
      cols = -geneid,
      names_to = "sample_id",
      values_to = "count"
    ) %>%
    mutate(platform = "RNASeq"),
  brbseq_counts_raw %>%
    pivot_longer(
      cols = -geneid,
      names_to = "sample_id",
      values_to = "count"
    ) %>%
    mutate(platform = "BRBSeq")
) %>%
  left_join(
    sample_metadata %>%
      select(sample_id, analysis_concentration_ug_L), 
    by = "sample_id"
  ) %>%
  mutate(
    concentration = factor(
      analysis_concentration_ug_L,
      levels = as.numeric(concentration_levels),
      labels = concentration_levels
    )
  )

sample_detection <- counts_long %>%
  group_by(platform, concentration, sample_id) %>%
  summarise(
    detected_genes = sum(count > 0, na.rm = TRUE),
    .groups = "drop"
  )

group_detection <- counts_long %>%
  group_by(platform, concentration, geneid) %>%
  summarise(
    detected_in_all_replicates = sum(count > 0, na.rm = TRUE) == n(),
    .groups = "drop"
  ) %>%
  group_by(platform, concentration) %>%
  summarise(
    detected_genes = sum(detected_in_all_replicates),
    .groups = "drop"
  )

all_detection_values <- c(
  sample_detection$detected_genes,
  group_detection$detected_genes
)

y_lower <- floor(min(all_detection_values, na.rm = TRUE) / 10000) * 10000
y_upper <- ceiling(max(all_detection_values, na.rm = TRUE) / 10000) * 10000

if (y_lower == y_upper) y_upper <- y_lower + 10000

detection_y_scale <- scale_y_continuous(
  breaks = seq(y_lower, y_upper, by = 10000),
  limits = c(y_lower, y_upper),
  labels = scales::label_number(scale = 0.001, suffix = "k"),
  expand = expansion(mult = c(0, 0))
)

sample_plot <- ggplot(
  sample_detection,
  aes(
    x = concentration,
    y = detected_genes,
    color = platform,
    shape = platform,
    alpha = concentration
  )
) +
  geom_point(
    position = position_jitter(width = 0.06, height = 0),
    size = 3.5
  ) +
  scale_color_manual(
    name = "Platform",
    values = platform_colors,
    breaks = names(platform_colors),
    guide = guide_legend(
      override.aes = list(shape = 16, alpha = 1)
    )
  ) +
  scale_shape_manual(
    values = platform_shapes,
    guide = "none"
  ) +
  scale_alpha_manual(
    values = concentration_alpha,
    breaks = concentration_levels,
    drop = FALSE,
    guide = "none"
  ) +
  detection_y_scale +
  labs(
    title = "Detected genes per sample",
    x = "Concentration (µg/L)",
    y = "Genes detected (count > 0)"
  )

group_plot <- ggplot(
  group_detection,
  aes(
    x = concentration,
    y = detected_genes,
    color = platform,
    shape = platform,
    alpha = concentration
  )
) +
  geom_point(
    position = position_dodge(width = 0.35),
    size = 3.8
  ) +
  scale_color_manual(values = platform_colors) +
  scale_shape_manual(values = platform_shapes) +
  scale_alpha_manual(
    values = concentration_alpha,
    breaks = concentration_levels,
    drop = FALSE
  ) +
  detection_y_scale +
  labs(
    title = "Genes detected in every replicate within each group",
    x = "Concentration (µg/L)",
    y = "Genes detected in all replicates"
  ) +
  guides(
    color = "none",
    shape = "none",
    alpha = "none"
  )

coverage_figure <- sample_plot / group_plot +
  plot_layout(guides = "collect") &
  theme_minimal(base_size = 12) &
  theme(legend.position = "bottom")

ggsave(
  filename = file.path(figure_dir, "gene_detection_by_concentration.png"),
  plot = coverage_figure,
  width = 8,
  height = 6,
  dpi = 300
)

print(coverage_figure)

#'
#' ## 1.1 PCA with Procrustes analysis
#' Because each RNASeq and BRBSeq pair represents the same RNA, this PCA uses only samples with a shared `pair_key`. Matching is necessary for the later Procrustes comparison, which compares positions of the same samples across platforms. All 20 lake trout samples have matching RNASeq and BRBSeq entries in the supplied metadata. 
#'
#' The script normalizes and variance-stabilizes each platform separately, then runs a separate PCA for each platform using the shared gene IDs. It applies no expression-count filter. Point labels use pair_key so the same RNA can be identified across panels. The PCA coordinates are descriptive; Procrustes analysis will quantify agreement between the configurations. 
#'
#' **Purpose:** Visualize sample structure separately for matched RNASeq and BRBSeq samples.
#'
#' **Inputs:** rnaseq_counts_raw, brbseq_counts_raw, sample_metadata, figure_dir
#'
#' **Outputs:** A displayed PCA figure saved under figure_dir.
#'
#' **Packages:** tidyverse, patchwork, DESeq2, SummarizedExperiment, ggrepel
#'
#' **Assumptions:** pair_key identifies the same RNA sample across platforms. Counts are non-negative integers. Each platform is normalized and transformed separately. No count-based gene filtering is applied; PCA uses the common gene identifiers.
#'

# chunk label: matched-sample-pca

matched_metadata <- sample_metadata %>%
  filter(platform %in% c("RNASeq", "BRBSeq")) %>%
  group_by(pair_key) %>%
  filter(n_distinct(platform) == 2, n() == 2) %>%
  ungroup() %>%
  arrange(pair_key, platform) %>%
  mutate(
    concentration = factor(
      as.character(analysis_concentration_ug_L),
      levels = concentration_levels
    )
  )

rnaseq_metadata <- matched_metadata %>%
  filter(platform == "RNASeq") %>%
  arrange(pair_key)

brbseq_metadata <- matched_metadata %>%
  filter(platform == "BRBSeq") %>%
  arrange(pair_key)

make_count_matrix <- function(count_data, sample_ids) {
  count_data %>%
    select(geneid, all_of(sample_ids)) %>%
    column_to_rownames("geneid") %>%
    as.matrix()
}

rnaseq_count_matrix <- make_count_matrix(
  rnaseq_counts_raw,
  rnaseq_metadata$sample_id
)

brbseq_count_matrix <- make_count_matrix(
  brbseq_counts_raw,
  brbseq_metadata$sample_id
)

storage.mode(rnaseq_count_matrix) <- "integer"
storage.mode(brbseq_count_matrix) <- "integer"

common_gene_ids <- intersect(
  rownames(rnaseq_count_matrix),
  rownames(brbseq_count_matrix)
)

rnaseq_count_matrix <- rnaseq_count_matrix[
  common_gene_ids,
  ,
  drop = FALSE
]

brbseq_count_matrix <- brbseq_count_matrix[
  common_gene_ids,
  ,
  drop = FALSE
]

make_coldata <- function(metadata) {
  coldata <- metadata %>%
    select(sample_id, pair_key, concentration) %>%
    as.data.frame()

  rownames(coldata) <- coldata$sample_id
  coldata
}

rnaseq_coldata <- make_coldata(rnaseq_metadata)
brbseq_coldata <- make_coldata(brbseq_metadata)

transform_counts <- function(count_matrix, coldata) {
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = coldata,
    design = ~ 1
  )

  dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")

  transformed <- DESeq2::varianceStabilizingTransformation(
    dds,
    blind = TRUE
  )

  SummarizedExperiment::assay(transformed)
}

rnaseq_vst <- transform_counts(
  rnaseq_count_matrix,
  rnaseq_coldata
)

brbseq_vst <- transform_counts(
  brbseq_count_matrix,
  brbseq_coldata
)

make_pca_data <- function(vst_matrix, metadata) {
  pca <- prcomp(
    t(vst_matrix),
    center = TRUE,
    scale. = FALSE
  )

  variance_explained <- pca$sdev^2 / sum(pca$sdev^2) * 100

  scores <- as.data.frame(pca$x) %>%
    rownames_to_column("sample_id") %>%
    left_join(
      metadata %>%
        select(sample_id, pair_key, platform, concentration),
      by = "sample_id"
    )

  list(
    scores = scores,
    variance_explained = variance_explained
  )
}

rnaseq_pca <- make_pca_data(rnaseq_vst, rnaseq_metadata)
brbseq_pca <- make_pca_data(brbseq_vst, brbseq_metadata)

rnaseq_scores <- rnaseq_pca$scores %>%
  select(pair_key, starts_with("PC")) %>%
  column_to_rownames("pair_key") %>%
  as.matrix()

brbseq_scores <- brbseq_pca$scores %>%
  select(pair_key, starts_with("PC")) %>%
  column_to_rownames("pair_key") %>%
  as.matrix()

procrustes_metadata <- rnaseq_pca$scores %>%
  select(pair_key, concentration)

if (ncol(rnaseq_scores) < 10 || ncol(brbseq_scores) < 10) {
  stop("At least 10 principal components are required for the planned tests.")
}

plot_pca <- function(pca_result, platform_name) {
  ggplot(
    pca_result$scores,
    aes(
      x = PC1,
      y = PC2,
      color = platform,
      shape = platform,
      alpha = concentration
    )
  ) +
    geom_point(size = 3.5) +
    ggrepel::geom_text_repel(
      aes(label = pair_key),
      color = "black",
      size = 3,
      max.overlaps = Inf
    ) +
    scale_color_manual(values = platform_colors, guide = "none") +
    scale_shape_manual(values = platform_shapes, guide = "none") +
    scale_alpha_manual(
      values = concentration_alpha,
      drop = FALSE,
      guide = "none"
    ) +
    labs(
      title = platform_name,
      x = sprintf(
        "PC1 (%.1f%% variance)",
        pca_result$variance_explained[1]
      ),
      y = sprintf(
        "PC2 (%.1f%% variance)",
        pca_result$variance_explained[2]
      )
    ) +
    theme_minimal(base_size = 12)
}

rnaseq_pca_plot <- plot_pca(rnaseq_pca, "RNASeq")
brbseq_pca_plot <- plot_pca(brbseq_pca, "BRBSeq")

matched_pca_figure <- rnaseq_pca_plot | brbseq_pca_plot

ggsave(
  filename = file.path(figure_dir, "matched_sample_pca.png"),
  plot = matched_pca_figure,
  width = 12,
  height = 6,
  dpi = 300
)

print(matched_pca_figure)

#'
#' ## Procrustes comparison
#' The primary test uses the first five PCs; the first two and first ten PCs are sensitivity checks. The unrestricted permutation test evaluates overall configuration agreement. A second test restricts permutations within concentration groups to check whether the result is driven mainly by shared treatment structure. PROTEST reports a correlation-like configuration-agreement statistic and its permutation test.  
#'
#' The overlay aligns the two configurations using PC1 and PC2. It connects each matched pair and labels the shared pair_key. Residual distances in the overlay are calculated from the aligned two-PC coordinates; five PCs remain the primary Procrustes test. 
#'
#' ##################
#' Structure or configuration means the pattern of relationships among samples when each sample is represented by its overall expression profile.
#'
#' In the PCA, each sample is a point. Samples with more similar expression profiles tend to appear closer together; samples with more different profiles tend to appear farther apart. The configuration is the set of point positions and their relative distances. Procrustes aligns the two platforms’ point patterns, allowing for differences in orientation and scale, then measures how closely the patterns correspond.
#'
#' So “strong agreement in configuration” means the platforms place matched samples in a similar overall pattern — for example, similar samples or concentration groups tend to be near one another. It does not mean the platforms produced equivalent expression values for each gene.
#' ###################
#'
#' **Purpose:** Test overall agreement between matched sample configurations using five PCs, then create a two-PC overlay that labels only the five most separated pairs.
#'
#' **Inputs:** rnaseq_scores and brbseq_scores, with matched samples in rows and PCs in columns.
#'
#' **Outputs:** Procrustes test and residual tables saved under tables_dir; the alignment figure saved under figure_dir.
#'
#' **Packages:** tidyverse, vegan, ggrepel
#'
#' **Assumptions:** Rows are identified by pair_key and contain the same matched samples. The first five columns contain PC1 through PC5. The five-PC permutation test is the primary test; the two-PC overlay is descriptive.
#'

# chunk label: procrustes-comparison

library(tidyverse)
library(vegan)
library(ggrepel)

# Recalculate the PCA scores needed for the 2-, 5-, and 10-PC tests.
rnaseq_scores <- prcomp(
  t(rnaseq_vst),
  center = TRUE,
  scale. = FALSE,
  rank. = 10
)$x

brbseq_scores <- prcomp(
  t(brbseq_vst),
  center = TRUE,
  scale. = FALSE,
  rank. = 10
)$x

# Replace sample IDs with pair_key so scores align across platforms.
rnaseq_pair_keys <- rnaseq_metadata$pair_key[
  match(rownames(rnaseq_scores), rnaseq_metadata$sample_id)
]

brbseq_pair_keys <- brbseq_metadata$pair_key[
  match(rownames(brbseq_scores), brbseq_metadata$sample_id)
]

if (anyNA(rnaseq_pair_keys) || anyNA(brbseq_pair_keys)) {
  stop("Could not match PCA scores to sample pair_key values.")
}

rownames(rnaseq_scores) <- rnaseq_pair_keys
rownames(brbseq_scores) <- brbseq_pair_keys

if (!setequal(rownames(rnaseq_scores), rownames(brbseq_scores))) {
  stop("RNASeq and BRBSeq PCA scores do not contain the same pair_key values.")
}

if (ncol(rnaseq_scores) < 10 || ncol(brbseq_scores) < 10) {
  stop("At least 10 principal components are required for the planned tests.")
}

# Match the BRBSeq scores to the RNASeq sample order.
brbseq_scores_aligned <- brbseq_scores[
  rownames(rnaseq_scores),
  ,
  drop = FALSE
]

# Match concentration labels to the score-matrix row order.
matched_concentration <- rnaseq_metadata$concentration[
  match(rownames(rnaseq_scores), rnaseq_metadata$pair_key)
]

if (anyNA(matched_concentration)) {
  stop("Could not match concentration labels to the RNASeq PCA scores.")
}

# Run one Procrustes test and return its numeric summary.
run_protest <- function(n_pcs, n_permutations, permutation_scheme, seed) {
  set.seed(seed)

  permutation_control <- if (permutation_scheme == "Within concentration") {
    permute::how(
      nperm = n_permutations,
      blocks = matched_concentration
    )
  } else {
    permute::how(nperm = n_permutations)
  }

  fit <- vegan::protest(
    X = rnaseq_scores[, seq_len(n_pcs), drop = FALSE],
    Y = brbseq_scores_aligned[, seq_len(n_pcs), drop = FALSE],
    permutations = permutation_control
  )

  tibble(
    n_pcs = n_pcs,
    permutation_scheme = permutation_scheme,
    procrustes_correlation = unname(fit$t0),
    p_value = unname(fit$signif),
    n_permutations = n_permutations
  )
}

procrustes_test_results <- bind_rows(
  run_protest(2, 9999, "Unrestricted", 1202),
  run_protest(5, 9999, "Unrestricted", 1202),
  run_protest(10, 9999, "Unrestricted", 1202),
  run_protest(5, 9999, "Within concentration", 1202)
)

readr::write_csv(
  procrustes_test_results,
  file.path(tables_dir, "procrustes_test_results.csv")
)

procrustes_test_table <- procrustes_test_results |>
  mutate(
    procrustes_correlation = sprintf("%.3f", procrustes_correlation),
    p_value = sprintf("%.4f", p_value)
  )

knitr::kable(
  procrustes_test_table,
  caption = "Procrustes tests of agreement between matched BRBSeq and RNASeq samples",
  col.names = c(
    "Number of PCs",
    "Permutation scheme",
    "Procrustes correlation",
    "Permutation p-value",
    "Permutations"
  ),
  align = c("r", "l", "r", "r", "r")
)

# Fit the two-PC alignment used for the descriptive overlay.
overlay_fit <- vegan::procrustes(
  X = rnaseq_scores[, 1:2, drop = FALSE],
  Y = brbseq_scores_aligned[, 1:2, drop = FALSE],
  symmetric = TRUE
)

overlay_pairs <- tibble(
  pair_key = rownames(rnaseq_scores),
  rnaseq_pc1 = overlay_fit$X[, 1],
  rnaseq_pc2 = overlay_fit$X[, 2],
  brbseq_pc1 = overlay_fit$Yrot[, 1],
  brbseq_pc2 = overlay_fit$Yrot[, 2]
) |>
  mutate(
    residual_distance = sqrt(
      (rnaseq_pc1 - brbseq_pc1)^2 +
        (rnaseq_pc2 - brbseq_pc2)^2
    ),
    label_pc1 = (rnaseq_pc1 + brbseq_pc1) / 2,
    label_pc2 = (rnaseq_pc2 + brbseq_pc2) / 2
  ) |>
  arrange(desc(residual_distance))

readr::write_csv(
  overlay_pairs,
  file.path(tables_dir, "procrustes_pc1_pc2_residuals.csv")
)

top_separated_pairs <- overlay_pairs |>
  slice_head(n = 5)

overlay_points <- bind_rows(
  overlay_pairs |>
    transmute(
      pair_key,
      platform = "BRBSeq",
      pc1 = brbseq_pc1,
      pc2 = brbseq_pc2
    ),
  overlay_pairs |>
    transmute(
      pair_key,
      platform = "RNASeq",
      pc1 = rnaseq_pc1,
      pc2 = rnaseq_pc2
    )
) |>
  mutate(platform = factor(platform, levels = c("BRBSeq", "RNASeq")))

procrustes_overlay_plot <- ggplot() +
  geom_segment(
    data = overlay_pairs,
    aes(
      x = brbseq_pc1,
      y = brbseq_pc2,
      xend = rnaseq_pc1,
      yend = rnaseq_pc2
    ),
    color = "grey65",
    linewidth = 0.5
  ) +
  geom_point(
    data = overlay_points,
    aes(x = pc1, y = pc2, color = platform, shape = platform),
    size = 3
  ) +
  ggrepel::geom_text_repel(
    data = top_separated_pairs,
    aes(x = label_pc1, y = label_pc2, label = pair_key),
    size = 3.5,
    min.segment.length = 0,
    seed = 1202
  ) +
  scale_color_manual(values = platform_colors) +
  scale_shape_manual(values = platform_shapes) +
  guides(shape = "none") +
  labs(
    title = "Procrustes alignment of matched samples",
    x = "Aligned dimension 1",
    y = "Aligned dimension 2",
    color = "Platform"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

print(procrustes_overlay_plot)

ggsave(
  file.path(figure_dir, "procrustes_pc1_pc2_overlay.png"),
  plot = procrustes_overlay_plot,
  width = 8,
  height = 7,
  dpi = 300
)

#'
#' ### Results
#'
#' Table: Procrustes tests of agreement between matched BRBSeq and RNASeq samples
#'
#' | Number of PCs|Permutation scheme   | Procrustes correlation| Permutation p-value| Permutations|
#' |-------------:|:--------------------|----------------------:|-------------------:|------------:|
#' |             2|Unrestricted         |                  0.979|              0.0001|         9999|
#' |             5|Unrestricted         |                  0.923|              0.0001|         9999|
#' |            10|Unrestricted         |                  0.932|              0.0001|         9999|
#' |             5|Within concentration |                  0.923|              0.0001|         9999|
#'
#' The very high two-PC correlation (0.979) indicates that the two platforms reproduce nearly identical broad arrangements of the 20 samples after Procrustes alignment.
#'
#' Agreement remains strong with 5 and 10 PCs, indicating that concordance extends beyond the first two dimensions.
#'
#' The within-concentration permutation test significance indicates that agreement cannot be explained solely by grouping samples according to exposure concentration.
#'
#' The largest two-PC residual distances occur for C2R1 (0.0843), C3R4 (0.0719), and C2R4 (0.0686). These represent relatively greater disagreement in sample positioning, but are not sufficient evidence to classify these samples as outliers.
#'
#' ## 1.2 Cross-platform sample-matching correlations
#' This compares each matched BRBSeq sample with every matched RNASeq sample. Genes are centered within each platform before calculating Spearman correlations, reducing the influence of stable differences in gene abundance. The summaries compare matched pairs with mismatched pairs, including mismatches within the same concentration group.
#'
#' **Purpose:** Calculate cross-platform sample-matching correlations after centering each gene within platform, then summarize whether matched samples correlate more strongly than mismatched samples.
#'
#' **Inputs:** sample_metadata, rnaseq_vst, and brbseq_vst from the data-loading and normalization sections.
#'
#' **Outputs:** Correlation summary, sample ranks, and pairwise correlations saved under tables_dir; the heatmap saved under figure_dir.
#'
#' **Packages:** tidyverse, ggplot2, and knitr, loaded in the setup sections.
#'
#' **Assumptions:** pair_key identifies the same biological RNA sample across platforms. The VST matrices have gene identifiers in rows and sample identifiers in columns. No gene-detection filter is applied here. Match sample metadata across platforms using pair_key.
#'

# chunk label: cross-platform-sample-matching-correlations
rnaseq_samples <- sample_metadata |>
  filter(platform == "RNASeq", !is.na(pair_key)) |>
  transmute(
    pair_key,
    rnaseq_sample_id = sample_id,
    rnaseq_concentration_ug_L = analysis_concentration_ug_L 
  )

brbseq_samples <- sample_metadata |>
  filter(platform == "BRBSeq", !is.na(pair_key)) |>
  transmute(
    pair_key,
    brbseq_sample_id = sample_id,
    brbseq_concentration_ug_L = analysis_concentration_ug_L 
  )

matched_sample_pairs <- inner_join(
  brbseq_samples,
  rnaseq_samples,
  by = "pair_key"
) |>
  mutate(concentration_ug_L = rnaseq_concentration_ug_L) |>
  arrange(concentration_ug_L, pair_key)

# Use all gene identifiers shared by the two VST matrices.
common_genes <- intersect(
  rownames(brbseq_vst),
  rownames(rnaseq_vst)
)

brbseq_matrix <- brbseq_vst[
  common_genes,
  matched_sample_pairs$brbseq_sample_id,
  drop = FALSE
]

rnaseq_matrix <- rnaseq_vst[
  common_genes,
  matched_sample_pairs$rnaseq_sample_id,
  drop = FALSE
]

# Label columns by pair_key so matched samples share the same column name.
colnames(brbseq_matrix) <- matched_sample_pairs$pair_key
colnames(rnaseq_matrix) <- matched_sample_pairs$pair_key

# Center each gene within its platform across the matched samples.
brbseq_centered <- sweep(
  brbseq_matrix,
  MARGIN = 1,
  STATS = rowMeans(brbseq_matrix),
  FUN = "-"
)

rnaseq_centered <- sweep(
  rnaseq_matrix,
  MARGIN = 1,
  STATS = rowMeans(rnaseq_matrix),
  FUN = "-"
)

# Rank and normalize each sample's gene values.
# The crossproduct of these columns equals pairwise Spearman correlations.
rank_and_normalize_columns <- function(x) {
  ranked <- apply(x, 2, rank, ties.method = "average")
  dimnames(ranked) <- dimnames(x)

  centered_ranks <- sweep(
    ranked,
    MARGIN = 2,
    STATS = colMeans(ranked),
    FUN = "-"
  )

  sweep(
    centered_ranks,
    MARGIN = 2,
    STATS = sqrt(colSums(centered_ranks^2)),
    FUN = "/"
  )
}

brbseq_ranked <- rank_and_normalize_columns(brbseq_centered)
rnaseq_ranked <- rank_and_normalize_columns(rnaseq_centered)

cross_platform_correlations <- crossprod(
  brbseq_ranked,
  rnaseq_ranked
)

# Convert the correlation matrix to long format and identify pair types.
correlation_long <- as.data.frame(
  as.table(cross_platform_correlations)
) |>
  as_tibble() |>
  rename(
    brbseq_pair_key = Var1,
    rnaseq_pair_key = Var2,
    spearman_correlation = Freq
  ) |>
  left_join(
    matched_sample_pairs |>
      select(pair_key, concentration_ug_L) |>
      rename(
        brbseq_pair_key = pair_key,
        brbseq_concentration_ug_L = concentration_ug_L
      ),
    by = "brbseq_pair_key"
  ) |>
  left_join(
    matched_sample_pairs |>
      select(pair_key, concentration_ug_L) |>
      rename(
        rnaseq_pair_key = pair_key,
        rnaseq_concentration_ug_L = concentration_ug_L
      ),
    by = "rnaseq_pair_key"
  ) |>
  mutate(
    is_matched = brbseq_pair_key == rnaseq_pair_key,
    same_concentration =
      brbseq_concentration_ug_L == rnaseq_concentration_ug_L
  )

# Summarize matched, all mismatched, and within-concentration mismatched pairs.
correlation_summary <- bind_rows(
  correlation_long |>
    filter(is_matched) |>
    mutate(comparison_group = "Matched pairs"),
  correlation_long |>
    filter(!is_matched) |>
    mutate(comparison_group = "All mismatched pairs"),
  correlation_long |>
    filter(!is_matched, same_concentration) |>
    mutate(comparison_group = "Mismatched pairs within concentration")
) |>
  group_by(comparison_group) |>
  summarise(
    n_pairs = n(),
    median_correlation = median(spearman_correlation),
    lower_quartile = quantile(spearman_correlation, 0.25),
    upper_quartile = quantile(spearman_correlation, 0.75),
    .groups = "drop"
  )

readr::write_csv(
  correlation_summary,
  file.path(tables_dir, "sample_matching_correlation_summary.csv")
)

knitr::kable(
  correlation_summary,
  caption = "Cross-platform sample-pair correlation summaries",
  digits = 3,
  col.names = c(
    "Comparison",
    "Number of pairs",
    "Median Spearman correlation",
    "25th percentile",
    "75th percentile"
  )
)

# Rank each matched RNASeq counterpart among all RNASeq samples,
# and among RNASeq samples from the same concentration group.
overall_ranks <- correlation_long |>
  group_by(brbseq_pair_key) |>
  mutate(overall_rank = min_rank(desc(spearman_correlation))) |>
  filter(is_matched) |>
  ungroup() |>
  select(
    pair_key = brbseq_pair_key,
    matched_correlation = spearman_correlation,
    overall_rank
  )

within_concentration_ranks <- correlation_long |>
  filter(same_concentration) |>
  group_by(brbseq_pair_key) |>
  mutate(
    within_concentration_rank =
      min_rank(desc(spearman_correlation))
  ) |>
  filter(is_matched) |>
  ungroup() |>
  select(
    pair_key = brbseq_pair_key,
    within_concentration_rank
  )

sample_matching_ranks <- matched_sample_pairs |>
  select(
    pair_key,
    brbseq_sample_id,
    rnaseq_sample_id,
    concentration_ug_L
  ) |>
  left_join(overall_ranks, by = "pair_key") |>
  left_join(within_concentration_ranks, by = "pair_key") |>
  mutate(
    matched_pair_ranked_first = overall_rank == 1,
    matched_pair_ranked_first_within_concentration =
      within_concentration_rank == 1
  )

readr::write_csv(
  sample_matching_ranks,
  file.path(tables_dir, "sample_matching_ranks.csv")
)

knitr::kable(
  sample_matching_ranks,
  caption = "Rank of each matched RNASeq sample among cross-platform correlations",
  digits = 3
)

# Plot the full cross-platform correlation matrix.
correlation_plot_data <- correlation_long |>
  mutate(
    brbseq_pair_key = factor(
      brbseq_pair_key,
      levels = rev(matched_sample_pairs$pair_key)
    ),
    rnaseq_pair_key = factor(
      rnaseq_pair_key,
      levels = matched_sample_pairs$pair_key
    )
  )

sample_matching_plot <- ggplot(
  correlation_plot_data,
  aes(
    x = rnaseq_pair_key,
    y = brbseq_pair_key,
    fill = spearman_correlation
  )
) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_point(
    data = filter(correlation_plot_data, is_matched),
    aes(x = rnaseq_pair_key, y = brbseq_pair_key),
    inherit.aes = FALSE,
    shape = 4,
    color = "#B2182B",
    size = 2.5,
    stroke = 1
  ) +
  scale_fill_gradient(
    low = "#F2F2F2",
    high = "#333333",
    name = "Spearman\ncorrelation"
  ) +
  coord_equal() +
  labs(
    title = "Cross-platform sample-matching correlations",
    x = "RNASeq sample",
    y = "BRBSeq sample"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    legend.position = "right"
  )

print(sample_matching_plot)

ggsave(
  file.path(figure_dir, "sample_matching_correlation_heatmap.png"),
  plot = sample_matching_plot,
  width = 9,
  height = 8,
  dpi = 300
)

# Save all cross-platform correlation values in long format.
readr::write_csv(
  correlation_long,
  file.path(tables_dir, "sample_matching_correlations.csv")
)

#'
#' ### Results
#'
#' 20/20
#'  Correctly matched
#'
#' Every BRBSeq sample ranked its corresponding RNASeq sample first, both overall and within its concentration group.
#'
#' Interpretation
#'
#' The median matched-sample correlation (0.2395) is greater than both the overall mismatched correlation (−0.0148) and the within-concentration mismatched correlation (0.1009).
#'
#' Although the absolute matched correlations are modest, these are correlations calculated from gene-centred expression values, rather than correlations dominated by differences in average gene abundance. Their relative separation is more informative than their absolute magnitudes.
#'
#' The fact that all 20 samples are correctly identified provides particularly compelling evidence that the platforms retain corresponding sample-specific expression patterns.
#'
#' The smallest margin between a matched correlation and the strongest mismatched correlation for the same BRBSeq sample is approximately 0.0221 (C2R4). Thus, no sample-matching failures occurred, although some matches are more distinct than others.
#'
#' ## 1.3 Gene-detection concordance
#'
#' This compares which genes are detected in matched BRBSeq and RNASeq samples. A gene is considered detected in a sample when its raw count is greater than zero. The analysis summarizes genes detected by both platforms, only by BRBSeq, or only by RNASeq, and compares detection prevalence across concentrations and abundance levels.
#'
#' **Purpose:** Compare gene detection in matched BRBSeq and RNASeq samples, summarize detection prevalence by platform and concentration, and list unpaired samples.
#'
#' **Inputs:** rnaseq_counts_raw and brbseq_counts_raw: raw count tables with a geneid column and sample columns named with RNA_ or BRB_ prefixes. sample_metadata: metadata with sample_id, platform, pair_key, pair_status, and analysis_concentration_ug_L. tables_dir: directory for exported result tables.
#'
#' **Outputs:** CSV files containing per-gene detection status for each matched pair, pair-level overlap summaries, detection prevalence, group summaries, and unpaired samples.
#'
#' **Packages:** tidyverse
#'
#' **Assumptions:** Counts greater than zero define detection. The explicit pair_key in sample_metadata defines sample pairs. Only samples present in both count tables and marked shared in the metadata are used for paired comparisons. The count tables contain the same harmonized gene universe.
#'

# chunk label: gene-detection-concordance
minimum_count <- 1L # <<<<<<< EDIT

# Check required columns and IDs.
required_metadata_columns <- c(
  "sample_id", 
  "platform", 
  "pair_key", 
  "pair_status", 
  "analysis_concentration_ug_L"
)

missing_metadata_columns <- setdiff(
  required_metadata_columns,
  names(sample_metadata)
)

if (length(missing_metadata_columns) > 0) {
  stop(
    "sample_metadata is missing required columns: ",
    paste(missing_metadata_columns, collapse = ", ")
  )
}

if (!"geneid" %in% names(rnaseq_counts_raw)) {
  stop("rnaseq_counts_raw must contain a geneid column.")
}

if (!"geneid" %in% names(brbseq_counts_raw)) {
  stop("brbseq_counts_raw must contain a geneid column.")
}

if (anyDuplicated(sample_metadata$sample_id)) {
  stop("sample_metadata contains duplicated sample_id values.")
}

if (anyDuplicated(rnaseq_counts_raw$geneid)) {
  stop("rnaseq_counts_raw contains duplicated geneid values.")
}

if (anyDuplicated(brbseq_counts_raw$geneid)) {
  stop("brbseq_counts_raw contains duplicated geneid values.")
}

# Identify sample columns from their platform prefixes.
rnaseq_sample_columns <- names(rnaseq_counts_raw)[
  grepl("^RNA_", names(rnaseq_counts_raw)) # <<<<<<< EDIT
]

brbseq_sample_columns <- names(brbseq_counts_raw)[
  grepl("^BRB_", names(brbseq_counts_raw)) # <<<<<<< EDIT
]

if (length(rnaseq_sample_columns) == 0 ||
    length(brbseq_sample_columns) == 0) {
  stop("Could not find sample columns with RNA_ and BRB_ prefixes.")
}

count_sample_ids <- c(rnaseq_sample_columns, brbseq_sample_columns)

# Keep metadata rows for samples actually present in the count tables.
metadata_for_counts <- sample_metadata %>%
  mutate(
    sample_id = as.character(sample_id),
    pair_key = as.character(pair_key),
    platform = as.character(platform)
  ) %>%
  filter(sample_id %in% count_sample_ids)

missing_sample_metadata <- setdiff(
  count_sample_ids,
  metadata_for_counts$sample_id
)

if (length(missing_sample_metadata) > 0) {
  stop(
    "These count-table samples are missing from sample_metadata: ",
    paste(missing_sample_metadata, collapse = ", ")
  )
}

# Check that count-table prefixes agree with the platform in the metadata.
prefix_platform_check <- metadata_for_counts %>%
  mutate(
    prefix_platform = case_when(
      str_detect(sample_id, "^RNA_") ~ "RNASeq",
      str_detect(sample_id, "^BRB_") ~ "BRBSeq",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(is.na(prefix_platform) | platform != prefix_platform)

if (nrow(prefix_platform_check) > 0) {
  stop(
    "Some sample IDs have a platform prefix that conflicts with ",
    "sample_metadata$platform."
  )
}

# Require the same evaluated gene universe on both platforms.
rnaseq_gene_ids <- as.character(rnaseq_counts_raw$geneid)
brbseq_gene_ids <- as.character(brbseq_counts_raw$geneid)

if (!setequal(rnaseq_gene_ids, brbseq_gene_ids)) {
  stop(
    "The count tables do not contain the same gene universe. ",
    "Harmonize gene IDs and the evaluated gene universe before continuing."
  )
}

# Align BRBSeq rows to the RNASeq gene order.
brbseq_counts_aligned <- brbseq_counts_raw[
  match(rnaseq_gene_ids, brbseq_gene_ids),
]

# Check for duplicate pair keys within a platform.
duplicate_pair_keys <- metadata_for_counts %>%
  count(pair_key, platform) %>%
  filter(n > 1)

if (nrow(duplicate_pair_keys) > 0) {
  stop(
    "A pair_key occurs more than once within a platform. ",
    "Review the pairing metadata before continuing."
  )
}

# Identify keys represented by both platforms in the count tables.
pair_presence <- metadata_for_counts %>%
  distinct(pair_key, platform) %>%
  count(pair_key, name = "n_platforms")

observed_shared_keys <- pair_presence %>%
  filter(n_platforms == 2) %>%
  pull(pair_key)

# Verify that shared keys have the same analysis concentration.
shared_pair_concentrations <- metadata_for_counts %>%
  filter(pair_key %in% observed_shared_keys) %>%
  select(pair_key, platform, analysis_concentration_ug_L) %>%
  pivot_wider(
    names_from = platform,
    values_from = analysis_concentration_ug_L
  )

concentration_mismatches <- shared_pair_concentrations %>%
  filter(
    is.na(RNASeq) |
      is.na(BRBSeq) |
      RNASeq != BRBSeq
  )

if (nrow(concentration_mismatches) > 0) {
  stop(
    "At least one shared pair_key has different analysis concentrations ",
    "across platforms. Review concentration_mismatches."
  )
}

# Use metadata-designated shared pairs that are present in both count tables.
paired_sample_info <- metadata_for_counts %>%
  filter(
    pair_key %in% observed_shared_keys,
    pair_status == "shared"
  )

valid_pair_keys <- paired_sample_info %>%
  distinct(pair_key) %>%
  pull(pair_key)

if (length(valid_pair_keys) == 0) {
  stop("No shared sample pairs are available in both count tables.")
}

# List unpaired samples. These remain eligible for platform-level prevalence
# summaries but are excluded from the paired overlap calculations.
unpaired_sample_info <- metadata_for_counts %>%
  filter(!pair_key %in% valid_pair_keys) %>%
  select(
    pair_key,
    sample_id,
    platform,
    analysis_concentration_ug_L,
    pair_status
  ) %>%
  arrange(pair_key, platform)

# Convert the count tables to long format.
rnaseq_counts_long <- rnaseq_counts_raw %>%
  select(geneid, all_of(rnaseq_sample_columns)) %>%
  pivot_longer(
    cols = all_of(rnaseq_sample_columns),
    names_to = "sample_id",
    values_to = "count"
  ) %>%
  mutate(platform = "RNASeq")

brbseq_counts_long <- brbseq_counts_aligned %>%
  select(geneid, all_of(brbseq_sample_columns)) %>%
  pivot_longer(
    cols = all_of(brbseq_sample_columns),
    names_to = "sample_id",
    values_to = "count"
  ) %>%
  mutate(platform = "BRBSeq")

counts_long <- bind_rows(
  rnaseq_counts_long,
  brbseq_counts_long
) %>%
  mutate(
    geneid = as.character(geneid),
    sample_id = as.character(sample_id)
  )

if (anyNA(counts_long$count)) {
  stop("The raw count tables contain missing count values.")
}

if (any(counts_long$count < 0)) {
  stop("The raw count tables contain negative counts.")
}

# Calculate detection prevalence by platform and concentration.
gene_detection_prevalence <- counts_long %>%
  left_join(
    metadata_for_counts %>%
      select(sample_id, pair_key, analysis_concentration_ug_L),
    by = "sample_id"
  ) %>%
  mutate(detected = count >= minimum_count) %>%
  group_by(platform, analysis_concentration_ug_L, geneid) %>%
  summarise(
    n_samples = n(),
    n_samples_detected = sum(detected),
    detection_prevalence = n_samples_detected / n_samples,
    .groups = "drop"
  )

# Calculate detection status for each gene in each matched sample pair.
paired_detection <- counts_long %>%
  filter(sample_id %in% paired_sample_info$sample_id) %>%
  left_join(
    paired_sample_info %>%
      select(
        sample_id,
        pair_key,
        analysis_concentration_ug_L
      ),
    by = "sample_id"
  ) %>%
  mutate(detected = count >= minimum_count) %>%
  select(
    geneid,
    pair_key,
    analysis_concentration_ug_L,
    platform,
    detected
  ) %>%
  pivot_wider(
    names_from = platform,
    values_from = detected
  )

if (!all(c("RNASeq", "BRBSeq") %in% names(paired_detection))) {
  stop("Paired detection data do not contain both platforms.")
}

if (anyNA(paired_detection$RNASeq) ||
    anyNA(paired_detection$BRBSeq)) {
  stop("Some genes are missing detection values within a matched pair.")
}

pair_gene_detection <- paired_detection %>%
  mutate(
    detection_status = case_when(
      BRBSeq & RNASeq  ~ "Detected by both",
      BRBSeq & !RNASeq ~ "BRBSeq only",
      !BRBSeq & RNASeq ~ "RNASeq only",
      TRUE             ~ "Detected by neither"
    )
  )

# Summarize detection overlap for each matched pair.
pair_detection_summary <- pair_gene_detection %>%
  group_by(pair_key, analysis_concentration_ug_L) %>%
  summarise(
    n_genes_both = sum(BRBSeq & RNASeq),
    n_genes_brbseq_only = sum(BRBSeq & !RNASeq),
    n_genes_rnaseq_only = sum(!BRBSeq & RNASeq),
    n_genes_neither = sum(!BRBSeq & !RNASeq),
    n_genes_detected_union = n_genes_both +
      n_genes_brbseq_only +
      n_genes_rnaseq_only,
    jaccard_index = if_else(
      n_genes_detected_union > 0,
      n_genes_both / n_genes_detected_union,
      NA_real_
    ),
    .groups = "drop"
  ) %>%
  arrange(analysis_concentration_ug_L, pair_key)

# Summarize genes detected at least once and in every replicate per group.
group_detection_summary <- gene_detection_prevalence %>%
  group_by(platform, analysis_concentration_ug_L) %>%
  summarise(
    n_genes_detected_at_least_once = sum(n_samples_detected > 0),
    n_genes_detected_in_all_samples = sum(n_samples_detected == n_samples),
    .groups = "drop"
  )

# Export results.
readr::write_csv(
  pair_gene_detection,
  file.path(gene_detection_tables_dir, "pair_gene_detection.csv")
)

readr::write_csv(
  pair_detection_summary,
  file.path(gene_detection_tables_dir, "pair_detection_summary.csv")
)

readr::write_csv(
  gene_detection_prevalence,
  file.path(gene_detection_tables_dir, "gene_detection_prevalence.csv")
)

readr::write_csv(
  group_detection_summary,
  file.path(gene_detection_tables_dir, "group_detection_summary.csv")
)

readr::write_csv(
  unpaired_sample_info,
  file.path(gene_detection_tables_dir, "unpaired_samples.csv")
)

# Save and display the number of complete pairs and excluded unpaired samples.
pair_coverage_summary <- tibble(
  n_matched_pairs = length(valid_pair_keys),
  n_unpaired_samples = nrow(unpaired_sample_info)
)

readr::write_csv(
  pair_coverage_summary,
  file.path(gene_detection_tables_dir, "pair_coverage_summary.csv")
)

pair_coverage_summary

#'
#' ### Results
#' RNASeq detects approximately 39,600–39,800 genes in at least one replicate per concentration, whereas BRBSeq detects approximately 28,900–30,700.
#'
#' The difference becomes more pronounced when considering reproducible detection across all four replicates. RNASeq consistently detects approximately 35,600–36,400 genes in every replicate, compared with 19,800–22,500 for BRBSeq.
#'
#' This indicates that RNASeq provides broader and more consistent gene detection under the sequencing conditions used. 
#'
#' 1.3.2 Paired gene-detection overlap
#' MEDIAN JACCARD INDEX
#' 0.664
#' Range 0.609–0.693 across 20 pairs
#'
#' MATCHED PAIRS
#' 20/20
#' No unpaired samples
#'
#' Gene-detection category	Median genes per pair
#' Detected by both	25,320
#' BRBSeq only	130
#' RNASeq only	12,723
#' Detected by neither	8,216
#'
#' Median overlap across matched pairs
#'
#' Both (~66.4%)
#' RNASeq only (~33.3%)
#' BRBSeq only (~0.3%)
#'
#' Approximate proportions of the detected-gene union, calculated from the median category counts. Genes detected by neither platform are excluded.
#' The overlap is strongly asymmetric. Across matched samples, the median proportion of BRBSeq-detected genes also detected by RNASeq is approximately 99.5%. In contrast, BRBSeq detects approximately 66.6% of the genes detected by RNASeq.
#'
#' The median Jaccard index increases modestly from approximately 0.634 at the two lowest concentrations to 0.684 at 3.40 µg/L, before decreasing slightly at 7.60 µg/L.
#'
#' This pattern suggests some variation in detection overlap across concentrations, but it should remain descriptive. There is insufficient evidence here to attribute the variation to exposure concentration rather than sample-level differences in sequencing depth or transcript abundance.
#'
#' Implications for platform concordance
#' The gene-detection findings qualify the strong agreement observed in PCA, Procrustes, and sample matching.
#' - Sample-level agreement is strong. Both platforms preserve sample-specific expression patterns.
#' - Gene-detection coverage is unequal. RNASeq consistently detects substantially more genes, particularly when detection is required across all four replicates.
#' - BRBSeq detection is largely nested within RNASeq detection. Almost every BRBSeq-detected gene is also observed by RNASeq.
#'
#' **Purpose:** Visualize gene-detection overlap for matched BRBSeq–RNASeq sample pairs.
#'
#' **Inputs:** pair_gene_detection and pair_detection_summary: objects created by the gene-detection-concordance block. figure_dir: directory for exported figures.
#'
#' **Outputs:** Detection-overlap and Jaccard figures saved under figure_dir.
#'
#' **Packages:** tidyverse
#'
#' **Assumptions:** Detection status and Jaccard values were calculated using the same gene universe and detection threshold in the gene-detection-concordance block. The overlap bars show only genes detected by at least one platform; genes detected by neither platform are excluded from the bar denominator.
#'

# chunk label: plot-gene-detection-concordance
# chunk fig-width: 10
# chunk fig-height: 7

pair_order <- pair_detection_summary %>%
  arrange(analysis_concentration_ug_L, pair_key) %>%
  pull(pair_key)

# Prepare proportions of detected genes in each category for each pair.
overlap_plot_data <- pair_gene_detection %>%
  filter(detection_status != "Detected by neither") %>%
  count(
    pair_key,
    analysis_concentration_ug_L,
    detection_status,
    name = "n_genes"
  ) %>%
  group_by(pair_key, analysis_concentration_ug_L) %>%
  mutate(proportion = n_genes / sum(n_genes)) %>%
  ungroup() %>%
  mutate(
    pair_key = factor(pair_key, levels = pair_order),
    analysis_concentration_ug_L = factor(
      as.character(analysis_concentration_ug_L),
      levels = concentration_levels
    ),
    detection_status = factor(
      detection_status,
      levels = c(
        "Detected by both",
        "BRBSeq only",
        "RNASeq only"
      )
    )
  )

overlap_plot <- ggplot(
  overlap_plot_data,
  aes(
    x = pair_key,
    y = proportion,
    fill = detection_status
  )
) +
  geom_col(width = 0.8) +
  facet_wrap(
    ~analysis_concentration_ug_L,
    scales = "free_x",
    labeller = label_both
  ) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_fill_manual(
    values = c(
      "Detected by both" = "#4D9221",
      "BRBSeq only" = "#2166AC",
      "RNASeq only" = "#B2182B"
    ),
    drop = FALSE
  ) +
  labs(
    title = "Gene-detection overlap in matched samples",
    x = "Matched sample pair",
    y = "Share of genes detected by at least one platform",
    fill = "Detection category",
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    panel.grid.major.x = element_blank()
  )

ggsave(
  filename = file.path(
    figure_dir,
    "gene_detection_overlap_by_pair.png"
  ),
  plot = overlap_plot,
  width = 10,
  height = 7,
  dpi = 300
)

print(overlap_plot)

# Prepare the pair-level Jaccard plot and concentration medians.
jaccard_plot_data <- pair_detection_summary %>%
  filter(!is.na(jaccard_index)) %>%
  mutate(
    pair_key = factor(pair_key, levels = pair_order),
    analysis_concentration_ug_L = factor(
      as.character(analysis_concentration_ug_L),
      levels = concentration_levels
    )
  )

jaccard_medians <- jaccard_plot_data %>%
  group_by(analysis_concentration_ug_L) %>%
  summarise(
    median_jaccard = median(jaccard_index),
    .groups = "drop"
  )

jaccard_plot <- ggplot(
  jaccard_plot_data,
  aes(
    x = analysis_concentration_ug_L,
    y = jaccard_index
  )
) +
  geom_point(
    position = position_jitter(width = 0.10, height = 0, seed = 1),
    size = 2.8,
    alpha = 0.85
  ) +
  geom_text(
    aes(label = pair_key),
    position = position_jitter(width = 0.10, height = 0, seed = 1),
    vjust = -0.8,
    size = 2.7,
    check_overlap = TRUE
  ) +
  geom_point(
    data = jaccard_medians,
    aes(
      x = analysis_concentration_ug_L,
      y = median_jaccard
    ),
    inherit.aes = FALSE,
    shape = 95,
    size = 10,
    color = "black"
  ) +
  scale_y_continuous(
    labels = scales::label_number(accuracy = 0.01),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    title = "Detection overlap between matched samples",
    subtitle = "Points show individual pairs; horizontal marks show concentration medians",
    x = "Concentration (µg/L)",
    y = "Jaccard index",
    caption = "Jaccard index = genes detected by both / genes detected by either."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank()
  )

ggsave(
  filename = file.path(
    figure_dir,
    "gene_detection_jaccard_by_concentration.png"
  ),
  plot = jaccard_plot,
  width = 8,
  height = 6,
  dpi = 300
)

print(jaccard_plot)

#'
#' ### Results
#'
#' Across 20 matched lake trout samples, gene-detection overlap between BRBSeq and RNASeq was relatively consistent, with Jaccard indices ranging from approximately 0.61 to 0.69. Most genes detected by BRBSeq were also detected by RNASeq, whereas RNASeq consistently identified a substantial additional set of genes. This asymmetric detection pattern was observed across all five measured concentrations, indicating that BRBSeq captured a smaller subset of the expressed transcriptome under the sequencing conditions evaluated.
#'

# chunk label: summarize-gene-detection-prevalence
# Summarize prevalence bins using all samples.
# All supplied lake trout sample pairs are matched; no controls are included. 
prevalence_bins <- c(
  "0%",
  ">0–<25%",
  "25–<50%",
  "50–<75%",
  "75–<100%",
  "100%"
)

all_sample_prevalence_summary <- gene_detection_prevalence %>%
  mutate(
    prevalence_bin = case_when(
      detection_prevalence == 0 ~ "0%",
      detection_prevalence > 0 & detection_prevalence < 0.25 ~ ">0–<25%",
      detection_prevalence >= 0.25 & detection_prevalence < 0.50 ~ "25–<50%",
      detection_prevalence >= 0.50 & detection_prevalence < 0.75 ~ "50–<75%",
      detection_prevalence >= 0.75 & detection_prevalence < 1 ~ "75–<100%",
      detection_prevalence == 1 ~ "100%",
      TRUE ~ NA_character_
    ),
    prevalence_bin = factor(prevalence_bin, levels = prevalence_bins)
  ) %>%
  count(
    platform,
    analysis_concentration_ug_L,
    prevalence_bin,
    name = "n_genes"
  ) %>%
  group_by(platform, analysis_concentration_ug_L) %>%
  mutate(
    percent_genes = 100 * n_genes / sum(n_genes)
  ) %>%
  ungroup() %>%
  arrange(analysis_concentration_ug_L, platform, prevalence_bin)

# Estimate detection prevalence within matched pairs only.
matched_gene_prevalence <- pair_gene_detection %>%
  group_by(analysis_concentration_ug_L, geneid) %>%
  summarise(
    n_matched_pairs = n_distinct(pair_key),
    RNASeq_prevalence = mean(RNASeq),
    BRBSeq_prevalence = mean(BRBSeq),
    .groups = "drop"
  )

# Summarize matched-sample prevalence bins by platform and concentration.
matched_prevalence_summary <- matched_gene_prevalence %>%
  pivot_longer(
    cols = c(RNASeq_prevalence, BRBSeq_prevalence),
    names_to = "platform",
    values_to = "detection_prevalence"
  ) %>%
  mutate(
    platform = recode(
      platform,
      RNASeq_prevalence = "RNASeq",
      BRBSeq_prevalence = "BRBSeq"
    ),
    prevalence_bin = case_when(
      detection_prevalence == 0 ~ "0%",
      detection_prevalence > 0 & detection_prevalence < 0.25 ~ ">0–<25%",
      detection_prevalence >= 0.25 & detection_prevalence < 0.50 ~ "25–<50%",
      detection_prevalence >= 0.50 & detection_prevalence < 0.75 ~ "50–<75%",
      detection_prevalence >= 0.75 & detection_prevalence < 1 ~ "75–<100%",
      detection_prevalence == 1 ~ "100%",
      TRUE ~ NA_character_
    ),
    prevalence_bin = factor(prevalence_bin, levels = prevalence_bins)
  ) %>%
  count(
    platform,
    analysis_concentration_ug_L,
    prevalence_bin,
    name = "n_genes"
  ) %>%
  group_by(platform, analysis_concentration_ug_L) %>%
  mutate(
    percent_genes = 100 * n_genes / sum(n_genes)
  ) %>%
  ungroup() %>%
  arrange(analysis_concentration_ug_L, platform, prevalence_bin)

# Summarize matched gene-pair detection categories.
# The detected-union percentage excludes genes detected by neither platform.
matched_status_summary <- pair_gene_detection %>%
  count(
    analysis_concentration_ug_L,
    detection_status,
    name = "n_gene_pair_observations"
  ) %>%
  group_by(analysis_concentration_ug_L) %>%
  mutate(
    percent_of_all_gene_pair_observations =
      100 * n_gene_pair_observations / sum(n_gene_pair_observations),
    n_detected_union = sum(
      n_gene_pair_observations[detection_status != "Detected by neither"]
    ),
    percent_of_detected_union = if_else(
      detection_status != "Detected by neither",
      100 * n_gene_pair_observations / n_detected_union,
      NA_real_
    )
  ) %>%
  ungroup() %>%
  arrange(analysis_concentration_ug_L, detection_status)

# Compare gene detection using 25%, 50%, and 75% matched-pair prevalence
# thresholds. A gene is considered detected on a platform when its prevalence
# is at or above the selected threshold.
matched_threshold_summary <- matched_gene_prevalence %>%
  crossing(prevalence_threshold = c(0.25, 0.50, 0.75)) %>%
  mutate(
    RNASeq_detected = RNASeq_prevalence >= prevalence_threshold,
    BRBSeq_detected = BRBSeq_prevalence >= prevalence_threshold,
    detection_class = case_when(
      RNASeq_detected & BRBSeq_detected ~ "Detected by both",
      !RNASeq_detected & BRBSeq_detected ~ "BRBSeq only",
      RNASeq_detected & !BRBSeq_detected ~ "RNASeq only",
      TRUE ~ "Detected by neither"
    )
  ) %>%
  count(
    analysis_concentration_ug_L,
    prevalence_threshold,
    detection_class,
    name = "n_genes"
  ) %>%
  pivot_wider(
    names_from = detection_class,
    values_from = n_genes,
    values_fill = 0
  ) %>%
  mutate(
    n_detected_union = `Detected by both` +
      `BRBSeq only` +
      `RNASeq only`,
    jaccard_index = if_else(
      n_detected_union > 0,
      `Detected by both` / n_detected_union,
      NA_real_
    )
  ) %>%
  arrange(analysis_concentration_ug_L, prevalence_threshold)

# Save the summaries and keep them displayed in the rendered document.
readr::write_csv(
  all_sample_prevalence_summary,
  file.path(gene_detection_tables_dir, "all_sample_prevalence_summary.csv")
)
readr::write_csv(
  matched_prevalence_summary,
  file.path(gene_detection_tables_dir, "matched_prevalence_summary.csv")
)
readr::write_csv(
  matched_status_summary,
  file.path(gene_detection_tables_dir, "matched_status_summary.csv")
)
readr::write_csv(
  matched_threshold_summary,
  file.path(gene_detection_tables_dir, "matched_threshold_summary.csv")
)

# Display the compact summaries in the rendered document.
all_sample_prevalence_summary
matched_prevalence_summary
matched_status_summary
matched_threshold_summary

#'
#' ### Results
#'
#' - The tables summarize gene-detection prevalence across all samples and matched pairs, including overlap at 25%, 50%, and 75% prevalence thresholds.
#'
#' **Purpose:** Assess whether genes detected by RNASeq but not BRBSeq have low RNASeq CPM, and quantify the RNASeq gene-assigned counts retained at CPM cutoffs.
#'
#' **Inputs:** rnaseq_counts_raw: raw RNASeq gene-count table with a geneid column and sample columns prefixed RNA_. sample_metadata: metadata with sample_id, platform, pair_key, and analysis_concentration_ug_L. pair_gene_detection: gene-level detection statuses for matched sample pairs. tables_dir: directory for exported summary tables.
#'
#' **Outputs:** RNASeq-only abundance, detection-status abundance, and CPM filter tables saved under gene_detection_tables_dir and displayed in the rendered document.
#'
#' **Packages:** tidyverse
#'
#' **Assumptions:** CPM is calculated from raw RNASeq gene counts divided by the total gene-assigned counts in each RNASeq sample. CPM describes RNASeq abundance only; it is not directly comparable with BRBSeq UMI counts. The analysis uses the matched sample pairs only.
#'

# chunk label: compare-rnaseq-abundance-of-platform-specific-detections
cpm_cutoffs <- c(0.5, 1, 2, 5, 10) # <<<<<<< EDIT

# Reuse the paired metadata and long RNASeq counts prepared above.
rna_pair_map <- paired_sample_info %>%
  filter(platform == "RNASeq") |>
  transmute(
    pair_key,
    rnaseq_sample_id = sample_id,
    analysis_concentration_ug_L
  )

rnaseq_cpm_long <- rnaseq_counts_long %>%
  select(geneid, sample_id, count) %>%
  mutate(geneid = as.character(geneid)) %>%
  group_by(sample_id) %>%
  mutate(
    library_size = sum(count),
    cpm = if_else(
      library_size > 0,
      count / library_size * 1e6,
      NA_real_
    )
  ) %>%
  ungroup()

if (anyNA(rnaseq_cpm_long$cpm)) {
  stop("CPM could not be calculated for at least one RNASeq sample.")
}

# Attach RNASeq CPM to the matched gene-level detection results.
pair_gene_cpm <- pair_gene_detection %>%
  mutate(
    geneid = as.character(geneid),
    pair_key = as.character(pair_key)
  ) %>%
  left_join(rna_pair_map, by = c("pair_key", "analysis_concentration_ug_L")) %>%
  left_join(
    rnaseq_cpm_long,
    by = c(
      "geneid" = "geneid",
      "rnaseq_sample_id" = "sample_id"
    )
  )

if (anyNA(pair_gene_cpm$cpm)) {
  stop(
    "Some matched gene–sample combinations lack an RNASeq CPM value. ",
    "Check gene IDs and sample metadata."
  )
}

# Summarize CPM abundance by detection category within each pair.
rna_status_abundance_summary <- pair_gene_cpm %>%
  filter(detection_status %in% c("RNASeq only", "Detected by both")) %>%
  group_by(
    pair_key,
    analysis_concentration_ug_L,
    detection_status
  ) %>%
  summarise(
    n_genes = n(),
    median_rnaseq_cpm = median(cpm),
    lower_quartile_rnaseq_cpm = quantile(cpm, 0.25),
    upper_quartile_rnaseq_cpm = quantile(cpm, 0.75),
    .groups = "drop"
  )

# For RNASeq-only genes, summarize how many fall below each CPM cutoff and
# how much of the RNASeq gene-assigned count total they represent.
rna_only_cpm_summary <- purrr::map_dfr(
  cpm_cutoffs,
  function(cutoff) {
    pair_gene_cpm %>%
      filter(detection_status == "RNASeq only") %>%
      group_by(
        pair_key,
        analysis_concentration_ug_L,
        rnaseq_sample_id
      ) %>%
      summarise(
        cpm_cutoff = cutoff,
        n_rnaseq_only_genes = n(),
        n_below_cutoff = sum(cpm < cutoff),
        percent_rnaseq_only_genes_below_cutoff =
          100 * n_below_cutoff / n_rnaseq_only_genes,
        n_at_or_above_cutoff = sum(cpm >= cutoff),
        percent_rnaseq_only_genes_at_or_above_cutoff =
          100 * n_at_or_above_cutoff / n_rnaseq_only_genes,
        median_rnaseq_only_cpm = median(cpm),
        counts_from_rnaseq_only_below_cutoff = sum(count[cpm < cutoff]),
        percent_assigned_counts_from_rnaseq_only_below_cutoff =
          100 * counts_from_rnaseq_only_below_cutoff / first(library_size),
        counts_from_rnaseq_only_at_or_above_cutoff = sum(count[cpm >= cutoff]),
        percent_assigned_counts_from_rnaseq_only_at_or_above_cutoff =
          100 * counts_from_rnaseq_only_at_or_above_cutoff /
          first(library_size),
        .groups = "drop"
      )
  }
)

# Summarize the overall genes and RNASeq counts retained above each cutoff.
rnaseq_cpm_filter_summary <- purrr::map_dfr(
  cpm_cutoffs,
  function(cutoff) {
    rnaseq_cpm_long %>%
      inner_join(rna_pair_map, by = c("sample_id" = "rnaseq_sample_id")) %>%
      group_by(
        pair_key,
        analysis_concentration_ug_L,
        sample_id
      ) %>%
      summarise(
        cpm_cutoff = cutoff,
        n_genes_total = n(),
        n_genes_retained = sum(cpm >= cutoff),
        percent_genes_retained = 100 * n_genes_retained / n_genes_total,
        gene_assigned_counts_total = sum(count),
        gene_assigned_counts_retained = sum(count[cpm >= cutoff]),
        percent_gene_assigned_counts_retained =
          100 * gene_assigned_counts_retained / gene_assigned_counts_total,
        .groups = "drop"
      )
  }
)

# Export the compact summaries.
readr::write_csv(
  rna_only_cpm_summary,
  file.path(gene_detection_tables_dir, "rnaseq_only_gene_cpm_summary.csv")
)

readr::write_csv(
  rna_status_abundance_summary,
  file.path(gene_detection_tables_dir, "rnaseq_cpm_by_detection_status.csv")
)

readr::write_csv(
  rnaseq_cpm_filter_summary,
  file.path(gene_detection_tables_dir, "rnaseq_cpm_filter_summary.csv")
)

# Display summaries in the R session.
rna_only_cpm_summary
rna_status_abundance_summary
rnaseq_cpm_filter_summary

#'
#' ### Results
#'
#' Gene-detection prevalence differed substantially between BRBSeq and RNASeq. Across five measured 6PPD-quinone concentrations, RNASeq consistently detected approximately 77–78% of evaluated genes in all four biological replicates, compared with 43–48% for BRBSeq. Gene-detection overlap decreased as the minimum prevalence threshold increased, with Jaccard indices ranging from 0.725–0.766 for detection in at least one replicate to 0.605–0.656 for detection in at least three replicates. This decrease was accompanied by a substantial number of genes meeting the prevalence threshold exclusively in RNASeq, whereas comparatively few genes met the threshold exclusively in BRBSeq. These findings indicate that although BRBSeq detected a largely overlapping subset of genes, RNASeq provided substantially broader and more reproducible gene detection under the sequencing conditions evaluated.
#'
#' ### Figures for 1.3
#' ### A. RNASeq abundance by detection status
#' For each matched sample, this compares the median RNASeq CPM of genes detected by both platforms with the median CPM of genes detected only by RNASeq. The plot connects the two sample-level medians for each matched pair and uses boxplots to summarize the distribution of these medians across samples. Any abundance separation must be assessed using the lake trout results. This panel summarizes abundance; it does not show gene-by-gene agreement.
#'
#' ### B. RNASeq-only genes below the CPM cutoff
#' For each sample, this shows what percentage of its RNASeq-only genes fall below 0.5, 1, or 2 CPM. The percentage rises as the cutoff increases because more genes fall below a higher threshold. The boxplots summarize variation across matched samples.
#'
#' ### C. Counts from below-cutoff RNASeq-only genes
#' This shows what percentage of the sample’s total gene-assigned counts comes from RNASeq-only genes below each cutoff. It is a different denominator from panel B: panel B is a percentage of RNASeq-only genes; panel C is a percentage of all gene-assigned counts. This panel quantifies the contribution to total counts, without assuming it is small.
#'
#' **Purpose:** Summarize whether RNASeq-only detected genes tend to have lower RNASeq abundance, and show how CPM cutoffs affect the number of these genes and the share of total gene-assigned counts they contribute.
#'
#' **Inputs:** rna_status_abundance_summary: one row per matched sample and detection status, including the sample-level median RNASeq CPM. rna_only_cpm_summary: one row per matched sample and CPM cutoff, including the percentage of RNASeq-only genes below the cutoff and the percentage of total gene-assigned counts contributed by those genes. figure_dir: directory for the output figure.
#'
#' **Outputs:** A three-panel figure saved under figure_dir.
#'
#' **Packages:** dplyr, ggplot2, patchwork, scales
#'
#' **Assumptions:** The summaries were created in the preceding section. Percentages in rna_only_cpm_summary are on a 0–100 scale, and each cutoff includes the same matched sample pairs.
#'

# chunk label: plot-gene-detection-abundance-summary
# chunk fig-width: 11
# chunk fig-height: 9

abundance_plot_data <- rna_status_abundance_summary %>%
  filter(
    detection_status %in% c("Detected by both", "RNASeq only"),
    is.finite(median_rnaseq_cpm),
    median_rnaseq_cpm > 0
  ) %>%
  mutate(
    detection_status = factor(
      detection_status,
      levels = c("Detected by both", "RNASeq only")
    )
  )

cutoff_plot_data <- rna_only_cpm_summary %>%
  filter(
    is.finite(cpm_cutoff),
    is.finite(percent_rnaseq_only_genes_below_cutoff),
    is.finite(percent_assigned_counts_from_rnaseq_only_below_cutoff)
  ) %>%
  mutate(
    cpm_cutoff_label = factor(
      cpm_cutoff,
      levels = sort(unique(cpm_cutoff))
    )
  )

if (nrow(abundance_plot_data) == 0) {
  stop("No usable rows found in rna_status_abundance_summary.")
}

if (nrow(cutoff_plot_data) == 0) {
  stop("No usable rows found in rna_only_cpm_summary.")
}

abundance_status_check <- abundance_plot_data %>%
  count(pair_key, detection_status) %>%
  count(pair_key, name = "n_statuses") %>%
  filter(n_statuses != 2)

if (nrow(abundance_status_check) > 0) {
  stop(
    "Each pair_key must have both 'Detected by both' and 'RNASeq only' ",
    "rows in rna_status_abundance_summary."
  )
}

# Panel A: Boxplots summarize the distribution across samples of each
# sample's median CPM. Grey lines connect the paired sample medians.
p_abundance <- ggplot(
  abundance_plot_data,
  aes(
    x = detection_status,
    y = median_rnaseq_cpm
  )
) +
  geom_boxplot(
    aes(group = detection_status),
    width = 0.45,
    outlier.shape = NA,
    fill = "grey92",
    color = "grey35",
    linewidth = 0.6
  ) +
  geom_line(
    aes(group = pair_key),
    color = "grey65",
    linewidth = 0.45,
    alpha = 0.7
  ) +
  geom_point(
    aes(color = detection_status),
    size = 2.2,
    alpha = 0.9
  ) +
  scale_color_manual(
    values = c(
      "Detected by both" = "#2166AC",
      "RNASeq only" = "#B2182B"
    ),
    guide = "none"
  ) +
  scale_y_log10(
    labels = scales::label_number()
  ) +
  labs(
    title = "A. RNASeq abundance by detection status",
    x = NULL,
    y = "Median RNASeq CPM per sample (log scale)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 10, hjust = 0.5),
    plot.title = element_text(face = "bold")
  )

# Panel B: Boxplots show the distribution across matched samples at each
# CPM cutoff; jittered points show the individual samples.
p_genes_below <- ggplot(
  cutoff_plot_data,
  aes(
    x = cpm_cutoff_label,
    y = percent_rnaseq_only_genes_below_cutoff
  )
) +
  geom_boxplot(
    aes(group = cpm_cutoff_label),
    width = 0.55,
    outlier.shape = NA,
    fill = "#F4CCCC",
    color = "#B2182B",
    linewidth = 0.6
  ) +
  geom_jitter(
    width = 0.10,
    height = 0,
    color = "grey35",
    size = 1.7,
    alpha = 0.7
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20),
    labels = scales::label_percent(scale = 1)
  ) +
  labs(
    title = "B. RNASeq-only genes below the cutoff",
    x = "RNASeq CPM cutoff",
    y = "RNASeq-only genes below cutoff (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

# Panel C: Boxplots show the distribution across matched samples at each
# cutoff of counts from below-cutoff RNASeq-only genes.
p_counts_below <- ggplot(
  cutoff_plot_data,
  aes(
    x = cpm_cutoff_label,
    y = percent_assigned_counts_from_rnaseq_only_below_cutoff
  )
) +
  geom_boxplot(
    aes(group = cpm_cutoff_label),
    width = 0.55,
    outlier.shape = NA,
    fill = "#CFE2F3",
    color = "#2166AC",
    linewidth = 0.6
  ) +
  geom_jitter(
    width = 0.10,
    height = 0,
    color = "grey35",
    size = 1.7,
    alpha = 0.7
  ) +
  scale_y_continuous(
    labels = scales::label_number(suffix = "%")
  ) +
  labs(
    title = "C. Counts from those below-cutoff genes",
    x = "RNASeq CPM cutoff",
    y = "Share of total gene-assigned counts (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

gene_detection_abundance_figure <-
  p_abundance / (p_genes_below | p_counts_below) +
  patchwork::plot_layout(heights = c(1, 1))

print(gene_detection_abundance_figure)

ggsave(
  filename = file.path(
    figure_dir,
    "gene_detection_abundance_and_cpm_cutoffs.png"
  ),
  plot = gene_detection_abundance_figure,
  width = 11,
  height = 9,
  dpi = 300
)

#'
#' ## 1.4 Abundance-dependent gene recovery
#' **Purpose:** Evaluate cross-platform gene-detection coverage as a function of relative gene abundance, particularly among highly expressed genes.
#'
#' **Inputs:** counts_long, paired_sample_info, minimum_count, gene_detection_tables_dir, and figure_dir from Section 1.3.
#'
#' **Outputs:** Sample-level and species-level gene recovery summaries and a bidirectional abundance-dependent gene recovery figure.
#'
#' **Packages:** tidyverse, ggplot2, scales.
#'
#' **Assumptions:** Matched samples represent the same biological RNA preparation. Gene abundance is ranked independently within each sample and sequencing platform. Genes with identical counts are assigned to the same abundance stratum. Detection is defined using the existing minimum-count threshold.
#'
#' ### Prep matched gene counts

# chunk label: prepare-abundance-recovery-data

# Accommodate the gene identifier column used in each project.
gene_id_col <- intersect(
  c("geneid", "gene_id"),
  names(counts_long)
)

stopifnot(length(gene_id_col) == 1L)

# Retrieve raw counts from matched samples only.
matched_gene_counts <- counts_long %>%
  filter(sample_id %in% paired_sample_info$sample_id) %>%
  inner_join(
    paired_sample_info %>%
      select(
        sample_id,
        pair_key,
        analysis_concentration_ug_L
      ),
    by = "sample_id"
  ) %>%
  select(
    gene_id = all_of(gene_id_col),
    pair_key,
    analysis_concentration_ug_L,
    platform,
    count
  ) %>%
  pivot_wider(
    names_from = platform,
    values_from = count
  )

# Inspect matched gene counts.
glimpse(matched_gene_counts)

stopifnot(
  !anyNA(matched_gene_counts$RNASeq),
  !anyNA(matched_gene_counts$BRBSeq),
  all(matched_gene_counts$RNASeq >= 0),
  all(matched_gene_counts$BRBSeq >= 0)
)

matched_gene_counts %>%
  summarise(
    n_genes = n_distinct(gene_id),
    n_matched_pairs = n_distinct(pair_key),
    n_rows = n()
  )

#'
#' ## Quartile-based abundance reconvery
#' ### Calculate bidirectional gene recovery
#'

# chunk label: calculate-abundance-dependent-gene-recovery

# Function to calculate recovery relative to a ranking platform.
calculate_gene_recovery <- function(
    data,
    ranking_platform,
    recovery_platform
) {

  data %>%
    transmute(
      gene_id,
      pair_key,
      analysis_concentration_ug_L,
      ranking_platform = ranking_platform,
      recovery_platform = recovery_platform,
      ranking_count = .data[[ranking_platform]],
      recovery_count = .data[[recovery_platform]]
    ) %>%

    # Rank only genes detected by the ranking platform.
    filter(ranking_count >= minimum_count) %>%

    # Rank independently within each biological sample.
    group_by(pair_key) %>%
    mutate(
      abundance_percentile = (
        rank(ranking_count, ties.method = "average") - 0.5
      ) / n(),

      abundance_quartile = cut(
        abundance_percentile,
        breaks = c(0, 0.25, 0.50, 0.75, 1),
        labels = c("Q1", "Q2", "Q3", "Q4"),
        include.lowest = TRUE
      ),

      recovered = recovery_count >= minimum_count
    ) %>%
    ungroup()
}

# Calculate recovery in both directions.
abundance_recovery_data <- bind_rows(

  calculate_gene_recovery(
    data = matched_gene_counts,
    ranking_platform = "RNASeq",
    recovery_platform = "BRBSeq"
  ),

  calculate_gene_recovery(
    data = matched_gene_counts,
    ranking_platform = "BRBSeq",
    recovery_platform = "RNASeq"
  )

) %>%
  mutate(
    recovery_direction = case_when(
      recovery_platform == "BRBSeq" ~ "RNASeq to BRBSeq",
      recovery_platform == "RNASeq" ~ "BRBSeq to RNASeq"
    ),
    abundance_quartile = factor(
      abundance_quartile,
      levels = c("Q1", "Q2", "Q3", "Q4")
    )
  )

glimpse(abundance_recovery_data)

#'
#' ### Summarize gene recovery
#'

# chunk label: summarize-abundance-dependent-gene-recovery

# <<<< added

# Calculate recovery within each matched sample and quartile.
abundance_recovery_summary <- abundance_recovery_data %>%
  group_by(
    pair_key,
    analysis_concentration_ug_L,
    ranking_platform,
    recovery_platform,
    recovery_direction,
    abundance_quartile
  ) %>%
  summarise(
    n_genes = n(),
    n_recovered = sum(recovered),
    n_not_recovered = sum(!recovered),

    percent_recovered = 100 * n_recovered / n_genes,

    min_ranking_count = min(ranking_count),
    median_ranking_count = median(ranking_count),
    max_ranking_count = max(ranking_count),

    .groups = "drop"
  )

# Summarize recovery across biological samples.
abundance_recovery_overall <- abundance_recovery_summary %>%
  group_by(
    ranking_platform,
    recovery_platform,
    recovery_direction,
    abundance_quartile
  ) %>%
  summarise(
    n_pairs = n_distinct(pair_key),

    median_n_genes = median(n_genes),

    mean_recovery = mean(percent_recovered),
    median_recovery = median(percent_recovered),

    lower_quartile_recovery = quantile(
      percent_recovered, 0.25
    ),

    upper_quartile_recovery = quantile(
      percent_recovered, 0.75
    ),

    min_recovery = min(percent_recovered),
    max_recovery = max(percent_recovered),

    .groups = "drop"
  )

# Export sample-level results.
readr::write_csv(
  abundance_recovery_summary,
  file.path(
    gene_detection_tables_dir,
    "abundance_dependent_gene_recovery_per_sample.csv"
  )
)

# Export overall results.
readr::write_csv(
  abundance_recovery_overall,
  file.path(
    gene_detection_tables_dir,
    "abundance_dependent_gene_recovery_summary.csv"
  )
)

print(abundance_recovery_overall, width = Inf)

#'
#' ### Visualize abundance-dependent gene recovery
#'

# chunk label: plot-abundance-dependent-gene-recovery
# chunk fig-width: 8
# chunk fig-height: 6
# chunk fig-dpi: 300

# <<<< added

abundance_recovery_plot <- ggplot(
  abundance_recovery_overall,
  aes(
    x = abundance_quartile,
    y = median_recovery,
    color = recovery_platform,
    shape = recovery_platform,
    group = recovery_platform
  )
) +
  geom_line(
    linewidth = 0.8
  ) +
  geom_errorbar(
    aes(
      ymin = lower_quartile_recovery,
      ymax = upper_quartile_recovery
    ),
    width = 0.12,
    linewidth = 0.6
  ) +
  geom_point(
    size = 3.5
  ) +
  scale_color_manual(
    values = platform_colors,
    breaks = c("BRBSeq", "RNASeq"),
    labels = c(
      "BRB-seq recovery of RNA-seq genes",
      "RNA-seq recovery of BRB-seq genes"
    )
  ) +
  scale_shape_manual(
    values = platform_shapes,
    breaks = c("BRBSeq", "RNASeq"),
    labels = c(
      "BRB-seq recovery of RNA-seq genes",
      "RNA-seq recovery of BRB-seq genes"
    )
  ) +
  scale_x_discrete(
    limits = c("Q1", "Q2", "Q3", "Q4"),
    labels = c(
      "Q1\nLowest",
      "Q2",
      "Q3",
      "Q4\nHighest"
    )
  ) +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    labels = scales::label_number(suffix = "%")
  ) +
  coord_cartesian(
    ylim = c(0, 100)
  ) +
  labs(
    title = "Abundance-dependent gene recovery",
    x = "Relative gene abundance quartile",
    y = "Gene recovery (%)",
    color = NULL,
    shape = NULL
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  ) +
  guides(
    color = guide_legend(ncol = 1),
    shape = guide_legend(ncol = 1)
  )

print(abundance_recovery_plot)

ggsave(
  filename = file.path(
    figure_dir,
    "abundance_dependent_gene_recovery.png"
  ),
  plot = abundance_recovery_plot,
  width = figure_width,
  height = figure_height,
  dpi = figure_dpi
)

#'
#' ## Abundance-threshold-based gene recovery
#'

# chunk label: calculate-abundance-threshold-gene-recovery

rnaseq_cpm_cutoffs <- c(0.5, 1, 2, 5, 10, 20)
brbseq_umi_cutoffs <- c(1, 2, 3, 5, 10, 20)

# Calculate RNASeq CPM within each matched sample.
threshold_recovery_data <- matched_gene_counts %>%
  group_by(pair_key) %>%
  mutate(
    RNASeq_CPM = RNASeq / sum(RNASeq) * 1e6
  ) %>%
  ungroup()

# Inspect abundance distributions.
threshold_recovery_data %>%
  summarise(
    across(
      c(RNASeq, RNASeq_CPM, BRBSeq),
      list(
        min = min,
        median = median,
        max = max
      )
    )
  )

# Calculate gene retention and recovery at each abundance threshold.
calculate_threshold_recovery <- function(
    data,
    ranking,
    recovering,
    abundance_column,
    cutoffs,
    recovery_cutoff = minimum_count
) {

  ranking_data <- data %>%
    transmute(
      gene_id,
      pair_key,
      analysis_concentration_ug_L,
      ranking_count = .data[[ranking]],
      ranking_abundance = .data[[abundance_column]],
      recovery_count = .data[[recovering]]
    ) %>%
    filter(ranking_count >= minimum_count)

  purrr::map_dfr(
    cutoffs,
    function(cutoff) {

      ranking_data %>%
        group_by(
          pair_key,
          analysis_concentration_ug_L
        ) %>%
        summarise(
          n_detected = n(),

          n_eligible = sum(
            ranking_abundance >= cutoff
          ),

          n_recovered = sum(
            ranking_abundance >= cutoff &
              recovery_count >= recovery_cutoff
          ),

          n_not_recovered = n_eligible - n_recovered,

          percent_retained = 100 * n_eligible / n_detected,

          percent_recovered = if_else(
            n_eligible > 0,
            100 * n_recovered / n_eligible,
            NA_real_
          ),

          .groups = "drop"
        ) %>%
        mutate(
          ranking_platform = ranking,
          recovery_platform = recovering,
          abundance_cutoff = cutoff,
          minimum_recovery_count = recovery_cutoff
        )
    }
  )
}

# Primary analysis: detection in the other platform requires ≥1 count.
threshold_recovery_summary <- bind_rows(

  calculate_threshold_recovery(
    data = threshold_recovery_data,
    ranking = "RNASeq",
    recovering = "BRBSeq",
    abundance_column = "RNASeq_CPM",
    cutoffs = rnaseq_cpm_cutoffs
  ),

  calculate_threshold_recovery(
    data = threshold_recovery_data,
    ranking = "BRBSeq",
    recovering = "RNASeq",
    abundance_column = "BRBSeq",
    cutoffs = brbseq_umi_cutoffs
  ),

  # Sensitivity analysis: BRBSeq recovery requires ≥2 UMIs.
  calculate_threshold_recovery(
    data = threshold_recovery_data,
    ranking = "RNASeq",
    recovering = "BRBSeq",
    abundance_column = "RNASeq_CPM",
    cutoffs = rnaseq_cpm_cutoffs,
    recovery_cutoff = 2L
  )

) %>%
  mutate(
    recovery_direction = case_when(
      ranking_platform == "RNASeq" ~ "RNASeq to BRBSeq",
      ranking_platform == "BRBSeq" ~ "BRBSeq to RNASeq"
    )
  )

glimpse(threshold_recovery_summary)

#'
#' ### Summarize abundance-threshold-based recovery
#'

# chunk label: summarize-abundance-threshold-gene-recovery

threshold_recovery_overall <- threshold_recovery_summary %>%
  group_by(
    ranking_platform,
    recovery_platform,
    recovery_direction,
    abundance_cutoff,
    minimum_recovery_count
  ) %>%
  summarise(
    n_pairs = n_distinct(pair_key),

    n_pairs_eligible = sum(n_eligible > 0),

    median_n_detected = median(n_detected),
    median_n_eligible = median(n_eligible),
    median_n_recovered = median(n_recovered),

    median_retention = median(percent_retained),

    lower_quartile_retention = quantile(
      percent_retained, 0.25
    ),

    upper_quartile_retention = quantile(
      percent_retained, 0.75
    ),

    median_recovery = median(
      percent_recovered, na.rm = TRUE
    ),

    lower_quartile_recovery = quantile(
      percent_recovered, 0.25, na.rm = TRUE
    ),

    upper_quartile_recovery = quantile(
      percent_recovered, 0.75, na.rm = TRUE
    ),

    .groups = "drop"
  )

# Export sample-level results.
readr::write_csv(
  threshold_recovery_summary,
  file.path(
    gene_detection_tables_dir,
    "abundance_threshold_gene_recovery_per_sample.csv"
  )
)

# Export species-level results.
readr::write_csv(
  threshold_recovery_overall,
  file.path(
    gene_detection_tables_dir,
    "abundance_threshold_gene_recovery_summary.csv"
  )
)

print(threshold_recovery_overall, width = Inf)

#'
#' ### Visualize gene recovery across abundance thresholds
#'

# chunk label: plot-abundance-threshold-gene-recovery
# chunk fig-width: 10
# chunk fig-height: 5
# chunk fig-dpi: 300

threshold_plot_data <- threshold_recovery_overall %>%
  mutate(
    direction_label = case_when(
      ranking_platform == "RNASeq" ~
        "BRB-seq recovery of RNA-seq genes",
      ranking_platform == "BRBSeq" ~
        "RNA-seq recovery of BRB-seq genes"
    ),

    direction_label = factor(
      direction_label,
      levels = c(
        "BRB-seq recovery of RNA-seq genes",
        "RNA-seq recovery of BRB-seq genes"
      )
    ),

    recovery_criterion = factor(
      minimum_recovery_count,
      levels = c(1, 2),
      labels = c("At least 1 count", "At least 2 UMIs")
    ),

    cutoff_label = factor(
      abundance_cutoff,
      levels = sort(unique(abundance_cutoff))
    )
  )

threshold_recovery_plot <- ggplot(
  threshold_plot_data,
  aes(
    x = cutoff_label,
    y = median_recovery,
    color = recovery_platform,
    shape = recovery_platform,
    linetype = recovery_criterion,
    group = interaction(
      recovery_platform,
      recovery_criterion
    )
  )
) +
  geom_line(
    linewidth = 0.8
  ) +
  geom_errorbar(
    aes(
      ymin = lower_quartile_recovery,
      ymax = upper_quartile_recovery
    ),
    width = 0.12,
    linewidth = 0.6
  ) +
  geom_point(
    size = 3
  ) +
  facet_wrap(
    ~ direction_label,
    nrow = 1,
    scales = "free_x"
  ) +
  scale_color_manual(
    values = platform_colors,
    guide = "none"
  ) +
  scale_shape_manual(
    values = platform_shapes,
    guide = "none"
  ) +
  scale_linetype_manual(
    values = c(
      "At least 1 count" = "solid",
      "At least 2 UMIs" = "dashed"
    )
  ) +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    labels = scales::label_number(suffix = "%")
  ) +
  coord_cartesian(
    ylim = c(0, 100)
  ) +
  labs(
    x = "Minimum abundance (RNA-seq CPM or BRB-seq UMIs)",
    y = "Gene recovery (%)",
    linetype = "Recovery criterion"
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

print(threshold_recovery_plot)

ggsave(
  filename = file.path(
    figure_dir,
    "abundance_threshold_gene_recovery.png"
  ),
  plot = threshold_recovery_plot,
  width = 10,
  height = 5,
  dpi = figure_dpi
)

#'
#' ### Visualize gene retention across abundance thresholds
#'

# chunk label: plot-abundance-threshold-gene-retention
# chunk fig-width: 10
# chunk fig-height: 5
# chunk fig-dpi: 300

threshold_retention_data <- threshold_recovery_overall %>%
  filter(minimum_recovery_count == minimum_count) %>%
  mutate(
    platform_label = factor(
      ranking_platform,
      levels = c("RNASeq", "BRBSeq"),
      labels = c("RNA-seq (CPM)", "BRB-seq (UMIs)")
    ),

    cutoff_label = factor(
      abundance_cutoff,
      levels = sort(unique(abundance_cutoff))
    )
  )

threshold_retention_plot <- ggplot(
  threshold_retention_data,
  aes(
    x = cutoff_label,
    y = median_retention,
    color = ranking_platform,
    shape = ranking_platform,
    group = ranking_platform
  )
) +
  geom_line(
    linewidth = 0.8
  ) +
  geom_errorbar(
    aes(
      ymin = lower_quartile_retention,
      ymax = upper_quartile_retention
    ),
    width = 0.12,
    linewidth = 0.6
  ) +
  geom_point(
    size = 3
  ) +
  facet_wrap(
    ~ platform_label,
    nrow = 1,
    scales = "free_x"
  ) +
  scale_color_manual(
    values = platform_colors,
    guide = "none"
  ) +
  scale_shape_manual(
    values = platform_shapes,
    guide = "none"
  ) +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    labels = scales::label_number(suffix = "%")
  ) +
  coord_cartesian(
    ylim = c(0, 100)
  ) +
  labs(
    x = "Minimum abundance threshold",
    y = "Detected genes retained (%)"
  ) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

print(threshold_retention_plot)

ggsave(
  filename = file.path(
    figure_dir,
    "abundance_threshold_gene_retention.png"
  ),
  plot = threshold_retention_plot,
  width = 10,
  height = 5,
  dpi = figure_dpi
)

#'
#' ### Examine thresholds relevant to differential expression
#'

# chunk label: summarize-recovery-at-selected-thresholds

selected_threshold_summary <- threshold_recovery_overall %>%
  filter(
    (ranking_platform == "RNASeq" & abundance_cutoff == 5) |
    (ranking_platform == "BRBSeq" & abundance_cutoff == 2)
  ) %>%
  select(
    ranking_platform,
    recovery_platform,
    abundance_cutoff,
    minimum_recovery_count,
    n_pairs,
    median_n_detected,
    median_n_eligible,
    median_n_recovered,
    median_retention,
    median_recovery,
    lower_quartile_recovery,
    upper_quartile_recovery
  )

print(selected_threshold_summary, width = Inf)

#'

#' ## Session information
#'
#' This records the R version, operating system, and attached package versions used for this run.
#'

# chunk label: session-information

sessionInfo()

#'
