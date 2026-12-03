# =============================================================================
# 01_global_structure / 02_figure1.R
# Author of the analysis: Alper James Alcaraz
# (was 02_manuscript_figure1.qmd; converted to R, with the input and output
#  paths harmonized for the repository. Analysis code unchanged.)
#
# Run from the 01_global_structure folder, after 01_global_structure.R has been
# run for both species:   Rscript scripts/02_figure1.R
#
# INPUTS   results/rbt/tables/, results/lt/tables/   (from 01_global_structure.R)
# OUTPUTS  results/figure1/figures/   Figure 1 (A-F) and the BRB-seq recovery
#                                     sensitivity figure (PDF, PNG, TIFF)
#          results/figure1/tables/    the values plotted in Figure 1
# =============================================================================
#' ----------------------------------------------------------------------
#' title: "Rainbow trout and lake trout BRBSeq and RNASeq concordance"
#' subtitle: "Manuscript Figure 1: Global expression structure and coverage"
#' date: last-modified
#' format: html
#' ----------------------------------------------------------------------
#'
#' This document combines the existing outputs from script 01 for both species. It does not rerun normalization, PCA, Procrustes analysis, or gene-recovery calculations.
#'
#' ## Load packages
#'
#' **Purpose:** Load the packages required for figure construction.
#' **Inputs:** Installed R packages.
#' **Outputs:** Attached packages.
#' **Packages:** tidyverse, patchwork, ggrepel, scales.
#' **Assumptions:** All packages are installed.

# chunk label: load-packages

library(tidyverse)
library(patchwork)
library(ggrepel)
library(scales)

#'
#' ## Define project paths
#'
#' **Purpose:** Locate the two species-specific projects and manuscript outputs.
#' **Inputs:** results/rbt/tables and results/lt/tables from 01_global_structure.R.
#' **Outputs:** species_roots, input_files, figure_dir, tables_dir.
#' **Packages:** tidyverse.
#' **Assumptions:** Run from the 01_global_structure folder after 01_global_structure.R for both species
#'

# chunk label: define-project-paths

project_root <- getwd()   # the 01_global_structure folder

# Per-species outputs of 01_global_structure.R (SPECIES=rbt and SPECIES=lt)
species_roots <- c(
  "Rainbow trout" = file.path(project_root, "results", "rbt"),
  "Lake trout" = file.path(project_root, "results", "lt")
)

figure_dir <- file.path(project_root, "results", "figure1", "figures")
tables_dir <- file.path(project_root, "results", "figure1", "tables")

input_files <- tibble(
  species = names(species_roots),
  species_tables_dir = file.path(unname(species_roots), "tables")
) %>%
  mutate(
    detection_dir = file.path(species_tables_dir, "gene_detection_concordance"),
    procrustes = file.path(species_tables_dir, "procrustes_pc1_pc2_residuals.csv"),
    detection = file.path(detection_dir, "pair_detection_summary.csv"),
    recovery = file.path(detection_dir, "abundance_threshold_gene_recovery_summary.csv"),
    recovery_per_sample = file.path(detection_dir, "abundance_threshold_gene_recovery_per_sample.csv")
  )

required_files <- unlist(input_files[c("procrustes", "detection", "recovery", "recovery_per_sample")], use.names = FALSE)
if (!all(file.exists(required_files))) {
  stop("Missing input files:\n", paste(required_files[!file.exists(required_files)], collapse = "\n"))
}

walk(c(figure_dir, tables_dir), dir.create, recursive = TRUE, showWarnings = FALSE)
print(input_files, width = Inf)

#'
#' ## Set figure conventions
#'
#' **Purpose:** Maintain consistent platform and species encodings across panels.
#' **Inputs:** Existing figure conventions.
#' **Outputs:** Colors, shapes, line types, dimensions and manuscript_theme.
#' **Packages:** ggplot2, knitr.
#' **Assumptions:** Colors identify species; platform symbols follow script 01.

# chunk label: set-figure-conventions

platform_shapes <- c("RNASeq" = 16, "BRBSeq" = 17)
platform_labels <- c("BRBSeq" = "BRB-seq", "RNASeq" = "RNA-seq")

detection_colors <- c(
  "Detected by both" = "#4D9221",
  "RNASeq only" = "#737373", 
  "BRBSeq only" = "#E08214"   # orange (was light grey #D9D9D9, too faint for a <1% segment)
)
detection_labels <- c(
  "Detected by both" = "Shared",
  "RNASeq only" = "RNA-seq only",
  "BRBSeq only" = "BRB-seq only"
)

species_levels <- c("Rainbow trout", "Lake trout") 
species_colors <- c("Rainbow trout" = "#B2182B", "Lake trout" = "#2166AC") 
species_linetypes <- c("Rainbow trout" = "solid", "Lake trout" = "solid")

figure_width <- 10
figure_height <- 12
figure_dpi <- 300
knitr::opts_chunk$set(fig.width = 8, fig.height = 5, dpi = figure_dpi)

manuscript_theme <- theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(), 
    plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
    plot.tag = element_text(face = "bold", size = 14),
    plot.margin = margin(6, 6, 6, 6),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 8),
    legend.key.width = grid::unit(16, "pt"),
    strip.text = element_text(face = "bold", size = 9)
  )

#'
#' ## Load existing analysis outputs
#' **Purpose:** Import exported script 01 results for both species.
#' **Inputs:** The four CSV files per species listed in input_files.
#' **Outputs:** combined_procrustes, combined_detection, combined_recovery, combined_recovery_per_sample.
#' **Packages:** tidyverse.
#' **Assumptions:** The two projects use identical exported column names.

# chunk label: load-manuscript-figure-inputs

read_species_tables <- function(file_column) {
  map2_dfr(
    input_files[[file_column]], input_files$species,
    function(path, species_name) {
      read_csv(
        path,
        col_types = if (file_column == "recovery") NULL else cols(pair_key = col_character()),
        show_col_types = FALSE
      ) %>%
        mutate(species = factor(species_name, levels = species_levels))
    }
  )
}

combined_procrustes <- read_species_tables("procrustes") %>%
  mutate(pair_key = as.character(pair_key))
combined_detection <- read_species_tables("detection") %>%
  mutate(pair_key = as.character(pair_key))
combined_recovery <- read_species_tables("recovery") 
combined_recovery_per_sample <- read_species_tables("recovery_per_sample") %>%
  mutate(pair_key = as.character(pair_key)) 

# Confirm all panels use the same matched biological samples.
keys <- c("species", "pair_key")
pair_sets <- list(
  procrustes = distinct(combined_procrustes, species, pair_key),
  detection = distinct(combined_detection, species, pair_key),
  recovery = distinct(combined_recovery_per_sample, species, pair_key)
)

walk(pair_sets, function(x) {
  stopifnot(
    nrow(anti_join(pair_sets$detection, x, by = keys)) == 0L,
    nrow(anti_join(x, pair_sets$detection, by = keys)) == 0L
  )
})

stopifnot(
  !anyDuplicated(combined_procrustes[keys]),
  !anyDuplicated(combined_detection[keys]),
  !anyDuplicated(combined_recovery[c("species", "ranking_platform", "recovery_platform", "abundance_cutoff", "minimum_recovery_count")]),
  !anyDuplicated(combined_recovery_per_sample[c(keys, "ranking_platform", "recovery_platform", "abundance_cutoff", "minimum_recovery_count")]),
  all(combined_detection$n_genes_detected_union > 0),
  all(combined_recovery$n_pairs == 20L),
  all(combined_recovery$n_pairs_eligible == 20L)
)

print(count(pair_sets$detection, species, name = "n_matched_pairs"))

#'
#' ## Panels A and B: Procrustes alignment
#' **Purpose:** Visualize the existing two-dimensional Procrustes alignments.
#' **Inputs:** combined_procrustes and figure conventions.
#' **Outputs:** p_A, p_B.
#' **Packages:** ggplot2, ggrepel, dplyr.
#' **Assumptions:** The coordinates are already aligned by script 01.
#'

# chunk label: manuscript-procrustes

# Common limits preserve equal coordinate units and consistent panel geometry.
common_x_limits <- range(combined_procrustes$brbseq_pc1, combined_procrustes$rnaseq_pc1)
common_y_limits <- range(combined_procrustes$brbseq_pc2, combined_procrustes$rnaseq_pc2)

plot_procrustes <- function(species_name) {
  overlay_pairs <- combined_procrustes %>%
    filter(species == species_name) %>%
    arrange(desc(residual_distance))

  # top_separated_pairs <- overlay_pairs %>% slice_head(n = 5)

  overlay_points <- bind_rows(
    overlay_pairs %>% transmute(pair_key, platform = "BRBSeq", pc1 = brbseq_pc1, pc2 = brbseq_pc2),
    overlay_pairs %>% transmute(pair_key, platform = "RNASeq", pc1 = rnaseq_pc1, pc2 = rnaseq_pc2)
  )

  ggplot() +
    geom_segment(
      data = overlay_pairs,
      aes(x = brbseq_pc1, y = brbseq_pc2, xend = rnaseq_pc1, yend = rnaseq_pc2),
      color = "grey65", linewidth = 0.5
    ) +
    geom_point(
      data = overlay_points,
      aes(x = pc1, y = pc2, shape = platform),
      color = species_colors[[species_name]], size = 2.5 
    ) +
    # geom_text_repel(
    #   data = top_separated_pairs,
    #   aes(x = label_pc1, y = label_pc2, label = pair_key),
    #   size = 2.7, min.segment.length = 0, seed = 1202
    # ) +
    scale_shape_manual(values = platform_shapes, breaks = names(platform_labels), labels = platform_labels) + 
    guides(shape = guide_legend(order = 1, override.aes = list(color = "grey25"))) + 
    coord_equal(xlim = common_x_limits, ylim = common_y_limits) +
    labs(title = species_name, x = "Aligned dimension 1", y = "Aligned dimension 2", color = NULL, shape = NULL) +
    manuscript_theme
}

p_A <- plot_procrustes("Rainbow trout")
p_B <- plot_procrustes("Lake trout")

print(p_A | p_B)

#'
#' ## Panel C: Gene-detection overlap
#'
#' **Purpose:** Visualize shared and platform-specific gene detection.
#' **Inputs:** combined_detection, detection_colors.
#' **Outputs:** p_C, detection_species_summary.
#' **Packages:** tidyverse, ggplot2, scales.
#' **Assumptions:** Proportions use the within-pair union; pairs are equally weighted.

# chunk label: manuscript-gene-detection-overlap

detection_plot_data <- combined_detection %>%
  select(species, pair_key, n_genes_detected_union, n_genes_both, n_genes_rnaseq_only, n_genes_brbseq_only) %>%
  pivot_longer(
    c(n_genes_both, n_genes_rnaseq_only, n_genes_brbseq_only),
    names_to = "detection_status", values_to = "n_genes"
  ) %>%
  mutate(
    detection_status = recode(
      detection_status,
      n_genes_both = "Detected by both",
      n_genes_rnaseq_only = "RNASeq only",
      n_genes_brbseq_only = "BRBSeq only"
    ),
    detection_status = factor(detection_status, levels = names(detection_colors)),
    proportion = n_genes / n_genes_detected_union
  )

detection_species_summary <- detection_plot_data %>%
  group_by(species, detection_status) %>%
  summarise(
    n_pairs = n_distinct(pair_key),
    mean_proportion = mean(proportion),
    median_proportion = median(proportion),
    median_n_genes = median(n_genes),
    .groups = "drop"
  )

detection_label_data <- detection_species_summary %>%
  arrange(species, detection_status) %>%
  group_by(species) %>%
  mutate(label_position = cumsum(mean_proportion) - mean_proportion / 2) %>%
  ungroup() %>%
  filter(mean_proportion >= 0.05)

p_C <- ggplot(detection_species_summary, aes(x = mean_proportion, y = species, fill = detection_status)) +
  geom_col(width = 0.55, position = position_stack(reverse = TRUE), orientation = "y") +
  geom_text(
    data = detection_label_data,
    aes(x = label_position, y = species, label = percent(mean_proportion, accuracy = 0.1)),
    inherit.aes = FALSE, color = "white", fontface = "bold", size = 3
  ) +
  # BRB-seq-only share (<1%, too narrow for a label inside the bar): printed just past the bar end
  geom_text(
    data = filter(detection_species_summary, detection_status == "BRBSeq only"),
    aes(x = 1.01, y = species, label = percent(mean_proportion, accuracy = 0.1)),
    inherit.aes = FALSE, color = "#E08214", fontface = "bold", size = 3, hjust = 0
  ) +
  scale_fill_manual(values = detection_colors, labels = detection_labels, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), labels = label_percent(), expand = expansion(mult = c(0, 0.09))) +
  scale_y_discrete(limits = rev(species_levels)) +
  labs(title = "Gene-detection overlap", x = "Genes detected by either platform (%)", y = NULL, fill = NULL) +
  guides(fill = guide_legend(order = 2, nrow = 1)) +
  manuscript_theme +
  theme(panel.grid = element_blank())

print(p_C)
print(detection_species_summary)

write_csv(detection_plot_data, file.path(tables_dir, "figure1C_detection_per_sample.csv"))
write_csv(detection_species_summary, file.path(tables_dir, "figure1C_detection_species_summary.csv"))

#'
#' ## Panel D: Abundance-dependent gene retention
#'
#' **Purpose:** Compare retained proportions within each sequencing platform.
#' **Inputs:** combined_recovery (exported summaries from script 01).
#' **Outputs:** retention_plot_data, p_D.
#' **Packages:** tidyverse, ggplot2, scales.
#' **Assumptions:** Each point is the median within-species retention across pairs; error bars are the IQR. CPM and UMI thresholds are not equivalent.

# chunk label: manuscript-gene-retention

# retain both platform-specific abundance scales.
retention_plot_data <- combined_recovery %>%
  filter(minimum_recovery_count == 1L) %>%
  mutate(
    platform_label = factor(
      ranking_platform,
      levels = c("RNASeq", "BRBSeq"),
      labels = c("RNA-seq (CPM)", "BRB-seq (UMIs)")
    )
  )

# Species share a single color and line-type legend across D-F.
species_guide <- function() {
  guide_legend(order = 3) 
}

p_D <- ggplot(
  retention_plot_data,
  aes(x = abundance_cutoff, y = median_retention,
      color = species, shape = ranking_platform, 
      linetype = species, group = interaction(ranking_platform, species))
) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2, show.legend = FALSE) +
  geom_errorbar(
    aes(ymin = lower_quartile_retention, ymax = upper_quartile_retention),
    width = 0.055, linewidth = 0.5, show.legend = FALSE
  ) +
  facet_wrap(~platform_label, nrow = 1, scales = "free_x") +
  scale_x_log10(breaks = c(0.5, 1, 2, 3, 5, 10, 20), labels = label_number()) +
  scale_y_continuous(breaks = seq(0, 100, 25), labels = label_number(suffix = "%")) +
  scale_color_manual(values = species_colors, breaks = species_levels, guide = species_guide()) + 
  scale_shape_manual(values = platform_shapes, guide = "none") +
  scale_linetype_manual(values = species_linetypes, breaks = species_levels, guide = species_guide()) + 
  coord_cartesian(ylim = c(0, 100)) +
  labs(title = "Abundance-dependent gene retention", x = "Minimum abundance threshold", y = "Detected genes retained (%)", color = NULL, linetype = NULL) +
  manuscript_theme

print(p_D)

#'
#' ## Panels E and F: Bidirectional abundance-dependent gene recovery
#'
#' **Purpose:** Compare cross-platform gene recovery across abundance cutoffs.
#' **Inputs:** combined_recovery and figure conventions.
#' **Outputs:** recovery_plot_data, p_E, p_F.
#' **Packages:** tidyverse, ggplot2, scales.
#' **Assumptions:** Primary recovery requires at least one count or UMI in the recovering platform; medians and IQRs are imported from script 01.

# chunk label: manuscript-gene-recovery

recovery_plot_data <- combined_recovery %>%
  filter(minimum_recovery_count == 1L)

plot_recovery <- function(ranking, recovering, title_text, x_label, x_breaks) {
  plot_data <- recovery_plot_data %>%
    filter(ranking_platform == ranking, recovery_platform == recovering)

  ggplot(plot_data, aes(x = abundance_cutoff, y = median_recovery, color = species, linetype = species, group = species)) + 
    geom_line(linewidth = 0.75) + 
    geom_point(shape = platform_shapes[[recovering]], size = 2, show.legend = FALSE) + 
    geom_errorbar(
      aes(ymin = lower_quartile_recovery, ymax = upper_quartile_recovery),
      width = 0.055, linewidth = 0.55, show.legend = FALSE 
    ) +
    scale_x_log10(breaks = x_breaks, labels = label_number()) +
    scale_y_continuous(breaks = seq(60, 100, 10), labels = label_number(suffix = "%")) +
    scale_color_manual(values = species_colors, breaks = species_levels, guide = species_guide()) + 
    scale_linetype_manual(values = species_linetypes, breaks = species_levels, guide = species_guide()) + 
    coord_cartesian(ylim = c(60, 100)) +
    labs(title = title_text, x = x_label, y = "Gene recovery (%)", color = NULL, linetype = NULL) +
    manuscript_theme
}

p_E <- plot_recovery(
  ranking = "RNASeq", recovering = "BRBSeq",
  title_text = "BRB-seq recovery of RNA-seq genes",
  x_label = "Minimum RNA-seq abundance (CPM)",
  x_breaks = c(0.5, 1, 2, 5, 10, 20)
)

p_F <- plot_recovery(
  ranking = "BRBSeq", recovering = "RNASeq",
  title_text = "RNA-seq recovery of BRB-seq genes",
  x_label = "Minimum BRB-seq abundance (UMIs)",
  x_breaks = c(1, 2, 3, 5, 10, 20)
)

print(p_E | p_F)

write_csv(combined_recovery, file.path(tables_dir, "figure1DEF_abundance_threshold_summary.csv"))
write_csv(combined_recovery_per_sample, file.path(tables_dir, "figure1DEF_abundance_threshold_per_sample.csv"))

#'
#' ## Assemble manuscript Figure 1
#' **Purpose:** Assemble six panels in one aligned grid and export the figure.
#' **Inputs:** p_A, p_B, p_C, p_D, p_E, p_F.
#' **Outputs:** manuscript_figure1 and PDF, PNG, TIFF files.
#' **Packages:** ggplot2, patchwork.
#' **Assumptions:** The output dimensions can be adjusted for journal requirements.

# chunk label: assemble-manuscript-figure1
# chunk fig-width: 10
# chunk fig-height: 12
# chunk fig-dpi: 300

# use a single grid rather than nested patchwork rows.
manuscript_figure1 <- wrap_plots(
  p_A, p_B,
  p_C, p_D,
  p_E, p_F,
  ncol = 2, nrow = 3,
  widths = c(1, 1), heights = c(1, 1, 1),
  guides = "collect"
) +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    plot.tag = element_text(face = "bold", size = 14)
  )

print(manuscript_figure1)

figure_name <- "Figure1_global_expression_and_coverage"

ggsave(file.path(figure_dir, paste0(figure_name, ".pdf")), manuscript_figure1,
       width = figure_width, height = figure_height, units = "in", bg = "white")
ggsave(file.path(figure_dir, paste0(figure_name, ".png")), manuscript_figure1,
       width = figure_width, height = figure_height, units = "in", dpi = figure_dpi, bg = "white")
ggsave(file.path(figure_dir, paste0(figure_name, ".tiff")), manuscript_figure1,
       width = figure_width, height = figure_height, units = "in", dpi = 600, compression = "lzw", bg = "white")

#'
#' ## Supporting Information: Sensitivity to BRB-seq detection threshold
#' **Purpose:** Assess the effect of requiring at least two UMIs for BRB-seq recovery.
#' **Inputs:** combined_recovery.
#' **Outputs:** sensitivity_plot and corresponding PDF and PNG files.
#' **Packages:** tidyverse, ggplot2, scales.
#' **Assumptions:** Both recovery definitions use the same eligible RNA-seq gene set.

# chunk label: supplementary-brbseq-recovery-sensitivity
# chunk fig-width: 8
# chunk fig-height: 4.5

sensitivity_plot_data <- combined_recovery %>%
  filter(ranking_platform == "RNASeq", recovery_platform == "BRBSeq") %>%
  mutate(
    recovery_criterion = factor(
      minimum_recovery_count,
      levels = c(1, 2), labels = c("At least 1 UMI", "At least 2 UMIs")
    )
  )

sensitivity_plot <- ggplot(
  sensitivity_plot_data,
  aes(x = abundance_cutoff, y = median_recovery, color = species, linetype = recovery_criterion, group = recovery_criterion) 
) +
  geom_line(linewidth = 0.75) + 
  geom_point(shape = platform_shapes[["BRBSeq"]], size = 2, show.legend = FALSE) + 
  geom_errorbar(
    aes(ymin = lower_quartile_recovery, ymax = upper_quartile_recovery),
    width = 0.055, linewidth = 0.55, show.legend = FALSE 
  ) +
  facet_wrap(~species, nrow = 1) +
  scale_color_manual(values = species_colors, guide = "none") + 
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 20), labels = label_number()) +
  scale_y_continuous(breaks = seq(60, 100, 10), labels = label_number(suffix = "%")) +
  scale_linetype_manual(values = c("At least 1 UMI" = "solid", "At least 2 UMIs" = "dashed"),
                        guide = guide_legend(override.aes = list(color = "grey25"))) + 
  coord_cartesian(ylim = c(60, 100)) +
  labs(x = "Minimum RNA-seq abundance (CPM)", y = "BRB-seq gene recovery (%)", linetype = NULL) +
  manuscript_theme

print(sensitivity_plot)

si_name <- "FigureS_BRBSeq_recovery_sensitivity"
ggsave(file.path(figure_dir, paste0(si_name, ".pdf")), sensitivity_plot, width = 8, height = 4.5, bg = "white")
ggsave(file.path(figure_dir, paste0(si_name, ".png")), sensitivity_plot, width = 8, height = 4.5, dpi = figure_dpi, bg = "white")

#'
#' ## Session information
#'

# chunk label: session-information
sessionInfo()

#'
