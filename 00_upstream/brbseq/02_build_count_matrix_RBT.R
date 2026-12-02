#' ----------------------------------------------------------------------
#'    title: "11b. NCBI count matrix for RBT-ELS"
#'    knitr:
#'      opts_knit:
#'        root.dir: ".."
#' ----------------------------------------------------------------------
#'    # 11b. Build the NCBI count matrix for rainbow trout ELS (MQ.UDI.3)
#'
#' ## Purpose
#'
#' Create the analysis-ready BRB-seq UMI count matrix for the rainbow trout
#' early-life-stage (RBT-ELS) benzo[a]pyrene experiment from the NCBI STARsolo
#' run, and attach the experimental metadata (well, treatment, concentration and
#' replicate) to every sample.
#'
#' ## Inputs
#'
#' - NCBI STARsolo raw gene matrix for MQ.UDI.3
#'   (`04_intermediate/04c_alignment_ncbi/MQ_UDI_3/Solo.out/Gene/raw`)
#' - Original 96-well BRB-seq barcode table (well → barcode)
#' - Experimental metadata from Alper (`metadata/metadata_brbseq_trout_samples.csv`)
#'
#' ## Outputs
#'
#' - `rbt_els_brbseq_ncbi_umi_counts.rds`: sparse gene × sample UMI matrix
#' - `rbt_els_brbseq_ncbi_features.tsv`: gene table
#' - `rbt_els_brbseq_ncbi_samples.tsv`: sample table with plate position,
#'   treatment, concentration, replicate, UMI totals and genes detected
#'
#' ## Packages
#'
#' - Matrix
#' - tidyverse
#'
#' ## Assumptions
#'
#' - STARsolo was run with `--soloUMIdedup NoDedup 1MM_Directional`; the
#'   UMI-deduplicated matrix (`umiDedup-1MM_Directional.mtx`) is used.
#' - The alignment used the NCBI RefSeq index in
#'   `RBT_BAP_Rerun/star_index_ncbi` (GCF_013265735.2, `RBT_genomic.gtf`,
#'   sjdbOverhang 99), run by `STARsolo_RBT_ELS_ncbi.sh`
#'   (md5 `ee1fb7ce490c3d417c8ef83c7124b614`).
#' - The metadata writes wells column-first (`7A`); they are converted to the
#'   pipeline format (`A07`).
#' - The RBT-ELS exposure is benzo[a]pyrene (96 h), although the FASTQ files are
#'   named `RT_ELS_6ppdq`; the metadata is treated as authoritative.
#' - Column names follow the existing convention `MQ_UDI_3__<well>`, so the
#'   comparison script can read this matrix directly.
#' - No samples or genes are filtered here, and no existing file is overwritten.
#'

# chunk label: build-ncbi-count-matrix-rbt-els

library(Matrix)
library(tidyverse)

# Input files ------------------------------------------------------------------

# Run from the repository root. BRBSEQ_DIR = the folder where 01_starsolo_*.sh was run.
brbseq_dir <- Sys.getenv("BRBSEQ_DIR", ".")
solo_directory <- file.path(brbseq_dir, "04_intermediate/04c_alignment_ncbi/MQ_UDI_3/Solo.out/Gene/raw")

matrix_file   <- file.path(solo_directory, "umiDedup-1MM_Directional.mtx")
feature_file  <- file.path(solo_directory, "features.tsv")
barcode_file  <- file.path(solo_directory, "barcodes.tsv")

barcode_table_file <- "00_upstream/brbseq/barcodes_v5D_96_brb.txt"

metadata_file <- "metadata/metadata_brbseq_trout_samples.csv"

dataset_id    <- "MQ_UDI_3"
experiment_id <- "RBT-ELS_Benzo[a]pyrene" # value of dataset_or_experiment in the metadata

input_files <- c(matrix_file, feature_file, barcode_file, barcode_table_file, metadata_file)
missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0) {
  stop("These input files are missing:\n", paste(missing_files, collapse = "\n"))
}

# Output files -----------------------------------------------------------------

output_directory <- file.path(brbseq_dir, "06_analysis_ready/06a_counts") # <<<<<<<<< EDIT if preferred

count_output   <- file.path(output_directory, "rbt_els_brbseq_ncbi_umi_counts.rds")
feature_output <- file.path(output_directory, "rbt_els_brbseq_ncbi_features.tsv")
sample_output  <- file.path(output_directory, "rbt_els_brbseq_ncbi_samples.tsv")

output_files <- c(count_output, feature_output, sample_output)

if (any(file.exists(output_files))) {
  stop(
    "One or more output files already exist. No existing files were overwritten:\n",
    paste(output_files[file.exists(output_files)], collapse = "\n")
  )
}

# Read the STARsolo matrix -----------------------------------------------------

counts <- methods::as(Matrix::readMM(matrix_file), "CsparseMatrix")

features <- readr::read_tsv(
  feature_file,
  col_names = c("gene_id", "gene_name", "feature_type"),
  col_types = cols(.default = col_character())
)

barcodes <- readr::read_tsv(
  barcode_file,
  col_names = "barcode",
  col_types = cols(.default = col_character())
) |>
  mutate(
    barcode = stringr::str_to_upper(stringr::str_trim(barcode)),
    source_matrix_column = row_number()
  )

if (nrow(counts) != nrow(features)) stop("Matrix rows do not match features.tsv.")
if (ncol(counts) != nrow(barcodes)) stop("Matrix columns do not match barcodes.tsv.")
if (nrow(barcodes) != 24) stop("Expected 24 barcodes; found ", nrow(barcodes), ".")
if (anyDuplicated(barcodes$barcode) > 0) stop("Duplicated barcodes in barcodes.tsv.")
if (anyNA(features$gene_id) || any(features$gene_id == "")) stop("Blank gene identifiers.")
if (anyDuplicated(features$gene_id) > 0) stop("Duplicated gene identifiers.")
if (any(counts@x < 0) || any(counts@x %% 1 != 0)) stop("Counts must be non-negative integers.")

if (any(stringr::str_detect(features$gene_id, "^ENS"))) {
  stop("Ensembl gene IDs detected; this step expects the NCBI annotation.")
}

# Barcode -> well ----------------------------------------------------------------

barcode_table <- readr::read_tsv(
  barcode_table_file,
  col_types = cols(.default = col_character())
) |>
  transmute(
    well = stringr::str_to_upper(stringr::str_trim(Name)),
    barcode = stringr::str_to_upper(stringr::str_trim(B1))
  )

if (nrow(barcode_table) != 96 || anyDuplicated(barcode_table$barcode) > 0) {
  stop("The barcode table must contain 96 unique barcodes.")
}

samples <- barcodes |>
  left_join(barcode_table, by = "barcode")

if (anyNA(samples$well)) {
  print(filter(samples, is.na(well)))
  stop("Some STARsolo barcodes are not in the 96-well barcode table.")
}

# Experimental metadata --------------------------------------------------------

metadata <- readr::read_csv(
  metadata_file,
  col_types = cols(.default = col_character()),
  na = c("", "NA")
) |>
  filter(dataset_or_experiment == experiment_id) |>
  mutate(
    metadata_well = stringr::str_trim(well),
    well = paste0(
      stringr::str_extract(metadata_well, "[A-H]$"),
      sprintf("%02d", as.integer(stringr::str_extract(metadata_well, "^[0-9]+")))
    ),
    treatment_identification = stringr::str_trim(treatment_identification),
    nominal_concentration = as.numeric(nominal_concentration),
    biological_replicate = as.integer(biological_replicate),
    replicate_letter = stringr::str_to_lower(stringr::str_sub(treatment_identification, -1)),
    condition = if_else(
      nominal_concentration == 0,
      "S",
      paste0(nominal_concentration, "ug")
    )
  )

if (nrow(metadata) != 24) {
  stop("Expected 24 metadata rows for ", experiment_id, "; found ", nrow(metadata), ".")
}

if (anyDuplicated(metadata$well) > 0) stop("Duplicated wells in the metadata.")

if (any(!stringr::str_detect(metadata$well, "^[A-H]0[7-9]$"))) {
  stop("RBT-ELS metadata wells are expected in plate columns 7-9.")
}

if (any(!metadata$replicate_letter %in% letters[1:5])) {
  stop("Could not read a replicate letter (a-e) from every treatment_identification.")
}

# Join and validate ------------------------------------------------------------

samples <- samples |>
  left_join(
    metadata |>
      select(
        well, metadata_well, biological_sample_ID, treatment_identification,
        chemical, control_or_treatment_group, nominal_concentration,
        nominal_concentration_units, biological_replicate, replicate_letter,
        condition, exposure_duration
      ),
    by = "well"
  )

if (anyNA(samples$treatment_identification)) {
  print(filter(samples, is.na(treatment_identification)))
  stop("Some wells in the STARsolo output have no metadata.")
}

if (!setequal(samples$well, metadata$well)) {
  stop("STARsolo wells and metadata wells do not match.")
}

samples <- samples |>
  mutate(
    technical_sample_id = paste(dataset_id, well, sep = "__"),
    sample_label = paste0("BRB_", condition, "_", replicate_letter),
    deduplicated_umis = as.numeric(Matrix::colSums(counts)),
    detected_genes = as.integer(Matrix::colSums(counts > 0))
  ) |>
  relocate(technical_sample_id, sample_label, well, condition, replicate_letter)

if (anyDuplicated(samples$sample_label) > 0) {
  stop("Duplicated condition + replicate combinations were created.")
}

colnames(counts) <- samples$technical_sample_id
rownames(counts) <- features$gene_id

# Summaries --------------------------------------------------------------------

tibble(
  genes = nrow(counts),
  samples = ncol(counts),
  total_umis = sum(counts),
  genes_detected_any_sample = sum(Matrix::rowSums(counts) > 0)
)

samples |>
  group_by(condition) |>
  summarise(
    samples = n(),
    replicates = paste(sort(replicate_letter), collapse = ","),
    median_umis = median(deduplicated_umis),
    median_genes = median(detected_genes),
    .groups = "drop"
  ) |>
  arrange(match(condition, c("S", "1ug", "3ug", "9ug", "27ug", "81ug")))

samples |>
  arrange(deduplicated_umis) |>
  select(technical_sample_id, sample_label, deduplicated_umis, detected_genes) |>
  head(5)

# Export -----------------------------------------------------------------------

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

saveRDS(counts, count_output)
readr::write_tsv(features, feature_output)
readr::write_tsv(select(samples, -source_matrix_column), sample_output)

#'
