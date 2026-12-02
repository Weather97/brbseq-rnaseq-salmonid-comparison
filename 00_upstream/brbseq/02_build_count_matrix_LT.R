#' ----------------------------------------------------------------------
#' title: "11c. NCBI count matrix for LT-ELS"
#' knitr:
#'   opts_knit:
#'     root.dir: ".."
#' ----------------------------------------------------------------------
#'
#' # 11c. Build the NCBI count matrix for lake trout ELS (MQ.UDI.4)
#'
#' ## Purpose
#'
#' Create the analysis-ready BRB-seq UMI count matrix for the lake trout
#' early-life-stage (LT-ELS) 6PPD-quinone experiment from the NCBI STARsolo run,
#' and attach the experimental metadata (well, treatment, nominal and measured
#' concentration, replicate) to every sample. Same method as Step 11 (Alper) and
#' Step 11b (rainbow trout ELS).
#'
#' ## Inputs
#'
#' - NCBI STARsolo raw gene matrix for MQ.UDI.4
#'   (`04_intermediate/04c_alignment_ncbi/MQ_UDI_4/Solo.out/Gene/raw`)
#' - Original 96-well BRB-seq barcode table (well -> barcode)
#' - Experimental metadata from Alper (`metadata/metadata_brbseq_trout_samples.csv`)
#'
#' ## Outputs
#'
#' In `06_analysis_ready/06a_counts/`:
#'
#' - `lt_els_brbseq_ncbi_umi_counts.rds`: sparse gene x sample UMI matrix
#' - `lt_els_brbseq_ncbi_features.tsv`: gene table
#' - `lt_els_brbseq_ncbi_samples.tsv`: sample table with plate position,
#'   treatment, nominal and measured concentration, replicate, UMI totals and
#'   genes detected
#' - `lt_els_brbseq_ncbi_umi_counts.csv`: the same counts as a plain table
#'   (columns = `technical_sample_id`), for download
#' - `lt_els_brbseq_expressanalyst_measured_conc.txt` / `.csv`: ExpressAnalyst
#'   dose-response input (`#NAME` = sample label, `#CLASS:Dose` = measured
#'   concentration, solvent control = 0)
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
#' - The alignment used the lake trout NCBI index in
#'   `LT_rerun/star_index_ncbi` (GCF_016432855.1, SaNama_1.0), the same
#'   reference as the lake trout RNA-seq rerun.
#' - The metadata writes wells column-first (`10E`); they are converted to the
#'   pipeline format (`E10`).
#' - Treatment IDs are `SC-(n)` for the solvent control and `CxRy` for
#'   treatments; sample labels become `BRB_SC_R1`, `BRB_C2_R1`, ...
#' - Measured concentrations are taken from the metadata (C2 = 7.6 ... C6 =
#'   0.22 ug/L; solvent control = 0).
#' - Column names follow the existing convention `MQ_UDI_4__<well>`, so the
#'   comparison script can read this matrix directly.
#' - No samples or genes are filtered here, and no existing file is overwritten.
#'

# chunk label: build-ncbi-count-matrix-lt-els

library(Matrix)
library(tidyverse)

# Input files ------------------------------------------------------------------

# Run from the repository root. BRBSEQ_DIR = the folder where 01_starsolo_*.sh was run.
brbseq_dir <- Sys.getenv("BRBSEQ_DIR", ".")
solo_directory <- file.path(brbseq_dir, "04_intermediate/04c_alignment_ncbi/MQ_UDI_4/Solo.out/Gene/raw") # <<<<<<<<< EDIT if needed

matrix_file   <- file.path(solo_directory, "umiDedup-1MM_Directional.mtx")
feature_file  <- file.path(solo_directory, "features.tsv")
barcode_file  <- file.path(solo_directory, "barcodes.tsv")

barcode_table_file <- "00_upstream/brbseq/barcodes_v5D_96_brb.txt"

metadata_file <- "metadata/metadata_brbseq_trout_samples.csv"

dataset_id    <- "MQ_UDI_4"
experiment_id <- "LKT-ELS_6PPD-Q_96h" # value of dataset_or_experiment in the metadata
plate_columns <- 10:12

input_files <- c(matrix_file, feature_file, barcode_file, barcode_table_file, metadata_file)
missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0) {
  stop("These input files are missing:\n", paste(missing_files, collapse = "\n"))
}

# Output files -----------------------------------------------------------------

output_directory <- file.path(brbseq_dir, "06_analysis_ready/06a_counts") # <<<<<<<<< EDIT if preferred

count_output     <- file.path(output_directory, "lt_els_brbseq_ncbi_umi_counts.rds")
count_csv_output <- file.path(output_directory, "lt_els_brbseq_ncbi_umi_counts.csv")
feature_output   <- file.path(output_directory, "lt_els_brbseq_ncbi_features.tsv")
sample_output    <- file.path(output_directory, "lt_els_brbseq_ncbi_samples.tsv")
ea_txt_output    <- file.path(output_directory, "lt_els_brbseq_expressanalyst_measured_conc.txt")
ea_csv_output    <- file.path(output_directory, "lt_els_brbseq_expressanalyst_measured_conc.csv")

output_files <- c(count_output, count_csv_output, feature_output, sample_output,
                  ea_txt_output, ea_csv_output)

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

if (!all(as.integer(stringr::str_sub(samples$well, 2)) %in% plate_columns)) {
  stop("MQ.UDI.4 contains barcodes outside plate columns 10-12.")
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
    measured_concentration = as.numeric(measured_concentration),
    biological_replicate = as.integer(biological_replicate),
    condition = if_else(
      stringr::str_detect(treatment_identification, "^SC"),
      "SC",
      stringr::str_extract(treatment_identification, "^C[0-9]+")
    )
  )

if (nrow(metadata) != 24) {
  stop("Expected 24 metadata rows for ", experiment_id, "; found ", nrow(metadata), ".")
}

if (anyDuplicated(metadata$well) > 0) stop("Duplicated wells in the metadata.")

if (any(!stringr::str_detect(metadata$well, "^[A-H]1[0-2]$"))) {
  stop("LT-ELS metadata wells are expected in plate columns 10-12.")
}

if (anyNA(metadata$condition) || anyNA(metadata$biological_replicate)) {
  stop("Could not read a condition and replicate from every metadata row.")
}

if (anyNA(metadata$measured_concentration)) {
  stop("Missing measured concentrations in the metadata.")
}

# Join and validate ------------------------------------------------------------

samples <- samples |>
  left_join(
    metadata |>
      select(
        well, metadata_well, biological_sample_ID, treatment_identification,
        chemical, control_or_treatment_group, condition,
        nominal_concentration, nominal_concentration_units,
        measured_concentration, measured_concentration_units,
        biological_replicate, exposure_duration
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
    sample_label = paste0("BRB_", condition, "_R", biological_replicate),
    deduplicated_umis = as.numeric(Matrix::colSums(counts)),
    detected_genes = as.integer(Matrix::colSums(counts > 0))
  ) |>
  relocate(technical_sample_id, sample_label, well, condition, biological_replicate)

if (anyDuplicated(samples$sample_label) > 0) {
  stop("Duplicated condition + replicate combinations were created.")
}

colnames(counts) <- samples$technical_sample_id
rownames(counts) <- features$gene_id

if (sum(counts) != sum(samples$deduplicated_umis)) {
  stop("Per-sample UMI totals do not equal the matrix total.")
}

# Summaries --------------------------------------------------------------------

tibble(
  genes = nrow(counts),
  samples = ncol(counts),
  total_umis = sum(counts),
  genes_detected_any_sample = sum(Matrix::rowSums(counts) > 0)
)

samples |>
  group_by(condition, measured_concentration) |>
  summarise(
    samples = n(),
    replicates = paste(sort(biological_replicate), collapse = ","),
    median_umis = median(deduplicated_umis),
    median_genes = median(detected_genes),
    .groups = "drop"
  ) |>
  arrange(measured_concentration)

samples |>
  arrange(deduplicated_umis) |>
  select(technical_sample_id, sample_label, deduplicated_umis, detected_genes) |>
  head(5)

# Export -----------------------------------------------------------------------

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

saveRDS(counts, count_output)
readr::write_tsv(features, feature_output)
readr::write_tsv(select(samples, -source_matrix_column), sample_output)

# Plain count table (one row per gene), columns in matrix order
count_table <- as.matrix(counts)
readr::write_csv(
  as_tibble(count_table, rownames = "gene_id"),
  count_csv_output
)

# ExpressAnalyst dose-response input --------------------------------------------
# Row 1 #NAME = sample labels, row 2 #CLASS:Dose = measured concentration,
# then raw UMI counts. Samples sorted by concentration.

ea_order <- order(samples$measured_concentration, samples$condition,
                  samples$biological_replicate)

ea_header <- rbind(
  c("#NAME", samples$sample_label[ea_order]),
  c("#CLASS:Dose", format(samples$measured_concentration[ea_order],
                          drop0trailing = TRUE, trim = TRUE, scientific = FALSE))
)
ea_body <- cbind(rownames(count_table), count_table[, ea_order, drop = FALSE])

write_ea <- function(path, sep) {
  utils::write.table(rbind(ea_header, ea_body), path, sep = sep,
                     quote = FALSE, row.names = FALSE, col.names = FALSE)
}
write_ea(ea_txt_output, "\t")
write_ea(ea_csv_output, ",")

ea_header

#'
