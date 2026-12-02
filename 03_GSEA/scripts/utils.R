# =============================================================================
# utils.R  --  shared helpers for scripts 00-03 (no need to edit)
#
# Every script starts with the same few lines that find this file and call
# load_config(). load_config() reads config.R, fills in default folders and
# checks the settings, so problems are reported before any long step runs.
# =============================================================================

msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

stop_clean <- function(...) stop(paste0(...), call. = FALSE)

# -----------------------------------------------------------------------------
# load_config(): read config.R into the global environment and resolve folders
#   ANALYSIS_DIR : folder holding config.R (found by the bootstrap in each script)
#   PROJECT_DIR  : base folder for the input paths in config.R
#   OUTPUT_DIR, ANNOTATION_DIR, TAB_DIR, FIG_DIR, FOLLOWUP_DIR
# Two settings can also be changed from the command line without editing
# config.R:  GSEA_DATABASES=KEGG  and  GSEA_REUSE=FALSE
# -----------------------------------------------------------------------------
load_config <- function(analysis_dir) {
  cfg_file <- file.path(analysis_dir, "config.R")
  if (!file.exists(cfg_file)) stop_clean("config.R not found in ", analysis_dir)
  sys.source(cfg_file, envir = globalenv())
  g <- globalenv()
  assign("ANALYSIS_DIR", analysis_dir, g)

  if (is.null(g$PROJECT_DIR))    assign("PROJECT_DIR", dirname(analysis_dir), g)
  if (is.null(g$OUTPUT_DIR))     assign("OUTPUT_DIR", file.path(analysis_dir, "results"), g)
  if (is.null(g$ANNOTATION_DIR)) assign("ANNOTATION_DIR", file.path(analysis_dir, "annotation"), g)
  for (v in c("PROJECT_DIR", "OUTPUT_DIR", "ANNOTATION_DIR"))
    assign(v, normalizePath(path.expand(get(v, g)), mustWork = FALSE), g)
  assign("TAB_DIR", file.path(g$OUTPUT_DIR, "tables"), g)
  assign("FIG_DIR", file.path(g$OUTPUT_DIR, "figures"), g)
  assign("FOLLOWUP_DIR", file.path(g$OUTPUT_DIR, "followup"), g)

  # optional command-line overrides
  if (nzchar(Sys.getenv("GSEA_DATABASES")))
    assign("DATABASES", strsplit(Sys.getenv("GSEA_DATABASES"), ",")[[1]], g)
  if (nzchar(Sys.getenv("GSEA_REUSE")))
    assign("REUSE_GSEA", toupper(Sys.getenv("GSEA_REUSE")) == "TRUE", g)

  check_config()
  assign("SIG_LABEL", sprintf("padj < %.2f, |NES| ≥ %.1f", g$ALPHA, g$NES_MIN), g)
  msg("analysis folder: ", analysis_dir)
  msg("input folder:    ", g$PROJECT_DIR)
  invisible(TRUE)
}

# Checks the settings in config.R and that every input file exists.
check_config <- function() {
  g <- globalenv()
  if (!length(g$SPECIES)) stop_clean("config.R: SPECIES is empty")
  for (sp in names(g$SPECIES)) {
    s <- g$SPECIES[[sp]]
    for (f in c("label", "ncbi_taxid", "kegg_org", "files", "dose_order"))
      if (is.null(s[[f]])) stop_clean("config.R: SPECIES$", sp, " has no '", f, "'")
    if (!setequal(names(s$files), c("RNA-seq", "BRB-seq")))
      stop_clean("config.R: SPECIES$", sp, "$files must have exactly two entries named ",
                 "\"RNA-seq\" (reference platform) and \"BRB-seq\" (platform being evaluated)")
    if (is.null(s$dose_label)) g$SPECIES[[sp]]$dose_label <- setNames(s$dose_order, s$dose_order)
  }
  need <- c("gene_id", "dose", "lfc", "se", "pvalue")
  if (!all(need %in% names(g$COLUMNS)))
    stop_clean("config.R: COLUMNS must name at least: ", paste(need, collapse = ", "))
  if (!g$PRIMARY_METRIC %in% g$METRICS) stop_clean("config.R: PRIMARY_METRIC must be one of METRICS")
  bad <- setdiff(g$METRICS, c("wald", "signed_logp", "shrunk_lfc", "raw_lfc"))
  if (length(bad)) stop_clean("config.R: unknown ranking metric(s): ", paste(bad, collapse = ", "))
  bad <- setdiff(g$DATABASES, c("KEGG", "GO_BP"))
  if (length(bad)) stop_clean("config.R: unknown database(s): ", paste(bad, collapse = ", "),
                              " (use \"KEGG\" and/or \"GO_BP\")")
  files <- unlist(lapply(names(g$SPECIES), function(sp) input_path(g$SPECIES[[sp]]$files)))
  miss <- files[!file.exists(files)]
  if (length(miss))
    stop_clean("Input table(s) not found:\n  ", paste(miss, collapse = "\n  "),
               "\nCheck PROJECT_DIR and SPECIES$...$files in config.R.")
}

# Input paths in config.R may be absolute or relative to PROJECT_DIR.
input_path <- function(p) {
  abs <- grepl("^(/|~|[A-Za-z]:)", p)
  out <- ifelse(abs, p, file.path(get("PROJECT_DIR", globalenv()), p))
  normalizePath(path.expand(out), mustWork = FALSE)
}

# -----------------------------------------------------------------------------
# read_platform_table(): read one species x platform table, rename its columns
# to the pipeline's names (config.R section 3), keep the configured contrasts
# and check the content. 'required' lists the columns the calling script needs.
# -----------------------------------------------------------------------------
read_platform_table <- function(species, platform, required = c("gene_id", "dose", "lfc", "se", "pvalue")) {
  g <- globalenv(); s <- g$SPECIES[[species]]
  path <- input_path(s$files[[platform]])
  d <- data.table::fread(path)
  where <- sprintf("%s, %s (%s)", species, platform, path)

  cols <- g$COLUMNS[intersect(names(g$COLUMNS), required)]
  miss <- cols[!cols %in% names(d)]
  if (length(miss))
    stop_clean("Column(s) missing in ", where, ": ", paste(miss, collapse = ", "),
               "\nColumns present: ", paste(names(d), collapse = ", "),
               "\nEdit COLUMNS in config.R if your file uses other names.")
  present <- g$COLUMNS[g$COLUMNS %in% names(d)]
  d <- d[, unname(present), with = FALSE]
  data.table::setnames(d, unname(present), names(present))

  d[, gene_id := as.character(gene_id)]
  d[, dose := as.character(dose)]
  for (v in intersect(c("lfc", "se", "pvalue", "padj", "baseMean", "dispersion"), names(d)))
    if (!is.numeric(d[[v]])) stop_clean("Column '", g$COLUMNS[[v]], "' is not numeric in ", where)

  absent <- setdiff(s$dose_order, unique(d$dose))
  if (length(absent))
    stop_clean("Contrast(s) ", paste(absent, collapse = ", "), " listed in dose_order are not in the ",
               "dose column of ", where, ". Values found: ", paste(unique(d$dose), collapse = ", "))
  d <- d[dose %in% s$dose_order]
  dup <- d[duplicated(d[, .(gene_id, dose)])]
  if (nrow(dup))
    stop_clean(nrow(dup), " duplicated gene x contrast rows in ", where,
               " (first: ", dup$gene_id[1], ", ", dup$dose[1], "). Each gene should appear once per contrast.")
  d[]
}

# One readable name per gene set collection
db_label <- function(db) c(KEGG = "KEGG", GO_BP = "GO BP")[[db]]
