#!/usr/bin/env Rscript
# =============================================================================
# 01_gsea_platform_comparison.R
# Gene set enrichment analysis (KEGG + GO Biological Process) on two sequencing
# platforms, and comparison of the platforms' results.
#
# All settings are in config.R. Nothing in this file needs editing.
#
# Steps
#   1. Build species-specific gene sets (downloaded once, then cached):
#        KEGG  : pathways for each species' KEGG organism code
#        GO BP : NCBI gene2go annotations, extended to all parent GO terms
#      Gene identifiers in the input tables are matched to NCBI Gene IDs.
#   2. Read each platform's DESeq2 table and rank genes, per contrast, with
#      each ranking metric in config.R (primary: the DESeq2 Wald statistic).
#   3. Run preranked GSEA (fgsea) for every species x platform x contrast x metric.
#   4. Compare the platforms: correlation of normalized enrichment scores (NES),
#      overlap of enriched gene sets, direction agreement; tables and figures.
#
# HOW TO RUN
#   1. Edit config.R (in the 03_GSEA folder): the only file you change.
#   2. Open this script in RStudio or Positron and click "Source"
#      (Ctrl+Shift+S on Windows, Cmd+Shift+S on Mac). Nothing else to set up.
#      Or from a terminal:  Rscript "<path to>/03_GSEA/scripts/01_gsea_platform_comparison.R"
#   Run the scripts in order: 01, then 02, then 03.
#
# Output (in OUTPUT_DIR, default <analysis folder>/results):
#   tables/00_id_mapping_summary.csv     gene ID matching per species x platform
#   tables/00_gene_set_summary.csv       gene sets per species x database
#   tables/01_gsea_results_all.csv.gz    every GSEA result (NES, p, padj, leading-edge genes)
#   tables/02_platform_pathway_pairs.csv.gz  each gene set's result on both platforms
#   tables/03_platform_concordance.csv   agreement statistics per contrast
#   tables/04_top_pathways_<species>_<db>.csv  wide NES/padj table by contrast
#   figures/fig1-fig4 ...                overview figures
#   run_provenance.txt                   annotation versions, settings, R session
# First run needs internet access to rest.kegg.jp, ftp.ncbi.nlm.nih.gov and
# current.geneontology.org; later runs reuse the files in ANNOTATION_DIR.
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
       "  Rscript \"<path to>/03_GSEA/scripts/01_gsea_platform_comparison.R\"
",
       "If that still fails, run this once and try again:
",
       "  Sys.setenv(GSEA_DIR = \"<path to>/03_GSEA\")", call. = FALSE)
}
.analysis_dir <- .find_analysis_dir()
source(file.path(.analysis_dir, "scripts", "utils.R"))
load_config(.analysis_dir)

## ---- 0b. Packages --------------------------------------------------------------
# Installs anything missing (fgsea and BiocParallel come from Bioconductor).
cran <- c("data.table", "ggplot2", "ashr", "R.utils", "scales", "patchwork")
bioc <- c("fgsea", "BiocParallel")
miss <- setdiff(c(cran, bioc), rownames(installed.packages()))
if (length(miss)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install(miss, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(fgsea); library(patchwork)
})
options(timeout = 7200)   # large NCBI downloads
`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a
for (d in c(ANNOTATION_DIR, TAB_DIR, FIG_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Download a file once; later runs reuse the local copy.
# You can also download the large files yourself (e.g. in a web browser) and save
# them in ANNOTATION_DIR under the name given in 'dest'. The script then uses
# your copy and skips the download. For .gz files, an already-unzipped copy
# (same name without ".gz") is accepted too.
download_once <- function(url, dest) {
  unzipped <- sub("\\.gz$", "", dest)
  for (p in unique(c(dest, unzipped)))
    if (file.exists(p) && file.size(p) > 0) {
      if (!grepl("^kegg_", basename(p))) msg("using local file ", p)
      return(p)
    }
  msg("downloading ", url, "\n            (to skip this, download it yourself and save it as ", dest, ")")
  tmp <- paste0(dest, ".part")
  ok <- tryCatch({ utils::download.file(url, tmp, mode = "wb", quiet = TRUE); TRUE },
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok || !file.exists(tmp) || file.size(tmp) == 0) {
    unlink(tmp)
    stop_clean("Download failed: ", url, "\nDownload it in a web browser, save it as\n  ", dest,
               "\nand run the script again. (Or check that this computer can reach that website.)")
  }
  file.rename(tmp, dest)
  dest
}

taxids   <- vapply(SPECIES, function(s) as.integer(s$ncbi_taxid), integer(1))
taxa_key <- paste(sort(unique(taxids)), collapse = "_")   # names the per-species annotation caches


## ---- 1. Gene sets -----------------------------------------------------------------

# 1a. NCBI gene_info: links gene symbols / locus tags / synonyms to NCBI Gene IDs.
#     The full file covers a whole taxonomic group, so only the configured
#     species are kept and cached.
load_gene_info <- function(taxids) {
  cache <- file.path(ANNOTATION_DIR, sprintf("gene_info_taxa_%s.tsv", taxa_key))
  if (!file.exists(cache)) {
    gz <- download_once(URL_GENE_INFO, file.path(ANNOTATION_DIR, basename(URL_GENE_INFO)))
    gi <- fread(gz, sep = "\t", quote = "", select = 1:10, colClasses = "character")
    setnames(gi, 1, "tax_id")
    gi <- gi[tax_id %in% as.character(taxids)]
    fwrite(gi, cache, sep = "\t")
  }
  gi <- fread(cache, sep = "\t", quote = "", colClasses = "character")
  setnames(gi, 1:5, c("tax_id", "GeneID", "Symbol", "LocusTag", "Synonyms"))
  gi
}

# 1b. KEGG pathways for one organism code. KEGG gene IDs for NCBI-annotated
#     species are NCBI Gene IDs, so they match the mapped input genes directly.
load_kegg <- function(org) {
  f_link <- download_once(sprintf("https://rest.kegg.jp/link/pathway/%s", org),
                          file.path(ANNOTATION_DIR, sprintf("kegg_link_pathway_%s.tsv", org)))
  f_list <- download_once(sprintf("https://rest.kegg.jp/list/pathway/%s", org),
                          file.path(ANNOTATION_DIR, sprintf("kegg_list_pathway_%s.tsv", org)))
  lk <- fread(f_link, header = FALSE, sep = "\t", quote = "", col.names = c("gene", "path"))
  ls <- fread(f_list, header = FALSE, sep = "\t", quote = "", col.names = c("path", "name"))
  lk[, `:=`(entrez = sub("^[a-z]+:", "", gene), path = sub("^path:", "", path))]
  ls[, `:=`(path = sub("^path:", "", path), name = sub(" - [^-]+\\(.*\\)$", "", name))]  # drop " - <species>" suffix
  num  <- as.integer(sub("^[a-z]+", "", lk$path))
  keep <- rep(TRUE, nrow(lk))
  if (KEGG_DROP_OVERVIEW) keep <- keep & !(num >= 1100 & num < 1400)   # global/overview maps
  if (KEGG_DROP_DISEASE)  keep <- keep & !(num >= 5000 & num < 6000)   # Human Diseases
  lk <- lk[keep]
  sets <- split(lk$entrez, lk$path)
  list(sets = lapply(sets, unique), names = setNames(ls$name, ls$path))
}

# 1c. GO structure (go-basic.obo): term names, namespaces and parent terms
#     (is_a and part_of relations). Obsolete terms are dropped.
parse_go_obo <- function(f) {
  x <- readLines(f, warn = FALSE)
  hdr <- grepl("^\\[", x)
  st <- cumsum(hdr)
  stype <- c(NA, x[hdr])[st + 1]
  keep <- st > 0 & stype == "[Term]"
  d <- data.table(s = st[keep], line = x[keep])
  tag <- function(p) d[grepl(p, line)]
  ids <- tag("^id: ")[, .(s, id = sub("^id: ", "", line))]
  nm  <- tag("^name: ")[, .(s, name = sub("^name: ", "", line))]
  ns  <- tag("^namespace: ")[, .(s, ns = sub("^namespace: ", "", line))]
  obs <- tag("^is_obsolete: true")[, .(s, obsolete = TRUE)]
  isa <- tag("^is_a: ")[, .(s, parent = sub("^is_a: (GO:[0-9]+).*", "\\1", line))]
  po  <- tag("^relationship: part_of ")[, .(s, parent = sub("^relationship: part_of (GO:[0-9]+).*", "\\1", line))]
  terms <- Reduce(function(a, b) merge(a, b, by = "s", all.x = TRUE), list(ids, nm, ns, obs))
  terms[is.na(obsolete), obsolete := FALSE]
  par <- merge(rbind(isa, po), ids, by = "s")[, .(id, parent)]
  list(terms = terms[obsolete == FALSE], parents = split(par$parent, par$id))
}

# Returns a function giving all ancestors of a GO term (memoised for speed).
go_ancestors <- function(parents) {
  memo <- new.env(hash = TRUE)
  anc <- function(t) {
    if (!is.null(memo[[t]])) return(memo[[t]])
    p <- parents[[t]]
    r <- if (is.null(p)) character(0) else unique(c(p, unlist(lapply(p, anc), use.names = FALSE)))
    memo[[t]] <- r
    r
  }
  anc
}

# 1d. NCBI gene2go: direct GO annotations per gene. The file covers all species
#     (~1.4 GB), so only the configured species are kept and cached.
load_gene2go <- function(taxids) {
  cache <- file.path(ANNOTATION_DIR, sprintf("gene2go_taxa_%s.tsv", taxa_key))
  if (!file.exists(cache)) {
    gz <- download_once(URL_GENE2GO, file.path(ANNOTATION_DIR, "gene2go.gz"))
    if (.Platform$OS.type == "unix" && nzchar(Sys.which("gzip")) && nzchar(Sys.which("awk"))) {
      cond <- paste(sprintf("$1==\"%s\"", taxids), collapse = " || ")   # filter while decompressing
      reader <- if (grepl("\\.gz$", gz)) "gzip -dc" else "cat"
      g2g <- fread(cmd = sprintf("%s '%s' | awk -F'\\t' '%s'", reader, gz, cond),
                   sep = "\t", quote = "", header = FALSE, colClasses = "character")
    } else {
      g2g <- fread(gz, sep = "\t", quote = "", header = FALSE, skip = 1, colClasses = "character")
      g2g <- g2g[V1 %in% as.character(taxids)]
    }
    setnames(g2g, c("tax_id", "GeneID", "GO_ID", "Evidence", "Qualifier", "GO_term", "PubMed", "Category"))
    fwrite(g2g, cache, sep = "\t")
  }
  fread(cache, sep = "\t", quote = "", colClasses = "character")
}

# GO BP gene sets: each gene's direct BP terms plus all their ancestors
# (standard "true path" propagation). NOT-qualified annotations are dropped,
# and the BP root term is removed (it would contain every annotated gene).
build_go_bp_sets <- function(g2g_sp, obo) {
  bp <- obo$terms[ns == "biological_process"]
  g <- g2g_sp[Category == "Process" & !grepl("^NOT", Qualifier), .(GeneID, GO_ID)]
  g <- unique(g[GO_ID %in% bp$id])
  anc <- go_ancestors(obo$parents)
  direct <- split(g$GO_ID, g$GeneID)
  prop <- lapply(direct, function(t) unique(c(t, unlist(lapply(t, anc), use.names = FALSE))))
  long <- data.table(GeneID = rep(names(prop), lengths(prop)), GO_ID = unlist(prop, use.names = FALSE))
  long <- long[GO_ID %in% bp$id & GO_ID != "GO:0008150"]
  sets <- split(long$GeneID, long$GO_ID)
  list(sets = sets, names = setNames(bp$name, bp$id), n_annotated_genes = length(direct))
}


## ---- 2. Gene identifiers -----------------------------------------------------------
# Input gene_id values are matched to NCBI Gene IDs:
#   "LOC120017344" -> 120017344 ; "120017344" -> 120017344 ;
#   symbols -> gene_info Symbol, then LocusTag, then case-insensitive Symbol,
#   then unambiguous Synonyms.
# Excel can turn symbols such as MARCH1 / SEPT2 into dates ("01-Mar"); those
# are translated back before matching.
fix_excel_symbol <- function(s) {
  m <- regmatches(s, regexec("^0?([0-9]+)-(Mar|Sep)$", s))[[1]]
  if (!length(m)) return(s)
  n <- m[2]
  if (m[3] == "Mar") c(paste0("march", n), paste0("marchf", n)) else c(paste0("sept", n), paste0("septin", n))
}

map_to_geneid <- function(ids, gi) {
  out <- rep(NA_character_, length(ids))
  loc <- grepl("^LOC[0-9]+$", ids)
  num <- grepl("^[0-9]+$", ids)
  out[loc] <- sub("^LOC", "", ids[loc])
  out[num] <- ids[num]
  lut_sym <- setNames(gi$GeneID, gi$Symbol)
  lut_low <- setNames(gi$GeneID, tolower(gi$Symbol))
  lut_tag <- setNames(gi$GeneID, gi$LocusTag)
  syn <- gi[Synonyms != "-", .(syn = unlist(strsplit(Synonyms, "|", fixed = TRUE))), by = GeneID]
  syn <- syn[!duplicated(syn) & !(syn %in% syn[duplicated(syn)])]   # keep synonyms that point to one gene only
  lut_syn <- setNames(syn$GeneID, syn$syn)
  for (i in which(!loc & !num)) {
    for (cn in fix_excel_symbol(ids[i])) {
      hit <- c(lut_sym[cn], lut_tag[cn], lut_low[tolower(cn)], lut_syn[cn])
      hit <- hit[!is.na(hit)]
      if (length(hit)) { out[i] <- hit[[1]]; break }
    }
  }
  out
}


## ---- 3. Ranking metrics --------------------------------------------------------------
# One value per gene for one contrast; genes without a usable estimate or an
# NCBI Gene ID are dropped. If two input rows map to the same Gene ID, the one
# with the larger absolute value is kept.
rank_genes <- function(d, metric) {
  d <- d[!is.na(entrez) & is.finite(lfc) & is.finite(se) & se > 0]
  s <- switch(metric,
    wald        = d$lfc / d$se,
    signed_logp = sign(d$lfc) * -log10(pmax(d$pvalue, .Machine$double.xmin)),
    shrunk_lfc  = ashr::get_pm(ashr::ash(d$lfc, d$se, mixcompdist = "normal", method = "shrink")),
    raw_lfc     = d$lfc)
  names(s) <- d$entrez
  s <- s[order(-abs(s))]; s <- s[!duplicated(names(s))]
  sort(s, decreasing = TRUE)
}


## ---- 4. Load annotation and input tables ----------------------------------------------
msg("loading NCBI gene_info")
gene_info <- load_gene_info(taxids)
obo_version <- NA_character_
if ("GO_BP" %in% DATABASES) {
  msg("loading NCBI gene2go")
  gene2go <- load_gene2go(taxids)
  msg("parsing GO structure")
  obo_file <- download_once(URL_GO_OBO, file.path(ANNOTATION_DIR, "go-basic.obo"))
  obo <- parse_go_obo(obo_file)
  obo_version <- sub("^data-version: ", "", grep("^data-version:", readLines(obo_file, n = 5), value = TRUE))
}

GENESETS <- list(); set_summary <- list(); map_summary <- list(); DATA <- list()
for (sp in names(SPECIES)) {
  cfg <- SPECIES[[sp]]
  gi <- gene_info[tax_id == as.character(cfg$ncbi_taxid)]
  if (!nrow(gi)) stop_clean("No genes for taxid ", cfg$ncbi_taxid, " in ", basename(URL_GENE_INFO),
                            ". Check ncbi_taxid, or pick the gene_info file for this species' group in config.R.")
  msg(sp, ": building gene sets (KEGG ", cfg$kegg_org, if ("GO_BP" %in% DATABASES) ", GO BP", ")")
  GENESETS[[sp]] <- list()
  if ("KEGG" %in% DATABASES) GENESETS[[sp]]$KEGG <- load_kegg(cfg$kegg_org)
  if ("GO_BP" %in% DATABASES) GENESETS[[sp]]$GO_BP <- build_go_bp_sets(gene2go[tax_id == as.character(cfg$ncbi_taxid)], obo)

  for (pf in names(cfg$files)) {
    d <- read_platform_table(sp, pf)                                   # checked, renamed columns
    ids <- unique(d$gene_id)
    d <- merge(d, data.table(gene_id = ids, entrez = map_to_geneid(ids, gi)), by = "gene_id")
    d[, dose := factor(dose, levels = cfg$dose_order)]
    DATA[[sp]][[pf]] <- d
    g <- unique(d[, .(gene_id, entrez)])
    map_summary[[paste(sp, pf)]] <- data.table(
      species = sp, platform = pf, genes = nrow(g),
      LOC_ids = sum(grepl("^LOC", g$gene_id)),
      mapped_to_GeneID = sum(!is.na(g$entrez)),
      in_any_KEGG_pathway = sum(g$entrez %in% unlist(GENESETS[[sp]]$KEGG$sets)),
      in_any_GO_BP_term = sum(g$entrez %in% unlist(GENESETS[[sp]]$GO_BP$sets)),
      unmapped_examples = paste(head(g[is.na(entrez), gene_id], 8), collapse = ", "))
  }
  for (db in DATABASES) {
    s <- GENESETS[[sp]][[db]]$sets
    set_summary[[paste(sp, db)]] <- data.table(species = sp, database = db, sets_total = length(s),
      sets_in_size_range = sum(lengths(s) >= MIN_SIZE & lengths(s) <= MAX_SIZE),
      genes_annotated = length(unique(unlist(s))))
  }
}
map_summary <- rbindlist(map_summary); set_summary <- rbindlist(set_summary)
fwrite(map_summary, file.path(TAB_DIR, "00_id_mapping_summary.csv"))
fwrite(set_summary, file.path(TAB_DIR, "00_gene_set_summary.csv"))
print(map_summary[, -"unmapped_examples"]); print(set_summary)
low <- map_summary[mapped_to_GeneID / genes < 0.8]
if (nrow(low)) warning("Fewer than 80% of genes matched an NCBI Gene ID for: ",
                       paste(low$species, low$platform, collapse = "; "),
                       ". See 00_id_mapping_summary.csv (unmapped_examples).", call. = FALSE)

# Gene sets as GMT files (usable in GSEA desktop, ExpressAnalyst, clusterProfiler)
for (sp in names(GENESETS)) for (db in DATABASES) {
  gs <- GENESETS[[sp]][[db]]
  lines <- vapply(names(gs$sets), function(k) paste(c(k, gs$names[[k]] %||% k, gs$sets[[k]]), collapse = "\t"), "")
  writeLines(lines, file.path(ANNOTATION_DIR, sprintf("%s_%s_entrez.gmt", sp, db)))
}


## ---- 5. Run GSEA ------------------------------------------------------------------------
# fgseaMultilevel with a fixed seed. One run per species x database x platform
# x contrast x metric ("own" = each platform's own genes), plus, for the primary
# metric, a run restricted to genes present on both platforms ("shared").
run_one <- function(stats, sets) {
  set.seed(SEED)
  bp <- if (NPROC > 1 && .Platform$OS.type == "unix") BiocParallel::MulticoreParam(NPROC, progressbar = FALSE, RNGseed = SEED)
        else BiocParallel::SerialParam(progressbar = FALSE)
  r <- suppressWarnings(fgseaMultilevel(sets, stats, minSize = MIN_SIZE, maxSize = MAX_SIZE,
                                        eps = FGSEA_EPS, BPPARAM = bp))
  r[, leadingEdge := vapply(leadingEdge, paste, "", collapse = ";")]
  r
}

res_file <- file.path(TAB_DIR, "01_gsea_results_all.csv.gz")
jobs <- list()
for (sp in names(SPECIES)) for (db in DATABASES) for (pf in names(SPECIES[[sp]]$files))
  for (ds in SPECIES[[sp]]$dose_order) {
    for (m in METRICS) jobs[[length(jobs) + 1]] <- list(sp = sp, db = db, pf = pf, ds = ds, m = m, u = "own")
    if (RUN_SHARED_UNIVERSE) jobs[[length(jobs) + 1]] <- list(sp = sp, db = db, pf = pf, ds = ds, m = PRIMARY_METRIC, u = "shared")
  }

# Saved results are reused only if they cover every species, database, metric and
# universe requested in config.R; only the requested ones are then kept.
run_gsea <- TRUE
if (REUSE_GSEA && file.exists(res_file)) {
  RES <- fread(res_file)
  want <- unique(rbindlist(lapply(jobs, function(j) data.table(species = j$sp, database = j$db, metric = j$m, universe = j$u))))
  have <- unique(RES[, .(species, database, metric, universe)])
  if (!nrow(want[!have, on = names(want)])) {
    msg("reusing saved GSEA results: ", res_file, " (delete it, or set REUSE_GSEA <- FALSE, to rerun GSEA)")
    RES <- RES[want, on = names(want), nomatch = NULL]
    run_gsea <- FALSE
  } else msg("saved GSEA results don't cover the current config.R settings; rerunning GSEA")
}
if (run_gsea) {
  msg("running ", length(jobs), " GSEA analyses on ", NPROC, " core(s)")
  RES <- vector("list", length(jobs))
  for (i in seq_along(jobs)) {
    j <- jobs[[i]]
    d <- DATA[[j$sp]][[j$pf]][dose == j$ds]
    if (j$u == "shared") {
      other <- setdiff(names(DATA[[j$sp]]), j$pf)
      d <- d[entrez %in% DATA[[j$sp]][[other]]$entrez]
    }
    st <- rank_genes(d, j$m)
    r <- run_one(st, GENESETS[[j$sp]][[j$db]]$sets)
    r[, `:=`(species = j$sp, database = j$db, platform = j$pf, dose = j$ds, metric = j$m,
             universe = j$u, n_ranked = length(st),
             name = unname(GENESETS[[j$sp]][[j$db]]$names[pathway]))]
    RES[[i]] <- r
    if (i %% 10 == 0 || i == length(jobs)) msg("GSEA ", i, "/", length(jobs))
  }
  RES <- rbindlist(RES)
  setcolorder(RES, c("species", "database", "metric", "universe", "platform", "dose", "pathway", "name",
                     "size", "ES", "NES", "pval", "padj", "log2err", "n_ranked", "leadingEdge"))
  # leading-edge genes also given as the input gene_id (symbol / LOC name)
  id_back <- unique(rbindlist(lapply(DATA, function(x) rbindlist(lapply(x, function(y) unique(y[, .(entrez, gene_id)]))))))
  id_back <- id_back[!duplicated(entrez)]
  lut_back <- setNames(id_back$gene_id, id_back$entrez)
  RES[, leadingEdge_ids := vapply(strsplit(leadingEdge, ";", fixed = TRUE),
                                  function(v) paste(ifelse(is.na(lut_back[v]), v, lut_back[v]), collapse = ";"), "")]
  fwrite(RES, res_file)
}
RES[, enriched := padj < ALPHA & abs(NES) >= NES_MIN]


## ---- 6. Platform comparison ------------------------------------------------------------
# Each gene set tested on both platforms is classified by where it is enriched:
# both (same or opposite direction), one platform only, or neither.
# Column suffixes: _RNA = reference platform ("RNA-seq"), _BRB = evaluated platform ("BRB-seq").
classify <- function(sb, sr, same) {
  fifelse(sb & sr & same, "Both, same direction",
  fifelse(sb & sr & !same, "Both, opposite direction",
  fifelse(sr, "RNA-seq only", fifelse(sb, "BRB-seq only", "Neither"))))
}
W <- dcast(RES, species + database + metric + universe + dose + pathway + name ~ platform,
           value.var = c("NES", "padj", "size"))
setnames(W, gsub("-seq", "", names(W)))
W <- W[!is.na(NES_BRB) & !is.na(NES_RNA)]
W[, `:=`(sig_BRB = padj_BRB < ALPHA & abs(NES_BRB) >= NES_MIN, sig_RNA = padj_RNA < ALPHA & abs(NES_RNA) >= NES_MIN,
         same_dir = sign(NES_BRB) == sign(NES_RNA))]
W[, class := classify(sig_BRB, sig_RNA, same_dir)]
fwrite(W, file.path(TAB_DIR, "02_platform_pathway_pairs.csv.gz"))

# Agreement statistics per species x database x metric x gene universe x contrast:
#   jaccard          = shared (same direction) / enriched on either platform
#   BRB_sig_also_RNA = share of BRB-seq-enriched sets also enriched in RNA-seq
#   RNA_sig_also_BRB = share of RNA-seq-enriched sets recovered by BRB-seq
#   NES_pearson / NES_spearman = correlation of NES over all sets tested on both
CONC <- W[, {
  either <- sig_BRB | sig_RNA
  shared <- sum(sig_BRB & sig_RNA & same_dir)
  .(sets_tested_both = .N,
    sig_RNA = sum(sig_RNA), sig_BRB = sum(sig_BRB),
    shared_same_dir = shared, shared_opposite = sum(sig_BRB & sig_RNA & !same_dir),
    RNA_only = sum(sig_RNA & !sig_BRB), BRB_only = sum(sig_BRB & !sig_RNA),
    jaccard = if (any(either)) shared / sum(either) else NA_real_,
    BRB_sig_also_RNA = if (any(sig_BRB)) shared / sum(sig_BRB) else NA_real_,
    RNA_sig_also_BRB = if (any(sig_RNA)) shared / sum(sig_RNA) else NA_real_,
    NES_pearson = cor(NES_BRB, NES_RNA), NES_spearman = cor(NES_BRB, NES_RNA, method = "spearman"),
    same_dir_all = mean(same_dir),
    same_dir_sig_either = if (any(either)) mean(same_dir[either]) else NA_real_)
}, by = .(species, database, metric, universe, dose)]
CONC[, dose := factor(dose, levels = unique(unlist(lapply(SPECIES, `[[`, "dose_order"))))]
setorder(CONC, species, database, metric, universe, dose)
fwrite(CONC, file.path(TAB_DIR, "03_platform_concordance.csv"))

# Wide table per species x database (primary metric): NES and padj by contrast
for (sp in names(SPECIES)) for (db in DATABASES) {
  x <- W[species == sp & database == db & metric == PRIMARY_METRIC & universe == "own"]
  wide <- dcast(x, pathway + name ~ dose, value.var = c("NES_RNA", "padj_RNA", "NES_BRB", "padj_BRB"))
  minp <- x[, .(min_padj = min(pmin(padj_RNA, padj_BRB))), by = pathway]
  wide <- merge(minp, wide, by = "pathway")[order(min_padj)]
  ord <- unlist(lapply(c("NES_RNA", "padj_RNA", "NES_BRB", "padj_BRB"), paste, SPECIES[[sp]]$dose_order, sep = "_"))
  setcolorder(wide, c("pathway", "name", "min_padj", intersect(ord, names(wide))))
  fwrite(wide, file.path(TAB_DIR, sprintf("04_top_pathways_%s_%s.csv", sp, db)))
}


## ---- 7. Overview figures ---------------------------------------------------------------
# same colours in every figure: RNA-seq blue, BRB-seq orange, both navy, opposite red
cls_col <- c("Both, same direction" = "#1F4E79", "RNA-seq only" = "#0072B2", "BRB-seq only" = "#E69F00",
             "Both, opposite direction" = "#C0392B", "Neither" = "grey82")
theme_set(theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(),
                                           strip.background = element_rect(fill = "grey95")))
dose_factor <- function(x, sp) factor(x, levels = SPECIES[[sp]]$dose_order,
                                      labels = SPECIES[[sp]]$dose_label[SPECIES[[sp]]$dose_order])

for (sp in names(SPECIES)) {
  # fig1: NES on the two platforms, one panel per database x contrast
  x <- W[species == sp & metric == PRIMARY_METRIC & universe == "own"]
  x[, dose := dose_factor(dose, sp)]
  x[, class := factor(class, levels = names(cls_col))]
  setorder(x, -class)
  lab <- x[, .(r = sprintf("r = %.2f", cor(NES_BRB, NES_RNA))), by = .(database, dose)]
  p <- ggplot(x, aes(NES_RNA, NES_BRB)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_abline(linetype = 2, colour = "grey40", linewidth = 0.3) +
    geom_point(aes(colour = class), size = 0.9, alpha = 0.8) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = r), hjust = -0.1, vjust = 1.4, size = 3) +
    scale_colour_manual(values = cls_col, drop = FALSE, name = paste0("Enriched (", SIG_LABEL, ")")) +
    facet_grid(database ~ dose) + coord_equal() +
    labs(x = "NES, conventional RNA-seq", y = "NES, BRB-seq",
         title = sprintf("%s: GSEA normalized enrichment scores, BRB-seq vs RNA-seq", SPECIES[[sp]]$label),
         subtitle = sprintf("Ranking metric: %s; each point is a gene set tested on both platforms", PRIMARY_METRIC)) +
    theme(legend.position = "bottom")
  ggsave(file.path(FIG_DIR, sprintf("fig1_NES_scatter_%s.png", sp)), p,
         width = 2.3 * length(SPECIES[[sp]]$dose_order) + 1, height = 2.5 * length(DATABASES) + 1.8, dpi = 200)

  # fig2: enriched sets shared vs platform-specific, per contrast
  cc <- CONC[species == sp & metric == PRIMARY_METRIC & universe == "own"]
  cl <- melt(cc, id.vars = c("database", "dose"), measure.vars = c("shared_same_dir", "RNA_only", "BRB_only", "shared_opposite"))
  cl[, variable := factor(variable, levels = c("shared_opposite", "BRB_only", "RNA_only", "shared_same_dir"),
                          labels = c("Both, opposite direction", "BRB-seq only", "RNA-seq only", "Both, same direction"))]
  cl[, dose := dose_factor(dose, sp)]
  jl <- cc[, .(database, dose = dose_factor(dose, sp),
               tot = shared_same_dir + RNA_only + BRB_only + shared_opposite, j = jaccard)]
  p2 <- ggplot(cl, aes(dose, value, fill = variable)) + geom_col(width = 0.7) +
    geom_text(data = jl, aes(dose, tot, label = ifelse(is.na(j), "", sprintf("J = %.2f", j))), inherit.aes = FALSE,
              vjust = -0.4, size = 3) +
    scale_fill_manual(values = cls_col, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    facet_wrap(~database, scales = "free_y") +
    labs(x = NULL, y = paste0("Enriched gene sets\n(", SIG_LABEL, ")"),
         title = sprintf("%s: enriched gene sets shared between platforms", SPECIES[[sp]]$label),
         subtitle = "J = Jaccard index (shared, same direction / enriched on either platform)") +
    theme(legend.position = "bottom")
  ggsave(file.path(FIG_DIR, sprintf("fig2_overlap_%s.png", sp)), p2, width = 9, height = 4.6, dpi = 200)

  # fig4: top 25 gene sets (smallest padj on either platform), both platforms
  for (db in DATABASES) {
    y <- RES[species == sp & database == db & metric == PRIMARY_METRIC & universe == "own"]
    top <- y[, .(m = min(padj)), by = pathway][order(m)][seq_len(min(25, .N)), pathway]
    y <- y[pathway %in% top]
    y[, name := factor(name, levels = rev(unique(y[order(match(pathway, top))]$name)))]
    y[, dose := dose_factor(dose, sp)]
    lim <- max(abs(y$NES))
    p3 <- ggplot(y, aes(dose, name)) +
      geom_point(aes(colour = NES, size = pmin(-log10(padj), 10), shape = enriched)) +
      scale_colour_gradient2(low = "#2166ac", mid = "grey92", high = "#b2182b", limits = c(-lim, lim)) +
      scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), name = paste0("Enriched\n(", SIG_LABEL, ")")) +
      scale_size_continuous(range = c(0.8, 4.5), name = "-log10 padj\n(capped at 10)") +
      facet_wrap(~platform) +
      labs(x = NULL, y = NULL, title = sprintf("%s: top %s gene sets (smallest padj on either platform)", SPECIES[[sp]]$label, db_label(db))) +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))
    ggsave(file.path(FIG_DIR, sprintf("fig4_top_%s_%s.png", db, sp)), p3, width = 10.5, height = 7.5, dpi = 200)
  }
}

# fig3: how the ranking metric changes platform agreement and enriched-set counts
# (only drawn when more than one ranking metric is run)
if (length(METRICS) > 1) {
mc <- CONC[universe == "own"]
mc[, metric := factor(metric, levels = METRICS)]
mc[, `:=`(sig_RNA = as.numeric(sig_RNA), sig_BRB = as.numeric(sig_BRB))]
mc_long <- melt(mc, id.vars = c("species", "database", "metric", "dose"),
                measure.vars = c("NES_pearson", "jaccard", "sig_RNA", "sig_BRB"))
mc_long[, variable := factor(variable, levels = c("NES_pearson", "jaccard", "sig_RNA", "sig_BRB"),
        labels = c("NES correlation (Pearson)", "Jaccard of enriched sets", "Enriched sets, RNA-seq", "Enriched sets, BRB-seq"))]
mc_long[, species := factor(species, levels = names(SPECIES), labels = vapply(SPECIES, `[[`, "", "label"))]
metric_col <- c(wald = "#1b6ca8", signed_logp = "#7b3294", shrunk_lfc = "#2a9d8f", raw_lfc = "#c76b29")
metric_lab <- c(wald = "Wald statistic", signed_logp = "sign(LFC) \u00d7 -log10 p", shrunk_lfc = "Shrunken LFC (ashr)", raw_lfc = "Raw LFC")
p4 <- ggplot(mc_long, aes(dose, value, colour = metric, group = metric)) +
  geom_line(linewidth = 0.5) + geom_point(size = 1.3) +
  facet_grid(variable ~ species + database, scales = "free", switch = "y") +
  scale_colour_manual(values = metric_col[METRICS], labels = metric_lab[METRICS]) +
  labs(x = NULL, y = NULL, colour = "Ranking metric", title = "Effect of the ranking metric on platform agreement") +
  theme(strip.placement = "outside", legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(FIG_DIR, "fig3_ranking_metric_comparison.png"), p4, width = 13, height = 9, dpi = 200)
}


## ---- 8. Provenance ----------------------------------------------------------------------
ann_date <- function(pattern) {
  f <- list.files(ANNOTATION_DIR, pattern, full.names = TRUE)
  if (length(f)) format(file.mtime(f[1]), "%Y-%m-%d") else "n/a"
}
prov <- c(sprintf("Run: %s", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
          sprintf("GO structure: go-basic.obo, %s", obo_version),
          sprintf("NCBI gene_info downloaded: %s", ann_date("^gene_info_taxa_")),
          if ("GO_BP" %in% DATABASES) sprintf("NCBI gene2go downloaded: %s", ann_date("^gene2go_taxa_")),
          sprintf("KEGG downloaded: %s", ann_date("^kegg_link")),
          sprintf("Settings: minSize=%d maxSize=%d enriched = padj<%.2f & |NES|>=%.1f eps=%g seed=%d primary metric=%s",
                  MIN_SIZE, MAX_SIZE, ALPHA, NES_MIN, FGSEA_EPS, SEED, PRIMARY_METRIC),
          "", capture.output(sessionInfo()))
writeLines(prov, file.path(OUTPUT_DIR, "run_provenance.txt"))
msg("done. Results in ", OUTPUT_DIR)
