# =============================================================================
# 00_upstream / 03_build_count_matrices.R
#
# Last upstream step. Turns the upstream outputs into the four count matrices
# and two sample sheets that every downstream analysis reads.
#
# Run from the repository root:   Rscript 00_upstream/03_build_count_matrices.R
#
# INPUTS  (copy the upstream outputs into data/upstream/ with these names)
#   data/upstream/lt_rnaseq_featurecounts.txt   gene_counts.txt from rnaseq/03_featurecounts_LT.sh
#   data/upstream/rbt_rnaseq_featurecounts.txt  gene_counts.txt from rnaseq/03_featurecounts_RBT.sh
#   data/upstream/lt_brbseq_umi_counts.rds      lt_els_brbseq_ncbi_umi_counts.rds  from brbseq/02_build_count_matrix_LT.R
#   data/upstream/lt_brbseq_samples.tsv         lt_els_brbseq_ncbi_samples.tsv     from brbseq/02_build_count_matrix_LT.R
#   data/upstream/rbt_brbseq_umi_counts.rds     rbt_els_brbseq_ncbi_umi_counts.rds from brbseq/02_build_count_matrix_RBT.R
#   data/upstream/rbt_brbseq_samples.tsv        rbt_els_brbseq_ncbi_samples.tsv    from brbseq/02_build_count_matrix_RBT.R
#   metadata/metadata_brbseq_trout_samples.csv  nominal and measured concentrations
#
# OUTPUTS (the inputs of 01_global_structure, 02_DEG and 04_tPOD)
#   data/counts/lt_rnaseq_counts.csv    data/counts/lt_brbseq_counts.csv
#   data/counts/rbt_rnaseq_counts.csv   data/counts/rbt_brbseq_counts.csv
#       column 1 = gene_id (NCBI gene ID), then one column of raw counts per
#       library. All sequenced libraries are kept; each analysis selects its
#       samples with the `analysed` column of the sample sheet.
#   data/samples/lt_samples.csv         data/samples/rbt_samples.csv
#       one row per library (both platforms):
#       sample_id      column name in the count matrix
#       species        lt / rbt
#       platform       rnaseq / brbseq
#       group          treatment group code of the study
#       replicate      replicate label of the fish within the group
#       pair_key       group_replicate, the same on both platforms (e.g. C2_R1)
#       nominal_conc_ug_L, measured_conc_ug_L
#       is_reference   TRUE for the reference group of the dose-response analyses
#       analysed       TRUE if the library is used in the platform comparison
#       note           why a library is not analysed
#       upstream_id    the library's name in the upstream output (traceability)
#
# SAMPLE NAMES:  <RNA|BRB>_<group>_<replicate>
#   lake trout     groups C2-C6 (7.6 ... 0.22 ug/L measured) and SC (solvent control)
#                  replicates R1-R5            e.g. RNA_C2_R1, BRB_C2_R1
#   rainbow trout  groups S (solvent control), 1ug, 3ug, 9ug, 27ug, 81ug (nominal)
#                  and WC (water control); replicates a-e   e.g. RNA_1ug_a, BRB_1ug_a
# =============================================================================

suppressPackageStartupMessages(library(Matrix))

up  <- "data/upstream"
dir.create("data/counts",  recursive = TRUE, showWarnings = FALSE)
dir.create("data/samples", recursive = TRUE, showWarnings = FALSE)

f <- c(lt_rna  = "lt_rnaseq_featurecounts.txt",  rbt_rna = "rbt_rnaseq_featurecounts.txt",
       lt_brb  = "lt_brbseq_umi_counts.rds",     lt_brbs = "lt_brbseq_samples.tsv",
       rbt_brb = "rbt_brbseq_umi_counts.rds",    rbt_brbs = "rbt_brbseq_samples.tsv")
f <- setNames(file.path(up, f), names(f))
miss <- f[!file.exists(f)]
if (length(miss)) stop("Missing upstream output(s):\n  ", paste(miss, collapse = "\n  "),
                       "\nRun from the repository root; see the header of this script.")
meta <- read.csv("metadata/metadata_brbseq_trout_samples.csv", check.names = FALSE)

# ---- concentrations (from the metadata) --------------------------------------
lt_conc <- data.frame(group = c("SC", "C2", "C3", "C4", "C5", "C6"),
                      nominal_conc_ug_L  = c(0, 10, 5, 2.5, 1.25, 0.625),
                      measured_conc_ug_L = c(0, 7.6, 3.4, 1.3, 0.58, 0.22))
rbt_conc <- data.frame(group = c("WC", "S", "1ug", "3ug", "9ug", "27ug", "81ug"),
                       nominal_conc_ug_L  = c(0, 0, 1, 3, 9, 27, 81),
                       measured_conc_ug_L = c(0, 0, 0.064, 0.22, 1, 5.5, 17))
# check against the metadata (BRB-seq plate)
chk <- function(m, conc, grp) {
  x <- merge(data.frame(group = grp, nominal = as.numeric(m$nominal_concentration),
                        measured = suppressWarnings(as.numeric(m$measured_concentration))),
             conc, by = "group")
  ok <- x$nominal == x$nominal_conc_ug_L & (is.na(x$measured) | x$measured == x$measured_conc_ug_L)
  if (!all(ok)) stop("Concentrations differ from metadata/metadata_brbseq_trout_samples.csv")
}
m_lt  <- meta[meta$organism == "Lake trout", ]
chk(m_lt, lt_conc, ifelse(grepl("^SC", m_lt$treatment_identification), "SC",
                          substr(m_lt$treatment_identification, 1, 2)))
m_rbt <- meta[meta$organism == "Rainbow trout", ]
chk(m_rbt, rbt_conc, ifelse(grepl("^S", m_rbt$treatment_identification, ignore.case = TRUE), "S",
                            paste0(sub("[a-e]$", "", m_rbt$treatment_identification), "ug")))

# ---- readers -------------------------------------------------------------------
read_featurecounts <- function(path) {
  x <- read.delim(path, comment.char = "#", check.names = FALSE)
  m <- as.matrix(x[, -(1:6)]); rownames(m) <- x$Geneid
  colnames(m) <- basename(dirname(colnames(m)))   # .../<library>/Aligned.sortedByCoord.out.bam
  storage.mode(m) <- "integer"
  m
}
read_starsolo <- function(rds, samples) {
  m <- as.matrix(readRDS(rds))
  s <- read.delim(samples, check.names = FALSE)
  stopifnot(setequal(colnames(m), s$technical_sample_id))
  s <- s[match(colnames(m), s$technical_sample_id), ]
  storage.mode(m) <- "integer"
  list(m = m, s = s)
}
write_counts <- function(m, name) {
  stopifnot(!anyDuplicated(rownames(m)), !anyDuplicated(colnames(m)), !anyNA(m))
  write.csv(data.frame(gene_id = rownames(m), m, check.names = FALSE),
            file.path("data/counts", paste0(name, "_counts.csv")), row.names = FALSE)
  message(sprintf("%-14s %6d genes x %2d libraries", name, nrow(m), ncol(m)))
}
sheet <- function(sample_id, species, platform, group, replicate, upstream_id, conc, ref) {
  d <- data.frame(sample_id, species, platform, group, replicate,
                  pair_key = paste(group, replicate, sep = "_"), upstream_id)
  d <- merge(d, conc, by = "group", sort = FALSE)
  d$is_reference <- d$group == ref
  d[, c("sample_id", "species", "platform", "group", "replicate", "pair_key",
        "nominal_conc_ug_L", "measured_conc_ug_L", "is_reference", "upstream_id")]
}

# sort samples: platform, then concentration, then replicate
ord <- function(d) {
  d <- d[order(d$platform != "rnaseq", d$measured_conc_ug_L, d$group, d$replicate), ]
  list(d = d, rna = d$sample_id[d$platform == "rnaseq"], brb = d$sample_id[d$platform == "brbseq"])
}

# ---- lake trout ------------------------------------------------------------------
# RNA-seq library folders: C2R1 ... C6R5 (exposed fish) and
# NS.X0148...LT-PCMXC6R1 ... R5 (RNA-seq solvent controls)
r <- read_featurecounts(f[["lt_rna"]])
up_id <- colnames(r)
grp <- ifelse(grepl("PCMX", up_id), "SC", sub("^(C[2-6])R[0-9]+$", "\\1", up_id))
rep <- paste0("R", sub(".*R([0-9]+)$", "\\1", up_id))
stopifnot(all(grp %in% lt_conc$group))
colnames(r) <- paste("RNA", grp, rep, sep = "_")
s_rna <- sheet(colnames(r), "lt", "rnaseq", grp, rep, up_id, lt_conc, "C6")

b <- read_starsolo(f[["lt_brb"]], f[["lt_brbs"]])
stopifnot(identical(b$s$sample_label, paste0("BRB_", b$s$condition, "_R", b$s$biological_replicate)))
colnames(b$m) <- b$s$sample_label
s_brb <- sheet(b$s$sample_label, "lt", "brbseq", b$s$condition,
               paste0("R", b$s$biological_replicate), b$s$technical_sample_id, lt_conc, "C6")

stopifnot(identical(rownames(r), rownames(b$m)) || setequal(rownames(r), rownames(b$m)))
b$m <- b$m[rownames(r), ]
lt <- rbind(s_rna, s_brb)
lt$analysed <- lt$group != "SC"
lt$note <- ifelse(lt$analysed, "",
  "solvent control; different fish on the two platforms, so not used (C6 = 0.22 ug/L is the reference)")
o <- ord(lt)
write_counts(r[, o$rna], "lt_rnaseq"); write_counts(b$m[, o$brb], "lt_brbseq")
write.csv(o$d, "data/samples/lt_samples.csv", row.names = FALSE)

# ---- rainbow trout -------------------------------------------------------------
# RNA-seq library folders: NS.1582...RE2-<group><letter>P<n>-WT4-RNASeq,
# group = S (solvent control), C (water control) or 1ug ... 81ug
r <- read_featurecounts(f[["rbt_rna"]])
up_id <- colnames(r)
code <- sub("^.*RE2-([0-9]*ug|S|C)([a-e])P[0-9]+-WT4-RNASeq$", "\\1_\\2", up_id)
stopifnot(!any(code == up_id))
grp <- sub("_.*", "", code); grp[grp == "C"] <- "WC"
rep <- sub(".*_", "", code)
colnames(r) <- paste("RNA", grp, rep, sep = "_")
s_rna <- sheet(colnames(r), "rbt", "rnaseq", grp, rep, up_id, rbt_conc, "S")

b <- read_starsolo(f[["rbt_brb"]], f[["rbt_brbs"]])
stopifnot(identical(b$s$sample_label, paste0("BRB_", b$s$condition, "_", b$s$replicate_letter)))
colnames(b$m) <- b$s$sample_label
s_brb <- sheet(b$s$sample_label, "rbt", "brbseq", b$s$condition, b$s$replicate_letter,
               b$s$technical_sample_id, rbt_conc, "S")

stopifnot(setequal(rownames(r), rownames(b$m)))
b$m <- b$m[rownames(r), ]
rbt <- rbind(s_rna, s_brb)
rbt$analysed <- rbt$group != "WC"
rbt$note <- ifelse(rbt$analysed, "", "water control; not part of the platform comparison")
o <- ord(rbt)
write_counts(r[, o$rna], "rbt_rnaseq"); write_counts(b$m[, o$brb], "rbt_brbseq")
write.csv(o$d, "data/samples/rbt_samples.csv", row.names = FALSE)

message("Done: data/counts/ and data/samples/")
