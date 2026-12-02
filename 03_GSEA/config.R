# =============================================================================
# config.R  --  the ONLY file you need to edit to run this analysis
# =============================================================================
#
# This pipeline compares gene set enrichment analysis (GSEA) results between two
# sequencing platforms run on the same samples: a reference platform
# (conventional RNA-seq) and a platform being evaluated (BRB-seq).
#
# To reproduce or adapt it:
#   1. Put one DESeq2 results table per species x platform somewhere on disk
#      (format described in section 2, and in example/input_format_example.csv;
#      scripts/00_prepare_input_from_deseq2.R builds these tables from a DESeq2 object).
#   2. Edit sections 1-3 below: where the tables are, which species/contrasts
#      they contain, and (if needed) your column names.
#   3. Save this file, then open each script in scripts/ in RStudio or Positron
#      and click "Source", in this order:
#        01_gsea_platform_comparison.R  ->  02_followup_analyses.R  ->  03_presentation_figures.R
#      (or from a terminal: Rscript "<path to>/03_GSEA/scripts/01_gsea_platform_comparison.R", etc.)
#      The scripts find this file by themselves; no paths need setting anywhere else.
#
# Sections 4-6 hold analysis settings; the defaults reproduce the published
# analysis. Section 7 holds study-specific follow-up checks that you can switch
# off (set to NULL) when you adapt the pipeline to another study.
# =============================================================================


## ---- 1. Folders ----------------------------------------------------------------
# Folder that the input file paths in section 2 are relative to.
# NULL = the folder that contains this analysis folder (i.e. the parent of the
# folder holding config.R). You can also give an absolute path, for example
# "/Users/me/projects/fish_rnaseq" or "C:/data/fish_rnaseq".
PROJECT_DIR <- NULL

# Where results and the downloaded annotation files are written.
# NULL = "results" and "annotation" inside the folder that holds config.R.
OUTPUT_DIR     <- NULL
ANNOTATION_DIR <- NULL


## ---- 2. Species, input files and contrasts --------------------------------------
# One entry per species. For each species give:
#   label      : name used in figure titles
#   ncbi_taxid : NCBI Taxonomy ID (look it up at https://www.ncbi.nlm.nih.gov/taxonomy)
#   kegg_org   : KEGG organism code (look it up at https://www.genome.jp/kegg/catalog/org_list.html)
#   files      : one DESeq2 results table per platform. Keep the two names
#                "RNA-seq" (reference platform) and "BRB-seq" (platform being
#                evaluated); to compare two other platforms, put the reference
#                platform's table under "RNA-seq" and the other under "BRB-seq".
#                Paths are relative to PROJECT_DIR (or absolute).
#   dose_order : the contrasts to analyse, as written in the table's dose column,
#                in the order they should appear in tables and figures
#                (usually lowest to highest concentration). Each value is one
#                DESeq2 contrast against that species' reference group.
#   dose_label : (optional) display labels for figures, named by dose_order.
SPECIES <- list(
  lake_trout = list(
    label      = "Lake trout (6PPD-Q)",
    ncbi_taxid = 8040L,               # Salvelinus namaycush
    kegg_org   = "snh",
    files = c("RNA-seq" = "02_DEG/results/lt/deg_concordance/2b_platform_RNAseq_all_fitted_genes.csv",
              "BRB-seq" = "02_DEG/results/lt/deg_concordance/2b_platform_BRBseq_all_fitted_genes.csv"),
    # Contrasts vs C6 (0.22 ug/L, lowest concentration, used as the reference group)
    dose_order = c("C5", "C4", "C3", "C2"),
    dose_label = c(C5 = "C5 (0.58 \u00b5g/L)", C4 = "C4 (1.3)", C3 = "C3 (3.4)", C2 = "C2 (7.6)")
  ),
  rainbow_trout = list(
    label      = "Rainbow trout (B[a]P)",
    ncbi_taxid = 8022L,               # Oncorhynchus mykiss
    kegg_org   = "omy",
    files = c("RNA-seq" = "02_DEG/results/rbt/deg_concordance/2b_platform_RNAseq_all_fitted_genes.csv",
              "BRB-seq" = "02_DEG/results/rbt/deg_concordance/2b_platform_BRBseq_all_fitted_genes.csv"),
    # Contrasts vs solvent control (nominal B[a]P concentrations)
    dose_order = c("1ug", "3ug", "9ug", "27ug", "81ug"),
    dose_label = c("1ug" = "1 \u00b5g/L", "3ug" = "3", "9ug" = "9", "27ug" = "27", "81ug" = "81")
  )
)


## ---- 3. Column names in your input tables ----------------------------------------
# Left side: what the pipeline calls each column. Right side: the column name in
# YOUR files. Change only the right side. One row per gene per contrast.
#   gene_id    : NCBI gene identifier, in any of these forms:
#                  "LOC120017344" (NCBI LOC name), "120017344" (NCBI Gene ID),
#                  or the NCBI gene symbol for that species ("cyp1a").
#                Ensembl IDs are NOT matched; convert them to NCBI first.
#   dose       : contrast name, matching dose_order in section 2
#   lfc        : UNSHRUNKEN log2 fold change from DESeq2 results()
#   se         : its standard error (DESeq2 "lfcSE")
#   pvalue     : DESeq2 Wald test p-value
#   padj       : DESeq2 BH-adjusted p-value          (used by script 02)
#   baseMean   : mean of normalized counts           (used by script 02, optional)
#   dispersion : DESeq2 gene-wise dispersion         (used by script 02, optional)
COLUMNS <- c(
  gene_id    = "gene_id",
  dose       = "dose",
  lfc        = "lfc",
  se         = "se",
  pvalue     = "pvalue",
  padj       = "padj",
  baseMean   = "baseMean",
  dispersion = "dispersion"
)


## ---- 4. GSEA settings ------------------------------------------------------------
DATABASES      <- c("KEGG", "GO_BP")  # gene set collections to test
# Ranking metrics run. The main results use PRIMARY_METRIC; the others are a
# sensitivity analysis (fig3, table J). Set METRICS <- "wald" to run only the
# primary metric (about 3x faster; fig3 and table J are then skipped).
METRICS        <- c("wald", "signed_logp", "shrunk_lfc", "raw_lfc")
PRIMARY_METRIC <- "wald"              # metric used for the main results and figures
#   wald        = log2FC / SE (the DESeq2 Wald statistic)
#   signed_logp = sign(log2FC) x -log10(p)
#   shrunk_lfc  = ashr-shrunken log2FC (as DESeq2 lfcShrink(type = "ashr"))
#   raw_lfc     = unshrunken log2FC
MIN_SIZE  <- 15       # smallest gene set tested (genes present in the ranked list)
MAX_SIZE  <- 500      # largest gene set tested
FGSEA_EPS <- 1e-10    # lower bound for fgsea p-values (0 = exact but slower)
SEED      <- 42       # random seed, for reproducible permutation p-values
NPROC     <- max(1L, parallel::detectCores() - 1L)   # CPU cores used by fgsea
# Also run the primary metric with each platform restricted to genes present in
# both platforms' tables (separates detection differences from effect differences)
RUN_SHARED_UNIVERSE <- TRUE
# Reuse saved GSEA results if they exist (TRUE), so changing the settings in
# section 5 only redoes the comparison. FALSE (default) always recomputes, so a
# rerun never reports enrichment results from earlier inputs or settings.
REUSE_GSEA <- FALSE


## ---- 5. What counts as an enriched gene set ----------------------------------------
ALPHA      <- 0.05   # BH-adjusted p-value cutoff
NES_MIN    <- 1.5    # and |NES| at least this
NES_STRONG <- 2      # "strong" RNA-seq gene sets in the recovery analysis (script 02)
DEG_LFC    <- log2(1.5)  # DEG fold-change cutoff used to measure response strength (script 02)
DEG_PADJ   <- 0.05       # DEG adjusted p cutoff (script 02)


## ---- 6. Annotation sources ---------------------------------------------------------
# Downloaded once into ANNOTATION_DIR and reused afterwards.
# To avoid the slow automatic download, you can download these files yourself
# (e.g. in a web browser) into ANNOTATION_DIR, keeping the file names in the
# URLs below (gene2go.gz, All_Non-mammalian_vertebrates.gene_info.gz,
# go-basic.obo). The script then uses your copies and skips the download.
# KEGG: removes global/overview maps (011xx-013xx, e.g. "Metabolic pathways")
# and Human Diseases maps (05xxx), which are copied from human onto every species.
KEGG_DROP_OVERVIEW <- TRUE
KEGG_DROP_DISEASE  <- TRUE
# NCBI gene_info is split by taxonomic group. Pick the file that contains your
# species: Mammalia, Non-mammalian_vertebrates, Invertebrates, Plants, Fungi, ...
# (see https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/)
URL_GENE_INFO <- "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Non-mammalian_vertebrates/All_Non-mammalian_vertebrates.gene_info.gz"
URL_GENE2GO   <- "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz"     # GO annotations, all species (~1.4 GB)
URL_GO_OBO    <- "https://current.geneontology.org/ontology/go-basic.obo" # GO structure


## ---- 7. Study-specific follow-up checks (script 02) ---------------------------------
# These reproduce specific numbers discussed for the trout study. Set any of
# them to NULL to skip it when adapting the pipeline.

# Single pathway whose platform difference is examined gene by gene (section G)
FOLLOWUP_PATHWAY <- list(species = "lake_trout", database = "KEGG",
                         name = "Oxidative phosphorylation")

# Pathways discussed in an earlier publication, shown on both platforms (section H)
# (Lin et al. 2026, Environ Sci Technol, Figure 2; KEGG names as of 2026)
PUBLISHED_PATHWAYS <- list(species = "lake_trout", database = "KEGG", names = c(
  "Arachidonic acid metabolism", "RIG-I-like receptor signaling pathway",
  "NOD-like receptor signaling pathway", "Toll-like receptor signaling pathway",
  "Efferocytosis", "Cytokine-cytokine receptor interaction", "Ferroptosis",
  "Necroptosis", "Retinol metabolism", "Focal adhesion", "ECM-receptor interaction",
  "Ribosome", "Proteasome"))

# Species whose reference-only KEGG pathways are split into recurring vs sporadic
# (section F), and the pathways shown on the presentation slide (F2)
RECURRING_SPECIES <- "rainbow_trout"
RECURRING_SHOW <- c("Retinol metabolism", "Pentose and glucuronate interconversions",
                    "Steroid biosynthesis", "Biosynthesis of unsaturated fatty acids",
                    "Arachidonic acid metabolism", "Tryptophan metabolism",
                    "Pyruvate metabolism", "Glycolysis / Gluconeogenesis",
                    "Propanoate metabolism")

# Selected pathways drawn as NES bar charts for one contrast per species
# (script 03, pathways_<species>.png). In 'pathways', left: gene set name exactly
# as in the results; right: short label for the figure. contrast_label is shown
# on the axis. NULL = skip.
SELECTED_PATHWAYS <- list(
  lake_trout = list(database = "KEGG", dose = "C2", contrast_label = "6PPD-q 7.6 \u00b5g/L",
                    pathways = c(
    "Toll-like receptor signaling pathway"               = "Toll-like receptor signaling",
    "NOD-like receptor signaling pathway"                = "NOD-like receptor signaling",
    "RIG-I-like receptor signaling pathway"              = "RIG-I-like receptor signaling",
    "Integrated stress response (ISR) signaling pathway" = "Integrated stress response",
    "Proteasome"                                         = "Proteasome",
    "Autophagy - animal"                                 = "Autophagy",
    "Ribosome"                                           = "Ribosome",
    "Oxidative phosphorylation"                          = "Oxidative phosphorylation",
    "Drug metabolism - cytochrome P450"                  = "Drug metabolism - CYP450",
    "Homologous recombination"                           = "Homologous recombination",
    "Cell cycle"                                         = "Cell cycle",
    "DNA replication"                                    = "DNA replication")),
  rainbow_trout = list(database = "KEGG", dose = "27ug", contrast_label = "B[a]P 5.5 \u00b5g/L",
                       pathways = c(
    "Metabolism of xenobiotics by cytochrome P450"       = "Xenobiotics by CYP450",
    "Drug metabolism - cytochrome P450"                  = "Drug metabolism - CYP450",
    "Drug metabolism - other enzymes"                    = "Drug metabolism - other",
    "Glutathione metabolism"                             = "Glutathione metabolism",
    "Porphyrin metabolism"                               = "Porphyrin metabolism",
    "Steroid hormone biosynthesis"                       = "Steroid hormone biosynthesis",
    "Proteasome"                                         = "Proteasome",
    "Neuroactive ligand-receptor interaction"            = "Neuroactive ligand-receptor"))
)

# Check of DESeq2 standard errors against the two-group approximation (section K):
# one contrast with equal group sizes (n_per_group samples in each group)
SE_CHECK <- list(species = "lake_trout", dose = "C3", n_per_group = 4)
