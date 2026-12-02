# GSEA platform comparison: BRB-seq vs conventional RNA-seq (GO BP + KEGG)

This folder holds the code for the pathway-level (gene set enrichment) comparison of BRB-seq and conventional RNA-seq run on the same samples. It covers two early-life-stage fish exposures:

- **Lake trout (*Salvelinus namaycush*), 6PPD-quinone:** C5, C4, C3 and C2 vs C6 (0.22 µg/L, lowest concentration, used as the reference group)
- **Rainbow trout (*Oncorhynchus mykiss*), benzo[a]pyrene:** 1, 3, 9, 27 and 81 µg/L vs solvent control

The question is whether the two platforms tell the same biological story at the pathway level. Conventional RNA-seq is treated as the reference, and BRB-seq is the platform being evaluated.

The pipeline is written so it can be rerun on another computer, or adapted to another study, by editing **one file: `config.R`**. You don't need to edit the scripts.

---

## 1. Quick start

1. **Install R ≥ 4.3.** Script 01 installs any missing packages the first time it runs (see [Requirements](#7-requirements)).
2. **Put your input tables somewhere** (format in [section 3](#3-input-table-format)). One table per species × platform.
3. **Edit `config.R`**, sections 1–3: where the tables are, which species and contrasts they contain, and your column names if they differ.
4. **Run the scripts in order: 01, then 02, then 03.** Open each one in RStudio or Positron and click **Source** (Ctrl+Shift+S on Windows, Cmd+Shift+S on Mac). Or from a terminal:

```bash
Rscript "/path/to/03_GSEA/scripts/01_gsea_platform_comparison.R"   # gene sets + GSEA + platform comparison
Rscript "/path/to/03_GSEA/scripts/02_followup_analyses.R"          # follow-up numbers (needs 01)
Rscript "/path/to/03_GSEA/scripts/03_presentation_figures.R"       # presentation figures (needs 01, 02)
```

The scripts work out where they are saved and find `config.R` by themselves. You don't need to set a working directory or any paths outside `config.R`.

The first run of script 01 downloads annotation files (about 1.5 GB, mostly NCBI `gene2go`) and takes roughly 30–60 min (longer on Windows, where fgsea uses one core). Later runs reuse the downloads.

Before any long step starts, the scripts check `config.R` and the input tables. A wrong path, missing column, unknown contrast name or duplicated row stops the run with a message saying what to fix.

**Only if the script says it can't find `config.R`** (for example, when its code is pasted into a plain R console rather than run from the file), tell R where the folder is once, then run the script again:

```r
Sys.setenv(GSEA_DIR = "C:/Users/me/Desktop/03_GSEA")   # the folder that contains config.R; use / not \
```

---

## 2. Folder layout

```
03_GSEA/                         <- the "analysis folder"
├── config.R                          <- the only file you edit
├── README.md
├── scripts/
│   ├── 00_prepare_input_from_deseq2.R   optional: builds the input table from a DESeq2 object
│   ├── 01_gsea_platform_comparison.R    gene sets, ranking, fgsea, platform comparison
│   ├── 02_followup_analyses.R           recovery, platform-unique sets, response strength, sensitivity
│   ├── 03_presentation_figures.R        figures used in the presentation
│   └── utils.R                          shared helpers (reads config.R and checks it)
├── example/
│   └── input_format_example.csv         8 rows showing the input format
├── annotation/                       <- created on the first run (downloaded gene sets, cached)
└── results/                          <- created on the first run
    ├── tables/  figures/  followup/
    └── run_provenance.txt
```

**Where the input tables can be.** File paths in `config.R` are relative to `PROJECT_DIR`. By default (`PROJECT_DIR <- NULL`) that is the folder *containing* `03_GSEA`. In this repository that is the repository root, and the inputs are the DESeq2 tables written by `02_DEG` (`02_lt_deg_concordance.R`, `04_rbt_deg_concordance.R`):

```
<repository>/                         <- PROJECT_DIR (default)
├── 02_DEG/results/lt/deg_concordance/2b_platform_RNAseq_all_fitted_genes.csv
├── 02_DEG/results/lt/deg_concordance/2b_platform_BRBseq_all_fitted_genes.csv
├── 02_DEG/results/rbt/deg_concordance/...
└── 03_GSEA/
```

Run from the `03_GSEA` folder: `Rscript scripts/01_gsea_platform_comparison.R`, then `Rscript scripts/02_followup_analyses.R`, then `Rscript scripts/03_presentation_figures.R` (makes manuscript Figure 3, `results/figures/presentation/pathways_<species>.png`). `00_prepare_input_from_deseq2.R` is only needed for DESeq2 tables in another format.

**Note on manuscript Figure 3.** The published Figure 3 was drawn from an earlier run of these scripts (KEGG/NCBI annotation downloaded 28 October 2026), with colours and panel layout finished separately (red for rainbow trout, blue for lake trout). Rerunning with current KEGG/GO annotation gives NES values within 0.15 of those shown, with no change in direction or significance; `03_presentation_figures.R` draws the same pathways in its default colours.

Your tables can be anywhere. Either set `PROJECT_DIR` to the folder that holds them, or write absolute paths in `SPECIES$...$files`:

```r
PROJECT_DIR <- "/Users/me/data/trout_rnaseq"          # macOS / Linux
PROJECT_DIR <- "C:/Users/me/data/trout_rnaseq"        # Windows: use forward slashes
```

`OUTPUT_DIR` and `ANNOTATION_DIR` can also be moved (for example, to share one annotation download between projects).

---

## 3. Input table format

One CSV (or tab-separated) file per **species × platform**, in long format: **one row per gene per contrast**. These are ordinary DESeq2 `results()` columns, stacked for all contrasts. `example/input_format_example.csv` shows real rows:

```
gene_id,dose,lfc,se,pvalue,padj,baseMean,dispersion
LOC120017344,C2,0.190549,0.188135,0.311142,0.446374,791.384,0.0326846
LOC120017344,C3,0.101999,0.188051,0.587542,0.722404,791.384,0.0326846
...
```

| Column | Required? | Content |
|---|---|---|
| `gene_id` | yes | NCBI gene identifier: an NCBI LOC name (`LOC120017344`), a numeric NCBI Gene ID (`120017344`), or the NCBI gene symbol for that species (`cyp1a`). Mixed forms in one file are fine. |
| `dose` | yes | Contrast name, e.g. `C3` or `27ug`. Must match `dose_order` in `config.R`. Each contrast is that group vs the reference group. |
| `lfc` | yes | **Unshrunken** log2 fold change (`results()$log2FoldChange`, *not* `lfcShrink()`) |
| `se` | yes | Its standard error (`results()$lfcSE`) |
| `pvalue` | yes | Wald test p-value |
| `padj` | script 02 | BH-adjusted p-value, used to count DEGs |
| `baseMean` | optional | Mean normalized count (used in the follow-up pathway check) |
| `dispersion` | optional | DESeq2 dispersion (used in the standard-error check) |

**Your columns have other names?** Change the right-hand side of `COLUMNS` in `config.R` section 3, e.g. `lfc = "log2FoldChange"`, `se = "lfcSE"`, `gene_id = "gene"`. Extra columns are ignored.

**Gene IDs.** Gene sets are built from NCBI annotation, so IDs must be NCBI-based. Ensembl IDs are not matched and need converting first (for example with Ensembl BioMart's "NCBI gene ID" attribute). Script 01 writes `results/tables/00_id_mapping_summary.csv` and warns if fewer than 80% of genes map. In this study over 99.7% mapped.

**Gene symbols that Excel turned into dates** (`MARCH1` → `1-Mar`) are repaired automatically.

**Which genes to include.** Every gene DESeq2 tested, not only the significant ones: GSEA ranks the whole list. Genes removed by your low-count filter, or with `NA` p-values, can simply be left out.

### Building the table from a DESeq2 object (`00_prepare_input_from_deseq2.R`)

If you have a fitted `DESeqDataSet` saved with `saveRDS(dds, "dds.rds")`, edit section 1 of `scripts/00_prepare_input_from_deseq2.R`:

```r
DDS_FILE  <- "path/to/dds.rds"
FACTOR    <- "dose"        # column of colData(dds) with the groups
REFERENCE <- "control"     # every contrast is "<level> vs control"
LEVELS    <- NULL          # NULL = all other levels
OUT_FILE  <- "path/to/lake_trout_RNAseq_for_gsea.csv"
```

then click **Source** (or run it with `Rscript`) once per species × platform. It writes the table in the format above, with the column names `config.R` expects by default. Run your own filtering before `DESeq()`, as you normally would.

---

## 4. Editing `config.R`

`config.R` is commented line by line. In short:

| Section | What to set | Usually change? |
|---|---|---|
| 1. Folders | `PROJECT_DIR`, `OUTPUT_DIR`, `ANNOTATION_DIR` | Yes, if your tables are not next to the analysis folder |
| 2. Species | for each species: `label`, `ncbi_taxid`, `kegg_org`, the two input `files`, `dose_order`, optional `dose_label` | Yes |
| 3. Columns | the column names in your tables | Only if they differ |
| 4. GSEA settings | databases, ranking metrics, gene set size 15–500, seed, cores | No (defaults reproduce the study) |
| 5. Enrichment cutoff | `ALPHA = 0.05`, `NES_MIN = 1.5`, DEG cutoffs | Only to test other cutoffs |
| 6. Annotation sources | KEGG map filters, NCBI download URLs | Only for non-vertebrate species |
| 7. Study-specific checks | single-pathway and published-pathway checks | Set to `NULL` for another study |

**Platform names.** `files` must contain exactly two entries named `"RNA-seq"` (reference) and `"BRB-seq"` (evaluated). To compare two other platforms, keep the names and put the reference platform's table under `"RNA-seq"`.

**After changing sections 1–4,** delete `results/tables/01_gsea_results_all.csv.gz` (or set `REUSE_GSEA <- FALSE`) so GSEA is rerun. Changes to section 5 only need a rerun of the comparison: script 01 reuses the saved GSEA results and finishes in a few minutes.

**Command-line shortcuts** (no edit needed): `GSEA_DATABASES=KEGG Rscript ...` runs one database; `GSEA_REUSE=FALSE Rscript ...` forces a fresh GSEA run.

### Adapting to another species or study

1. **NCBI Taxonomy ID** → `ncbi_taxid`: search the species at <https://www.ncbi.nlm.nih.gov/taxonomy> (e.g. zebrafish 7955, fathead minnow 90988).
2. **KEGG organism code** → `kegg_org`: find it at <https://www.genome.jp/kegg/catalog/org_list.html> (e.g. zebrafish `dre`). If KEGG has no genome for your species, set `DATABASES <- "GO_BP"`.
3. **NCBI gene_info file** → `URL_GENE_INFO` (section 6): pick the group containing your species at <https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/>. The default (`Non-mammalian_vertebrates`) covers fish, birds, amphibians and reptiles.
4. **Contrasts** → `dose_order`, exactly as written in your table's `dose` column.
5. **Section 7** → set `FOLLOWUP_PATHWAY`, `PUBLISHED_PATHWAYS`, `RECURRING_SPECIES`, `SELECTED_PATHWAYS` and `SE_CHECK` to `NULL`, or point them at pathways and contrasts relevant to your study. Those parts of scripts 02 and 03 are then skipped.

One species is fine; just keep one entry in `SPECIES`.

---

## 5. What the scripts do

### Gene sets (script 01)

| | Lake trout | Rainbow trout |
|---|---|---|
| KEGG organism | `snh` | `omy` |
| GO source | NCBI gene2go, taxid 8040 | NCBI gene2go, taxid 8022 |

- **Gene IDs:** `LOC<number>` is the NCBI Gene ID itself. Symbols are matched with NCBI gene_info (Symbol, then LocusTag, then unique synonyms).
- **KEGG:** from the KEGG REST API. Overview maps (011xx–013xx, e.g. "Metabolic pathways") and Human Diseases maps (05xxx) are excluded.
- **GO Biological Process:** fish GO annotations are mostly electronic (IEA). Each gene's terms are propagated to all parent terms (`is_a` + `part_of`, go-basic.obo), which is standard for GSEA. `NOT` annotations and the BP root term are dropped.
- **Reuse elsewhere:** GMT files of all gene sets are written to `annotation/` (e.g. for GSEA desktop, ExpressAnalyst or clusterProfiler).
- **Annotation versions** used in a run are recorded in `results/run_provenance.txt`. Delete `annotation/` to download fresh copies.

### Ranking metrics

| Metric | Formula | Notes |
|---|---|---|
| **`wald` (primary)** | log2FC / lfcSE | DESeq2's own test statistic: a signed signal-to-noise value |
| `signed_logp` | sign(log2FC) × −log10(p) | Reimand et al. 2019 protocol. For a Wald test it gives the same gene order as `wald`; only the weights differ |
| `shrunk_lfc` | ashr posterior mean of log2FC | Equivalent to DESeq2 `lfcShrink(type = "ashr")`, computed from log2FC and lfcSE |
| `raw_lfc` | unshrunken log2FC | Used in the earlier lake trout analysis (Lin et al. 2026) |

**Why `wald` is the primary metric:**

- **It accounts for precision.** Ranking by fold change alone puts a noisy low-count gene with a large log2FC above a well-measured gene with a moderate one. Low-count genes are where BRB-seq and RNA-seq disagree most.
- **It is the type of statistic GSEA was designed for.** The original GSEA ranks by signal-to-noise (Subramanian et al. 2005). In the benchmark by Zyla et al. (2017), t-like statistics gave the best balance of sensitivity and false-positive control.
- **padj is not used for ranking.** BH-adjusted p-values are tied for large blocks of genes (e.g. 25% of lake trout RNA-seq genes share one padj value), so GSEA would have no order to work with.
- **Shrunken LFC is a reasonable alternative**, but with weak responses shrinkage pulls most genes to almost exactly 0 and GSEA loses power, which is clear in rainbow trout.

### GSEA and platform comparison

- Preranked GSEA with **fgsea** (`fgseaMultilevel`; gene sets of 15–500 genes; seed 42), separately for each species × platform × contrast × ranking metric.
- A gene set is **enriched** at BH padj < 0.05 **and** |NES| ≥ 1.5 (`ALPHA`, `NES_MIN`), the cutoff used in Lin et al. 2026.
- **Agreement** between platforms is measured by the Pearson correlation of NES across all gene sets tested on both (no cutoff), the share of RNA-seq-enriched sets also enriched in BRB-seq in the same direction (*recovery*), and the Jaccard index of enriched sets.
- **Sensitivity run:** `universe = "shared"` repeats the primary analysis with both platforms restricted to genes present in both tables, separating gene detection differences from differences in measured effects.

---

## 6. Outputs

### `results/tables/` and `results/figures/` (script 01)

| File | Content |
|---|---|
| `tables/00_id_mapping_summary.csv` | Genes mapped to NCBI Gene IDs and annotated, per species × platform |
| `tables/00_gene_set_summary.csv` | Number of gene sets per database, and how many are in the 15–500 size range |
| `tables/01_gsea_results_all.csv.gz` | Every fgsea result (NES, p, padj, leading-edge genes) for every species × database × metric × platform × contrast |
| `tables/02_platform_pathway_pairs.csv.gz` | Each gene set's NES/padj on both platforms and its agreement class |
| `tables/03_platform_concordance.csv` | Per contrast: enriched sets per platform, shared (same/opposite direction), platform-only, Jaccard, NES Pearson/Spearman |
| `tables/04_top_pathways_<species>_<db>.csv` | Wide table of NES/padj by contrast for both platforms, sorted by padj |
| `figures/fig1_NES_scatter_<species>.png` | NES, BRB-seq vs RNA-seq, by contrast |
| `figures/fig2_overlap_<species>.png` | Shared vs platform-specific enriched sets, with Jaccard |
| `figures/fig3_ranking_metric_comparison.png` | Platform agreement under the four ranking metrics |
| `figures/fig4_top_<db>_<species>.png` | Top 25 gene sets on both platforms |
| `run_provenance.txt` | Settings, annotation versions and R session info |

### `results/followup/` (script 02)

| File | Content |
|---|---|
| `A_recovery_of_rnaseq_pathways.csv` | Share of RNA-seq-enriched sets also enriched in BRB-seq (same direction), overall and for strong sets (\|NES\| ≥ 2) |
| `B_platform_unique_pathways.csv` | Sets enriched on one platform only: % same direction and median \|NES\| on the other platform |
| `B_opposite_direction_counts.csv` | Sets enriched on both platforms in opposite directions, per contrast |
| `C_response_strength_vs_agreement.csv`, `C_spearman_DEGs_vs_agreement.csv` | RNA-seq DEG count vs platform agreement, all contrasts (Spearman ρ) |
| `D_precision_gap_SE_ratio.csv` | Median BRB-seq / RNA-seq DESeq2 standard error |
| `E_pvalue_inflation.csv` | % of gene sets with raw p < 0.05 per contrast (≈5% expected with no effect) |
| `F_kegg_rnaseq_only_by_dose_count.csv`, `F2_recurring_vs_sporadic_selected.csv` | RNA-seq-only KEGG pathways by number of contrasts enriched (`RECURRING_SPECIES`) |
| `G_followup_pathway.csv` | One pathway (`FOLLOWUP_PATHWAY`) gene by gene: median log2FC per platform, gene-level correlation |
| `H_published_pathways.csv` | Pathways from an earlier paper (`PUBLISHED_PATHWAYS`) on both platforms |
| `I_cutoff_sensitivity.csv` | Jaccard overlap across padj and \|NES\| cutoffs |
| `J_ranking_metric_comparison.csv` | Enriched sets and NES correlation for each ranking metric |
| `K_deseq2_se_check.csv` | Confirms the inputs are unshrunken Wald results (log2FC/SE reproduces the DESeq2 p-values) |
| `sessionInfo.txt` | R session info |

### `results/figures/presentation/` (script 03): figure guide

Every figure in the presentation, plus summary figures for the manuscript. Each bar chart is saved with a `.csv` of the numbers it shows. Figures are grouped by the question they answer; the last column is a suggestion only.

| Question | File | What it shows | Suggested use |
|---|---|---|---|
| **Do the platforms agree on pathway enrichment?** | `scatter_<species>.png` | NES, BRB-seq vs RNA-seq, every gene set, by database × contrast, with Pearson r | Main |
| | `overlap_<species>_<db>.png` | Enriched sets per contrast: both platforms (same / opposite direction) or one platform only | Main or SI |
| | `recovery.png` | % of RNA-seq-enriched sets also enriched in BRB-seq, all and strong (\|NES\| ≥ 2), per contrast (table A) | **Main** (headline result) |
| **What explains the differences?** | `deg_vs_agreement.png` | RNA-seq DEG count vs NES correlation, all contrasts, GO BP and KEGG (table C) | Main |
| | `platform_only_sets.png` | Sets enriched on one platform only: their NES on the other platform; mostly same direction, just below the cutoff (table B) | Main or SI |
| | `se_ratio.png` | Gene-level DESeq2 standard error, BRB-seq / RNA-seq, per contrast (table D) | SI |
| | `pvalue_check.png` | % of GO BP sets with raw p < 0.05 per contrast; why weak contrasts need caution (table E) | SI |
| **Do they tell the same biology?** | `pathways_<species>.png` | NES of selected pathways at one contrast (`SELECTED_PATHWAYS`) | Main |
| | `go_top_<species>.png` | The 16 GO BP terms with the smallest padj, both platforms, all contrasts | Main or SI |
| | `published_pathways.png` | Pathways from Lin et al. 2026 on both platforms (`PUBLISHED_PATHWAYS`, table H) | SI / Discussion |
| | `recurring_pathways.png` | RNA-seq-only KEGG pathways in rainbow trout: recurring vs sporadic (table F2) | SI |
| | `followup_pathway_lfc.png` | One pathway's genes (OXPHOS): median log2FC per platform (table G) | SI |
| **Are the conclusions robust?** | `metric_comparison.png` | Enriched GO BP terms under each ranking metric (table J) | SI |
| | `shared_genes_sensitivity.png` | Agreement using each platform's own genes vs only genes measured on both | SI |
| | `cutoff_sensitivity.png` | Overlap of enriched sets across padj and \|NES\| cutoffs (table I) | SI |

Script 01's overview figures in `results/figures/` (`fig1`–`fig4`) show the same results in a more compact, all-in-one form (fig2 adds the Jaccard index per contrast; fig4 shows the top 25 sets per database). They are useful for a quick check of a new run.

---

## 7. Requirements

- **R ≥ 4.3.** The published results used R 4.6.1.
- **Packages:** CRAN `data.table`, `ggplot2`, `ashr`, `R.utils`, `scales`, `patchwork`; Bioconductor `fgsea`, `BiocParallel`. Script 01 installs missing ones. `DESeq2` is only needed for script 00.
- **Internet on the first run only:** `rest.kegg.jp`, `ftp.ncbi.nlm.nih.gov`, `current.geneontology.org`. Behind an institutional firewall, these three domains need to be allowed.
- **Downloading the annotation files yourself.** The automatic download of `gene2go` (1.4 GB) can be slow. You can instead download the files in a web browser and put them in the `annotation` folder (create it inside `03_GSEA` if it doesn't exist yet). The script then uses your copies and skips the download. Keep these exact file names; an unzipped copy without `.gz` also works:

  | Save as (in `annotation/`) | Download from |
  |---|---|
  | `gene2go.gz` | <https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz> |
  | `All_Non-mammalian_vertebrates.gene_info.gz` | <https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Non-mammalian_vertebrates/All_Non-mammalian_vertebrates.gene_info.gz> |
  | `go-basic.obo` | <https://current.geneontology.org/ontology/go-basic.obo> |

  Wait until the browser has finished; an incomplete file causes a read error. After the first run, the script keeps only small species-filtered copies (`gene2go_taxa_*.tsv`, `gene_info_taxa_*.tsv`), and you can delete the large downloads. Copying a finished `annotation` folder to another computer skips all downloads there.
- **Disk:** about 2 GB free for the annotation download (the cached, species-filtered files are much smaller).
- **Run time** (8 cores): first run 30–60 min, mostly the download; GSEA itself about 15 min for 2 species × 2 databases × 4 metrics; later runs with `REUSE_GSEA = TRUE` a few minutes.
- **Windows:** fgsea runs on one core there (`BiocParallel` multicore isn't available), so expect a longer GSEA step.

**Reproducibility.** Results with the same inputs, annotation files and seed are identical (checked by rerunning from scratch: NES, p-values and leading edges matched exactly). KEGG and GO are updated continuously, so a fresh annotation download can change pathway names and gene memberships slightly; the versions used are in `run_provenance.txt`.

---

## 8. Troubleshooting

| Message or problem | Fix |
|---|---|
| `Can't tell where this script is saved` | Open the script file and click **Source** (rather than pasting code into the console), or set `Sys.setenv(GSEA_DIR = "/path/to/03_GSEA")` once |
| `Input table(s) not found` | Check `PROJECT_DIR` and the paths in `SPECIES$...$files`; the message prints the full path it looked for |
| `Column(s) missing in ...` | Edit `COLUMNS` in `config.R`; the message lists the columns actually in your file |
| `Contrast(s) ... are not in the dose column` | `dose_order` must match the `dose` values in your table exactly (case-sensitive) |
| `duplicated gene x contrast rows` | Each gene should appear once per contrast; check for repeated rows or merged files |
| Few genes mapped (warning) | IDs are probably Ensembl or a different species' symbols; convert to NCBI Gene IDs |
| Download seems stuck at `gene2go.gz` | It is 1.4 GB and only downloads once. To speed it up, stop R, download the file in a browser into `annotation/` (see [Requirements](#7-requirements)) and run again |
| `Download failed: ...` | Download that file in a browser and save it under the name the message shows, then run again |
| Settings changed but results didn't | Delete `results/tables/01_gsea_results_all.csv.gz` or set `REUSE_GSEA <- FALSE` |

---

## 9. Methods summary (for the manuscript)

Gene set enrichment analysis was run separately on each platform's DESeq2 results for every concentration contrast. Genes were ranked by the DESeq2 Wald statistic (log2 fold change divided by its standard error). Gene sets were species-specific: KEGG pathways for lake trout (organism code `snh`) and rainbow trout (`omy`) from the KEGG REST API, excluding global/overview maps and Human Diseases maps, and GO Biological Process terms from NCBI gene2go (taxids 8040 and 8022), propagated to all parent terms through `is_a` and `part_of` relations (go-basic.obo). NCBI LOC identifiers were used directly as NCBI Gene IDs, and gene symbols were matched to Gene IDs with NCBI gene_info (over 99.7% of genes mapped). Preranked GSEA was run with fgsea (fgseaMultilevel; gene sets of 15–500 genes; seed 42). A gene set was considered enriched at Benjamini–Hochberg adjusted p < 0.05 and |NES| ≥ 1.5. Platform agreement was assessed by the Pearson correlation of NES across all gene sets tested on both platforms, by the share of RNA-seq-enriched sets also enriched in BRB-seq in the same direction (overall and for |NES| ≥ 2), and by the Jaccard index of enriched sets. Sensitivity analyses repeated the comparison with three other ranking metrics (signed −log10 p, ashr-shrunken log2FC and unshrunken log2FC), with both platforms restricted to shared genes, and across enrichment cutoffs.

**Software:** R 4.6.1; fgsea 1.38.0; BiocParallel 1.46.0; data.table 1.18.6.1; ggplot2 4.0.4 (full list in `results/run_provenance.txt`). **Annotation** (downloaded 1 December 2026): KEGG REST; NCBI gene2go and gene_info; Gene Ontology go-basic.obo release 2026-07-26.

**Points to state in the manuscript:**

- The lake trout reference is C6 (0.22 µg/L), not a solvent control, so these pathway results describe change relative to the lowest concentration. They differ from Lin et al. 2026, which used the PCMX solvent control and log2FC ranking.
- Preranked GSEA permutes genes rather than samples, so its p-values can be anti-conservative when genes are co-expressed (Goeman & Bühlmann 2007; Wu & Smyth 2012). At contrasts with no DEGs (lake trout 0.58 µg/L, rainbow trout 0.064 µg/L), 22–24% (RNA-seq) and 14–15% (BRB-seq) of GO sets reached raw p < 0.05 (table E), so enrichment at weak contrasts should be interpreted cautiously.
- KEGG renamed and expanded some pathways after Lin et al. 2026 (e.g. Phagosome → Phagocytosis, Lysosome → Lysosome biogenesis).

---

## 10. References

- Subramanian A, et al. (2005) Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. PNAS 102:15545–15550.
- Korotkevich G, et al. Fast gene set enrichment analysis. bioRxiv 060012.
- Zyla J, et al. (2017) Ranking metrics in gene set enrichment analysis: do they matter? BMC Bioinformatics 18:256.
- Reimand J, et al. (2019) Pathway enrichment analysis and visualization of omics data using g:Profiler, GSEA, Cytoscape and EnrichmentMap. Nat Protoc 14:482–517.
- Love MI, Huber W, Anders S (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol 15:550.
- Stephens M (2017) False discovery rates: a new deal. Biostatistics 18:275–294.
- Goeman JJ, Bühlmann P (2007) Analyzing gene expression data in terms of gene sets: methodological issues. Bioinformatics 23:980–987.
- Wu D, Smyth GK (2012) Camera: a competitive gene set test accounting for inter-gene correlation. Nucleic Acids Res 40:e133.
- Lin J, et al. (2026) Molecular toxicity pathways and transcriptomic points of departure of 6PPD-quinone in early-life stage lake trout. Environ Sci Technol. doi:10.1021/acs.est.5c17198.
