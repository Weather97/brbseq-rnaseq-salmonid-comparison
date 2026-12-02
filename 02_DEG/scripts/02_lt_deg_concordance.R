# =============================================================================
# 02_DEG / 02_lt_deg_concordance.R
# Author of the analysis: Francisco da Silva
# (was Lake_Part_2B.R; file names, input and output paths harmonized for the repository)
#
# Run from the 02_DEG folder:   Rscript scripts/02_lt_deg_concordance.R
#
# INPUTS  (from 00_upstream/03_build_count_matrices.R; DATA_DIR defaults to ../data)
#   data/counts/lt_rnaseq_counts.csv, data/counts/lt_brbseq_counts.csv
#   data/samples/lt_samples.csv
#   Only samples with analysed = TRUE in the sample sheet are used.
#
# OUTPUTS
#   results/lt/deg_concordance/
#   DEG calls (FDR; unadjusted p in Nominal/), DEG overlap (Jaccard), threshold
#   sensitivity, platform-specific genes, and
#   2b_platform_RNAseq_all_fitted_genes.csv / 2b_platform_BRBseq_all_fitted_genes.csv
#   (all genes, all concentrations) = the inputs of 03_GSEA
# =============================================================================
# 0. Settings --------------------------------------------------------------
packages <- c("DESeq2","ggplot2","dplyr","tidyr","readr")
for (p in packages) if (!requireNamespace(p,quietly=TRUE)) stop("Install missing package: ",p)
suppressPackageStartupMessages({library(DESeq2);library(ggplot2);library(dplyr);library(tidyr);library(readr)})
set.seed(2026)

# ---- Inputs: standard count matrices and sample sheet (00_upstream) -----------
data_dir <- Sys.getenv("DATA_DIR", "../data")
species  <- "lt"
samples_all  <- read.csv(file.path(data_dir, "samples", paste0(species, "_samples.csv")))
analysed_ids <- samples_all$sample_id[samples_all$analysed]
read_standard <- function(path) {   # count matrix, analysed samples only
  a <- read.csv(path, check.names=FALSE)
  a[, c(1, which(names(a) %in% analysed_ids)), drop=FALSE]
}
count_file <- function(platform) file.path(data_dir, "counts", paste0(species, "_", platform, "_counts.csv"))
out <- "results/lt/deg_concordance"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
reference <- "C6"; reference_label <- "C6 (0.22 µg/L 6PPD-q)"
# Concentration labels only; treatment codes and DESeq2 contrasts are unchanged.
doses <- c("C5","C4","C3","C2")
dose_names <- setNames(paste0("6PPD-q ",c("0.58","1.3","3.4","7.6")," µg/L"),doses)
design_groups <- c(reference,doses)
filter_groups <- c(reference,doses)  # C6 (0.22 µg/L) or any C5-C2 dose can qualify a gene
rna_cpm_min <- 5               # Pooled group CPM >=5 in at least one group (including C6)
brb_count_min <- 2             # Every replicate >=2 counts in at least one group (including C6)
alpha <- 0.05                   # Applied to adjusted or nominal p according to mode
fc_min <- 1.5
min_abs_lfc <- log2(fc_min)     # Symmetric 1.5-fold threshold: absolute log2FC >=0.58496
p_grid <- c(0.01,0.05,0.10)
lfc_grid <- c(0,min_abs_lfc,1)
low_detection_basemean <- 5     # Audit heuristic only; not a gene filter
smaller_effect_ratio <- 0.75
less_precise_ratio <- 1.25
q_safe <- function(z,p) if (!any(is.finite(z))) Inf else unname(quantile(z,p,na.rm=TRUE))
ink <- "#292929"; teal <- "#276BB2"; red <- "#C65B52"; blue <- "#155599"; grey <- "#B5C0BD"
call_cols <- c("Significant on both"="#276BB2","BRB-seq only"="#82B2DA","RNA-seq only"="#155599")
platform_cols <- c("BRB-seq"="#5698CF","RNA-seq"="#155599")
theme_paper <- function() theme_classic(base_size=10,base_family="sans") +
  theme(axis.text=element_text(color=ink),axis.title=element_text(color=ink),
        plot.title=element_text(face="bold",size=11),strip.background=element_blank(),
        strip.text=element_text(face="bold",size=10),legend.position="bottom",panel.spacing=grid::unit(1,"lines"))
theme_set(theme_paper())
save_fig <- function(p,name,w=10,h=6,dir=out) {
  ggsave(file.path(dir,paste0(name,".png")),p,width=w,height=h,dpi=400,bg="white")
}

# 1. Data and experimental groups | C6 (0.22 µg/L) reference -------
read_counts <- function(path,platform) {
  if (!file.exists(path)) stop("Missing input file: ",path,". Set working directory to the input folder.")
  a <- read_standard(path)
  if (!(names(a)[1] %in% c("geneid","gene_id"))) stop("First column must be geneid or gene_id: ",path)
  if (anyNA(a[[1]]) || anyDuplicated(a[[1]])) stop("Missing or duplicated gene IDs: ",path)
  mat <- as.matrix(a[,-1,drop=FALSE]);rownames(mat) <- as.character(a[[1]])
  expected <- if (platform=="BRB") "^BRB_C[2-6]_R[0-9]+$" else "^RNA_C[2-6]_R[0-9]+$"
  if (!all(grepl(expected,colnames(mat)))) stop(platform,": unexpected sample IDs: ",
                                                paste(colnames(mat)[!grepl(expected,colnames(mat))],collapse=", "))
  suppressWarnings(storage.mode(mat) <- "numeric")
  if (anyNA(mat) || any(!is.finite(mat)) || any(mat<0) || any(mat!=round(mat)))
    stop(platform,": raw counts must be finite nonnegative integers")
  storage.mode(mat) <- "integer"
  mat
}
make_meta <- function(mat,platform) {
  s <- colnames(mat)
  if (platform=="BRB") {
    condition <- sub("^BRB_(C[2-6])_R([0-9]+)$","\\1",s)
    replicate <- sub("^BRB_(C[2-6])_R([0-9]+)$","\\2",s)
  } else {
    condition <- sub("^RNA_(C[2-6])_R([0-9]+)$","\\1",s)
    replicate <- sub("^RNA_(C[2-6])_R([0-9]+)$","\\2",s)
  }
  meta <- data.frame(sample=s,condition=factor(condition,levels=design_groups),
                     replicate=replicate,pair_key=paste0(condition,"R",replicate),row.names=s)
  if (anyNA(meta$condition) || any(table(meta$condition)<2) || anyDuplicated(meta$pair_key))
    stop(platform,": missing group, fewer than two replicates, or duplicate pair IDs")
  meta
}
brb <- read_counts(count_file("brbseq"),"BRB")
rna <- read_counts(count_file("rnaseq"),"RNA")
common <- intersect(rownames(brb),rownames(rna))
if (!length(common)) stop("No shared gene IDs between platforms")
mb <- make_meta(brb,"BRB");mr <- make_meta(rna,"RNA")
if (!setequal(mb$pair_key,mr$pair_key)) stop("Matched replicate identities differ across platforms")
if (!identical(as.integer(table(mb$condition)),as.integer(table(mr$condition))))
  stop("Unequal replicate counts per treatment group")
write_csv(bind_rows(transform(mb,platform="BRB-seq"),transform(mr,platform="RNA-seq")),
          file.path(out,"sample_design.csv"))
message("Lake trout groups: ",paste(names(table(mb$condition)),table(mb$condition),sep="=",collapse="; "))
message("Reference: C6 = ",reference_label)
message("Shared gene IDs before filtering: ",length(common))

# 2. Platform-specific gene filters: exactly as in revised Part 2A --------
filter_platform <- function(mat,meta,platform) {
  groups <- filter_groups
  group_pass <- vapply(groups,function(g) {
    z <- mat[,as.character(meta$condition)==g,drop=FALSE]
    if (ncol(z)<1) stop(platform,": missing treatment group ",g)
    if (platform=="RNA-seq") {
      group_library <- sum(z)
      if (group_library<=0) stop("RNA-seq group has zero total counts: ",g)
      (rowSums(z)/group_library*1e6)>=rna_cpm_min
    } else {
      rowSums(z>=brb_count_min)==ncol(z)
    }
  },logical(nrow(mat)))
  keep <- rowSums(group_pass)>0
  if (!any(keep)) stop(platform,": filter removed all genes")
  rule <- if (platform=="RNA-seq") paste0("Pooled CPM >=",rna_cpm_min," in >=1 group (C6 or C5-C2)") else
    paste0("Raw counts >=",brb_count_min," in every replicate of >=1 group (C6 or C5-C2)")
  audit <- tibble(platform=platform,rule=rule,groups=paste(groups,collapse=","),
                  genes_before=nrow(mat),genes_after=sum(keep),pct_genes_retained=100*mean(keep),
                  reads_before=sum(mat),reads_after=sum(mat[keep,,drop=FALSE]),
                  pct_reads_retained=100*sum(mat[keep,,drop=FALSE])/sum(mat))
  group_stats <- tibble(platform=platform,treatment=groups,
                        group_samples=vapply(groups,function(g) sum(as.character(meta$condition)==g),integer(1)),
                        genes_passing_group=colSums(group_pass))
  list(mat=mat[keep,,drop=FALSE],audit=audit,group_stats=group_stats,
       flags=tibble(gene_id=rownames(mat),included=keep,platform=platform))
}
filt_brb <- filter_platform(brb,mb,"BRB-seq")
filt_rna <- filter_platform(rna,mr,"RNA-seq")
write_csv(bind_rows(filt_brb$audit,filt_rna$audit),file.path(out,"gene_filtering_audit.csv"))
write_csv(bind_rows(filt_brb$group_stats,filt_rna$group_stats),file.path(out,"gene_filtering_by_treatment.csv"))
filter_flags <- inner_join(filt_brb$flags %>% select(gene_id,included_brb=included),
                           filt_rna$flags %>% select(gene_id,included_rna=included),by="gene_id") %>%
  mutate(included_both=included_brb & included_rna)
write_csv(filter_flags,file.path(out,"gene_filtering_by_gene.csv"))
universe <- filter_flags$gene_id[filter_flags$included_both]
if (length(universe)<100) stop("Too few genes pass both filtering rules")
write_csv(tibble(gene_id=universe),file.path(out,"shared_testing_universe.csv"))
message("RNA-seq genes: ",nrow(filt_rna$mat)," | BRB-seq genes: ",nrow(filt_brb$mat),
        " | Jointly eligible: ",length(universe))

# 3. DESeq2 separately on each platform-specific filtered universe --------
# Match Part 2A: design ~ condition; poscounts; no independent/Cook filtering.
# BH adjustment is carried out in each platform's own filtered universe BEFORE joining.
fit_one <- function(mat,meta,platform) {
  dds <- DESeqDataSetFromMatrix(countData=mat,colData=meta,design=~condition)
  dds <- DESeq(dds,sfType="poscounts",quiet=TRUE)
  disp <- dispersions(dds)
  cooks <- assays(dds)[["cooks"]]
  max_cook <- if (is.null(cooks)) rep(NA_real_,nrow(dds)) else
    apply(cooks,1,function(z) if (all(is.na(z))) NA_real_ else max(z,na.rm=TRUE))
  ans <- lapply(doses,function(dose) {
    r <- results(dds,contrast=c("condition",dose,reference),independentFiltering=FALSE,cooksCutoff=FALSE)
    tibble(gene_id=rownames(r),dose=dose,platform=platform,
           lfc=as.numeric(r$log2FoldChange),se=as.numeric(r$lfcSE),
           pvalue=as.numeric(r$pvalue),padj=as.numeric(r$padj),baseMean=as.numeric(r$baseMean),
           dispersion=as.numeric(disp),max_cook=as.numeric(max_cook))
  })
  bind_rows(ans)
}
fb <- fit_one(filt_brb$mat,mb,"BRB-seq")
fr <- fit_one(filt_rna$mat,mr,"RNA-seq")
# Keep complete fitted platform tables to distinguish "filtered out" from "not significant".
write_csv(fb,file.path(out,"2b_platform_BRBseq_all_fitted_genes.csv"))
write_csv(fr,file.path(out,"2b_platform_RNAseq_all_fitted_genes.csv"))
x <- inner_join(fb,fr,by=c("gene_id","dose"),suffix=c("_brb","_rna")) %>%
  mutate(dose=factor(dose,levels=doses,labels=dose_names[doses]),
         tested_brb=is.finite(pvalue_brb),tested_rna=is.finite(pvalue_rna))
write_csv(x %>% group_by(dose) %>% summarise(genes=n(),tested_brb=sum(tested_brb),
                                             tested_rna=sum(tested_rna),tested_both=sum(tested_brb & tested_rna),.groups="drop"),
          file.path(out,"testing_universe_by_dose.csv"))

# 4. Same fold-change cutoff; two parallel p-value definitions -------------
make_calls <- function(d,p_cut=alpha,fc_cut=min_abs_lfc,mode="FDR") {
  if (!mode %in% c("FDR","Nominal")) stop("mode must be FDR or Nominal")
  pb <- if (mode=="FDR") d$padj_brb else d$pvalue_brb
  pr <- if (mode=="FDR") d$padj_rna else d$pvalue_rna
  d %>% mutate(sig_brb=is.finite(pb) & pb<=p_cut & is.finite(lfc_brb) & abs(lfc_brb)>=fc_cut,
               sig_rna=is.finite(pr) & pr<=p_cut & is.finite(lfc_rna) & abs(lfc_rna)>=fc_cut,
               up_brb=sig_brb & lfc_brb>0,down_brb=sig_brb & lfc_brb<0,
               up_rna=sig_rna & lfc_rna>0,down_rna=sig_rna & lfc_rna<0,
               call=case_when(sig_brb & sig_rna~"Significant on both",sig_brb~"BRB-seq only",
                              sig_rna~"RNA-seq only",TRUE~"Neither"),
               call=factor(call,levels=c(names(call_cols),"Neither")),
               shared_opposite=sig_brb & sig_rna & lfc_brb*lfc_rna<0)
}
jaccard <- function(a,b) {
  intersection <- sum(a & b);union <- sum(a | b)
  tibble(intersection=intersection,union=union,
         jaccard=if (union==0) NA_real_ else intersection/union,
         n_brb=sum(a),n_rna=sum(b))
}

x_base <- x
# Shared ranges and panel layout for comparable DEG scatterplots (visualization only)
lkt_effect_limits <- range(c(x_base$lfc_rna,x_base$lfc_brb),finite=TRUE)
lkt_effect_limits <- lkt_effect_limits+c(-.04,.04)*diff(lkt_effect_limits)
lkt_scatter_theme <- theme(panel.spacing.x=grid::unit(1.5,"lines"),
                           panel.spacing.y=grid::unit(1.2,"lines"))

# 5. FDR-adjusted figures and tables: RUN ONE SECTION AT A TIME ----
mode <- "FDR"
result_out <- if (mode=="FDR") out else file.path(out,"Nominal")
dir.create(result_out,showWarnings=FALSE,recursive=TRUE)
save_mode_fig <- function(p,name,w=10,h=6) save_fig(p,name,w,h,dir=result_out)
metric_text <- if (mode=="FDR") "FDR-adjusted p" else "Nominal p (unadjusted)"
x <- make_calls(x_base,mode=mode)
write_csv(x,file.path(result_out,"2b_gene_level_DEG_calls.csv"))

# 2b.1 DEG totals and four mutually exclusive categories ----
call_counts <- x %>% count(dose,call,name="genes",.drop=FALSE) %>%
  group_by(dose) %>% mutate(pct_of_universe=100*genes/sum(genes)) %>% ungroup()
write_csv(call_counts,file.path(result_out,"2b1_four_category_counts.csv"))
deg_counts <- x %>% group_by(dose) %>% summarise(
  BRB_up=sum(up_brb),BRB_down=sum(down_brb),RNA_up=sum(up_rna),RNA_down=sum(down_rna),
  both=sum(sig_brb & sig_rna),both_opposite=sum(shared_opposite),
  BRB_only=sum(sig_brb & !sig_rna),RNA_only=sum(!sig_brb & sig_rna),
  neither=sum(!sig_brb & !sig_rna),without_valid_test_on_both=sum(!(tested_brb & tested_rna)),.groups="drop")
write_csv(deg_counts,file.path(result_out,"2b1_DEG_counts_and_opposite_calls.csv"))
plot_deg <- deg_counts %>% select(dose,BRB_up,BRB_down,RNA_up,RNA_down) %>%
  pivot_longer(-dose,names_to="series",values_to="genes") %>%
  mutate(platform=if_else(startsWith(series,"BRB"),"BRB-seq","RNA-seq"),
         direction=if_else(grepl("up$",series),"Upregulated","Downregulated"))
p1 <- ggplot(plot_deg,aes(dose,genes,color=platform,group=platform)) +
  geom_line(linewidth=.7) + geom_point(size=2.2) + facet_wrap(~direction,nrow=1,scales="free_y") +
  scale_color_manual(values=platform_cols) +
  labs(x="6PPD-q concentration",y="Number of DEGs",color=NULL,
       title="DEG discoveries by platform and direction",
       subtitle=paste0(metric_text," <= ",alpha," and |log2FC| >= ",round(min_abs_lfc,3)))
print(p1)
save_mode_fig(p1,"Fig_2b1a_DEG_counts",w=10,h=6)
# 2b.1b Shared and platform-specific calls ----
p1b <- call_counts %>% filter(call!="Neither") %>%
  ggplot(aes(dose,genes,fill=call)) + geom_col(width=.7) +
  scale_fill_manual(values=call_cols,drop=FALSE) +
  labs(x="6PPD-q concentration",y="Genes called DEG by >=1 platform",fill=NULL,
       title="Shared and platform-specific DEG calls",
       subtitle=paste0(metric_text," <= ",alpha," | 1.5-fold threshold"))
print(p1b)
save_mode_fig(p1b,"Fig_2b1b_four_category_discoveries",w=10,h=6)
# 2b.1c BRB-seq DEG heatmap ----
brb_genes <- x %>% filter(up_brb | down_brb) %>%
  transmute(dose,gene_id,direction=if_else(up_brb,"Upregulated","Downregulated"),
            log2FC=lfc_brb,pvalue=pvalue_brb,padj=padj_brb,
            classification=as.character(call)) %>%
  arrange(dose,direction,padj)
write_csv(brb_genes,file.path(result_out,"2b1_BRBseq_DEGs_by_concentration.csv"))
brb_deg_ids <- x %>% filter(sig_brb) %>% pull(gene_id) %>% unique()
if (length(brb_deg_ids)) {
  brb_deg_plot <- x %>% filter(gene_id %in% brb_deg_ids) %>%
    transmute(gene_id,dose,log2FC=lfc_brb,sig_brb,sig_rna)
  gene_order <- brb_deg_plot %>% filter(sig_brb) %>% group_by(gene_id) %>%
    summarise(peak=max(abs(log2FC),na.rm=TRUE),.groups="drop") %>%
    arrange(desc(peak)) %>% pull(gene_id)
  # Cap the nominal heatmap to a readable number of rows; full DEG identities remain in CSV.
  if (length(gene_order)>120) {
    message(mode,": plotting the top 120 BRB-seq DEG genes by peak absolute log2FC (all retained in CSV)")
    gene_order <- head(gene_order,120)
    brb_deg_plot <- brb_deg_plot %>% filter(gene_id %in% gene_order)
  }
  brb_deg_plot <- brb_deg_plot %>%
    mutate(gene_id=factor(gene_id,levels=gene_order),
           dose=factor(as.character(dose),levels=unname(dose_names[doses])))
  p_brb_overlap <- ggplot(brb_deg_plot,aes(dose,gene_id)) +
    geom_tile(fill="#D9D9D9",color="white",linewidth=.25,width=.94,height=.94) +
    geom_tile(data=brb_deg_plot %>% filter(sig_brb),aes(fill=log2FC),
              color="white",linewidth=.25,width=.94,height=.94) +
    geom_point(data=brb_deg_plot %>% filter(sig_brb,sig_rna),
               shape=21,size=1.8,stroke=.4,fill="black",color="black") +
    scale_fill_gradient2(low="#82B2DA",mid="white",high="#155599",midpoint=0) +
    labs(x="6PPD-q concentration",y="BRB-seq DEGs",fill="BRB-seq\nlog2FC",
         title="BRB-seq differentially expressed genes",
         subtitle="Colored tiles = BRB-seq DEG | Black dots = also significant in RNA-seq") +
    theme(axis.text.x=element_text(angle=25,hjust=1),axis.text.y=element_text(size=8))
  print(p_brb_overlap)
  save_mode_fig(p_brb_overlap,"Fig_2b1_BRBseq_DEGs_with_RNAseq_overlap",w=12,h=max(12,min(17,2+length(gene_order)*.13)))
} else {
  p_empty <- ggplot() + annotate("text",x=0,y=0,label="No BRB-seq DEGs under this rule",size=5) + theme_void()
  print(p_empty)
  save_mode_fig(p_empty,"Fig_2b1_BRBseq_DEGs_with_RNAseq_overlap",w=12,h=12)
}

# 2b.2 Jaccard | overall, upregulated, downregulated ----
jac <- x %>% group_by(dose) %>% group_modify(~bind_rows(
  mutate(jaccard(.x$sig_brb,.x$sig_rna),direction="Overall"),
  mutate(jaccard(.x$up_brb,.x$up_rna),direction="Upregulated"),
  mutate(jaccard(.x$down_brb,.x$down_rna),direction="Downregulated"))) %>%
  ungroup() %>% mutate(direction=factor(direction,levels=c("Overall","Upregulated","Downregulated")),
                       label=if_else(is.na(jaccard),"Undefined\n0/0",sprintf("%.2f\n%d/%d",jaccard,intersection,union)))
write_csv(jac %>% select(-label),file.path(result_out,"2b2_direction_specific_jaccard.csv"))
p2 <- ggplot(jac,aes(dose,direction,fill=jaccard)) +
  geom_tile(color="white",linewidth=1,width=.92,height=.85) +
  geom_text(aes(label=label),size=3.2,color=ink,lineheight=.9) +
  scale_fill_gradient(low="#DBEAF8",high=teal,limits=c(0,1),na.value="#E4E4E4") +
  labs(x="6PPD-q concentration",y=NULL,fill="Jaccard",title="Overlap of DEG calls",
       subtitle="Each tile: Jaccard index and intersection/union gene counts")
print(p2)
save_mode_fig(p2,"Fig_2b2_directional_jaccard",w=10,h=6)

# 2b.3 Threshold sensitivity: both modes use same prespecified grid ----
grid <- expand.grid(p_threshold=p_grid,min_abs_lfc=lfc_grid)
sensitivity <- bind_rows(lapply(seq_len(nrow(grid)),function(i) {
  z <- make_calls(x,p_cut=grid$p_threshold[i],fc_cut=grid$min_abs_lfc[i],mode=mode)
  z %>% group_by(dose) %>% group_modify(~{
    a <- jaccard(.x$sig_brb,.x$sig_rna)
    tibble(brb_degs=sum(.x$sig_brb),rna_degs=sum(.x$sig_rna),
           intersection=a$intersection,union=a$union,jaccard=a$jaccard)
  }) %>% ungroup() %>% mutate(p_threshold=grid$p_threshold[i],
                              lfc_threshold=grid$min_abs_lfc[i],p_metric=mode)
}))
write_csv(sensitivity,file.path(result_out,"2b3_threshold_sensitivity.csv"))
p3 <- sensitivity %>% mutate(p_threshold=factor(p_threshold,levels=p_grid),
                             lfc_threshold=factor(lfc_threshold,levels=lfc_grid,
                                                  labels=c("No FC filter","1.5-fold","2-fold")),
                             label=if_else(is.na(jaccard),"NA",sprintf("%.2f",jaccard))) %>%
  ggplot(aes(lfc_threshold,p_threshold,fill=jaccard)) +
  geom_tile(color="white",linewidth=.8) + geom_text(aes(label=label),size=3) +
  facet_wrap(~dose,ncol=2) +
  scale_fill_gradient(low="#DBEAF8",high=teal,limits=c(0,1),na.value="#E4E4E4") +
  labs(x="Minimum absolute fold change",y=paste0(metric_text," cutoff"),fill="Jaccard",
       title="Sensitivity of DEG overlap to decision thresholds",
       subtitle="Prespecified cutoffs; NA = both DEG sets empty")
print(p3)
save_mode_fig(p3,"Fig_2b3_threshold_sensitivity",w=12,h=8)

# 2b.4 Platform-specific DEG audit ----
audit <- x %>% filter(call %in% c("BRB-seq only","RNA-seq only")) %>%
  mutate(called_platform=if_else(call=="BRB-seq only","BRB-seq","RNA-seq"),
         called_lfc=if_else(sig_brb,lfc_brb,lfc_rna),other_lfc=if_else(sig_brb,lfc_rna,lfc_brb),
         called_se=if_else(sig_brb,se_brb,se_rna),other_se=if_else(sig_brb,se_rna,se_brb),
         other_p=if_else(sig_brb,pvalue_rna,pvalue_brb),
         other_padj=if_else(sig_brb,padj_rna,padj_brb),
         other_baseMean=if_else(sig_brb,baseMean_rna,baseMean_brb),
         other_dispersion=if_else(sig_brb,dispersion_rna,dispersion_brb),
         other_max_cook=if_else(sig_brb,max_cook_rna,max_cook_brb),
         high_dispersion=is.finite(other_dispersion) & other_dispersion>if_else(sig_brb,
                                                                                q_safe(fr$dispersion,.95),q_safe(fb$dispersion,.95)),
         high_cooks=is.finite(other_max_cook) & other_max_cook>if_else(sig_brb,
                                                                       q_safe(fr$max_cook,.99),q_safe(fb$max_cook,.99)),
         opposite=is.finite(other_lfc) & called_lfc*other_lfc<0,
         low_detection=is.na(other_baseMean) | other_baseMean<low_detection_basemean,
         smaller_effect=is.finite(other_lfc) & abs(other_lfc)<smaller_effect_ratio*abs(called_lfc),
         less_precise=is.finite(other_se) & is.finite(called_se) & other_se>less_precise_ratio*called_se,
         not_tested=!is.finite(other_p),
         audit_pattern=case_when(not_tested~"No valid test result",
                                 low_detection~"Low expression / detection",opposite~"Opposite effect direction",
                                 smaller_effect~"Other effect smaller / near zero",
                                 less_precise~"Same direction, lower precision",TRUE~"Comparable effect, threshold not met"))
write_csv(audit,file.path(result_out,"2b4_platform_specific_gene_audit.csv"))
audit_counts <- audit %>% count(dose,called_platform,audit_pattern,name="genes") %>%
  group_by(dose,called_platform) %>% mutate(total=sum(genes),percent=100*genes/total) %>% ungroup()
write_csv(audit_counts,file.path(result_out,"2b4_audit_pattern_summary.csv"))
audit_cols <- c("No valid test result"="#A8A8A8","Low expression / detection"="#C7DCF2",
                "Opposite effect direction"="#C65B52","Other effect smaller / near zero"="#95BBE2",
                "Same direction, lower precision"="#276BB2","Comparable effect, threshold not met"="#82B2DA")
if (nrow(audit)) {
  p4 <- ggplot(audit_counts,aes(dose,percent,fill=audit_pattern)) +
    geom_col(width=.7) + facet_wrap(~called_platform,ncol=1) +
    scale_fill_manual(values=audit_cols) +
    labs(x="6PPD-q concentration",y="Share of platform-specific DEGs (%)",fill="Audit pattern",
         title="Why are some DEG calls platform-specific?",
         subtitle="Descriptive groups; not evidence of a causal technical mechanism")
  print(p4)
  save_mode_fig(p4,"Fig_2b4a_platform_specific_audit",w=12,h=8)
} else {
  p_empty <- ggplot() + annotate("text",x=0,y=0,label="No platform-specific DEG calls",size=5) + theme_void()
  print(p_empty)
  save_mode_fig(p_empty,"Fig_2b4a_platform_specific_audit",w=12,h=8)
}
# 2b.4a Audit gene-level quality CSVs ----
audit_quality <- audit %>% group_by(dose,called_platform) %>% summarise(
  genes=n(),other_not_tested=sum(not_tested),low_detection=sum(low_detection),
  other_high_dispersion=sum(high_dispersion),other_high_cooks=sum(high_cooks),
  other_opposite=sum(opposite),.groups="drop")
write_csv(audit_quality,file.path(result_out,"2b4_quality_flags_summary.csv"))
audit_priority <- audit %>% filter(opposite) %>% group_by(dose,called_platform) %>%
  arrange(desc(abs(called_lfc)+abs(other_lfc)),.by_group=TRUE) %>% slice_head(n=20) %>% ungroup()
write_csv(audit_priority,file.path(result_out,"2b4_opposite_direction_genes_for_review.csv"))

# 2b.4 Selected-DEG effect plot: ALL THREE call categories ----
audit_all <- x %>% filter(sig_brb | sig_rna,is.finite(lfc_brb),is.finite(lfc_rna)) %>%
  mutate(call_group=case_when(sig_brb & !sig_rna~"BRB-seq only",
                              !sig_brb & sig_rna~"RNA-seq only",sig_brb & sig_rna~"Significant in both"),
         call_group=factor(call_group,levels=c("BRB-seq only","RNA-seq only","Significant in both")),
         same_direction=lfc_brb*lfc_rna>0) %>% arrange(call_group)
audit_stats_all <- audit_all %>% group_by(dose) %>% summarise(n=n(),
                                                              pearson=if(n()>2 && sd(lfc_rna)>0 && sd(lfc_brb)>0) cor(lfc_rna,lfc_brb) else NA_real_,
                                                              same_direction=100*mean(same_direction),.groups="drop") %>%
  mutate(label=paste0("r = ",ifelse(is.na(pearson),"Not estimable",sprintf("%.2f",pearson)),
                      "\nn = ",n,"\nSame direction = ",sprintf("%.1f",same_direction),"%"))
write_csv(audit_stats_all %>% select(-label),file.path(result_out,"2b4_correlation_direction_statistics.csv"))
if (nrow(audit_all)) {
  shape_vals <- c("BRB-seq only"=16,"RNA-seq only"=17,"Significant in both"=18)
  color_vals <- c("BRB-seq only"="#6FA8DC","RNA-seq only"="#1F5AA6","Significant in both"="#252525")
  
  p4b <- ggplot(audit_all,aes(lfc_rna,lfc_brb)) +
    geom_hline(yintercept=0,color=grey,linewidth=.35) +
    geom_vline(xintercept=0,color=grey,linewidth=.35) +
    geom_abline(slope=1,intercept=0,color=red,linewidth=.55) +
    geom_point(aes(color=call_group,shape=call_group),alpha=.9,size=2.2) +
    geom_text(data=audit_stats_all,aes(x=-Inf,y=Inf,label=label),inherit.aes=FALSE,
              color=ink,hjust=-.1,vjust=1.2,size=3.2) +
    facet_wrap(~dose,nrow=1) +
    scale_color_manual(values=color_vals,name="DEG classification") +
    scale_shape_manual(values=shape_vals,name="DEG classification") +
    coord_equal() +
    labs(x="RNA-seq log2 fold change",y="BRB-seq log2 fold change",
         title="Gene-level DEG agreement between platforms",
         subtitle=paste0(metric_text," <= ",alpha," | Red: identity | r among selected DEGs only"))
  
  print(p4b)
  save_mode_fig(p4b,"Fig_2b4b_platform_specific_effects",w=10,h=7)
} else {
  p_empty <- ggplot() + annotate("text",x=0,y=0,label="No DEGs under this rule",size=5) + theme_void()
  save_mode_fig(p_empty,"Fig_2b4b_platform_specific_effects",9,4)
}
summary_fdr <- deg_counts %>% mutate(mode=mode)


# 6. Nominal (unadjusted p-value) figures and tables: RUN ONE SECTION AT A TIME ----
mode <- "Nominal"
result_out <- if (mode=="FDR") out else file.path(out,"Nominal")
dir.create(result_out,showWarnings=FALSE,recursive=TRUE)
save_mode_fig <- function(p,name,w=10,h=6) save_fig(p,name,w,h,dir=result_out)
metric_text <- if (mode=="FDR") "FDR-adjusted p" else "Nominal p (unadjusted)"
x <- make_calls(x_base,mode=mode)
write_csv(x,file.path(result_out,"2b_gene_level_DEG_calls.csv"))

# 2b.1 DEG totals and four mutually exclusive categories ----
call_counts <- x %>% count(dose,call,name="genes",.drop=FALSE) %>%
  group_by(dose) %>% mutate(pct_of_universe=100*genes/sum(genes)) %>% ungroup()
write_csv(call_counts,file.path(result_out,"2b1_four_category_counts.csv"))
deg_counts <- x %>% group_by(dose) %>% summarise(
  BRB_up=sum(up_brb),BRB_down=sum(down_brb),RNA_up=sum(up_rna),RNA_down=sum(down_rna),
  both=sum(sig_brb & sig_rna),both_opposite=sum(shared_opposite),
  BRB_only=sum(sig_brb & !sig_rna),RNA_only=sum(!sig_brb & sig_rna),
  neither=sum(!sig_brb & !sig_rna),without_valid_test_on_both=sum(!(tested_brb & tested_rna)),.groups="drop")
write_csv(deg_counts,file.path(result_out,"2b1_DEG_counts_and_opposite_calls.csv"))
plot_deg <- deg_counts %>% select(dose,BRB_up,BRB_down,RNA_up,RNA_down) %>%
  pivot_longer(-dose,names_to="series",values_to="genes") %>%
  mutate(platform=if_else(startsWith(series,"BRB"),"BRB-seq","RNA-seq"),
         direction=if_else(grepl("up$",series),"Upregulated","Downregulated"))
p1_nominal <- ggplot(plot_deg,aes(dose,genes,color=platform,group=platform)) +
  geom_line(linewidth=.7) + geom_point(size=2.2) + facet_wrap(~direction,nrow=1,scales="free_y") +
  scale_color_manual(values=platform_cols) +
  labs(x="6PPD-q concentration",y="Number of DEGs",color=NULL,
       title="DEG discoveries by platform and direction",
       subtitle=paste0(metric_text," <= ",alpha," and |log2FC| >= ",round(min_abs_lfc,3)))
print(p1_nominal)
save_mode_fig(p1_nominal,"Fig_2b1a_DEG_counts",w=10,h=6)
# 2b.1b Shared and platform-specific calls ----
p1b_nominal <- call_counts %>% filter(call!="Neither") %>%
  ggplot(aes(dose,genes,fill=call)) + geom_col(width=.7) +
  scale_fill_manual(values=call_cols,drop=FALSE) +
  labs(x="6PPD-q concentration",y="Genes called DEG by >=1 platform",fill=NULL,
       title="Shared and platform-specific DEG calls",
       subtitle=paste0(metric_text," <= ",alpha," | 1.5-fold threshold"))
print(p1b_nominal)
save_mode_fig(p1b_nominal,"Fig_2b1b_four_category_discoveries",w=10,h=6)
# 2b.1c BRB-seq DEG heatmap ----
brb_genes <- x %>% filter(up_brb | down_brb) %>%
  transmute(dose,gene_id,direction=if_else(up_brb,"Upregulated","Downregulated"),
            log2FC=lfc_brb,pvalue=pvalue_brb,padj=padj_brb,
            classification=as.character(call)) %>%
  arrange(dose,direction,padj)
write_csv(brb_genes,file.path(result_out,"2b1_BRBseq_DEGs_by_concentration.csv"))
brb_deg_ids <- x %>% filter(sig_brb) %>% pull(gene_id) %>% unique()
if (length(brb_deg_ids)) {
  brb_deg_plot <- x %>% filter(gene_id %in% brb_deg_ids) %>%
    transmute(gene_id,dose,log2FC=lfc_brb,sig_brb,sig_rna)
  gene_order <- brb_deg_plot %>% filter(sig_brb) %>% group_by(gene_id) %>%
    summarise(peak=max(abs(log2FC),na.rm=TRUE),.groups="drop") %>%
    arrange(desc(peak)) %>% pull(gene_id)
  # Cap the nominal heatmap to a readable number of rows; full DEG identities remain in CSV.
  if (length(gene_order)>120) {
    message(mode,": plotting the top 120 BRB-seq DEG genes by peak absolute log2FC (all retained in CSV)")
    gene_order <- head(gene_order,120)
    brb_deg_plot <- brb_deg_plot %>% filter(gene_id %in% gene_order)
  }
  brb_deg_plot <- brb_deg_plot %>%
    mutate(gene_id=factor(gene_id,levels=gene_order),
           dose=factor(as.character(dose),levels=unname(dose_names[doses])))
  p_brb_overlap_nominal <- ggplot(brb_deg_plot,aes(dose,gene_id)) +
    geom_tile(fill="#D9D9D9",color="white",linewidth=.25,width=.94,height=.94) +
    geom_tile(data=brb_deg_plot %>% filter(sig_brb),aes(fill=log2FC),
              color="white",linewidth=.25,width=.94,height=.94) +
    geom_point(data=brb_deg_plot %>% filter(sig_brb,sig_rna),
               shape=21,size=1.8,stroke=.4,fill="black",color="black") +
    scale_fill_gradient2(low="#82B2DA",mid="white",high="#155599",midpoint=0) +
    labs(x="6PPD-q concentration",y="BRB-seq DEGs",fill="BRB-seq\nlog2FC",
         title="BRB-seq differentially expressed genes",
         subtitle="Colored tiles = BRB-seq DEG | Black dots = also significant in RNA-seq") +
    theme(axis.text.x=element_text(angle=25,hjust=1),axis.text.y=element_text(size=8))
  print(p_brb_overlap_nominal)
  save_mode_fig(p_brb_overlap_nominal,"Fig_2b1_BRBseq_DEGs_with_RNAseq_overlap",w=12,h=max(12,min(17,2+length(gene_order)*.13)))
} else {
  p_empty_nominal <- ggplot() + annotate("text",x=0,y=0,label="No BRB-seq DEGs under this rule",size=5) + theme_void()
  print(p_empty_nominal)
  save_mode_fig(p_empty_nominal,"Fig_2b1_BRBseq_DEGs_with_RNAseq_overlap",w=12,h=12)
}

# 2b.2 Jaccard | overall, upregulated, downregulated ----
jac <- x %>% group_by(dose) %>% group_modify(~bind_rows(
  mutate(jaccard(.x$sig_brb,.x$sig_rna),direction="Overall"),
  mutate(jaccard(.x$up_brb,.x$up_rna),direction="Upregulated"),
  mutate(jaccard(.x$down_brb,.x$down_rna),direction="Downregulated"))) %>%
  ungroup() %>% mutate(direction=factor(direction,levels=c("Overall","Upregulated","Downregulated")),
                       label=if_else(is.na(jaccard),"Undefined\n0/0",sprintf("%.2f\n%d/%d",jaccard,intersection,union)))
write_csv(jac %>% select(-label),file.path(result_out,"2b2_direction_specific_jaccard.csv"))
p2_nominal <- ggplot(jac,aes(dose,direction,fill=jaccard)) +
  geom_tile(color="white",linewidth=1,width=.92,height=.85) +
  geom_text(aes(label=label),size=3.2,color=ink,lineheight=.9) +
  scale_fill_gradient(low="#DBEAF8",high=teal,limits=c(0,1),na.value="#E4E4E4") +
  labs(x="6PPD-q concentration",y=NULL,fill="Jaccard",title="Overlap of DEG calls",
       subtitle="Each tile: Jaccard index and intersection/union gene counts")
print(p2_nominal)
save_mode_fig(p2_nominal,"Fig_2b2_directional_jaccard",w=10,h=6)

# 2b.3 Threshold sensitivity: both modes use same prespecified grid ----
grid <- expand.grid(p_threshold=p_grid,min_abs_lfc=lfc_grid)
sensitivity <- bind_rows(lapply(seq_len(nrow(grid)),function(i) {
  z <- make_calls(x,p_cut=grid$p_threshold[i],fc_cut=grid$min_abs_lfc[i],mode=mode)
  z %>% group_by(dose) %>% group_modify(~{
    a <- jaccard(.x$sig_brb,.x$sig_rna)
    tibble(brb_degs=sum(.x$sig_brb),rna_degs=sum(.x$sig_rna),
           intersection=a$intersection,union=a$union,jaccard=a$jaccard)
  }) %>% ungroup() %>% mutate(p_threshold=grid$p_threshold[i],
                              lfc_threshold=grid$min_abs_lfc[i],p_metric=mode)
}))
write_csv(sensitivity,file.path(result_out,"2b3_threshold_sensitivity.csv"))
p3_nominal <- sensitivity %>% mutate(p_threshold=factor(p_threshold,levels=p_grid),
                                     lfc_threshold=factor(lfc_threshold,levels=lfc_grid,
                                                          labels=c("No FC filter","1.5-fold","2-fold")),
                                     label=if_else(is.na(jaccard),"NA",sprintf("%.2f",jaccard))) %>%
  ggplot(aes(lfc_threshold,p_threshold,fill=jaccard)) +
  geom_tile(color="white",linewidth=.8) + geom_text(aes(label=label),size=3) +
  facet_wrap(~dose,ncol=2) +
  scale_fill_gradient(low="#DBEAF8",high=teal,limits=c(0,1),na.value="#E4E4E4") +
  labs(x="Minimum absolute fold change",y=paste0(metric_text," cutoff"),fill="Jaccard",
       title="Sensitivity of DEG overlap to decision thresholds",
       subtitle="Prespecified cutoffs; NA = both DEG sets empty")
print(p3_nominal)
save_mode_fig(p3_nominal,"Fig_2b3_threshold_sensitivity",w=12,h=8)

# 2b.4 Platform-specific DEG audit ----
audit <- x %>% filter(call %in% c("BRB-seq only","RNA-seq only")) %>%
  mutate(called_platform=if_else(call=="BRB-seq only","BRB-seq","RNA-seq"),
         called_lfc=if_else(sig_brb,lfc_brb,lfc_rna),other_lfc=if_else(sig_brb,lfc_rna,lfc_brb),
         called_se=if_else(sig_brb,se_brb,se_rna),other_se=if_else(sig_brb,se_rna,se_brb),
         other_p=if_else(sig_brb,pvalue_rna,pvalue_brb),
         other_padj=if_else(sig_brb,padj_rna,padj_brb),
         other_baseMean=if_else(sig_brb,baseMean_rna,baseMean_brb),
         other_dispersion=if_else(sig_brb,dispersion_rna,dispersion_brb),
         other_max_cook=if_else(sig_brb,max_cook_rna,max_cook_brb),
         high_dispersion=is.finite(other_dispersion) & other_dispersion>if_else(sig_brb,
                                                                                q_safe(fr$dispersion,.95),q_safe(fb$dispersion,.95)),
         high_cooks=is.finite(other_max_cook) & other_max_cook>if_else(sig_brb,
                                                                       q_safe(fr$max_cook,.99),q_safe(fb$max_cook,.99)),
         opposite=is.finite(other_lfc) & called_lfc*other_lfc<0,
         low_detection=is.na(other_baseMean) | other_baseMean<low_detection_basemean,
         smaller_effect=is.finite(other_lfc) & abs(other_lfc)<smaller_effect_ratio*abs(called_lfc),
         less_precise=is.finite(other_se) & is.finite(called_se) & other_se>less_precise_ratio*called_se,
         not_tested=!is.finite(other_p),
         audit_pattern=case_when(not_tested~"No valid test result",
                                 low_detection~"Low expression / detection",opposite~"Opposite effect direction",
                                 smaller_effect~"Other effect smaller / near zero",
                                 less_precise~"Same direction, lower precision",TRUE~"Comparable effect, threshold not met"))
write_csv(audit,file.path(result_out,"2b4_platform_specific_gene_audit.csv"))
audit_counts <- audit %>% count(dose,called_platform,audit_pattern,name="genes") %>%
  group_by(dose,called_platform) %>% mutate(total=sum(genes),percent=100*genes/total) %>% ungroup()
write_csv(audit_counts,file.path(result_out,"2b4_audit_pattern_summary.csv"))
audit_cols <- c("No valid test result"="#A8A8A8","Low expression / detection"="#C7DCF2",
                "Opposite effect direction"="#C65B52","Other effect smaller / near zero"="#95BBE2",
                "Same direction, lower precision"="#276BB2","Comparable effect, threshold not met"="#82B2DA")
if (nrow(audit)) {
  p4_nominal <- ggplot(audit_counts,aes(dose,percent,fill=audit_pattern)) +
    geom_col(width=.7) + facet_wrap(~called_platform,ncol=1) +
    scale_fill_manual(values=audit_cols) +
    labs(x="6PPD-q concentration",y="Share of platform-specific DEGs (%)",fill="Audit pattern",
         title="Why are some DEG calls platform-specific?",
         subtitle="Descriptive groups; not evidence of a causal technical mechanism")
  print(p4_nominal)
  save_mode_fig(p4_nominal,"Fig_2b4a_platform_specific_audit",w=12,h=8)
} else {
  p_empty_nominal <- ggplot() + annotate("text",x=0,y=0,label="No platform-specific DEG calls",size=5) + theme_void()
  print(p_empty_nominal)
  save_mode_fig(p_empty_nominal,"Fig_2b4a_platform_specific_audit",w=12,h=8)
}
# 2b.4a Audit gene-level quality CSVs ----
audit_quality <- audit %>% group_by(dose,called_platform) %>% summarise(
  genes=n(),other_not_tested=sum(not_tested),low_detection=sum(low_detection),
  other_high_dispersion=sum(high_dispersion),other_high_cooks=sum(high_cooks),
  other_opposite=sum(opposite),.groups="drop")
write_csv(audit_quality,file.path(result_out,"2b4_quality_flags_summary.csv"))
audit_priority <- audit %>% filter(opposite) %>% group_by(dose,called_platform) %>%
  arrange(desc(abs(called_lfc)+abs(other_lfc)),.by_group=TRUE) %>% slice_head(n=20) %>% ungroup()
write_csv(audit_priority,file.path(result_out,"2b4_opposite_direction_genes_for_review.csv"))

# 2b.4 Selected-DEG effect plot: ALL THREE call categories ----
audit_all <- x %>% filter(sig_brb | sig_rna,is.finite(lfc_brb),is.finite(lfc_rna)) %>%
  mutate(call_group=case_when(sig_brb & !sig_rna~"BRB-seq only",
                              !sig_brb & sig_rna~"RNA-seq only",sig_brb & sig_rna~"Significant in both"),
         call_group=factor(call_group,levels=c("BRB-seq only","RNA-seq only","Significant in both")),
         same_direction=lfc_brb*lfc_rna>0) %>% arrange(call_group)
audit_stats_all <- audit_all %>% group_by(dose) %>% summarise(n=n(),
                                                              pearson=if(n()>2 && sd(lfc_rna)>0 && sd(lfc_brb)>0) cor(lfc_rna,lfc_brb) else NA_real_,
                                                              same_direction=100*mean(same_direction),.groups="drop") %>%
  mutate(label=paste0("r = ",ifelse(is.na(pearson),"Not estimable",sprintf("%.2f",pearson)),
                      "\nn = ",n,"\nSame direction = ",sprintf("%.1f",same_direction),"%"))
write_csv(audit_stats_all %>% select(-label),file.path(result_out,"2b4_correlation_direction_statistics.csv"))
if (nrow(audit_all)) {
  shape_vals <- c("BRB-seq only"=16,"RNA-seq only"=17,"Significant in both"=18)
  color_vals <- c("BRB-seq only"="#5698CF","RNA-seq only"="#155599","Significant in both"="#252525")
  p4b_nominal <- ggplot(audit_all,aes(lfc_rna,lfc_brb)) +
    geom_hline(yintercept=0,color=grey,linewidth=.35) +
    geom_vline(xintercept=0,color=grey,linewidth=.35) +
    geom_abline(slope=1,intercept=0,color=red,linewidth=.55) +
    geom_point(aes(color=call_group,shape=call_group),alpha=.9,size=2.2) +
    geom_text(data=audit_stats_all,aes(x=-Inf,y=Inf,label=label),inherit.aes=FALSE,
              color=ink,hjust=-.1,vjust=1.2,size=3.2) +
    facet_wrap(~dose,ncol=2) + scale_color_manual(values=color_vals,name="DEG classification") +
    scale_shape_manual(values=shape_vals,name="DEG classification") +
    coord_equal(xlim=lkt_effect_limits,ylim=lkt_effect_limits) +
    labs(x="RNA-seq log2 fold change",y="BRB-seq log2 fold change",
         title="Gene-level DEG agreement between platforms",
         subtitle=paste0(metric_text," <= ",alpha," | Red: identity | r among selected DEGs only")) +
    lkt_scatter_theme
  print(p4b_nominal)
  save_mode_fig(p4b_nominal,"Fig_2b4b_platform_specific_effects",w=12,h=8)
} else {
  p_empty_nominal <- ggplot() + annotate("text",x=0,y=0,label="No DEGs under this rule",size=5) + theme_void()
  print(p_empty_nominal)
  save_mode_fig(p_empty_nominal,"Fig_2b4b_platform_specific_effects",w=12,h=8)
}
summary_nominal <- deg_counts %>% mutate(mode=mode)

write_csv(bind_rows(summary_fdr,summary_nominal),file.path(out,"2b_FDR_vs_nominal_DEG_counts.csv"))


# Additional audit: independently eligible genes NOT in the joint comparison.
# These are excluded from Jaccard; they must not be mislabeled as non-significant.
outside_brb <- fb %>% filter(!gene_id %in% universe)
outside_rna <- fr %>% filter(!gene_id %in% universe)
outside <- bind_rows(outside_brb,outside_rna) %>%
  mutate(sig_nominal=is.finite(pvalue) & pvalue<=alpha & is.finite(lfc) & abs(lfc)>=min_abs_lfc,
         sig_fdr=is.finite(padj) & padj<=alpha & is.finite(lfc) & abs(lfc)>=min_abs_lfc)
write_csv(outside,file.path(out,"2b_genes_eligible_only_in_one_platform.csv"))
write_csv(outside %>% group_by(platform,dose) %>% summarise(
  excluded_from_joint=n(),nominal_degs=sum(sig_nominal),fdr_degs=sum(sig_fdr),.groups="drop"),
  file.path(out,"2b_platform_only_eligibility_summary.csv"))

writeLines(c(
  "Lake trout 6PPD-q | Part 2B DEG-call concordance",
  paste0("New output root: ",out,"; previous analyses are not overwritten."),
  "Reference group: C6 (0.22 µg/L 6PPD-q).",
  "Contrasts are C5 vs C6, C4 vs C6, C3 vs C6 and C2 vs C6. Displayed concentrations: C5=0.58, C4=1.3, C3=3.4, C2=7.6 µg/L 6PPD-q.",
  "Four biological replicates per group, with sample pair IDs matched between platforms.",
  "RNA-seq filter: pooled group CPM >=5 in at least one of C6,C5,C4,C3,C2.",
  "Pooled CPM = 1e6 * sum(gene counts in group) / sum(all gene counts in group).",
  "BRB-seq filter: >=2 raw counts in EVERY replicate of at least one of C6,C5,C4,C3,C2.",
  "C6 is included in both DESeq2 models and can qualify gene inclusion.",
  "Separate DESeq2 fits: design ~ condition, size factors poscounts, C6 reference.",
  "Independent filtering and automatic Cook masking disabled for results, matching Part 2A.",
  "Each platform's BH-adjusted p-values calculated on its own platform-filtered universe BEFORE joining.",
  "Cross-platform comparisons use genes passing BOTH filters; eligible-only-in-one-platform genes are exported separately.",
  "Primary DEG criterion: (nominal or BH-adjusted p <=0.05) AND |unshrunk log2FC| >= log2(1.5).",
  "Symmetric 1.5-fold: >=1.5x up or <=0.667x down relative to C6, NOT literally 50% down.",
  "p-values test log2FC=0; the effect-size cutoff is a post hoc classification, not an lfcThreshold test.",
  "FDR figures and CSVs in root; corresponding unadjusted-p figures and CSVs in Nominal subfolder.",
  "Threshold grid: p=0.01/0.05/0.10; absolute log2FC=0/log2(1.5)/1.",
  "Jaccard = intersection / union; 0/0 reports NA, not 1.",
  "Pearson in selected-DEG scatterplot applies only to the selected union, not whole-transcriptome concordance.",
  "Gene-audit classes and quality flags are descriptive, not a causal technical diagnosis.",
  "Count matrices need to be raw gene counts; confirm true molecular and technical comparability separately.",
  "Run sections sequentially in RStudio to display each plot via print(p1), print(p2), etc."
),file.path(out,"2b_analysis_notes.txt"))
message("Part 2B complete. Results saved in: ",normalizePath(out))
