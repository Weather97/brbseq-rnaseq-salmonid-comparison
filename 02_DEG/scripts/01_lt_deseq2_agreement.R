# =============================================================================
# 02_DEG / 01_lt_deseq2_agreement.R
# Author of the analysis: Francisco da Silva
# (was Lake_Trout_Part_2A.R; file names, input and output paths harmonized for the repository)
#
# Run from the 02_DEG folder:   Rscript scripts/01_lt_deseq2_agreement.R
#
# INPUTS  (from 00_upstream/03_build_count_matrices.R; DATA_DIR defaults to ../data)
#   data/counts/lt_rnaseq_counts.csv, data/counts/lt_brbseq_counts.csv
#   data/samples/lt_samples.csv
#   Only samples with analysed = TRUE in the sample sheet are used.
#
# OUTPUTS
#   results/lt/deseq2_agreement/
#   sample design, expression-filter audit, DESeq2 results per platform,
#   gene-level log2FC agreement between platforms (tables and figures)
# =============================================================================
# 0. Packages and settings --------------------------------------------------
packages <- c("DESeq2", "ggplot2", "dplyr", "tidyr", "readr")
for (p in packages) if (!requireNamespace(p, quietly=TRUE)) stop("Install missing package: ", p)
suppressPackageStartupMessages({library(DESeq2); library(ggplot2); library(dplyr); library(tidyr); library(readr)})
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
out <- "results/lt/deseq2_agreement"
dir.create(out, showWarnings=FALSE, recursive=TRUE)
reference <- "C6"; reference_label <- "C6 (0.22 µg/L 6PPD-q)"
# Concentration labels only; treatment codes and DESeq2 contrasts are unchanged.
doses <- c("C5","C4","C3","C2")
dose_names <- setNames(paste0("6PPD-q ",c("0.58","1.3","3.4","7.6")," µg/L"),doses)
# Gene eligibility checks C6 (0.22 µg/L) and C5-C2; C6 remains the model reference.
filter_groups <- c(reference,doses)
rna_cpm_min <- 5     # Pooled group CPM >=5 in at least one group (including C6)
brb_count_min <- 2   # Counts >=2 in EVERY replicate of at least one group (including C6)
fc_min <- 1.5; lfc_min <- log2(fc_min) # symmetric 1.5-fold change: +/-0.58496 log2FC
p_cut <- 0.05; fdr_cut <- 0.05
# Set tolerances BEFORE interpreting quantitative agreement; edit for your biology.
acceptable_intercept <- 0.20  # log2FC, illustrative (not validated)
acceptable_slope <- c(0.80,1.20) # illustrative (not validated)
acceptable_difference <- 0.50 # absolute inter-platform log2FC difference; illustrative
max_plot_points <- 4500       # display only; statistics use all eligible genes
n_boot <- 100                # descriptive gene-bootstrap intervals, NOT biological CIs
make_shrink_sensitivity <- requireNamespace("ashr", quietly=TRUE)
ink <- "#252525"; red <- "#C65B52"; teal <- "#276BB2"; grey <- "#B9B9B9"
theme_paper <- function() theme_classic(base_size=10, base_family="sans") +
  theme(axis.text=element_text(color=ink), axis.title=element_text(color=ink),
        strip.background=element_blank(), strip.text=element_text(face="bold", size=10),
        plot.title=element_text(face="bold", size=11), legend.position="bottom",
        panel.spacing=grid::unit(1.1,"lines"))
theme_set(theme_paper())
save_fig <- function(p, name, w=10, h=7) {
  ggsave(file.path(out,paste0(name,".png")),p,width=w,height=h,dpi=400,bg="white")
}

# 1. Input and design | C6 (0.22 µg/L) reference, four doses ------
read_counts <- function(path,platform) {
  if (!file.exists(path)) stop("Missing input file: ",path)
  a <- read_standard(path)
  if (!(names(a)[1] %in% c("geneid","gene_id"))) stop("First column must be geneid or gene_id: ",path)
  if (anyNA(a[[1]]) || anyDuplicated(a[[1]])) stop("Missing/duplicated gene IDs: ",path)
  mat <- as.matrix(a[,-1,drop=FALSE]); rownames(mat) <- as.character(a[[1]])
  expected <- if (platform=="BRB") "^BRB_C[2-6]_R[0-9]+$" else "^RNA_C[2-6]_R[0-9]+$"
  if (!all(grepl(expected,colnames(mat)))) stop(platform,": unexpected sample IDs: ",
                                                paste(colnames(mat)[!grepl(expected,colnames(mat))],collapse=", "))
  suppressWarnings(storage.mode(mat) <- "numeric")
  if (anyNA(mat) || any(!is.finite(mat)) || any(mat<0) || any(mat!=round(mat)))
    stop(platform,": counts must be finite, nonnegative raw integers")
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
  meta <- data.frame(sample=s,condition=factor(condition,levels=c(reference,doses)),
                     replicate=replicate,pair_key=paste0(condition,"R",replicate),row.names=s)
  if (anyNA(meta$condition) || any(table(meta$condition)<2) || anyDuplicated(meta$pair_key))
    stop(platform,": missing group, fewer than 2 replicates, or duplicate pair IDs")
  meta
}
brb <- read_counts(count_file("brbseq"),"BRB")
rna <- read_counts(count_file("rnaseq"),"RNA")
common <- intersect(rownames(brb),rownames(rna))
if (!length(common)) stop("No shared gene IDs between platforms")
mb <- make_meta(brb,"BRB"); mr <- make_meta(rna,"RNA")
if (!setequal(mb$pair_key,mr$pair_key)) stop("BRB/RNA sample replicate identities do not match")
if (!identical(as.integer(table(mb$condition)),as.integer(table(mr$condition))))
  stop("Unequal sample counts per treatment group")
write_csv(bind_rows(transform(mb,platform="BRB-seq"),transform(mr,platform="RNA-seq")),
          file.path(out,"sample_design.csv"))
message("Lake trout groups: ",paste(names(table(mb$condition)),table(mb$condition),sep="=",collapse="; "))
message("C6 reference: ",reference_label)
message("Shared gene IDs before filtering: ",length(common))

# 2. DESeq2 | platform-specific gene filters, unshrunk effects and both p-values
filter_platform <- function(mat,meta,platform) {
  mat <- mat[,rownames(meta),drop=FALSE]
  groups <- filter_groups
  group_pass <- vapply(groups,function(g) {
    z <- mat[,as.character(meta$condition)==g,drop=FALSE]
    if (ncol(z)<1) stop(platform,": missing treatment group ",g)
    if (platform=="RNA") {
      group_library <- sum(z)
      if (group_library<=0) stop("RNA-seq group has zero total counts: ",g)
      (rowSums(z)/group_library*1e6)>=rna_cpm_min
    } else {
      rowSums(z>=brb_count_min)==ncol(z)
    }
  },logical(nrow(mat)))
  keep <- rowSums(group_pass)>0
  if (!any(keep)) stop(platform,": filtering removed all genes")
  rule <- if (platform=="RNA") paste0("Pooled CPM >=",rna_cpm_min," in >=1 group (C6 or C5-C2)") else
    paste0("Raw counts >=",brb_count_min," in every replicate of >=1 group (C6 or C5-C2)")
  audit <- tibble(platform=platform,rule=rule,groups=paste(groups,collapse=","),
                  genes_before=nrow(mat),genes_after=sum(keep),pct_genes_retained=100*mean(keep),
                  reads_before=sum(mat),reads_after=sum(mat[keep,,drop=FALSE]),
                  pct_reads_retained=100*sum(mat[keep,,drop=FALSE])/sum(mat))
  flags <- tibble(gene_id=rownames(mat),included=keep,platform=platform)
  group_stats <- tibble(platform=platform,treatment=groups,
                        group_samples=vapply(groups,function(g) sum(as.character(meta$condition)==g),integer(1)),
                        genes_passing_group=colSums(group_pass))
  list(mat=mat[keep,,drop=FALSE],audit=audit,flags=flags,group_stats=group_stats)
}
fit_platform <- function(mat,meta,platform) {
  filt <- filter_platform(mat,meta,platform)
  dds <- DESeqDataSetFromMatrix(countData=filt$mat,colData=meta,design=~condition)
  dds <- DESeq(dds,sfType="poscounts",quiet=TRUE)
  ans <- lapply(doses,function(dose) {
    r <- results(dds,contrast=c("condition",dose,reference),independentFiltering=FALSE,cooksCutoff=FALSE)
    data.frame(gene_id=rownames(r),dose=dose,platform=platform,
               lfc=r$log2FoldChange,se=r$lfcSE,baseMean=r$baseMean,
               pvalue=r$pvalue,padj=r$padj)
  })
  list(dds=dds,estimates=bind_rows(ans),audit=filt$audit,flags=filt$flags,group_stats=filt$group_stats)
}
fb <- fit_platform(brb,mb,"BRB"); fr <- fit_platform(rna,mr,"RNA")
write_csv(bind_rows(fb$audit,fr$audit),file.path(out,"gene_filtering_audit.csv"))
write_csv(bind_rows(fb$group_stats,fr$group_stats),file.path(out,"gene_filtering_by_treatment.csv"))
filter_flags <- inner_join(fb$flags %>% select(gene_id,included_brb=included),
                           fr$flags %>% select(gene_id,included_rna=included),by="gene_id") %>%
  mutate(included_both=included_brb & included_rna)
write_csv(filter_flags,file.path(out,"gene_filtering_by_gene.csv"))
message("Genes retained in both platforms: ",sum(filter_flags$included_both))
x <- inner_join(fb$estimates,fr$estimates,by=c("gene_id","dose"),suffix=c("_brb","_rna")) %>%
  filter(is.finite(lfc_brb),is.finite(lfc_rna),is.finite(se_brb),is.finite(se_rna),
         se_brb>0,se_rna>0) %>%
  mutate(dose=factor(dose,levels=doses,labels=dose_names[doses]),
         difference=lfc_brb-lfc_rna, mean_effect=(lfc_brb+lfc_rna)/2,
         abs_difference=abs(difference),
         log_expression=log10(sqrt((baseMean_brb+1)*(baseMean_rna+1))),
         combined_se=sqrt(se_brb^2+se_rna^2),
         max_effect=pmax(abs(lfc_brb),abs(lfc_rna)),
         effect_stratum=cut(max_effect,c(-Inf,.25,lfc_min,1,Inf),
                            labels=c("Negligible (<0.25)","Small (0.25–0.585)",
                                     "Moderate (0.585–1)","Large (≥1)"),right=FALSE),
         fc15_brb=abs(lfc_brb)>=lfc_min,fc15_rna=abs(lfc_rna)>=lfc_min,
         nominal_brb=!is.na(pvalue_brb) & pvalue_brb<=p_cut,
         nominal_rna=!is.na(pvalue_rna) & pvalue_rna<=p_cut,
         fdr_brb=!is.na(padj_brb) & padj_brb<=fdr_cut,
         fdr_rna=!is.na(padj_rna) & padj_rna<=fdr_cut,
         deg_nominal_brb=nominal_brb & fc15_brb,deg_nominal_rna=nominal_rna & fc15_rna,
         deg_fdr_brb=fdr_brb & fc15_brb,deg_fdr_rna=fdr_rna & fc15_rna,
         expression_stratum=as.character(ntile(log_expression,3)),
         expression_stratum=factor(expression_stratum,levels=c("1","2","3"),
                                   labels=c("Low","Middle","High")),
         direction=ifelse(lfc_brb*lfc_rna>0,"Same","Opposite"))
if (!nrow(x)) stop("No shared genes have finite treatment estimates and standard errors")
write_csv(x,file.path(out,"all_shared_gene_effects.csv"))
write_csv(x %>% count(dose,expression_stratum,name="genes"),file.path(out,"concordance_universe.csv"))
threshold_summary <- bind_rows(
  x %>% group_by(dose) %>% summarise(platform="BRB-seq",genes=n(),
                                     nominal_p=sum(nominal_brb),fdr_p=sum(fdr_brb),fc15=sum(fc15_brb),
                                     deg_nominal=sum(deg_nominal_brb),deg_fdr=sum(deg_fdr_brb),.groups="drop"),
  x %>% group_by(dose) %>% summarise(platform="RNA-seq",genes=n(),
                                     nominal_p=sum(nominal_rna),fdr_p=sum(fdr_rna),fc15=sum(fc15_rna),
                                     deg_nominal=sum(deg_nominal_rna),deg_fdr=sum(deg_fdr_rna),.groups="drop"))
write_csv(threshold_summary,file.path(out,"2a_fc15_nominal_fdr_summary.csv"))
# Pearson/cosine/Deming still use all eligible genes, without selecting on FC or p-value.

# 2a.1 Pearson and 2a.2 signed cosine | full universe + diagnostics ----------
cosine <- function(a,b) if (sum(a*a)*sum(b*b)==0) NA_real_ else sum(a*b)/sqrt(sum(a*a)*sum(b*b))
summary_one <- function(d) tibble(genes=nrow(d),pearson=if(nrow(d)>2) cor(d$lfc_rna,d$lfc_brb) else NA_real_,
                                  cosine=cosine(d$lfc_rna,d$lfc_brb),
                                  median_abs_difference=median(d$abs_difference),
                                  pct_within_band=100*mean(d$abs_difference<=acceptable_difference))
summary_all <- x %>% group_by(dose) %>% group_modify(~summary_one(.x)) %>% ungroup()
summary_expr <- x %>% group_by(dose,expression_stratum) %>% group_modify(~summary_one(.x)) %>% ungroup()
cosine_trim <- x %>% group_by(dose) %>% filter(max_effect<=quantile(max_effect,.99)) %>%
  group_modify(~summary_one(.x)) %>% ungroup()
write_csv(summary_all,file.path(out,"2a1_2a2_global_statistics.csv"))
write_csv(summary_expr,file.path(out,"2a1_2a2_expression_strata.csv"))
write_csv(cosine_trim,file.path(out,"2a2_without_top_1pct_effects.csv"))
plot_subset <- x %>% group_by(dose) %>% group_modify(~.x[sample.int(nrow(.x),min(nrow(.x),max_plot_points)),]) %>% ungroup()
# Shared ranges and panel layout for comparable scatterplots (no data excluded)
lkt_effect_limits <- range(c(x$lfc_rna,x$lfc_brb),finite=TRUE)
lkt_effect_limits <- lkt_effect_limits+c(-.04,.04)*diff(lkt_effect_limits)
lkt_scatter_theme <- theme(panel.spacing.x=grid::unit(1.5,"lines"),
                           panel.spacing.y=grid::unit(1.2,"lines"))
p1 <- ggplot(plot_subset,aes(lfc_rna,lfc_brb)) +
  geom_point(color=teal,size=.65,alpha=.23) + geom_abline(slope=1,intercept=0,color=red,linewidth=.6) +
  geom_smooth(method="gam",formula=y~s(x,bs="cs"),se=FALSE,color=ink,linewidth=.65) +
  geom_text(data=summary_all,aes(x=-Inf,y=Inf,label=paste0("r = ",sprintf("%.2f",pearson))),
            inherit.aes=FALSE,hjust=-.15,vjust=1.2,size=3.5,color=ink) +
  facet_wrap(~dose,ncol=2,scales="fixed") + coord_equal(xlim=lkt_effect_limits,ylim=lkt_effect_limits) +
  labs(x="RNA-seq log2 fold change",y="BRB-seq log2 fold change",
       title="Lake trout 6PPD-q | gene-level treatment effects",subtitle="Reference: C6 (0.22 µg/L) | Red: identity | Black: GAM | Points sampled, statistics use all genes") +
  lkt_scatter_theme
print(p1)
save_fig(p1,"Fig_2a1_pearson_scatter",w=12,h=8)
p2 <- summary_all %>% select(dose,pearson,cosine) %>% pivot_longer(-dose,names_to="metric",values_to="score") %>%
  ggplot(aes(dose,score,color=metric,group=metric)) + geom_line(linewidth=.8) + geom_point(size=2.3) +
  scale_color_manual(values=c(pearson=ink,cosine=teal),labels=c("Signed cosine","Pearson r")) +
  coord_cartesian(ylim=c(-1,1)) + labs(x="6PPD-q group",y="Concordance",color=NULL,title="Lake trout 6PPD-q | response-pattern similarity")
print(p2)
save_fig(p2,"Fig_2a2_pearson_cosine",w=10,h=6)

# 2a.1 | Gene-level concordance among highly expressed genes --------------
exp_cut <- quantile(x$log_expression,.75,na.rm=TRUE)

x_high <- x %>%
  filter(log_expression >= exp_cut)

high_stats <- x_high %>%
  group_by(dose) %>%
  summarise(n=n(),pearson=cor(lfc_rna,lfc_brb),.groups="drop") %>%
  mutate(lab=paste0("r = ",sprintf("%.2f",pearson),
                    "\nn = ",format(n,big.mark=",")))

p1_high <- ggplot(x_high,aes(lfc_rna,lfc_brb)) +
  geom_point(color=teal,alpha=.18,size=.8) +
  geom_abline(slope=1,intercept=0,color=red,linewidth=.8) +
  geom_smooth(method="lm",se=FALSE,color="black",linewidth=.9) +
  geom_text(data=high_stats,aes(x=-Inf,y=Inf,label=lab),
            inherit.aes=FALSE,hjust=-.1,vjust=1.2,size=3.6) +
  facet_wrap(~dose,ncol=2) +
  coord_equal(xlim=lkt_effect_limits,ylim=lkt_effect_limits) +
  labs(x="RNA-seq log2 fold change",
       y="BRB-seq log2 fold change",
       title="Lake trout 6PPD-q | highly expressed genes",
       subtitle="Top 25% expression | C6 (0.22 µg/L) reference | Red: identity | Black: linear regression") +
  theme_paper() + lkt_scatter_theme

print(p1_high)
save_fig(p1_high,"Fig_2a1_high_expression_regression",w=12,h=8)



# 2a.2 | Signed cosine similarity among highly expressed genes ------------
cosine_high <- x_high %>% group_by(dose) %>%
  group_modify(~summary_one(.x)) %>% ungroup()
write_csv(cosine_high,file.path(out,"2a2_high_expression_cosine.csv"))

cosine_compare <- bind_rows(
  summary_all %>% transmute(dose,group="All eligible genes",cosine),
  cosine_high %>% transmute(dose,group="Top 25% expression",cosine)) %>%
  mutate(group=factor(group,levels=c("All eligible genes","Top 25% expression")))

p2_high <- ggplot(cosine_compare,aes(dose,cosine,color=group,group=group)) +
  geom_line(linewidth=.8) + geom_point(size=2.3) +
  scale_color_manual(values=c("All eligible genes"=ink,"Top 25% expression"=teal)) +
  coord_cartesian(ylim=c(-1,1)) +
  labs(x="6PPD-q treatment group",y="Signed cosine similarity",color=NULL,
       title="Lake trout 6PPD-q | response-pattern similarity",
       subtitle="All eligible genes versus the top 25% most highly expressed genes")
print(p2_high)
save_fig(p2_high,"Fig_2a2_high_expression_cosine",w=10,h=6)


# 2a.3 Generalized Deming | heteroscedastic errors in both platforms --------
# x=RNA-seq; y=BRB-seq. Minimize sum of squared orthogonal residuals with
# gene-specific sx and sy; do not assume equal platform uncertainties.
deming_fit <- function(d) {
  xx <- d$lfc_rna; yy <- d$lfc_brb; sx2 <- pmax(d$se_rna^2,1e-10); sy2 <- pmax(d$se_brb^2,1e-10)
  f <- function(z) sum((yy-z[1]-z[2]*xx)^2/(sy2+z[2]^2*sx2))
  init <- unname(coef(lm(yy~xx)))
  if (any(!is.finite(init))) init <- c(0,1)
  fit <- optim(init,f,method="BFGS",control=list(maxit=1500,reltol=1e-9))
  c(intercept=fit$par[1],slope=fit$par[2],converged=as.numeric(fit$convergence==0))
}
deming <- x %>%
  group_by(dose) %>%
  group_modify(~tibble::as_tibble_row(as.list(deming_fit(.x)))) %>%
  ungroup()
# Resampling genes gives descriptive fit stability, NOT population/biological inference.
boot_deming <- function(d) {
  replicate(n_boot,{j <- sample.int(nrow(d),nrow(d),replace=TRUE); deming_fit(d[j,])[1:2]})
}
ci <- lapply(split(x,x$dose),function(d) {
  b <- boot_deming(d)
  tibble(dose=as.character(d$dose[1]),intercept_lo=quantile(b[1,],.025,na.rm=TRUE),
         intercept_hi=quantile(b[1,],.975,na.rm=TRUE),
         slope_lo=quantile(b[2,],.025,na.rm=TRUE),slope_hi=quantile(b[2,],.975,na.rm=TRUE))
}) %>% bind_rows()
deming <- left_join(deming,ci,by="dose") %>%
  mutate(dose=factor(dose,levels=dose_names[doses]),
         within_provisional_limits=intercept_lo>=-acceptable_intercept &
           intercept_hi<=acceptable_intercept & slope_lo>=acceptable_slope[1] &
           slope_hi<=acceptable_slope[2])
write_csv(deming,file.path(out,"2a3_deming_descriptive_bootstrap.csv"))
p3 <- p1 + geom_abline(data=deming,aes(intercept=intercept,slope=slope),inherit.aes=FALSE,
                       color="#1F67AE",linewidth=.8) +
  labs(title="Quantitative effect agreement",subtitle="Red: identity  |  Blue: heteroscedastic Deming  |  Black: GAM smooth")
print(p3)
save_fig(p3,"Fig_2a3_deming_regression",w=12,h=8)
p3b <- ggplot(deming,aes(dose,slope)) + geom_hline(yintercept=1,color=red,linetype="dashed") +
  annotate("rect",xmin=-Inf,xmax=Inf,ymin=acceptable_slope[1],ymax=acceptable_slope[2],
           fill=teal,alpha=.07) + geom_pointrange(aes(ymin=slope_lo,ymax=slope_hi),color=ink) +
  labs(x="6PPD-q group",y="Deming slope (BRB-seq / RNA-seq)",
       title="Proportional effect bias",subtitle="Intervals are descriptive gene-bootstrap intervals")
print(p3b)
save_fig(p3b,"Fig_2a3_deming_slopes",w=10,h=6)

# 2a.3 | Deming regression among highly expressed genes -------------------
deming_high <- x_high %>% group_by(dose) %>%
  group_modify(~tibble::as_tibble_row(as.list(deming_fit(.x)))) %>% ungroup()

ci_high <- lapply(split(x_high,x_high$dose),function(d) {
  b <- replicate(n_boot,{j <- sample.int(nrow(d),nrow(d),replace=TRUE); deming_fit(d[j,])[1:2]})
  tibble(dose=as.character(d$dose[1]),
         intercept_lo=quantile(b[1,],.025,na.rm=TRUE),
         intercept_hi=quantile(b[1,],.975,na.rm=TRUE),
         slope_lo=quantile(b[2,],.025,na.rm=TRUE),
         slope_hi=quantile(b[2,],.975,na.rm=TRUE))
}) %>% bind_rows()

deming_high <- left_join(deming_high,ci_high,by="dose") %>%
  mutate(dose=factor(dose,levels=levels(x_high$dose)))
write_csv(deming_high,file.path(out,"2a3_deming_top25_descriptive_bootstrap.csv"))

p3_high <- p1_high +
  geom_abline(data=deming_high,aes(intercept=intercept,slope=slope),
              inherit.aes=FALSE,color="#1F67AE",linewidth=.8) +
  labs(title="Quantitative effect agreement | highly expressed genes",
       subtitle="Top 25% by expression | Red: identity | Blue: Deming | Black: linear regression")
print(p3_high)
save_fig(p3_high,"Fig_2a3_high_expression_deming",w=12,h=8)

p3b_high <- ggplot(deming_high,aes(dose,slope)) +
  geom_hline(yintercept=1,color=red,linetype="dashed") +
  annotate("rect",xmin=-Inf,xmax=Inf,ymin=acceptable_slope[1],ymax=acceptable_slope[2],
           fill=teal,alpha=.07) +
  geom_pointrange(aes(ymin=slope_lo,ymax=slope_hi),color=ink) +
  labs(x="6PPD-q group",y="Deming slope (BRB-seq / RNA-seq)",
       title="Proportional effect bias | highly expressed genes",
       subtitle="Top 25% by expression | Descriptive gene-bootstrap intervals")
print(p3b_high)
save_fig(p3b_high,"Fig_2a3_high_expression_deming_slopes",w=10,h=6)



# 2a.4 Bland–Altman | mean effect, signed differences and limits ------------
ba_stats <- x %>% group_by(dose) %>% summarise(
  genes=n(),bias=mean(difference),sd_difference=sd(difference),
  loa_low=bias-1.96*sd_difference,loa_high=bias+1.96*sd_difference,
  q025=quantile(difference,.025),q975=quantile(difference,.975),
  pct_within_band=100*mean(abs_difference<=acceptable_difference),
  mean_abs_difference=mean(abs_difference),
  proportional_bias=unname(coef(lm(difference~mean_effect))[2]),.groups="drop")
write_csv(ba_stats,file.path(out,"2a4_bland_altman_statistics.csv"))
p4 <- ggplot(plot_subset,aes(mean_effect,difference)) +
  annotate("rect",xmin=-Inf,xmax=Inf,ymin=-acceptable_difference,ymax=acceptable_difference,
           fill=teal,alpha=.06) + geom_point(aes(color=log_expression),alpha=.32,size=.65) +
  geom_hline(yintercept=0,color=grey,linewidth=.5) +
  geom_hline(data=ba_stats,aes(yintercept=bias),color=red,linewidth=.65) +
  geom_hline(data=ba_stats,aes(yintercept=loa_low),color=red,linetype="dashed",linewidth=.5) +
  geom_hline(data=ba_stats,aes(yintercept=loa_high),color=red,linetype="dashed",linewidth=.5) +
  geom_smooth(method="lm",se=FALSE,color=ink,linewidth=.6) + facet_wrap(~dose,ncol=2) +
  scale_color_gradient(low="#DBEAF8",high=teal) +
  labs(x="Mean log2 fold change across platforms",y="BRB-seq − RNA-seq (log2FC)",
       color="Log10 expression",title="Bland–Altman agreement",
       subtitle="Red: bias and classical 95% limits  |  Grey band: provisional acceptable difference")
print(p4)
save_fig(p4,"Fig_2a4_bland_altman",w=12,h=8)
direction_bias <- x %>% mutate(response=case_when(mean_effect>=.25~"Positive",mean_effect<=-.25~"Negative",TRUE~"Near zero")) %>%
  group_by(dose,response) %>% summarise(genes=n(),mean_bias=mean(difference),
                                        median_abs_difference=median(abs_difference),.groups="drop")
write_csv(direction_bias,file.path(out,"2a4_direction_specific_bias.csv"))

# 2a.5 Directional agreement | prespecified effect magnitude groups ---------
direction_stats <- x %>% group_by(dose,effect_stratum) %>%
  summarise(genes=n(),same_direction=sum(direction=="Same"),opposite=sum(direction=="Opposite"),
            pct_agree=100*mean(direction=="Same"),.groups="drop")
write_csv(direction_stats,file.path(out,"2a5_directional_agreement.csv"))
p5 <- ggplot(direction_stats,aes(effect_stratum,pct_agree,fill=dose)) +
  geom_col(position=position_dodge(width=.78),width=.7) +
  scale_fill_manual(values=c("#C7DCF2","#95BBE2","#639FD5","#276BB2","#155599")) +
  coord_cartesian(ylim=c(0,100)) +
  labs(x="Maximum absolute log2FC across platforms",y="Same-direction genes (%)",
       fill="6PPD-q group",title="Directional agreement by effect magnitude",
       subtitle="Group denominators are saved in 2a5_directional_agreement.csv") +
  theme(axis.text.x=element_text(angle=20,hjust=1))
print(p5)
save_fig(p5,"Fig_2a5_directional_agreement",w=10,h=6)

# 2a.6 Technical disagreement | expression, precision, optional annotation -
tech_long <- x %>% select(gene_id,dose,difference,abs_difference,log_expression,combined_se) %>%
  pivot_longer(c(log_expression,combined_se),names_to="feature",values_to="value")
p6 <- ggplot(tech_long,aes(value,abs_difference)) + geom_point(color=teal,alpha=.12,size=.45,
                                                               data=function(d) d %>% group_by(dose,feature) %>% group_modify(~.x[sample.int(nrow(.x),min(nrow(.x),2500)),])) +
  geom_smooth(method="gam",formula=y~s(x,bs="cs"),se=FALSE,color=red,linewidth=.8) +
  facet_grid(dose~feature,scales="free_x") + coord_cartesian(ylim=c(0,quantile(x$abs_difference,.98))) +
  labs(x="Gene characteristic (log expression or combined log2FC SE)",
       y="|BRB-seq − RNA-seq| (log2FC)",title="Technical correlates of disagreement")
print(p6)
save_fig(p6,"Fig_2a6_expression_precision",w=12,h=12)
# Optional gene_annotation.csv: gene_id + any of length, GC, mappability,
# isoforms, three_prime_quality. Gene attributes must be supplied externally.
anno_path <- "gene_annotation.csv"
if (file.exists(anno_path)) {
  annotation <- read_csv(anno_path,show_col_types=FALSE)
  stopifnot("gene_id" %in% names(annotation),!anyDuplicated(annotation$gene_id))
  features <- intersect(c("length","GC","mappability","isoforms","three_prime_quality"),names(annotation))
  if (length(features)) {
    ta <- left_join(x,annotation %>% select(gene_id,all_of(features)),by="gene_id")
    long <- ta %>% select(dose,abs_difference,all_of(features)) %>%
      pivot_longer(all_of(features),names_to="feature",values_to="value") %>%
      filter(is.finite(value))
    if (nrow(long)) {
      p6b <- ggplot(long,aes(value,abs_difference)) + geom_point(color=teal,alpha=.1,size=.4,
                                                                 data=function(d) d %>% group_by(dose,feature) %>% group_modify(~.x[sample.int(nrow(.x),min(nrow(.x),2000)),])) +
        geom_smooth(method="gam",formula=y~s(x,bs="cs"),se=FALSE,color=red) +
        facet_grid(dose~feature,scales="free_x") +
        coord_cartesian(ylim=c(0,quantile(x$abs_difference,.98))) +
        labs(x="Gene annotation feature",y="Absolute log2FC difference",
             title="Exploratory gene-feature diagnostics")
      save_fig(p6b,"Fig_2a6_optional_gene_features",w=max(12,3*length(features)),h=12)
    }
  }
}
tech_models <- x %>% group_by(dose) %>% group_modify(~{
  a <- lm(abs_difference~log_expression+combined_se,data=.x)
  b <- lm(difference~log_expression+combined_se,data=.x)
  bind_rows(data.frame(response="absolute",term=names(coef(a)),estimate=unname(coef(a))),
            data.frame(response="signed",term=names(coef(b)),estimate=unname(coef(b))))
}) %>% ungroup()
write_csv(tech_models,file.path(out,"2a6_technical_diagnostic_models.csv"))

# Influential discordant genes | ranked for manual inspection ---------------
flags <- x %>% group_by(dose) %>% mutate(standardized_disagreement=abs(difference)/combined_se,
                                         deming_residual=lfc_brb-deming$slope[match(dose,deming$dose)]*lfc_rna-
                                           deming$intercept[match(dose,deming$dose)]) %>%
  arrange(desc(abs(deming_residual)),.by_group=TRUE) %>% slice_head(n=30) %>% ungroup()
write_csv(flags,file.path(out,"discordant_genes_top30_per_dose.csv"))

# Optional shrinkage sensitivity | never substituted for the formal fits ---
if (make_shrink_sensitivity) {
  shrink_one <- function(obj,platform) bind_rows(lapply(doses,function(dose) {
    a <- lfcShrink(obj$dds,contrast=c("condition",dose,reference),type="ashr",quiet=TRUE)
    tibble(gene_id=rownames(a),dose=dose,platform=platform,lfc=as.numeric(a$log2FoldChange))
  }))
  sb <- shrink_one(fb,"BRB"); sr <- shrink_one(fr,"RNA")
  shr <- inner_join(sb,sr,by=c("gene_id","dose"),suffix=c("_brb","_rna")) %>%
    filter(is.finite(lfc_brb),is.finite(lfc_rna)) %>%
    group_by(dose) %>% summarise(genes=n(),pearson=cor(lfc_brb,lfc_rna),
                                 cosine=cosine(lfc_brb,lfc_rna),.groups="drop")
  write_csv(shr,file.path(out,"shrunken_effect_sensitivity.csv"))
}

# 2a.6 | Technical drivers of disagreement -------------------------------
tech_long <- x %>%
  select(dose,abs_difference,difference,log_expression,combined_se) %>%
  pivot_longer(c(log_expression,combined_se),names_to="feature",values_to="value") %>%
  mutate(feature=recode(feature,
                        log_expression="Average gene expression",
                        combined_se="Combined log2FC standard error")) %>%
  filter(is.finite(value),is.finite(abs_difference))

p6b <- ggplot(tech_long,aes(value,abs_difference)) +
  geom_point(color=teal,alpha=.12,size=.5) +
  geom_smooth(method="gam",formula=y~s(x,bs="cs"),se=FALSE,color=red,linewidth=.8) +
  facet_grid(dose~feature,scales="free_x") +
  coord_cartesian(ylim=c(0,quantile(x$abs_difference,.98,na.rm=TRUE))) +
  labs(x=NULL,y="Absolute difference in log2FC",
       title="Technical drivers of gene-level disagreement",
       subtitle="Association of disagreement with gene expression and effect-size uncertainty") +
  theme_paper() +
  theme(strip.text=element_text(face="bold",size=10),
        panel.spacing=unit(1,"lines"))
print(p6b)
save_fig(p6b,"Fig_2a6b_technical_drivers",w=12,h=12)

# FILTER / DECISION NOTES --------------------------------------------------
writeLines(c(
  "RNA-seq: a gene qualifies at >=5 pooled CPM in at least ONE group (C6,C5,C4,C3,C2).",
  "CPM for a group = 1e6 * sum(gene raw counts in that group) / sum(all gene counts in that group).",
  "RNA-seq: no 'every replicate' criterion was added; Alper specified that only for BRB-seq.",
  "BRB-seq: a gene qualifies with >=2 raw counts in EVERY replicate of at least ONE group (C6,C5,C4,C3,C2).",
  "C6 (0.22 µg/L 6PPD-q) is the REFERENCE; included in gene eligibility and used in DESeq2 contrasts.",
  "Both raw p-values and BH-adjusted p-values retained in gene-level and DEG summary output.",
  "1.5-fold threshold: |log2FC| >= log2(1.5). This means >=1.5x or <=1/1.5x (~0.667x).",
  "If a literal 50 percent decrease were intended, its threshold would instead be log2FC <= -1.",
  "Pearson, cosine, Deming and Bland-Altman use all jointly eligible genes, not only DEGs.",
  "Displayed dose labels: C5=0.58, C4=1.3, C3=3.4, C2=7.6 µg/L 6PPD-q.",
  "Retention percentages are empirical and based on the lake trout input matrices."
),file.path(out,"Alper_filter_decision_notes.txt"))

writeLines(c(
  "Lake trout 6PPD-q | BRB-seq versus conventional RNA-seq | Part 2A",
  "Reference group: C6 (0.22 µg/L 6PPD-q).",
  paste("Treatment contrasts:",paste(paste0(doses," vs C6"),collapse=", ")),
  "Displayed dose labels: C5=0.58, C4=1.3, C3=3.4, C2=7.6 µg/L 6PPD-q.",
  "Input files: ../data/counts/lt_brbseq_counts.csv and lt_rnaseq_counts.csv (analysed samples, C2-C6).",
  "Gene filtering: RNA-seq >=5 pooled CPM in >=1 of C6-C2; BRB-seq >=2 raw counts in every replicate of >=1 of C6-C2.",
  "Per-platform DESeq2 models use design=~condition; contrasts C5/C4/C3/C2 vs C6, each with four replicates.",
  "Both raw p-values and BH-adjusted p-values are exported; nominal/FDR cutoffs 0.05.",
  "Significant calls combine the selected p-value cutoff with |log2FC|>=log2(1.5).",
  "Pearson/cosine/Deming/Bland-Altman use shared eligible genes, not only significant DEGs.",
  "Top 25% expression is defined from the upper quartile of combined platform baseMean abundance.",
  "PNG figures only. You may run script sections one by one after finishing setup."
),file.path(out,"LT_part2a_analysis_readme.txt"))

message("Lake trout Part 2A complete: ",normalizePath(out))
