# =============================================================================
# 02_DEG / 03_rbt_deseq2_agreement.R
# Author of the analysis: Francisco da Silva
# (was RBT_Part_2A.R; file names, input and output paths harmonized for the repository)
#
# Run from the 02_DEG folder:   Rscript scripts/03_rbt_deseq2_agreement.R
#
# INPUTS  (from 00_upstream/03_build_count_matrices.R; DATA_DIR defaults to ../data)
#   data/counts/rbt_rnaseq_counts.csv, data/counts/rbt_brbseq_counts.csv
#   data/samples/rbt_samples.csv
#   Only samples with analysed = TRUE in the sample sheet are used.
#
# OUTPUTS
#   results/rbt/deseq2_agreement/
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
species  <- "rbt"
samples_all  <- read.csv(file.path(data_dir, "samples", paste0(species, "_samples.csv")))
analysed_ids <- samples_all$sample_id[samples_all$analysed]
read_standard <- function(path) {   # count matrix, analysed samples only
  a <- read.csv(path, check.names=FALSE)
  a[, c(1, which(names(a) %in% analysed_ids)), drop=FALSE]
}
count_file <- function(platform) file.path(data_dir, "counts", paste0(species, "_", platform, "_counts.csv"))
out <- "results/rbt/deseq2_agreement"
dir.create(out, showWarnings=FALSE, recursive=TRUE)
doses <- c("1ug", "3ug", "9ug", "27ug", "81ug")
dose_names <- setNames(paste0("B[a]P ", c(0.064,0.22,1,5.5,17), " µg/L"), doses)
# Filtering includes reference S and exposed groups; S remains the DESeq2 reference.
filter_groups <- c("S", doses)
rna_cpm_min <- 5     # Pooled group CPM >=5 in at least one reference or exposed group
brb_count_min <- 2   # Counts >=2 in EVERY replicate of at least one reference or exposed group
fc_min <- 1.5; lfc_min <- log2(fc_min) # symmetric 1.5-fold change: +/-0.58496 log2FC
p_cut <- 0.05; fdr_cut <- 0.05
# Set tolerances BEFORE interpreting quantitative agreement; edit for your biology.
acceptable_intercept <- 0.20  # log2FC, illustrative (not validated)
acceptable_slope <- c(0.80,1.20) # illustrative (not validated)
acceptable_difference <- 0.50 # absolute inter-platform log2FC difference; illustrative
max_plot_points <- 4500       # display only; statistics use all eligible genes
n_boot <- 100                # descriptive gene-bootstrap intervals, NOT biological CIs
make_shrink_sensitivity <- requireNamespace("ashr", quietly=TRUE)
ink <- "#252525"; red <- "#C65B52"; rbt_col <- "#B92D2D"; grey <- "#B9B9B9"
theme_paper <- function() theme_classic(base_size=10, base_family="sans") +
  theme(axis.text=element_text(color=ink), axis.title=element_text(color=ink),
        strip.background=element_blank(), strip.text=element_text(face="bold", size=10),
        plot.title=element_text(face="bold", size=11), legend.position="bottom",
        panel.spacing=grid::unit(1.1,"lines"))
theme_set(theme_paper())
save_fig <- function(p, name, w=10, h=7) {
  ggsave(file.path(out,paste0(name,".png")),p,width=w,height=h,dpi=400,bg="white")
}

# 1. Input and design | shared S control, five shared doses -------------------
read_counts <- function(path, prefix) {
  x <- read_standard(path)
  stopifnot(names(x)[1]=="gene_id", !anyNA(x$gene_id), !anyDuplicated(x$gene_id))
  z <- as.matrix(x[,-1]); rownames(z) <- x$gene_id
  stopifnot(all(grepl(paste0("^",prefix,"_"),colnames(z))), all(is.finite(z)),
            all(z>=0), all(z==round(z)))
  storage.mode(z) <- "integer"
  z
}
brb <- read_counts(count_file("brbseq"),"BRB")
rna <- read_counts(count_file("rnaseq"),"RNA")
common <- intersect(rownames(brb),rownames(rna))
stopifnot(length(common)>0)
# Fit/filter each complete platform matrix first; compare intersecting filtered genes later.
meta_brb <- subset(samples_all, platform=="brbseq" & analysed)   # sample sheet (BRB-seq)
meta_brb$sample_label <- meta_brb$sample_id; meta_brb$condition <- meta_brb$group
stopifnot(setequal(meta_brb$sample_label,colnames(brb)), !anyDuplicated(meta_brb$sample_label))
get_meta <- function(x, platform) {
  sample <- colnames(x)
  condition <- sub("^[^_]+_([^_]+)_[^_]+$","\\1",sample)
  keep <- condition %in% c("S",doses)
  d <- data.frame(sample=sample[keep], condition=condition[keep], row.names=sample[keep])
  d$condition <- factor(d$condition,levels=c("S",doses))
  if (any(table(d$condition)==0)) stop(platform,": missing control or dose group")
  d
}
mb <- get_meta(brb,"BRB"); mr <- get_meta(rna,"RNA")
stopifnot(all(as.character(mb$condition)==meta_brb$condition[match(rownames(mb),meta_brb$sample_label)]))
write_csv(bind_rows(transform(mb,platform="BRB"),transform(mr,platform="RNA")),file.path(out,"sample_design.csv"))

# 2. DESeq2 | platform-specific gene filters, unshrunk effects and both p-values
filter_platform <- function(mat,meta,platform) {
  mat <- mat[,rownames(meta),drop=FALSE]
  groups <- filter_groups
  group_pass <- vapply(groups,function(g) {
    z <- mat[,as.character(meta$condition)==g,drop=FALSE]
    if (ncol(z)<1) stop(platform,": missing qualifying group ",g)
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
  rule <- if (platform=="RNA") paste0("Pooled CPM >=",rna_cpm_min," in >=1 reference or exposed group") else
    paste0("Raw counts >=",brb_count_min," in every replicate of >=1 reference or exposed group")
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
    r <- results(dds,contrast=c("condition",dose,"S"),independentFiltering=FALSE,cooksCutoff=FALSE)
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
p1 <- ggplot(plot_subset,aes(lfc_rna,lfc_brb)) +
  geom_point(color=rbt_col,size=.65,alpha=.23) + geom_abline(slope=1,intercept=0,color=red,linewidth=.6) +
  geom_smooth(method="gam",formula=y~s(x,bs="cs"),se=FALSE,color=ink,linewidth=.65) +
  geom_text(data=summary_all,aes(x=-Inf,y=Inf,label=paste0("r = ",sprintf("%.2f",pearson))),
            inherit.aes=FALSE,hjust=-.15,vjust=1.2,size=3.5,color=ink) +
  facet_wrap(~dose,scales="fixed") + coord_equal() +
  labs(x="RNA-seq log2 fold change",y="BRB-seq log2 fold change",
       title="Gene-level treatment effects",subtitle="Red: identity line  |  Black: GAM smooth  |  Display points sampled, statistics use all genes")
# Publication version: consistent axes/dimensions and raspberry-red RBT points.
# Retain p1 unchanged as the starting plot for the later Deming figure.
rbt_common_limits <- range(c(x$lfc_rna,x$lfc_brb),finite=TRUE)
rbt_common_limits <- rbt_common_limits+c(-.04,.04)*diff(rbt_common_limits)
rbt_plot_theme <- theme(panel.spacing.x=grid::unit(1.5,"lines"),
                        panel.spacing.y=grid::unit(1.2,"lines"),
                        strip.text=element_text(face="bold",size=11))
p1_standard <- p1
p1_standard$layers[[1]] <- geom_point(color=rbt_col,size=.7,alpha=.35)
p1_standard <- p1_standard + facet_wrap(~dose,ncol=3,scales="fixed") +
  coord_equal(xlim=rbt_common_limits,ylim=rbt_common_limits) +
  labs(title="Gene-level treatment effects | all eligible genes",
       subtitle="Red: identity line | Black: GAM smooth") + rbt_plot_theme
print(p1_standard)
save_fig(p1_standard,"Fig_2a1_pearson_scatter",w=12,h=8)

p2 <- summary_all %>% select(dose,pearson,cosine) %>% pivot_longer(-dose,names_to="metric",values_to="score") %>%
  ggplot(aes(dose,score,color=metric,group=metric)) + geom_line(linewidth=.8) + geom_point(size=2.3) +
  scale_color_manual(values=c(pearson=ink,cosine=rbt_col),labels=c("Signed cosine","Pearson r")) +
  coord_cartesian(ylim=c(-1,1)) + labs(x="Treatment",y="Concordance",color=NULL,title="Response-pattern similarity")
print(p2)
save_fig(p2,"Fig_2a2_pearson_cosine",7,4.5)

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
  geom_point(color=rbt_col,alpha=.18,size=.8) +
  geom_abline(slope=1,intercept=0,color=red,linewidth=.8) +
  geom_smooth(method="lm",se=FALSE,color="black",linewidth=.9) +
  geom_text(data=high_stats,aes(x=-Inf,y=Inf,label=lab),
            inherit.aes=FALSE,hjust=-.1,vjust=1.2,size=3.6) +
  facet_wrap(~dose,ncol=3) +
  coord_equal() +
  labs(x="RNA-seq log2 fold change",
       y="BRB-seq log2 fold change",
       title="Gene-level treatment effects | highly expressed genes",
       subtitle="Top 25% by average expression | Red: identity | Black: linear regression") +
  theme_paper()

# Publication version: same axis scales, layout and color as all-gene figure.
# Retain p1_high unchanged for the later high-expression Deming figure.
p1_high_standard <- p1_high
p1_high_standard$layers[[1]] <- geom_point(color=rbt_col,size=.7,alpha=.35)
p1_high_standard <- p1_high_standard + facet_wrap(~dose,ncol=3,scales="fixed") +
  coord_equal(xlim=rbt_common_limits,ylim=rbt_common_limits) +
  labs(title="Gene-level treatment effects | highly expressed genes",
       subtitle="Top 25% expression | Red: identity line | Black: linear regression") +
  rbt_plot_theme
print(p1_high_standard)
save_fig(p1_high_standard,"Fig_2a1_high_expression_regression",w=12,h=8)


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
  scale_color_manual(values=c("All eligible genes"=ink,"Top 25% expression"=rbt_col)) +
  coord_cartesian(ylim=c(-1,1)) +
  labs(x="B[a]P concentration",y="Signed cosine similarity",color=NULL,
       title="Transcriptional response-pattern similarity",
       subtitle="All eligible genes versus the top 25% most highly expressed genes")
print(p2_high)
save_fig(p2_high,"Fig_2a2_high_expression_cosine",8,5)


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
                       color="#6C2140",linewidth=.8) +
  labs(title="Quantitative effect agreement",subtitle="Red: identity  |  Burgundy: heteroscedastic Deming  |  Black: GAM smooth")
print(p3)
save_fig(p3,"Fig_2a3_deming_regression")
p3b <- ggplot(deming,aes(dose,slope)) + geom_hline(yintercept=1,color=red,linetype="dashed") +
  annotate("rect",xmin=-Inf,xmax=Inf,ymin=acceptable_slope[1],ymax=acceptable_slope[2],
           fill=rbt_col,alpha=.07) + geom_pointrange(aes(ymin=slope_lo,ymax=slope_hi),color=ink) +
  labs(x="Treatment",y="Deming slope (BRB-seq / RNA-seq)",
       title="Proportional effect bias",subtitle="Intervals are descriptive gene-bootstrap intervals")
print(p3b)
save_fig(p3b,"Fig_2a3_deming_slopes",7,4.5)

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
              inherit.aes=FALSE,color="#6C2140",linewidth=.8) +
  labs(title="Quantitative effect agreement | highly expressed genes",
       subtitle="Top 25% by expression | Red: identity | Burgundy: Deming | Black: linear regression")
print(p3_high)
save_fig(p3_high,"Fig_2a3_high_expression_deming",12,8)

p3b_high <- ggplot(deming_high,aes(dose,slope)) +
  geom_hline(yintercept=1,color=red,linetype="dashed") +
  annotate("rect",xmin=-Inf,xmax=Inf,ymin=acceptable_slope[1],ymax=acceptable_slope[2],
           fill=rbt_col,alpha=.07) +
  geom_pointrange(aes(ymin=slope_lo,ymax=slope_hi),color=ink) +
  labs(x="Treatment",y="Deming slope (BRB-seq / RNA-seq)",
       title="Proportional effect bias | highly expressed genes",
       subtitle="Top 25% by expression | Descriptive gene-bootstrap intervals")
print(p3b_high)
save_fig(p3b_high,"Fig_2a3_high_expression_deming_slopes",7,4.5)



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
           fill=rbt_col,alpha=.06) + geom_point(aes(color=log_expression),alpha=.32,size=.65) +
  geom_hline(yintercept=0,color=grey,linewidth=.5) +
  geom_hline(data=ba_stats,aes(yintercept=bias),color=red,linewidth=.65) +
  geom_hline(data=ba_stats,aes(yintercept=loa_low),color=red,linetype="dashed",linewidth=.5) +
  geom_hline(data=ba_stats,aes(yintercept=loa_high),color=red,linetype="dashed",linewidth=.5) +
  geom_smooth(method="lm",se=FALSE,color=ink,linewidth=.6) + facet_wrap(~dose) +
  scale_color_gradient(low="#F6D8E0",high=rbt_col) +
  labs(x="Mean log2 fold change across platforms",y="BRB-seq − RNA-seq (log2FC)",
       color="Log10 expression",title="Bland–Altman agreement",
       subtitle="Red: bias and classical 95% limits  |  Grey band: provisional acceptable difference")
print(p4)
save_fig(p4,"Fig_2a4_bland_altman")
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
  scale_fill_manual(values=c("#EDB2C1","#DE829C","#C94E75","#A72E54","#721938")) +
  coord_cartesian(ylim=c(0,100)) +
  labs(x="Maximum absolute log2FC across platforms",y="Same-direction genes (%)",
       fill="Treatment",title="Directional agreement by effect magnitude",
       subtitle="Group denominators are saved in 2a5_directional_agreement.csv") +
  theme(axis.text.x=element_text(angle=20,hjust=1))
print(p5)
save_fig(p5,"Fig_2a5_directional_agreement",10,5.4)

# 2a.6 Technical disagreement | expression, precision, optional annotation -
tech_long <- x %>% select(gene_id,dose,difference,abs_difference,log_expression,combined_se) %>%
  pivot_longer(c(log_expression,combined_se),names_to="feature",values_to="value")
p6 <- ggplot(tech_long,aes(value,abs_difference)) + geom_point(color=rbt_col,alpha=.12,size=.45,
                                                               data=function(d) d %>% group_by(dose,feature) %>% group_modify(~.x[sample.int(nrow(.x),min(nrow(.x),2500)),])) +
  geom_smooth(method="gam",formula=y~s(x,bs="cs"),se=FALSE,color=red,linewidth=.8) +
  facet_grid(dose~feature,scales="free_x") + coord_cartesian(ylim=c(0,quantile(x$abs_difference,.98))) +
  labs(x="Gene characteristic (log expression or combined log2FC SE)",
       y="|BRB-seq − RNA-seq| (log2FC)",title="Technical correlates of disagreement")
print(p6)
save_fig(p6,"Fig_2a6_expression_precision",10,10)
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
      p6b <- ggplot(long,aes(value,abs_difference)) + geom_point(color=rbt_col,alpha=.1,size=.4,
                                                                 data=function(d) d %>% group_by(dose,feature) %>% group_modify(~.x[sample.int(nrow(.x),min(nrow(.x),2000)),])) +
        geom_smooth(method="gam",formula=y~s(x,bs="cs"),se=FALSE,color=red) +
        facet_grid(dose~feature,scales="free_x") +
        coord_cartesian(ylim=c(0,quantile(x$abs_difference,.98))) +
        labs(x="Gene annotation feature",y="Absolute log2FC difference",
             title="Exploratory gene-feature diagnostics")
      save_fig(p6b,"Fig_2a6_optional_gene_features",max(10,3*length(features)),10)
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
    a <- lfcShrink(obj$dds,contrast=c("condition",dose,"S"),type="ashr",quiet=TRUE)
    tibble(gene_id=rownames(a),dose=dose,platform=platform,lfc=as.numeric(a$log2FoldChange))
  }))
  sb <- shrink_one(fb,"BRB"); sr <- shrink_one(fr,"RNA")
  shr <- inner_join(sb,sr,by=c("gene_id","dose"),suffix=c("_brb","_rna")) %>%
    filter(is.finite(lfc_brb),is.finite(lfc_rna)) %>%
    group_by(dose) %>% summarise(genes=n(),pearson=cor(lfc_brb,lfc_rna),
                                 cosine=cosine(lfc_brb,lfc_rna),.groups="drop")
  write_csv(shr,file.path(out,"shrunken_effect_sensitivity.csv"))
}
message("Part 2 complete. Figures and tables: ",normalizePath(out))

# 2a.6 | Technical drivers of disagreement -------------------------------
tech_long <- x %>%
  select(dose,abs_difference,difference,log_expression,combined_se) %>%
  pivot_longer(c(log_expression,combined_se),names_to="feature",values_to="value") %>%
  mutate(feature=recode(feature,
                        log_expression="Average gene expression",
                        combined_se="Combined log2FC standard error")) %>%
  filter(is.finite(value),is.finite(abs_difference))

p6b <- ggplot(tech_long,aes(value,abs_difference)) +
  geom_point(color=rbt_col,alpha=.12,size=.5) +
  geom_smooth(method="gam",formula=y~s(x,bs="cs"),se=FALSE,color=red,linewidth=.8) +
  facet_grid(dose~feature,scales="free_x",labeller=labeller(dose=dose_names)) +
  coord_cartesian(ylim=c(0,quantile(x$abs_difference,.98,na.rm=TRUE))) +
  labs(x=NULL,y="Absolute difference in log2FC",
       title="Technical drivers of gene-level disagreement",
       subtitle="Association of disagreement with gene expression and effect-size uncertainty") +
  theme_paper() +
  theme(strip.text=element_text(face="bold",size=10),
        panel.spacing=unit(1,"lines"))
print(p6b)
save_fig(p6b,"Fig_2a6b_technical_drivers",11,12)
