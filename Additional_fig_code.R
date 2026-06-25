########################Additional analyses##############################
libraries_needed <- c(
  "ggplot2", "mgcv", "gratia", "dplyr", "forcats", "speedyseq", "rstatix",
  "microbiome", "vegan", "pairwiseAdonis", "microViz", "ggside", "UpSetR",
  "tidyverse", "cowplot", "ggdist", "stringr", "tidyr", "tibble",
  "reshape2", "phyloseq"
)
packages_to_install <-
  libraries_needed[!libraries_needed %in% installed.packages()[, "Package"]]
if (length(packages_to_install) > 0) {
  install.packages(packages_to_install, repos = "https://cloud.r-project.org")
}
invisible(lapply(libraries_needed, library, character.only = TRUE))

out_dir<-"C:/Users/kmmuf/Desktop/Additional_figs/"
########################################################################
####Protein unadjusted O2 flux#####
####required input : Resp_adj2 
Resp_adj2$Group2<-Resp_adj2$Group
Resp_adjdupfora<-Resp_adj2
levels(Resp_adj2$Group2)<-c("","CC7 BASE", "CC7 +2.5°C","CC7 +5°C","H2 BASE", "H2 +2.5°C","H2 +5°C")
darkplot<-ggplot(Resp_adjdupfora, aes(Group2,Baseline.adj.Dark, fill=RespTemp))+
  geom_boxplot()+abline()+ylab("% O2 change/minute")+
  geom_hline(yintercept=0, linetype="dashed", color = "red", data =Resp_adjdupfora )+
  scale_fill_manual(values=c("lightblue","maroon"),name="Assay Temp (°C)")+
  theme_minimal()+ylim(-1,1)+xlab("Treatment")
lightplot<-ggplot(Resp_adj2, aes(Group2,Baseline.adj.Light, fill=RespTemp))+
  geom_boxplot()+ylab("% O2 change/minute")+
  scale_fill_manual(values=c("lightblue","maroon"),name="Assay Temp (°C)")+
  theme_minimal()+ylim(-1,1)+xlab("Treatment")+
  geom_hline(yintercept=0, linetype="dashed", color = "red")
o2fluxdata<-plot_grid(darkplot,lightplot, ncol=1, labels = c("a. Dark O2 flux", "b. Light O2 flux"))
ggsave("C:/Users/kmmuf/Desktop/Additional_figs/o2fluxdata.png",o2fluxdata, width=6.5,height=8, units="in", dpi=600)

#### Alpha diversity rarefaction #####

ps_tissues2 <- readRDS("C:/Users/kmmuf/Desktop/Aiptasia2Mo/pstissues2.rds")
ps.tissues2 <- ps_tissues2
sample_data(ps.tissues2)$Day <- as.numeric(ps.tissues2@sam_data$collection_date)
set.seed(42)  # for reproducibility

##. Rarefy 
ps.rare.12k <- rarefy_even_depth(
  ps.tissues2,
  sample.size  = 12000,
  rngseed      = 42,
  replace      = FALSE,
  trimOTUs     = TRUE,
  verbose      = TRUE
)
## Compute alpha
compute_alpha <- function(ps_obj) {
  alpha_otu  <- psotu2veg(ps_obj)
  alpha_samp <- pssd2veg(ps_obj)
  alpha_samp$shannon  <- vegan::diversity(alpha_otu, index = "shannon")
  alpha_samp$observed <- rowSums(alpha_otu > 0)
  alpha_samp$Day      <- as.numeric(alpha_samp$collection_date)
  return(alpha_samp)
}

alpha_12k <- compute_alpha(ps.rare.12k)

## Plot alpha div
make_alpha_plots <- function(alpha_df, label, pal_h2 = palette_oranges,
                             pal_cc7 = palette_blues) {
  
  h2_richness <- ggplot(
    subset(alpha_df, Genet == "H2"),
    aes(x = as.factor(Temp), y = shannon, color = as.factor(Temp))
  ) +
    geom_jitter(color = "grey", width = 0.2) +
    geom_boxplot(fill = "grey", alpha = 0.5, outlier.shape = NA) +
    scale_color_manual(values = pal_h2) +
    facet_grid(~as.numeric(collection_date), scales = "free") +
    ylab("Shannon Diversity") +
    xlab(paste0("H2 Temperature Group by Day", label)) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          legend.position = "none")
  
  cc7_richness <- ggplot(
    subset(alpha_df, Genet == "CC7"),
    aes(x = as.factor(Temp), y = shannon, color = as.factor(Temp))
  ) +
    geom_jitter(color = "grey", width = 0.2) +
    geom_boxplot(fill = "grey", alpha = 0.5, outlier.shape = NA) +
    scale_color_manual(values = pal_cc7) +
    facet_grid(~as.numeric(collection_date), scales = "free") +
    ylab("Shannon Diversity") +
    xlab(paste0("CC7 Temperature Group by Day", label)) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          legend.position = "none")
  
  list(h2 = h2_richness, cc7 = cc7_richness)
}
plots_12k <- make_alpha_plots(alpha_12k, " ")
r12k_print<-plot_grid(plots_12k$h2,plots_12k$cc7,labels = c("a.", "b."))
ggsave("C:/Users/kmmuf/Desktop/Additional_figs/12k_alpha.png",r12k_print, width=10,height=6, units="in", dpi=600)

## GAM
alpha_gam_data <- subset(alpha_12k, Temp != "Baseline" & Temp != "340")

shanlm_rare <- mgcv::gam(
  shannon ~ s(Day, k = 8) + Day * as.numeric(Temp) * as.factor(Genet),
  data   = alpha_gam_data,
  family = gaussian()
)
print(summary(shanlm_rare))
print(mgcv::anova.gam(shanlm_rare))
## Alpha summary
alpha_summary_min <- alpha_12k %>%
  group_by(Temp, Genet, collection_date) %>%
  summarise(
    n           = n(),
    mean_shannon  = mean(shannon,  na.rm = TRUE),
    sd_shannon    = sd(shannon,    na.rm = TRUE),
    mean_observed = mean(observed, na.rm = TRUE),
    sd_observed   = sd(observed,   na.rm = TRUE),
    .groups = "drop"
  )

write.csv(alpha_summary_min,
          file.path(out_dir, "alpha_summary_rarefied.csv"),
          row.names = FALSE)

##### Non_original_taxa #####

ps.tissues2@sam_data$Temp_chr<-as.factor(ps.tissues2@sam_data$Temp)
levels(ps.tissues2@sam_data$Temp_chr)<-c("Baseline", "+2.5°C"," +5°C", "+7.5°C", "Start")
decontam_cleaned_ps_CC7<-subset_samples(ps.tissues2, Genet == "CC7")
decontam_cleaned_ps_H2<-subset_samples(ps.tissues2, Genet == "H2")
cc7_265_o<-subset_samples(decontam_cleaned_ps_CC7, Temp == "265"| Temp == "Baseline" & Day < 4)
H2_265_o<-subset_samples(decontam_cleaned_ps_H2, Temp == "265"| Temp == "Baseline" & Day < 4)
cc7_265_o<-subset_taxa(cc7_265_o, taxa_sums(cc7_265_o)>75)
H2_265_o<-subset_taxa(H2_265_o, taxa_sums(H2_265_o)>75)
H2265list<-taxa_names(H2_265_o)#172
CC7265list<-taxa_names(cc7_265_o)#165

earliestH2.ps2_t = transform_sample_counts(decontam_cleaned_ps_H2, function(x) 100 * x/sum(x))
earliestH2.ps2_t_F = subset_taxa(earliestH2.ps2_t, rownames(tax_table(earliestH2.ps2_t)) %in% H2265list)
sample_data(earliestH2.ps2_t)$Abund_26<-sample_sums(earliestH2.ps2_t_F)

earliestCC7.ps2_t = transform_sample_counts(decontam_cleaned_ps_CC7, function(x) 100 * x/sum(x))
earliestCC7.ps2_t_F = subset_taxa(earliestCC7.ps2_t, rownames(tax_table(earliestCC7.ps2_t)) %in% CC7265list)
sample_data(earliestCC7.ps2_t)$Abund_26<-sample_sums(earliestCC7.ps2_t_F)

earliestH2.ps3.melted<-pssd2veg(earliestH2.ps2_t)
earliestCC7.ps3.melted<-pssd2veg(earliestCC7.ps2_t)

kruskal.test(earliestH2.ps3.melted$Abund_26~earliestH2.ps3.melted$Temp)
rstatix::dunn_test(earliestH2.ps3.melted, Abund_26 ~ Temp, p.adjust.method = "holm")
dunn_h2<-tibble(rstatix::dunn_test(earliestH2.ps3.melted, Abund_26 ~ Temp, p.adjust.method = "holm")
)
kruskal.test(earliestCC7.ps3.melted$Abund_26~earliestCC7.ps3.melted$Temp)
rstatix::dunn_test(earliestCC7.ps3.melted, Abund_26 ~ Temp, p.adjust.method = "holm")
dunn_cc7<-tibble(rstatix::dunn_test(earliestCC7.ps3.melted, Abund_26 ~ Temp, p.adjust.method = "holm")
)
new_abundance_plot<-ggplot(earliestH2.ps3.melted, aes(Temp_chr, Abund_26, fill = Temp_chr))+geom_boxplot()+ geom_jitter(pch=24)+facet_wrap(~as.numeric(collection_date), ncol=9, scale = "free")+ 
  scale_fill_manual( values = c("cornflowerblue", "yellow3", "orange", "red3","black"), name = "Temp")+ylim(97,100)+
  ylab('Original taxa (97-100%)')+
  xlab('H2 Treatment Groups')+theme_minimal()+theme(axis.text.x = element_blank())
new_abundance_plot
ggsave2("C:/Users/kmmuf/Desktop/Additional_figs/H2_nonoriginal.png", new_abundance_plot, dpi = 300, width = 6, height = 5, units = "in")

new_abundance_plotcc7<-ggplot(earliestCC7.ps3.melted, aes(Temp_chr, Abund_26, fill = Temp_chr))+geom_boxplot()+ geom_jitter(pch=23)+facet_wrap(~as.numeric(collection_date), ncol=9, scale = "free")+ 
  scale_fill_manual( values = c("cornflowerblue", "yellow3", "orange", "red3","black"), name = "Temp")+ylim(97,100)+
  ylab('Original taxa (97-100%)')+
  xlab('CC7 Treatment Groups')+theme_minimal()+theme(axis.text.x = element_blank())
new_abundance_plotcc7
ggsave2("C:/Users/kmmuf/Desktop/Additional_figs/CC7_nonoriginal.png", new_abundance_plotcc7, dpi = 300, width = 6, height = 5, units = "in")
Combined_nonoriginal<-plot_grid(new_abundance_plot,new_abundance_plotcc7, labels = c("a.","b."), ncol=1)
ggsave2("C:/Users/kmmuf/Desktop/Additional_figs/Combined_nonoriginal.png", Combined_nonoriginal, dpi = 600, width = 10, height = 5, units = "in")

summary(subset(earliestH2.ps3.melted, collection_date== 180 & Temp == "265")$Abund_26)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 99.47   99.75   99.91   99.82   99.94   99.97 
summary(subset(earliestCC7.ps3.melted, collection_date== 180 & Temp == "265")$Abund_26)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 99.28   99.74   99.81   99.73   99.85   99.87 

#####Beta dispersion by group#####
library(vegan)
library(pairwiseAdonis)
library(phyloseq)
library(dplyr)
library(ggplot2)
set.seed(42)
timepoints <- c(0, 3, 6, 10, 17, 31, 45, 59, 180)

sig_stars <- function(p) {
  ifelse(p < 0.001, "***",
         ifelse(p < 0.01,  "**",
                ifelse(p < 0.05,  "*",
                       ifelse(p < 0.1,   ".", ""))))
}

### CC7 SECTION

ps.tissues2.p<- microbiome::transform(ps.tissues2, metho="compositional")
ps_cc7 <- subset_samples(ps.tissues2.p, Genet == "CC7")

# ---- CC7 Section 1: Betadisper within each timepoint -------

betadisper_results_cc7     <- list()
betadisper_tukey_summary_cc7 <- data.frame()

for (tp in timepoints) {
  
  keep     <- rownames(sample_data(ps_cc7))[
    as.numeric(as.character(sample_data(ps_cc7)$collection_date)) == tp]
  if (length(keep) == 0) next
  ps_sub   <- prune_samples(keep, ps_cc7)
  samp_sub <- data.frame(sample_data(ps_sub))
  
  if (length(unique(samp_sub$Temp)) < 2) next
  
  dis_sub <- phyloseq::distance(ps_sub, method = "bray")
  bd      <- vegan::betadisper(dis_sub, samp_sub$Temp)
  bd_aov  <- anova(bd)
  bd_tuk  <- TukeyHSD(bd)
  
  betadisper_results_cc7[[as.character(tp)]] <- list(
    model = bd,
    anova = bd_aov,
    tukey = bd_tuk
  )
  
  tuk_mat <- bd_tuk$group
  for (i in seq_len(nrow(tuk_mat))) {
    betadisper_tukey_summary_cc7 <- rbind(betadisper_tukey_summary_cc7, data.frame(
      timepoint  = tp,
      comparison = rownames(tuk_mat)[i],
      diff       = round(tuk_mat[i, "diff"], 4),
      lwr        = round(tuk_mat[i, "lwr"],  4),
      upr        = round(tuk_mat[i, "upr"],  4),
      p_adj      = tuk_mat[i, "p adj"],
      stringsAsFactors = FALSE
    ))
  }
  
  cat("\n----- CC7 | Timepoint:", tp, "-----\n")
  print(bd_aov)
  print(bd_tuk)
}

betadisper_tukey_summary_cc7$sig <- sig_stars(betadisper_tukey_summary_cc7$p_adj)
betadisper_tukey_summary_cc7 <- betadisper_tukey_summary_cc7[
  order(betadisper_tukey_summary_cc7$timepoint, betadisper_tukey_summary_cc7$comparison), ]

write.csv(betadisper_tukey_summary_cc7,
          paste0(out_dir,"betadisper_tukey_summary_CC7.csv"),
          row.names = FALSE)

# ---- CC7 Section 2: Pairwise PERMANOVA within each timepoint

pairwise_results_cc7 <- list()

for (tp in timepoints) {
  
  keep     <- rownames(sample_data(ps_cc7))[
    as.numeric(as.character(sample_data(ps_cc7)$collection_date)) == tp]
  if (length(keep) == 0) next
  ps_sub   <- prune_samples(keep, ps_cc7)
  samp_sub <- data.frame(sample_data(ps_sub))
  
  if (length(unique(samp_sub$Temp)) < 2) {
    cat("\nCC7 skipping.\n")
    next
  }
  
  dis_sub <- phyloseq::distance(ps_sub, method = "bray")
  
  pw <- tryCatch(
    pairwiseAdonis::pairwise.adonis2(
      dis_sub ~ Temp,
      data = samp_sub
    ),
    error = function(e) {
      message("CC7 | Error at timepoint ", tp, ": ", e$message)
      NULL
    }
  )
  
  if (!is.null(pw)) {
    pairwise_results_cc7[[as.character(tp)]] <- pw
    cat("\n----- CC7 | Timepoint:", tp, "-----\n")
    print(pw)
  }
}

# ---- CC7 Section 3: Extract p-values and FDR correction ----

pval_df_cc7 <- data.frame()

for (tp in names(pairwise_results_cc7)) {
  pw          <- pairwise_results_cc7[[tp]]
  comparisons <- names(pw)[names(pw) != "parent_call"]
  
  for (comp in comparisons) {
    res    <- pw[[comp]]
    pval   <- tryCatch(res["Model", "Pr(>F)"], error = function(e) NA)
    f_stat <- tryCatch(res["Model", "F"],       error = function(e) NA)
    r2     <- tryCatch(res["Model", "R2"],      error = function(e) NA)
    df_mod <- tryCatch(res["Model", "Df"],      error = function(e) NA)
    
    pval_df_cc7 <- rbind(pval_df_cc7, data.frame(
      timepoint  = as.numeric(tp),
      comparison = comp,
      Df         = df_mod,
      F_stat     = round(f_stat, 4),
      R2         = round(r2,     4),
      p_value    = pval,
      stringsAsFactors = FALSE
    ))
  }
}

pval_df_cc7$p_adj_BH <- p.adjust(pval_df_cc7$p_value, method = "BH")
pval_df_cc7$sig_BH   <- sig_stars(pval_df_cc7$p_adj_BH)
pval_df_cc7 <- pval_df_cc7[order(pval_df_cc7$timepoint, pval_df_cc7$comparison), ]

pval_df_cc7$Significant <- pval_df_cc7$p_adj_BH < 0.05
pval_df_cc7$comparison[pval_df_cc7$comparison == "290_vs_265"] <- "265_vs_290"
pval_df_cc7$comparison[pval_df_cc7$comparison == "315_vs_265"] <- "265_vs_315"
pval_df_cc7$comparison[pval_df_cc7$comparison == "315_vs_290"] <- "290_vs_315"
pval_df_cc7$comparison[pval_df_cc7$comparison == "340_vs_265"] <- "265_vs_340"
pval_df_cc7$comparison[pval_df_cc7$comparison == "340_vs_290"] <- "290_vs_340"


cat("\nCC7 | Pairwise PERMANOVA FDR-corrected results:\n")
print(pval_df_cc7, row.names = FALSE)

write.csv(pval_df_cc7,
          paste0(out_dir,"pval_df_cc7.csv"),
          row.names = FALSE)

# ---- CC7 ggplot ----

cc7permanova_inc<-ggplot(pval_df_cc7, aes(timepoint, R2, color = comparison)) +
  geom_point(aes(alpha=as.numeric(Significant)),size = 3) +
  geom_smooth(method = "loess", se= FALSE) +ylim(0,0.6)+
  scale_color_manual(values = c("green4", "yellow3","red","orange","purple","red4"))+
  scale_x_log10() +
  theme_minimal() +
  ggtitle("CC7 | Pairwise PERMANOVA R² by timepoint")




###H2 SECTION


ps_h2 <- subset_samples(ps.tissues2.p, Genet == "H2")

# ---- H2 Section 1: Betadisper within each timepoint --------

betadisper_results_h2      <- list()
betadisper_tukey_summary_h2 <- data.frame()


for (tp in timepoints) {
  
  keep     <- rownames(sample_data(ps_h2))[
    as.numeric(as.character(sample_data(ps_h2)$collection_date)) == tp]
  if (length(keep) == 0) next
  ps_sub   <- prune_samples(keep, ps_h2)
  samp_sub <- data.frame(sample_data(ps_sub))
  
  if (length(unique(samp_sub$Temp)) < 2) next
  
  dis_sub <- phyloseq::distance(ps_sub, method = "bray")
  bd      <- vegan::betadisper(dis_sub, samp_sub$Temp)
  bd_aov  <- anova(bd)
  bd_tuk  <- TukeyHSD(bd)
  
  betadisper_results_h2[[as.character(tp)]] <- list(
    model = bd,
    anova = bd_aov,
    tukey = bd_tuk
  )
  
  tuk_mat <- bd_tuk$group
  for (i in seq_len(nrow(tuk_mat))) {
    betadisper_tukey_summary_h2 <- rbind(betadisper_tukey_summary_h2, data.frame(
      timepoint  = tp,
      comparison = rownames(tuk_mat)[i],
      diff       = round(tuk_mat[i, "diff"], 4),
      lwr        = round(tuk_mat[i, "lwr"],  4),
      upr        = round(tuk_mat[i, "upr"],  4),
      p_adj      = tuk_mat[i, "p adj"],
      stringsAsFactors = FALSE
    ))
  }
  
  cat("\n----- H2 | Timepoint:", tp, "-----\n")
  print(bd_aov)
  print(bd_tuk)
}

betadisper_tukey_summary_h2$sig <- sig_stars(betadisper_tukey_summary_h2$p_adj)
betadisper_tukey_summary_h2 <- betadisper_tukey_summary_h2[
  order(betadisper_tukey_summary_h2$timepoint, betadisper_tukey_summary_h2$comparison), ]

write.csv(betadisper_tukey_summary_h2,
          paste0(out_dir, "betadisper_tukey_summary_H2.csv"),
          row.names = FALSE)

# ---- H2 Section 2: Pairwise PERMANOVA within each timepoint

pairwise_results_h2 <- list()

#within tp permanoca
for (tp in timepoints) {
  
  keep     <- rownames(sample_data(ps_h2))[
    as.numeric(as.character(sample_data(ps_h2)$collection_date)) == tp]
  if (length(keep) == 0) next
  ps_sub   <- prune_samples(keep, ps_h2)
  samp_sub <- data.frame(sample_data(ps_sub))
  
  if (length(unique(samp_sub$Temp)) < 2) {
    cat("\nH2 | Timepoint", tp, "-- fewer than 2 Temp groups, skipping.\n")
    next
  }
  
  dis_sub <- phyloseq::distance(ps_sub, method = "bray")
  
  pw <- tryCatch(
    pairwiseAdonis::pairwise.adonis2(
      dis_sub ~ Temp,
      data = samp_sub
    ),
    error = function(e) {
      message("H2 | Error at timepoint ", tp, ": ", e$message)
      NULL
    }
  )
  
  if (!is.null(pw)) {
    pairwise_results_h2[[as.character(tp)]] <- pw
    cat("\n----- H2 | Timepoint:", tp, "-----\n")
    print(pw)
  }
}

# ---- H2 Section 3: Extract p-values and FDR correction -----

pval_df_h2 <- data.frame()

for (tp in names(pairwise_results_h2)) {
  pw          <- pairwise_results_h2[[tp]]
  comparisons <- names(pw)[names(pw) != "parent_call"]
  
  for (comp in comparisons) {
    res    <- pw[[comp]]
    pval   <- tryCatch(res["Model", "Pr(>F)"], error = function(e) NA)
    f_stat <- tryCatch(res["Model", "F"],       error = function(e) NA)
    r2     <- tryCatch(res["Model", "R2"],      error = function(e) NA)
    df_mod <- tryCatch(res["Model", "Df"],      error = function(e) NA)
    
    pval_df_h2 <- rbind(pval_df_h2, data.frame(
      timepoint  = as.numeric(tp),
      comparison = comp,
      Df         = df_mod,
      F_stat     = round(f_stat, 4),
      R2         = round(r2,     4),
      p_value    = pval,
      stringsAsFactors = FALSE
    ))
  }
}

pval_df_h2$p_adj_BH <- p.adjust(pval_df_h2$p_value, method = "BH")
pval_df_h2$sig_BH   <- sig_stars(pval_df_h2$p_adj_BH)
pval_df_h2 <- pval_df_h2[order(pval_df_h2$timepoint, pval_df_h2$comparison), ]

pval_df_h2$Significant <- pval_df_h2$p_adj_BH < 0.05
pval_df_h2$comparison[pval_df_h2$comparison == "290_vs_265"] <- "265_vs_290"

cat("\nH2 | Pairwise PERMANOVA FDR-corrected results:\n")
print(pval_df_h2, row.names = FALSE)

write.csv(pval_df_h2,
          "C:/Users/kmmuf/Desktop/Additional_figs/pairwise_adonis_FDR_corrected_H2.csv",
          row.names = FALSE)

# ---- H2 ggplot ----
pval_df_h2$comparison[pval_df_h2$comparison == "290_vs_265"] <- "265_vs_290"
pval_df_h2$comparison[pval_df_h2$comparison == "315_vs_265"] <- "265_vs_315"
pval_df_h2$comparison[pval_df_h2$comparison == "315_vs_290"] <- "290_vs_315"
pval_df_h2$comparison[pval_df_h2$comparison == "340_vs_265"] <- "265_vs_340"
pval_df_h2$comparison[pval_df_h2$comparison == "340_vs_290"] <- "290_vs_340"
pval_df_h2$comparison[pval_df_h2$comparison == "340_vs_315"] <- "315_vs_340"

pval_df_h2
h2permanova_inc<-ggplot(pval_df_h2, aes(timepoint, R2, color = comparison)) +
  geom_point(aes(alpha=as.numeric(Significant)),size = 3) +
  geom_smooth(method = "loess", se= FALSE) + ylim(0,0.6)+
  scale_color_manual(values = c("green4", "yellow3","red","orange","purple","red4"))+
  scale_x_log10() + theme_minimal()+theme(legend.position = "none") +
  ggtitle("H2 | Pairwise PERMANOVA R² by timepoint")

#### This set of comparisons is restricted to 26C
pval_df_h2_265<-subset(pval_df_h2, comparison == c("265_vs_290","265_vs_315","265_vs_340"))
h2_pairwise_coms<-ggplot(pval_df_h2_265, aes(timepoint, R2, color = comparison)) +
  geom_point(aes(fill=Significant), pch=23,size=3, stroke=3) + 
  geom_smooth(method = "lm",se=FALSE, alpha=0.2) +
  scale_x_log10() + ylim(c(0,0.6))+
  scale_fill_manual(values = c("grey80","black"))+scale_color_manual(values = c("yellow","orange","red3"))+
  theme_linedraw() + theme(legend.position = "none")+
  ggtitle("H2")+xlab("Day")+ylab("Pairwise PERMANOVA R²")

pval_df_cc7_265<-subset(pval_df_cc7, comparison == c("265_vs_290","265_vs_315","265_vs_340"))
cc7_pairwise_coms<-ggplot(pval_df_cc7_265, aes(timepoint, R2, color = comparison)) +
  geom_point(aes(fill=Significant), pch=24,size=3, stroke=3) + 
  geom_smooth(method = "lm",se=FALSE, alpha=0.2) +
  scale_x_log10() + ylim(c(0,0.6))+
  scale_fill_manual(values = c("grey80","black"))+scale_color_manual(values = c("yellow","orange","red3"))+
  theme_linedraw() +xlab("Day")+ylab("Pairwise PERMANOVA R²")+
  ggtitle("CC7")

########################
library(cowplot)
pairwise_sets<-plot_grid(h2_pairwise_coms,cc7_pairwise_coms,rel_widths = c(.78,1),labels = c("a.","b.") )
ggsave("C:/Users/kmmuf/Desktop/Additional_figs/pairwise_set.png",
       pairwise_sets, width = 8, height = 4, units = "in", dpi=300)

