# ============================================================
# Betadisper + Pairwise PERMANOVA within each timepoint
#  expects ps.tissues2.p & alphaPS2.s  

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
