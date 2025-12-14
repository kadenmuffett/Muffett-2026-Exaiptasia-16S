################################################################################
# Project Title: Aiptasia 2-Month Experiment Consolidated Analysis Workflow
# Author: Kaden Muffett, Stephen Williams
# Description: This script provides a consolidated and thoroughly commented
#              workflow for analyzing Aiptasia experiment data. It integrates
#              code for reproduction, physical
#              measurements, qPCR, microbiome alpha and beta diversity,
#              core microbiome analysis, specific ASV trends, and Sankey
#              diagrams.
################################################################################

# ==============================================================================
# 1. Setup: Load Libraries, Define File Paths, and Global Functions
# ==============================================================================

# 1.1. Load Required R Libraries
# Ensure all necessary packages are installed and loaded.
# If a package is not installed, it will be installed automatically.
# List of libraries identified across all provided R scripts:
libraries_needed <- c(
  "ggplot2", "mgcv", "gratia", "dplyr", "forcats", "speedyseq", "rstatix",
  "microbiome", "vegan", "pairwiseAdonis", "microViz", "ggside", "UpSetR",
  "tidyverse", "cowplot", "ggsankey", "ggdist", "stringr", "tidyr", "tibble",
  "reshape2", "ggnewscale" # For melt function, implicitly used in some scripts
)

# Check, install, and load packages
packages_to_install <-
  libraries_needed[!libraries_needed %in% installed.packages()[, "Package"]]
if (length(packages_to_install) > 0) {
  install.packages(packages_to_install, dependencies = TRUE)
}
invisible(lapply(libraries_needed, library, character.only = TRUE))

# 1.2. Define Base File Paths
# Set TRUE if you want to be prompted for the base file path.
# Otherwise, set a default path.
ask_user_input <- FALSE
if (ask_user_input) {
  base_file_path <- readline(prompt = "Please input file path to directory containing data files: ")
} else {
  # DEFAULT PATH: Users should change this to their data directory.
  base_file_path <- "C:/Users/kmmuf/Downloads/"
}

# Define specific output paths for ggsave commands, assuming subdirectories.
output_figs_path <- file.path(base_file_path, "Aiptasia2Mo", "FIGS")
output_figs_rep_n_path <- file.path(base_file_path, "Aiptasia2Mo", "FIGS_rep_n")
output_desktop_path <- "C:/Users/kmmuf/Desktop/Aiptasia2Mo/" 
output_desktop_figs_path <- "C:/Users/kmmuf/Documents/" 

# Ensure output directories exist
dir.create(output_figs_path, recursive = TRUE, showWarnings = FALSE)
dir.create(output_figs_rep_n_path, recursive = TRUE, showWarnings = FALSE)
dir.create(output_desktop_path, recursive = TRUE, showWarnings = FALSE)
dir.create(output_desktop_figs_path, recursive = TRUE, showWarnings = FALSE)

#
set.seed(44)

# 1.3. Define Global Helper Functions

#' Calculate Standard Error of the Mean
#' @param x A numeric vector.
#' @return The standard error of the mean.
se_test <- function(x) {
  sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
}

#' Data summary function for stat_summary in ggplot (mean +/- SD)
#' @param x A numeric vector.
#' @return A named vector with y (mean), ymin (mean-SD), ymax (mean+SD).
data_summary <- function(x) {
  m <- mean(x)
  ymin <- m - sd(x)
  ymax <- m + sd(x)
  return(c(y = m, ymin = ymin, ymax = ymax))
}

#' Generalized Additive Model (GAM) Wrapper for Aiptasia Data
#' @param formula_input The formula for the GAM.
#' @param data_input The dataframe to use.
#' @param family_input The family for the GAM (e.g., mgcv::nb(), "gaussian").
#' @param print_info Logical, whether to print summary and appraise output.
#' @return A fitted gam_object.
gam_aiptasia_data <- function(formula_input, data_input, family_input, print_info = FALSE) {
  gam_object <- mgcv::gam(formula = formula_input,
                          data = data_input,
                          family = family_input,
                          select = TRUE) # Added select = TRUE for automatic smooth term selection
  if (print_info) {
    message("--- GAM Model Appraisal ---")
    appraise(gam_object, method = "simulate")
    message("--- GAM Model Summary ---")
    print(summary(gam_object))
  }
  return(gam_object)
}

#' Helper function to compute borders for conditional values from GAM
#' Used in partial spline plots.
#' @param fv Fitted values dataframe.
#' @param x The variable along which to compute borders (e.g., 'temp').
#' @return A dataframe of border values.
border_fun <- function(fv, x) {
  mx <- fv |> slice_max(.fitted)
  minx <- fv |> slice_min({{x}}) |> pull({{x}})
  maxx <- fv |> slice_max({{x}}) |> pull({{x}})
  h <- mx |> pull(.fitted)
  
  opt <- mx |> pull({{x}})
  c_filt <- fv |> filter(.fitted <= h * exp(-0.5))
  o_filt <- fv |> filter(.fitted <= h * exp(-2))
  
  null_lower <- tibble::tibble(.row = NA_integer_, .parameter = NA_character_, .fitted = NA_real_, "{{x}}" := minx)
  null_upper <- tibble::tibble(.row = NA_integer_, .parameter = NA_character_, .fitted = NA_real_, "{{x}}" := maxx)
  
  c_lower <- c_filt |> filter({{x}} <= opt) |> slice_max({{x}})
  if (identical(nrow(c_lower), 0L)) { c_lower = null_lower }
  c_upper <- c_filt |> filter({{x}} > opt) |> slice_min({{x}})
  if (identical(nrow(c_upper), 0L)) { c_upper = null_upper }
  
  o_lower <- o_filt |> filter({{x}} <= opt) |> slice_max({{x}})
  if (identical(nrow(o_lower), 0L)) { o_lower = null_lower }
  o_upper <- o_filt |> filter({{x}} > opt) |> slice_min({{x}})
  if (identical(nrow(o_upper), 0L)) { o_upper = null_upper }
  
  out <- c_lower |> bind_rows(c_upper, o_lower, o_upper) |> select({{x}}) |>
    mutate(border = rep(c("central", "outer"), each = 2),
           which = rep(c("lower", "upper"), times = 2)) |>
    pivot_wider(names_from = c("border", "which"), values_from = {{x}})
  return(out)
}


# 1.4. Define Color Palettes and Linetypes
palette_blues <- c( "#BDD7E7", "#6BAED6", "#3182BD", "#08519C","#EFF3FF") 
palette_blues4 <- c( "#BDD7E7", "#6BAED6", "#3182BD", "#08519C") 
palette_oranges <- c( "#FDBE85", "#FD8D3C", "#E6550D", "#A63603","#FEEDDE") 
palette_oranges4 <- c( "#FDBE85", "#FD8D3C", "#E6550D", "#A63603") 
temppall<-c("cornflowerblue", "yellow3", "orange", "red3","black")
standard_linetypes <- c("solid", "dashed", "dotted", "dotdash") 
complete_palette<-c(palette_blues,palette_oranges) 
combined_palette<-c(palette_blues4,palette_oranges4) 
# colorpalettekaden10num is used but not defined in sources. Using combined_palette as a substitute.
colorpalettekaden10num <- combined_palette

# ==============================================================================
# 2. Data Loading
# ==============================================================================

# 2.1. Photo Data (Anemone Size and Reproduction)
photo_data <- read.csv(file.path(base_file_path, "Stevephotodata.csv")) 

# 2.2. qPCR Data (Host-Symbiont Ratio)
qpcr_aip <- read.csv(file.path(output_desktop_path, "qPCR_sybiodinium_host.csv")) 

# 2.3. Phyloseq Tissues Data (Microbiome)
ps_tissues2 <- readRDS("C:/Users/kmmuf/Desktop/Aiptasia2Mo/pstissues2.rds")

# 2.4. Tank Reproduction Data
repro_tank <- read.csv(file.path(output_desktop_path, "jULY12_2025", "Tank_reproduction_07_14.csv")) 

# 2.5. Individual Reproduction Data
pl_repro_data <- read.csv("C:/Users/kmmuf/Downloads/reprod.csv")

# 2.6. Longform Rarefaction Data (for individual ASV analysis)
H2_longformrare1 <- read.csv(file.path(output_desktop_path, "H2_longformrare1.csv"))
CC7_longformrare1 <- read.csv(file.path(output_desktop_path, "CC7_longformrare1.csv"))


# ==============================================================================
# 3. Data Preprocessing and Initial Transformations
# ==============================================================================


# 3.1. Photo Data: Temperature Scaling and Summarization [2, 10]

photo_data$SizeCategory <- ifelse(photo_data$Number < 100, "Small PL",
                                  ifelse(photo_data$Number >= 100 & photo_data$Number < 300, "medium PL", ifelse(photo_data$Number > 300 & photo_data$Number < 900,
                                                                                                                 "Adult", "Large Adult")))
photo_data$SizeCategory<-as.factor(photo_data$SizeCategory)

split_values <- strsplit(photo_data$Dayrep, "-")
photo_data$Rep<-paste0(photo_data$GenTemp, ".", sapply(split_values, "[", 2))
photo_data$Day<-paste0(sapply(split_values, "[", 1))
photo_data$Temp2<-as.numeric(photo_data$Temp)

# 3.2. qPCR Data: Baseline Adjustments 
qpcr_aip_b <- subset(qpcr_aip, Temp == "Baseline")
qpcr_aip_b$Temp <- "265"
qpcr_aip <- rbind(qpcr_aip, qpcr_aip_b)
qpcr_aip_b$Temp <- "290"
qpcr_aip <- rbind(qpcr_aip, qpcr_aip_b)
qpcr_aip_b$Temp <- "315"
qpcr_aip <- rbind(qpcr_aip, qpcr_aip_b)
qpcr_aip_b$Temp <- "340"
qpcr_aip <- rbind(qpcr_aip, qpcr_aip_b)
qpcr_aip <- subset(qpcr_aip, Temp != "Baseline")

# 3.3. Phyloseq Tissues Data: Day Conversion and Normalization [4, 13]
ps.tissues2 <- ps_tissues2
sample_data(ps.tissues2)$Day <- as.numeric(ps.tissues2@sam_data$collection_date)
ps.tissues2.p <- transform_sample_counts(ps.tissues2, function(x) 1 * x / sum(x))
ps.tissues2.p_t <- ps.tissues2.p
sample_data(ps.tissues2.p_t)$Day <- as.numeric(sample_data(ps.tissues2.p_t)$collection_date)
ps.tissues2.p_t <- tax_fix(ps.tissues2.p_t) # Assuming tax_fix is available from microViz
ps.tissues2.p_t@tax_table[ps.tissues2.p_t@tax_table[, "Class"] == "Planctomycetia", "Class"] <- "Planctomycetes" # Harmonize class name 

# 3.4. Tank Reproduction Data: Temperature and Week Scaling [15]
repro_clean_34 <- repro_tank
repro_clean_34$Temp <- repro_clean_34$Temp / 10

repro_clean_34$Week <- repro_clean_34$Day / 7

# 3.5. Individual Reproduction Data: Day and Temperature Scaling [16, 17]
later_pl_repro_data <- pl_repro_data[pl_repro_data$week > 1 & !is.na(pl_repro_data$value), ]
split_values_re <- strsplit(as.character(later_pl_repro_data$variable), "X") # Ensure variable is character
later_pl_repro_data$day <- as.numeric(sapply(split_values_re, "[", 2))
later_pl_repro_data$genet <- as.factor(later_pl_repro_data$genet)
later_pl_repro_data$temp <- later_pl_repro_data$temp / 10 # Scale temperature

# 3.6. Longform Rarefaction Data: ASV ID extraction [7]
H2_longformrare1$ASV1 <- sub("(.*):(.*)", "\\1", H2_longformrare1$OTU)
CC7_longformrare1$ASV1 <- sub("(.*):(.*)", "\\1", CC7_longformrare1$OTU)

# ==============================================================================
# 4. Analysis and Visualization Sections
# ==============================================================================


################ 4.1. Tank Population (Net Reproduction) Analysis [15, 18-24]##############

repro_clean <- subset(repro_tank, Temp < 340)
repro_clean$Temp <- repro_clean$Temp / 10
repro_clean <- subset(repro_clean, Day > 0)

# GLM for CC7
tank.gam.model_null_cc7 <- glm(log(Net.reproduction + 0.001) ~ as.factor(Temp) * Day, # Added 0.001 to handle zeros
                               data = subset(repro_clean, Genet == "CC7"),
                               family = "gaussian")
summary(tank.gam.model_null_cc7)
anova(tank.gam.model_null_cc7)
appraise(tank.gam.model_null_cc7, method = "simulate")

# GLM for H2
tank.gam.model_null_h2 <- glm(log(Net.reproduction + 0.001) ~ as.factor(Temp) * Day, # Added 0.001 to handle zeros
                              data = subset(repro_clean, Genet == "H2"),
                              family = "gaussian")
summary(tank.gam.model_null_h2)
anova(tank.gam.model_null_h2)
appraise(tank.gam.model_null_h2, method = "simulate")


################## 4.2. Individual Reproduction Rate (Proportion Producing PLs) [24-38]##############
####################################
pl_repro_data$Day<-sub("X", "", pl_repro_data$variable) 

pl_repro_data$Day<-as.numeric(pl_repro_data$Day)
ggplot(pl_repro_data, aes(as.numeric(Day), value, color=group))+geom_smooth()+
  xlab("Day")+ylab("Pedal lacerates per anemone")
reprod<-pl_repro_data
reprod_H2m1<-subset(reprod, genet=='H2' & temp != '340' & as.numeric(Day)<28)
reprod_CC7m1<-subset(reprod, genet=='CC7' & temp != '340' & as.numeric(Day)<28)
reprod_H2m2<-subset(reprod, genet=='H2' & temp != '340' & as.numeric(Day)>28)
reprod_CC7m2<-subset(reprod, genet=='CC7' & temp != '340' & as.numeric(Day)>28)
summary(aov(value~as.character(temp), reprod_H2m1))
# Df Sum Sq Mean Sq F value Pr(>F)
# as.character(Temp)   2    0.4  0.1991   0.206  0.814
# Residuals          213  205.9  0.9668  
summary(aov(value~as.character(temp), reprod_H2m2))
# Df Sum Sq Mean Sq F value  Pr(>F)   
# as.character(Temp)   2   28.9  14.435   5.823 0.00345 **
#   Residuals          212  525.6   2.479   
summary(aov(value~as.character(temp), reprod_CC7m1))
# Df Sum Sq Mean Sq F value Pr(>F)
# as.character(Temp)   2   0.13 0.06257   0.203  0.817
# Residuals          205  63.33 0.30893 
summary(aov(value~as.character(temp), reprod_CC7m2))
# Df Sum Sq Mean Sq F value Pr(>F)
# as.character(Temp)   2   0.99  0.4952   0.895   0.41
# Residuals          197 109.01  0.5533               
################################

# Reconstruct 'repro_s' and 'summary_data_3' for bubble plot
repro_s <- later_pl_repro_data %>%
  rename(New_offspring = value, Week = week) # Align column names with plotting code

summary_dfreprod <- repro_s %>%
  group_by(genet,temp, day) %>%
  summarise(
    Count_Produced = sum(produced),
    Total_Observations = n(),New_offspring = mean(New_offspring),
    Proportion_Produced = mean(produced),
    SD_Prod= sd(produced), SE_prod= se_test(produced)
  )
#This is glomed reproduction data 
summary_data_3 <- repro_s %>%
  group_by(genet, temp) %>%
  summarise(
    mean_progeny = mean(New_offspring, na.rm = TRUE),
    sd_progeny = sd(New_offspring, na.rm = TRUE),
    n_progeny = n(),
    se_progeny = sd_progeny / sqrt(n_progeny),
    Proportion_Produced = mean(produced),
    SD_Prod= sd(produced), SE_prod= se_test(produced), .groups = 'drop'
  ) %>%
  ungroup()
#############
sum_rep<-as.data.frame(summary_dfreprod)
write.csv(sum_rep, "C:/kmmuf/Documents/2_Mo_Aiptasia_Verification/IndividualReproduction.csv")
sum_rep2<-sum_rep
sum_rep2$Count_Produced<-(sum_rep2$Total_Observations-sum_rep2$Count_Produced)
sum_rep2$Fail<-"Yes"
sum_rep$Fail<-"No"
sum_rep$id<-c(1:62)
sum_rep2$id<-c(63:124)
sum_rep<-rbind(sum_rep,sum_rep2)
sum_rep$bin<-as.factor(sum_rep$Fail)
sum_rep$bin<-c(rep(1, 62),rep(0,62))
sum_rep$counts<-sum_rep$Count_Produced
sum_rep$Genet
#################
reproduction_rate_bubble <- ggplot(
  data = summary_data_3,
  aes(x = temp, y = mean_progeny, color = interaction(temp, genet))
) +
  geom_errorbar(
    aes(ymin = mean_progeny - se_progeny, ymax = mean_progeny + se_progeny),
    width = 0.2, size = 0.8
  ) +
  geom_point(aes(size = mean_progeny), alpha = 0.7) +
  scale_color_manual(values = combined_palette) +
  scale_size_continuous(range = c(3, 10)) +
  labs(x = "Temperature", y = "Mean Number of New Progeny", color = "Temperature", size = "Mean Progeny") +
  theme_minimal() +
  theme(legend.position = "right", panel.grid = element_blank(),
        strip.text = element_text(size = 12, face = "bold"),
        axis.title = element_text(size = 14), axis.text = element_text(size = 12)) +
  facet_wrap(~genet, ncol = 1)
print(reproduction_rate_bubble) # Uncomment to display plot

# GAM for H2 reproduction (using 'value' as offspring count)
h20 <- later_pl_repro_data %>% filter(genet == "H2") %>% select(day, temp, value)
h20$temp <- as.numeric(h20$temp)
h20$value <- as.numeric(h20$value)
local_formula2 <- gam_aiptasia_data(formula_input = value ~ s(day, k = 3) + s(temp, k = 3),
                                    data_input = h20, family_input = mgcv::nb(), print_info = TRUE)

# GAM for CC7 reproduction
c70 <- later_pl_repro_data %>% filter(genet == "CC7") %>% select(day, temp, value)
c70$temp <- as.numeric(c70$temp)
c70$value <- as.numeric(c70$value)
local_formula3 <- gam_aiptasia_data(formula_input = value ~ s(day, k = 3) + s(temp, k = 3),
                                    data_input = c70, family_input = mgcv::nb(), print_info = TRUE)

# Calculate conditional values and borders for splines
###Interactions between temperature and days
val_by_cc7<-( mgcv::gam(New_offspring ~ s(Week,k=4) + as.factor(temp) + ti(Week, temp, k=3), data = subset(repro_s, genet == "CC7"), method = 'REML', family = "poisson", select = TRUE))
val_by_h2<-( mgcv::gam(New_offspring ~ s(Week,k=4) + as.factor(temp) + ti(Week, temp, k=3), data = subset(repro_s, genet == "H2"), method = 'REML', family = "poisson", select = TRUE))
#both have low deviabce explained
summary(val_by_cc7)
summary(val_by_h2)
appraise(val_by_cc7, method = "simulate")
appraise(val_by_h2, method = "simulate") #H2 suggests decent fit
draw(val_by_h2, rug = FALSE)
#interaction effects

##### 4.3. Anemone Area (Physical Measurement) Analysis [3, 11, 39, 40] ############
photo_data$Temp2 <- photo_data$Temp2 / 10
photo_data$logSize<-log(photo_data$Number/19)
photo_data$Size<-(photo_data$Number/19)

photo_data_meaned <- photo_data %>%
  group_by(Genet, Temp2, Month) %>%
  summarize(LgsCnt = sum(SizeCategory == "Adult" | SizeCategory == "Large Adult"), .groups = 'drop')
photo_data_meaned2 <- photo_data_meaned %>%
  group_by(Genet, Temp2, Month) %>%
  summarize(LgMean = mean(LgsCnt), LgsCntSE = se_test(LgsCnt), .groups = 'drop')

summary_photo <- photo_data %>%
  group_by(Genet, Temp2, Month, Rep) %>%
  summarise(
    meanSize = mean(Number) / 19,
    SE_prod = se_test(Number) / 19,
    Lgs = sum(SizeCategory == "adult") / n(),
    total = n(),
    LgsCnt = sum(SizeCategory == "Adult" | SizeCategory == "Large Adult"),
    smalls = sum(SizeCategory == "Small PL") / n(),
    Size = mean(log(Number)),
    Sizesd = sd(log(Number)), .groups = 'drop'
  )
photo_props <- as.data.frame(summary_dfreprod)

photo_data$Week <- fct_recode(as.factor(photo_data$Month), "0" = "10", "4" = "11", "8" = "12") 
summaryn <- photo_data %>%
  group_by(Genet, Temp2, Week) %>%
  summarise(total = n(), mean = mean(Number / 19), se = se_test(Number / 19), .groups = 'drop') 


photo_data %>%
  filter(Month == "12") %>%
  group_by(Temp, GenTemp, Month, Genet) %>%
  summarize(Count = n() / 9, mean = mean(Number)/19, .groups = 'drop')
# Plot: Size distribution figure (Month 12)
Size_distribution_fig <- photo_data %>%
  filter(Month == "12") %>%
  group_by(Temp, GenTemp, Month, SizeCategory, Genet) %>%
  summarize(Count = n() / 9, mean = mean(Number), .groups = 'drop') %>%
  ggplot(aes(x = reorder(SizeCategory, mean), y = Count, fill = GenTemp)) +
  scale_fill_manual(values = combined_palette[c(1:3,5:7)]) + ylim(c(0, 80)) +
  geom_bar(aes(fill = GenTemp), stat = "identity", position = position_dodge(preserve = "single"), color = "black") +
  theme_minimal() + facet_grid(~Genet, scales = "free")
print(Size_distribution_fig) # Uncomment to display plot

library(lme4)
K1<-kruskal_test(subset(photo_data,c(Month == "11" & Genet == "H2")),Size~Temp2)
K1$Group<-'h2.11'
K2<-kruskal_test(subset(photo_data,c(Month == "11" & Genet == "CC7")),Size~Temp2)
K2$Group<-'cc7.11'
K3<-kruskal_test(subset(photo_data,c(Month == "12" & Genet == "H2")),Size~Temp2)
K3$Group<-'h2.12'
K4<-kruskal_test(subset(photo_data,c(Month == "12" & Genet == "CC7")),Size~Temp2)
K4$Group<-'cc7.12'
kruskal14<-rbind(K1, K2, K3, K4)
# .y.       n statistic    df       p method         Group 
# <chr> <int>     <dbl> <int>   <dbl> <chr>          <chr> 
#   1 Size    844     10.9      2 0.00437 Kruskal-Wallis h2.11 
# 2 Size    855      2.20     2 0.334   Kruskal-Wallis cc7.11
# 3 Size   1421      7.79     2 0.0204  Kruskal-Wallis h2.12 
# 4 Size   1512      9.60     2 0.00823 Kruskal-Wallis cc7.12
TIBA<-dunn_test(data= subset(photo_data, Month == "11" & Genet == "H2"), Size~Temp2,p.adjust.method = "BH", detailed = TRUE)
TIBA$GRP<-"h211"
TIBB<-dunn_test(data= subset(photo_data, Month == "12" & Genet == "H2"), Size~Temp2,p.adjust.method = "BH", detailed = TRUE)
TIBB$GRP<-"h212"
TIBD<-dunn_test(data= subset(photo_data, Month == "12" & Genet == "CC7"), Size~Temp2,p.adjust.method = "BH", detailed = TRUE)
TIBD$GRP<-"cc712"
dunns<-rbind(TIBA, TIBB, TIBD)
dunns<-as.data.frame(dunns)
# .y. group1 group2  n1  n2  estimate estimate1 estimate2  statistic            p    method       p.adj p.adj.signif   GRP
# 1 Size   26.5     29 286 286  67.10839  387.9773  455.0857  3.2918741 0.0009952214 Dunn Test 0.002985664           **  h211
# 2 Size   26.5   31.5 286 272  36.55949  387.9773  424.5368  1.7707159 0.0766079526 Dunn Test 0.114911929           ns  h211
# 3 Size     29   31.5 286 272 -30.54890  455.0857  424.5368 -1.4796000 0.1389800353 Dunn Test 0.138980035           ns  h211
# 4 Size   26.5     29 510 522  21.36140  682.4039  703.7653  0.8360971 0.4031002949 Dunn Test 0.403100295           ns  h212
# 5 Size   26.5   31.5 510 389  75.79531  682.4039  758.1992  2.7439031 0.0060713449 Dunn Test 0.018214035            *  h212
# 6 Size     29   31.5 522 389  54.43390  703.7653  758.1992  1.9804631 0.0476515152 Dunn Test 0.071477273           ns  h212
# 7 Size   26.5     29 458 560 -85.13106  804.5087  719.3777 -3.0948405 0.0019691879 Dunn Test 0.005907564           ** cc712
# 8 Size   26.5   31.5 458 494 -50.43687  804.5087  754.0719 -1.7808333 0.0749396906 Dunn Test 0.112409536           ns cc712
# 9 Size     29   31.5 560 494  34.69418  719.3777  754.0719  1.2873340 0.1979778942 Dunn Test 0.197977894           ns cc712

########### 4.4. qPCR (Host to Algal Ratio) Analysis [3, 12, 41-45]#################

# Plot: qPCR data with jitter points
qpcr_aip_plot <- (subset(qpcr_aip, collection_date == 0 | collection_date == 17 | collection_date == 180) %>%
                    group_by(as.factor(subject)) %>%
                    ggplot(aes(x = as.factor(collection_date),
                               y = log(Hostsymratio + 0.0000000001),
                               color = as.factor(subject))) + geom_jitter(width = 0.2, size = 4) +
                    theme_linedraw() +
                    scale_color_manual(values = complete_palette[c(6,1,7,2,8,3,9,4,10,5)]) + # Using defined palette
                    xlab("Day") + ylab("Host to Algal ratio (log)") + labs(fill = "Group"))
print(qpcr_aip_plot) # Uncomment to display plot

# Plot: qPCR data with smooth lines
qpcr_aip_line_plot <- ggplot(qpcr_aip, aes(x = collection_date,
                                           y = log(Hostsymratio + 0.0000000001),
                                           color = as.factor(subject))) + geom_jitter(width = 0.1, size = 4) +
  geom_smooth(method = "lm", alpha = 0.15) + theme_linedraw() +
  scale_color_manual(values = complete_palette[c(6,1,7,2,8,3,9,4,10,5)]) + # Using defined palette
  xlab("Day") + ylab("Host to Algal ratio (log)") + labs(fill = "Group")
ggsave(file.path(output_figs_path, "qpcr_aip_line_plot.svg"), qpcr_aip_line_plot, width = 5, height = 2.5, units = "in")

# Summarize qPCR data
qpcr_aip_summary <- qpcr_aip %>%
  group_by(subject) %>%
  summarize(mean = mean(Hostsymratio), se = se_test(Hostsymratio), .groups = 'drop')
print(qpcr_aip_summary) # Uncomment to display summary

# Plot: qPCR data with smooth lines by Temp and Genet
qpcr_ggline <- ggplot(
  data = qpcr_aip,
  aes(x = collection_date, y = Hostsymratio + 0.00000001, color = interaction(Temp, Genet))
) +
  geom_point(show.legend = FALSE) +
  geom_smooth(method = "lm", aes(linetype = as.factor(Temp), show.legend = FALSE), alpha = 0.1) +
  scale_linetype_manual(name = "Temperature", values = standard_linetypes) +
  scale_color_manual(values = combined_palette) +
  labs(x = "Day", y = "Algal to host cell ratio", color = "Group") +
  scale_y_log10(limits = c(1e-8, 1)) +
  theme_minimal() +
  theme(legend.position = "none", strip.text = element_text(size = 12, face = "bold")) +
  facet_wrap(~Genet, ncol = 1)
print(qpcr_ggline) # Uncomment to display plot

# GAM for qPCR data
qpcrgam <- gam_aiptasia_data(formula_input = log(Hostsymratio + 0.0000000001) ~ s(collection_date, k = 3) + as.factor(Temp) * Genet * collection_date,
                             data_input = qpcr_aip, family_input = "gaussian", print_info = TRUE)
qpcrgamevaluation <- draw(qpcrgam, select = c("s(collection_date)")) & theme_linedraw()
appraise(qpcrgam)
anova.gam(qpcrgam)
TukeyHSD(aov(log(Hostsymratio + 0.0000000001) ~  as.factor(Temp) * Genet * collection_date, data = qpcr_aip), which = "as.factor(Temp)")
ggsave(file.path(output_desktop_path, "qpcr_aip_line_plot.svg"), qpcr_aip_line_plot, width = 4.5, height = 4, units = "in")

# Dunn's test for specific qPCR ratios
qpcr_aip$normalHSR <- log(qpcr_aip$Hostsymratio + 0.000000001)
collu_dunn <- rstatix::dunn_test(subset(qpcr_aip, Genet == "CC7"), normalHSR ~ subject)
# print(collu_dunn) # Uncomment to display test results

########## 4.5. Microbiome Alpha Diversity Analysis [13, 46-48] ###################
#Analyzing microbiome alpha diversity

# Plot: H2 richness
h2_richness <- plot_richness(subset_samples(ps.tissues2, Genet == "H2"), x = "Temp", color = "Temp", measures = "Observed") +
  theme_minimal() + geom_jitter(color = "grey") +
  geom_boxplot(fill = "grey") + scale_color_manual(values = palette_oranges) +
  facet_grid(~collection_date, scales = "free") + ylab("Shannon Diversity") + xlab("H2 Temperature Group by Day") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
print(h2_richness) # Uncomment to display plot

# Plot: CC7 richness
cc7_richness <- plot_richness(subset_samples(ps.tissues2, Genet == "CC7"), x = "Temp", color = "Temp", measures = "Observed") +
  theme_minimal() + geom_jitter(color = "grey") +
  geom_boxplot(fill = "grey") + scale_color_manual(values = palette_blues) +
  facet_grid(~collection_date, scales = "free") + ylab("Shannon Diversity") + xlab("CC7 Temperature Group by Day") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
print(cc7_richness) # Uncomment to display plot

# Alpha diversity calculations for GAM
alphaPS <- psotu2veg(ps.tissues2) # Assumes microbiome::psotu2veg
alphaPS.s <- pssd2veg(ps.tissues2) # Assumes microbiome::pssd2veg
alphaPS.s$shannon <- vegan::diversity(x = alphaPS, index = "shannon")

# GAM for Shannon diversity
shanlm <- gam_aiptasia_data(formula_input = shannon ~ s(Day, k = 8) + Day * as.numeric(Temp) * as.factor(Genet),
                            data_input = subset(alphaPS.s, Temp != "Baseline" & Temp != "340"),
                            family_input = "gaussian", print_info = TRUE)
shangamevaluation <- draw(shanlm, select = c("s(Day)")) & theme_linedraw()
shangamevaluation
appraise(shanlm)
anova.gam(shanlm)
# Summarize observed richness
separated_rich <- alphaPS.s %>%
  group_by(Temp, Genet, Day) %>%
  summarize(Mean_Shan = mean(shannon, na.rm = TRUE),
            IQR_Shan = IQR(shannon, na.rm = TRUE), .groups = 'drop')
print(separated_rich) # Uncomment to display summary

########### 4.6. Microbiome Beta Diversity Analysis [49-62] ###################
#Analyzing microbiome beta diversity

ps.tissues2h2 <- subset_samples(ps.tissues2.p, Genet == "H2" & Temp != "Baseline")
ps.tissues2cc7 <- subset_samples(ps.tissues2.p, Genet == "CC7" & Temp != "Baseline")

alphaPSh2 <- psotu2veg(ps.tissues2h2)
alphaPS.sh2 <- pssd2veg(ps.tissues2h2)
alphaPScc7 <- psotu2veg(ps.tissues2cc7)
alphaPS.scc7 <- pssd2veg(ps.tissues2cc7)

# Beta dispersion for H2
dis <- vegdist(alphaPSh2, method = "bray")
mod <- betadisper(dis, as.factor(alphaPS.sh2$Temp))
anova(mod)
TukeyHSD(mod)
tH2df<-as.data.frame(TukeyHSD(mod)$group)
write.csv(tH2df, file.path(output_desktop_path, "H2_temperature_THSD_betadisper.csv"))

# Beta dispersion for CC7
dis2 <- vegdist(alphaPScc7, method = "bray")
mod2 <- betadisper(dis2, alphaPS.scc7$Temp)
anova(mod2)

# Adonis2 for H2
ps.tissues2h2_n34 <- subset_samples(ps.tissues2.p, Genet == "H2" & Temp != "Baseline" & Temp != "340")
alphaPSh2_n34 <- psotu2veg(ps.tissues2h2_n34)
alphaPS.sh2_n34 <- pssd2veg(ps.tissues2h2_n34)
vegan::adonis2(alphaPSh2_n34 ~ collection_date + Temp, data = alphaPS.sh2_n34, method = "bray", by = "margin")

# Adonis2 for CC7
vegan::adonis2(alphaPScc7 ~ collection_date + Temp, data = alphaPS.scc7, method = "bray", by = "margin")

# Pairwise Adonis for H2
braydish2 <- phyloseq::distance(ps.tissues2h2, method = "bray")
h2_bps <- subset(alphaPS.s, Genet == "H2" & Temp != "Baseline") # Assuming alphaPS.s has these variables
H2_temp_pairwiseAdonis<-pairwiseAdonis::pairwise.adonis2(braydish2 ~ Temp, data = h2_bps, strata = "collection_date")

# Pairwise Adonis for CC7
braydiscc7 <- phyloseq::distance(ps.tissues2cc7, method = "bray")
cc7_bps <- subset(alphaPS.s, Genet == "CC7" & Temp != "Baseline") # Assuming alphaPS.s has these variables
pairwiseAdonis::pairwise.adonis2(braydiscc7 ~ Temp, data = cc7_bps, strata = "collection_date")

# PCoA plots with contour lines for H2 and CC7
# CC7 PCoA
cc7ordibr <- ordinate((subset_samples(ps.tissues2.p_t, Genet == 'CC7')), method = "PCoA", distance = "bray")
CC7_rdo <- subset_samples(ps.tissues2.p_t, Genet == 'CC7') %>%
              dist_calc(dist = "bray") %>% ord_calc("PCoA") %>%
              ord_plot(fill = "Temp", color = "black", size = "Day", pch = 24) +
              scale_colour_manual(values = palette_blues, aesthetics = c("fill"), name = "Temp") +
              theme_linedraw() 
ggsave(file.path(output_figs_rep_n_path, 'cc7_size_line_ord.svg'), CC7_rdo, width = 6, height = 6, units = 'in')

# H2 PCoA
h2_rdo <- subset_samples(ps.tissues2.p_t, Genet == 'H2') %>%
             dist_calc(dist = "bray") %>% ord_calc("PCoA") %>%
             ord_plot(fill = "Temp", color = "black", size = "Day", pch = 23) +
             scale_colour_manual(values = palette_oranges, aesthetics = "fill", name = "Temp") +
             theme_linedraw()
ggsave(file.path(output_figs_rep_n_path, 'h2_size_line_ord.svg'), h2_rdo, width = 6, height = 6, units = 'in')

# Add contour lines to H2 PCoA
h2_rdo_data<-h2_rdo[["data"]]
data.loess <- loess(Day ~ MDS1 * MDS2, data = h2_rdo_data)
xgrid <-  seq(min(h2_rdo_data$MDS1), max(h2_rdo_data$MDS1), 0.01)
ygrid <-  seq(min(h2_rdo_data$MDS2), max(h2_rdo_data$MDS2), 0.01)
data.fit <-  expand.grid(MDS1 = xgrid, MDS2 = ygrid)
Daymatrix <-  predict(data.loess, newdata = data.fit)
contour(x = xgrid, y = ygrid, z = Daymatrix)
h2.mtrx <- melt(Daymatrix, id.vars = c("MDS1","MDS2"), measure.vars = "Day")
names(h2.mtrx) <- c("MDS1","MDS2","Day")
# Return data to numeric form   
h2.mtrx$MDS1 <- as.numeric(str_sub(h2.mtrx$MDS1, str_locate(h2.mtrx$MDS1, "=")[1,1] + 1))
h2.mtrx$MDS2 <- as.numeric(str_sub(h2.mtrx$MDS2, str_locate(h2.mtrx$MDS2, "=")[1,1] + 1))
background_lines1 <- list(
  stat_contour(h2.mtrx,
               mapping = aes(z = Day, color = after_stat(level))
  ),
  scale_color_viridis_b(name = "Day"),
  new_scale_color() # Reset the color scale for the points
)
h2_rdo_lines <- subset_samples(ps.tissues2.p_t, Genet == 'H2') %>%
  dist_calc(dist = "bray") %>%
  ord_calc("PCoA") %>%
  ord_plot( fill = "Temp",
            color = "black", # This 'black' will now correctly apply to point outlines
            size = "Day",
            pch = 23
  ) +
  scale_fill_manual(values = c("cornflowerblue", "yellow3", "orange", "red3","black"), name = "Temp") + # Use scale_fill_manual for pch=23
  theme_linedraw() + background_lines1 +
  # ggside layers...
  ggside::geom_xsideboxplot(aes(fill = Temp, y = Temp), orientation = "y") +
  ggside::geom_ysideboxplot(aes(fill = Temp, x = Temp), orientation = "x") +
  ggside::scale_xsidey_discrete(labels = NULL) +
  ggside::scale_ysidex_discrete(labels = NULL) +
  ggside::theme_ggside_void() 


cc7_rdo_data<-CC7_rdo[["data"]]
data.loess <- loess(Day ~ MDS1 * MDS2, data = cc7_rdo_data)
xgrid <-  seq(min(cc7_rdo_data$MDS1), max(cc7_rdo_data$MDS1), 0.01)
ygrid <-  seq(min(cc7_rdo_data$MDS2), max(cc7_rdo_data$MDS2), 0.01)
data.fit <-  expand.grid(MDS1 = xgrid, MDS2 = ygrid)
Daymatrix <-  predict(data.loess, newdata = data.fit)
contour(x = xgrid, y = ygrid, z = Daymatrix)
mtrx.melt <- melt(Daymatrix, id.vars = c("MDS1","MDS2"), measure.vars = "Day")
names(mtrx.melt) <- c("MDS1","MDS2","Day")
# Return data to numeric form   
mtrx.melt$MDS1 <- as.numeric(str_sub(mtrx.melt$MDS1, str_locate(mtrx.melt$MDS1, "=")[1,1] + 1))
mtrx.melt$MDS2 <- as.numeric(str_sub(mtrx.melt$MDS2, str_locate(mtrx.melt$MDS2, "=")[1,1] + 1))
background_lines <- list(
  stat_contour(mtrx.melt,
               mapping = aes(z = Day, color = after_stat(level))
  ),
  scale_color_viridis_b(name = "Day"),
  new_scale_color() # Reset the color scale for the points
)


CC7_rdo_lines<-subset_samples(ps.tissues2.p_t, Genet == 'CC7') %>%
  #tax_transform("identity", rank = "Family") %>%
  dist_calc(dist = "bray") %>%
  ord_calc("PCoA") %>%
  ord_plot(fill = "Temp",color = "black", size = "Day",pch=24)+
  # geom_point(aes(fill=Temp, size = "Day"),pch=21, size=5)+
  scale_colour_manual(values = c("cornflowerblue", "yellow3", "orange", "red3","black"), aesthetics = c("fill"), name = "Temp") +
  theme_linedraw() +background_lines
  ggside::geom_xsideboxplot(aes(fill = Temp, y = Temp), orientation = "y") +
  ggside::geom_ysideboxplot(aes(fill = Temp, x = Temp), orientation = "x") +
  ggside::scale_xsidey_discrete(labels = NULL) +
  ggside::scale_ysidex_discrete(labels = NULL) +
  ggside::theme_ggside_void() 




print(CC7_rdo_lines)
print(h2_rdo_lines)
# Combine alpha and beta diversity plots
alpha_and_beta <- plot_grid(h2_richness, cc7_richness, h2_rdo_lines, CC7_rdo_lines,
                            labels = c("a", "b", "c", "d"), rel_heights = c(1, 1.5))
ggsave(file.path(output_figs_rep_n_path, "alpha_and_beta_08_10.png"), alpha_and_beta, width = 11, height = 10, units = "in", dpi = 300)


############# 4.7. Core Microbiome Analysis and Specific ASV Trends [7, 63-108] ################
message("  - Performing core microbiome analysis and specific ASV trend analysis...")

# Core members identification
h2_ps2t.p <- subset_samples(ps.tissues2.p, Genet == "H2")
all.core.taxa.H2 <- core_members(subset_samples(h2_ps2t.p, Temp == "265" | Temp == "Baseline"), detection = 0, prevalence = 90 / 100)
common.taxa.H2 <- core_members(subset_samples(h2_ps2t.p, Temp != "340"), detection = 0.001, prevalence = 70 / 100)
h2_testing_asvs <- unique(c(all.core.taxa.H2, common.taxa.H2))

cc7_ps2t.p <- subset_samples(ps.tissues2.p, Genet == "CC7")
all.core.taxa.CC7 <- core_members(subset_samples(cc7_ps2t.p, Temp == "265" | Temp == "Baseline"), detection = 0, prevalence = 90 / 100)
common.taxa.CC7 <- core_members(subset_samples(cc7_ps2t.p, Temp != "340"), detection = 0.001, prevalence = 70 / 100)
cc7_testing_asvs <- unique(c(all.core.taxa.CC7, common.taxa.CC7))

all_common_and_core <- unique(c(cc7_testing_asvs, h2_testing_asvs))

# UpSet plot for core members
upset_core <- UpSetR::upset(fromList(list(COMMONCC7 = common.taxa.CC7, CORECC7 = all.core.taxa.CC7,
                                          COMMONH2 = common.taxa.H2, COREH2 = all.core.taxa.H2)))
# print(upset_core) # Uncomment to display plot

# Create core_data_frame
for_cc_extraction.ps <- subset_taxa(ps.tissues2.p, taxa_names(ps.tissues2.p) %in% all_common_and_core)
core_data_frame <- data.frame(tax_table(for_cc_extraction.ps))
core_data_frame$name <- row.names(core_data_frame)
core_data_frame$H2Core <- core_data_frame$name %in% all.core.taxa.H2
core_data_frame$CC7Core <- core_data_frame$name %in% all.core.taxa.CC7
core_data_frame$H2Common <- core_data_frame$name %in% common.taxa.H2
core_data_frame$CC7Common <- core_data_frame$name %in% common.taxa.CC7

CC7_mean_values <- numeric(nrow(core_data_frame))
for (i in 1:nrow(core_data_frame)) {
  current_name <- core_data_frame$name[i]
  ps_subset <- subset_taxa(ps.tissues2.p, taxa_names(ps.tissues2.p) == current_name)
  CC7_mean_values[i] <- mean(sample_sums(subset_samples(ps_subset, Genet == "CC7")))
}
core_data_frame$CC7Mean <- CC7_mean_values

H2_mean_values <- numeric(nrow(core_data_frame))
for (i in 1:nrow(core_data_frame)) {
  current_name <- core_data_frame$name[i]
  ps_subset <- subset_taxa(ps.tissues2.p, taxa_names(ps.tissues2.p) == current_name)
  H2_mean_values[i] <- mean(sample_sums(subset_samples(ps_subset, Genet == "H2")))
}
core_data_frame$H2Mean <- H2_mean_values
write.csv(core_data_frame, file.path(base_file_path, "extractedcore.csv"), row.names = FALSE)


########### Linear Models for H2 ASVs [69-72] #############
min(subset(H2_longformrare1,Abundance > 0)$Abundance)
H2_longformrare1$Abundance[H2_longformrare1$Abundance == 0] <- (3.608805e-05)/2
Fullanovadf_h2 <- as.data.frame(NULL)
temperaturesummaries <- as.data.frame(NULL)

for (i in h2_testing_asvs) {
  tryCatch({
    H2_temps_core <- subset(H2_longformrare1, ASV1 == i)
    tempy <- lm(log(Abundance) ~ as.factor(Temp) * as.numeric(collection_date),
                data = subset(H2_temps_core, Temp != "Baseline"))
    #plot(tempy)
    
    summary_tibble <- tidy(tempy)
    summary_tibble$r2 <- summary(tempy)$adj.r.squared
    summary_tibble$ASV <- paste0(i)
    summary_tibble$Genet <- "H2"
    summary_tibble$Temp <- "31.5C" # This Temp value seems to be a fixed label, not actual Temp
    temperaturesummaries <- rbind(temperaturesummaries, summary_tibble)
    
    
    pana <- tibble(anova(tempy))
    my_tibble_with_adj <- pana %>%
      mutate(adj = p.adjust(`Pr(>F)`, method = "BH", n = length(h2_testing_asvs)))
    my_tibble_with_adj$ASV <- paste0(i)
    my_tibble_with_adj$Genet <- "H2"
    my_tibble_with_adj$r2 <- summary(tempy)$adj.r.squared
    Fullanovadf_h2 <- rbind(Fullanovadf_h2, my_tibble_with_adj)
  }, error = function(e) { message(paste("Error with H2 ASV =", i, ":", e$message)) })
}
write.csv(Fullanovadf_h2, file.path(output_desktop_path, "H2_anova_lm_results_fac.csv"), row.names = FALSE)



############ Linear Models for CC7 ASVs [73-76] ###################
min(subset(CC7_longformrare1,Abundance > 0)$Abundance)
CC7_longformrare1$Abundance[CC7_longformrare1$Abundance == 0] <- (2.535047e-05)/2
Fullanovadf_cc7 <- as.data.frame(NULL)
for (i in cc7_testing_asvs) {
  tryCatch({
    CC7_temps_core <- subset(CC7_longformrare1, ASV1 == i)
    tempy <- lm(log(Abundance) ~ as.factor(Temp) * as.numeric(collection_date),
                data = subset(CC7_temps_core, Temp != "Baseline"))
    #plot(tempy)
    summary_tibble <- tidy(tempy)
    summary_tibble$r2 <- summary(tempy)$adj.r.squared
    summary_tibble$ASV <- paste0(i)
    summary_tibble$Genet <- "cc7"
    summary_tibble$Temp <- "31.5C" # Fixed label
    temperaturesummaries <- rbind(temperaturesummaries, summary_tibble)
    
    
    pana <- tibble(anova(tempy))
    my_tibble_with_adj <- pana %>%
      mutate(adj = p.adjust(`Pr(>F)`, method = "BH", n = length(cc7_testing_asvs)))
    my_tibble_with_adj$ASV <- paste0(i)
    my_tibble_with_adj$Genet <- "CC7"
    my_tibble_with_adj$r2 <- summary(tempy)$adj.r.squared
    Fullanovadf_cc7 <- rbind(Fullanovadf_cc7, my_tibble_with_adj)
  }, error = function(e) { message(paste("Error with CC7 ASV =", i, ":", e$message)) })
}
write.csv(Fullanovadf_cc7, file.path(output_desktop_path, "cc7_anova_lm_results.csv"), row.names = FALSE)





# Early heat impact (34C) core ASV analysis [8, 79-87, 107, 108]
ps.tissues2.p_14d <- subset_samples(ps.tissues2.p, collection_date != "31" & collection_date != "45" & collection_date != "59" & collection_date != "180")
ps_twoweek <- psmelt(ps.tissues2.p_14d)

# Reconstruct ps_twoweek_ct (used in 34C analysis and dunn_test_sets_fourtax.txt)
baseline_data <- subset(ps_twoweek, collection_date == "0")
baseline_265 <- baseline_data %>% mutate(Temp = "265")
baseline_290 <- baseline_data %>% mutate(Temp = "290")
baseline_315 <- baseline_data %>% mutate(Temp = "315")
baseline_340 <- baseline_data %>% mutate(Temp = "340")
ps_twoweek_ct <- rbind(ps_twoweek, baseline_265, baseline_290, baseline_315, baseline_340)
saveRDS(ps_twoweek_ct, file = file.path(output_desktop_path, "ps_twoweek_ct.rds"))

earlyCC7core <- core_members(subset_samples(ps.tissues2.p_14d, Genet == "CC7"), detection = 0, prevalence = 70 / 100)
length(earlyCC7core)
earlyH2core <- core_members(subset_samples(ps.tissues2.p_14d, Genet == "H2"), detection = 0, prevalence = 70 / 100)
length(earlyH2core)
ps_twoweek_ct
min(subset(ps_twoweek_ct,Abundance > 0)$Abundance)
ps_twoweek_ct$Abundance[ps_twoweek_ct$Abundance == 0] <- (2.730823e-05)/2
ps_twoweek_ct_34_26<-subset(ps_twoweek_ct, Temp == "265" | Temp == "340")
Fullanovadf_early_cc7 <- as.data.frame(NULL)
for (i in earlyCC7core) {
  tryCatch({
    CC7_temps_core <- subset(ps_twoweek_ct_34_26, OTU == i & Genet == "CC7")
    tempy <- lm(log(Abundance) ~ as.factor(Temp) * as.numeric(collection_date),
                data = subset(CC7_temps_core, Temp != "Baseline"))
    summary_tibble <- tidy(tempy)
    summary_tibble$r2 <- summary(tempy)$adj.r.squared
    summary_tibble$ASV <- paste0(i)
    summary_tibble$Genet <- "cc7"
    summary_tibble$Temp <- "34C" # Fixed label
    temperaturesummaries <- rbind(temperaturesummaries, summary_tibble)
    
    #plot(tempy)
    pana <- tibble(anova(tempy))
    my_tibble_with_adj <- pana %>%
      mutate(adj = p.adjust(`Pr(>F)`, method = "BH", n = length(earlyCC7core)))
    my_tibble_with_adj$ASV <- paste0(i)
    my_tibble_with_adj$Genet <- "CC7"
    my_tibble_with_adj$r2 <- summary(tempy)$adj.r.squared
    my_tibble_with_adj$Labs <- c("Temp", "Day", "Tempandday", "Resid")
    Fullanovadf_early_cc7 <- rbind(Fullanovadf_early_cc7, my_tibble_with_adj)
  }, error = function(e) { message(paste("Error with early CC7 ASV =", i, ":", e$message)) })
}
write.csv(Fullanovadf_early_cc7, file.path(output_desktop_path, "cc7_34C_anova_lm_results_fac.csv"), row.names = FALSE)

#EARLY H2 (34c)

Fullanovadf_early_h2 <- as.data.frame(NULL)
for (i in earlyH2core) {
  tryCatch({
    print(i)
    H2_temps_core <- subset(ps_twoweek_ct_34_26, OTU == i & Genet == "H2")
    tempy <- lm(log(Abundance) ~ as.factor(Temp) * as.numeric(collection_date),
                data = subset(H2_temps_core, Temp != "Baseline"))
    #plot(tempy)
    summary_tibble <- tidy(tempy)
    summary_tibble$r2 <- summary(tempy)$adj.r.squared
    summary_tibble$ASV <- paste0(i)
    summary_tibble$Genet <- "h2"
    summary_tibble$Temp <- "34C" # Fixed label
    temperaturesummaries <- rbind(temperaturesummaries, summary_tibble)
    pana <- tibble(anova(tempy))
    my_tibble_with_adj <- pana %>%
      mutate(adj = p.adjust(`Pr(>F)`, method = "BH", n = length(earlyH2core)))
    
    
    my_tibble_with_adj$ASV <- paste0(i)
    my_tibble_with_adj$Genet <- "h2"
    my_tibble_with_adj$r2 <- summary(tempy)$adj.r.squared
    my_tibble_with_adj$Labs <- c("Temp", "Day", "Tempandday", "Resid")
    Fullanovadf_early_h2 <- rbind(Fullanovadf_early_h2, my_tibble_with_adj)
  }, error = function(e) { message(paste("Error with early H2 ASV =", i, ":", e$message)) })
}
write.csv(Fullanovadf_early_h2, file.path(output_desktop_path, "H2_34C_anova_lm_results_fac.csv"), row.names = FALSE)
write.csv(temperaturesummaries, file.path(output_desktop_path, "temperaturesummaries_lm_results.csv"), row.names = FALSE)

############LOAD IN OF QUALITY CONTROLLED LM RESULTS##############
CC7315<-c("ASV4" , "ASV20","ASV24", "ASV27" , "ASV28", 
          "ASV44", "ASV57", "ASV65", "ASV73", "ASV16")
CC7315_down<-c("ASV4","ASV20","ASV28","ASV24","ASV57","ASV73"
               ,"ASV65","ASV27","ASV44","ASV16")
H2315<-c("ASV7","ASV15","ASV16" ,"ASV20"
         ,"ASV24" ,"ASV28" ,"ASV37","ASV41","ASV49","ASV51"
         ,"ASV57","ASV73","ASV10","ASV11","ASV65","ASV67")
H2315_down<-c("ASV15","ASV16","ASV20","ASV24","ASV28","ASV37",
              "ASV41","ASV49","ASV51","ASV57","ASV73", "ASV65")
H2315_up<-c("ASV7","ASV10","ASV11","ASV67")

CC7_3402<-c("ASV4", "ASV5","ASV6", "ASV8", "ASV10", "ASV13", "ASV15"
            , "ASV17", "ASV20", "ASV27", "ASV28", "ASV29", "ASV30", "ASV37",
            "ASV57", "ASV63", "ASV64", "ASV65", "ASV72", "ASV73", "ASV76")
CC7340_down<-c("ASV20","ASV37","ASV57","ASV73","ASV65","ASV30","ASV15",
               "ASV4","ASV5","ASV8","ASV10","ASV64","ASV76","ASV27","ASV28")
CC7340_up<-c("ASV17","ASV29", "ASV63","ASV6","ASV13","ASV72")

H2_3402<-c("ASV5","ASV9", "ASV14", "ASV17", "ASV20", "ASV26", "ASV28", "ASV29",  
           "ASV30", "ASV33", "ASV34",  "ASV37", "ASV46", 
           "ASV47", "ASV57",  "ASV63", "ASV65", "ASV67", "ASV69", "ASV70", "ASV73", "ASV82", "ASV131")
H2340_down<-c("ASV5","ASV14","ASV20","ASV28","ASV57","ASV73","ASV65","ASV30",
              "ASV34","ASV47","ASV26","ASV131","ASV37","ASV63","ASV82")
H2340_up<-c("ASV17","ASV9","ASV29","ASV33","ASV46","ASV67",
            "ASV69","ASV70")

core.and.common<-unique(c(h2_testing_asvs,cc7_testing_asvs))
H2340_down_cc<-subset(H2340_down, H2340_down %in% core.and.common)
H2340_up_cc<-subset(H2340_up, H2340_up %in% core.and.common)
CC7340_down_cc<-subset(CC7340_down, CC7340_down %in% core.and.common)
CC7340_up_cc<-subset(CC7340_up, CC7340_up %in% core.and.common)

#Overlapping responses in 34C
response340upset<-UpSetR::upset(fromList(list(CC7340_up = CC7340_up,CC7340_down = CC7340_down,H2340_up = H2340_up,H2340_down = H2340_down)))
#This includes those that were tested and had nonsignificant responses
UpSetR::upset(fromList(list(CC7340_up = CC7340_up,CC7340_down = CC7340_down,H2340_up = H2340_up,H2340_down = H2340_down, testingasvs=unique(c(h2_testing_asvs,cc7_testing_asvs)))))

response315upset<-UpSetR::upset(fromList(list(CC7315_down = CC7315_down,H2315_down = H2315_down,H2315_up = H2315_up)))
overlapofallgroups<-UpSetR::upset(fromList(list(CC7315_down = CC7315_down,H2315_down = H2315_down,H2315_up = H2315_up,CC7340_up = CC7340_up,CC7340_down = CC7340_down,H2340_up = H2340_up,H2340_down = H2340_down)), nsets = 7)

#These are tested  that are not in the early core
UpSetR::upset(fromList(list(cc7_testing_asvs = cc7_testing_asvs,earlyCC7core = earlyCC7core, CC7340 = CC73402)))
subset(cc7_testing_asvs, !(cc7_testing_asvs %in% earlyCC7core))
#[1] "ASV55"

subset(h2_testing_asvs, !(h2_testing_asvs %in% earlyH2core))
#[1] "ASV49" "ASV10"

str(core_data_frame)
core_data_frame$cc7ltdown <- core_data_frame$name %in% CC7315_down
core_data_frame$h2ltdown <- core_data_frame$name %in% H2315_down
core_data_frame$h2ltup <- core_data_frame$name %in% H2315_up
core_data_frame$cc7stdown <- core_data_frame$name %in% CC7340_down
core_data_frame$cc7stup   <- core_data_frame$name %in% CC7340_up
core_data_frame$h2stdown  <- core_data_frame$name %in% H2340_down
core_data_frame$h2stup  <- core_data_frame$name %in% H2340_up

core_data_frame <- core_data_frame %>%
  mutate(
    # Create the new column for the 340 condition
    H2_315_dir = case_when(
      h2ltdown   == TRUE ~ "down",
      h2ltup == TRUE ~ "up",
      TRUE                ~ "not significant" ),
    # Create the new column for the 315 condition
    CC7_315_dir = case_when(
      cc7ltdown   == TRUE ~ "down",
      TRUE                ~ "not significant"),
    H2_340_dir = case_when(
      h2stdown   == TRUE ~ "down",
      h2stup == TRUE ~ "up",
      TRUE                ~ "not significant" ),
    CC7_340_dir = case_when(
      cc7stdown   == TRUE ~ "down",
      cc7stup == TRUE ~ "up",
      TRUE                ~ "not significant" )
    
  )

core_data_frame <- core_data_frame %>%
  mutate(
    # Create the new column for the 340 condition
    ChronicCond = case_when(
      H2_315_dir   == "down" & CC7_315_dir == "down" ~ "alldown",
      H2_315_dir   == "down" | CC7_315_dir == "down" ~ "down",
      H2_315_dir   == "up"  ~ "up",
      TRUE                ~ "not significant" ),
    # Create the new column for the 315 condition
    AcuteCond = case_when(
      H2_340_dir   == "down" & CC7_340_dir == "down" ~ "alldown",
      H2_340_dir   == "down" | CC7_340_dir == "down" ~ "down",
      H2_340_dir   == "up" & CC7_340_dir == "up" ~ "upall",
      H2_340_dir   == "up" | CC7_340_dir == "up" ~ "up",
      TRUE                ~ "not significant" ))
    
#####################################

write.csv(core_data_frame, file.path(output_desktop_path, "core_data_frame.csv"), row.names = FALSE)
####################################
# Plot: H2 Unique ASVs linear models
h2uniques<-unique(c(H2315_down, H2315_up))
H2_longformrare1$label <- paste0(H2_longformrare1$Order, " ", H2_longformrare1$ASV1)
H2_unique_lms <- ggplot(subset(H2_longformrare1, ASV1 %in% h2uniques),
                        aes(x = collection_date, y = log(Abundance + 0.001), color = subject)) +
  scale_color_manual(values = c("skyblue1", "cadetblue4", "darkblue", "grey")) +
  geom_point() + geom_smooth(method = "lm") +
  xlab("Day") + ylab("Abundance (log)") +
  facet_wrap(~label, ncol = 3) + theme_minimal()
print(H2_unique_lms) # Uncomment to display plot

# Plot: CC7 Unique ASVs linear models
CC7315_down
CC7_longformrare1$label <- paste0(CC7_longformrare1$Order, " ", CC7_longformrare1$ASV1)
CC7_unique_lms <- ggplot(subset(CC7_longformrare1, ASV1 %in% CC7315_down),
                         aes(x = collection_date, y = log(Abundance + 0.001), color = subject)) +
  xlab("Day") + ylab("Abundance (log)") +
  scale_color_manual(values = c("bisque3", "coral", "coral4", "grey")) +
  geom_point() + geom_smooth(method = "lm") +
  facet_wrap(~label) + theme_minimal()
print(CC7_unique_lms) # Uncomment to display plot

# Combine H2 and CC7 unique ASV plots
chronic_lms<-plot_grid(H2_unique_lms, CC7_unique_lms, ncol = 1, rel_heights = c(1, .8), labels = c('a','b')) # Uncomment to display plot
ggsave2("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/chronic_linear_model.png", chronic_lms, width = 6, height = 12, units = 'in')
####################################
######### 4.8 Local maxima definition ###################

Localmax_H2chron<-H2_longformrare1%>%
  filter(ASV1 %in% h2uniques) %>%
  group_by(OTU, ASV1, collection_date, Genet,Temp)%>%
  summarise(mean = mean(Abundance), se = se_test(Abundance), num = n())
Localmax_H2chron$ASVday<-paste0(Localmax_H2chron$ASV1,Localmax_H2chron$collection_date)
Localmax_H2chron_265<-subset(Localmax_H2chron, Temp == '265')
Localmax_H2chron_based<-left_join(Localmax_H2chron,Localmax_H2chron_265,by ='ASVday', copy = TRUE)
Localmax_H2chron_based$lower<-Localmax_H2chron_based$mean.x-Localmax_H2chron_based$se.x
Localmax_H2chron_based$upper<-Localmax_H2chron_based$mean.x+Localmax_H2chron_based$se.x
Localmax_H2chron_based$lower_r<-Localmax_H2chron_based$lower/Localmax_H2chron_based$mean.y
Localmax_H2chron_based$upper_r<-Localmax_H2chron_based$upper/Localmax_H2chron_based$mean.y
Localmax_H2chron_based$mean_r<-Localmax_H2chron_based$mean.x/Localmax_H2chron_based$mean.y

Localmax_H2chron_basedlong <- Localmax_H2chron_based %>%
  pivot_longer(
    cols = c('lower_r','upper_r','mean_r'),
    names_to = "Stat",
    names_prefix = "Relative",
    values_to = "Proportion")
Localmax_H2chron_basedlong$negative<-Localmax_H2chron_basedlong$Proportion < 1
Localmax_H2chron_basedlong$statnum<-as.factor(Localmax_H2chron_basedlong$Stat)
levels(Localmax_H2chron_basedlong$statnum)<-c(0.9, 0.5, 0.3)
Localmax_H2chron_basedlong$statnum<-as.character(Localmax_H2chron_basedlong$statnum)
Localmax_H2chron_basedlong$statnum<-as.numeric(Localmax_H2chron_basedlong$statnum)

H2_chronic_change<-ggplot(subset(Localmax_H2chron_basedlong, Temp.x != "Baseline"), aes(collection_date.x,Temp.x, size = Proportion, color = negative))+
  geom_point(aes(alpha = statnum))+facet_wrap(~ASV1.x)+theme_linedraw()+
  ggtitle("H2 Chronic Taxa relative to baseline")+
  xlab("Day")+ylab("H2 temperature group")+theme_linedraw()+guides(color='none', alpha='none')

####################################
Localmax_CC7chron<-CC7_longformrare1%>%
  filter(ASV1 %in% CC7315) %>%
  group_by(OTU, ASV1, collection_date, Genet,Temp)%>%
  summarise(mean = mean(Abundance), se = se_test(Abundance), num = n())
Localmax_CC7chron$ASVday<-paste0(Localmax_CC7chron$ASV1,Localmax_CC7chron$collection_date)
Localmax_CC7chron_265<-subset(Localmax_CC7chron, Temp == '265')
Localmax_CC7chron_based<-left_join(Localmax_CC7chron,Localmax_CC7chron_265,by ='ASVday', copy = TRUE)
Localmax_CC7chron_based$lower<-Localmax_CC7chron_based$mean.x-Localmax_CC7chron_based$se.x
Localmax_CC7chron_based$upper<-Localmax_CC7chron_based$mean.x+Localmax_CC7chron_based$se.x
Localmax_CC7chron_based$lower_r<-Localmax_CC7chron_based$lower/Localmax_CC7chron_based$mean.y
Localmax_CC7chron_based$upper_r<-Localmax_CC7chron_based$upper/Localmax_CC7chron_based$mean.y
Localmax_CC7chron_based$mean_r<-Localmax_CC7chron_based$mean.x/Localmax_CC7chron_based$mean.y

Localmax_CC7chron_basedlong <- Localmax_CC7chron_based %>%
  pivot_longer(
    cols = c('lower_r','upper_r','mean_r'),
    names_to = "Stat",
    names_prefix = "Relative",
    values_to = "Proportion")
Localmax_CC7chron_basedlong$Proportion[Localmax_CC7chron_basedlong$Proportion >50]<-50
Localmax_CC7chron_basedlong$negative<-Localmax_CC7chron_basedlong$Proportion < 1
Localmax_CC7chron_basedlong$statnum<-as.factor(Localmax_CC7chron_basedlong$Stat)
levels(Localmax_CC7chron_basedlong$statnum)<-c(0.9, 0.5, 0.3)
Localmax_CC7chron_basedlong$statnum<-as.character(Localmax_CC7chron_basedlong$statnum)
Localmax_CC7chron_basedlong$statnum<-as.numeric(Localmax_CC7chron_basedlong$statnum)
library(ggpubr)
CC7_chronic_change<-ggplot(subset(Localmax_CC7chron_basedlong, Temp.x != "Baseline"), aes(collection_date.x,Temp.x, size = Proportion, color = negative))+geom_point(aes(alpha = statnum))+facet_wrap(~ASV1.x)+
  ggtitle("CC7 Chronic Taxa relative to baseline")+
  xlab(NULL)+ylab("CC7 temperature group")+theme_linedraw()+guides(color='none', alpha='none')
chronic_models_ratios<-plot_grid(CC7_chronic_change,
          H2_chronic_change,
          ncol=1, rel_heights = c(0.7,1))
ggsave2("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/chronic_models_ratios.png", chronic_models_ratios, width = 6, height = 6, units = 'in')
####################################
pstissues2.p_6D<-prune_taxa(c("ASV20","ASV65" ,"ASV24", "ASV16","ASV73","ASV28","ASV57"),pstissues2.p)
summary(sample_sums(pstissues2.p_6D))
se_test(sample_sums(pstissues2.p_6D))
####################################
#reload pstwoweekct w zeros
ps_twoweek <- readRDS("C:/Users/kmmuf/Desktop/Aiptasia2Mo/ps_twoweek_ct.rds")

# Dunn's Test for specific ASVs (conserved four)  [107, 108]
dunndunn <- NULL
kruskalsCC7<-as.data.frame(NULL)

for (i in CC7315) {print(i)
  tryCatch({CC7_dunn_data <- subset(ps_twoweek, OTU == i & Temp != "340"& Temp != "290" & Temp != "Baseline" & Genet == "CC7" & collection_date == "17")
CC7_dunn_data$Abd2 <- log(CC7_dunn_data$Abundance+0.000001)
currentkw<-kruskal_test(CC7_dunn_data,CC7_dunn_data$Abd2 ~ CC7_dunn_data$Temp) 
currentkw$ASV<-paste0(i)
currentkw$Genet<-"CC7"
currentkw$TP<-"2 wk"
kruskalsCC7<-rbind(kruskalsCC7,currentkw)
}, error = function(e) { message(paste("Error with Dunn test for ASV =", i, ":", e$message)) })

  }
#By two weeks,ASV57, ASV65,ASV73 ,ASV28 ,ASV20,ASV27
kruskalsCC7

for (i in CC7315_down) {
  tryCatch({print(i)
    CC7_dunn_data <- subset(ps_twoweek, OTU == i & Temp != "340" & Temp != "290" & Temp != "Baseline" & Genet == "CC7" & collection_date == "10")
    CC7_dunn_data$Abd2 <- log(CC7_dunn_data$Abundance+0.000001)
    currentkw<-kruskal_test(CC7_dunn_data,CC7_dunn_data$Abd2 ~ CC7_dunn_data$Temp) 
    currentkw$ASV<-paste0(i)
    currentkw$Genet<-"CC7"
    currentkw$TP<-"1 wk"
    kruskalsCC7<-rbind(kruskalsCC7,currentkw)  }, error = function(e) { message(paste("Error with kw test for ASV =", i, ":", e$message)) })
}
#315 is distinct by one week for asv73, for two weeks ASV20,ASV28,ASV57,ASV65 ,ASV73 
#by 14 days all sig 
kruskalsCC7$padj<-p.adjust(kruskalsCC7$p, method = "BH", 20)
write.csv(kruskalsCC7, "~/315v265CC7_KW.csv")
# .y.                    n statistic    df        p method         ASV   Genet TP       padj
# <chr>              <int>     <dbl> <int>    <dbl> <chr>          <chr> <chr> <chr>   <dbl>
#   1 CC7_dunn_data$Abd2    17     10.7      1 0.00107  Kruskal-Wallis ASV20 CC7   2 wk  0.00535
# 2 CC7_dunn_data$Abd2    17      8.33     1 0.00389  Kruskal-Wallis ASV28 CC7   2 wk  0.0156 
# 3 CC7_dunn_data$Abd2    17     12.0      1 0.000528 Kruskal-Wallis ASV57 CC7   2 wk  0.00352
# 4 CC7_dunn_data$Abd2    17     12.1      1 0.000491 Kruskal-Wallis ASV65 CC7   2 wk  0.00352
# 5 CC7_dunn_data$Abd2    17     12.3      1 0.000453 Kruskal-Wallis ASV73 CC7   2 wk  0.00352
# 6 CC7_dunn_data$Abd2    18      6.79     1 0.00919  Kruskal-Wallis ASV73 CC7   1 wk  0.0306 

kruskalsH2<-NULL
for (i in unique(c(H2315_down, H2315_up))) {print(i)
  tryCatch({H2_dunn_data <- subset(ps_twoweek, OTU == i & Temp != "340" & Temp != "290" & Temp != "Baseline" & Genet == "H2" & collection_date == "10")
  H2_dunn_data$Abd2 <- log(H2_dunn_data$Abundance+0.000001)
  currentkw<-kruskal_test(H2_dunn_data,H2_dunn_data$Abd2 ~ H2_dunn_data$Temp) 
  currentkw$ASV<-paste0(i)
  currentkw$Genet<-"H2"
  currentkw$TP<-"1 wk"
  kruskalsH2<-rbind(kruskalsH2,currentkw)  }, error = function(e) { message(paste("Error with Dunn test for ASV =", i, ":", e$message)) })
}

for (i in unique(c(H2315_down, H2315_up))) {print(i)
  tryCatch({H2_dunn_data <- subset(ps_twoweek, OTU == i & Temp != "340" & Temp != "290" & Temp != "Baseline" & Genet == "H2" & collection_date == "17")
  H2_dunn_data$Abd2 <- log(H2_dunn_data$Abundance+0.000001)
  currentkw<-kruskal_test(H2_dunn_data,H2_dunn_data$Abd2 ~ H2_dunn_data$Temp) 
  currentkw$ASV<-paste0(i)
  currentkw$Genet<-"H2"
  currentkw$TP<-"2 wk"
  kruskalsH2<-rbind(kruskalsH2,currentkw)  }, error = function(e) { message(paste("Error with Dunn test for ASV =", i, ":", e$message)) })
}
kruskalsH2$padj<-p.adjust(kruskalsH2$p, method = "BH")
write.csv(kruskalsH2, "~/315v265H2_KW.csv")

#In H2 ASV20 ,ASV41, ASV49,ASV73 are all significant by week 1
#By week2: ASV49, ASV51, ASV57, ASV73, ASV65
#  1 H2_dunn_data$Abd2    18      8.24     1 0.00411  Kruskal-Wallis ASV20 H2    1 wk  0.0216 
# 2 H2_dunn_data$Abd2    18      7.74     1 0.00541  Kruskal-Wallis ASV41 H2    1 wk  0.0216 
# 3 H2_dunn_data$Abd2    18     14.6      1 0.000133 Kruskal-Wallis ASV49 H2    1 wk  0.00426
# 4 H2_dunn_data$Abd2    18      6.36     1 0.0117   Kruskal-Wallis ASV73 H2    1 wk  0.0315 
# 5 H2_dunn_data$Abd2    18     10.4      1 0.00124  Kruskal-Wallis ASV10 H2    1 wk  0.0132 
# 6 H2_dunn_data$Abd2    18      9.83     1 0.00172  Kruskal-Wallis ASV11 H2    1 wk  0.0138 
# 7 H2_dunn_data$Abd2    18      6.33     1 0.0118   Kruskal-Wallis ASV67 H2    1 wk  0.0315 
# 8 H2_dunn_data$Abd2    18     12.2      1 0.000483 Kruskal-Wallis ASV49 H2    2 wk  0.00773
# 9 H2_dunn_data$Abd2    18      6.79     1 0.00919  Kruskal-Wallis ASV51 H2    2 wk  0.0294 
# 10 H2_dunn_data$Abd2    18      7.74     1 0.00541  Kruskal-Wallis ASV57 H2    2 wk  0.0216 
# 11 H2_dunn_data$Abd2    18      9.32     1 0.00227  Kruskal-Wallis ASV73 H2    2 wk  0.0145 
# 12 H2_dunn_data$Abd2    18      7.09     1 0.00775  Kruskal-Wallis ASV65 H2    2 wk  0.0276 
write.csv(kruskalsCC7, "C:/Users/kmmuf/Desktop/Aiptasia2Mo/repeatkruskals.csv")

logfoldchangeset<- ps_twoweek %>%
  filter(OTU %in% LISTYLIST) %>%
  group_by(OTU, Temp, collection_date, Genet) %>%
  summarise(mean = mean(Abundance))


logfoldchangesetshort<-pivot_wider(logfoldchangeset,  names_from = Temp,
                                   names_glue = NULL,
                                   names_sort = FALSE,
                                   names_vary = "fastest",
                                   names_expand = FALSE,
                                   names_repair = "check_unique",
                                   values_from = mean)

logfoldchangesetshort$LFC315<-log2(logfoldchangesetshort$`315`/logfoldchangesetshort$`265`)
logfoldchangesetshort$LFC340<-log2(logfoldchangesetshort$`340`/logfoldchangesetshort$`265`)
logfoldchangesetshort$LFC290<-log2(logfoldchangesetshort$`290`/logfoldchangesetshort$`265`)
logfoldchangesetshort<-logfoldchangesetshort[,c(1:3,9:11)]
logfoldchangesetlong <- logfoldchangesetshort %>%
  pivot_longer(
    cols = starts_with("LFC"),
    names_to = "Condition",
    names_prefix = "LFC",
    values_to = "LogFoldChange")
logfoldchangesetlong$negative<-logfoldchangesetlong$LogFoldChange > 0

logfoldchangemeans<-ggplot(logfoldchangesetlong, aes(as.numeric(collection_date), LogFoldChange, color = Condition))+
  geom_point()+geom_vline(xintercept = 3, color = "black")+geom_hline(yintercept = 0, color = "cadetblue") +scale_color_manual(values = temppall[-1])+facet_grid(~Genet~OTU)+xlab("Experimental day (ramp concludes at day 3)")+
  ylab("Relative abundance logfold change from baseline temperature (0)")+theme_linedraw()


Significantasvs <- c("ASV57", "ASV73", "ASV65", "ASV20")

for (i in Significantasvs) {
  tryCatch({
    # CC7
    CC7_dunn_data <- subset(ps_twoweek, OTU == i & Temp != "340" & Temp != "Baseline" & Genet == "CC7" & collection_date == "17")
    CC7_dunn_data$Abd2 <- log(CC7_dunn_data$Abundance+0.000001)
    kruskal.test(CC7_dunn_data$Abd2 ~ CC7_dunn_data$Temp)
    dunnies_cc7 <- dunn_test(CC7_dunn_data, Abd2 ~ Temp, p.adjust.method = "BH", detailed = TRUE)
    dunnies_cc7$asv <- paste0(i)
    dunnies_cc7$gen <- "CC7"
    dunnies_cc7$WK <- "wk2"
    dunndunn <- rbind(dunndunn, dunnies_cc7)
    CC7_dunn_data <- subset(ps_twoweek, OTU == i & Temp != "340" & Temp != "Baseline" & Genet == "CC7" & collection_date == "10")
    CC7_dunn_data$Abd2 <- log(CC7_dunn_data$Abundance+0.000001)
    kruskal.test(CC7_dunn_data$Abd2 ~ CC7_dunn_data$Temp)
    dunnies_cc7 <- dunn_test(CC7_dunn_data, Abd2 ~ Temp,p.adjust.method = "BH", detailed = TRUE)
    dunnies_cc7$asv <- paste0(i)
    dunnies_cc7$gen <- "CC7"
    dunnies_cc7$WK <- "wk1"
    dunndunn <- rbind(dunndunn, dunnies_cc7)
    # H2
    H2_dunn_data <- subset(ps_twoweek, OTU == i & Temp != "340" & Temp != "Baseline" & Genet == "H2" & collection_date == "17")
    H2_dunn_data$Abd2 <- log(H2_dunn_data$Abundance+0.000001)
    kruskal.test(H2_dunn_data$Abd2 ~ H2_dunn_data$Temp)
    dunnies_h2 <- dunn_test(H2_dunn_data, Abd2 ~ Temp,p.adjust.method = "BH", detailed = TRUE)
    dunnies_h2$asv <- paste0(i)
    dunnies_h2$gen <- "H2"
    dunnies_h2$WK <- "wk2"
    dunndunn <- rbind(dunndunn, dunnies_h2)
    H2_dunn_data <- subset(ps_twoweek, OTU == i & Temp != "340" & Temp != "Baseline" & Genet == "H2" & collection_date == "10")
    H2_dunn_data$Abd2 <- log(H2_dunn_data$Abundance+0.000001)
    kruskal.test(H2_dunn_data$Abd2 ~ H2_dunn_data$Temp)
    dunnies_h2 <- dunn_test(H2_dunn_data, Abd2 ~ Temp, p.adjust.method = "BH",detailed = TRUE)
    dunnies_h2$asv <- paste0(i)
    dunnies_h2$gen <- "H2"
    dunnies_h2$WK <- "wk1"
    dunndunn <- rbind(dunndunn, dunnies_h2)
    H2_dunn_data <- subset(ps_twoweek, OTU == i &  Temp != "Baseline" & Genet == "H2" & collection_date == "6")
    H2_dunn_data$Abd2 <- log(H2_dunn_data$Abundance+0.000001)
    kruskal.test(H2_dunn_data$Abd2 ~ H2_dunn_data$Temp)
    dunnies_h2 <- dunn_test(H2_dunn_data, Abd2 ~ Temp, p.adjust.method = "BH",detailed = TRUE)
    dunnies_h2$asv <- paste0(i)
    dunnies_h2$gen <- "H2"
    dunnies_h2$WK <- "wk1"
    dunndunn <- rbind(dunndunn, dunnies_h2)
  }, error = function(e) { message(paste("Error with Dunn test for ASV =", i, ":", e$message)) })
}

View(dunndunn) # Uncomment to display Dunn's test results
write.csv(dunndunn, file.path(output_desktop_path, "two_week_pairwise_comparisons.csv"))

#Comparisons for day zero and 3
stkw<-as.data.frame(NULL)
for (i in LISTYLIST) {print(i)
  tryCatch({H2_dunn_data <- subset(ps_twoweek, OTU == i &  Temp != "Baseline" & Genet == "H2" & collection_date == "6")
  H2_dunn_data$Abd2 <- log(H2_dunn_data$Abundance+0.000001)
  currentkw<-kruskal_test(H2_dunn_data,H2_dunn_data$Abd2 ~ H2_dunn_data$Temp) 
  currentkw$ASV<-paste0(i)
  currentkw$Genet<-"H2"
  currentkw$TP<-"3 D"
  currentkw$padj<-p.adjust(currentkw$p, method = "BH", 20)
  stkw<-rbind(stkw,currentkw)
  
  H2_dunn_data <- subset(ps_twoweek, OTU == i &  Temp != "Baseline" & Genet == "H2" & collection_date == "3")
  H2_dunn_data$Abd2 <- log(H2_dunn_data$Abundance+0.000001)
  currentkw<-kruskal_test(H2_dunn_data,H2_dunn_data$Abd2 ~ H2_dunn_data$Temp) 
  currentkw$ASV<-paste0(i)
  currentkw$Genet<-"H2"
  currentkw$TP<-"0 d"
  currentkw$padj<-p.adjust(currentkw$p, method = "BH", 20)
  stkw<-rbind(stkw,currentkw)
  
  H2_dunn_data <- subset(ps_twoweek, OTU == i &  Temp != "Baseline" & Genet == "CC7" & collection_date == "6")
  H2_dunn_data$Abd2 <- log(H2_dunn_data$Abundance+0.000001)
  currentkw<-kruskal_test(H2_dunn_data,H2_dunn_data$Abd2 ~ H2_dunn_data$Temp) 
  currentkw$ASV<-paste0(i)
  currentkw$Genet<-"CC7"
  currentkw$TP<-"3 D"
  currentkw$padj<-p.adjust(currentkw$p, method = "BH", 20)
  stkw<-rbind(stkw,currentkw)
  
  H2_dunn_data <- subset(ps_twoweek, OTU == i &  Temp != "Baseline" & Genet == "CC7" & collection_date == "3")
  H2_dunn_data$Abd2 <- log(H2_dunn_data$Abundance+0.000001)
  currentkw<-kruskal_test(H2_dunn_data,H2_dunn_data$Abd2 ~ H2_dunn_data$Temp) 
  currentkw$ASV<-paste0(i)
  currentkw$Genet<-"CC7"
  currentkw$TP<-"0 d"
  currentkw$padj<-p.adjust(currentkw$p, method = "BH", 20)
  stkw<-rbind(stkw,currentkw)
  }, error = function(e) { message(paste("Error with Dunn test for ASV =", i, ":", e$message)) })
}
write.csv(stkw, file.path(output_desktop_path, "short_tp_kw.csv"))

THREEDAY<-as.data.frame(NULL)
for (i in LISTYLIST) {
  tryCatch({
    # CC7
    CC7_dunn_data <- subset(ps_twoweek, OTU == i &  Temp != "Baseline" & Genet == "CC7" & collection_date == "6")
    CC7_dunn_data$Abd2 <- log(CC7_dunn_data$Abundance+0.000001)
    dunnies_cc7 <- dunn_test(CC7_dunn_data, Abd2 ~ Temp, p.adjust.method = "BH", detailed = TRUE)
    dunnies_cc7$asv <- paste0(i)
    dunnies_cc7$gen <- "CC7"
    dunnies_cc7$WK <- "3 D"
    THREEDAY <- rbind(THREEDAY, dunnies_cc7)
    H2_dunn_data <- subset(ps_twoweek, OTU == i & Temp != "Baseline" & Genet == "H2" & collection_date == "6")
    H2_dunn_data$Abd2 <- log(H2_dunn_data$Abundance+0.000001)
    dunnies_H2 <- dunn_test(H2_dunn_data, Abd2 ~ Temp,p.adjust.method = "BH", detailed = TRUE)
    dunnies_H2$asv <- paste0(i)
    dunnies_H2$gen <- "H2"
    dunnies_H2$WK <- "3 D"
    THREEDAY <- rbind(THREEDAY, dunnies_H2)    # H2
    

  }, error = function(e) { message(paste("Error with Dunn test for ASV =", i, ":", e$message)) })
}

write.csv(THREEDAY, file.path(output_desktop_path, "short_tp_dunn.csv"))



# Microbiome trend plots for selected ASVs [88-106]
testimage2 <- subset(psmelt(ps_tissues2), OTU %in% H2315 | OTU %in% CC7315 | OTU %in% H2_3402 | OTU %in% CC7_3402)
testimage2$collection_date <- as.numeric(testimage2$collection_date)
testimage2 <- subset(testimage2, Temp != "Baseline")

# Plot: Large grid of all selected ASV trends (may be very large)
toobig <- ggplot(testimage2, aes(x = collection_date, y = log(Abundance + 0.001), color = Temp, shape = Genet)) +
  geom_point() + geom_smooth(method = "lm") +
  scale_color_manual(values = c("green", "yellow", "orange", "red", "grey")) + theme_linedraw() + facet_grid(~OTU ~ Genet)
ggsave(file.path(output_desktop_path, "toobig.png"), toobig, width = 4, height = 30, units = "in")

# Plot: Five downward trending ASVs
testimage3 <- subset(psmelt(ps_tissues2.p), OTU %in% c("ASV57", "ASV73", "ASV65", "ASV20", "ASV28"))
testimage3$collection_date <- as.numeric(testimage3$collection_date)
min(subset(testimage3,Abundance > 0)$Abundance)
testimage3$Abundance[testimage3$Abundance == 0] <- (1e-05)/2

FIVE_DOWNWARD <- ggplot(testimage3, aes(x = collection_date, y = Abundance, color = Temp, shape = Genet)) +
  geom_jitter(alpha = 0.4) + geom_smooth(method = "lm") +
  scale_color_manual(values = temppall) + scale_y_log10(limits = c(1e-6, 1e-1))+
  xlab(NULL) + theme_minimal() + theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )+ facet_grid(~OTU ~ Genet)
ggsave(file.path(output_desktop_path, "FIVE_DOWNWARD.png"), FIVE_DOWNWARD, width = 4, height = 8, units = "in")


# Calculate slopes and intercepts for selected ASVs by Temp and Genet
COMBINEDSLOPES <- NULL
for (i in Significantasvs) { # LISTYLIST from Dunn's test, which includes ASV20, ASV57, ASV73, ASV65
  tryCatch({
    # H2 - 26.5C
    H2_temps_core2 <- subset(H2_longformrare1, ASV1 == i & Temp == "265")
    tempy <- lm(log(Abundance+0.0001) ~ as.numeric(collection_date), data = H2_temps_core2)
    my_tibble_with_adj <- tidy(tempy) %>% mutate(Gen = "H2", temp = "26.5c", ASV = i)
    COMBINEDSLOPES <- rbind(COMBINEDSLOPES, my_tibble_with_adj)
    
    # H2 - 29C
    H2_temps_core2 <- subset(H2_longformrare1, ASV1 == i & Temp == "290")
    tempy <- lm(log(Abundance+0.0001) ~ as.numeric(collection_date), data = H2_temps_core2)
    my_tibble_with_adj <- tidy(tempy) %>% mutate(Gen = "H2", temp = "29c", ASV = i)
    COMBINEDSLOPES <- rbind(COMBINEDSLOPES, my_tibble_with_adj)
    
    # H2 - 31.5C
    H2_temps_core2 <- subset(H2_longformrare1, ASV1 == i & Temp == "315")
    tempy <- lm(log(Abundance+0.0001) ~ as.numeric(collection_date), data = H2_temps_core2)
    my_tibble_with_adj <- tidy(tempy) %>% mutate(Gen = "H2", temp = "31.5c", ASV = i)
    COMBINEDSLOPES <- rbind(COMBINEDSLOPES, my_tibble_with_adj)
    
    # CC7 - 26.5C
    CC7_temps_core2 <- subset(CC7_longformrare1, ASV1 == i & Temp == "265")
    tempy <- lm(log(Abundance+0.0001) ~ as.numeric(collection_date), data = CC7_temps_core2)
    my_tibble_with_adj <- tidy(tempy) %>% mutate(Gen = "CC7", temp = "26.5c", ASV = i)
    COMBINEDSLOPES <- rbind(COMBINEDSLOPES, my_tibble_with_adj)
    
    # CC7 - 29C
    CC7_temps_core2 <- subset(CC7_longformrare1, ASV1 == i & Temp == "290")
    tempy <- lm(log(Abundance+0.0001) ~ as.numeric(collection_date), data = CC7_temps_core2)
    my_tibble_with_adj <- tidy(tempy) %>% mutate(Gen = "CC7", temp = "29c", ASV = i)
    COMBINEDSLOPES <- rbind(COMBINEDSLOPES, my_tibble_with_adj)
    
    # CC7 - 31.5C
    CC7_temps_core2 <- subset(CC7_longformrare1, ASV1 == i & Temp == "315")
    tempy <- lm(log(Abundance+0.0001) ~ as.numeric(collection_date), data = CC7_temps_core2)
    my_tibble_with_adj <- tidy(tempy) %>% mutate(Gen = "CC7", temp = "31.5c", ASV = i)
    COMBINEDSLOPES <- rbind(COMBINEDSLOPES, my_tibble_with_adj)
    
    # CC7 - 34C
    CC7_34 <- subset(ps_twoweek_ct, OTU == i & Temp == "340" & Genet == "CC7")
    tempy <- lm(log(Abundance+0.0001) ~ as.numeric(collection_date), data = CC7_34)
    my_tibble_with_adj <- tidy(tempy) %>% mutate(Gen = "CC7", temp = "34c", ASV = i)
    COMBINEDSLOPES <- rbind(COMBINEDSLOPES, my_tibble_with_adj)
    
    # H2 - 34C
    H2_34 <- subset(ps_twoweek_ct, OTU == i & Temp == "340" & Genet == "H2")
    tempy <- lm(log(Abundance+0.0001) ~ as.numeric(collection_date), data = H2_34)
    my_tibble_with_adj <- tidy(tempy) %>% mutate(Gen = "H2", temp = "34c", ASV = i)
    COMBINEDSLOPES <- rbind(COMBINEDSLOPES, my_tibble_with_adj)
    
  }, error = function(e) { message(paste("Error with ASV =", i, ":", e$message)) })
}

# Summarize slopes and intercepts
df_wide <- COMBINEDSLOPES %>%
  filter(term == "(Intercept)" | term == "as.numeric(collection_date)") %>%
  mutate(term = recode(term, "(Intercept)" = "intercept", "as.numeric(collection_date)" = "slope")) %>%
  group_by(term, Gen, temp) %>%
  summarise(meanEst = mean(estimate), meanste = mean(std.error), .groups = 'drop') %>%
  pivot_wider(names_from = term, values_from = c(meanEst, meanste)) %>%
  as.data.frame()
write.csv(df_wide, file.path(output_desktop_path, "stress_microbiome.csv"))

# Plot: Mean slopes with shaded error ribbons
x_range <- data.frame(Collection_Date = seq(0, 180, length.out = 200))
ribbon_data <- df_wide %>%
  crossing(x_range) %>%
  mutate(
    ymin = (meanEst_intercept - meanste_intercept) + (meanEst_slope - meanste_slope) * Collection_Date,
    ymax = (meanEst_intercept + meanste_intercept) + (meanEst_slope + meanste_slope) * Collection_Date
  )

Meanslops <- ggplot() +
  geom_ribbon(data = ribbon_data, aes(x = Collection_Date, ymin = ymin, ymax = ymax, fill = temp), alpha = 0.35) +
  geom_abline(data = df_wide, aes(intercept = meanEst_intercept, slope = meanEst_slope, color = temp), linewidth = 1) +
  facet_grid( ~ Gen) + # 'Mean' needs to be added to df_wide if it's meant to be a facet, adding it here temporarily
  coord_cartesian(xlim = c(0, 180), ylim = c(-8,-4)) +
  labs(title = NULL, x = "Collection Date", y = "Mean Abundance", color = "Temperature", fill = "Temperature") +
  scale_color_manual(values = temppall) +
  scale_fill_manual(values = temppall) +
  theme_linedraw()

# Combine downward ASV plot and mean slopes plot
impactfultaxa <- plot_grid(FIVE_DOWNWARD, Meanslops, ncol = 1, rel_heights = c(2.5, 1), rel_widths = c(1, .8))
ggsave(file.path(output_desktop_path, "impactfulfoutax.png"), impactfultaxa, height = 7, width = 4, units = "in", dpi = 300)
############# Sankey plot using "Chronic and Acute" columns
sankey_core_directional<-read.csv("C:/Users/kmmuf/Desktop/Aiptasia2Mo/sankey_09_17.csv")

df2<-sankey_core_directional

colnames(df2)
df2 <- df2 %>%
  make_long(Comb_chron,Comb_acu)

df2
shared_core_df<-ggplot(df2, aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(node), label = node)) +
  geom_alluvial(flow.alpha = .4, flow.fill = "grey", flow.color = "black", space = 0.1) +
  #geom_alluvial_label(size = 3, color = "black", fill = "white") +
  scale_fill_manual(values = c("purple4","purple","black","green","darkgreen"))+  theme_alluvial(base_size = 9) +
  labs(x = NULL, fill = "Heat Impact Group") +
  theme(#legend.position = "none",
    plot.title = element_text(hjust = .5))

ggsave(file.path(output_desktop_path, "shared_core_df.svg"), shared_core_df, width = 7, height = 9, units = "in")

################### Network correlation statistics #####
h2265_correl<-read.delim("C:/Users/kmmuf/Desktop/SCNic_outputs_09_16/within_output_h2265/correls.txt")
h2290_correl<-read.delim("C:/Users/kmmuf/Desktop/SCNic_outputs_09_16/within_output_h2290/correls.txt")
h2315_correl<-read.delim("C:/Users/kmmuf/Desktop/SCNic_outputs_09_16/within_output_h2315/correls.txt")
h2340_correl<-read.delim("C:/Users/kmmuf/Desktop/SCNic_outputs_09_16/within_output_h2340/correls.txt")

cc7265_correl<-read.delim("C:/Users/kmmuf/Desktop/SCNic_outputs_09_16/within_output_cc7265/correls.txt")
cc7290_correl<-read.delim("C:/Users/kmmuf/Desktop/SCNic_outputs_09_16/within_output_cc7290/correls.txt")
cc7315_correl<-read.delim("C:/Users/kmmuf/Desktop/SCNic_outputs_09_16/within_output_cc7315/correls.txt")
cc7340_correl<-read.delim("C:/Users/kmmuf/Desktop/SCNic_outputs_09_16/within_output_cc7340/correls.txt")

length(unique(h2265_correl$feature1))
#177
#15753 cors
hist(h2265_correl$r)
sd(h2265_correl$r)


out_h2265_correl <- h2265_correl %>%
  pivot_wider(names_from = feature2, values_from = r)
out_h2290_correl <- h2290_correl %>%
  pivot_wider(names_from = feature2, values_from = r)
out_h2315_correl <- h2315_correl %>%
  pivot_wider(names_from = feature2, values_from = r)
out_h2340_correl <- h2340_correl %>%
  pivot_wider(names_from = feature2, values_from = r)
out_cc7265_correl <- cc7265_correl %>%
  pivot_wider(names_from = feature2, values_from = r)
out_cc7290_correl <- cc7290_correl %>%
  pivot_wider(names_from = feature2, values_from = r)
out_cc7315_correl <- cc7315_correl %>%
  pivot_wider(names_from = feature2, values_from = r)
out_cc7340_correl <- cc7340_correl %>%
  pivot_wider(names_from = feature2, values_from = r)
cor.test(h2265_correl$r,h2315_correl$r)
h2265_correl$rh2265<-h2265_correl$r
h2290_correl$rh2290<-h2290_correl$r
h2315_correl$rh2315<-h2315_correl$r
h2340_correl$rh2340<-h2340_correl$r

cc7265_correl$rcc7265<-cc7265_correl$r
cc7290_correl$rcc7290<-cc7290_correl$r
cc7315_correl$rcc7315<-cc7315_correl$r
cc7340_correl$rcc7340<-cc7340_correl$r

h2265_correl$ab<-paste(h2265_correl$feature1,h2265_correl$feature2)
h2290_correl$ab<-paste(h2290_correl$feature1,h2290_correl$feature2)
h2315_correl$ab<-paste(h2315_correl$feature1,h2315_correl$feature2)
h2340_correl$ab<-paste(h2340_correl$feature1,h2340_correl$feature2)

cc7265_correl$ab<-paste(cc7265_correl$feature1,cc7265_correl$feature2)
cc7290_correl$ab<-paste(cc7290_correl$feature1,cc7290_correl$feature2)
cc7315_correl$ab<-paste(cc7315_correl$feature1,cc7315_correl$feature2)
cc7340_correl$ab<-paste(cc7340_correl$feature1,cc7340_correl$feature2)

correl_lab<-h2265_correl %>%
  full_join(h2290_correl, by = "ab") %>%
  full_join(h2315_correl, by = "ab") %>%
  full_join(h2340_correl, by = "ab") %>%
  full_join(cc7265_correl, by = "ab") %>%
  full_join(cc7290_correl, by = "ab") %>%
  full_join(cc7315_correl, by = "ab") %>%
  full_join(cc7340_correl, by = "ab") 

colnames(correl_lab)
str(correl_lab)
cor.test(correl_lab$rh2265,correl_lab$rh2290, method = "spearman")

cor.test(correl_lab$rh2290,correl_lab$rh2315, method = "spearman")

cor.test(correl_lab$rh2265,correl_lab$rh2315, method = "spearman")

cor.test(correl_lab$rh2265,correl_lab$rh2340, method = "spearman")

cor.test(correl_lab$rh2290,correl_lab$rh2340, method = "spearman")



cor.test(correl_lab$rh2315,correl_lab$rh2340, method = "spearman")


cor.test(correl_lab$rcc7265,correl_lab$rcc7315, method = "spearman")

cor.test(correl_lab$rcc7265,correl_lab$rcc7290, method = "spearman")

cor.test(correl_lab$rcc7315,correl_lab$rcc7290, method = "spearman")

cor.test(correl_lab$rcc7265,correl_lab$rcc7340, method = "spearman")

cor.test(correl_lab$rcc7290,correl_lab$rcc7340, method = "spearman")

cor.test(correl_lab$rcc7315,correl_lab$rcc7340, method = "spearman")

cor.test(correl_lab$rcc7265,correl_lab$rh2265, method = "spearman")

cor.test(correl_lab$rcc7290,correl_lab$rh2290, method = "spearman")

cor.test(correl_lab$rcc7315,correl_lab$rh2315, method = "spearman")

cor.test(correl_lab$rh2340,correl_lab$rcc7340, method = "spearman")

library(cocor)
cocor.indep.groups(0.7712707,0.6947946,n1=15753,n2=15753,alpha = 0.01)
#for all sets

### all other network stats were computed in Gephi ##
########### Jaccard distance between graphs #############

df<-read.csv("C:/Users/kmmuf/Desktop/Aiptasia2Mo/NETWORKMODULESBYGROUP.csv")
asv_tidy <- df %>%
  mutate(module_id = paste(GROUP, MODULES, sep = "_")) %>%
  separate_rows(ASVLIST, sep = ";") %>%
  filter(ASVLIST != "") %>%
  mutate(asv_clean = str_extract(ASVLIST, "ASV[0-9]+")) %>%
  select(group = GROUP, module_id, asv = asv_clean)

# --- 3. Calculate Pairwise Jaccard Similarity ---
# Jaccard Index = (size of intersection) / (size of union)
# Nest ASVs into a list for each module
module_sets <- asv_tidy %>%
  group_by(group, module_id) %>%
  summarise(asv_set = list(unique(asv)), .groups = 'drop')

# Create every possible combination of modules from different groups
comparisons <- module_sets %>%
  # Create a temporary key to join all rows with all other rows
  mutate(key = 1) %>%
  full_join(module_sets %>% mutate(key = 1), by = "key", suffix = c("_1", "_2")) %>%
  # Remove comparisons between modules from the SAME group
  filter(group_1 != group_2) %>%
  select(-key)

# Define the Jaccard similarity function
jaccard <- function(set1, set2) {
  intersection_size <- length(intersect(set1, set2))
  union_size <- length(union(set1, set2))
  # Avoid division by zero if both sets are empty
  if (union_size == 0) return(0)
  return(intersection_size / union_size)
}

# Calculate similarity for every pair
similarity_scores <- comparisons %>%
  # Apply the jaccard function to each pair of ASV sets
  mutate(jaccard_similarity = map2_dbl(asv_set_1, asv_set_2, jaccard)) %>%
  select(module_1 = module_id_1, module_2 = module_id_2, jaccard_similarity)


# --- 4. Goal A: Map Modules to Their Most Similar Counterpart ---
best_matches <- similarity_scores %>%
  group_by(module_1) %>%
  # For each source module, find the row with the highest similarity score
  slice_max(order_by = jaccard_similarity, n = 1, with_ties = FALSE) %>%
  ungroup()
print(best_matches)

similarity_scores2<-similarity_scores %>%
  filter( grepl('CC7265|H2265', module_1)) 
similarity_scores2<- similarity_scores2 %>% 
  separate(module_2, into = c("GROUP", "is","module"), sep = "_")
simmilarity3<-similarity_scores2 %>%
  group_by(module_1, GROUP) %>%
  summarize(jaccard_maxima=max(jaccard_similarity))
similarity_scoresCC7<-simmilarity3 %>%
  filter( grepl('CC7265', module_1)) 
similarity_scoresH2<-simmilarity3 %>%
  filter( grepl('H2265', module_1)) 

similarity_scoreshigher<-similarity_scores %>%
  filter( grepl('CC7315|H2315', module_1)) 
similarity_scoreshigher<- similarity_scoreshigher %>% 
  separate(module_2, into = c("GROUP", "is","module"), sep = "_")
similarity_scoreshigher<-similarity_scoreshigher %>%
  group_by(module_1, GROUP) %>%
  summarize(jaccard_maxima=max(jaccard_similarity))
similarity_scoresCC7_higher<-similarity_scoreshigher %>%
  filter( grepl('CC7315', module_1)) 
similarity_scoresH2_higher<-similarity_scoreshigher %>%
  filter( grepl('H2315', module_1)) 
##########fig##############
cc7_jcrd<-ggplot(subset(similarity_scoresCC7, GROUP != "H2265" & GROUP != "H2290" & GROUP != "H2315" & GROUP != "H2340"), aes(x = GROUP, y = jaccard_maxima)) +geom_boxplot()+geom_jitter()+xlab("Group compared to CC7 265")+ylab("Maximum Jaccard Dist by module")+theme_linedraw()
h2_jcrd<-ggplot(subset(similarity_scoresH2, GROUP != "CC7265" & GROUP != "CC7290" & GROUP != "CC7315" & GROUP != "CC7340"), aes(x = GROUP, y = jaccard_maxima)) +geom_boxplot()+geom_jitter()+xlab("Group compared to CC7 265")+ylab("Maximum Jaccard Dist by module")+theme_linedraw()
jcrd_ave<-plot_grid(cc7_jcrd,h2_jcrd)
ggsave("C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/jcrd_ave.png",jcrd_ave, height = 5, width = 12, units= "in", dpi = 300)

similarity_scoresH2<-as.data.frame(similarity_scoresH2)
similarity_scoresH2_2<-subset(similarity_scoresH2, GROUP == "H2290"|GROUP == "H2315"| GROUP == "H2340")
similarity_scoresCC7<-as.data.frame(similarity_scoresCC7)
similarity_scoresCC7_2<-subset(similarity_scoresCC7, GROUP == "CC7290"|GROUP == "CC7315"| GROUP == "CC7340")

kruskal.test(jaccard_maxima~GROUP,similarity_scoresH2_2)

p.adjust(0.0002013, method = "BH", 2)
#0.0004026
kruskal.test(jaccard_maxima~GROUP,similarity_scoresCC7_2)

p.adjust(0.02408, method = "BH", 2)

h2_similarity_scores22<-dunn_test(similarity_scoresH2_2,jaccard_maxima~GROUP, p.adjust.method = "BH")
h2_similarity_scores22$Genet<-"H2 265"
cc7_similarity_scores22<-dunn_test(similarity_scoresCC7_2,jaccard_maxima~GROUP, p.adjust.method = "BH")
cc7_similarity_scores22$Genet<-"CC7 265"
simscores<-rbind(h2_similarity_scores22,cc7_similarity_scores22)
write.csv(simscores, "C:/Users/kmmuf/Documents/2_Mo_Aiptasia_Verification/dunns_Jaccard.csv")
library(purrr)
module_sets_len<- module_sets %>%
  group_by(group, module_id)%>%
  mutate(m_count = lengths(asv_set))
module_sets_lenm<- module_sets_len %>%
  group_by(group)%>%
  summarize(m_count = mean(m_count), se = se_test(m_count))
#module size is consistent
ggplot(module_sets_len, aes(x = group, y = m_count)) +geom_boxplot()+geom_jitter()

############# Complete barplot ###############

All_togetehr<-plot_bar(subset_samples(ps.tissues2.p, Genet == "H2"), "sample", "Abundance", "Phylum")+
  geom_bar(stat="Identity")+
  facet_grid(~Day+Temp, scales = "free")
All_togetehr2<-plot_bar(subset_samples(ps.tissues2.p, Genet == "CC7"), "sample", "Abundance", "Phylum")+
  geom_bar(stat="Identity")+
  facet_grid(~Day+Temp, scales = "free")
ALL_Together<-plot_grid(All_togetehr,All_togetehr2, ncol=1)
ggsave("C:/Users/kmmuf/Documents/ALL_Together.png", ALL_Together, width = 30, height = 12, units = "in")

#############