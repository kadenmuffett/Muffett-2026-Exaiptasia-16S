library(phyloseq)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(broom)
library(broom.mixed)
library(lme4)
library(lmerTest)
library(ggplot2)

# ---- CONFIGURATION ----
data_dir <- "../data"
out_dir  <- "../output_standalone_notemp"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ALL_TEMPS <- c("265", "290", "315", "340")
SOME_TEMPS <- c("265", "290", "315")
TEMP_DECIMAL_TO_CODE <- c("26.5"="265", "29"="290", "31.5"="315", "34"="340")


# ---- HELPERS ----
log_relabund <- function(counts) {
  m  <- as.matrix(counts)
  rs <- rowSums(m); rs[rs == 0] <- 1
  p  <- m / rs
  p[p == 0] <- 0.5 * min(p[p > 0])
  log(p)
}

# z-score
zc <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

# nearest available value 
nearest <- function(d, pool) pool[which.min(abs(pool - d))]


partial_spearman <- function(x, y, ctrl = NULL) {
  keep <- if (is.null(ctrl)) complete.cases(x, y) else complete.cases(x, y, ctrl)
  x <- x[keep]; y <- y[keep]
  if (length(x) < 5) return(c(rho = NA, p = NA, n = length(x)))
  if (is.null(ctrl)) {
    ct <- cor.test(x, y, method = "spearman", exact = FALSE)
    return(c(rho = unname(ct$estimate), p = ct$p.value, n = length(x)))
  }
  dd  <- data.frame(rx = rank(x), ry = rank(y), ctrl[keep, , drop = FALSE])
  rxr <- residuals(lm(rx ~ ., data = dd[, setdiff(names(dd), "ry"), drop = FALSE]))
  ryr <- residuals(lm(ry ~ ., data = dd[, setdiff(names(dd), "rx"), drop = FALSE]))
  ct  <- cor.test(rxr, ryr, method = "pearson")
  c(rho = unname(ct$estimate), p = ct$p.value, n = length(x))
}


# ---- 1. MICROBIOME SETUP ----

ps <- readRDS(file.path(data_dir, "pstissues2.rds"))
meta <- data.frame(sample_data(ps), check.names = FALSE) %>%
  rownames_to_column("rn") %>%
  mutate(sample = as.integer(as.character(sample)),
         Temp   = as.character(Temp),
         Genet  = as.character(Genet),
         Bin    = as.character(Bin),
         collection_date = as.integer(as.character(collection_date)))

counts <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) counts <- t(counts)          # -> samples x taxa
counts <- counts[as.character(meta$sample), , drop = FALSE]

# C2: drop the shared day-0 / Baseline community BEFORE the transform
keep <- meta$Temp %in% ALL_TEMPS & meta$collection_date != 0 &
  !is.na(meta$Bin) & meta$Bin %in% c("1","2","3")
meta   <- meta[keep, ]
counts <- counts[as.character(meta$sample), , drop = FALSE]

# C1: log(relative abundance) on the FULL community, then keep core SHARED cols
core <- read.csv(file.path(data_dir, "core_data_frame_with_core_annotations.csv"),
                 row.names = 1, stringsAsFactors = FALSE)
shared <- intersect(rownames(core)[core$Core == "SHARED"], colnames(counts))

tr_all  <- log_relabund(counts)
tr_core <- as.data.frame(tr_all[, shared, drop = FALSE])
tr_core$sample <- meta$sample

abund_samp <- meta %>%
  dplyr::select(sample, Genet, Temp, Bin, collection_date) %>%
  left_join(tr_core, by = "sample")

tax <- data.frame(tax_table(ps)) %>%
  rownames_to_column("ASV") %>%
  mutate(tax_label = paste0(ASV, ": ", coalesce(Genus, Family, Order, Class, Phylum, "Unknown"))) %>%
  dplyr::select(ASV, tax_label, Phylum, Genus)

micro_days <- sort(unique(abund_samp$collection_date))


# ---- 2.  DATASETS ----

# qPCR Sym:Host ratio
q <- read.csv(file.path(data_dir, "qPCR_sybiodinium_host.csv"),
              fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE) %>%
  mutate(sample = as.integer(sample), Genet = as.character(Genet),
         Temp = as.character(Temp), Bin = as.character(Bin),
         Hostsymratio = as.numeric(Hostsymratio)) %>%
  filter(Temp %in% ALL_TEMPS, !is.na(Hostsymratio), Hostsymratio >= 0,
         !is.na(Bin), Bin %in% c("1","2","3"))
mn <- min(q$Hostsymratio[q$Hostsymratio > 0], na.rm = TRUE)
q <- q %>% mutate(log_ratio = log10(ifelse(Hostsymratio == 0, 0.5 * mn, Hostsymratio)))

t1 <- q %>% dplyr::select(sample, log_ratio, Genet, Temp, Bin) %>%
  inner_join(abund_samp %>% dplyr::select(sample, all_of(shared)), by = "sample") %>%
  mutate(Tank = paste(Genet, Temp, Bin, sep = ":"))


# Population growth rate
h <- read.csv(file.path(data_dir, "Human_in_the_loop_counts.csv"),
              fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE) %>%
  mutate(Count = as.numeric(number), Day = as.integer(day),
         Bin = as.character(tank), Genet = as.character(Genet),
         Temp = recode(as.character(Temp), !!!TEMP_DECIMAL_TO_CODE)) %>%
  filter(Temp %in% SOME_TEMPS)

growth <- h %>% group_by(Genet, Temp, Bin) %>%
  summarise(slope_perday = coef(lm(Count ~ Day))[["Day"]], .groups = "drop")

micro_tank <- abund_samp %>%
  group_by(Genet, Temp, Bin) %>%
  summarise(across(all_of(shared), ~mean(.x, na.rm = TRUE)), .groups = "drop")

t2 <- growth %>% inner_join(micro_tank, by = c("Genet", "Temp", "Bin"))


# Individual reproduction
r <- read.csv(file.path(data_dir, "reprod.csv"), stringsAsFactors = FALSE) %>%
  mutate(Genet = as.character(genet), Temp = as.character(temp),
         Day = as.integer(sub("^X", "", variable)),
         produced = as.integer(as.logical(produced)),
         animal = name) %>%
  filter(Temp %in% SOME_TEMPS, !is.na(produced))

# microbiome per Genet x Temp x collection_date (mean over the 3 tanks)
micro_cell <- abund_samp %>%
  group_by(Genet, Temp, collection_date) %>%
  summarise(across(all_of(shared), ~mean(.x, na.rm = TRUE)), .groups = "drop")

r <- r %>% mutate(micro_day = vapply(Day, nearest, numeric(1), pool = micro_days))
t3 <- r %>% inner_join(micro_cell, by = c("Genet", "Temp", "micro_day" = "collection_date")) %>%
  mutate(cell = paste(Genet, Temp, micro_day, sep = ":"))   # microbiome unit shared by all animals here


# ---- 3. MODEL FITTING FUNCTION ----
# Fit model per ASV. 
fit_panel <- function(dat, asv_cols, track,
                      outcome, model = c("lmer","lm","glmer"),
                      group = NULL, group2 = NULL, extra = character(0), spearman = TRUE,
                      control_temp = FALSE) {
  model <- match.arg(model)
  re_terms <- c(group, group2)
  
  res <- map_dfr(asv_cols, function(asv) {
    
    # We transmute the required columns. Notice we still include Temp just in case
    # it's needed for other calculations, but we DO NOT add it to the model formula.
    d <- dat %>%
      transmute(y = .data[[outcome]], x = zc(.data[[asv]]),
                x_raw = .data[[asv]], Genet = Genet, Temp = Temp,
                !!!setNames(lapply(c(extra, re_terms), function(v) dat[[v]]), c(extra, re_terms))) %>%
      filter(complete.cases(.), is.finite(x), is.finite(y))
    
    if (nrow(d) < 10 || length(unique(d$x)) < 3) return(NULL)
    for (v in extra) if (is.numeric(d[[v]])) d[[v]] <- zc(d[[v]])  # scale numeric covars (e.g. Day)

    # Add Temp to fixed effects if requested
    rhs <- c("x", "Genet", extra)
    if (control_temp && length(unique(d$Temp)) >= 2) rhs <- c(rhs, "Temp")
    
    re  <- paste0("(1 | ", re_terms, ")", collapse = " + ")   # one or more crossed random effects

    fit <- if (model == "lmer") {
      lmerTest::lmer(as.formula(paste("y ~", paste(rhs, collapse = " + "), "+", re)),
                     data = d, REML = FALSE)
    } else if (model == "glmer") {
      lme4::glmer(as.formula(paste("y ~", paste(rhs, collapse = " + "), "+", re)),
                  data = d, family = binomial,
                  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
    } else {
      lm(as.formula(paste("y ~", paste(rhs, collapse = " + "))), data = d)
    }

    ct <- broom.mixed::tidy(fit, effects = "fixed") %>% filter(term == "x")
    if (is.null(ct) || nrow(ct) == 0) return(NULL)

    sp <- c(rho = NA, p = NA, n = nrow(d))
    if (spearman) {
      # Control for Genet, and potentially Temp
      ctrl <- if (control_temp && length(unique(d$Temp)) >= 2) d[, c("Genet", "Temp")] else d[, "Genet", drop = FALSE] 
      sp <- partial_spearman(d$x_raw, d$y, ctrl)
    }

    tibble(track = track, ASV = asv, n = nrow(d),
           beta = ct$estimate, std.error = ct$std.error,
           statistic = ct$statistic,
           p_value = ifelse("p.value" %in% names(ct), ct$p.value, NA_real_),
           model = model,
           sp_rho = unname(sp["rho"]), sp_p = unname(sp["p"]))
  })
  
  if (nrow(res) == 0) return(res)
  
  res %>% mutate(ci_lo = beta - 1.96 * std.error,
                 ci_hi = beta + 1.96 * std.error,
                 p_adj = p.adjust(p_value, method = "BH"),
                 sig   = !is.na(p_adj) & p_adj < 0.05,
                 sp_p_adj = p.adjust(sp_p, method = "BH"))
}


# ---- 4. RUN MODELS ----
cat("Fitting Track 1 (Sym:Host ratio)...\n")
r1 <- fit_panel(t1, shared, "Sym:Host ratio",  
                outcome = "log_ratio",   model = "lmer",  group = "Tank")

cat("Fitting Track 2 (Pop. growth rate)...\n")
r2 <- fit_panel(t2, shared, "Pop. growth rate", 
                outcome = "slope_perday", model = "lm")

cat("Fitting Track 3 (Reproduction)...\n")
r3 <- fit_panel(t3, shared, "Reproduction",    
                outcome = "produced",    model = "glmer", group = "animal",
                group2 = "cell", extra = "Day", spearman = TRUE, control_temp = TRUE)


all_results <- bind_rows(r1, r2, r3) %>% 
  left_join(tax, by = "ASV") %>%
  mutate(version = "v1_standalone_no_temp",
         tax_label = ifelse(is.na(tax_label), ASV, tax_label))

all_results

write.csv(all_results, file.path(out_dir, "model_results.csv"), row.names = FALSE)
write.csv(all_results %>% arrange(track, p_adj, p_value) %>%
            dplyr::select(version, track, ASV, tax_label, Phylum, n, beta, std.error,
                   ci_lo, ci_hi, p_value, p_adj, sig, sp_rho, sp_p, sp_p_adj, model),
          file.path(out_dir, "summary_sorted.csv"), row.names = FALSE)


# ---- 6. FIGURES ----

# Remove Pop. growth rate and focus on the remaining tracks
plot_data <- all_results %>% filter(track != "Pop. growth rate")

ord <- plot_data %>% group_by(ASV) %>% summarise(m = mean(abs(sp_rho), na.rm = TRUE)) %>%
  arrange(m) %>% pull(ASV)
pf <- plot_data %>% mutate(ASV = factor(ASV, levels = ord))

# Create a dataframe using your preferred aesthetics, but using Spearman p-values universally
df <- pf %>%
  mutate(sig = !is.na(sp_p_adj) & sp_p_adj < 0.05)

g_forest <- ggplot(df, aes(sp_rho, reorder(tax_label, abs(sp_rho)), colour = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "red4") +
  # geom_errorbarh is removed since Spearman rho does not natively supply a Wald SE
  geom_point(size=3) +
  scale_colour_manual(values = c(`TRUE` = "red3", `FALSE` = "grey55"),
                      name = "BH Spearman p < 0.05") +
  facet_wrap(~ track, scales = "free_x") +
  labs(title = "a.                                                                     b.",
       x = expression("Partial Spearman " * rho),
       y = "Shared Core ASVs") +
  theme_linedraw(base_size = 9) +
  theme(axis.text.y = element_text(size = 8), legend.position = "bottom", strip.text = element_text(size = 10))

ggsave(file.path(out_dir, "01_forest_spearman.png"), g_forest, width = 7, height = 7, dpi = 600)

pv <- plot_data %>% mutate(nlp = -log10(sp_p + 1e-10),
                           lab = ifelse(sig, ASV, NA))
g_volc <- ggplot(pv, aes(sp_rho, nlp, colour = track, label = lab)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(aes(size = abs(sp_rho)), alpha = 0.75) +
  facet_wrap(~ track, scales = "free_x") +
  scale_size_continuous(guide = "none", range = c(1, 4)) +
  labs(title = "Non-parametric Spearman Effect Volcano", subtitle = sub_title,
       x = expression("Partial Spearman " * rho), y = expression(-log[10]("Spearman p"))) +
  theme_classic(base_size = 9) + theme(legend.position = "bottom")

if (requireNamespace("ggrepel", quietly = TRUE)) {
  g_volc <- g_volc + ggrepel::geom_text_repel(na.rm = TRUE, size = 2.5, max.overlaps = 20)
}
ggsave(file.path(out_dir, "02_volcano_spearman.pdf"), g_volc, width = 11, height = 6)

