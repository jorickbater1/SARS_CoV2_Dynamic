# Checks that figure values match the text.

suppressPackageStartupMessages({ library(survival); library(rpart); library(dplyr); library(tidyr) })
setwd("~/Desktop/Huilin Research")

lr_stat <- function(fit, df) {
  df <- df[!is.na(df$intub_to_event) & !is.na(df$outcome_60daydeath), ]
  g <- factor(stats::predict(fit, newdata = df))
  if (nlevels(g) < 2) return(c(logrank = 0, n_leaves = 1))
  c(logrank = survdiff(Surv(intub_to_event, outcome_60daydeath) ~ g, data = df)$chisq, n_leaves = nlevels(g))
}
lr_df <- function(fit, df) { s <- lr_stat(fit, df); if (s[2] > 1) s[1] / (s[2] - 1) else NA_real_ }

# ---- C1: 2,000-feature trees ---------------------------------------------------------
cat("\nC1  SLOPE parallel gain over clinical, 2,000 features (2000f0514) vs 1,000 (top level)\n")
for (src in c("2000f0514", ".")) {
  sets <- readRDS(file.path(src, "lm_slope_sets_mefandbsv.rds"))
  tc   <- readRDS(file.path(src, "slope_trees_clinonly4.rds"))
  tp   <- readRDS(file.path(src, "slope_trees_clin_omics4.rds"))
  g <- sapply(c("LM_7", "LM_14", "LM_21", "LM_28", "LM_35", "LM_42"), function(l) lr_df(tp[[l]], sets[[l]]) - lr_df(tc[[l]], sets[[l]]))
  cat(sprintf("  %-10s %s\n", ifelse(src == ".", "1,000", "2,000"), paste(sprintf("%6.2f", g), collapse = " ")))
}
s2k <- read.csv("2000f0514/split_summary.csv", stringsAsFactors = FALSE)
s2k <- s2k %>% filter(mode == "SLOPE", tree %in% c("clinonly4", "clin+omics4")) %>%
  mutate(v = ifelse(n_leaves > 1, logrank / (n_leaves - 1), NA)) %>% select(tree, landmark, v) %>%
  pivot_wider(names_from = tree, values_from = v) %>% mutate(gain = `clin+omics4` - clinonly4)
cat("  2,000 from saved split_summary.csv (what Supp Fig 3 plots):\n"); print(as.data.frame(s2k), digits = 3)
cat("  -> if the two 2,000 rows differ at LM_35/LM_42, the saved 2,000 summary is stale too.\n")

# ---- C2 / C3: gains over the clinical tree by landmark, from the patched summaries -------
ss  <- read.csv("split_summary.csv", stringsAsFactors = FALSE)
idi <- readRDS("split_summary_idi.rds")
gains <- ss %>% mutate(v = ifelse(n_leaves > 1, logrank / (n_leaves - 1), NA)) %>%
  select(mode, tree, landmark, v) %>% group_by(mode, landmark) %>%
  mutate(gain_lr = v - v[tree == "clinonly4"]) %>% ungroup() %>%
  left_join(idi %>% select(mode, tree, landmark, idi_gain), by = c("mode", "tree", "landmark")) %>%
  mutate(lm = as.numeric(sub("LM_", "", landmark))) %>% arrange(mode, tree, lm)
cat("\nC2  clinical + microbiome (clin+micro4) vs clinical, by landmark\n")
print(as.data.frame(gains %>% filter(tree == "clin+micro4") %>% select(mode, lm, gain_lr, idi_gain)), digits = 2)
cat("\nC3  log-rank gain over clinical, all trees\n")
print(as.data.frame(gains %>% filter(tree != "clinonly4") %>% select(mode, tree, lm, gain_lr) %>%
                      pivot_wider(names_from = lm, values_from = gain_lr)), digits = 3)
message("41 done")
