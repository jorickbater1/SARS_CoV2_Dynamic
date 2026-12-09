# Recompute the day 35 and 42 parallel tree summaries and redraw Fig. 2.

suppressPackageStartupMessages({
  library(survival); library(rpart); library(dplyr); library(stringr); library(ggplot2); library(patchwork)
})
setwd("~/Desktop/Huilin Research")
set.seed(42)
B <- 1000

# ---- 1. load saved objects ----------------------------------------------------
lm_slope_sets <- readRDS("lm_slope_sets_mefandbsv.rds")
lm_locf_sets  <- readRDS("lm_locf_sets_mefandbsv.rds")
for (m in c("clinonly4", "omics4", "clin_omics4", "clin_omics")) {
  assign(paste0("slope_trees_", m), readRDS(paste0("slope_trees_", m, ".rds")))
  assign(paste0("locf_trees_",  m), readRDS(paste0("locf_trees_",  m, ".rds")))
}
split_summary     <- read.csv("split_summary.csv", stringsAsFactors = FALSE)
split_summary_idi <- readRDS("split_summary_idi.rds")
file.copy("split_summary.csv", "split_summary_old.csv", overwrite = FALSE)
file.copy("split_summary_idi.rds", "split_summary_idi_old.rds", overwrite = FALSE)

list_map <- list(
  LOCF  = list("clinonly4" = locf_trees_clinonly4,  "omicsonly4" = locf_trees_omics4,
               "clin+omics4" = locf_trees_clin_omics4, "clin+omics" = locf_trees_clin_omics),
  SLOPE = list("clinonly4" = slope_trees_clinonly4, "omicsonly4" = slope_trees_omics4,
               "clin+omics4" = slope_trees_clin_omics4, "clin+omics" = slope_trees_clin_omics))
sets <- list(LOCF = lm_locf_sets, SLOPE = lm_slope_sets)

# ---- 2. helpers ---------------------------------------------------------------
clean_set <- function(df) df[!is.na(df$intub_to_event) & !is.na(df$outcome_60daydeath), ]
get_fit <- function(mode, tree, lm) {
  obj <- list_map[[mode]][[tree]][[lm]]
  if (tree == "clin+omics") { if (!is.null(obj$combined)) obj$combined else obj$clin } else obj
}
lr_stat <- function(fit, df) {
  g <- factor(stats::predict(fit, newdata = df))
  if (nlevels(g) < 2) return(c(logrank = 0, n_leaves = 1))
  c(logrank = survdiff(Surv(intub_to_event, outcome_60daydeath) ~ g, data = df)$chisq, n_leaves = nlevels(g))
}
prob60 <- function(df, fit) {          # node-level KM 60-day risk, as in the original IDI script
  if (is.null(fit)) return(rep(mean(df$outcome_60daydeath, na.rm = TRUE), nrow(df)))
  preds <- try(stats::predict(fit, newdata = df), silent = TRUE)
  if (inherits(preds, "try-error")) return(rep(NA, nrow(df)))
  pm <- sapply(unique(preds), function(g) {
    sub <- df[preds == g, ]
    s <- try(survfit(Surv(intub_to_event, outcome_60daydeath) ~ 1, data = sub), silent = TRUE)
    if (inherits(s, "try-error")) return(mean(sub$outcome_60daydeath, na.rm = TRUE))
    se <- summary(s, times = 60, extend = TRUE)$surv
    if (length(se) == 0 || is.na(se)) mean(sub$outcome_60daydeath, na.rm = TRUE) else 1 - se
  })
  names(pm) <- as.character(unique(preds)); as.numeric(pm[as.character(preds)])
}
idi <- function(df, fr, fc) {
  pr <- prob60(df, fr); pc <- prob60(df, fc)
  if (anyNA(pr) || anyNA(pc)) return(NA_real_)
  e <- df$outcome_60daydeath == 1
  (mean(pc[e]) - mean(pr[e])) + (mean(pr[!e]) - mean(pc[!e]))
}
idi_boot <- function(df, fr, fc, B, seed = 42) {   # stratified bootstrap, one run gives both limits
  set.seed(seed); ev <- which(df$outcome_60daydeath == 1); ne <- which(df$outcome_60daydeath == 0)
  v <- replicate(B, idi(df[c(sample(ev, length(ev), TRUE), sample(ne, length(ne), TRUE)), ], fr, fc))
  quantile(v, c(0.025, 0.975), na.rm = TRUE)
}

# ---- 3. check, then patch the stale rows ----------------------------------------
fix <- data.frame(mode = "SLOPE", tree = "clin+omics4", landmark = c("LM_35", "LM_42"))
key <- function(d) paste(d$mode, d$tree, d$landmark)
for (r in seq_len(nrow(fix))) {
  lm <- fix$landmark[r]; df <- clean_set(sets$SLOPE[[lm]])
  fr <- get_fit("SLOPE", "clinonly4", lm); fc <- get_fit("SLOPE", "clin+omics4", lm)
  s_cl <- lr_stat(fr, df); s_pa <- lr_stat(fc, df)
  gain <- s_pa[1] / (s_pa[2] - 1) - s_cl[1] / (s_cl[2] - 1)
  g_idi <- idi(df, fr, fc); ci <- idi_boot(df, fr, fc, B)
  cat(sprintf("%s: log-rank gain = %.2f, IDI = %.2f [%.2f, %.2f]\n", lm, gain, g_idi, ci[1], ci[2]))
  i <- match(key(fix[r, ]), key(split_summary))
  split_summary$logrank[i] <- s_pa[["logrank"]]; split_summary$n_leaves[i] <- s_pa[["n_leaves"]]
  j <- match(key(fix[r, ]), key(split_summary_idi))
  for (cc in intersect(c("logrank", "n_leaves"), names(split_summary_idi)))
    split_summary_idi[[cc]][j] <- split_summary[[cc]][i]
  split_summary_idi$idi_gain[j] <- g_idi; split_summary_idi$idi_lo[j] <- ci[[1]]; split_summary_idi$idi_hi[j] <- ci[[2]]
}
# expected (Table 1): day 35 gain 0.71, IDI 0.01 [-0.03, 0.06]; day 42 gain 2.95, IDI 0.03 [0.00, 0.07]
write.csv(split_summary, "split_summary.csv", row.names = FALSE)
saveRDS(split_summary_idi, "split_summary_idi.rds")

# ---- 4. Fig 2 ------------------------------------------------------------------
labs4 <- c("clinonly4" = "Clinical Only", "omicsonly4" = "Omics Only",
           "clin+omics4" = "Clinical+Omics (Parallel)", "clin+omics" = "Clinical+Omics (Staged)")
cols <- c("Clinical Only" = "#6E6E6E", "Omics Only" = "#3B6FB6",
          "Clinical+Omics (Parallel)" = "#C44E52", "Clinical+Omics (Staged)" = "#7A5195")
prep <- function(d) d %>%
  filter(tree %in% names(labs4)) %>%
  mutate(landmark_time = as.numeric(str_extract(landmark, "\\d+")),
         Model = factor(labs4[tree], levels = labs4))
th <- theme_minimal(base_size = 14) + theme(
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(color = "grey90"), axis.line = element_line(color = "black", linewidth = 0.5),
  axis.text = element_text(color = "black"), strip.text = element_text(face = "bold", size = 14, hjust = 0),
  legend.title = element_text(size = 13), legend.text = element_text(size = 12))

d_lr <- prep(split_summary) %>% mutate(logrank_per_df = ifelse(n_leaves > 1, logrank / (n_leaves - 1), NA_real_))
p_a <- ggplot(d_lr, aes(landmark_time, logrank_per_df, group = Model, color = Model)) +
  geom_line(linewidth = 1.2) + geom_point(size = 2.5, color = "white") + geom_point(size = 1.5) +
  scale_color_manual(values = cols) + scale_x_continuous(breaks = sort(unique(d_lr$landmark_time))) +
  facet_wrap(~ mode, scales = "free_y") +
  labs(x = "Landmark Time (Days)", y = expression(paste("Log-rank ", chi^2, " / df"))) + th

d_idi <- prep(split_summary_idi)
p_b <- ggplot(d_idi, aes(landmark_time, idi_gain, group = Model, color = Model)) +
  geom_hline(yintercept = 0, color = "grey30", linewidth = 0.5) +
  geom_ribbon(aes(ymin = idi_lo, ymax = idi_hi, fill = Model), alpha = 0.15, color = NA) +
  geom_line(aes(linetype = tree == "clinonly4"), linewidth = 1.2) +
  geom_point(size = 2.5, color = "white") + geom_point(size = 1.5) +
  scale_color_manual(values = cols) + scale_fill_manual(values = cols, guide = "none") +
  scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "dashed"), guide = "none") +
  scale_x_continuous(breaks = sort(unique(d_idi$landmark_time))) +
  facet_wrap(~ mode, scales = "free_y") +
  labs(x = "Landmark Time (days)", y = "IDI Gain") + th

fig2 <- (p_a / p_b) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 20))
print(fig2)
ggsave("Fig2_updated.pdf", fig2, width = 11, height = 11, device = cairo_pdf)
ggsave("Fig2_updated.png", fig2, width = 11, height = 11, dpi = 300, bg = "white")

# ---- 5. sanity check: SLOPE gains now match Table 1 -------------------------------
chk <- d_lr %>% filter(mode == "SLOPE") %>% select(landmark_time, tree, logrank_per_df) %>%
  tidyr::pivot_wider(names_from = tree, values_from = logrank_per_df) %>%
  mutate(gain_parallel = `clin+omics4` - clinonly4, gain_staged = `clin+omics` - clinonly4)
print(chk, digits = 3)   # Table 1: parallel 15.05 26.59 14.25 2.30 0.71 2.95 / staged 28.90 27.82 15.15 19.48 17.76 0.00
message("38 done")
