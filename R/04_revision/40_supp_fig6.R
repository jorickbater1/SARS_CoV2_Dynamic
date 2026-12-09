# Supplementary Fig. 6: risk trajectories for the clinical and parallel trees.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggalluvial); library(rpart); library(rpart.plot); library(patchwork)
})
setwd("~/Desktop/Huilin Research")
lm_slope_sets         <- readRDS("lm_slope_sets_mefandbsv.rds")
slope_trees_clinonly4 <- readRDS("slope_trees_clinonly4.rds")
slope_trees_clin_omics4 <- readRDS("slope_trees_clin_omics4.rds")
LMS <- c(LM_7 = 7, LM_14 = 14, LM_21 = 21, LM_28 = 28, LM_35 = 35, LM_42 = 42)

# ---- 1. risk tier per patient and landmark -----------------------------------------
get_risk <- function(trees, lm_name) {
  df <- dplyr::ungroup(lm_slope_sets[[lm_name]])
  df <- df[!is.na(df$intub_to_event) & !is.na(df$outcome_60daydeath), ]
  leaves <- rpart.predict(trees[[lm_name]], df, type = "vector")
  rmap <- data.frame(leaf = leaves, y = df$outcome_60daydeath) %>%
    group_by(leaf) %>% summarise(rate = mean(y), .groups = "drop") %>% arrange(rate) %>%
    mutate(risk_label = case_when(row_number() == 1 ~ "Low", row_number() == n() ~ "High", TRUE ~ "Medium"))
  df %>% mutate(leaf = leaves) %>% left_join(rmap, by = "leaf") %>%
    transmute(subject_id = as.character(subject_id), risk_label, landmark = lm_name)
}
# outcomes for everyone in the day 7 risk set (the trajectory starts there)
subj_outcomes <- dplyr::ungroup(lm_slope_sets[["LM_7"]]) %>%
  transmute(subject_id = as.character(subject_id), intub_to_event, outcome_60daydeath) %>% distinct()

fill_status <- function(r, tp, y, t) ifelse(is.na(r), ifelse(t <= tp, ifelse(y == 1, "Died", "Extubated"), "Censored/Missing"), r)
build_wide <- function(trees) {
  bind_rows(lapply(names(LMS), function(l) get_risk(trees, l))) %>%
    pivot_wider(names_from = landmark, values_from = risk_label, names_prefix = "Risk_") %>%
    left_join(subj_outcomes, by = "subject_id") %>%
    mutate(Risk_LM_14 = fill_status(Risk_LM_14, 14, outcome_60daydeath, intub_to_event),
           Risk_LM_21 = fill_status(Risk_LM_21, 21, outcome_60daydeath, intub_to_event),
           Risk_LM_28 = fill_status(Risk_LM_28, 28, outcome_60daydeath, intub_to_event),
           Risk_LM_35 = fill_status(Risk_LM_35, 35, outcome_60daydeath, intub_to_event),
           Risk_LM_42 = fill_status(Risk_LM_42, 42, outcome_60daydeath, intub_to_event)) %>%
    filter(!is.na(Risk_LM_7))
}
w_clin <- build_wide(slope_trees_clinonly4)
w_para <- build_wide(slope_trees_clin_omics4)

# ---- 2. plot ---------------------------------------------------------------------------
cols_dynamic <- c(Low = "#59A14F", Medium = "#F28E2B", High = "#4E79A7",
                  Extubated = "#e7298a", Died = "#000000", "Censored/Missing" = "gray90")
axes <- paste0("Risk_", names(LMS))
plot_traj <- function(w) {
  d <- to_lodes_form(w, key = "Timepoint", value = "Status", id = "subject_id", axes = axes)
  d$Timepoint <- factor(d$Timepoint, levels = axes, labels = paste("Day", LMS))
  d$Status <- factor(d$Status, levels = c("Extubated", "Low", "Medium", "High", "Died", "Censored/Missing"))
  ggplot(d, aes(x = Timepoint, stratum = Status, alluvium = subject_id, fill = Status, label = Status)) +
    geom_flow(stat = "alluvium", lode.guidance = "frontback", color = "gray50", alpha = 0.6) +
    geom_stratum(width = 1/3, color = "black", alpha = 0.9) +
    scale_fill_manual(values = cols_dynamic, drop = TRUE) +
    labs(x = "", y = "Number of Patients") +
    theme_minimal() +
    theme(axis.text.x = element_text(face = "bold", size = 12), legend.position = "bottom",
          legend.title = element_blank(), panel.grid.major.x = element_blank())
}
p6 <- (plot_traj(w_clin) / plot_traj(w_para)) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") & theme(legend.position = "bottom", plot.tag = element_text(size = 16))
print(p6)
ggsave("SuppFig6_trajectories.png", p6, width = 12, height = 11, dpi = 300, bg = "white")
ggsave("SuppFig6_trajectories.pdf", p6, width = 12, height = 11)

# ---- 3. numbers quoted in the text -----------------------------------------------------
# (a) medium at day 7 -> status at day 21 (text: 62% reclassified, 46% low, 16% high, parallel tree)
for (nm in c("clinical", "parallel")) {
  w <- if (nm == "clinical") w_clin else w_para
  m <- w %>% filter(Risk_LM_7 == "Medium")
  cat(sprintf("\n%s: medium at day 7 (n = %d) -> day 21: %s\n", nm, nrow(m),
              paste(names(table(m$Risk_LM_21)), sprintf("%.0f%%", 100 * prop.table(table(m$Risk_LM_21))), collapse = ", ")))
}
# (b) patients moved INTO high risk (high at a landmark, low/medium at the previous one) and % died by day 60
#     (text: omics moved fewer to high risk, 87% died vs 66% without omics)
moved_high <- function(w, upto) {
  ax <- axes[seq_len(match(upto, names(LMS)))]
  ids <- unique(unlist(lapply(2:length(ax), function(k)
    w$subject_id[w[[ax[k]]] %in% "High" & w[[ax[k - 1]]] %in% c("Low", "Medium")])))
  d <- w %>% filter(subject_id %in% ids)
  c(n = nrow(d), died_pct = round(100 * mean(d$outcome_60daydeath == 1), 1))
}
cat("\nMoved into high risk after day 7, % died by day 60\n")
for (upto in c("LM_28", "LM_42")) {
  cat(sprintf("  landmarks up to %s:  clinical n = %s, died %s%%   |   parallel n = %s, died %s%%\n", upto,
              moved_high(w_clin, upto)["n"], moved_high(w_clin, upto)["died_pct"],
              moved_high(w_para, upto)["n"], moved_high(w_para, upto)["died_pct"]))
}
message("40 done")
