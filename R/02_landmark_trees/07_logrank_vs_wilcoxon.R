library(survival)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(patchwork)

# ================================================================
# SHARED SETUP
# ================================================================
custom_colors <- c(
  "Clinical Only" = "#6E6E6E",
  "Omics Only"    = "#3B6FB6",
  "Clinical+Omics (Parallel)" = "#C44E52",
  "Clinical+Omics (Staged)"   = "#7A5195"
)

# ================================================================
# WILCOXON HELPER
# ================================================================
wilcoxon_chisq <- function(time, status, grp) {
  if (is.null(grp) || length(unique(grp)) < 2L) return(0)
  s <- try(survival::survdiff(Surv(time, status) ~ grp, rho = 1), silent = TRUE)
  if (inherits(s, "try-error")) return(0)
  unname(if (is.null(s$chisq)) 0 else s$chisq)
}

get_wilcox_stats <- function(fit) {
  if (is.null(fit) || is.null(fit$where) || is.null(fit$y)) return(NULL)
  grp    <- factor(fit$where)
  time   <- fit$y[, 1]
  status <- fit$y[, 2]
  n_splits <- sum(fit$frame$var != "<leaf>")
  n_leaves <- sum(fit$frame$var == "<leaf>")
  list(wilcoxon = wilcoxon_chisq(time, status, grp),
       n_splits = n_splits, n_leaves = n_leaves)
}

summarise_wilcox <- function(lst, mode_label, tree_label) {
  if (!length(lst)) return(NULL)
  do.call(rbind, lapply(names(lst), function(nm) {
    fit <- lst[[nm]]
    if (is.list(fit) && !inherits(fit, "rpart"))
      fit <- if (!is.null(fit$combined)) fit$combined else fit$clin
    ws <- get_wilcox_stats(fit)
    if (is.null(ws)) return(NULL)
    data.frame(landmark = nm, mode = mode_label, tree = tree_label,
               n_splits = min(3L, ws$n_splits), n_leaves = min(4L, ws$n_leaves),
               wilcoxon = ws$wilcoxon, stringsAsFactors = FALSE)
  }))
}

wilcox_summary <- do.call(rbind, list(
  summarise_wilcox(locf_trees_clin_omics,  "LOCF",  "clin+omics"),
  summarise_wilcox(locf_trees_clin_omics4, "LOCF",  "clin+omics4"),
  summarise_wilcox(locf_trees_clinonly,    "LOCF",  "clinonly"),
  summarise_wilcox(locf_trees_clinonly4,   "LOCF",  "clinonly4"),
  summarise_wilcox(locf_trees_omics4,      "LOCF",  "omicsonly4"),
  summarise_wilcox(slope_trees_clin_omics,  "SLOPE", "clin+omics"),
  summarise_wilcox(slope_trees_clin_omics4, "SLOPE", "clin+omics4"),
  summarise_wilcox(slope_trees_clinonly,    "SLOPE", "clinonly"),
  summarise_wilcox(slope_trees_clinonly4,   "SLOPE", "clinonly4"),
  summarise_wilcox(slope_trees_omics4,      "SLOPE", "omicsonly4")
))

combined_comparison <- split_summary %>%
  dplyr::select(landmark, mode, tree, logrank, n_leaves) %>%
  dplyr::left_join(
    wilcox_summary %>% dplyr::select(landmark, mode, tree, wilcoxon),
    by = c("landmark", "mode", "tree")
  ) %>%
  dplyr::mutate(
    logrank_per_df  = ifelse(n_leaves > 1, logrank  / (n_leaves - 1), NA_real_),
    wilcoxon_per_df = ifelse(n_leaves > 1, wilcoxon / (n_leaves - 1), NA_real_),
    landmark_time   = as.numeric(str_extract(landmark, "\\d+")),
    tree_label      = recode_factor(tree,
                                    "clinonly4"   = "Clinical Only",
                                    "omicsonly4"  = "Omics Only",
                                    "clin+omics4" = "Clinical+Omics (Parallel)",
                                    "clin+omics"  = "Clinical+Omics (Staged)")
  )

# ================================================================
# SHARED THEME
# ================================================================
panel_theme <- theme_minimal(base_size = 13) +
  theme(
    legend.position    = "right",
    legend.box         = "vertical",
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey90"),
    axis.line.x        = element_line(color = "black", linewidth = 0.5),
    axis.line.y        = element_line(color = "black", linewidth = 0.5),
    strip.text         = element_text(face = "bold", size = 13, hjust = 0),
    plot.title         = element_text(face = "bold", size = 14)
  )

# ================================================================
# PANEL A: Log-rank chi^2/df  (no inline labels)
# ================================================================
plot_logrank <- function(data, models, title_text) {
  pd <- data %>% filter(tree %in% models)
  ggplot(pd, aes(x = landmark_time, y = logrank_per_df,
                 color = tree_label, linetype = "Log-rank",   # <- constant
                 group = tree_label)) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 2.5, color = "white") +
    geom_point(aes(color = tree_label), size = 1.5) +
    scale_color_manual(values = custom_colors, name = "Model") +
    scale_linetype_manual(values = c("Log-rank" = "solid", "Wilcoxon" = "dashed"),
                          name = "Test", guide = "none") +   # same scale, hidden
    scale_x_continuous(breaks = unique(pd$landmark_time)) +
    facet_wrap(~ mode, scales = "free_y") +
    labs(
         x = "Landmark Time (Days)",
         y = expression(paste("Log-rank ", chi^2, " / df"))) +
    panel_theme
}

# ================================================================
# PANEL B: Log-rank vs Wilcoxon chi^2/df  (no inline labels)
# ================================================================
plot_lr_vs_wilcox <- function(data, models, title_text) {
  pd <- data %>%
    filter(tree %in% models) %>%
    tidyr::pivot_longer(cols = c(logrank_per_df, wilcoxon_per_df),
                        names_to = "test", values_to = "chi_per_df") %>%
    mutate(test = recode(test,
                         "logrank_per_df"  = "Log-rank",
                         "wilcoxon_per_df" = "Wilcoxon"))
  ggplot(pd, aes(x = landmark_time, y = chi_per_df,
                 color = tree_label, linetype = test,
                 group = interaction(tree_label, test))) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 2, color = "white") +
    geom_point(aes(color = tree_label), size = 1.4) +
    scale_color_manual(values = custom_colors, name = "Model") +
    scale_linetype_manual(values = c("Log-rank" = "solid", "Wilcoxon" = "dashed"),
                          name = "Test") +
    scale_x_continuous(breaks = unique(pd$landmark_time)) +
    facet_wrap(~ mode, scales = "free_y") +
    labs(
         x = "Landmark Time (Days)",
         y = expression(paste(chi^2, " / df"))) +
    panel_theme
}

# ================================================================
# COMBINE WITH ONE SHARED LEGEND
# ================================================================
models_both <- c("clinonly4", "omicsonly4", "clin+omics4", "clin+omics")

p_a <- plot_logrank(combined_comparison, models_both, "Log-rank \u03c7\u00b2/df")
p_b <- plot_lr_vs_wilcox(combined_comparison, models_both,
                         "Log-rank vs Wilcoxon \u03c7\u00b2/df")

p_final <- (p_a / p_b) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "right",
        plot.tag = element_text(face = "bold", size = 16))

p_final <- p_final & guides(
  color    = guide_legend(order = 1),
  linetype = guide_legend(order = 2)
)

library(cowplot)

# strip legends off both panels
p_a2 <- p_a + theme(legend.position = "none")
p_b2 <- p_b + theme(legend.position = "none")

# build the single legend from Panel B (it has both Model + Test)
legend <- cowplot::get_plot_component(
  p_b + theme(legend.position = "right", legend.box = "vertical"),
  "guide-box-right", return_all = TRUE
)

# stack panels, attach the one legend to the right
panels  <- p_a2 / p_b2
p_final <- cowplot::plot_grid(panels, legend, ncol = 2, rel_widths = c(5, 1))

ggsave("fig_logrank_wilcoxon.png", p_final, width = 12, height = 10, dpi = 300, bg = "white")
