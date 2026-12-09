# Supplementary Fig. 3: 1,000 vs 2,000 features per omics view.

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(stringr); library(patchwork) })
setwd("~/Desktop/Huilin Research")

# ---- 1. data ------------------------------------------------------------------
lab <- function(d, fs) d %>%
  mutate(feature_set   = factor(fs, levels = c("1,000", "2,000")),
         landmark_time = as.numeric(str_extract(landmark, "\\d+")),
         tree_label    = recode_factor(tree,
                                       "clinonly4"   = "Clinical Only",
                                       "omicsonly4"  = "Omics Only",
                                       "clin+omics4" = "Clinical+Omics (Parallel)",
                                       "clin+omics"  = "Clinical+Omics (Staged)"))

ss_combined <- bind_rows(lab(read.csv("split_summary.csv", stringsAsFactors = FALSE), "1,000"),
                         lab(read.csv("2000f0514/split_summary.csv", stringsAsFactors = FALSE), "2,000")) %>%
  mutate(logrank_per_df = ifelse(n_leaves > 1, logrank / (n_leaves - 1), NA_real_))

idi_combined <- bind_rows(lab(readRDS("split_summary_idi.rds"), "1,000"),
                          lab(read.csv("2000f0514/split_summary_idi.csv", stringsAsFactors = FALSE), "2,000")) %>%
  filter(tree != "clin+micro4")

# check: SLOPE parallel, 1,000 should match Table 1 (gain 0.71 at day 35, 2.95 at day 42)
print(ss_combined %>% filter(mode == "SLOPE", tree %in% c("clinonly4", "clin+omics4")) %>%
        select(feature_set, tree, landmark_time, logrank_per_df) %>%
        tidyr::pivot_wider(names_from = tree, values_from = logrank_per_df) %>%
        mutate(gain_parallel = `clin+omics4` - clinonly4) %>% arrange(feature_set, landmark_time), digits = 3)

# ---- 2. aesthetics --------------------------------------------------------------
custom_colors <- c("Clinical Only" = "#6E6E6E", "Omics Only" = "#3B6FB6",
                   "Clinical+Omics (Parallel)" = "#C44E52", "Clinical+Omics (Staged)" = "#7A5195")
overlay_theme <- theme_minimal(base_size = 14) +
  theme(legend.position    = "bottom",
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(color = "grey90"),
        axis.line          = element_line(color = "black", linewidth = 0.5),
        axis.text          = element_text(color = "black"),
        strip.text         = element_text(face = "bold", size = 14, hjust = 0),
        plot.title         = element_text(face = "bold", size = 16, margin = margin(b = 10)))
models <- c("clinonly4", "omicsonly4", "clin+omics4", "clin+omics")

# ---- 3. panels --------------------------------------------------------------------
plot_overlay <- function(data, yvar, ylab, hline = FALSE) {
  d <- data %>% filter(tree %in% models)
  p <- ggplot(d, aes(x = landmark_time, y = .data[[yvar]],
                     group = interaction(tree_label, feature_set),
                     color = tree_label, linetype = feature_set))
  if (hline) p <- p + geom_hline(yintercept = 0, color = "grey30", linewidth = 0.5)
  p + geom_line(linewidth = 1.1) +
    geom_point(size = 2.5, color = "white") +
    geom_point(aes(color = tree_label), size = 1.5) +
    scale_color_manual(values = custom_colors, name = "Model") +
    scale_linetype_manual(values = c("1,000" = "solid", "2,000" = "dashed"), name = "Feature set") +
    scale_x_continuous(breaks = sort(unique(d$landmark_time))) +
    facet_wrap(~ mode, scales = "free_y") +
    labs(x = "Landmark Time (Days)", y = ylab) +
    overlay_theme
}
p_logrank_overlay <- plot_overlay(ss_combined, "logrank_per_df", expression(paste("Log-rank ", chi^2, " / df")))
p_idi_overlay     <- plot_overlay(idi_combined, "idi_gain", "IDI (Gain over Clinical Model)", hline = TRUE)

# ---- 4. combine and save --------------------------------------------------------------
p_overlay_combined <- (p_logrank_overlay / p_idi_overlay) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "right", plot.tag = element_text(face = "bold", size = 16))

print(p_overlay_combined)
ggsave("Suppl_Overlay_Combined.png", p_overlay_combined, width = 10, height = 11, dpi = 300, bg = "white")
ggsave("Suppl_Overlay_Combined.pdf", p_overlay_combined, width = 10, height = 11, device = cairo_pdf)
message("39 done")
