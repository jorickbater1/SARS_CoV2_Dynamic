library(ggplot2)
library(dplyr)
library(survival)
library(rpart)
library(stringr)
library(ggrepel) # Essential for direct labeling

# ==============================================================================
# 1. CALCULATION ENGINE (Optimized for stability)
# ==============================================================================

# Wrapper to calculate IDI for the dataframe
calculate_all_idi <- function(summary_df, list_map, locf_sets, slope_sets) {
  
  # Helper: Standardized 60-day Probability
  get_prob_60 <- function(df, fit_obj) {
    if(is.null(fit_obj)) return(rep(mean(df$outcome_60daydeath, na.rm=TRUE), nrow(df)))
    
    # Predict leaf/group assignments
    # Using type="vector" for rpart survival objects returns expected survival
    preds <- try(stats::predict(fit_obj, newdata = df), silent=TRUE)
    if(inherits(preds, "try-error")) return(rep(NA, nrow(df)))
    
    # Map groups to KM estimates
    unique_groups <- unique(preds)
    prob_map <- sapply(unique_groups, function(g) {
      sub_df <- df[preds == g, ]
      if(nrow(sub_df) == 0) return(0)
      
      # Kaplan-Meier at 60 days
      s_fit <- try(survfit(Surv(intub_to_event, outcome_60daydeath) ~ 1, data = sub_df), silent=TRUE)
      if(inherits(s_fit, "try-error")) return(mean(sub_df$outcome_60daydeath, na.rm=TRUE))
      
      surv_est <- summary(s_fit, times = 60, extend = TRUE)$surv
      if(length(surv_est) == 0 || is.na(surv_est)) return(mean(sub_df$outcome_60daydeath, na.rm=TRUE))
      return(1 - surv_est)
    })
    
    # Map back to rows
    names(prob_map) <- as.character(unique_groups)
    return(as.numeric(prob_map[as.character(preds)]))
  }
  
  # Main Calculation Loop
  summary_df %>%
    rowwise() %>%
    mutate(idi_gain = {
      # 1. Get Data
      if(mode == "LOCF") df_curr <- locf_sets[[landmark]] else df_curr <- slope_sets[[landmark]]
      df_curr <- df_curr[!is.na(df_curr$intub_to_event) & !is.na(df_curr$outcome_60daydeath), ]
      
      # 2. Get Models
      fit_ref <- list_map[[mode]][["clinonly4"]][[landmark]]
      
      obj_chal <- list_map[[mode]][[tree]][[landmark]]
      # Handle Staged Object structure
      fit_chal <- if(tree == "clin+omics" && !is.null(obj_chal$combined)) obj_chal$combined else if(tree == "clin+omics") obj_chal$clin else obj_chal
      
      # 3. Calculate Probs
      p_ref  <- get_prob_60(df_curr, fit_ref)
      p_chal <- get_prob_60(df_curr, fit_chal)
      
      # 4. Compute IDI
      if(any(is.na(p_ref)) || any(is.na(p_chal))) {
        NA
      } else {
        is_evt <- df_curr$outcome_60daydeath == 1
        # IDI = (Mean Gain for Events) + (Mean Gain for Non-Events)
        (mean(p_chal[is_evt]) - mean(p_ref[is_evt])) + (mean(p_ref[!is_evt]) - mean(p_chal[!is_evt]))
      }
    }) %>%
    ungroup()
}

# Map string names to the actual list objects in your environment
list_map <- list(
  "LOCF" = list(
    "clinonly4"   = locf_trees_clinonly4,
    "omicsonly4"  = locf_trees_omics4,
    "clin+micro4" = locf_trees_clin_micro4,
    "clin+omics4" = locf_trees_clin_omics4,
    "clin+omics"  = locf_trees_clin_omics
  ),
  "SLOPE" = list(
    "clinonly4"   = slope_trees_clinonly4,
    "omicsonly4"  = slope_trees_omics4,
    "clin+micro4" = slope_trees_clin_micro4,
    "clin+omics4" = slope_trees_clin_omics4,
    "clin+omics"  = slope_trees_clin_omics
  )
)

# Run the calculation (Assuming list_map, locf_sets, etc. exist in env)
split_summary_idi <- calculate_all_idi(split_summary, list_map, lm_locf_sets, lm_slope_sets)

# ==============================================================================
# 2. DATA CLEANING FOR PUBLICATION
# ==============================================================================

clean_idi_df <- split_summary_idi %>%
  # Convert "LM_12" -> 12
  mutate(landmark_time = as.numeric(str_extract(landmark, "\\d+"))) %>%
  # Nice Labels
  mutate(tree_label = recode_factor(tree,
                                    "clinonly4"   = "Clinical Only",
                                    "omicsonly4"  = "Omics Only",
                                    "clin+micro4" = "Clin + Micro",
                                    "clin+omics4" = "Parallel Int.",
                                    "clin+omics"  = "Staged Int."
  )) %>%
  # Define Styles: Baseline is distinct
  mutate(line_style = ifelse(tree == "clinonly4", "Baseline", "Novel"))

# Publication Colors
custom_colors <- c(
  "Clinical Only" = "#6E6E6E",  # Neutral mid-grey
  "Omics Only"    = "#3B6FB6",  # Muted cobalt blue
  "Clin + Micro"  = "#4C9F70",  # Desaturated forest green
  "Parallel Int." = "#C44E52",  # Muted purple
  "Staged Int."   = "#7A5195"   # Deep brick red
)

# ==============================================================================
# 3. PUBLICATION PLOTTING FUNCTION
# ==============================================================================

plot_idi_publication <- function(data, models_to_include, title_text) {
  
  # Filter and prep labels
  plot_data <- data %>% filter(tree %in% models_to_include)
  
  label_data <- plot_data %>%
    group_by(tree) %>%
    filter(landmark_time == max(landmark_time))
  
  ggplot(plot_data, aes(x = landmark_time, y = idi_gain, group = tree_label, color = tree_label)) +
    
    # A. REFERENCE LINE (Zero Improvement)
    geom_hline(yintercept = 0, linetype = "solid", color = "grey30", linewidth = 0.5) +
    
    # B. GEOMETRIES
    geom_line(aes(linetype = line_style), linewidth = 1.2) +
    geom_point(size = 2.5, color = "white") + # White halo
    geom_point(aes(color = tree_label), size = 1.5) +
    
    # C. DIRECT LABELS
    geom_text_repel(
      data = label_data,
      aes(label = tree_label),
      nudge_x = 2,
      direction = "y",
      hjust = 0,
      fontface = "bold",
      size = 4,
      segment.size = 0.2,
      segment.color = "grey50"
    ) +
    
    # D. SCALES
    scale_color_manual(values = custom_colors) +
    scale_linetype_manual(values = c("Baseline" = "dotted", "Novel" = "solid")) +
    scale_x_continuous(
      breaks = unique(plot_data$landmark_time),
      limits = c(min(plot_data$landmark_time), max(plot_data$landmark_time) + 5) # Extra space for labels
    ) +
    
    # E. THEME & LAYOUT
    facet_wrap(~ mode, scales = "free_y") +
    labs(
      title = title_text,
      x = "Landmark Time (Months)",
      y = "IDI (Gain over Clinical Model)"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey90"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.text = element_text(color = "black"),
      strip.text = element_text(face = "bold", size = 14, hjust = 0),
      plot.title = element_text(face = "bold", size = 16, margin = margin(b = 10))
    )
}

# ==============================================================================
# 4. GENERATE PLOTS
# ==============================================================================

# Parallel Comparison
p_idi_parallel <- plot_idi_publication(
  clean_idi_df, 
  c("clinonly4", "omicsonly4", "clin+micro4", "clin+omics4"),
  "Parallel Integration: IDI Improvement"
)
print(p_idi_parallel)

# Staged Comparison
p_idi_staged <- plot_idi_publication(
  clean_idi_df, 
  c("clinonly4", "omicsonly4", "clin+micro4", "clin+omics"),
  "Staged Integration: IDI Improvement"
)
print(p_idi_staged)

# ==============================================================================
# 5. EXPORT
# ==============================================================================

ggsave("IDI_Parallel_Pub.pdf", p_idi_parallel, width = 8, height = 6, device = cairo_pdf)
ggsave("IDI_Staged_Pub.pdf", p_idi_staged, width = 8, height = 6, device = cairo_pdf)

ggsave("IDI_Parallel_Pub.png", p_idi_parallel, width = 8, height = 6, dpi = 300, bg = "white")

# ==============================================================================
# 6. COMBINED PLOT: Clinical, Omics, Parallel, Staged (no Clin+Micro)
# ==============================================================================

p_idi_combined <- plot_idi_publication(
  clean_idi_df,
  c("clinonly4", "omicsonly4", "clin+omics4", "clin+omics"),
  "Integration Strategies: IDI Improvement"
)
print(p_idi_combined)

ggsave("IDI_Combined_Pub.pdf", p_idi_combined, width = 8, height = 6, device = cairo_pdf)
ggsave("IDI_Combined_Pub.png", p_idi_combined, width = 8, height = 6, dpi = 300, bg = "white")

write.csv(split_summary_idi, "split_summary_idi.csv", row.names = FALSE)
