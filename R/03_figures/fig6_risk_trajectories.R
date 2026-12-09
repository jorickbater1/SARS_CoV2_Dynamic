# ==============================================================================
# DATA PREP FOR FIGURE 5 (TEMPORAL TRAJECTORY) - UPDATED (Includes LM 35 & 42)
# ==============================================================================

get_parallel_risk <- function(lm_name) {
  
  # Get tree and data
  tree <- slope_trees_clin_omics4[[lm_name]]
  df   <- lm_slope_sets[[lm_name]]
  
  # *** FIX: UNGROUP DATA BEFORE PROCESSING ***
  df <- dplyr::ungroup(df)
  
  # Filter to valid rows for prediction
  valid_idx <- !is.na(df$intub_to_event) & !is.na(df$outcome_60daydeath)
  df_valid  <- df[valid_idx, ]
  
  # Get leaf assignments
  leaves <- rpart.predict(tree, df_valid, type = "vector")
  
  # Map leaves to Low/Medium/High based on event rate
  risk_map <- data.frame(leaf = leaves, y = df_valid$outcome_60daydeath) %>%
    group_by(leaf) %>%
    summarise(rate = mean(y), .groups="drop") %>%
    arrange(rate) %>%
    mutate(risk_label = case_when(
      row_number() == 1 ~ "Low",
      row_number() == n() ~ "High",
      TRUE ~ "Medium"
    ))
  
  # Join back to get subject_id
  out <- df_valid %>%
    mutate(leaf = leaves) %>%
    left_join(risk_map, by = "leaf") %>%
    dplyr::select(subject_id, risk_label) %>%
    mutate(landmark = lm_name)
  
  return(out)
}

# ---- NOW RUN THE REST ----

# 2. Extract risk for the main trajectory landmarks (Added LM 35 and 42)
risk_long <- bind_rows(
  get_parallel_risk("LM_7"),
  get_parallel_risk("LM_14"),
  get_parallel_risk("LM_21"),
  get_parallel_risk("LM_28"),
  get_parallel_risk("LM_35"),
  get_parallel_risk("LM_42")
)

# 3. Pivot to Wide format
risk_wide <- risk_long %>%
  pivot_wider(names_from = landmark, values_from = risk_label, names_prefix = "Risk_")

# 4. Handle Attrition (Death/Extubation)
subj_outcomes <- baseclin2 %>% 
  dplyr::select(subject_id, intub_to_event, outcome_60daydeath) %>%
  mutate(subject_id = as.character(subject_id))

risk_wide <- risk_wide %>%
  left_join(subj_outcomes, by = "subject_id")

# Logic to fill missing statuses
fill_status <- function(risk_col, time_point, outcome_col, time_col) {
  ifelse(is.na(risk_col),
         ifelse(time_col <= time_point,
                ifelse(outcome_col == 1, "Died", "Extubated"),
                "Censored/Missing"), 
         risk_col)
}

# Apply fill logic to all subsequent timepoints
risk_wide <- risk_wide %>%
  mutate(
    Risk_LM_14 = fill_status(Risk_LM_14, 14, outcome_60daydeath, intub_to_event),
    Risk_LM_21 = fill_status(Risk_LM_21, 21, outcome_60daydeath, intub_to_event),
    Risk_LM_28 = fill_status(Risk_LM_28, 28, outcome_60daydeath, intub_to_event),
    Risk_LM_35 = fill_status(Risk_LM_35, 35, outcome_60daydeath, intub_to_event),
    Risk_LM_42 = fill_status(Risk_LM_42, 42, outcome_60daydeath, intub_to_event)
  ) %>%
  filter(!is.na(Risk_LM_7))

# 5. Convert to Lodes for Plotting (Added 35 and 42 to axes)
plot_lodes_dynamic <- to_lodes_form(risk_wide, 
                                    key = "Timepoint", value = "Status", 
                                    id = "subject_id", 
                                    axes = c("Risk_LM_7", "Risk_LM_14", "Risk_LM_21", 
                                             "Risk_LM_28", "Risk_LM_35", "Risk_LM_42"))

# Update factor levels for proper ordering and labeling
plot_lodes_dynamic$Timepoint <- factor(plot_lodes_dynamic$Timepoint,
                                       levels = c("Risk_LM_7", "Risk_LM_14", "Risk_LM_21", 
                                                  "Risk_LM_28", "Risk_LM_35", "Risk_LM_42"),
                                       labels = c("Day 7", "Day 14", "Day 21", 
                                                  "Day 28", "Day 35", "Day 42"))

plot_lodes_dynamic$Status <- factor(plot_lodes_dynamic$Status, 
                                    levels = c("Extubated", "Low", "Medium", "High", "Died", "Censored/Missing"))

# 6. Plot Figure 5
cols_dynamic <- c(
  "Low"    = "#59A14F",  # green
  "Medium" = "#F28E2B",  # orange
  "High"   = "#4E79A7",   # blue
  "Extubated" = "#e7298a",
  "Died"      = "#000000",
  "Censored/Missing" = "gray90"
)

p_fig5 <- ggplot(plot_lodes_dynamic,
                 aes(x = Timepoint, stratum = Status, alluvium = subject_id,
                     fill = Status, label = Status)) +
  geom_flow(stat = "alluvium", lode.guidance = "frontback", color = "gray50", alpha = 0.6) +
  geom_stratum(width = 1/3, color = "black", alpha = 0.9) +
  scale_fill_manual(values = cols_dynamic) +
  labs(x = "", y = "Number of Patients") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(face = "bold", size = 12),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.grid.major.x = element_blank()
  )

print(p_fig5)
# Slightly wider width to accommodate the extra columns
ggsave("Figure5_Dynamic_Trajectory.png", p_fig5, width = 12, height = 6, dpi = 300)

library(survival)
library(survminer)
library(patchwork)
library(purrr)

landmarks <- c(LM_7=7, LM_14=14, LM_21=21, LM_28=28, LM_35=35, LM_42=42)

# Risk labels + survival data for one landmark
get_km_data <- function(lm_name, lm_time) {
  tree <- slope_trees_clin_omics4[[lm_name]]
  df   <- dplyr::ungroup(lm_slope_sets[[lm_name]])
  
  valid <- !is.na(df$intub_to_event) & !is.na(df$outcome_60daydeath)
  df    <- df[valid, ]
  
  leaves <- rpart.predict(tree, df, type = "vector")
  
  risk_map <- data.frame(leaf = leaves, y = df$outcome_60daydeath) %>%
    group_by(leaf) %>% summarise(rate = mean(y), .groups = "drop") %>%
    arrange(rate) %>%
    mutate(risk_label = case_when(
      row_number() == 1 ~ "Low",
      row_number() == n() ~ "High",
      TRUE ~ "Medium"))
  
  df %>%
    mutate(leaf = leaves) %>%
    left_join(risk_map, by = "leaf") %>%
    # measure time from the landmark forward
    mutate(t_from_lm = intub_to_event - lm_time) %>%
    filter(t_from_lm >= 0) %>%
    transmute(time = t_from_lm,
              status = outcome_60daydeath,
              risk = factor(risk_label, levels = c("Low","Medium","High")))
}

# One mini KM plot (stripped down to match the thumbnails)
make_mini_km <- function(lm_name, lm_time) {
  d   <- get_km_data(lm_name, lm_time)
  d$risk <- droplevels(d$risk)
  fit <- survfit(Surv(time, status) ~ risk, data = d)
  
  cols <- c(Low = "#59A14F", Medium = "#F28E2B", High = "#4E79A7")
  strata_labs <- sub("risk=", "", names(fit$strata))
  pal <- unname(cols[strata_labs])
  
  g <- ggsurvplot(fit, data = d, palette = pal,
                  conf.int = FALSE, censor = FALSE, size = 0.85,   # thicker
                  legend = "none", xlab = "", ylab = "")$plot
  g +
    coord_cartesian(ylim = c(0, 1), xlim = c(0, 60)) +   # shared scales
    theme_void() +
    theme(legend.position = "none",
          panel.border = element_rect(color = "gray75", fill = NA, linewidth = 0.3),
          plot.margin = margin(2, 2, 2, 2))
}

minis <- imap(landmarks, ~ make_mini_km(.y, .x))  # purrr::imap

# Row of thumbnails aligned to sankey columns
top_row <- wrap_plots(minis, nrow = 1) &
  theme(plot.margin = margin(2, 10, 2, 10))

combined <- top_row / p_fig5 + plot_layout(heights = c(0.90, 4))

# cleaner step edges than base ggsave
ragg::agg_png("Figure5_with_KM.png", width = 11, height = 8.5, units = "in", res = 300)
print(combined)
dev.off()
