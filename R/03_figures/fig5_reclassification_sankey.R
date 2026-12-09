library(ggplot2)
library(ggalluvial)
library(dplyr)
library(tidyr)

# ==============================================================================
# DATA PREP FOR FIGURE 4 (METHOD COMPARISON)
# ==============================================================================

# Function to extract risk levels for all 3 models at a specific landmark
get_model_comparison <- function(lm_name) {
  
  # 1. Get Data for this landmark
  df_slope <- lm_slope_sets[[lm_name]]
  df_slope <- df_slope[!is.na(df_slope$intub_to_event) & !is.na(df_slope$outcome_60daydeath), ]
  
  # 2. Get Trees
  tree_clin <- slope_trees_clinonly4[[lm_name]]
  tree_omic <- slope_trees_omics4[[lm_name]]
  tree_para <- slope_trees_clin_omics4[[lm_name]] # Parallel
  
  # 3. Predict Leaves & Map to Risk Labels (Low/Med/High)
  # Helper to map leaf -> risk label
  get_labels <- function(tree, data) {
    leaves <- rpart.predict(tree, data, type = "vector")
    # Calculate risk per leaf to order them
    risk_map <- data.frame(leaf = leaves, y = data$outcome_60daydeath) %>%
      group_by(leaf) %>%
      summarise(rate = mean(y), .groups="drop") %>%
      arrange(rate) %>%
      mutate(label = case_when(
        row_number() == 1 ~ "Low",
        row_number() == n() ~ "High",
        TRUE ~ "Medium"
      ))
    # Return mapped labels
    left_join(data.frame(leaf=leaves), risk_map, by="leaf")$label
  }
  
  df_out <- data.frame(
    subject_id = df_slope$subject_id,
    Landmark = lm_name,
    Clinical = get_labels(tree_clin, df_slope),
    Parallel = get_labels(tree_para, df_slope),
    Omics    = get_labels(tree_omic, df_slope)
  )
  
  return(df_out)
}

# Combine all landmarks
plot_data <- bind_rows(
  get_model_comparison("LM_7"),
  get_model_comparison("LM_14"),
  get_model_comparison("LM_21"),
  get_model_comparison("LM_28"),
  get_model_comparison("LM_35"),
  get_model_comparison("LM_42")
)

# Factorize for ordering
plot_data$Landmark <- factor(plot_data$Landmark, 
                             levels = paste0("LM_", c(7,14,21,28,35,42)),
                             labels = paste("Day", c(7,14,21,28,35,42)))

# Convert to Long Format for ggalluvial
plot_lodes <- to_lodes_form(plot_data, key = "Model", value = "Risk", 
                            id = "subject_id", axes = c("Clinical", "Parallel", "Omics"))

# Rename the "Parallel" factor level to your desired string
levels(plot_lodes$Model)[levels(plot_lodes$Model) == "Parallel"] <- "Clinical+Omics (Parallel)"

# Factorize Risk for Colors
plot_lodes$Risk <- factor(plot_lodes$Risk, levels = c("Low", "Medium", "High"))

# ==============================================================================
# PLOTTING FIGURE 4 (CLEAN FACETED VERSION)
# ==============================================================================

cols_risk <- c(
  "Low"    = "#59A14F",  # green
  "Medium" = "#F28E2B",  # orange
  "High"   = "#4E79A7"   # blue
)

p_fig4 <- ggplot(plot_lodes,
                 aes(x = Model, stratum = Risk, alluvium = subject_id,
                     fill = Risk, label = Risk)) +
  geom_flow(stat = "alluvium", lode.guidance = "frontback", color = "gray", alpha = 0.5) +
  geom_stratum(width = 1/3, color = "black") +
  scale_fill_manual(values = cols_risk) +
  # FACET BY LANDMARK (ROWS)
  facet_grid(Landmark ~ ., scales = "free_y", space = "free_y") +
  labs(x = "", y = "Number of Patients") +
  theme_bw() +
  theme(
    strip.text.y = element_text(angle = 0, face = "bold", size = 11), # Horizontal landmark labels
    axis.text.x = element_text(face = "bold", size = 11),
    legend.position = "bottom"
  )

print(p_fig4)
ggsave("Figure4_Clean_Reclassification.png", p_fig4, width = 8, height = 12)