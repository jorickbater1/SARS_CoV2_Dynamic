library(dplyr)
library(tidyr)
library(flextable)
library(officer)

results_df <- readRDS("shootout_results_df_refit.rds")

results_df2 <- results_df
results_df2 %>%
  mutate(Landmark = factor(gsub("LM_", "", Landmark),
                           levels = c("7","14","21","28","35","42")),
         Model    = model_labels[Model]) %>%
  pivot_longer(c(IDI_pval, LR_pval), names_to = "Metric", values_to = "p") %>%
  mutate(Metric = recode(Metric, IDI_pval = "IDI", LR_pval = "Log-Rank")) %>%
  pivot_wider(id_cols = c(Metric, Landmark), names_from = Model, values_from = p) %>%
  arrange(Metric, Landmark)

model_labels <- c(
  rpart_parallel = "Proposed: Parallel (rpart)",
  rpart_staged   = "Proposed: Staged (rpart)",
  ctree          = "Benchmark (ctree)",
  glmnet         = "Benchmark (glmnet)\u2020",
  rsf            = "Random Survival Forest\u2020",
  coxboost       = "Cox Boosting\u2020"
)

ci_flags <- results_df %>%
  filter(Model %in% c("rpart_parallel", "rpart_staged")) %>%
  mutate(
    Landmark    = factor(gsub("LM_", "", Landmark), levels = c("7","14","21","28","35","42")),
    Model_Label = model_labels[Model],
    idi_bold    = IDI_lo > 0,
    lr_bold     = LR_pval < 0.05
  ) %>%
  dplyr::select(Landmark, Model_Label, idi_bold, lr_bold)

perm_table_df <- results_df %>%
  mutate(
    Landmark    = factor(gsub("LM_", "", Landmark), levels = c("7","14","21","28","35","42")),
    Model_Label = model_labels[Model],
    CI_str      = paste0(" [", round(IDI_lo, 2), ", ", round(IDI_hi, 2), "]")
  ) %>%
  pivot_longer(cols = c(IDI_Obs, LR_Gain),
               names_to = "Metric_key", values_to = "Observed_Gain") %>%
  mutate(
    P_Value = ifelse(Metric_key == "IDI_Obs", IDI_pval, LR_pval),
    Stars   = case_when(
      P_Value < 0.001 ~ "***",
      P_Value < 0.01  ~ "**",
      P_Value < 0.05  ~ "*",
      TRUE            ~ ""
    ),
    CI_str  = ifelse(Metric_key == "IDI_Obs", CI_str, ""),
    Display = paste0(round(Observed_Gain, 2), Stars, CI_str),
    Metric  = recode(Metric_key,
                     IDI_Obs = "IDI Gain",
                     LR_Gain = "Log-Rank \u03c7\u00b2/df Gain")
  ) %>%
  dplyr::select(Metric, Landmark, Model_Label, Display, P_Value, Observed_Gain) %>%
  pivot_wider(names_from = Model_Label,
              values_from = c(Display, P_Value, Observed_Gain)) %>%
  mutate(Metric = factor(Metric, levels = c("IDI Gain", "Log-Rank \u03c7\u00b2/df Gain"))) %>%
  arrange(Metric, Landmark) %>%
  left_join(
    ci_flags %>% filter(Model_Label == "Proposed: Parallel (rpart)") %>%
      dplyr::select(Landmark, idi_bold_par = idi_bold, lr_bold_par = lr_bold),
    by = "Landmark"
  ) %>%
  left_join(
    ci_flags %>% filter(Model_Label == "Proposed: Staged (rpart)") %>%
      dplyr::select(Landmark, idi_bold_stg = idi_bold, lr_bold_stg = lr_bold),
    by = "Landmark"
  )

model_col_names <- unname(model_labels)
disp_names <- paste0("Display_", model_col_names)

# Display-only data
ft_data <- perm_table_df %>%
  dplyr::select(Metric, Landmark, all_of(disp_names),
                idi_bold_par, idi_bold_stg, lr_bold_par, lr_bold_stg)

col_labels <- setNames(
  c("Landmark\nTime (days)",
    "Proposed\nParallel (rpart)",
    "Proposed\nStaged (rpart)",
    "Benchmark\n(ctree)",
    "Benchmark\n(glmnet)\u2020",
    "Random\nSurvival Forest\u2020",
    "Cox\nBoosting\u2020"),
  c("Landmark", disp_names)
)

ft <- ft_data %>%
  dplyr::select(Metric, Landmark, all_of(disp_names)) %>%
  as_grouped_data(groups = "Metric") %>%
  flextable(col_keys = c("Metric", "Landmark", disp_names)) %>%
  set_header_labels(values = c(Metric = "Metric", Landmark = "Landmark\nTime (days)",
                               setNames(col_labels[disp_names], disp_names))) %>%
  # Proposed columns highlight
  bg(j = c("Display_Proposed: Parallel (rpart)", "Display_Proposed: Staged (rpart)"),
     bg = "#EEF4FB", part = "all") %>%
  # Alternating row shading (body rows only, skip group rows)
  bg(i = ~ is.na(Metric), j = disp_names,
     bg = "#F7F7F7", part = "body") %>%
  # Bold: IDI parallel
  bold(i = ~ Metric == "IDI Gain" & !is.na(Landmark) & ft_data$idi_bold_par[match(Landmark, ft_data$Landmark)],
       j = "Display_Proposed: Parallel (rpart)") %>%
  # Bold: IDI staged
  bold(i = ~ Metric == "IDI Gain" & !is.na(Landmark) & ft_data$idi_bold_stg[match(Landmark, ft_data$Landmark)],
       j = "Display_Proposed: Staged (rpart)") %>%
  # Bold: LR parallel
  bold(i = ~ Metric == "Log-Rank \u03c7\u00b2/df Gain" & !is.na(Landmark) & ft_data$lr_bold_par[match(Landmark, ft_data$Landmark)],
       j = "Display_Proposed: Parallel (rpart)") %>%
  # Bold: LR staged
  bold(i = ~ Metric == "Log-Rank \u03c7\u00b2/df Gain" & !is.na(Landmark) & ft_data$lr_bold_stg[match(Landmark, ft_data$Landmark)],
       j = "Display_Proposed: Staged (rpart)") %>%
  bold(part = "header") %>%
  fontsize(size = 10, part = "all") %>%
  font(fontname = "Helvetica", part = "all") %>%
  padding(padding = 3, part = "all") %>%
  border_remove() %>%
  hline_top(part = "header", border = fp_border(width = 2)) %>%
  hline_bottom(part = "header", border = fp_border(width = 1)) %>%
  hline_bottom(part = "body",   border = fp_border(width = 2)) %>%
  bg(i = ~ !is.na(Metric) & is.na(Landmark), bg = "#EEEEEE", part = "body") %>%
  bold(i = ~ !is.na(Metric) & is.na(Landmark), part = "body") %>%
  width(j = "Landmark", width = 0.8) %>%
  width(j = disp_names, width = 1.2) %>%
  fit_to_width(7.5) %>%
  add_footer_lines("Significance: * p < 0.05, ** p < 0.01, *** p < 0.001. P-values from permutation of omics labels (N=1,000). IDI shown with 95% bootstrap CI.") %>%
  add_footer_lines("Bold values indicate statistical significance (p < 0.05); for IDI, bold additionally requires a bootstrap confidence interval excluding zero.") %>%
  add_footer_lines("\u2020 Method required missing data imputation prior to model fitting.") %>%
  fontsize(size = 9, part = "footer") %>%
  font(fontname = "Helvetica", part = "footer")

print(ft)
save_as_docx(ft, path = "shootout_results_table_alt.docx")
save_as_image(ft, path = "shootout_results_table_alt.png", res = 300)