# Table 2 and Supplementary Table 1 on the same risk set.

library(survival); library(rpart); library(dplyr); library(stringr); library(flextable); library(officer)

lm_slope_sets_sofa    <- readRDS("lm_slope_sets_sofa_mefandbsv.rds")
lm_feature_selections <- readRDS("lm_feature_selections_mefandbsv.rds")
N_TAXA_TARGET <- 1000; N_GENE_TARGET <- 1000; B_BOOT <- 1000
LMs_to_test <- c("LM_7", "LM_14", "LM_21", "LM_28", "LM_35", "LM_42")

numericcov <- c("age","ddimer_max","hemoglobin_min","hemoglobin_max","pt_min","aptt_min",
  "fibrinogen_min","ph_min","lactate_max","num_pressor_infusions","hr_min","hr_max","map_min","map_max",
  "lymphocytes_absolute_max","wbc_max","num_antibiotics","temp_min","temp_max","crp_max","ferritin_max",
  "ldh_max","bilirubin_total_max","alt_max","platelet_count_max","pred_equivalent_dose",
  "alkaline_phosphatase_max","ast_max","creatinine_max","potassium_max","pco2_max","ptof_min","fio2_max",
  "peep_max","num_sedative_infusions","peak_airway_pressure_max","spo2_min","rr_max","plateau_max",
  "min_vent_avg","vent_ratio_max","vent_ratio_mean","ecmo_sweep_min","ecmo_rpm_min","ecmo_flow_min","ecmo_fio2_min")
categoricalcov <- c("sex","ethnicity","rbc_transfusion","anticoagulation","on_antiplatelet",
  "cva_hemorrhagic","clot_byimage","cva_ischemic","on_inotrope","cardiac_dysfunction","blood_culture_pos",
  "sputum_culture_pos","urine_culture_pos","on_antifungal","on_antiviral","post_tocilizumab","dialysis",
  "on_diuretic","proned","ecmo","on_ventilator","on_inhaled_vasodilators","on_paralytic")
sofa_component_vars <- c("total_sofa","sofa_resp","sofa_coag","sofa_liver","sofa_cv","sofa_renal","sofa_cns")
meta_vars <- c("subject_id","outcome_60daydeath","intub_to_event","landmark_time","time_from_landmark","days_since_omics")

# ---- helpers (as in clincompv1.R) ----------------------------------------------
get_standard_prob_60 <- function(df, group_ids, horizon = 60) {
  ug <- unique(group_ids)
  pm <- sapply(ug, function(g) {
    sub <- df[group_ids == g, ]; sm <- mean(sub$outcome_60daydeath, na.rm = TRUE)
    s <- try(survfit(Surv(intub_to_event, outcome_60daydeath) ~ 1, data = sub), silent = TRUE)
    if (inherits(s, "try-error")) return(sm)
    v <- summary(s, times = horizon, extend = TRUE)$surv
    if (length(v) == 0 || is.na(v)) sm else 1 - v
  })
  names(pm) <- ug; as.numeric(pm[as.character(group_ids)])
}
calc_idi <- function(ev, ne, p_ref, p_new) {
  if (sum(ev) == 0 || sum(ne) == 0) return(NA_real_)
  (mean(p_new[ev], na.rm = TRUE) - mean(p_ref[ev], na.rm = TRUE)) + (mean(p_ref[ne], na.rm = TRUE) - mean(p_new[ne], na.rm = TRUE))
}
scale_score <- function(x) { r <- range(x, na.rm = TRUE); if (diff(r) == 0) rep(0.5, length(x)) else (x - r[1]) / diff(r) }
prune_to_4_leaves <- function(fit) {
  v <- fit$cptable[fit$cptable[, "nsplit"] <= 3, , drop = FALSE]
  if (nrow(v) > 0) prune(fit, cp = v[nrow(v), "CP"]) else fit
}
reselect_omic_pool <- function(df, pool, taxa, genes, nt, ng) {
  av <- intersect(pool, names(df)); if (!length(av)) return(character(0))
  bsv <- sapply(av, function(v) var(tapply(df[[v]], df$subject_id, function(z) mean(z, na.rm = TRUE)), na.rm = TRUE))
  bsv[is.na(bsv)] <- 0
  is_tx <- av %in% c(taxa, paste0(make.names(taxa), "_clr"))
  sel <- function(cols, anc, n) { a <- intersect(cols, anc); f <- setdiff(cols[order(bsv[cols], decreasing = TRUE)], a); c(a, head(f, max(0, n - length(a)))) }
  union(sel(av[is_tx], taxa, nt), sel(av[!is_tx], genes, ng))
}
bootstrap_idi_ci <- function(df, p_ref, p_new, B = 1000, seed = 42) {
  set.seed(seed); ev <- which(df$outcome_60daydeath == 1); ne <- which(df$outcome_60daydeath == 0)
  b <- replicate(B, { i <- c(sample(ev, replace = TRUE), sample(ne, replace = TRUE))
    calc_idi(df$outcome_60daydeath[i] == 1, df$outcome_60daydeath[i] == 0, p_ref[i], p_new[i]) })
  c(lo = unname(quantile(b, .025, na.rm = TRUE)), hi = unname(quantile(b, .975, na.rm = TRUE)))
}
fit_tree <- function(df, vars) try(prune_to_4_leaves(rpart(Surv(intub_to_event, outcome_60daydeath) ~ .,
  data = df[, c("intub_to_event", "outcome_60daydeath", vars)], method = "exp",
  control = rpart.control(cp = 0.001, xval = 0))), silent = TRUE)
# leaf for EVERY row of df (fit$where drops rows whose predictors are all missing)
leaf_of <- function(fit, df) { f <- fit; f$frame$yval <- seq_len(nrow(f$frame)); rpart:::predict.rpart(f, newdata = df, type = "vector") }
fmt_idi <- function(v, ci) sprintf("%.2f (%.2f, %.2f)", v, ci["lo"], ci["hi"])

# ---- loop ----------------------------------------------------------------------
if (!exists("REFIT_30")) REFIT_30 <- !all(file.exists(c("benchmarking_results.csv", "benchmarking_results_omicsonly.csv")))
res <- list()
if (REFIT_30) for (nm in LMs_to_test) {
  message("Processing ", nm)
  df <- lm_slope_sets_sofa[[nm]] %>% ungroup() %>%
    filter(!is.na(outcome_60daydeath), !is.na(total_sofa), !is.na(total_apache2))
  if (nrow(df) < 20 || sum(df$outcome_60daydeath) < 5) next
  ev <- df$outcome_60daydeath == 1; ne <- !ev
  clin_pool <- intersect(names(df), c(numericcov, categoricalcov, grep("_slope$", names(df), value = TRUE)))
  omic_full <- setdiff(names(df), c(clin_pool, meta_vars, sofa_component_vars, "total_apache2"))
  lf <- lm_feature_selections[[nm]]
  omic_app <- reselect_omic_pool(df, omic_full, make.names(lf$taxa), make.names(lf$genes), N_TAXA_TARGET, N_GENE_TARGET)
  has_omics <- rowSums(!is.na(df[, omic_app, drop = FALSE])) > 0

  p_sofa <- scale_score(df$total_sofa); p_apache <- scale_score(df$total_apache2)
  fits <- list(proposed = fit_tree(df, intersect(c(clin_pool, omic_app), names(df))),
               omicsonly = fit_tree(df, omic_app))
  for (m in names(fits)) {
    if (inherits(fits[[m]], "try-error")) next
    p <- get_standard_prob_60(df, leaf_of(fits[[m]], df))
    cs <- bootstrap_idi_ci(df, p_sofa, p, B_BOOT); ca <- bootstrap_idi_ci(df, p_apache, p, B_BOOT)
    is <- calc_idi(ev, ne, p_sofa, p); ia <- calc_idi(ev, ne, p_apache, p)
    res[[paste(nm, m)]] <- data.frame(model = m, Landmark = nm, n = nrow(df), n_events = sum(ev),
      n_with_omics = sum(has_omics), IDI_vs_SOFA = fmt_idi(is, cs), IDI_vs_APACHE = fmt_idi(ia, ca),
      IDI_SOFA_n = is, IDI_APACHE_n = ia, IDI_SOFA_lo = cs["lo"], IDI_APACHE_lo = ca["lo"])
  }
}
if (REFIT_30) {
  R <- bind_rows(res)
  write.csv(R[R$model == "proposed", ],  "benchmarking_results.csv", row.names = FALSE)
  write.csv(R[R$model == "omicsonly", ], "benchmarking_results_omicsonly.csv", row.names = FALSE)
} else R <- bind_rows(read.csv("benchmarking_results.csv"), read.csv("benchmarking_results_omicsonly.csv"))   # tables only

# ---- tables (Quick_Clin_Table_Alt_v12.R style) ------------------------------------
make_table <- function(D, who, file) {
  D <- D %>% mutate(Landmark = sub("LM_", "", Landmark))
  ft <- D %>% select(Landmark, n, n_with_omics, IDI_vs_SOFA, IDI_vs_APACHE, IDI_SOFA_lo, IDI_APACHE_lo) %>%
    flextable::flextable(col_keys = c("Landmark", "n", "n_with_omics", "IDI_vs_SOFA", "IDI_vs_APACHE")) %>%
    flextable::set_header_labels(Landmark = "Landmark (day)", n = "Risk Set (N)", n_with_omics = "With omics (n)",
                      IDI_vs_SOFA = "vs. SOFA", IDI_vs_APACHE = "vs. APACHE-II") %>%
    flextable::add_header_row(values = c("", "", "", paste0("IDI gain (", who, " − Comparator), 95% CI")), colwidths = c(1, 1, 1, 2)) %>%
    flextable::bold(part = "header") %>%
    flextable::bold(i = ~ IDI_SOFA_lo > 0, j = "IDI_vs_SOFA") %>% flextable::bold(i = ~ IDI_APACHE_lo > 0, j = "IDI_vs_APACHE") %>%
    flextable::bg(i = seq(1, nrow(D), by = 2), bg = "#F7F7F7", part = "body") %>%
    flextable::font(fontname = "Helvetica", part = "all") %>% flextable::fontsize(size = 11, part = "all") %>% flextable::padding(padding = 4, part = "all") %>%
    flextable::border_remove() %>% flextable::hline_top(part = "header", border = officer::fp_border(width = 2)) %>%
    flextable::hline_bottom(part = "header", border = officer::fp_border(width = 1)) %>% flextable::hline_bottom(part = "body", border = officer::fp_border(width = 2)) %>%
    flextable::add_footer_lines(paste0("SOFA and APACHE-II used as direct risk scores (min-max scaled). ", who,
      " model: slope tree (≤4 leaves). Table 2 and Supplementary Table 1 use the same risk set; patients without omics are routed by surrogate or majority splits. IDI gain 95% CI from 1000 stratified bootstrap resamples (in sample); IDI gain > 0 favors the tree. Bold: CI excludes zero.")) %>%
    flextable::add_footer_lines("SOFA, Sequential Organ Failure Assessment; APACHE-II, Acute Physiology and Chronic Health Evaluation II; IDI, Integrated Discrimination Improvement.") %>%
    flextable::fontsize(size = 9, part = "footer") %>% flextable::font(fontname = "Helvetica", part = "footer") %>% flextable::autofit() %>% flextable::fit_to_width(7.5)
  flextable::save_as_docx(ft, path = paste0(file, ".docx")); flextable::save_as_image(ft, path = paste0(file, ".png"), res = 300); ft
}
make_table(R[R$model == "proposed", ],  "Proposed",   "Table2_benchmarking_idi_alt")
make_table(R[R$model == "omicsonly", ], "Omics-only", "SuppTable1_omicsonly_idi_alt")
print(R[, c("model", "Landmark", "n", "n_with_omics", "IDI_vs_SOFA", "IDI_vs_APACHE")])
