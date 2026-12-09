# ==============================================================================
# Standalone: corrected (refit) permutation p-values for the two rpart arms.
# Refits the integrated tree on each permuted dataset (valid null), while
# recomputing observed IDI / log-rank gain from the loaded trees so you can
# confirm they match shootout_results_df. Parallel + staged. Progress per LM.
#
# Output columns match shootout_results_df so the two rpart rows can be
# overwritten/appended later. Does NOT recompute bootstrap CIs (reuse existing).
# ==============================================================================
library(survival); library(rpart); library(dplyr); library(parallel)

# --- settings ---
landmark_levels <- c("LM_7", "LM_14", "LM_21", "LM_28", "LM_35", "LM_42")
N_PERM <- 1000
SEED   <- 42
N_CORES <- min(detectCores() - 1, 6)

# --- inputs (same files as the shootout) ---
lm_slope_sets           <- readRDS("lm_slope_sets_mefandbsv.rds")
slope_trees_clinonly4   <- readRDS("slope_trees_clinonly4.rds")
slope_trees_clin_omics4 <- readRDS("slope_trees_clin_omics4.rds")
slope_trees_clin_omics  <- readRDS("slope_trees_clin_omics.rds")

vars_to_exclude <- c("intub_to_event", "outcome_60daydeath", "time_from_landmark",
                     "landmark_time", "last_omics_day", "subject_id",
                     "post_intub_daynum", "days_since_omics")
vars_to_remove  <- c("subject_id", "landmark_time", "intub_to_event", "outcome_60daydeath",
                     "last_omics_day", "days_since_omics", "post_intub_daynum", "time_from_landmark")

numericcov <- c(
  "age","ddimer_max","hemoglobin_min","hemoglobin_max","pt_min","aptt_min",
  "fibrinogen_min","ph_min","lactate_max","num_pressor_infusions","hr_min",
  "hr_max","map_min","map_max","lymphocytes_absolute_max","wbc_max",
  "num_antibiotics","temp_min","temp_max","crp_max","ferritin_max",
  "ldh_max","bilirubin_total_max","alt_max","platelet_count_max",
  "pred_equivalent_dose","alkaline_phosphatase_max","ast_max",
  "creatinine_max","potassium_max","pco2_max","ptof_min","fio2_max",
  "peep_max","num_sedative_infusions","peak_airway_pressure_max",
  "spo2_min","rr_max","plateau_max","min_vent_avg","vent_ratio_max",
  "vent_ratio_mean","ecmo_sweep_min","ecmo_rpm_min","ecmo_flow_min","ecmo_fio2_min"
)
categoricalcov <- c(
  "sex","ethnicity","rbc_transfusion","anticoagulation","on_antiplatelet",
  "cva_hemorrhagic","clot_byimage","cva_ischemic","on_inotrope",
  "cardiac_dysfunction","blood_culture_pos","sputum_culture_pos",
  "urine_culture_pos","on_antifungal","on_antiviral","post_tocilizumab",
  "dialysis","on_diuretic","proned","ecmo","on_ventilator",
  "on_inhaled_vasodilators","on_paralytic"
)

# ==============================================================================
# HELPERS  (copied verbatim from your tree-building + shootout scripts)
# ==============================================================================
get_standard_prob_60 <- function(df, group_ids, horizon = 60) {
  ug <- unique(group_ids)
  pm <- sapply(ug, function(g) {
    sub <- df[group_ids == g, ]
    sm  <- mean(sub$outcome_60daydeath, na.rm = TRUE)
    sf  <- try(survfit(Surv(intub_to_event, outcome_60daydeath) ~ 1, data = sub), silent = TRUE)
    if (inherits(sf, "try-error")) return(sm)
    s60 <- summary(sf, times = horizon, extend = TRUE)$surv
    if (length(s60) == 0 || is.na(s60)) return(sm)
    1 - s60
  })
  names(pm) <- ug
  as.numeric(pm[as.character(group_ids)])
}

logrank_per_df <- function(time, event, groups) {
  groups <- as.factor(groups)
  ng <- length(unique(groups))
  if (ng < 2) return(0)
  fit <- try(survdiff(Surv(time, event) ~ groups), silent = TRUE)
  if (inherits(fit, "try-error")) return(0)
  fit$chisq / (ng - 1)
}

logrank_chisq <- function(time, status, grp) {
  if (is.null(grp) || length(unique(grp)) < 2L) return(0)
  s <- try(survdiff(Surv(time, status) ~ grp), silent = TRUE)
  if (inherits(s, "try-error")) return(0)
  unname(if (is.null(s$chisq)) 0 else s$chisq)
}

grab_var_explained <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return(NA_real_)
  fr <- fit$frame; rd <- fr$dev[1]; ld <- sum(fr$dev[fr$var == "<leaf>"])
  if (is.na(rd) || rd == 0) return(NA_real_); 1 - (ld / rd)
}

leaf_event_spread <- function(fit) {
  if (is.null(fit$y) || is.null(fit$where)) return(NA_real_)
  lr <- as.numeric(tapply(fit$y[, 2], fit$where, function(z) mean(z, na.rm = TRUE)))
  if (!length(lr) || all(is.na(lr))) return(NA_real_)
  if (length(lr) <= 1L) return(0)
  max(lr, na.rm = TRUE) - min(lr, na.rm = TRUE)
}

split_vars_of_fit <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return(character(0))
  as.character(fit$frame$var[fit$frame$var != "<leaf>"])
}

calc_idi <- function(p_ref, p_chal, is_death) {
  is_surv <- !is_death
  (mean(p_chal[is_death], na.rm = TRUE) - mean(p_ref[is_death], na.rm = TRUE)) +
    (mean(p_ref[is_surv],  na.rm = TRUE) - mean(p_chal[is_surv],  na.rm = TRUE))
}

drop_single_level_factors <- function(df, pool) {
  bad <- pool[sapply(pool, function(v) {
    x <- df[[v]]
    if (is.factor(x) || is.character(x)) length(unique(na.omit(x))) < 2 else FALSE
  })]
  setdiff(pool, bad)
}

fit_rpart_4leaves <- function(formula, data) {
  fit <- try(rpart(formula, data = data, method = "exp",
                   control = rpart.control(maxdepth = 2)), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  fit
}

build_staged_clin_omics <- function(df_use, clin_pool, omic_pool) {
  time <- df_use$intub_to_event; status <- df_use$outcome_60daydeath
  fit_clin <- try(rpart(Surv(intub_to_event, outcome_60daydeath) ~ .,
                        data = df_use[, c("intub_to_event","outcome_60daydeath", clin_pool), drop = FALSE],
                        method = "exp", control = rpart.control(maxdepth = 1)), silent = TRUE)
  if (inherits(fit_clin, "try-error") || is.null(fit_clin$frame))
    return(list(clin = NULL, combined = NULL))
  clin_used <- split_vars_of_fit(fit_clin)
  if (!length(clin_used)) return(list(clin = fit_clin, combined = NULL))
  anchor_clin <- intersect(clin_used, names(df_use))
  omic_in_df  <- intersect(names(df_use), omic_pool)
  if (!length(anchor_clin) || !length(omic_in_df))
    return(list(clin = fit_clin, combined = NULL))
  all_vars <- setdiff(c(anchor_clin, omic_in_df), c("intub_to_event","outcome_60daydeath"))
  fit_comb <- try(rpart(Surv(intub_to_event, outcome_60daydeath) ~ .,
                        data = df_use[, c("intub_to_event","outcome_60daydeath", all_vars), drop = FALSE],
                        method = "exp", control = rpart.control(maxdepth = 2)), silent = TRUE)
  if (inherits(fit_comb, "try-error") || is.null(fit_comb$frame))
    return(list(clin = fit_clin, combined = NULL))
  sv <- split_vars_of_fit(fit_comb)
  valid <- length(sv) > 0 && all(anchor_clin %in% sv) && any(sv %in% omic_in_df)
  if (!valid) list(clin = fit_clin, combined = NULL)
  else        list(clin = fit_clin, combined = fit_comb)
}

# ==============================================================================
# PER-LANDMARK: observed (loaded trees) + refit permutation p-values
# ==============================================================================
run_landmark <- function(nm) {
  df <- lm_slope_sets[[nm]] %>% ungroup() %>%
    filter(!is.na(intub_to_event), !is.na(outcome_60daydeath))
  
  clin_pool <- intersect(names(df), c(numericcov, categoricalcov, paste0(numericcov, "_slope")))
  omic_pool <- setdiff(names(df), c(clin_pool, vars_to_exclude, vars_to_remove))
  clin_pool <- drop_single_level_factors(df, clin_pool)
  omic_pool <- drop_single_level_factors(df, omic_pool)
  
  is_death <- df$outcome_60daydeath == 1
  f_int    <- as.formula(paste("Surv(intub_to_event, outcome_60daydeath) ~",
                               paste(c(clin_pool, omic_pool), collapse = " + ")))
  
  score   <- function(fit, d = df) get_standard_prob_60(d, stats::predict(fit, newdata = d))
  lr_of   <- function(fit, d = df) logrank_per_df(d$intub_to_event, d$outcome_60daydeath,
                                                  factor(stats::predict(fit, newdata = d)))
  
  # ---- observed from LOADED trees (match shootout_results_df) ----
  fit_ref <- slope_trees_clinonly4[[nm]]
  fit_par <- slope_trees_clin_omics4[[nm]]
  stg     <- slope_trees_clin_omics[[nm]]
  fit_stg <- if (!is.null(stg$combined)) stg$combined else stg$clin
  
  p_ref  <- score(fit_ref)
  lr_ref <- lr_of(fit_ref)
  
  obs_par_idi <- calc_idi(p_ref, score(fit_par), is_death)
  obs_par_lr  <- lr_of(fit_par) - lr_ref
  obs_stg_idi <- calc_idi(p_ref, score(fit_stg), is_death)
  obs_stg_lr  <- lr_of(fit_stg) - lr_ref
  
  # ---- permutation null: REFIT integrated tree on shuffled omics ----
  n_par_idi <- n_par_lr <- n_stg_idi <- n_stg_lr <- numeric(N_PERM)
  pb <- txtProgressBar(min = 0, max = N_PERM, style = 3)   # <-- create ONCE, before loop
  set.seed(SEED)
  for (p in seq_len(N_PERM)) {
    dp <- df; dp[, omic_pool] <- df[sample(nrow(df)), omic_pool]
    is_death_p <- dp$outcome_60daydeath == 1
    p_ref_p  <- get_standard_prob_60(dp, stats::predict(fit_ref, newdata = dp))
    lr_ref_p <- logrank_per_df(dp$intub_to_event, dp$outcome_60daydeath,
                               factor(stats::predict(fit_ref, newdata = dp)))
    
    # parallel: refit maxdepth=2
    fp <- fit_rpart_4leaves(f_int, dp)
    if (is.null(fp)) { n_par_idi[p] <- 0; n_par_lr[p] <- 0 } else {
      pi <- get_standard_prob_60(dp, stats::predict(fp, newdata = dp))
      n_par_idi[p] <- calc_idi(p_ref_p, pi, is_death_p)
      n_par_lr[p]  <- logrank_per_df(dp$intub_to_event, dp$outcome_60daydeath,
                                     factor(stats::predict(fp, newdata = dp))) - lr_ref_p
    }
    
    # staged: rebuild staged tree
    sp <- build_staged_clin_omics(dp, clin_pool, omic_pool)
    fs <- if (!is.null(sp$combined)) sp$combined else sp$clin
    if (is.null(fs)) { n_stg_idi[p] <- 0; n_stg_lr[p] <- 0 } else {
      ps <- get_standard_prob_60(dp, stats::predict(fs, newdata = dp))
      n_stg_idi[p] <- calc_idi(p_ref_p, ps, is_death_p)
      n_stg_lr[p]  <- logrank_per_df(dp$intub_to_event, dp$outcome_60daydeath,
                                     factor(stats::predict(fs, newdata = dp))) - lr_ref_p
    }
    
    setTxtProgressBar(pb, p)   # <-- tick ONCE per permutation, at loop end
  }
  close(pb)                    # <-- close ONCE, after loop
  
  pv <- function(null, obs) (sum(null >= obs, na.rm = TRUE) + 1) / (N_PERM + 1)
  
  rbind(
    data.frame(Landmark = nm, Model = "rpart_parallel",
               IDI_Obs = obs_par_idi, IDI_pval = pv(n_par_idi, obs_par_idi),
               LR_Ref = lr_ref, LR_Int = obs_par_lr + lr_ref,
               LR_Gain = obs_par_lr, LR_pval = pv(n_par_lr, obs_par_lr),
               stringsAsFactors = FALSE),
    data.frame(Landmark = nm, Model = "rpart_staged",
               IDI_Obs = obs_stg_idi, IDI_pval = pv(n_stg_idi, obs_stg_idi),
               LR_Ref = lr_ref, LR_Int = obs_stg_lr + lr_ref,
               LR_Gain = obs_stg_lr, LR_pval = pv(n_stg_lr, obs_stg_lr),
               stringsAsFactors = FALSE)
  )
}

# ==============================================================================
# RUN (over the 6 landmarks)
# ==============================================================================
res_list <- vector("list", length(landmark_levels))
for (i in seq_along(landmark_levels)) {
  nm <- landmark_levels[i]
  message(sprintf(">>> [%d/%d] %s", i, length(landmark_levels), nm))
  res_list[[i]] <- run_landmark(nm)
}

rpart_refit_pvals <- do.call(rbind, res_list)
print(rpart_refit_pvals)
write.csv(rpart_refit_pvals, "rpart_refit_pvals.csv", row.names = FALSE)

# ==============================================================================
# Overwrite the two rpart rows' p-values in shootout_results_df with the
# corrected refit permutation p-values. Keeps bootstrap CIs (IDI_lo/IDI_hi)
# and observed values from the original; only IDI_pval / LR_pval change.
# ==============================================================================
library(dplyr)

results_df        <- readRDS("shootout_results_df.rds")
rpart_refit_pvals <- read.csv("rpart_refit_pvals.csv", stringsAsFactors = FALSE)
# (or: rpart_refit_pvals <- do.call(rbind, res_list) if still in memory)

# --- 1. SANITY CHECK: observed values should match before swapping p-values ---
chk <- results_df %>%
  filter(Model %in% c("rpart_parallel", "rpart_staged")) %>%
  select(Landmark, Model, IDI_Obs_old = IDI_Obs, LR_Gain_old = LR_Gain) %>%
  left_join(
    rpart_refit_pvals %>% select(Landmark, Model,
                                 IDI_Obs_new = IDI_Obs, LR_Gain_new = LR_Gain),
    by = c("Landmark", "Model")
  ) %>%
  mutate(
    dIDI = abs(IDI_Obs_old - IDI_Obs_new),
    dLR  = abs(LR_Gain_old - LR_Gain_new)
  )

cat("\n=== Observed-value agreement (should be ~0) ===\n")
print(chk, row.names = FALSE)
if (any(chk$dIDI > 1e-6 | chk$dLR > 1e-6, na.rm = TRUE))
  warning("Observed values differ — check the filter (intub_to_event NA). ",
          "Do NOT trust the swap until these match.")

# --- 2. OVERWRITE only the two p-value columns for the rpart rows ----------
results_df_fixed <- results_df %>%
  rows_update(
    rpart_refit_pvals %>% select(Landmark, Model, IDI_pval, LR_pval),
    by = c("Landmark", "Model")
  )

# --- 3. Verify the change ---------------------------------------------------
cat("\n=== rpart rows AFTER swap ===\n")
results_df_fixed %>%
  filter(Model %in% c("rpart_parallel", "rpart_staged")) %>%
  select(Landmark, Model, IDI_Obs, IDI_pval, LR_Gain, LR_pval) %>%
  print(row.names = FALSE)

saveRDS(results_df_fixed, "shootout_results_df_refit.rds")
cat("\nSaved -> shootout_results_df_refit.rds\n")