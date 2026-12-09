# ==============================================================================
# SHOOTOUT: RAW DATA EDITION - Bootstrap CI for IDI + Permutation Test
# rpart (REFIT on permuted data), ctree, glmnet, rsf, coxboost
# CHANGE vs prefit version: the rpart permutation null now REFITS the integrated
#   tree on each permuted dataset (parallel via rpart maxdepth=2; staged via
#   build_staged_clin_omics), matching how the other models generate their null.
#   Observed metrics still come from the LOADED trees, so IDI_Obs/LR_Gain are
#   unchanged from the prefit run; only the two rpart p-values change.
# ==============================================================================
library(survival)
library(rpart)
library(partykit)
library(glmnet)
library(randomForestSRC)
library(mboost)
library(dplyr)
library(tidyr)
library(ggplot2)
library(gt)
library(parallel)
library(doParallel)
library(foreach)

# --- 1. SETTINGS ---
N_BOOT          <- 1000
N_PERM          <- 1000
N_CORES         <- min(detectCores() - 1, 4)
landmark_levels <- c("LM_7", "LM_14", "LM_21", "LM_28", "LM_35", "LM_42")
GLOBAL_SEED     <- 42

vars_to_remove  <- c("subject_id", "landmark_time", "intub_to_event", "outcome_60daydeath",
                     "last_omics_day", "days_since_omics", "post_intub_daynum", "time_from_landmark")

vars_to_exclude <- c("intub_to_event", "outcome_60daydeath", "time_from_landmark",
                     "landmark_time", "last_omics_day", "subject_id",
                     "post_intub_daynum", "days_since_omics")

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

# --- 2. LOAD DATA AND PRE-FITTED TREES ---
lm_slope_sets           <- readRDS("lm_slope_sets_mefandbsv.rds")
slope_trees_clinonly4   <- readRDS("slope_trees_clinonly4.rds")
slope_trees_clin_omics4 <- readRDS("slope_trees_clin_omics4.rds")
slope_trees_clin_omics  <- readRDS("slope_trees_clin_omics.rds")

# --- 3. HELPER FUNCTIONS ---
get_standard_prob_60 <- function(df, group_ids, horizon = 60) {
  unique_groups <- unique(group_ids)
  prob_map <- sapply(unique_groups, function(g) {
    sub_df      <- df[group_ids == g, ]
    simple_mean <- mean(sub_df$outcome_60daydeath, na.rm = TRUE)
    s_fit <- try(survival::survfit(Surv(intub_to_event, outcome_60daydeath) ~ 1,
                                   data = sub_df), silent = TRUE)
    if (inherits(s_fit, "try-error")) return(simple_mean)
    surv_at_60 <- summary(s_fit, times = horizon, extend = TRUE)$surv
    if (length(surv_at_60) == 0 || is.na(surv_at_60)) return(simple_mean)
    return(1 - surv_at_60)
  })
  names(prob_map) <- unique_groups
  return(as.numeric(prob_map[as.character(group_ids)]))
}

fit_ctree_4leaves <- function(df, target_vars) {
  df_sub <- df[, c("intub_to_event", "outcome_60daydeath", target_vars), drop = FALSE]
  if (nrow(df_sub) < 15) return(list(fit = NULL, msg = "Too few rows"))
  fit <- try(partykit::ctree(Surv(intub_to_event, outcome_60daydeath) ~ .,
                             data    = df_sub,
                             control = ctree_control(maxdepth = 2)),
             silent = TRUE)
  if (inherits(fit, "try-error")) return(list(fit = NULL, msg = "ctree error"))
  return(list(fit = fit, msg = "Success"))
}

get_enet_preds_robust <- function(x, y) {
  if (is.null(x) || nrow(x) == 0 || ncol(x) == 0) return(NULL)
  keep <- apply(x, 2, function(z) length(unique(z[!is.na(z)])) > 1)
  x <- x[, keep, drop = FALSE]
  if (ncol(x) == 0) return(NULL)
  cv_fit <- try(glmnet::cv.glmnet(x, y, family = "cox", alpha = 0.5,
                                  nfolds = 3, thresh = 1e-1, maxit = 10000,
                                  lambda.min.ratio = 0.1), silent = TRUE)
  if (inherits(cv_fit, "try-error")) return(NULL)
  scores <- try(as.numeric(stats::predict(cv_fit, newx = x, s = "lambda.min",
                                          type = "link")), silent = TRUE)
  if (inherits(scores, "try-error") || any(is.na(scores)) || sd(scores) < 1e-9) return(NULL)
  refit <- try(coxph(y ~ scores), silent = TRUE)
  if (inherits(refit, "try-error")) return(NULL)
  probs <- 1 - summary(survfit(refit, newdata = data.frame(scores = scores)),
                       times = 60, extend = TRUE)$surv
  return(list(scores = scores, probs = as.numeric(probs)))
}

get_rsf_preds <- function(df, feature_cols, y, ntree = 200, max_vars = 500) {
  if (length(feature_cols) > max_vars) feature_cols <- feature_cols[seq_len(max_vars)]
  df_sub <- as.data.frame(df)[, c("intub_to_event", "outcome_60daydeath", feature_cols),
                              drop = FALSE]
  for (nm in feature_cols) {
    if (is.character(df_sub[[nm]])) df_sub[[nm]] <- as.factor(df_sub[[nm]])
  }
  fit <- try(randomForestSRC::rfsrc(
    Surv(intub_to_event, outcome_60daydeath) ~ .,
    data = df_sub, ntree = ntree, na.action = "na.impute"
  ), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  t_idx <- which.min(abs(fit$time.interest - 60))
  probs <- 1 - fit$survival[, t_idx]
  if (length(probs) == 0 || sum(!is.na(probs)) < 2 || sd(probs, na.rm = TRUE) < 1e-9)
    return(NULL)
  return(probs)
}

get_boost_preds <- function(df, feature_cols, y, mstop = 200) {
  df_sub <- df[, feature_cols, drop = FALSE]
  for (nm in names(df_sub)) {
    if (is.character(df_sub[[nm]])) df_sub[[nm]] <- as.factor(df_sub[[nm]])
  }
  mf <- model.frame(stats::as.formula(paste("~", paste(names(df_sub), collapse = " + "))),
                    data = df_sub, na.action = na.pass, drop.unused.levels = FALSE)
  X  <- model.matrix(~ ., data = mf)
  if ("(Intercept)" %in% colnames(X)) X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  for (j in seq_len(ncol(X))) {
    z <- X[, j]
    if (anyNA(z)) {
      med <- median(z, na.rm = TRUE); if (!is.finite(med)) med <- 0
      z[is.na(z)] <- med; X[, j] <- z
    }
  }
  keep <- apply(X, 2, function(z) { z <- z[is.finite(z)]; length(z) > 0 && sd(z) > 0 })
  X <- X[, keep, drop = FALSE]
  if (ncol(X) < 1) return(NULL)
  colnames(X) <- make.names(colnames(X), unique = TRUE)
  fit <- try(mboost::glmboost(x = as.matrix(X), y = y,
                              family  = mboost::CoxPH(),
                              control = mboost::boost_control(mstop = mstop),
                              center  = FALSE), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  scores <- as.numeric(stats::predict(fit, newdata = as.matrix(X), type = "link"))
  if (any(is.na(scores)) || sd(scores) < 1e-9) return(NULL)
  refit <- try(coxph(y ~ scores), silent = TRUE)
  if (inherits(refit, "try-error")) return(NULL)
  probs <- 1 - summary(survfit(refit, newdata = data.frame(scores = scores)),
                       times = 60, extend = TRUE)$surv
  return(list(scores = scores, probs = as.numeric(probs)))
}

map_to_3_tiers <- function(risk_vec) {
  if (length(unique(risk_vec)) < 2) return(rep(2, length(risk_vec)))
  brks <- unique(quantile(risk_vec, probs = seq(0, 1, by = 1/3), na.rm = TRUE))
  if (length(brks) < 2) return(rep(2, length(risk_vec)))
  as.numeric(cut(risk_vec, breaks = brks, include.lowest = TRUE, labels = FALSE))
}

drop_single_level_factors <- function(df, pool) {
  bad <- pool[sapply(pool, function(v) {
    x <- df[[v]]
    if (is.factor(x) || is.character(x)) length(unique(na.omit(x))) < 2 else FALSE
  })]
  setdiff(pool, bad)
}

logrank_per_df <- function(time, event, groups) {
  groups   <- as.factor(groups)
  n_groups <- length(unique(groups))
  if (n_groups < 2) return(0)
  fit <- try(survdiff(Surv(time, event) ~ groups), silent = TRUE)
  if (inherits(fit, "try-error")) return(0)
  fit$chisq / (n_groups - 1)
}

safe_model_matrix <- function(df, pool) {
  bad <- sapply(pool, function(v) {
    x <- df[[v]]
    (is.factor(x) || is.character(x)) && length(unique(na.omit(x))) < 2
  })
  pool_clean <- pool[!bad]
  if (length(pool_clean) == 0) return(NULL)
  try(model.matrix(~ ., data = df[, pool_clean, drop = FALSE])[, -1, drop = FALSE],
      silent = TRUE)
}

calc_idi <- function(p_ref, p_chal, is_death) {
  is_surv <- !is_death
  (mean(p_chal[is_death], na.rm = TRUE) - mean(p_ref[is_death], na.rm = TRUE)) +
    (mean(p_ref[is_surv],  na.rm = TRUE) - mean(p_chal[is_surv],  na.rm = TRUE))
}

# --- NEW: helpers for refitting rpart on permuted data ----------------------
split_vars_of_fit <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return(character(0))
  as.character(fit$frame$var[fit$frame$var != "<leaf>"])
}

fit_rpart_4leaves <- function(formula, data) {
  fit <- try(rpart(formula, data = data, method = "exp",
                   control = rpart.control(maxdepth = 2)), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  fit
}

build_staged_clin_omics <- function(df_use, clin_pool, omic_pool) {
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
# BOOTSTRAP: fix model predictions, resample rows only (consistent with script 4)
# ==============================================================================
bootstrap_idi_shootout <- function(df, p_ref_full, p_int_full, B = 1000, seed = 42) {
  set.seed(seed)
  evt_idx   <- which(df$outcome_60daydeath == 1)
  noevt_idx <- which(df$outcome_60daydeath == 0)
  boot_vals <- sapply(seq_len(B), function(b) {
    idx      <- c(sample(evt_idx,   length(evt_idx),   replace = TRUE),
                  sample(noevt_idx, length(noevt_idx), replace = TRUE))
    is_death <- df$outcome_60daydeath[idx] == 1
    calc_idi(p_ref_full[idx], p_int_full[idx], is_death)
  })
  list(
    ci_lo     = quantile(boot_vals, 0.025, na.rm = TRUE),
    ci_hi     = quantile(boot_vals, 0.975, na.rm = TRUE),
    boot_vals = boot_vals
  )
}

# ==============================================================================
# CORE METRICS FUNCTION: fit models on a (possibly permuted) df, return IDI+LR
# refit_rpart = FALSE  -> rpart arms use the LOADED prefit trees (observed)
# refit_rpart = TRUE   -> rpart arms REFIT the integrated tree on df (permutation)
# ==============================================================================
get_model_metrics_core <- function(df, clin_pool, omic_pool,
                                   fit_ref_rpart     = NULL,
                                   fit_int_rpart_par = NULL,
                                   fit_int_rpart_stg = NULL,
                                   x_ref_precomp     = NULL,
                                   x_int_precomp     = NULL,
                                   refit_rpart       = FALSE) {
  y_all    <- Surv(df$intub_to_event, df$outcome_60daydeath)
  is_death <- df$outcome_60daydeath == 1
  results  <- list()
  
  model_keys <- c("rpart_parallel", "rpart_staged", "ctree", "glmnet", "rsf", "coxboost")
  
  for (m in model_keys) {
    p_ref <- p_int <- NULL
    lr_ref <- lr_int <- lr_gain <- idi <- 0
    
    tryCatch({
      if (m == "rpart_parallel") {
        if (is.null(fit_ref_rpart)) stop("missing rpart ref tree")
        # reference (clinical-only) tree: unaffected by omics permutation
        p_ref    <- get_standard_prob_60(df, predict(fit_ref_rpart, newdata = df))
        leaf_ref <- factor(predict(fit_ref_rpart, newdata = df))
        # integrated tree: refit on (permuted) df if requested, else prefit
        if (refit_rpart) {
          f_int   <- stats::as.formula(paste("Surv(intub_to_event, outcome_60daydeath) ~",
                                             paste(c(clin_pool, omic_pool), collapse = " + ")))
          fit_par <- fit_rpart_4leaves(f_int, df)
          if (is.null(fit_par)) stop("rpart parallel refit failed")
        } else {
          if (is.null(fit_int_rpart_par)) stop("missing rpart int tree")
          fit_par <- fit_int_rpart_par
        }
        p_int    <- get_standard_prob_60(df, predict(fit_par, newdata = df))
        leaf_int <- factor(predict(fit_par, newdata = df))
        lr_ref   <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, leaf_ref)
        lr_int   <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, leaf_int)
        
      } else if (m == "rpart_staged") {
        if (is.null(fit_ref_rpart)) stop("missing rpart ref tree")
        p_ref    <- get_standard_prob_60(df, predict(fit_ref_rpart, newdata = df))
        leaf_ref <- factor(predict(fit_ref_rpart, newdata = df))
        if (refit_rpart) {
          sp      <- build_staged_clin_omics(df, clin_pool, omic_pool)
          fit_stg <- if (!is.null(sp$combined)) sp$combined else sp$clin
          if (is.null(fit_stg)) stop("rpart staged refit failed")
        } else {
          if (is.null(fit_int_rpart_stg)) stop("missing rpart staged tree")
          fit_stg <- fit_int_rpart_stg
        }
        p_int    <- get_standard_prob_60(df, predict(fit_stg, newdata = df))
        leaf_int <- factor(predict(fit_stg, newdata = df))
        lr_ref   <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, leaf_ref)
        lr_int   <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, leaf_int)
        
      } else if (m == "ctree") {
        f_ref <- fit_ctree_4leaves(df, clin_pool)
        f_int <- fit_ctree_4leaves(df, c(clin_pool, omic_pool))
        if (is.null(f_ref$fit) || is.null(f_int$fit)) stop("ctree fit failed")
        nodes_ref <- stats::predict(f_ref$fit, newdata = df, type = "node")
        nodes_int <- stats::predict(f_int$fit, newdata = df, type = "node")
        p_ref  <- get_standard_prob_60(df, nodes_ref)
        p_int  <- get_standard_prob_60(df, nodes_int)
        lr_ref <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, nodes_ref)
        lr_int <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, nodes_int)
        
      } else if (m == "glmnet") {
        x_int <- if (!is.null(x_int_precomp)) x_int_precomp else {
          df_imp <- df %>%
            mutate(across(where(is.numeric),   ~ifelse(is.na(.), median(., na.rm = TRUE), .))) %>%
            mutate(across(where(is.factor),    ~ifelse(is.na(.), levels(.)[1], as.character(.)))) %>%
            mutate(across(where(is.character), ~ifelse(is.na(.), names(sort(table(.), decreasing = TRUE))[1], .)))
          safe_model_matrix(df_imp, c(clin_pool, omic_pool))
        }
        if (is.null(x_ref_precomp) || is.null(x_int) ||
            inherits(x_ref_precomp, "try-error") || inherits(x_int, "try-error")) stop("bad matrices")
        r_ref <- get_enet_preds_robust(x_ref_precomp, y_all)
        r_int <- get_enet_preds_robust(x_int, y_all)
        if (is.null(r_ref) || is.null(r_int)) stop("glmnet fit failed")
        p_ref  <- r_ref$probs
        p_int  <- r_int$probs
        lr_ref <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, map_to_3_tiers(p_ref))
        lr_int <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, map_to_3_tiers(p_int))
        
      } else if (m == "rsf") {
        p_ref <- get_rsf_preds(df, clin_pool,               y_all, ntree = 200)
        p_int <- get_rsf_preds(df, c(clin_pool, omic_pool), y_all, ntree = 200)
        if (is.null(p_ref) || is.null(p_int)) stop("rsf fit failed")
        lr_ref <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, map_to_3_tiers(p_ref))
        lr_int <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, map_to_3_tiers(p_int))
        
      } else if (m == "coxboost") {
        r_ref <- get_boost_preds(df, clin_pool,               y_all, mstop = 200)
        r_int <- get_boost_preds(df, c(clin_pool, omic_pool), y_all, mstop = 200)
        if (is.null(r_ref) || is.null(r_int)) stop("coxboost fit failed")
        p_ref  <- r_ref$probs
        p_int  <- r_int$probs
        lr_ref <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, map_to_3_tiers(p_ref))
        lr_int <- logrank_per_df(df$intub_to_event, df$outcome_60daydeath, map_to_3_tiers(p_int))
      }
      
      if (!is.null(p_ref) && !is.null(p_int)) {
        lr_gain <- lr_int - lr_ref
        idi     <- calc_idi(p_ref, p_int, is_death)
      }
      
    }, error = function(e) message("  core error [", m, "]: ", e$message))
    
    results[[m]] <- list(
      p_ref = p_ref, p_int = p_int,
      lr_ref = lr_ref, lr_int = lr_int, lr_gain = lr_gain, idi = idi
    )
  }
  
  results
}

# ==============================================================================
# MAIN FUNCTION: observed metrics + bootstrap CIs + permutation p-values
# ==============================================================================
get_model_metrics_full <- function(df, clin_pool, omic_pool,
                                   fit_ref_rpart     = NULL,
                                   fit_int_rpart_par = NULL,
                                   fit_int_rpart_stg = NULL,
                                   x_ref_precomp     = NULL,
                                   x_int_precomp     = NULL,
                                   B = 1000, n_perm = 1000, seed = 42) {
  
  clin_pool <- drop_single_level_factors(df, clin_pool)
  omic_pool <- drop_single_level_factors(df, omic_pool)
  
  # --- observed: rpart uses LOADED prefit trees (refit_rpart = FALSE) ---
  message("    Fitting observed models...")
  obs <- get_model_metrics_core(
    df, clin_pool, omic_pool,
    fit_ref_rpart, fit_int_rpart_par, fit_int_rpart_stg,
    x_ref_precomp, x_int_precomp,
    refit_rpart = FALSE
  )
  
  # --- bootstrap CIs on observed predictions ---
  message("    Bootstrapping CIs...")
  model_keys <- c("rpart_parallel", "rpart_staged", "ctree", "glmnet", "rsf", "coxboost")
  
  boot_res <- lapply(setNames(model_keys, model_keys), function(m) {
    p_ref <- obs[[m]]$p_ref
    p_int <- obs[[m]]$p_int
    if (is.null(p_ref) || is.null(p_int))
      return(list(ci_lo = NA, ci_hi = NA, boot_vals = rep(NA, B)))
    bootstrap_idi_shootout(df, p_ref, p_int, B = B, seed = seed)
  })
  
  # --- permutation null: ALL models refit on permuted data (refit_rpart = TRUE) ---
  message("    Running permutation test (n=", n_perm, ")...")
  cl <- makeCluster(N_CORES)
  registerDoParallel(cl)
  
  null_list <- foreach(
    p         = seq_len(n_perm),
    .packages = c("survival", "rpart", "partykit", "glmnet",
                  "randomForestSRC", "mboost", "dplyr"),
    .export   = c("get_model_metrics_core", "get_standard_prob_60",
                  "fit_ctree_4leaves", "get_enet_preds_robust",
                  "get_rsf_preds", "get_boost_preds",
                  "map_to_3_tiers", "drop_single_level_factors",
                  "logrank_per_df", "safe_model_matrix", "calc_idi",
                  "split_vars_of_fit", "fit_rpart_4leaves",
                  "build_staged_clin_omics")
  ) %dopar% {
    set.seed(seed + p)
    df_perm <- df
    perm_idx <- sample(nrow(df))
    df_perm[, omic_pool] <- df[perm_idx, omic_pool]
    get_model_metrics_core(
      df_perm, clin_pool, omic_pool,
      fit_ref_rpart, fit_int_rpart_par, fit_int_rpart_stg,
      x_ref_precomp, NULL,        # rebuild x_int from permuted data
      refit_rpart = TRUE          # <-- rpart arms refit on permuted data
    )
  }
  
  stopCluster(cl)
  
  # --- assemble results ---
  results <- lapply(setNames(model_keys, model_keys), function(m) {
    obs_idi     <- obs[[m]]$idi
    obs_lr_gain <- obs[[m]]$lr_gain
    
    null_idi  <- sapply(null_list, function(x) x[[m]]$idi)
    null_lr   <- sapply(null_list, function(x) x[[m]]$lr_gain)
    
    pval_idi <- (sum(null_idi >= obs_idi, na.rm = TRUE) + 1) / (n_perm + 1)
    pval_lr  <- (sum(null_lr  >= obs_lr_gain, na.rm = TRUE) + 1) / (n_perm + 1)
    
    list(
      idi_obs   = obs_idi,
      idi_lo    = boot_res[[m]]$ci_lo,
      idi_hi    = boot_res[[m]]$ci_hi,
      idi_pval  = pval_idi,
      lr_ref    = obs[[m]]$lr_ref,
      lr_int    = obs[[m]]$lr_int,
      lr_gain   = obs_lr_gain,
      lr_pval   = pval_lr,
      boot_vals = boot_res[[m]]$boot_vals
    )
  })
  
  results
}

# --- 4. EXECUTION LOOP ---
all_results <- list()

for (nm in landmark_levels) {
  message("\n>>> [", which(landmark_levels == nm), "/", length(landmark_levels),
          "] Landmark: ", nm)
  
  df_orig <- lm_slope_sets[[nm]] %>% ungroup() %>% filter(!is.na(outcome_60daydeath))
  
  clin_slope_names <- paste0(numericcov, "_slope")
  clin_pool <- intersect(names(df_orig), c(numericcov, categoricalcov, clin_slope_names))
  omic_pool <- setdiff(names(df_orig), c(clin_pool, vars_to_exclude, vars_to_remove))
  
  message("    Clin vars: ", length(clin_pool), " | Omic vars: ", length(omic_pool),
          " | N: ", nrow(df_orig))
  
  df_imp <- df_orig %>%
    mutate(across(where(is.numeric),   ~ifelse(is.na(.), median(., na.rm = TRUE), .))) %>%
    mutate(across(where(is.factor),    ~ifelse(is.na(.), levels(.)[1], as.character(.)))) %>%
    mutate(across(where(is.character), ~ifelse(is.na(.), names(sort(table(.), decreasing = TRUE))[1], .)))
  
  clin_pool_clean <- drop_single_level_factors(df_orig, clin_pool)
  omic_pool_clean <- drop_single_level_factors(df_orig, omic_pool)
  
  x_ref_precomp <- safe_model_matrix(df_imp, clin_pool_clean)
  x_int_precomp <- safe_model_matrix(df_imp, c(clin_pool_clean, omic_pool_clean))
  if (inherits(x_ref_precomp, "try-error")) x_ref_precomp <- NULL
  if (inherits(x_int_precomp, "try-error")) x_int_precomp <- NULL
  
  fit_ref_rpart     <- slope_trees_clinonly4[[nm]]
  fit_int_rpart_par <- slope_trees_clin_omics4[[nm]]
  fit_int_rpart_stg <- if (!is.null(slope_trees_clin_omics[[nm]]$combined))
    slope_trees_clin_omics[[nm]]$combined else
      slope_trees_clin_omics[[nm]]$clin
  
  lm_res <- get_model_metrics_full(
    df                = df_orig,
    clin_pool         = clin_pool,
    omic_pool         = omic_pool,
    fit_ref_rpart     = fit_ref_rpart,
    fit_int_rpart_par = fit_int_rpart_par,
    fit_int_rpart_stg = fit_int_rpart_stg,
    x_ref_precomp     = x_ref_precomp,
    x_int_precomp     = x_int_precomp,
    B = N_BOOT, n_perm = N_PERM, seed = GLOBAL_SEED
  )
  
  all_results[[nm]] <- lm_res
  saveRDS(lm_res, file = paste0("shootout_refit_", nm, ".rds"))
  message("    >>> ", nm, " saved.\n")
}

saveRDS(all_results, file = "shootout_refit_all_landmarks.rds")
message("\n============================\nALL LANDMARKS COMPLETE\n============================\n")

# --- 5. FLATTEN TO DATA FRAME ---
model_keys <- c("rpart_parallel", "rpart_staged", "ctree", "glmnet", "rsf", "coxboost")

results_df <- bind_rows(lapply(landmark_levels, function(nm) {
  bind_rows(lapply(model_keys, function(m) {
    r <- all_results[[nm]][[m]]
    data.frame(
      Landmark  = nm,
      Model     = m,
      IDI_Obs   = r$idi_obs,
      IDI_lo    = r$idi_lo,
      IDI_hi    = r$idi_hi,
      IDI_pval  = r$idi_pval,
      LR_Ref    = r$lr_ref,
      LR_Int    = r$lr_int,
      LR_Gain   = r$lr_gain,
      LR_pval   = r$lr_pval
    )
  }))
}))

saveRDS(results_df, file = "shootout_results_df.rds")