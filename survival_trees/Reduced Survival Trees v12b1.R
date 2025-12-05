library(survival)
library(rpart)
library(dplyr)
library(gt)

# Assumed pre-exists:
# lm_locf_sets, lm_slope_sets
# numericcov, categoricalcov  (clinical pools)
# transcriptome_reduced (needed to identify which vars are genes vs microbes)

# ---- helpers ---------------------------------------------------------------

# clin-only: try to prune toward exactly 1 split (with shallow tree upstream)
prune_to_1 <- function(fit) {
  ctab <- fit$cptable
  ok   <- ctab[ctab[, "nsplit"] == 1, , drop = FALSE]
  if (nrow(ok) > 0) {
    cp_use <- ok[1, "CP"]  # exactly 1 split if available
  } else {
    # fallback: smallest >0 splits if any; else best rel error (no splits)
    alt <- ctab[ctab[, "nsplit"] > 0, , drop = FALSE]
    cp_use <- if (nrow(alt) > 0) {
      alt[which.min(alt[, "nsplit"]), "CP"]
    } else {
      ctab[which.min(ctab[, "rel error"]), "CP"]
    }
  }
  rpart::prune(fit, cp = cp_use)
}

# generic tree: prune toward ≤4 leaves (≤3 splits)
prune_to_4_leaves <- function(fit) {
  ctab <- fit$cptable
  cand <- ctab[ctab[, "nsplit"] %in% 1:3, , drop = FALSE]  # ≤3 splits → ≤4 leaves
  if (nrow(cand) == 0L) {
    cand <- ctab[ctab[, "nsplit"] > 0, , drop = FALSE]
  }
  if (nrow(cand) == 0L) {
    cp_use <- ctab[which.min(ctab[, "rel error"]), "CP"]
  } else {
    ns_max <- max(cand[, "nsplit"])
    cand2  <- cand[cand[, "nsplit"] == ns_max, , drop = FALSE]
    cp_use <- cand2[which.min(cand2[, "xerror"]), "CP"]
  }
  rpart::prune(fit, cp = cp_use)
}

# log-rank chi-square for grouping (0 if not computable)
logrank_chisq <- function(time, status, grp) {
  if (is.null(grp) || length(unique(grp)) < 2L) return(0)
  s <- try(survival::survdiff(Surv(time, status) ~ grp), silent = TRUE)
  if (inherits(s, "try-error")) return(0)
  unname(if (is.null(s$chisq)) 0 else s$chisq)
}

# leaf deviance (smaller = better separation)
leaf_deviance <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return(NA_real_)
  fr <- fit$frame
  sum(fr$dev[fr$var == "<leaf>"])
}

# variance explained (1 - leaf dev / root dev)
grab_var_explained <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return(NA_real_)
  fr <- fit$frame
  root_dev <- fr$dev[1]
  leaf_dev <- sum(fr$dev[fr$var == "<leaf>"])
  if (is.na(root_dev) || root_dev == 0) return(NA_real_)
  1 - (leaf_dev / root_dev)
}

# internal CV error (xerror; smaller = better)
grab_xerror <- function(fit) {
  if (is.null(fit) || is.null(fit$cptable)) return(NA_real_)
  suppressWarnings(min(fit$cptable[, "xerror"], na.rm = TRUE))
}

# leaf event-rate spread (max leaf event rate - min leaf event rate)
leaf_event_spread <- function(fit) {
  if (is.null(fit$y) || is.null(fit$where)) return(NA_real_)
  # y: columns are time, status (for method = "exp")
  status <- fit$y[, 2]
  grp    <- fit$where
  # mean event rate per leaf
  leaf_rates <- tapply(status, grp, function(z) mean(z, na.rm = TRUE))
  leaf_rates <- as.numeric(leaf_rates)
  if (!length(leaf_rates) || all(is.na(leaf_rates))) return(NA_real_)
  if (length(leaf_rates) <= 1L) return(0)
  max(leaf_rates, na.rm = TRUE) - min(leaf_rates, na.rm = TRUE)
}

# Extract ordered split variable names
split_vars_of_fit <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return(character(0))
  as.character(fit$frame$var[fit$frame$var != "<leaf>"])
}

# single clin+omics builder with staged anchor, ≤4 leaves
build_staged_clin_omics <- function(df_use, clin_pool, omic_pool,
                                    minsplit = 20, minbucket = 7,
                                    cp = 0.001, maxdepth = 5) {
  
  ## ---- 1) clinical-only (forced ~1 split) ------------------------------
  df_clin <- df_use[, intersect(
    names(df_use),
    c(clin_pool, "intub_to_event", "outcome_60daydeath")
  ), drop = FALSE]
  
  fit_clin_raw <- rpart(
    Surv(intub_to_event, outcome_60daydeath) ~ .,
    data   = df_clin,
    method = "exp",
    control = rpart.control(
      minsplit  = minsplit,
      minbucket = minbucket,
      cp        = cp,
      maxdepth  = 1   # shallow: at most 1 split
    )
  )
  
  fit_clin <- prune_to_1(fit_clin_raw)
  
  grp_clin <- factor(fit_clin$where)
  time     <- df_use$intub_to_event
  status   <- df_use$outcome_60daydeath
  
  base_lr   <- logrank_chisq(time, status, grp_clin)
  base_dev  <- leaf_deviance(fit_clin)
  base_xerr <- grab_xerror(fit_clin)
  base_vexp <- grab_var_explained(fit_clin)
  base_evsp <- leaf_event_spread(fit_clin)
  
  clin_used <- split_vars_of_fit(fit_clin)
  
  # if clin-only has no split, we don't have an anchor clinical variable
  if (!length(clin_used)) {
    return(list(
      clin           = fit_clin,
      combined       = NULL,
      logrank_before = base_lr,
      logrank_after  = base_lr,
      vexp_before    = base_vexp,
      vexp_after     = base_vexp,
      evsp_before    = base_evsp,
      evsp_after     = base_evsp
    ))
  }
  
  ## ---- 2) clin+omics combined tree: only anchor clinical + omics --------
  anchor_clin <- intersect(clin_used, names(df_use))  # should be length 1
  omic_vars_in_df <- intersect(names(df_use), omic_pool)
  
  if (length(anchor_clin) == 0L || length(omic_vars_in_df) == 0L) {
    # no anchor or no omics available -> just return clin-only
    return(list(
      clin           = fit_clin,
      combined       = NULL,
      logrank_before = base_lr,
      logrank_after  = base_lr,
      vexp_before    = base_vexp,
      vexp_after     = base_vexp,
      evsp_before    = base_evsp,
      evsp_after     = base_evsp
    ))
  }
  
  all_vars <- c(anchor_clin, omic_vars_in_df)
  all_vars <- setdiff(all_vars, c("intub_to_event", "outcome_60daydeath"))
  
  df_comb <- df_use[, c("intub_to_event", "outcome_60daydeath", all_vars),
                    drop = FALSE]
  
  fit_comb_raw <- rpart(
    Surv(intub_to_event, outcome_60daydeath) ~ .,
    data   = df_comb,
    method = "exp",
    control = rpart.control(
      minsplit  = minsplit,
      minbucket = minbucket,
      cp        = cp,
      maxdepth  = maxdepth   # combined can be deeper but will be pruned
    )
  )
  
  if (is.null(fit_comb_raw$frame) || is.null(fit_comb_raw$cptable)) {
    return(list(
      clin           = fit_clin,
      combined       = NULL,
      logrank_before = base_lr,
      logrank_after  = base_lr,
      vexp_before    = base_vexp,
      vexp_after     = base_vexp,
      evsp_before    = base_evsp,
      evsp_after     = base_evsp
    ))
  }
  
  ctab <- fit_comb_raw$cptable
  cand <- ctab[ctab[, "nsplit"] %in% 1:3, , drop = FALSE]  # target ≤3 splits
  if (nrow(cand) == 0L) {
    cand <- ctab[ctab[, "nsplit"] > 0, , drop = FALSE]
  }
  
  best_fit   <- NULL
  best_lr    <- -Inf
  best_dev   <- Inf
  best_xerr  <- Inf
  best_vexp  <- -Inf
  best_evsp  <- -Inf
  
  eps  <- 1e-8
  eps2 <- 1e-8
  
  if (nrow(cand) > 0L) {
    for (ii in seq_len(nrow(cand))) {
      cp_use   <- cand[ii, "CP"]
      fit_cand <- rpart::prune(fit_comb_raw, cp = cp_use)
      
      # explicit guard: enforce ≤3 splits and ≤4 leaves on the pruned tree
      n_splits <- sum(fit_cand$frame$var != "<leaf>")
      n_leaves <- sum(fit_cand$frame$var == "<leaf>")
      if (n_splits > 3L || n_leaves > 4L) next
      
      sv <- split_vars_of_fit(fit_cand)
      if (!length(sv)) next
      
      # must use the anchor clinical variable
      if (!all(anchor_clin %in% sv)) next
      
      # must use at least one omics variable
      if (!any(sv %in% omic_vars_in_df)) next
      
      grp_cand  <- factor(fit_cand$where)
      lr_cand   <- logrank_chisq(time, status, grp_cand)
      dev_cand  <- leaf_deviance(fit_cand)
      xerr_cand <- grab_xerror(fit_cand)
      vexp_cand <- grab_var_explained(fit_cand)
      evsp_cand <- leaf_event_spread(fit_cand)
      
      # among structurally valid candidates, pick "best"
      better <- FALSE
      
      if (lr_cand > best_lr + eps) {
        better <- TRUE
      } else if (abs(lr_cand - best_lr) <= eps &&
                 is.finite(dev_cand) && is.finite(best_dev) &&
                 dev_cand < best_dev - eps2) {
        better <- TRUE
      } else if (abs(lr_cand - best_lr) <= eps &&
                 (!is.finite(dev_cand) || !is.finite(best_dev) ||
                  abs(dev_cand - best_dev) <= eps2) &&
                 is.finite(xerr_cand) && is.finite(best_xerr) &&
                 xerr_cand < best_xerr - eps2) {
        better <- TRUE
      } else if (abs(lr_cand - best_lr) <= eps &&
                 (!is.finite(dev_cand) || !is.finite(best_dev) ||
                  abs(dev_cand - best_dev) <= eps2) &&
                 (!is.finite(xerr_cand) || !is.finite(best_xerr) ||
                  abs(xerr_cand - best_xerr) <= eps2) &&
                 is.finite(vexp_cand) && is.finite(best_vexp) &&
                 vexp_cand > best_vexp + eps2) {
        better <- TRUE
      } else if (abs(lr_cand - best_lr) <= eps &&
                 (!is.finite(dev_cand) || !is.finite(best_dev) ||
                  abs(dev_cand - best_dev) <= eps2) &&
                 (!is.finite(xerr_cand) || !is.finite(best_xerr) ||
                  abs(xerr_cand - best_xerr) <= eps2) &&
                 (!is.finite(vexp_cand) || !is.finite(best_vexp) ||
                  abs(vexp_cand - best_vexp) <= eps2) &&
                 is.finite(evsp_cand) && is.finite(best_evsp) &&
                 evsp_cand > best_evsp + eps2) {
        better <- TRUE
      }
      
      if (better || is.null(best_fit)) {
        best_lr    <- lr_cand
        best_dev   <- dev_cand
        best_xerr  <- xerr_cand
        best_vexp  <- vexp_cand
        best_evsp  <- evsp_cand
        best_fit   <- fit_cand
      }
    }
  }
  
  if (is.null(best_fit)) {
    return(list(
      clin           = fit_clin,
      combined       = NULL,
      logrank_before = base_lr,
      logrank_after  = base_lr,
      vexp_before    = base_vexp,
      vexp_after     = base_vexp,
      evsp_before    = base_evsp,
      evsp_after     = base_evsp
    ))
  } else {
    return(list(
      clin           = fit_clin,
      combined       = best_fit,
      logrank_before = base_lr,
      logrank_after  = best_lr,
      vexp_before    = base_vexp,
      vexp_after     = best_vexp,
      evsp_before    = base_evsp,
      evsp_after     = best_evsp
    ))
  }
}

# Count splits/leaves for clin+omics object (combined tree if available)
count_splits_leaves_staged <- function(obj) {
  if (!is.null(obj$combined) && !is.null(obj$combined$frame)) {
    s <- sum(obj$combined$frame$var != "<leaf>")
    l <- sum(obj$combined$frame$var == "<leaf>")
  } else {
    s <- sum(obj$clin$frame$var != "<leaf>")
    l <- sum(obj$clin$frame$var == "<leaf>")
  }
  list(
    n_splits = min(3L, s),
    n_leaves = min(4L, l)
  )
}

# ---- main loop -------------------------------------------------------------

# Initialize Lists
locf_trees_clin_omics    <- list()
locf_trees_clin_omics4   <- list()
locf_trees_clinonly      <- list()
locf_trees_clinonly4     <- list()
locf_trees_omics4        <- list()
# NEW: Clinical + Microbe Only
locf_trees_clin_micro4   <- list()

slope_trees_clin_omics   <- list()
slope_trees_clin_omics4  <- list()
slope_trees_clinonly     <- list()
slope_trees_clinonly4    <- list()
slope_trees_omics4       <- list()
# NEW: Clinical + Microbe Only
slope_trees_clin_micro4  <- list()

# Define variables to exclude to prevent target leakage
vars_to_exclude <- c("intub_to_event", "outcome_60daydeath", "time_from_landmark", "landmark_time", "last_omics_day", "subject_id", "post_intub_daynum", "days_since_omics")

# Identify Gene Names to Exclude for the "Microbiome Only" model
# (Assumes 'transcriptome_reduced' exists from previous steps)
gene_names_to_exclude <- make.names(rownames(transcriptome_reduced))

# --- LOOP START ---
for (nm in names(lm_locf_sets)) {
  
  # ============================================================================
  # MODE 1: LOCF (Hybrid Magnitude)
  # ============================================================================
  df <- lm_locf_sets[[nm]]
  df <- df[!is.na(df$intub_to_event) & !is.na(df$outcome_60daydeath), , drop = FALSE]
  df_use <- df[, setdiff(names(df), c("subject_id","post_intub_daynum")), drop = FALSE]
  
  clin_pool <- intersect(names(df_use), c(numericcov, categoricalcov))
  # Omics pool includes 'days_since_omics' and all omics vars
  omic_pool <- setdiff(names(df_use), c(clin_pool, vars_to_exclude))
  
  # NEW: Clinical + Microbe Pool (Remove Genes)
  clin_micro_pool <- setdiff(c(clin_pool, omic_pool), gene_names_to_exclude)
  
  # 1. clin-only (~1 split)
  fit_locf_clin_raw <- rpart(
    Surv(intub_to_event, outcome_60daydeath) ~ .,
    data = df_use[, c("intub_to_event","outcome_60daydeath", clin_pool), drop = FALSE],
    method = "exp",
    control = rpart.control(minsplit = 20, minbucket = 7, cp = 0.001, maxdepth = 1)
  )
  fit_locf_clin <- prune_to_1(fit_locf_clin_raw)
  locf_trees_clinonly[[nm]] <- fit_locf_clin
  
  # 2. clin-only (up to 4 leaves)
  fit_locf_clin4_raw <- rpart(
    Surv(intub_to_event, outcome_60daydeath) ~ .,
    data = df_use[, c("intub_to_event","outcome_60daydeath", clin_pool), drop = FALSE],
    method = "exp",
    control = rpart.control(minsplit = 20, minbucket = 7, cp = 0.001, maxdepth = 5)
  )
  fit_locf_clin4 <- prune_to_4_leaves(fit_locf_clin4_raw)
  locf_trees_clinonly4[[nm]] <- fit_locf_clin4
  
  # 3. staged clin+omics (up to 4 leaves)
  locf_trees_clin_omics[[nm]] <- build_staged_clin_omics(
    df_use    = df_use,
    clin_pool = clin_pool,
    omic_pool = omic_pool,
    minsplit  = 20, minbucket = 7, cp = 0.001, maxdepth = 5
  )
  
  # 4. non-staged clin+omics (up to 4 leaves)
  if (length(omic_pool) > 0L) {
    fit_locf_clinomics4_raw <- rpart(
      Surv(intub_to_event, outcome_60daydeath) ~ .,
      data = df_use[, c("intub_to_event","outcome_60daydeath", clin_pool, omic_pool), drop = FALSE],
      method = "exp",
      control = rpart.control(minsplit = 20, minbucket = 7, cp = 0.001, maxdepth = 5)
    )
    fit_locf_clinomics4 <- prune_to_4_leaves(fit_locf_clinomics4_raw)
    locf_trees_clin_omics4[[nm]] <- fit_locf_clinomics4
  }
  
  # 5. omics-only (up to 4 leaves)
  if (length(omic_pool) > 0L) {
    fit_locf_omics4_raw <- rpart(
      Surv(intub_to_event, outcome_60daydeath) ~ .,
      data = df_use[, c("intub_to_event","outcome_60daydeath", omic_pool), drop = FALSE],
      method = "exp",
      control = rpart.control(minsplit = 20, minbucket = 7, cp = 0.001, maxdepth = 5)
    )
    fit_locf_omics4 <- prune_to_4_leaves(fit_locf_omics4_raw)
    locf_trees_omics4[[nm]] <- fit_locf_omics4
  }
  
  # 6. NEW: Clinical + Microbiome Only (No Genes)
  if (length(clin_micro_pool) > 0L) {
    fit_locf_clinmicro4_raw <- rpart(
      Surv(intub_to_event, outcome_60daydeath) ~ .,
      data = df_use[, c("intub_to_event","outcome_60daydeath", clin_micro_pool), drop = FALSE],
      method = "exp",
      control = rpart.control(minsplit = 20, minbucket = 7, cp = 0.001, maxdepth = 5)
    )
    fit_locf_clinmicro4 <- prune_to_4_leaves(fit_locf_clinmicro4_raw)
    locf_trees_clin_micro4[[nm]] <- fit_locf_clinmicro4
  }
  
  # ============================================================================
  # MODE 2: SLOPE (Hybrid Magnitude + Hybrid Slope)
  # ============================================================================
  df2 <- lm_slope_sets[[nm]]
  df2 <- df2[!is.na(df2$intub_to_event) & !is.na(df2$outcome_60daydeath), , drop = FALSE]
  df2_use <- df2[, setdiff(names(df2), c("subject_id","post_intub_daynum")), drop = FALSE]
  
  # Clinical Pool includes Raw + Clinical Slopes
  clin_slopes <- grep("_slope$", names(df2_use), value = TRUE)
  clin_slopes_only <- intersect(clin_slopes, paste0(numericcov, "_slope"))
  
  clin_pool2 <- c(intersect(names(df2_use), c(numericcov, categoricalcov)), clin_slopes_only)
  
  # Omics Pool includes everything else (Raw Omics, Omics Slopes, Recency)
  omic_pool2 <- setdiff(names(df2_use), c(clin_pool2, vars_to_exclude))
  
  # NEW: Clinical + Microbe Pool (Remove Genes and Gene Slopes)
  # Gene names might have "_slope" appended
  gene_slopes <- paste0(gene_names_to_exclude, "_slope")
  all_genes_and_slopes <- c(gene_names_to_exclude, gene_slopes)
  
  clin_micro_pool2 <- setdiff(c(clin_pool2, omic_pool2), all_genes_and_slopes)
  
  # 1. slope clin-only (~1 split)
  fit_slope_clin_raw <- rpart(
    Surv(intub_to_event, outcome_60daydeath) ~ .,
    data = df2_use[, c("intub_to_event","outcome_60daydeath", clin_pool2), drop = FALSE],
    method = "exp",
    control = rpart.control(minsplit = 20, minbucket = 7, cp = 0.001, maxdepth = 1)
  )
  fit_slope_clin <- prune_to_1(fit_slope_clin_raw)
  slope_trees_clinonly[[nm]] <- fit_slope_clin
  
  # 2. slope clin-only (up to 4 leaves)
  fit_slope_clin4_raw <- rpart(
    Surv(intub_to_event, outcome_60daydeath) ~ .,
    data = df2_use[, c("intub_to_event","outcome_60daydeath", clin_pool2), drop = FALSE],
    method = "exp",
    control = rpart.control(minsplit = 20, minbucket = 7, cp = 0.001, maxdepth = 5)
  )
  fit_slope_clin4 <- prune_to_4_leaves(fit_slope_clin4_raw)
  slope_trees_clinonly4[[nm]] <- fit_slope_clin4
  
  # 3. staged clin+omics
  slope_trees_clin_omics[[nm]] <- build_staged_clin_omics(
    df_use    = df2_use,
    clin_pool = clin_pool2,
    omic_pool = omic_pool2,
    minsplit  = 20, minbucket = 7, cp = 0.001, maxdepth = 5
  )
  
  # 4. non-staged clin+omics
  if (length(omic_pool2) > 0L) {
    fit_slope_clinomics4_raw <- rpart(
      Surv(intub_to_event, outcome_60daydeath) ~ .,
      data = df2_use[, c("intub_to_event","outcome_60daydeath", clin_pool2, omic_pool2), drop = FALSE],
      method = "exp",
      control = rpart.control(minsplit = 20, minbucket = 7, cp = 0.001, maxdepth = 5)
    )
    fit_slope_clinomics4 <- prune_to_4_leaves(fit_slope_clinomics4_raw)
    slope_trees_clin_omics4[[nm]] <- fit_slope_clinomics4
  }
  
  # 5. omics-only
  if (length(omic_pool2) > 0L) {
    fit_slope_omics4_raw <- rpart(
      Surv(intub_to_event, outcome_60daydeath) ~ .,
      data = df2_use[, c("intub_to_event","outcome_60daydeath", omic_pool2), drop = FALSE],
      method = "exp",
      control = rpart.control(minsplit = 20, minbucket = 7, cp = 0.001, maxdepth = 5)
    )
    fit_slope_omics4 <- prune_to_4_leaves(fit_slope_omics4_raw)
    slope_trees_omics4[[nm]] <- fit_slope_omics4
  }
  
  # 6. NEW: Clinical + Microbiome Only (No Genes)
  if (length(clin_micro_pool2) > 0L) {
    fit_slope_clinmicro4_raw <- rpart(
      Surv(intub_to_event, outcome_60daydeath) ~ .,
      data = df2_use[, c("intub_to_event","outcome_60daydeath", clin_micro_pool2), drop = FALSE],
      method = "exp",
      control = rpart.control(minsplit = 20, minbucket = 7, cp = 0.001, maxdepth = 5)
    )
    fit_slope_clinmicro4 <- prune_to_4_leaves(fit_slope_clinmicro4_raw)
    slope_trees_clin_micro4[[nm]] <- fit_slope_clinmicro4
  }
}

# ---- split summary (caps: n_leaves ≤ 4, n_splits ≤ 3) ----------------------

summarise_clinonly <- function(lst, mode_label, tree_label = "clinonly") {
  if (!length(lst)) return(NULL)
  do.call(rbind, lapply(names(lst), function(nm) {
    fit <- lst[[nm]]
    if (is.null(fit) || is.null(fit$frame) || is.null(fit$where) || is.null(fit$y)) {
      return(NULL)
    }
    grp    <- factor(fit$where)
    time   <- fit$y[,1]
    status <- fit$y[,2]
    lr    <- logrank_chisq(time, status, grp)
    dev   <- leaf_deviance(fit)
    xerr  <- grab_xerror(fit)
    vexp  <- grab_var_explained(fit)
    evsp  <- leaf_event_spread(fit)
    ns    <- min(3L, sum(fit$frame$var != "<leaf>"))
    nl    <- min(4L, sum(fit$frame$var == "<leaf>"))
    
    data.frame(
      landmark          = nm,
      mode              = mode_label,
      tree              = tree_label,
      n_splits          = ns,
      n_leaves          = nl,
      split_vars        = paste(split_vars_of_fit(fit), collapse = " > "),
      logrank           = lr,
      deviance          = dev,
      xerror            = xerr,
      var_explained     = vexp,
      leaf_event_spread = evsp,
      stringsAsFactors  = FALSE
    )
  }))
}

summarise_staged <- function(lst, mode_label) {
  if (!length(lst)) return(NULL)
  do.call(rbind, lapply(names(lst), function(nm) {
    obj <- lst[[nm]]
    fit <- if (!is.null(obj$combined)) obj$combined else obj$clin
    
    grp    <- factor(fit$where)
    time   <- fit$y[,1]
    status <- fit$y[,2]
    lr    <- logrank_chisq(time, status, grp)
    dev   <- leaf_deviance(fit)
    xerr  <- grab_xerror(fit)
    vexp  <- grab_var_explained(fit)
    evsp  <- leaf_event_spread(fit)
    
    sv        <- split_vars_of_fit(fit)
    # Re-derive pools for string summary
    clin_all  <- intersect(sv, c(numericcov, categoricalcov, paste0(numericcov, "_slope")))
    omics_all <- setdiff(sv, c(clin_all, "intub_to_event", "outcome_60daydeath"))
    
    counts <- count_splits_leaves_staged(obj)
    
    data.frame(
      landmark          = nm,
      mode              = mode_label,
      tree              = "clin+omics",
      n_splits          = counts$n_splits,
      n_leaves          = counts$n_leaves,
      split_vars        = paste0(
        "CLIN: ", paste(clin_all, collapse=" > "),
        if (length(omics_all)) paste0(" || OMICS: ", paste(omics_all, collapse=" > ")) else ""
      ),
      logrank           = lr,
      deviance          = dev,
      xerror            = xerr,
      var_explained     = vexp,
      leaf_event_spread = evsp,
      stringsAsFactors  = FALSE
    )
  }))
}

split_summary <- do.call(
  rbind,
  list(
    # LOCF
    summarise_staged(locf_trees_clin_omics,    "LOCF"),
    summarise_clinonly(locf_trees_clin_omics4, "LOCF", "clin+omics4"),
    summarise_clinonly(locf_trees_clinonly,    "LOCF", "clinonly"),
    summarise_clinonly(locf_trees_clinonly4,   "LOCF", "clinonly4"),
    summarise_clinonly(locf_trees_omics4,      "LOCF", "omicsonly4"),
    # NEW: Clinical + Microbe
    summarise_clinonly(locf_trees_clin_micro4, "LOCF", "clin+micro4"),
    
    # SLOPE (Hybrid)
    summarise_staged(slope_trees_clin_omics,   "SLOPE"),
    summarise_clinonly(slope_trees_clin_omics4,"SLOPE", "clin+omics4"),
    summarise_clinonly(slope_trees_clinonly,   "SLOPE", "clinonly"),
    summarise_clinonly(slope_trees_clinonly4,  "SLOPE", "clinonly4"),
    summarise_clinonly(slope_trees_omics4,     "SLOPE", "omicsonly4"),
    # NEW: Clinical + Microbe
    summarise_clinonly(slope_trees_clin_micro4, "SLOPE", "clin+micro4")
  )
)

write.csv(split_summary, "split_summary.csv", row.names = FALSE)

# ---- Mean of all major metrics across timepoints for all models -----------

mean_metrics_table <- split_summary %>%
  select(
    mode,
    tree,
    logrank,
    deviance,
    xerror,
    var_explained,
    leaf_event_spread
  ) %>%
  mutate(
    tree = factor(
      tree,
      levels = c("clinonly", "clinonly4", "omicsonly4", "clin+micro4", "clin+omics", "clin+omics4")
    ),
    mode = factor(
      mode,
      levels = c("LOCF", "SLOPE")
    )
  ) %>%
  group_by(tree, mode) %>%
  summarise(
    mean_logrank          = mean(logrank, na.rm = TRUE),
    mean_deviance         = mean(deviance, na.rm = TRUE),
    mean_xerror           = mean(xerror, na.rm = TRUE),
    mean_var_explained    = mean(var_explained, na.rm = TRUE),
    mean_eventrate_spread = mean(leaf_event_spread, na.rm = TRUE),
    .groups = "drop"
  )

# ---- 1) Round to two significant figures ----
mean_metrics_table_2sf <- mean_metrics_table %>%
  mutate(
    across(
      where(is.numeric),
      ~ signif(.x, 2)
    )
  )

# ---- 2) Build publication-style gt table ----
gt_mean_metrics <- mean_metrics_table_2sf %>%
  gt() %>%
  fmt_number(
    columns = where(is.numeric),
    decimals = 2,
    drop_trailing_zeros = TRUE,
    use_seps = TRUE
  ) %>%
  tab_options(
    table.font.size = px(12),
    heading.title.font.size = px(14),
    column_labels.font.weight = "bold",
    data_row.padding = px(4),
    table.width = pct(100),
    table.border.top.style = "none",
    table.border.bottom.style = "solid",
    table.border.bottom.width = px(1),
    table.border.bottom.color = "black",
    column_labels.border.bottom.style = "solid",
    column_labels.border.bottom.width = px(1),
    column_labels.border.bottom.color = "black"
  ) %>%
  cols_align(
    align = "center",
    columns = where(is.numeric)
  )

# ---- 3) Save as PNG ----
gtsave(
  data = gt_mean_metrics,
  filename = "mean_metrics_table.png"
)