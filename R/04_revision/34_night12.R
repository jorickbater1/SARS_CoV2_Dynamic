# Block indicator use, daily landmark analysis and nested tuning on the 10-fold folds.

O34_JOBS        <- get0("O34_JOBS", ifnotfound = c("BLKUSE", "DAILY", "TUNE", "DPERM"))
O34_DAILY_REPS  <- get0("O34_DAILY_REPS", ifnotfound = 1:10)
O34_TUNE_REPS   <- get0("O34_TUNE_REPS", ifnotfound = 1:3)
O34_BLKUSE_REPS <- get0("O34_BLKUSE_REPS", ifnotfound = 1:3)
O34_DPERM_B     <- get0("O34_DPERM_B", ifnotfound = 200)    # 1000 would be ~1-2 weeks of CPU
O34_K <- 10

if (!exists("daily_split")) { N8_JOBS <- character(0); source("25_overnight_night8.R") }
O34_CK  <- file.path(OUT_DIR, "o34_ck"); dir.create(O34_CK, recursive = TRUE, showWarnings = FALSE)
O34_LOG <- file.path(OUT_DIR, "o34_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = O34_LOG, append = TRUE); message(msg) }
run <- function(label, expr) { if (!label %in% O34_JOBS) return(invisible(NULL)); t0 <- Sys.time(); nlog("start ", label)
  tryCatch(expr, error = function(e) { restore_omics(); nlog("FAILED ", label, ": ", conditionMessage(e)) })
  nlog("end ", label, " (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)") }
fid10 <- function(r) make_folds(VAL_SUBJ$strat, O34_K, VAL_SEED + 1000 + r)        # = script 27 folds
min_since <- function(t0) round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)

# ------------------------------------------------------------------------------
run("BLKUSE", {
  fit_spec_blk <- function(d, sp, mode, sets) {
    tr <- d[, setdiff(names(d), c("subject_id", "post_intub_daynum")), drop = FALSE]
    fl <- sets$feats[paste0("LM_", sp$lms)]
    pools <- get_pools(tr, sp$name, mode, feats = fl[[1]])
    pools$omic <- intersect(pools$omic, own_omic_cols(fl, sets$colmap, mode))
    if ("omics_avail" %in% names(tr) && length(unique(na.omit(tr$omics_avail))) > 1) pools$omic <- c(pools$omic, "omics_avail")
    if (sp$time_var) pools$clin <- c(pools$clin, "lm_day")
    fit_core_models(tr, pools, which = VAL_MODELS)
  }
  for (r in O34_BLKUSE_REPS) {
    ck <- file.path(O34_CK, sprintf("BLKUSE_r%02d.rds", r)); if (file.exists(ck)) next
    t0 <- Sys.time(); fid <- fid10(r); SP <- list()
    for (f in seq_len(O34_K)) {
      b <- build_pair(S_ALL[fid != f], S_ALL[fid == f], blk = TRUE)
      assign("fit_spec", fit_spec_blk, envir = globalenv())
      fp <- tryCatch(fit_predict(b$tr, list(test = b$te), fold = f), finally = assign("fit_spec", FIT_SPEC_ORIG, envir = globalenv()))
      SP[[f]] <- relab(fp$splits, "apriori_blk"); gc(verbose = FALSE)
    }
    saveRDS(cbind(rep = r, dplyr::bind_rows(SP)), ck); nlog("  BLKUSE repeat ", r, " done (", min_since(t0), " min)")
  }
  SB <- dplyr::bind_rows(lapply(list.files(O34_CK, "^BLKUSE_r\\d+\\.rds$", full.names = TRUE), readRDS))
  use <- SB %>% dplyr::filter(model != "clinonly4") %>% dplyr::group_by(spec, model) %>%
    dplyr::summarise(fits = dplyr::n(), pct_uses_indicator = 100 * mean(grepl("omics_avail", split_vars)), .groups = "drop")
  save_out(use, "O34_BLK_indicator_use.csv", "R2 block missingness", "Share of 10-fold training-fold trees that split on the omics-availability indicator (repeats 1-3)")
  print(as.data.frame(use))
})

# ------------------------------------------------------------------------------
run("DAILY", {
  for (r in O34_DAILY_REPS) {
    ck <- file.path(O34_CK, sprintf("DAILY_r%02d.rds", r)); if (file.exists(ck)) next
    t0 <- Sys.time(); fid <- fid10(r); P <- list()
    for (f in seq_len(O34_K)) { P[[f]] <- daily_split(S_ALL[fid != f], S_ALL[fid == f], f); gc(verbose = FALSE) }
    saveRDS(cbind(rep = r, dplyr::bind_rows(P)), ck); nlog("  DAILY repeat ", r, " done (", min_since(t0), " min)")
  }
  PD <- dplyr::bind_rows(lapply(list.files(O34_CK, "^DAILY_r\\d+\\.rds$", full.names = TRUE), readRDS))
  mods <- c("staged_apriori", "parallel_apriori")
  out <- dplyr::bind_rows(delta_ci(PD, mods, label = "daily stack 7-21, 97.5% CI (Bonferroni, 2 analyses)", alpha = 0.025),
                          delta_ci(PD, mods, label = "daily stack 7-21, 95% CI"))
  save_out(out, "O34_DAILY_cv10.csv", "Declared exploratory (dense landmarking)", "Daily landmarks days 7-21 stacked, 10-fold (C27 fold seeds), patient bootstrap")
  print(as.data.frame(out[out$metric %in% c("d_lr_tier", "idi"), ]), digits = 3)
})

# ------------------------------------------------------------------------------
run("TUNE", {
  set_cfg <- function(cfg) {
    if (exists("rpart", envir = globalenv(), inherits = FALSE)) rm("rpart", envir = globalenv())
    if (cfg$add == 0 && is.null(cfg$mb)) return(invisible(NULL))
    assign("rpart", function(formula, data, ..., control = rpart::rpart.control()) {
      control$maxdepth <- control$maxdepth + cfg$add
      if (!is.null(cfg$mb)) { control$minbucket <- cfg$mb; control$minsplit <- 2 * cfg$mb }
      rpart::rpart(formula, data = data, ..., control = control)
    }, envir = globalenv())
  }
  on.exit(set_cfg(N8_GRID$default), add = TRUE)
  for (r in O34_TUNE_REPS) {
    ck <- file.path(O34_CK, sprintf("TUNE_r%02d.rds", r)); if (file.exists(ck)) next
    t0 <- Sys.time(); fid <- fid10(r); P <- list(); CH <- list()
    for (f in seq_len(O34_K)) {
      test <- S_ALL[fid == f]; train <- S_ALL[fid != f]
      ifid <- make_folds(VAL_SUBJ$strat[match(train, VAL_SUBJ$subject_id)], 3, N8_SEED + 10 * r + f)
      inner <- lapply(1:3, function(k) build_pair(train[ifid != k], train[ifid == k]))
      outer <- build_pair(train, test)
      score <- dplyr::bind_rows(lapply(names(N8_GRID), function(cn) {
        set_cfg(N8_GRID[[cn]])
        ip <- dplyr::bind_rows(lapply(1:3, function(k) relab(fit_predict(inner[[k]]$tr, list(test = inner[[k]]$te), fold = k)$preds$test, "apriori")))
        e <- tryCatch(eval_with_ref(ip, "clinonly4"), error = function(e) NULL); if (is.null(e)) return(NULL)
        e <- e[e$eval_lm == "all", c("spec", "model", "lr_tier")]; cbind(cfg = cn, e)
      }))
      best <- score %>% dplyr::filter(is.finite(lr_tier)) %>% dplyr::group_by(spec, model) %>%
        dplyr::slice_max(lr_tier, n = 1, with_ties = FALSE) %>% dplyr::ungroup()
      CH[[f]] <- cbind(rep = r, fold = f, best)
      for (cn in names(N8_GRID)) {
        set_cfg(N8_GRID[[cn]])
        op <- relab(fit_predict(outer$tr, list(test = outer$te), fold = f)$preds$test, "apriori")
        op <- op[op$model %in% c("clinonly4", "staged_apriori", "parallel_apriori"), keep_cols]
        if (cn == "default") P[[length(P) + 1]] <- cbind(version = "default", op)
        pick <- best[best$cfg == cn, c("spec", "model")]
        if (nrow(pick)) P[[length(P) + 1]] <- cbind(version = "tuned", merge(op, pick, by = c("spec", "model")))
      }
      set_cfg(N8_GRID$default); gc(verbose = FALSE)
    }
    saveRDS(list(P = cbind(rep = r, dplyr::bind_rows(P)), choice = dplyr::bind_rows(CH)), ck)
    nlog("  TUNE repeat ", r, " done (", min_since(t0), " min)")
  }
  X <- lapply(list.files(O34_CK, "^TUNE_r\\d+\\.rds$", full.names = TRUE), readRDS)
  PT <- dplyr::bind_rows(lapply(X, `[[`, "P")); CH <- dplyr::bind_rows(lapply(X, `[[`, "choice"))
  mods <- c("staged_apriori", "parallel_apriori")
  tuned <- PT[PT$version == "tuned", setdiff(names(PT), "version")]; dflt <- PT[PT$version == "default", setdiff(names(PT), "version")]
  out <- dplyr::bind_rows(delta_ci(dflt, mods, label = "default trees (10-fold)"),
                          delta_ci(tuned, mods, label = "every tree tuned by inner 3-fold CV (10-fold outer)"))
  chosen <- CH %>% dplyr::count(spec, model, cfg) %>% dplyr::group_by(spec, model) %>% dplyr::mutate(pct = 100 * n / sum(n)) %>% dplyr::ungroup()
  save_out(out, "O34_TUNE_cv10.csv", "R4 (1) tuning", "Gain over the clinical tree, default vs nested-tuned trees (night 8 grid), 10-fold outer, C27 fold seeds")
  save_out(chosen, "O34_TUNE_choices.csv", "R4 (1) tuning", "Settings chosen by inner CV, 10-fold outer")
  print(as.data.frame(out[out$metric %in% c("d_lr_tier", "idi"), ]), digits = 3)
})

# ------------------------------------------------------------------------------
run("DPERM", {
  fid <- fid10(1); t0 <- Sys.time()
  for (b in 0:O34_DPERM_B) {
    ck <- file.path(O34_CK, sprintf("DPERM_%04d.rds", b)); if (file.exists(ck)) next
    st <- tryCatch({
      if (b > 0) permute_omics(N4_SEED + 1000 + b)
      P <- dplyr::bind_rows(lapply(seq_len(O34_K), function(f) daily_split(S_ALL[fid != f], S_ALL[fid == f], f)))
      restore_omics(); P$rep <- 1L; P$status <- as.integer(P$status == 1)
      R <- P[P$model == "clinonly4", c("rep", "spec", "subject_id", "row_lm", "risk", "tier")]; names(R)[5:6] <- c("risk_ref", "tier_ref")
      Q <- merge(P[P$model %in% c("staged_apriori", "parallel_apriori"), ], R, by = c("rep", "spec", "subject_id", "row_lm"))
      dplyr::bind_rows(lapply(split(Q, Q$model), function(z) data.frame(perm = b, model = z$model[1], t(dstats(z)))))
    }, error = function(e) { restore_omics(); nlog("  DPERM ", b, " failed: ", conditionMessage(e)); NULL })
    if (!is.null(st)) saveRDS(st, ck)
    if (b %% 10 == 0) nlog("  DPERM ", b, "/", O34_DPERM_B, " (", min_since(t0), " min)")
  }
  E <- dplyr::bind_rows(lapply(list.files(O34_CK, "^DPERM_\\d+\\.rds$", full.names = TRUE), readRDS))
  obs <- E[E$perm == 0, ]; nul <- E[E$perm > 0, ]
  pv <- dplyr::bind_rows(lapply(seq_len(nrow(obs)), function(i) { o <- obs[i, ]; z <- nul[nul$model == o$model, ]
    data.frame(model = o$model, n_perm = nrow(z),
               obs_idi = o$idi, p_idi = (1 + sum(z$idi >= o$idi, na.rm = TRUE)) / (1 + sum(!is.na(z$idi))),
               obs_d_lr_tier = o$d_lr_tier, p_d_lr_tier = (1 + sum(z$d_lr_tier >= o$d_lr_tier, na.rm = TRUE)) / (1 + sum(!is.na(z$d_lr_tier)))) }))
  pv$p_bonferroni_idi <- pmin(1, 2 * pv$p_idi); pv$p_bonferroni_d_lr <- pmin(1, 2 * pv$p_d_lr_tier)
  save_out(pv, "O34_DAILY_permutation_cv10.csv", "Declared exploratory (dense landmarking)",
           "Permutation test for the daily stack, 10-fold repeat-1 folds, omics shuffled, whole pipeline refit; Bonferroni x2")
  print(pv, digits = 3)
})

nlog("34 done: ", paste(O34_JOBS, collapse = ", "))
