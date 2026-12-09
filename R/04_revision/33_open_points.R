# In-sample Table 1 check and remaining sensitivity analyses.

O33_REPS <- get0("O33_REPS", ifnotfound = 1:20)       # refit repeats (10-fold each)
O33_JOBS <- get0("O33_JOBS", ifnotfound = c("T1", "CENS", "H28", "SUBS", "SUBT", "BLK"))
O33_K    <- 10

N8_JOBS <- character(0)                               # night 8 helpers only (delta_ci, build_pair, relab, ...)
source("25_overnight_night8.R")
O33_CK  <- file.path(OUT_DIR, "o33_ck"); dir.create(O33_CK, recursive = TRUE, showWarnings = FALSE)
O33_LOG <- file.path(OUT_DIR, "o33_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = O33_LOG, append = TRUE); message(msg) }
run <- function(label, expr) { if (!label %in% O33_JOBS) return(invisible(NULL)); t0 <- Sys.time(); nlog("start ", label)
  tryCatch(expr, error = function(e) nlog("FAILED ", label, ": ", conditionMessage(e)))
  nlog("end ", label, " (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)") }
fid10 <- function(r) make_folds(VAL_SUBJ$strat, O33_K, VAL_SEED + 1000 + r)   # identical to 27
mods  <- c("staged_apriori", "parallel_apriori")

# declared 10-fold x 20 predictions (script 27)
C27_CK <- file.path(OUT_DIR, "cv10_ck")
P10 <- dplyr::bind_rows(lapply(list.files(C27_CK, "^r\\d+\\.rds$", full.names = TRUE), readRDS))
P10 <- P10[P10$model %in% c("clinonly4", mods), ]
if (!nrow(P10)) stop("cv10_ck predictions not found: run 27_cv10_declared.R first")
nlog("loaded 10-fold predictions: ", length(unique(P10$rep)), " repeats")

# ------------------------------------------------------------------------------
# T1  in-sample Table 1 check (v14 trees)
# ------------------------------------------------------------------------------
run("T1", {
  lv <- function(f, d) if (length(f$where) == nrow(d)) f$where else leaf_of(f, d)
  boot <- function(ev, a, b, B = 1000, seed = 42) { set.seed(seed); e1 <- which(ev == 1); e0 <- which(ev == 0)
    v <- replicate(B, { ix <- c(sample(e1, replace = TRUE), sample(e0, replace = TRUE)); calc_idi(a[ix], b[ix], ev[ix]) })
    unname(quantile(v, c(.025, .975), na.rm = TRUE)) }
  out <- list()
  for (mode in c("SLOPE", "LOCF")) for (nm in names(lm_locf_sets)) {
    d <- get_model_df(nm, mode, keep_id = TRUE); t <- d$intub_to_event; s <- d$outcome_60daydeath
    trees <- if (mode == "LOCF")
      list(clinonly4 = locf_trees_clinonly4[[nm]], parallel = locf_trees_clin_omics4[[nm]], staged = resolve_staged(locf_trees_clin_omics[[nm]]))
    else list(clinonly4 = slope_trees_clinonly4[[nm]], parallel = slope_trees_clin_omics4[[nm]], staged = resolve_staged(slope_trees_clin_omics[[nm]]))
    rk <- list(); lr <- list()
    for (m in names(trees)) { f <- trees[[m]]; if (is.null(f) || is.null(f$frame)) next
      l <- lv(f, d); rk[[m]] <- risk_from_leaf(l, node_risk_table(f, t, s, l))
      lr[[m]] <- unname(logrank_per_df(t, s, l)[["chisq_per_df"]]) }
    for (m in c("parallel", "staged")) { if (is.null(rk[[m]])) next
      ci <- boot(s, rk$clinonly4, rk[[m]])
      out[[length(out) + 1]] <- data.frame(mode = mode, landmark = nm, n = nrow(d), events = sum(s), model = m,
        lr_clin = lr$clinonly4, lr_model = lr[[m]], d_lr = lr[[m]] - lr$clinonly4,
        d_idi = calc_idi(rk$clinonly4, rk[[m]], s), idi_lo = ci[1], idi_hi = ci[2]) }
  }
  T1 <- dplyr::bind_rows(out)
  save_out(T1, "O33_T1_insample_check.csv", "Table 1 check", "In-sample gains of the v14 parallel / staged trees over the clinical tree, both modes; IDI CI from 1000 stratified bootstrap draws")
  print(T1, digits = 3)
})

# ------------------------------------------------------------------------------
# CENS / H28 / SUBS  rescoring of the 10-fold predictions (no refit)
# ------------------------------------------------------------------------------
run("CENS", {
  P0 <- P10; P0$status <- as.integer(P0$status == 1); early <- P0$status == 0 & P0$time < P0$h
  best <- P0;  best$time[early] <- best$h[early]
  worst <- P0; worst$status[early] <- 1L
  out <- dplyr::bind_rows(delta_ci(P0, mods, label = "observed (10-fold x 20)"),
                          delta_ci(best, mods, label = "best case: early censored alive at day 60"),
                          delta_ci(worst, mods, label = "worst case: early censored died"))
  save_out(out, "O33_CENS_cv10.csv", "R1 (5)", "Early censoring sensitivity on the declared 10-fold x 20 predictions; idi_ipcw = censoring-weighted IDI")
  print(as.data.frame(out[out$spec == "LM_14" & out$metric %in% c("d_lr_tier", "idi", "idi_ipcw"), ]), digits = 3)
})

run("H28", {
  P28 <- P10; cut <- P28$row_lm + 28                      # landmark of each row (stacked rows keep their own)
  ev <- P28$status == 1 & P28$time <= cut; P28$status <- as.integer(ev); P28$time <- pmin(P28$time, cut)
  sp <- c("LM_7", "LM_14", "LM_21")
  out <- dplyr::bind_rows(delta_ci(P10[P10$spec %in% sp, ], mods, label = "60 days from intubation"),
                          delta_ci(P28[P28$spec %in% sp, ], mods, label = "landmark + 28 days"))
  save_out(out, "O33_H28_cv10.csv", "R1 (1)", "Horizon cut at landmark + 28 days, 10-fold x 20 predictions (tiers unchanged)")
  print(as.data.frame(out[out$metric == "d_lr_tier", ]), digits = 3)
})

R21 <- unique(as.character(build_lm_union(S_ALL, 21, "bsv_apriori", f_apriori(), slopes = FALSE)$locf$LM_21$subject_id))
run("SUBS", {
  sp <- c("LM_7", "LM_14", "LM_21")
  out <- dplyr::bind_rows(delta_ci(P10[P10$spec %in% sp, ], mods, label = "full cohort (10-fold x 20)"),
                          delta_ci(P10[P10$spec %in% sp & P10$subject_id %in% R21, ], mods, label = "full-cohort models, scored on day 21 risk set"))
  save_out(out, "O33_SUBS_cv10.csv", "R1 (2)", "10-fold x 20 models scored on the day 21 risk set")
  print(as.data.frame(out[out$metric == "d_lr_tier", ]), digits = 3)
})

# ------------------------------------------------------------------------------
# SUBT / BLK  refits on the 10-fold folds (checkpointed per repeat)
# ------------------------------------------------------------------------------
run("SUBT", {
  for (r in O33_REPS) {
    ck <- file.path(O33_CK, sprintf("SUBT_r%02d.rds", r)); if (file.exists(ck)) next
    t0 <- Sys.time(); fid <- fid10(r); P <- list()
    for (f in seq_len(O33_K)) {
      test <- intersect(S_ALL[fid == f], R21); train <- intersect(S_ALL[fid != f], R21)
      b <- build_pair(train, test); P[[f]] <- relab(fit_predict(b$tr, list(test = b$te), fold = f)$preds$test, "apriori")[, keep_cols]
      gc(verbose = FALSE)
    }
    saveRDS(cbind(rep = r, dplyr::bind_rows(P)), ck)
    nlog("  SUBT repeat ", r, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
  }
  PS <- dplyr::bind_rows(lapply(list.files(O33_CK, "^SUBT_r\\d+\\.rds$", full.names = TRUE), readRDS))
  sp <- c("LM_7", "LM_14", "LM_21")
  out <- delta_ci(PS[PS$spec %in% sp, ], mods, label = "trained and scored on day 21 risk set only (10-fold)")
  save_out(out, "O33_SUBT_cv10.csv", "R1 (2)", "Days 7 / 14 / 21 refit in the day 21 risk set, 10-fold, C27 fold seeds")
  print(as.data.frame(out[out$metric %in% c("d_lr_tier", "idi"), ]), digits = 3)
})

run("BLK", {
  fit_spec_blk <- function(d, sp, mode, sets) {
    tr <- d[, setdiff(names(d), c("subject_id", "post_intub_daynum")), drop = FALSE]
    fl <- sets$feats[paste0("LM_", sp$lms)]
    pools <- get_pools(tr, sp$name, mode, feats = fl[[1]])
    pools$omic <- intersect(pools$omic, own_omic_cols(fl, sets$colmap, mode))
    if ("omics_avail" %in% names(tr) && length(unique(na.omit(tr$omics_avail))) > 1) pools$omic <- c(pools$omic, "omics_avail")
    if (sp$time_var) pools$clin <- c(pools$clin, "lm_day")
    fit_core_models(tr, pools, which = VAL_MODELS)
  }
  for (r in O33_REPS) {
    ck <- file.path(O33_CK, sprintf("BLK_r%02d.rds", r)); if (file.exists(ck)) next
    t0 <- Sys.time(); fid <- fid10(r); P <- list()
    for (f in seq_len(O33_K)) {
      b <- build_pair(S_ALL[fid != f], S_ALL[fid == f], blk = TRUE)
      assign("fit_spec", fit_spec_blk, envir = globalenv())
      fp <- tryCatch(fit_predict(b$tr, list(test = b$te), fold = f), finally = assign("fit_spec", FIT_SPEC_ORIG, envir = globalenv()))
      P[[f]] <- relab(fp$preds$test, "apriori_blk")[, keep_cols]
      gc(verbose = FALSE)
    }
    saveRDS(cbind(rep = r, dplyr::bind_rows(P)), ck)
    nlog("  BLK repeat ", r, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
  }
  PB <- dplyr::bind_rows(lapply(list.files(O33_CK, "^BLK_r\\d+\\.rds$", full.names = TRUE), readRDS))
  out <- delta_ci(PB, c("staged_apriori_blk", "parallel_apriori_blk"), label = "with omics-availability indicator (10-fold)")
  save_out(out, "O33_BLK_cv10.csv", "R2 block missingness", "Omics-availability indicator offered to the trees, 10-fold, C27 fold seeds")
  print(as.data.frame(out[out$metric %in% c("d_lr_tier", "idi"), ]), digits = 3)
})

nlog("33 done: ", paste(O33_JOBS, collapse = ", "))
