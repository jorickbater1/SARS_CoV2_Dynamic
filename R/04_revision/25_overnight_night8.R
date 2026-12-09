# Same-subsample refits, censoring scenarios, block indicator, daily landmarks and tuning.

N8_B          <- 500                 # subject bootstrap draws for CIs
N8_A_REPS     <- 1:5                 # night 4 A folds (nested 5-fold x 5)
N8_TUNE_REPS  <- 1:3
N8_TEDDY_REPS <- 1:5
N8_SEED       <- 8888
N8_DAILY_LMS  <- 7:21              # DAILY: landmarks every day, days 7 to 21 (declared 2026-10-27, before running)
N8_DAILY_PERM_B <- 100             # DAILY permutations (~3 to 6 min each; resumable, runs last)
N8_GRID <- list(default = list(add = 0, mb = NULL), mb15 = list(add = 0, mb = 15), mb25 = list(add = 0, mb = 25),
                depth3 = list(add = 1, mb = NULL), depth3_mb15 = list(add = 1, mb = 15), depth3_mb25 = list(add = 1, mb = 25))
if (exists("N8_OVERRIDES")) for (nm in names(N8_OVERRIDES)) assign(nm, N8_OVERRIDES[[nm]])
N8_JOBS <- get0("N8_JOBS", ifnotfound = c("SUB", "BLK", "CENS", "SUPER", "DAILY", "TUNE", "TEDDY", "DAILY_PERM"))

N4_OVERRIDES <- list(N4_PERM_B = 40)          # helpers only; night 4 jobs are saved and skip
source("14_overnight_night4.R")
rm(N4_OVERRIDES)

N8_CK  <- file.path(OUT_DIR, "night8_ck"); dir.create(N8_CK, recursive = TRUE, showWarnings = FALSE)
N8_LOG <- file.path(OUT_DIR, "night8_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = N8_LOG, append = TRUE); message(msg) }
FIT_SPEC_ORIG <- fit_spec
reset_all <- function() { restore_omics(); assign("fit_spec", FIT_SPEC_ORIG, envir = globalenv())
  if (exists("rpart", envir = globalenv(), inherits = FALSE)) rm("rpart", envir = globalenv()) }
step <- function(label, expr) { if (!label %in% N8_JOBS) return(invisible(NULL)); t0 <- Sys.time(); nlog("start ", label)
  tryCatch({ force(expr); nlog("done ", label, " (", mins(t0), " min)") },
           error = function(e) nlog("FAILED ", label, ": ", conditionMessage(e)), finally = reset_all()) }

# ---- shared helpers ------------------------------------------------------------------
cidx1 <- function(t, s, r) { ok <- !is.na(r); if (length(unique(r[ok])) < 2) return(0.5)
  tryCatch(survival::concordance(Surv(t[ok], s[ok]) ~ r[ok], reverse = TRUE)$concordance, error = function(e) NA_real_) }
lrd <- function(t, s, g) { v <- tryCatch(unname(logrank_per_df(t, s, g)[["chisq_per_df"]]), error = function(e) NA_real_); if (is.null(v)) NA_real_ else v }
ipcw_idi <- function(Q) {          # IDI with censoring weights, censoring KM stratified by the clinical tier
  t <- Q$time; s <- Q$status; h <- Q$h; g <- Q$tier_ref; w <- numeric(length(t))
  ev <- s == 1 & t <= h; al <- !ev & t >= h
  for (lv in unique(g)) { ix <- g == lv; cs <- survfit(Surv(t[ix], 1 - s[ix]) ~ 1)
    G <- function(x) pmax(c(1, cs$surv)[findInterval(x, cs$time) + 1], 0.05)
    w[ix & ev] <- 1 / G(t[ix & ev] - 1e-8); w[ix & al] <- 1 / G(h[ix & al] - 1e-8) }
  d <- Q$risk - Q$risk_ref; if (!any(ev) || !any(al)) return(NA_real_)
  sum(w[ev] * d[ev]) / sum(w[ev]) - sum(w[al] * d[al]) / sum(w[al])
}
dstats <- function(Q) c(idi = calc_idi(Q$risk_ref, Q$risk, Q$status),
  d_lr_tier = lrd(Q$time, Q$status, Q$tier) - lrd(Q$time, Q$status, Q$tier_ref),
  d_cindex = cidx1(Q$time, Q$status, Q$risk) - cidx1(Q$time, Q$status, Q$risk_ref), idi_ipcw = ipcw_idi(Q))
# P: rows rep, spec, model, subject_id, row_lm, time, status, h, risk, tier -> deltas vs ref with subject bootstrap CI
delta_ci <- function(P, models, ref = "clinonly4", B = N8_B, label = NULL, alpha = 0.05) {
  P$status <- as.integer(P$status == 1)
  R <- P[P$model == ref, c("rep", "spec", "subject_id", "row_lm", "risk", "tier")]; names(R)[5:6] <- c("risk_ref", "tier_ref")
  Q0 <- merge(P[P$model %in% models, ], R, by = c("rep", "spec", "subject_id", "row_lm"))
  avg <- function(Z) colMeans(do.call(rbind, lapply(split(Z, Z$rep), dstats)), na.rm = TRUE)
  dplyr::bind_rows(lapply(split(Q0, list(Q0$spec, Q0$model), drop = TRUE), function(g) {
    est <- avg(g); subj <- unique(g$subject_id); idx <- split(seq_len(nrow(g)), g$subject_id)
    set.seed(N8_SEED)
    bt <- t(vapply(seq_len(B), function(b) avg(g[unlist(idx[sample(subj, length(subj), TRUE)], use.names = FALSE), ]), numeric(4)))
    data.frame(analysis = if (is.null(label)) NA else label, spec = g$spec[1], model = g$model[1],
               n_per_rep = round(nrow(g) / length(unique(g$rep))), events_per_rep = round(sum(g$status) / length(unique(g$rep))),
               metric = names(est), estimate = unname(est),
               ci_level = 1 - alpha, ci_lo = apply(bt, 2, quantile, alpha / 2, na.rm = TRUE), ci_hi = apply(bt, 2, quantile, 1 - alpha / 2, na.rm = TRUE),
               boot_pr_gt0 = colMeans(bt > 0, na.rm = TRUE), row.names = NULL)
  }))
}
keep_cols <- c("spec", "model", "fold", "subject_id", "row_lm", "time", "status", "h", "risk", "tier")
relab <- function(p, suffix) { p$model[p$model != "clinonly4"] <- paste0(p$model[p$model != "clinonly4"], "_", suffix); p }
build_pair <- function(train, test, blk = FALSE) {
  tr <- build_lm_union(train, N4_LMS, "bsv_apriori", f_apriori(), slopes = FALSE)
  te <- build_lm_union(test,  N4_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
  if (blk) for (s in c("tr", "te")) { x <- get(s)
    om <- unname(c(x$colmap$taxa, x$colmap$genes))
    for (lm in names(x$locf)) { d <- x$locf[[lm]]; oc <- intersect(om, names(d))
      d$omics_avail <- if (length(oc)) as.integer(rowSums(!is.na(as.data.frame(d)[, oc, drop = FALSE])) > 0) else 0L
      x$locf[[lm]] <- d }
    assign(s, x) }
  list(tr = tr, te = te)
}
fold_ids <- function(r) make_folds(VAL_SUBJ$strat, 5, VAL_SEED + r)       # identical to night 4 A
fA <- list.files(N4_CK, "^A_cv5_r\\d+\\.rds$", full.names = TRUE)
PA <- if (length(fA)) dplyr::bind_rows(lapply(fA, function(f) readRDS(f)$P)) else NULL
if (!is.null(PA)) { PA$rep <- as.integer(PA$rep); PA <- PA[PA$model %in% c("clinonly4", "staged_apriori", "parallel_apriori"), ] }
nlog("Night 8 start; jobs: ", paste(N8_JOBS, collapse = " "), "; night 4 A rows: ", if (is.null(PA)) 0 else nrow(PA))

# ==============================================================================
# SUB: same subsample (patients still at risk at day 21)
# ==============================================================================
step("SUB", {
  R21 <- unique(as.character(build_lm_union(S_ALL, 21, "bsv_apriori", f_apriori(), slopes = FALSE)$locf$LM_21$subject_id))
  nlog("  day 21 risk set: ", length(R21), " patients")
  for (r in N8_A_REPS) {
    ck <- file.path(N8_CK, sprintf("SUB_r%02d.rds", r)); if (file.exists(ck)) next
    fid <- fold_ids(r); P <- list(); SP <- list()
    for (f in 1:5) {
      test <- intersect(S_ALL[fid == f], R21); train <- intersect(S_ALL[fid != f], R21)
      b <- build_pair(train, test); fp <- fit_predict(b$tr, list(test = b$te), fold = f)
      P[[f]] <- relab(fp$preds$test, "apriori")[, keep_cols]; SP[[f]] <- relab(fp$splits, "apriori")
      gc(verbose = FALSE)
    }
    saveRDS(list(P = cbind(rep = r, dplyr::bind_rows(P)), S = cbind(rep = r, dplyr::bind_rows(SP))), ck)
    nlog("  SUB repeat ", r, " done")
  }
  X <- lapply(list.files(N8_CK, "^SUB_r\\d+\\.rds$", full.names = TRUE), readRDS)
  PS <- dplyr::bind_rows(lapply(X, `[[`, "P")); SS <- dplyr::bind_rows(lapply(X, `[[`, "S"))
  sp <- c("LM_7", "LM_14", "LM_21"); mods <- c("staged_apriori", "parallel_apriori")
  out <- dplyr::bind_rows(
    delta_ci(PA[PA$spec %in% sp, ], mods, label = "full cohort (night 4 A)"),
    delta_ci(PA[PA$spec %in% sp & PA$subject_id %in% R21, ], mods, label = "full-cohort models, scored on day 21 risk set"),
    delta_ci(PS[PS$spec %in% sp, ], mods, label = "trained and scored on day 21 risk set only"))
  save_out(out, "N8_SUB_same_subsample.csv", "R1 (2)", "Days 7 / 14 / 21 gains: full cohort vs same patients (day 21 risk set), nested 5-fold x 5, subject bootstrap CI")
  sv <- SS %>% dplyr::filter(spec %in% sp) %>% dplyr::mutate(v = strsplit(split_vars, " > ")) %>% tidyr::unnest(v) %>%
    dplyr::filter(nzchar(v)) %>% dplyr::distinct(rep, fold, spec, model, v) %>% dplyr::count(spec, model, v, name = "folds") %>%
    dplyr::mutate(freq = folds / (5 * length(N8_A_REPS)), omics = !v %in% c(numericcov, categoricalcov)) %>% dplyr::arrange(spec, model, dplyr::desc(freq))
  save_out(sv, "N8_SUB_split_freq.csv", "R1 (2)", "Split variable frequency when every landmark uses the same patients (day 21 risk set)")
  print(as.data.frame(out[out$metric %in% c("d_lr_tier", "idi"), ]), digits = 3)
})

# ==============================================================================
# BLK: block-missingness indicator as an omics-side candidate
# ==============================================================================
step("BLK", {
  fit_spec_blk <- function(d, sp, mode, sets) {
    tr <- d[, setdiff(names(d), c("subject_id", "post_intub_daynum")), drop = FALSE]
    fl <- sets$feats[paste0("LM_", sp$lms)]
    pools <- get_pools(tr, sp$name, mode, feats = fl[[1]])
    pools$omic <- intersect(pools$omic, own_omic_cols(fl, sets$colmap, mode))
    if ("omics_avail" %in% names(tr) && length(unique(na.omit(tr$omics_avail))) > 1) pools$omic <- c(pools$omic, "omics_avail")
    if (sp$time_var) pools$clin <- c(pools$clin, "lm_day")
    fit_core_models(tr, pools, which = VAL_MODELS)
  }
  for (r in N8_A_REPS) {
    ck <- file.path(N8_CK, sprintf("BLK_r%02d.rds", r)); if (file.exists(ck)) next
    fid <- fold_ids(r); P <- list(); SP <- list()
    for (f in 1:5) {
      test <- S_ALL[fid == f]; train <- S_ALL[fid != f]
      b <- build_pair(train, test, blk = TRUE)
      assign("fit_spec", fit_spec_blk, envir = globalenv())
      fp <- fit_predict(b$tr, list(test = b$te), fold = f)
      assign("fit_spec", FIT_SPEC_ORIG, envir = globalenv())
      P[[f]] <- relab(fp$preds$test, "apriori_blk")[, keep_cols]; SP[[f]] <- relab(fp$splits, "apriori_blk")
      gc(verbose = FALSE)
    }
    saveRDS(list(P = cbind(rep = r, dplyr::bind_rows(P)), S = cbind(rep = r, dplyr::bind_rows(SP))), ck)
    nlog("  BLK repeat ", r, " done")
  }
  X <- lapply(list.files(N8_CK, "^BLK_r\\d+\\.rds$", full.names = TRUE), readRDS)
  PB <- dplyr::bind_rows(lapply(X, `[[`, "P")); SB <- dplyr::bind_rows(lapply(X, `[[`, "S"))
  out <- dplyr::bind_rows(delta_ci(PB, c("staged_apriori_blk", "parallel_apriori_blk"), label = "with block indicator"),
                          delta_ci(PA, c("staged_apriori", "parallel_apriori"), label = "without (night 4 A)"))
  use <- SB %>% dplyr::filter(model != "clinonly4") %>% dplyr::group_by(spec, model) %>%
    dplyr::summarise(fits = dplyr::n(), pct_uses_indicator = 100 * mean(grepl("omics_avail", split_vars)), .groups = "drop")
  save_out(out, "N8_BLK_block_indicator.csv", "R2 novelty; block missingness", "Staged / parallel trees with 'omics available' as an omics-side candidate vs without; same folds; subject bootstrap CI")
  save_out(use, "N8_BLK_indicator_use.csv", "R2 novelty; block missingness", "Share of training-fold trees that split on the block-missingness indicator")
  print(as.data.frame(use)); print(as.data.frame(out[out$metric %in% c("d_lr_tier", "idi"), ]), digits = 3)
})

# ==============================================================================
# CENS: informative censoring, rescoring the saved out-of-fold predictions
# ==============================================================================
step("CENS", {
  if (is.null(PA)) stop("night 4 A predictions missing")
  P0 <- PA; P0$status <- as.integer(P0$status == 1); early <- P0$status == 0 & P0$time < P0$h
  best <- P0; best$time[early] <- best$h[early]                       # censored before horizon -> alive at horizon
  worst <- P0; worst$status[early] <- 1L                               # censored before horizon -> death at censoring
  mods <- c("staged_apriori", "parallel_apriori")
  out <- dplyr::bind_rows(delta_ci(P0, mods, label = "observed"),
                          delta_ci(best, mods, label = "best case: early censored alive at day 60"),
                          delta_ci(worst, mods, label = "worst case: early censored died"))
  cnt <- P0 %>% dplyr::filter(model == "clinonly4", rep == 1) %>% dplyr::group_by(spec) %>%
    dplyr::summarise(rows = dplyr::n(), events = sum(status), censored_early = sum(status == 0 & time < h), .groups = "drop")
  save_out(out, "N8_CENS_censoring.csv", "R1 (5); R2 estimand", "Out-of-fold gains under best / worst case handling of early censoring; idi_ipcw = IDI with censoring weights (KM by clinical tier)")
  save_out(cnt, "N8_CENS_counts.csv", "R1 (5); R2 estimand", "Rows, deaths and early-censored patients per spec (repeat 1)")
  print(as.data.frame(cnt)); print(as.data.frame(out[out$spec == "LM_14", ]), digits = 3)
})

# ==============================================================================
# SUPER: landmark supermodel per feature
# ==============================================================================
step("SUPER", {
  LMS <- c(7, 14, 21)
  trS <- build_lm_union(S_ALL, LMS, "bsv_apriori", f_apriori(), slopes = FALSE)
  cmap0 <- c(setNames(rep("taxon", length(trS$colmap$taxa)), unname(trS$colmap$taxa)),
             setNames(rep("gene",  length(trS$colmap$genes)), unname(trS$colmap$genes)))
  # same feature construction as scripts 21 / 22, rows stacked over landmarks
  ST <- dplyr::bind_rows(lapply(LMS, function(tt) {
    d <- as.data.frame(trS$locf[[paste0("LM_", tt)]]); d$subject_id <- as.character(d$subject_id); cm <- cmap0
    feats <- intersect(names(cm), names(d))
    X <- sapply(feats, function(v) { x <- suppressWarnings(as.numeric(d[[v]]))
      if (cm[[v]] == "gene" && sum(!is.na(x)) > 2 && isTRUE(sd(x, na.rm = TRUE) > 0)) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) else x })
    X <- matrix(X, nrow = nrow(d), dimnames = list(NULL, feats))
    ctx <- names(trS$colmap$taxa)[match(feats[cm[feats] == "taxon"], unname(trS$colmap$taxa))]
    mb <- microbiome_matrix_clr[intersect(ctx, rownames(microbiome_matrix_clr)), , drop = FALSE]
    sj <- sub("_.*", "", colnames(mb)); dy <- as.numeric(sub(".*_", "", colnames(mb)))
    last <- sapply(d$subject_id, function(s) { k <- which(sj == s & dy <= tt); if (length(k)) k[which.max(dy[k])] else NA_integer_ })
    CL <- sapply(rownames(mb), function(g) { x <- ifelse(is.na(last), NA, mb[g, pmax(last, 1)])
      if (sum(!is.na(x)) > 2 && isTRUE(sd(x, na.rm = TRUE) > 0)) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) else rep(NA_real_, length(x)) })
    if (length(CL)) { CL <- matrix(CL, nrow = nrow(d)); colnames(CL) <- paste0(make.names(rownames(mb)), "_clr"); X <- cbind(X, CL) }
    data.frame(subject_id = d$subject_id, lm = tt, tstart = tt, tstop = pmax(pmin(d$intub_to_event, HORIZON), tt + 0.5),
               status = as.integer(d$outcome_60daydeath == 1 & d$intub_to_event <= HORIZON), X, check.names = FALSE)
  }))
  types <- c(setNames(ifelse(cmap0 == "gene", "gene", "taxon_presence"), names(cmap0)))
  fcols <- setdiff(names(ST), c("subject_id", "lm", "tstart", "tstop", "status"))
  types <- setNames(ifelse(grepl("_clr$", fcols), "taxon_clr", types[fcols]), fcols)
  w1 <- ST$subject_id %in% W1; w2 <- ST$subject_id %in% W2
  fitb <- function(D, x, inter = FALSE) {
    ok <- !is.na(x); if (sum(ok) < 30 || sum(D$status[ok]) < 8 || length(unique(x[ok])) < 2) return(NULL)
    D <- D[ok, ]; D$x <- x[ok]; D$lmc <- (D$lm - 14) / 7
    fo <- if (inter) Surv(tstart, tstop, status) ~ x + x:lmc + strata(lm) + cluster(subject_id) else Surv(tstart, tstop, status) ~ x + strata(lm) + cluster(subject_id)
    tryCatch(suppressWarnings(survival::coxph(fo, data = D)), error = function(e) NULL)
  }
  res <- dplyr::bind_rows(lapply(fcols, function(v) {
    x <- ST[[v]]
    if (types[[v]] == "taxon_presence") { p1 <- mean(x > 0, na.rm = TRUE); if (!is.finite(p1) || p1 < .1 || p1 > .9) return(NULL) }
    f <- fitb(ST, x); if (is.null(f)) return(NULL)
    b <- unname(coef(f)["x"]); se <- sqrt(f$var[1, 1])
    fi <- fitb(ST, x, TRUE); bt <- if (!is.null(fi) && "x:lmc" %in% names(coef(fi))) c(coef(fi)["x:lmc"], sqrt(fi$var[2, 2])) else c(NA, NA)
    f1 <- fitb(ST[w1, ], x[w1]); f2 <- fitb(ST[w2, ], x[w2])
    data.frame(feature = v, type = types[[v]], rows = sum(!is.na(x)), patients = length(unique(ST$subject_id[!is.na(x)])),
               events = sum(ST$status[!is.na(x)]), log_hr = b, robust_se = se, p = 2 * pnorm(-abs(b / se)),
               trend_per_week = unname(bt[1]), p_trend = 2 * pnorm(-abs(bt[1] / bt[2])),
               log_hr_wave1 = if (is.null(f1)) NA else unname(coef(f1)["x"]), log_hr_wave2 = if (is.null(f2)) NA else unname(coef(f2)["x"]))
  }))
  res$q_all <- p.adjust(res$p, "BH")
  res <- res %>% dplyr::group_by(type) %>% dplyr::mutate(q_type = p.adjust(p, "BH")) %>% dplyr::ungroup() %>%
    dplyr::mutate(same_sign_waves = sign(log_hr_wave1) == sign(log_hr_wave2) & sign(log_hr_wave1) == sign(log_hr)) %>% dplyr::arrange(p)
  c21 <- file.path(OUT_DIR, "R22_observed_features.csv")
  if (file.exists(c21)) { cf <- read.csv(c21, stringsAsFactors = FALSE)$feature; res$consistent_R22 <- res$feature %in% cf }
  save_out(res, "N8_SUPER_landmark_supermodel.csv", "R2 biology (time-aware test)",
           "Landmark supermodel per feature (days 7-21 stacked, strata = landmark, left truncation, robust SE by patient): log HR, BH q overall and by type, trend across landmarks, wave signs")
  smry <- res %>% dplyr::group_by(type) %>% dplyr::summarise(features = dplyr::n(), p_lt_05 = sum(p < .05), expected_p_lt_05 = round(.05 * dplyr::n(), 1),
    q_lt_10 = sum(q_type < .10), q_lt_20 = sum(q_type < .20), .groups = "drop")
  save_out(smry, "N8_SUPER_summary.csv", "R2 biology (time-aware test)", "Counts of features by p and BH q threshold, vs the number expected by chance")
  print(as.data.frame(smry)); print(head(as.data.frame(res), 20), digits = 3)
})

# ==============================================================================
# DAILY: declared exploratory analysis, daily landmarks days 7 to 21 (stacked)
# ==============================================================================
SPEC_DAILY <- list(name = "S_daily_7_21", lms = N8_DAILY_LMS, stack = TRUE, time_var = FALSE)
f_ap_daily <- function() setNames(lapply(N8_DAILY_LMS, function(tt) list(taxa = DOM_T, genes = DOM_G)), paste0("LM_", N8_DAILY_LMS))
daily_split <- function(train, test, f) {
  tr <- build_lm_union(train, N8_DAILY_LMS, "bsv_apriori", f_ap_daily(), slopes = FALSE)
  te <- build_lm_union(test,  N8_DAILY_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
  old <- SPECS; assign("SPECS", list(SPEC_DAILY), envir = globalenv()); on.exit(assign("SPECS", old, envir = globalenv()))
  fp <- fit_predict(tr, list(test = te), fold = f)$preds$test
  relab(fp, "apriori")[, keep_cols]
}
step("DAILY", {
  dec <- file.path(OUT_DIR, "N8_DAILY_declaration.txt")
  if (!file.exists(dec)) writeLines(c(paste("Declared:", format(Sys.time())),
    "One exploratory analysis, reported whatever it shows: daily landmarks days 7 to 21 stacked into one model.",
    "Comparison: staged (primary) and parallel a priori trees vs the clinical tree; tier log rank chi2/df and IDI.",
    "Design: night 4 A folds (nested 5-fold x 5); CI by patient-cluster bootstrap; Bonferroni over 2 analyses (97.5% CI);",
    "own out-of-fold permutation test (omics shuffled across patients, whole pipeline refit)."), dec)
  for (r in N8_A_REPS) {
    ck <- file.path(N8_CK, sprintf("DAILY_r%02d.rds", r)); if (file.exists(ck)) next
    t0 <- Sys.time(); fid <- fold_ids(r); P <- list()
    for (f in 1:5) { P[[f]] <- daily_split(S_ALL[fid != f], S_ALL[fid == f], f); gc(verbose = FALSE) }
    P <- cbind(rep = r, dplyr::bind_rows(P)); saveRDS(P, ck)
    nlog("  DAILY repeat ", r, " done (", mins(t0), " min); test rows = ", sum(P$model == "clinonly4"),
         ", patients = ", length(unique(P$subject_id)))
  }
  PD <- dplyr::bind_rows(lapply(list.files(N8_CK, "^DAILY_r\\d+\\.rds$", full.names = TRUE), readRDS))
  mods <- c("staged_apriori", "parallel_apriori")
  out <- dplyr::bind_rows(
    delta_ci(PD, mods, label = "daily stack 7-21, 97.5% CI (Bonferroni, 2 analyses)", alpha = 0.025),
    delta_ci(PD, mods, label = "daily stack 7-21, 95% CI"),
    delta_ci(PA[PA$spec %in% c("LM_14", "S07_14_21"), ], mods, label = "reference: weekly (night 4 A), 95% CI"))
  save_out(out, "N8_DAILY_landmarks.csv", "Declared exploratory (dense landmarking)",
           "Daily landmarks days 7-21 stacked, staged / parallel vs clinical tree, nested 5-fold x 5, patient-cluster bootstrap; weekly results for reference")
  print(as.data.frame(out[out$metric %in% c("d_lr_tier", "idi"), ]), digits = 3)
})

# ==============================================================================
# TUNE: nested tuning of tree size for every tree
# ==============================================================================
step("TUNE", {
  set_cfg <- function(cfg) {
    if (exists("rpart", envir = globalenv(), inherits = FALSE)) rm("rpart", envir = globalenv())
    if (cfg$add == 0 && is.null(cfg$mb)) return(invisible(NULL))
    assign("rpart", function(formula, data, ..., control = rpart::rpart.control()) {
      control$maxdepth <- control$maxdepth + cfg$add
      if (!is.null(cfg$mb)) { control$minbucket <- cfg$mb; control$minsplit <- 2 * cfg$mb }
      rpart::rpart(formula, data = data, ..., control = control)
    }, envir = globalenv())
  }
  sp_main <- c("LM_7", "LM_14", "LM_21", "S07_14_21")
  for (r in N8_TUNE_REPS) {
    ck <- file.path(N8_CK, sprintf("TUNE_r%02d.rds", r)); if (file.exists(ck)) next
    t0 <- Sys.time(); fid <- fold_ids(r); P <- list(); CH <- list()
    for (f in 1:5) {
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
    nlog("  TUNE repeat ", r, " done (", mins(t0), " min)")
  }
  X <- lapply(list.files(N8_CK, "^TUNE_r\\d+\\.rds$", full.names = TRUE), readRDS)
  PT <- dplyr::bind_rows(lapply(X, `[[`, "P")); CH <- dplyr::bind_rows(lapply(X, `[[`, "choice"))
  mods <- c("staged_apriori", "parallel_apriori")
  out <- dplyr::bind_rows(delta_ci(PT[PT$version == "tuned", ], mods, label = "tuned (every tree, incl. clinical)"),
                          delta_ci(PT[PT$version == "default", ], mods, label = "default (same repeats)"))
  own <- PT %>% dplyr::mutate(status = as.integer(status == 1)) %>% dplyr::group_by(version, spec, model, rep) %>%
    dplyr::summarise(lr_tier = lrd(time, status, tier), cindex = cidx1(time, status, risk), .groups = "drop") %>%
    dplyr::group_by(version, spec, model) %>% dplyr::summarise(lr_tier = mean(lr_tier, na.rm = TRUE), cindex = mean(cindex, na.rm = TRUE), .groups = "drop")
  chosen <- CH %>% dplyr::count(spec, model, cfg) %>% dplyr::group_by(spec, model) %>% dplyr::mutate(pct = 100 * n / sum(n)) %>% dplyr::ungroup()
  save_out(out, "N8_TUNE_gains.csv", "R4 (1) tuning", "Gain over the clinical tree when every tree's maxdepth / minbucket is tuned by inner 3-fold CV vs defaults; subject bootstrap CI")
  save_out(own, "N8_TUNE_own_metrics.csv", "R4 (1) tuning", "Tier log rank and C index of each tree, tuned vs default")
  save_out(chosen, "N8_TUNE_choices.csv", "R4 (1) tuning", "How often each setting was chosen by inner CV")
  print(as.data.frame(own), digits = 3); print(as.data.frame(chosen))
})

# ==============================================================================
# TEDDY: sparse sampling experiment
# ==============================================================================
step("TEDDY", {
  EXT_DEFINE_ONLY <- TRUE
  EXT_OVERRIDES <- list(EXT_CORES = 1, EXT_OUT = file.path(OUT_DIR, "ext"))
  EXT <- new.env(parent = globalenv())
  assign("EXT_DEFINE_ONLY", TRUE, envir = EXT); assign("EXT_OVERRIDES", EXT_OVERRIDES, envir = EXT)
  sys.source("18_external_cohorts.R", envir = EXT)
  co <- EXT$load_cohort("TEDDY")
  L <- names(co$D); om <- unique(unlist(lapply(co$D, function(d) grep("_(tm|gm)$", names(d), value = TRUE))))
  subj <- sort(unique(unlist(lapply(co$D, `[[`, "subject_id"))))
  has_om <- function(d) rowSums(!is.na(d[, intersect(om, names(d)), drop = FALSE])) > 0
  mask <- function(D, frac, seed) { set.seed(seed); drop <- sample(subj, round(frac * length(subj)))
    lapply(D, function(d) { oc <- intersect(om, names(d)); d[d$subject_id %in% drop, oc] <- NA; d }) }
  single <- function(D) {             # each subject keeps its earliest available omics, carried forward
    first <- NULL
    for (l in L) { d <- D[[l]]; oc <- intersect(om, names(d))
      if (!is.null(first)) { m <- match(d$subject_id, first$subject_id); ix <- which(!is.na(m))
        d[ix, intersect(oc, names(first))] <- first[m[ix], intersect(oc, names(first))] }
      new <- d[has_om(d) & !(d$subject_id %in% if (is.null(first)) character(0) else first$subject_id), c("subject_id", oc), drop = FALSE]
      first <- if (is.null(first)) new else dplyr::bind_rows(first, new)
      D[[l]] <- d }
    D }
  SCEN <- list(full = function(D) D, half_no_omics = function(D) mask(D, .5, N8_SEED),
               one_sample = single, one_sample_half = function(D) mask(single(D), .5, N8_SEED))
  for (sn in names(SCEN)) {
    D <- SCEN[[sn]](co$D); specs <- EXT$make_specs(D)
    avail <- sapply(D, function(d) round(100 * mean(has_om(d)), 1))
    nlog("  TEDDY ", sn, ": % rows with omics by landmark = ", paste(names(avail), avail, sep = ":", collapse = " "))
    for (r in N8_TEDDY_REPS) {
      ck <- file.path(N8_CK, sprintf("TEDDY_%s_r%02d.rds", sn, r)); if (file.exists(ck)) next
      t0 <- Sys.time(); res <- EXT$run_design(specs, co$clin, co$h, r, EXT$EXT_SEED)
      saveRDS(cbind(scenario = sn, EXT$eval_P(res$P), pct_omics = paste(avail, collapse = "/")), ck)
      nlog("  TEDDY ", sn, " repeat ", r, " done (", mins(t0), " min)")
    }
  }
  M <- dplyr::bind_rows(lapply(list.files(N8_CK, "^TEDDY_.*\\.rds$", full.names = TRUE), readRDS))
  S <- EXT$summarise_M(M, "scenario")
  save_out(S, "N8_TEDDY_sparse_sampling.csv", "R1 (1); data limits", "TEDDY with omics thinned to COVID-like sparsity: full / half without omics / one sample carried forward / both; nested 5-fold CV")
  print(as.data.frame(S[S$metric %in% c("idi", "d_lr_tier") & S$model != "clin", ]), digits = 3)
})

# ==============================================================================
# DAILY_PERM: out-of-fold permutation test for the daily analysis (resumable)
# ==============================================================================
step("DAILY_PERM", {
  fid <- make_folds(VAL_SUBJ$strat, 3, VAL_SEED + 1)                    # same folds as the night 4 permutation test
  t0 <- Sys.time()
  for (b in 0:N8_DAILY_PERM_B) {
    ck <- file.path(N8_CK, sprintf("DPERM_%03d.rds", b)); if (file.exists(ck)) next
    st <- tryCatch({
      if (b > 0) permute_omics(N4_SEED + 1000 + b)
      P <- dplyr::bind_rows(lapply(1:3, function(f) daily_split(S_ALL[fid != f], S_ALL[fid == f], f)))
      restore_omics(); P$rep <- 1L; P$status <- as.integer(P$status == 1)
      R <- P[P$model == "clinonly4", c("rep", "spec", "subject_id", "row_lm", "risk", "tier")]; names(R)[5:6] <- c("risk_ref", "tier_ref")
      Q <- merge(P[P$model %in% c("staged_apriori", "parallel_apriori"), ], R, by = c("rep", "spec", "subject_id", "row_lm"))
      dplyr::bind_rows(lapply(split(Q, Q$model), function(z) data.frame(perm = b, model = z$model[1], t(dstats(z)))))
    }, error = function(e) { restore_omics(); nlog("  DAILY perm ", b, " failed: ", conditionMessage(e)); NULL })
    if (!is.null(st)) saveRDS(st, ck)
    if (b %% 10 == 0) nlog("  DAILY permutation ", b, "/", N8_DAILY_PERM_B, " (", mins(t0), " min)")
  }
  E <- dplyr::bind_rows(lapply(list.files(N8_CK, "^DPERM_\\d+\\.rds$", full.names = TRUE), readRDS))
  obs <- E[E$perm == 0, ]; nul <- E[E$perm > 0, ]
  pv <- dplyr::bind_rows(lapply(seq_len(nrow(obs)), function(i) { o <- obs[i, ]; z <- nul[nul$model == o$model, ]
    data.frame(model = o$model, n_perm = nrow(z), obs_idi = o$idi, p_idi = (1 + sum(z$idi >= o$idi, na.rm = TRUE)) / (1 + sum(!is.na(z$idi))),
               obs_d_lr_tier = o$d_lr_tier, p_d_lr_tier = (1 + sum(z$d_lr_tier >= o$d_lr_tier, na.rm = TRUE)) / (1 + sum(!is.na(z$d_lr_tier))),
               p_bonferroni_idi = NA, p_bonferroni_d_lr = NA) }))
  pv$p_bonferroni_idi <- pmin(1, 2 * pv$p_idi); pv$p_bonferroni_d_lr <- pmin(1, 2 * pv$p_d_lr_tier)
  save_out(pv, "N8_DAILY_permutation.csv", "Declared exploratory (dense landmarking)",
           "Out-of-fold permutation test for the daily stack (3-fold, omics shuffled, whole pipeline refit); Bonferroni x2 (day 14 primary + daily)")
  print(pv, digits = 3)
})

write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Night 8 finished.")
