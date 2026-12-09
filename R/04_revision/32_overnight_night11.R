# Plasmode simulation: type I error of the time-aware hazard ratio test.

N11_SIM_SEEDS <- 1:300; N11_SIM_N <- c(150, 300); N11_SIM_K <- 10
N11_BEN_REPS  <- 1:3;   N11_K <- 10
N11_PY        <- path.expand("~/.venvs/dl/bin/python"); N11_DL_SCRIPT <- "dl_fit.py"
N11_N_PC      <- 10;    N11_N_ENS <- 5
N11_DT_J      <- 8                                  # discrete-time intervals (BART, horseshoe)
N11_BART_POST <- 500;   N11_BART_SKIP <- 500
N11_BHS_N     <- 1000;  N11_BHS_BURN <- 500
N11_SEED      <- 1111
N11_FIT_MAX   <- 1200                               # seconds per model fit before it is skipped
N11_DL_STACKED <- FALSE                             # deep learning on the stacked data timed out every fold in repeat 1
if (exists("N11_OVERRIDES")) for (nm in names(N11_OVERRIDES)) assign(nm, N11_OVERRIDES[[nm]])
N11_JOBS <- get0("N11_JOBS", ifnotfound = c("SIM", "BEN"))

# ---- helpers from night 2 (benchmarks, pred_frame, eval_with_ref, prep_X, breslow_risk) ----------
N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = c("LM_7", "LM_14", "LM_21", "S07_14_21"))
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)
mins <- function(t0) round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)

N11_CK  <- file.path(OUT_DIR, "night11_ck"); dir.create(N11_CK, recursive = TRUE, showWarnings = FALSE)
N11_LOG <- file.path(OUT_DIR, "night11_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = N11_LOG, append = TRUE); message(msg) }
step11 <- function(label, expr) { if (!label %in% N11_JOBS) return(invisible(NULL)); t0 <- Sys.time(); nlog("start ", label)
  tryCatch({ force(expr); nlog("done ", label, " (", mins(t0), " min)") },
           error = function(e) nlog("FAILED ", label, ": ", conditionMessage(e))) }
dec <- file.path(OUT_DIR, "N11_declaration.txt")
if (!file.exists(dec)) writeLines(c(paste("Declared:", format(Sys.time())),
  "SIM: plasmode (HMP2 omics), 10-fold, seeds 1:300, null / clinical only / omics signal, n = 150 and 300;",
  "     rejection rate of the time-aware HR test (p < 0.05, HR > 1) with 95% Wilson interval; all reported.",
  "BEN: all benchmarks on the declared 10-fold folds (27_cv10_declared.R), repeats 1:3, LM_7 / LM_14 / LM_21 / stacked;",
  "     existing models plus BART survival, Bayesian horseshoe discrete-time hazard, logistic hazard network and",
  "     person-period TabPFN; clinical only and clinical + omics. Benchmarks only (not in the primary multiplicity);",
  "     reported whatever they show."), dec)
wilson <- function(x, n, z = 1.96) { p <- x / n; c0 <- p + z^2 / (2 * n); s <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
  cbind(lo = (c0 - s) / (1 + z^2 / n), hi = (c0 + s) / (1 + z^2 / n)) }

# ==============================================================================
# SIM: type I error and power of the time-aware HR test, more seeds (same code as night 9)
# ==============================================================================
step11("SIM", {
  if (!file.exists("hmp2_setup_cache.rds")) stop("hmp2_setup_cache.rds not found")
  EXT <- new.env(parent = globalenv())
  assign("EXT_DEFINE_ONLY", TRUE, envir = EXT); assign("EXT_OVERRIDES", list(EXT_CORES = 1, EXT_OUT = file.path(OUT_DIR, "ext")), envir = EXT)
  sys.source("18_external_cohorts.R", envir = EXT)
  lgz <- function(x) as.numeric(scale(qlogis(pmin(pmax(x, 0.005), 0.995))))
  base <- as.data.frame(readRDS("hmp2_setup_cache.rds")$datasets[["8"]]); base <- base[, grep("_(tm|gm)$", names(base)), drop = FALSE]
  sim_clin <- c("age", "sex", "BMI", "Disease_course", "smoking.status")
  k <- N11_SIM_K; assign("EXT_K", k, envir = EXT)
  for (n in N11_SIM_N) for (sc in c("null", "clinical_only", "omics_signal")) {
    ck <- file.path(N11_CK, sprintf("SIM_%s_n%d_k%d.rds", sc, n, k))
    L <- if (file.exists(ck)) readRDS(ck) else NULL
    todo <- setdiff(N11_SIM_SEEDS, L$seed); if (!length(todo)) next
    t0 <- Sys.time()
    for (chunk in split(todo, ceiling(seq_along(todo) / 25))) {          # save every 25 seeds
      per <- lapply(chunk, function(s) tryCatch({
        sd <- 90000 + 1000 * match(sc, c("null", "clinical_only", "omics_signal")) + 10 * n + s   # = night 9
        g <- EXT$gen_sim(base, n, sd, sc)
        d <- EXT$prep_lm(g$d, "8", EXT$SIM_H); d$row_id <- seq_len(nrow(d)); specs <- list(SIM = d)
        res <- EXT$run_design(specs, sim_clin, EXT$SIM_H, 1L, sd, ks = c(25, Inf))
        M <- EXT$eval_P(res$P); M <- M[M$model != "clin", c("model", "events", "idi", "d_lr_tier", "d_cindex")]
        P <- res$P; C <- P[P$model == "clin", c("row_id", "risk")]; names(C)[2] <- "r_clin"
        H <- dplyr::bind_rows(lapply(setdiff(unique(P$model), "clin"), function(m) { D <- merge(P[P$model == m, ], C, by = "row_id")
          D$z_int <- lgz(D$risk); D$z_clin <- lgz(D$r_clin)
          f <- tryCatch(survival::coxph(Surv(time, status) ~ z_int + z_clin, data = D), error = function(e) NULL)
          if (is.null(f) || !is.finite(coef(f)[1])) return(data.frame(model = m, log_hr = NA, p_hr = NA))
          data.frame(model = m, log_hr = unname(coef(f)[1]), p_hr = summary(f)$coefficients[1, 5]) }))
        cbind(scenario = sc, n = n, k = k, seed = s, merge(M, H, by = "model"))
      }, error = function(e) NULL))
      L <- dplyr::bind_rows(L, dplyr::bind_rows(per)); saveRDS(L, ck)
    }
    nlog("  SIM ", sc, " n=", n, " done (", mins(t0), " min, ", length(unique(L$seed)), " seeds)")
  }
  L <- dplyr::bind_rows(lapply(list.files(N11_CK, "^SIM_.*\\.rds$", full.names = TRUE), readRDS))
  S <- L %>% dplyr::filter(!is.na(p_hr)) %>% dplyr::group_by(scenario, n, k, model) %>%
    dplyr::summarise(seeds = dplyr::n(), events = round(mean(events)), rejections = sum(p_hr < .05 & log_hr > 0),
                     mean_hr = exp(mean(log_hr)), mean_d_lr_tier = mean(d_lr_tier, na.rm = TRUE), mean_idi = mean(idi, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(rate = rejections / seeds, rate_lo = wilson(rejections, seeds)[, "lo"], rate_hi = wilson(rejections, seeds)[, "hi"])
  save_out(S, "N11_SIM_type1.csv", "HR test validity (R2, R4)",
           "Plasmode, 10-fold, up to 300 seeds: rejection rate of the time-aware HR test with 95% Wilson interval (type I error under null / clinical only, power under omics signal)")
  print(as.data.frame(S[, c("scenario", "n", "model", "seeds", "rate", "rate_lo", "rate_hi")]), digits = 3)
})

# ==============================================================================
# BEN: benchmarks on the declared 10-fold folds
# ==============================================================================
folds11 <- function(r) make_folds(VAL_SUBJ$strat, N11_K, VAL_SEED + 1000 + r)        # = 27_cv10_declared.R

omic_pcs <- function(dtr, dte, omic, k) {                                             # = night 3
  if (!length(omic)) return(NULL)
  X <- prep_X(dtr, dte, omic); if (is.null(X) || ncol(X$tr) < 2) return(NULL)
  pc <- prcomp(X$tr, center = TRUE, scale. = TRUE); k <- min(k, ncol(pc$x))
  list(tr = pc$x[, 1:k, drop = FALSE], te = stats::predict(pc, X$te)[, 1:k, drop = FALSE])
}

# deep learning: DeepSurv, TabPFN (binary, as night 3), logistic hazard, person-period TabPFN
dl_fit11 <- function(dtr, dte, clin, omic, set, seed) {
  X <- prep_X(dtr, dte, clin); if (is.null(X)) return(NULL)
  if (set == "int") { P <- omic_pcs(dtr, dte, omic, N11_N_PC); if (is.null(P)) return(NULL)
    X$tr <- cbind(X$tr, P$tr); X$te <- cbind(X$te, P$te) }
  nm <- paste0("x", seq_len(ncol(X$tr)))
  wd <- tempfile("dl11_"); dir.create(wd); on.exit(unlink(wd, recursive = TRUE))
  tr <- data.frame(time = pmax(dtr$intub_to_event, 1e-3), status = dtr$outcome_60daydeath,
                   group = as.character(dtr$subject_id), h = dtr$h, X$tr); names(tr)[-(1:4)] <- nm
  te <- data.frame(h = dte$h, X$te); names(te)[-1] <- nm
  write.csv(tr, file.path(wd, "train.csv"), row.names = FALSE); write.csv(te, file.path(wd, "test.csv"), row.names = FALSE)
  writeLines(sprintf('{"seed": %d, "n_ens": %d, "models": ["deepsurv", "tabpfn", "lhaz", "tabpfn_dt"]}', as.integer(seed), N11_N_ENS),
             file.path(wd, "cfg.json"))
  err <- suppressWarnings(system2(N11_PY, c(shQuote(normalizePath(N11_DL_SCRIPT)), shQuote(wd)), stdout = TRUE, stderr = TRUE,
                                  timeout = N11_FIT_MAX * 2, env = c("OMP_NUM_THREADS=1", "KMP_DUPLICATE_LIB_OK=TRUE")))
  if (!file.exists(file.path(wd, "out_test.csv"))) stop("python failed: ", paste(tail(err, 3), collapse = " | "))
  otr <- read.csv(file.path(wd, "out_train.csv")); ote <- read.csv(file.path(wd, "out_test.csv"))
  ok <- function(col) col %in% names(otr) && all(is.finite(otr[[col]])) && all(is.finite(ote[[col]]))
  res <- list(info = readLines(file.path(wd, "info.txt"), warn = FALSE))
  if (ok("deepsurv_lp")) res$deepsurv <- list(
    tr = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, otr$deepsurv_lp, otr$deepsurv_lp, dtr$h),
    te = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, otr$deepsurv_lp, ote$deepsurv_lp, dte$h))
  if (ok("tabpfn_p"))    res$tabpfn    <- list(tr = otr$tabpfn_p,    te = ote$tabpfn_p)
  if (ok("lhaz_p"))      res$lhaz      <- list(tr = otr$lhaz_p,      te = ote$lhaz_p)
  if (ok("tabpfn_dt_p")) res$tabpfn_dt <- list(tr = otr$tabpfn_dt_p, te = ote$tabpfn_dt_p)
  res
}

# BART survival: discrete time on N11_DT_J quantile intervals; risk = 1 - S(h)
fit_bart <- function(dtr, dte, vars, seed) {
  X <- prep_X(dtr, dte, vars); if (is.null(X)) return(NULL)
  ntr <- nrow(X$tr); sparse <- ncol(X$tr) > 30
  f <- BART::surv.bart(x.train = X$tr, times = pmax(dtr$intub_to_event, 1e-3), delta = dtr$outcome_60daydeath,
                       x.test = rbind(X$tr, X$te), K = N11_DT_J, sparse = sparse,
                       ndpost = N11_BART_POST, nskip = N11_BART_SKIP, printevery = 1e8, seed = seed)
  tt <- f$times; S <- matrix(f$surv.test.mean, ncol = length(tt), byrow = TRUE)        # rows = subjects, time fastest
  risk_at <- function(S, h) { j <- findInterval(h, tt); ifelse(j == 0, 0, 1 - S[cbind(seq_len(nrow(S)), pmax(j, 1))]) }
  list(tr = risk_at(S[seq_len(ntr), , drop = FALSE], dtr$h), te = risk_at(S[-seq_len(ntr), , drop = FALSE], dte$h),
       info = paste0("bart;K=", length(tt), ";sparse=", sparse, ";p=", ncol(X$tr)))
}

# Bayesian discrete-time hazard: logistic regression on person-period rows, horseshoe prior
dt_cuts <- function(t, e, h_all, J) {
  hmax <- max(h_all); ev <- t[e == 1 & t <= hmax]
  q <- if (length(ev) >= J) stats::quantile(ev, seq(0, 1, length.out = J + 1)[-c(1, J + 1)], names = FALSE) else numeric(0)
  cu <- sort(unique(round(c(0, q, unique(h_all), hmax), 6))); cu[cu <= hmax]
}
person_period <- function(t, e, cuts) {
  rows <- lapply(seq_along(t), function(i) { j <- which(cuts[-length(cuts)] < t[i])
    if (!length(j)) return(NULL); data.frame(i = i, j = j, y = as.integer(e[i] == 1 & t[i] <= cuts[j + 1] & t[i] > cuts[j])) })
  dplyr::bind_rows(rows)
}
fit_bhs <- function(dtr, dte, vars, seed, clin = NULL, omic = NULL) {
  X <- prep_X(dtr, dte, if (is.null(clin)) vars else clin); if (is.null(X)) return(NULL)
  if (length(omic)) { P <- omic_pcs(dtr, dte, omic, N11_N_PC); if (!is.null(P)) { X$tr <- cbind(X$tr, P$tr); X$te <- cbind(X$te, P$te) } }   # omics as PCs (raw omics too slow)
  mu <- colMeans(X$tr); s <- apply(X$tr, 2, sd); s[!is.finite(s) | s == 0] <- 1
  Ztr <- sweep(sweep(X$tr, 2, mu), 2, s, "/"); Zte <- sweep(sweep(X$te, 2, mu), 2, s, "/")
  t <- pmax(dtr$intub_to_event, 1e-3); e <- dtr$outcome_60daydeath
  cuts <- dt_cuts(t, e, c(dtr$h, dte$h), N11_DT_J); nJ <- length(cuts) - 1
  pp <- person_period(t, e, cuts); if (length(unique(pp$y)) < 2) return(NULL)
  Jd <- function(j) { M <- matrix(0, length(j), nJ); M[cbind(seq_along(j), j)] <- 1; colnames(M) <- paste0("int", seq_len(nJ)); M[, -1, drop = FALSE] }
  mk <- function(Z, i, j) { D <- data.frame(Jd(j), Z[i, , drop = FALSE]); names(D) <- c(colnames(Jd(1)), paste0("x", seq_len(ncol(Z)))); D }
  D <- mk(Ztr, pp$i, pp$j); D$y <- factor(pp$y, levels = c(0, 1))
  set.seed(seed)
  f <- bayesreg::bayesreg(y ~ ., data = D, model = "logistic", prior = "horseshoe", n.samples = N11_BHS_N, burnin = N11_BHS_BURN, thin = 1)
  haz <- function(Z) { i <- rep(seq_len(nrow(Z)), each = nJ); j <- rep(seq_len(nJ), nrow(Z))
    p <- as.numeric(stats::predict(f, mk(Z, i, j), type = "prob")); matrix(p, ncol = nJ, byrow = TRUE) }
  Htr <- haz(Ztr)
  fitted_pp <- Htr[cbind(pp$i, pp$j)]                                                  # orientation check: P(y = 1)
  if (isTRUE(stats::cor(fitted_pp, pp$y) < 0)) { flip <- TRUE; Htr <- 1 - Htr } else flip <- FALSE
  Hte <- haz(Zte); if (flip) Hte <- 1 - Hte
  rk <- function(H, h) { keep <- outer(h, cuts[-1], ">=") ; 1 - exp(rowSums(log(pmax(1 - H, 1e-9)) * keep)) }
  list(tr = rk(Htr, dtr$h), te = rk(Hte, dte$h), info = paste0("bhs;intervals=", nJ, ";p=", ncol(Ztr), ";rows=", nrow(D), ";flip=", flip))
}

ben_fold <- function(r, k) {
  ck <- file.path(N11_CK, sprintf("BEN_r%02d_f%02d.rds", r, k)); if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time(); fid <- folds11(r)
  test <- S_ALL[fid == k]; train <- setdiff(S_ALL, test)
  tr <- build_lm_union(train, ALL_LMS, "bsv_apriori", NULL, slopes = FALSE)
  te <- build_lm_union(test,  ALL_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
  fp <- fit_predict(tr, list(test = te), fold = k)
  P <- list(fp$preds$test); INFO <- list()
  add <- function(sp, model, res, t1) {
    P[[length(P) + 1]] <<- pred_frame(sp, model, k, dte, res$te, res$tr)
    INFO[[length(INFO) + 1]] <<- data.frame(rep = r, fold = k, spec = sp$name, model = model, info = paste(res$info, collapse = " | "),
                                            seconds = round(as.numeric(difftime(Sys.time(), t1, units = "secs"))))
  }
  for (sp in SPECS) {
    dtr <- spec_df(tr, sp, "LOCF"); dte <- spec_df(te, sp, "LOCF")
    if (is.null(dtr) || is.null(dte) || !nrow(dte) || sum(dtr$outcome_60daydeath) < 8) next
    tr0 <- dtr[, setdiff(names(dtr), c("subject_id", "post_intub_daynum")), drop = FALSE]
    fl <- tr$feats[paste0("LM_", sp$lms)]
    pools <- get_pools(tr0, sp$name, "LOCF", feats = fl[[1]])
    omic <- intersect(pools$omic, own_omic_cols(fl, tr$colmap, "LOCF"))
    tryCatch({ str <- add_scores(dtr); ste <- add_scores(dte)
      for (sc in c("total_sofa", "total_apache2")) { s_ <- severity_preds(str, ste, sc); lab <- if (sc == "total_sofa") "sofa" else "apache"
        P[[length(P) + 1]] <- pred_frame(sp, paste0(lab, "_tier"), k, dte, s_$tier$te, s_$tier$tr)
        P[[length(P) + 1]] <- pred_frame(sp, paste0(lab, "_cox"),  k, dte, s_$cox$te,  s_$cox$tr) }
    }, error = function(e) nlog("  severity ", sp$name, " r", r, " f", k, ": ", conditionMessage(e)))
    if (has("party")) { t1 <- Sys.time()
      bc <- tryCatch(bag_clin_preds(dtr, dte, pools$clin, 50, N11_SEED + 7 * r + k), error = function(e) NULL)
      if (!is.null(bc)) add(sp, "bag_clin", list(tr = bc$tr, te = bc$te, info = "bagged ctree"), t1) }
    fitters <- list(enet = if (has("glmnet")) fit_enet, boost = if (has("mboost")) fit_boost,
                    rsf = if (has("randomForestSRC")) fit_rsf else if (has("ranger")) fit_rsf_ranger,
                    bart = if (has("BART")) fit_bart, bhs = if (has("bayesreg")) fit_bhs)
    for (mdl in names(fitters)) { fn <- fitters[[mdl]]; if (is.null(fn)) next
      for (set in c("clin", "int")) { t1 <- Sys.time()
        vars <- if (set == "clin") pools$clin else c(pools$clin, omic)
        setTimeLimit(elapsed = N11_FIT_MAX, transient = TRUE)
        res <- tryCatch(if (mdl == "bhs") fn(dtr, dte, vars, N11_SEED + 100 * r + k, clin = pools$clin, omic = if (set == "int") omic)
                        else fn(dtr, dte, vars, N11_SEED + 100 * r + k),
                        error = function(e) { nlog("  ", mdl, "_", set, " ", sp$name, " r", r, " f", k, ": ", conditionMessage(e)); NULL })
        setTimeLimit(elapsed = Inf)
        nlog("    r", r, " f", k, " ", sp$name, " ", mdl, "_", set, if (is.null(res)) " skipped" else "", " (", mins(t1), " min)")
        if (!is.null(res)) add(sp, paste0(mdl, "_", set), res, t1) } }
    if (file.exists(N11_PY) && file.exists(N11_DL_SCRIPT) && (N11_DL_STACKED || length(sp$lms) == 1)) for (set in c("clin", "int")) { t1 <- Sys.time()
      res <- tryCatch(dl_fit11(dtr, dte, pools$clin, omic, set, N11_SEED + 100 * r + k),
                      error = function(e) { nlog("  dl_", set, " ", sp$name, " r", r, " f", k, ": ", conditionMessage(e)); NULL })
      nlog("    r", r, " f", k, " ", sp$name, " deep learning_", set, if (is.null(res)) " failed" else "", " (", mins(t1), " min)")
      if (is.null(res)) next
      for (m in c("deepsurv", "tabpfn", "lhaz", "tabpfn_dt")) if (!is.null(res[[m]])) add(sp, paste0(m, "_", set), c(res[[m]], list(info = res$info)), t1)
      bad <- grep("ERROR", res$info, value = TRUE); if (length(bad) && r == min(N11_BEN_REPS) && k == 1) for (b in bad) nlog("  ", set, " ", sp$name, ": ", b) }
  }
  saveRDS(list(P = dplyr::bind_rows(P), info = dplyr::bind_rows(INFO)), ck)
  nlog("  BEN r", r, " fold ", k, " done (", mins(t0), " min)")
  gc(verbose = FALSE)
}

step11("BEN", {
  if (!has("BART")) nlog("  BART not installed: bart_* skipped")
  if (!has("bayesreg")) nlog("  bayesreg not installed: bhs_* skipped")
  if (!file.exists(N11_PY)) nlog("  Python venv not found at ", N11_PY, ": deep learning skipped")
  for (r in N11_BEN_REPS) for (k in seq_len(N11_K)) ben_fold(r, k)
  # metrics per complete repeat (pooled over its 10 held-out folds)
  MX <- list(); INFO <- list()
  for (r in N11_BEN_REPS) {
    ff <- file.path(N11_CK, sprintf("BEN_r%02d_f%02d.rds", r, seq_len(N11_K))); if (!all(file.exists(ff))) next
    R <- lapply(ff, readRDS); P <- dplyr::bind_rows(lapply(R, `[[`, "P")); INFO[[r]] <- dplyr::bind_rows(lapply(R, `[[`, "info"))
    MX[[r]] <- cbind(rep = as.character(r), dplyr::bind_rows(eval_with_ref(P, "clinonly4"), if ("sofa_cox" %in% P$model) eval_with_ref(P, "sofa_cox")))
  }
  Mx <- dplyr::bind_rows(MX); if (!nrow(Mx)) stop("no complete repeat yet (resume to finish)")
  if (!"ref" %in% names(Mx)) Mx$ref <- "clinonly4"
  ids <- c("rep", "ref", "spec", "eval_lm")
  refm <- Mx %>% dplyr::filter(model == ref) %>% dplyr::select(dplyr::all_of(ids), cindex_ref = cindex, lr_tier_ref = lr_tier, brier_ref = brier) %>%
    dplyr::distinct(rep, ref, spec, eval_lm, .keep_all = TRUE)
  Mx <- Mx %>% dplyr::left_join(refm, by = ids) %>%
    dplyr::mutate(d_cindex = cindex - cindex_ref, d_lr_tier = lr_tier - lr_tier_ref, d_brier = brier - brier_ref)
  save_out(Mx, "N11_BEN_long.csv", "R2, R3, R4 benchmarks", "All benchmarks on the declared 10-fold folds: pooled out-of-fold metrics per repeat (ref = clinonly4 or sofa_cox)")
  q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
  S <- Mx %>% tidyr::pivot_longer(c(cindex, lr_tier, brier, idi, d_cindex, d_lr_tier, d_brier), names_to = "metric") %>%
    dplyr::group_by(ref, spec, eval_lm, model, metric) %>%
    dplyr::summarise(repeats = sum(!is.na(value)), mean = mean(value, na.rm = TRUE), lo = q(value, .025), hi = q(value, .975), .groups = "drop")
  save_out(S, "N11_BEN_summary.csv", "R2, R3, R4 benchmarks", "Mean and 2.5 to 97.5 percentile across 10-fold repeats")
  save_out(dplyr::bind_rows(INFO), "N11_BEN_info.csv", "R4 tuning", "Tuned settings, notes and fit time per model and fold")
  print(as.data.frame(S %>% dplyr::filter(ref == "clinonly4", metric %in% c("d_cindex", "d_lr_tier"), spec == "LM_14") %>%
                        dplyr::select(model, metric, mean, lo, hi)), digits = 3)
})
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Night 11 finished.")
