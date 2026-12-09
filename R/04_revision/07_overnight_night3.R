# Deep learning benchmarks (DeepSurv, logistic hazard network) and TabPFN on the shared folds.

N3_PY        <- path.expand("~/.venvs/dl/bin/python")
N3_SCRIPT    <- "dl_fit.py"
N3_REPEATS   <- 5
N3_SPECS     <- c("LM_7", "LM_14", "LM_21", "S07_14_21")
N3_N_PC      <- 10
N3_N_ENS     <- 5
N3_J_REPEATS <- 3
N3_SEED      <- 4040
N3_RUN_J     <- TRUE
if (exists("N3_OVERRIDES")) for (nm in names(N3_OVERRIDES)) assign(nm, N3_OVERRIDES[[nm]])

# ---- helpers from 06 (its queue is skipped) ----------------------------------
N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = N3_SPECS)
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)

N3_CK  <- file.path(OUT_DIR, "night3_ck"); dir.create(N3_CK, recursive = TRUE, showWarnings = FALSE)
N3_LOG <- file.path(OUT_DIR, "night3_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = N3_LOG, append = TRUE); message(msg)
}

# ==============================================================================
# D. DEEP LEARNING
# ==============================================================================
dl_ready <- function() {
  if (!file.exists(N3_PY)) return("Python venv not found at ~/.venvs/dl (run the one-time setup)")
  if (!file.exists(N3_SCRIPT)) return("dl_fit.py not found in the working directory")
  NULL
}

# Training-fold PCA of the omics block; test projected with training centring / scaling
omic_pcs <- function(dtr, dte, omic, k) {
  if (!length(omic)) return(NULL)
  X <- prep_X(dtr, dte, omic); if (is.null(X) || ncol(X$tr) < 2) return(NULL)
  pc <- prcomp(X$tr, center = TRUE, scale. = TRUE)
  k <- min(k, ncol(pc$x))
  list(tr = pc$x[, 1:k, drop = FALSE], te = stats::predict(pc, X$te)[, 1:k, drop = FALSE])
}

dl_fit <- function(dtr, dte, clin, omic, set, seed) {
  X <- prep_X(dtr, dte, clin); if (is.null(X)) return(NULL)
  if (set == "int") {
    P <- omic_pcs(dtr, dte, omic, N3_N_PC); if (is.null(P)) return(NULL)
    X$tr <- cbind(X$tr, P$tr); X$te <- cbind(X$te, P$te)
  }
  nm <- paste0("x", seq_len(ncol(X$tr)))
  wd <- tempfile("dl_"); dir.create(wd); on.exit(unlink(wd, recursive = TRUE))
  tr <- data.frame(time = pmax(dtr$intub_to_event, 1e-3), status = dtr$outcome_60daydeath,
                   group = as.character(dtr$subject_id), X$tr); names(tr)[-(1:3)] <- nm
  te <- data.frame(X$te); names(te) <- nm
  write.csv(tr, file.path(wd, "train.csv"), row.names = FALSE)
  write.csv(te, file.path(wd, "test.csv"), row.names = FALSE)
  writeLines(sprintf('{"seed": %d, "n_ens": %d, "models": ["deepsurv", "tabpfn"]}', as.integer(seed), N3_N_ENS),
             file.path(wd, "cfg.json"))
  err <- suppressWarnings(system2(N3_PY, c(shQuote(normalizePath(N3_SCRIPT)), shQuote(wd)),
                                  stdout = TRUE, stderr = TRUE, timeout = 1800,
                                  env = c("OMP_NUM_THREADS=1", "KMP_DUPLICATE_LIB_OK=TRUE")))
  if (!file.exists(file.path(wd, "out_test.csv"))) stop("python failed: ", paste(tail(err, 3), collapse = " | "))
  otr <- read.csv(file.path(wd, "out_train.csv")); ote <- read.csv(file.path(wd, "out_test.csv"))
  info <- readLines(file.path(wd, "info.txt"), warn = FALSE)
  res <- list(info = info)
  if (all(is.finite(otr$deepsurv_lp)) && all(is.finite(ote$deepsurv_lp)))
    res$deepsurv <- list(
      tr = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, otr$deepsurv_lp, otr$deepsurv_lp, dtr$h),
      te = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, otr$deepsurv_lp, ote$deepsurv_lp, dte$h))
  if (all(is.finite(otr$tabpfn_p)) && all(is.finite(ote$tabpfn_p)))
    res$tabpfn <- list(tr = otr$tabpfn_p, te = ote$tabpfn_p)
  res
}

job_dl <- function(r) {
  ck <- file.path(N3_CK, sprintf("D_cv_r%02d.rds", r))
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  fid <- make_folds(VAL_SUBJ$strat, VAL_CV_K, VAL_SEED + r)       # identical to 02 / 05 / 06
  P <- list(); INFO <- list()
  for (k in seq_len(VAL_CV_K)) {
    test <- S_ALL[fid == k]; train <- setdiff(S_ALL, test)
    tr <- build_lm_union(train, ALL_LMS, "bsv_apriori", NULL, slopes = FALSE)
    te <- build_lm_union(test,  ALL_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
    fp <- fit_predict(tr, list(test = te), fold = k)
    P[[length(P) + 1]] <- fp$preds$test[fp$preds$test$model == "clinonly4", ]
    for (sp in SPECS) {
      dtr <- spec_df(tr, sp, "LOCF"); dte <- spec_df(te, sp, "LOCF")
      if (is.null(dtr) || is.null(dte) || !nrow(dte) || sum(dtr$outcome_60daydeath) < 8) next
      tr0 <- dtr[, setdiff(names(dtr), c("subject_id", "post_intub_daynum")), drop = FALSE]
      fl <- tr$feats[paste0("LM_", sp$lms)]
      pools <- get_pools(tr0, sp$name, "LOCF", feats = fl[[1]])
      omic <- intersect(pools$omic, own_omic_cols(fl, tr$colmap, "LOCF"))
      tryCatch({
        str <- add_scores(dtr); ste <- add_scores(dte)
        s <- severity_preds(str, ste, "total_sofa")
        P[[length(P) + 1]] <- pred_frame(sp, "sofa_cox", k, dte, s$cox$te, s$cox$tr)
      }, error = function(e) nlog("  sofa ", sp$name, " fold ", k, ": ", conditionMessage(e)))
      for (set in c("clin", "int")) {
        t1 <- Sys.time()
        res <- tryCatch(dl_fit(dtr, dte, pools$clin, omic, set, N3_SEED + 100 * r + k),
                        error = function(e) { nlog("  dl_", set, " ", sp$name, " fold ", k, ": ", conditionMessage(e)); NULL })
        if (is.null(res)) next
        for (m in c("deepsurv", "tabpfn")) if (!is.null(res[[m]]))
          P[[length(P) + 1]] <- pred_frame(sp, paste0(m, "_", set), k, dte, res[[m]]$te, res[[m]]$tr)
        bad <- grep("ERROR", res$info, value = TRUE)
        if (length(bad) && r == 1 && k == 1) for (b in bad) nlog("  ", set, " ", sp$name, ": ", b)
        INFO[[length(INFO) + 1]] <- data.frame(rep = r, fold = k, spec = sp$name, set = set,
                                               info = paste(res$info, collapse = " | "),
                                               seconds = round(as.numeric(difftime(Sys.time(), t1, units = "secs"))))
      }
    }
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  met <- dplyr::bind_rows(eval_with_ref(P, "clinonly4"), if ("sofa_cox" %in% P$model) eval_with_ref(P, "sofa_cox"))
  saveRDS(list(metrics = cbind(rep = as.character(r), met), info = dplyr::bind_rows(INFO)), ck)
  nlog("D deep learning repeat ", r, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}

# ==============================================================================
# J. JOINT MODELS, FIXED
# ==============================================================================
# Empirical Bayes value and slope at landmark tt for every subject, from an lme
# fitted on the training fold (random intercept and slope); data up to tt only.
eb_at <- function(fit, long, v, ids, tt) {
  beta <- nlme::fixef(fit); D <- as.matrix(nlme::getVarCov(fit)); s2 <- fit$sigma^2
  out <- matrix(NA_real_, length(ids), 2, dimnames = list(ids, c("val", "slope")))
  for (i in seq_along(ids)) {
    d <- long[long$subject_id == ids[i] & long$time <= tt & !is.na(long[[v]]), , drop = FALSE]
    b <- c(0, 0)
    if (nrow(d)) {
      Z <- cbind(1, d$time); V <- Z %*% D %*% t(Z) + diag(s2, nrow(d))
      b <- as.numeric(D %*% t(Z) %*% solve(V, d[[v]] - Z %*% beta))
    }
    out[i, ] <- c(beta[1] + b[1] + (beta[2] + b[2]) * tt, beta[2] + b[2])
  }
  out
}

jm2_preds <- function(Ltr, Lte, dtr, dte, tt, mk) {
  idtr <- as.character(dtr$subject_id); idte <- as.character(dte$subject_id)
  Ftr <- data.frame(row.names = seq_along(idtr)); Fte <- data.frame(row.names = seq_along(idte))
  for (v in mk) {
    dd <- Ltr$long[!is.na(Ltr$long[[v]]), c("subject_id", "time", v)]
    f <- tryCatch(nlme::lme(as.formula(paste(v, "~ time")), random = ~ time | subject_id, data = dd,
                            control = nlme::lmeControl(opt = "optim")), error = function(e) NULL)
    if (is.null(f)) next
    a <- eb_at(f, Ltr$long, v, unique(idtr), tt); b <- eb_at(f, Lte$long, v, unique(idte), tt)
    Ftr[[paste0(v, "_val")]] <- a[idtr, "val"]; Ftr[[paste0(v, "_slope")]] <- a[idtr, "slope"]
    Fte[[paste0(v, "_val")]] <- b[idte, "val"]; Fte[[paste0(v, "_slope")]] <- b[idte, "slope"]
  }
  age <- setNames(c(Ltr$base$age, Lte$base$age), c(Ltr$base$subject_id, Lte$base$subject_id))
  Ftr$age <- unname(age[idtr]); Fte$age <- unname(age[idte])
  med <- vapply(Ftr, median, numeric(1), na.rm = TRUE)
  for (v in names(Ftr)) { Ftr[[v]][is.na(Ftr[[v]])] <- med[[v]]; Fte[[v]][is.na(Fte[[v]])] <- med[[v]] }
  y <- Surv(pmax(dtr$intub_to_event, 1e-3), dtr$outcome_60daydeath)
  cf <- tryCatch(coxph(y ~ ., data = Ftr), error = function(e) NULL)
  if (is.null(cf) || any(!is.finite(coef(cf)))) {           # fall back to values only
    keep <- c(grep("_val$", names(Ftr), value = TRUE), "age")
    cf <- coxph(y ~ ., data = Ftr[, keep, drop = FALSE]); Ftr <- Ftr[, keep, drop = FALSE]; Fte <- Fte[, keep, drop = FALSE]
  }
  b <- coef(cf); b[!is.finite(b)] <- 0
  lp_tr <- as.numeric(as.matrix(Ftr[, names(b), drop = FALSE]) %*% b)
  lp_te <- as.numeric(as.matrix(Fte[, names(b), drop = FALSE]) %*% b)
  list(tr = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, lp_tr, lp_tr, dtr$h),
       te = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, lp_tr, lp_te, dte$h),
       info = paste(names(b), signif(b, 3), sep = "=", collapse = ";"))
}

# JMbayes2 dynamic prediction at landmark tt, robust to both return formats
jm_predict_lm2 <- function(fit, L, ids, tt) {
  nd <- L$long[L$long$subject_id %in% ids & L$long$time <= tt, , drop = FALSE]
  nd <- dplyr::left_join(nd, L$base[, c("subject_id", "age")], by = "subject_id")
  nd$T <- tt; nd$D <- 0
  if (!nrow(nd)) return(NULL)
  p <- stats::predict(fit, newdata = nd, process = "event", times = c(tt + 1e-6, 60), return_newdata = TRUE)
  if (is.data.frame(p) && "pred_CIF" %in% names(p)) {
    tv <- if ("time" %in% names(p)) "time" else names(p)[grep("time", names(p))[1]]
    p <- p[order(as.character(p$subject_id), p[[tv]]), ]
    p <- p[!duplicated(as.character(p$subject_id), fromLast = TRUE), ]
    return(setNames(p$pred_CIF, as.character(p$subject_id)))
  }
  p <- stats::predict(fit, newdata = nd, process = "event", times = c(tt + 1e-6, 60))
  if (is.list(p) && !is.null(p$pred)) {
    d <- data.frame(id = as.character(p$id), t = p$times, cif = p$pred)
    d <- d[order(d$id, d$t), ]; d <- d[!duplicated(d$id, fromLast = TRUE), ]
    return(setNames(d$cif, d$id))
  }
  stop("unrecognised JMbayes2 prediction format")
}

job_jm2 <- function(r) {
  ck <- file.path(N3_CK, sprintf("J2_r%02d.rds", r))
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  fid <- make_folds(VAL_SUBJ$strat, VAL_CV_K, VAL_SEED + r)
  lm_specs <- lapply(c(7, 14, 21), function(tt) list(name = paste0("LM_", tt), lms = tt, stack = FALSE, time_var = FALSE))
  P <- list(); LOG <- list(); DIAG <- list()
  note <- function(...) LOG[[length(LOG) + 1]] <<- paste0(...)
  for (k in seq_len(VAL_CV_K)) {
    test <- S_ALL[fid == k]; train <- setdiff(S_ALL, test)
    tr <- build_lm_union(train, c(7, 14, 21), "bsv_apriori", NULL, slopes = FALSE)
    te <- build_lm_union(test,  c(7, 14, 21), "bsv_apriori", tr$feats, slopes = FALSE)
    SPECS_keep <- SPECS; SPECS <<- lm_specs
    fp <- fit_predict(tr, list(test = te), fold = k)
    SPECS <<- SPECS_keep
    P[[length(P) + 1]] <- fp$preds$test[fp$preds$test$model == "clinonly4", ]
    Ltr <- long_markers(train); Lte <- long_markers(test); mk <- Ltr$markers

    # two-stage landmark joint model
    if (has("nlme")) for (sp in lm_specs) {
      dtr <- spec_df(tr, sp, "LOCF"); dte <- spec_df(te, sp, "LOCF")
      if (is.null(dte) || !nrow(dte)) next
      res <- tryCatch(jm2_preds(Ltr, Lte, dtr, dte, sp$lms, mk), error = function(e) { note("jm_2stage ", sp$name, " fold ", k, ": ", conditionMessage(e)); NULL })
      if (!is.null(res)) {
        P[[length(P) + 1]] <- pred_frame(sp, "jm_2stage", k, dte, res$te, res$tr)
        if (k == 1) note("jm_2stage ", sp$name, " Cox coefficients: ", res$info)
      }
    }

    # JMbayes2
    if (has("JMbayes2") && has("nlme")) {
      ok_ids <- Reduce(intersect, lapply(mk, function(v) unique(Ltr$long$subject_id[!is.na(Ltr$long[[v]])])))
      jm_fit <- tryCatch({
        dd_all <- Ltr$long[Ltr$long$subject_id %in% ok_ids, c("subject_id", "time", mk)]
        lmes <- lapply(mk, function(v)
          nlme::lme(as.formula(paste(v, "~ time")), random = ~ time | subject_id, data = dd_all,
                    na.action = na.exclude, control = nlme::lmeControl(opt = "optim")))
        cx <- coxph(Surv(T, D) ~ age, data = Ltr$base[Ltr$base$subject_id %in% ok_ids, ], x = TRUE)
        JMbayes2::jm(cx, lmes, time_var = "time", id_var = "subject_id",
                     n_iter = N2_JM_ITER, n_burnin = floor(N2_JM_ITER / 3), n_chains = 1, cores = 1)
      }, error = function(e) { note("JM fit fold ", k, ": ", conditionMessage(e)); NULL })
      if (!is.null(jm_fit) && k == 1) {
        al <- tryCatch(summary(jm_fit)$Survival, error = function(e) NULL)
        if (!is.null(al)) note("JM fold 1 association: ", paste(rownames(al), signif(al[, 1], 3), sep = "=", collapse = "; "))
      }
      if (!is.null(jm_fit)) for (sp in lm_specs) {
        dte <- spec_df(te, sp, "LOCF"); dtr <- spec_df(tr, sp, "LOCF")
        if (is.null(dte) || !nrow(dte)) next
        pr_te <- tryCatch(jm_predict_lm2(jm_fit, Lte, as.character(dte$subject_id), sp$lms),
                          error = function(e) { note("JM predict ", sp$name, " fold ", k, ": ", conditionMessage(e)); NULL })
        pr_tr <- tryCatch(jm_predict_lm2(jm_fit, Ltr, as.character(dtr$subject_id), sp$lms), error = function(e) NULL)
        if (is.null(pr_te) || is.null(pr_tr)) next
        rte <- unname(pr_te[as.character(dte$subject_id)]); rtr <- unname(pr_tr[as.character(dtr$subject_id)])
        DIAG[[length(DIAG) + 1]] <- data.frame(rep = r, fold = k, spec = sp$name, model = "joint_model",
          n_test = length(rte), matched = sum(!is.na(rte)), risk_mean = mean(rte, na.rm = TRUE), risk_sd = sd(rte, na.rm = TRUE),
          cindex_raw = tryCatch(survival::concordance(Surv(dte$intub_to_event, dte$outcome_60daydeath) ~ rte,
                                                      reverse = TRUE)$concordance, error = function(e) NA_real_))
        fill <- mean(rtr, na.rm = TRUE)                      # subjects without marker data: training mean
        rte[is.na(rte)] <- fill; rtr[is.na(rtr)] <- fill
        P[[length(P) + 1]] <- pred_frame(sp, "joint_model", k, dte, rte, rtr)
      }
    } else note("JMbayes2 or nlme not installed")

    # DynForest, subjects aligned across timeData, fixedData and Y
    if (has("DynForest")) {
      idmap <- setNames(seq_along(S_ALL), S_ALL)
      mkdf <- function(L) {
        td <- L$long; td$id <- unname(idmap[td$subject_id]); td$subject_id <- NULL
        td <- td[rowSums(!is.na(td[, mk, drop = FALSE])) > 0, , drop = FALSE]
        fd <- L$base[, c("subject_id", "age", "sex")]; fd$id <- unname(idmap[fd$subject_id]); fd$subject_id <- NULL
        fd$sex <- factor(fd$sex)
        yd <- data.frame(id = unname(idmap[L$base$subject_id]), time = pmax(L$base$T, 0.5), event = L$base$D)
        ids <- Reduce(intersect, list(td$id, fd$id, yd$id))
        list(td = td[td$id %in% ids, c("id", "time", mk)], fd = fd[fd$id %in% ids, c("id", "age", "sex")],
             yd = yd[yd$id %in% ids, ])
      }
      Dtr <- mkdf(Ltr); Dte <- mkdf(Lte)
      tvm <- setNames(lapply(mk, function(v) list(fixed = as.formula(paste(v, "~ time")), random = ~ time)), mk)
      df_fun <- if ("dynforest" %in% getNamespaceExports("DynForest")) getExportedValue("DynForest", "dynforest") else
        getExportedValue("DynForest", "DynForest")
      df_fit <- tryCatch(df_fun(timeData = Dtr$td, fixedData = Dtr$fd, idVar = "id", timeVar = "time",
                                timeVarModel = tvm, Y = list(type = "surv", Y = Dtr$yd),
                                ntree = N2_DF_NTREE, mtry = 2, nodesize = 5, minsplit = 10,
                                cause = 1, ncores = 1, seed = N2_SEED + k),
                         error = function(e) { note("DynForest fit fold ", k, ": ", conditionMessage(e)); NULL })
      df_risk <- function(D, ids, tt) {
        idn <- unname(idmap[ids]); idn <- idn[idn %in% D$td$id[D$td$time <= tt]]
        td <- D$td[D$td$id %in% idn & D$td$time <= tt, , drop = FALSE]
        fd <- D$fd[D$fd$id %in% idn, , drop = FALSE]
        pr <- stats::predict(df_fit, timeData = td, fixedData = fd, idVar = "id", timeVar = "time", t0 = tt)
        M <- as.matrix(pr$pred_indiv); tms <- pr$times
        if (is.null(M) || is.null(tms)) stop("unexpected DynForest prediction format")
        j <- max(1, findInterval(60, tms))
        rr <- setNames(as.numeric(M[, j]), if (!is.null(rownames(M))) rownames(M) else as.character(sort(unique(td$id))))
        unname(rr[as.character(unname(idmap[ids]))])
      }
      if (!is.null(df_fit)) for (sp in lm_specs) {
        dte <- spec_df(te, sp, "LOCF"); dtr <- spec_df(tr, sp, "LOCF")
        if (is.null(dte) || !nrow(dte)) next
        rte <- tryCatch(df_risk(Dte, as.character(dte$subject_id), sp$lms),
                        error = function(e) { note("DynForest predict ", sp$name, " fold ", k, ": ", conditionMessage(e)); NULL })
        rtr <- tryCatch(df_risk(Dtr, as.character(dtr$subject_id), sp$lms), error = function(e) NULL)
        if (is.null(rte) || is.null(rtr)) next
        fill <- mean(rtr, na.rm = TRUE); rte[is.na(rte)] <- fill; rtr[is.na(rtr)] <- fill
        P[[length(P) + 1]] <- pred_frame(sp, "dynforest", k, dte, rte, rtr)
      }
    } else note("DynForest not installed")
    nlog("J2 repeat ", r, " fold ", k, " done")
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  met <- eval_with_ref(P, "clinonly4")
  saveRDS(list(metrics = if (!is.null(met)) cbind(rep = paste0("J", r), met) else NULL,
               log = unlist(LOG), diag = dplyr::bind_rows(DIAG)), ck)
  for (l in unique(unlist(LOG))) nlog("  J2 note: ", l)
  nlog("J2 repeat ", r, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}

# ==============================================================================
# QUEUE: D repeat 1, J2 repeat 1, D repeats 2..5, J2 repeats 2..3
# ==============================================================================
nlog("Night 3 start")
run_job <- function(label, f, ...) tryCatch(f(...), error = function(e) nlog("JOB FAILED ", label, ": ", conditionMessage(e)))
why <- dl_ready(); if (!is.null(why)) nlog("D skipped: ", why)
if (is.null(why)) run_job("D1", job_dl, 1)
if (N3_RUN_J) run_job("J1", job_jm2, 1)
if (is.null(why)) for (r in seq_len(N3_REPEATS)[-1]) run_job(paste0("D", r), job_dl, r)
if (N3_RUN_J) for (r in seq_len(N3_J_REPEATS)[-1]) run_job(paste0("J", r), job_jm2, r)

# ==============================================================================
# SUMMARIES
# ==============================================================================
q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
summ <- function(Mx) {
  if (!"ref" %in% names(Mx)) Mx$ref <- "clinonly4"
  Mx$ref[is.na(Mx$ref)] <- "clinonly4"
  ids <- c("rep", "ref", "spec", "eval_lm")
  refm <- Mx %>% dplyr::filter(model == ref) %>%
    dplyr::select(dplyr::all_of(ids), cindex_ref = cindex, lr_tier_ref = lr_tier, brier_ref = brier) %>%
    dplyr::distinct(rep, ref, spec, eval_lm, .keep_all = TRUE)
  Mx <- Mx %>% dplyr::select(-dplyr::any_of(c("cindex_ref", "lr_tier_ref", "brier_ref", "d_cindex", "d_lr_tier", "d_brier"))) %>%
    dplyr::left_join(refm, by = ids) %>%
    dplyr::mutate(d_cindex = cindex - cindex_ref, d_lr_tier = lr_tier - lr_tier_ref, d_brier = brier - brier_ref)
  S <- Mx %>% tidyr::pivot_longer(c(cindex, lr_tier, brier, idi, d_cindex, d_lr_tier, d_brier), names_to = "metric") %>%
    dplyr::group_by(ref, spec, eval_lm, model, metric) %>%
    dplyr::summarise(repeats = sum(!is.na(value)), mean = mean(value, na.rm = TRUE),
                     lo = q(value, .025), hi = q(value, .975), .groups = "drop")
  list(long = Mx, summary = S)
}
fd <- list.files(N3_CK, "^D_cv_r\\d+\\.rds$", full.names = TRUE)
fj <- list.files(N3_CK, "^J2_r\\d+\\.rds$", full.names = TRUE)
D <- lapply(fd, readRDS); J <- lapply(fj, readRDS)
if (length(D)) {
  s <- summ(dplyr::bind_rows(lapply(D, `[[`, "metrics")))
  save_out(s$long, "D_deep_long.csv", "New: deep learning", "DeepSurv and TabPFN, pooled out of fold metrics per repeat")
  save_out(s$summary, "D_deep_summary.csv", "New: deep learning", "Mean and 2.5 to 97.5 percentile across CV repeats")
  save_out(dplyr::bind_rows(lapply(D, `[[`, "info")), "D_deep_info.csv", "New: deep learning", "Tuned settings and errors per fold")
}
if (length(J)) {
  s <- summ(dplyr::bind_rows(lapply(J, `[[`, "metrics")))
  save_out(s$summary, "J2_jm_summary.csv", "R3 joint model", "JMbayes2, two-stage joint model, DynForest vs single tree, same folds")
  dg <- dplyr::bind_rows(lapply(J, `[[`, "diag"))
  if (nrow(dg)) save_out(dg, "J2_jm_diagnostics.csv", "R3 joint model", "JMbayes2 predictions per fold: ID matching, spread, raw C index")
  writeLines(unique(unlist(lapply(J, `[[`, "log"))), file.path(OUT_DIR, "J2_jm_notes.txt"))
}
# Everything on the same folds in one table: night 2 benchmarks + deep learning + joint models
fk <- list.files(file.path(OUT_DIR, "night2_ck"), "^K_cv_r\\d+\\.rds$", full.names = TRUE)
A <- dplyr::bind_rows(
  dplyr::bind_rows(lapply(fk, function(f) readRDS(f)$metrics)),
  dplyr::bind_rows(lapply(D, `[[`, "metrics")) %>% dplyr::filter(!model %in% c("clinonly4", "sofa_cox")),
  dplyr::bind_rows(lapply(J, `[[`, "metrics")) %>% dplyr::filter(model != "clinonly4") %>%
    dplyr::mutate(rep = sub("^J", "", rep)))                  # same folds as K repeat r
if (nrow(A)) save_out(summ(A)$summary, "ALL_benchmarks_summary.csv", "R2, R3, R4, deep learning",
                      "All benchmarks on the same CV folds (joint models: first 3 repeats)")
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Night 3 finished.")
