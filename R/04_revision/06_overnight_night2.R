# MEFISTO subsample stability, tuned benchmarks (RSF, elastic net, Cox boosting) and Table 2 checks.
# Several later scripts source this file for its helpers.

suppressPackageStartupMessages({ library(survival); library(rpart); library(dplyr); library(tidyr) })

# ---- settings --------------------------------------------------------------
N2_CV_REPEATS   <- 5                    # first 5 of the 10 folds used in 02 / 05
N2_SPECS        <- c("LM_7", "LM_14", "LM_21", "S07_14_21")
N2_RSF_NTREE    <- 200
N2_RSF_NODESIZE <- c(5, 15)             # tuned on OOB error inside each training fold
N2_ENET_ALPHA   <- c(0.2, 0.5, 1)
N2_BOOST_MSTOP  <- 300
N2_JM_MARKERS   <- c("fio2_max", "ptof_min", "peak_airway_pressure_max")
N2_JM_ITER      <- 3000
N2_DF_NTREE     <- 50
N2_MEF_LMS      <- c(7, 14, 21)
N2_MEF_FRAC     <- c(1, 0.8, 0.6, 0.4)
N2_MEF_REPS     <- 3                    # subsamples per fraction below 100%
N2_RUN_1K2K     <- FALSE                # Supp Fig 4 sets already rebuilt
N2_SEED         <- 3030
N2_NICE         <- 10
if (exists("N2_OVERRIDES")) for (nm in names(N2_OVERRIDES)) assign(nm, N2_OVERRIDES[[nm]])

# ---- helpers from 01 and the 02 pipeline (not run) -------------------------
if (!exists("lm_locf_sets") || !exists("locf_trees_clinonly4"))
  stop("Run Reduced_Long_Update_v18.R and Reduced_Rpart_Alt_v14.R first.")
if (!exists("fit_core_models") || !exists("save_out")) {
  nf <- file.path(if (exists("OUT_DIR")) OUT_DIR else "revision_out", "00_notes_for_response.txt")
  keep <- if (file.exists(nf)) readLines(nf) else NULL
  RUN_A <- FALSE; RUN_B <- FALSE; RUN_CV <- FALSE; CV_SMOKE <- FALSE
  source("01_quick_reviewer_analyses.R")
  if (!is.null(keep)) writeLines(keep, nf)
}
RUN_VALIDATION <- FALSE; VAL_SMOKE <- FALSE; VAL_AGGREGATE_ONLY <- FALSE
if (exists("VAL_OVERRIDES")) rm(VAL_OVERRIDES)
source("02_validation_suite.R")
if (exists("spec_df_base")) spec_df <- spec_df_base     # undo any override from 05
try(tools::psnice(value = N2_NICE), silent = TRUE)

VAL_MODES <- "LOCF"
all_specs <- list(
  LM_7 = list(name = "LM_7", lms = 7, stack = FALSE, time_var = FALSE),
  LM_14 = list(name = "LM_14", lms = 14, stack = FALSE, time_var = FALSE),
  LM_21 = list(name = "LM_21", lms = 21, stack = FALSE, time_var = FALSE),
  S07_14_21 = list(name = "S07_14_21", lms = c(7, 14, 21), stack = TRUE, time_var = FALSE),
  S07_42 = list(name = "S07_42", lms = c(7, 14, 21, 28, 35, 42), stack = TRUE, time_var = FALSE))
SPECS <- unname(all_specs[N2_SPECS])
ALL_LMS <- sort(unique(unlist(lapply(SPECS, `[[`, "lms"))))
VAL_MODELS <- c("clinonly4", "parallel")

N2_CK  <- file.path(OUT_DIR, "night2_ck"); dir.create(N2_CK, recursive = TRUE, showWarnings = FALSE)
N2_LOG <- file.path(OUT_DIR, "night2_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = N2_LOG, append = TRUE); message(msg)
}
has <- function(p) requireNamespace(p, quietly = TRUE)
S_ALL <- VAL_SUBJ$subject_id

eval_with_ref <- function(PR, ref) {
  REF_MODEL <- ref
  f <- evaluate_preds; environment(f) <- environment()
  out <- f(PR, FALSE)
  if (!is.null(out) && nrow(out)) out$ref <- ref
  out
}
tertile_tier <- function(risk_train, risk_new) {
  br <- unique(quantile(risk_train, c(1/3, 2/3), na.rm = TRUE, names = FALSE))
  as.character(cut(risk_new, c(-Inf, br, Inf), labels = FALSE))
}
pred_frame <- function(sp, model, fold, dte, risk_te, risk_tr) {
  tier <- tertile_tier(risk_tr, risk_te)
  data.frame(mode = "LOCF", spec = sp$name, stack = sp$stack, model = model, fold = fold,
             key = seq_len(nrow(dte)), subject_id = as.character(dte$subject_id), row_lm = dte$row_lm,
             time = dte$intub_to_event, status = dte$outcome_60daydeath, h = dte$h,
             leaf = as.integer(tier), risk = risk_te, tier = tier, stringsAsFactors = FALSE)
}

# ==============================================================================
# M. MEFISTO BREAKPOINT
# ==============================================================================
jacc <- function(a, b) if (!length(union(a, b))) NA_real_ else length(intersect(a, b)) / length(union(a, b))

job_mefisto <- function() {
  ck <- file.path(N2_CK, "M_mefisto.rds")
  if (file.exists(ck)) return(invisible(NULL))
  if (!exists("run_mefisto_select")) { nlog("M skipped: run_mefisto_select not found (run v18 first)"); return(invisible(NULL)) }
  ct <- function(m) as.numeric(sub(".*_", "", colnames(m)))
  subj_of <- function(m) sub("_.*", "", colnames(m))
  out <- list(); ref <- list()
  for (tt in N2_MEF_LMS) for (fr in N2_MEF_FRAC) {
    reps <- if (fr == 1) 1 else N2_MEF_REPS
    for (r in seq_len(reps)) {
      set.seed(N2_SEED + 1000 * tt + 100 * fr + r)
      pool <- unique(subj_of(transcriptome_matrix)[ct(transcriptome_matrix) <= tt])
      keep <- if (fr == 1) pool else sample(pool, max(3, round(fr * length(pool))))
      s <- intersect(colnames(microbiome_matrix_clr)[ct(microbiome_matrix_clr) <= tt & subj_of(microbiome_matrix_clr) %in% keep],
                     colnames(transcriptome_matrix)[ct(transcriptome_matrix) <= tt & subj_of(transcriptome_matrix) %in% keep])
      t0 <- Sys.time()
      res <- tryCatch(run_mefisto_select(microbiome_matrix_clr, transcriptome_matrix, s,
                                         domain_taxa_all, domain_genes_all, paste0("LM_", tt)),
                      error = function(e) NULL)
      secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      if (fr == 1 && !is.null(res)) ref[[as.character(tt)]] <- res
      rf <- ref[[as.character(tt)]]
      out[[length(out) + 1]] <- data.frame(
        landmark = tt, fraction = fr, rep = r, n_patients = length(keep), n_samples = length(s),
        converged = !is.null(res), seconds = round(secs, 1),
        jaccard_taxa = if (!is.null(res) && !is.null(rf)) jacc(res$taxa, rf$taxa) else NA_real_,
        jaccard_genes = if (!is.null(res) && !is.null(rf)) jacc(res$genes, rf$genes) else NA_real_)
      nlog("M LM", tt, " frac ", fr, " rep ", r, ": ", if (is.null(res)) "FAILED" else "ok", " (", round(secs), " s)")
    }
  }
  saveRDS(dplyr::bind_rows(out), ck)
}

# ==============================================================================
# K. TUNED BENCHMARKS
# ==============================================================================
breslow_risk <- function(time, status, lp_tr, lp_new, h) {
  ev <- sort(unique(time[status == 1]))
  if (!length(ev)) return(rep(0, length(lp_new)))
  w <- exp(lp_tr - max(lp_tr))
  dH <- vapply(ev, function(s) sum(status[time == s]) / sum(w[time >= s]), numeric(1))
  H0 <- cumsum(dH) * exp(-max(lp_tr))
  H0h <- c(0, H0)[findInterval(h, ev) + 1]
  1 - exp(-H0h * exp(lp_new))
}

prep_X <- function(dtr, dte, vars) {
  vars <- intersect(vars, names(dtr))
  A <- dtr[, vars, drop = FALSE]; B <- dte[, intersect(vars, names(dte)), drop = FALSE]
  for (v in setdiff(vars, names(B))) B[[v]] <- NA
  B <- B[, vars, drop = FALSE]
  for (v in vars) {
    if (is.factor(A[[v]]) || is.character(A[[v]])) {
      a <- as.character(A[[v]]); b <- as.character(B[[v]])
      mode_v <- names(sort(table(a), decreasing = TRUE))[1]
      a[is.na(a)] <- mode_v; b[is.na(b) | !b %in% unique(a)] <- mode_v
      A[[v]] <- factor(a); B[[v]] <- factor(b, levels = levels(A[[v]]))
    } else {
      a <- suppressWarnings(as.numeric(A[[v]])); b <- suppressWarnings(as.numeric(B[[v]]))
      med <- median(a, na.rm = TRUE); if (!is.finite(med)) med <- 0
      a[is.na(a)] <- med; b[is.na(b)] <- med
      A[[v]] <- a; B[[v]] <- b
    }
  }
  keep <- vapply(A, function(x) if (is.factor(x)) nlevels(droplevels(x)) > 1 else isTRUE(sd(x) > 0), logical(1))
  A <- A[, keep, drop = FALSE]; B <- B[, keep, drop = FALSE]
  if (!ncol(A)) return(NULL)
  XA <- model.matrix(~ ., A)[, -1, drop = FALSE]
  XB <- model.matrix(~ ., B)[, -1, drop = FALSE]
  XB <- XB[, colnames(XA), drop = FALSE]
  list(tr = XA, te = XB)
}

subject_foldid <- function(subj, k = 5, seed = 1) {
  set.seed(seed); us <- unique(subj)
  f <- setNames(sample(rep_len(seq_len(k), length(us))), us)
  unname(f[subj])
}

fit_enet <- function(dtr, dte, vars, seed) {
  X <- prep_X(dtr, dte, vars); if (is.null(X)) return(NULL)
  y <- Surv(pmax(dtr$intub_to_event, 1e-3), dtr$outcome_60daydeath)
  fid <- subject_foldid(as.character(dtr$subject_id), 5, seed)
  best <- NULL
  for (a in N2_ENET_ALPHA) {
    cvf <- tryCatch(glmnet::cv.glmnet(X$tr, y, family = "cox", alpha = a, foldid = fid), error = function(e) NULL)
    if (!is.null(cvf) && (is.null(best) || min(cvf$cvm) < min(best$cvm))) { best <- cvf; best$alpha <- a }
  }
  if (is.null(best)) return(NULL)
  lp_tr <- as.numeric(stats::predict(best, X$tr, s = "lambda.min", type = "link"))
  lp_te <- as.numeric(stats::predict(best, X$te, s = "lambda.min", type = "link"))
  list(tr = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, lp_tr, lp_tr, dtr$h),
       te = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, lp_tr, lp_te, dte$h),
       info = paste0("alpha=", best$alpha, ";nonzero=", sum(coef(best, s = "lambda.min") != 0)))
}

fit_boost <- function(dtr, dte, vars, seed) {
  X <- prep_X(dtr, dte, vars); if (is.null(X)) return(NULL)
  y <- Surv(pmax(dtr$intub_to_event, 1e-3), dtr$outcome_60daydeath)
  fit <- tryCatch(mboost::glmboost(x = X$tr, y = y, family = mboost::CoxPH(),
                                   control = mboost::boost_control(mstop = N2_BOOST_MSTOP, nu = 0.1)),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  fid <- subject_foldid(as.character(dtr$subject_id), 5, seed)
  folds <- sapply(1:5, function(k) as.integer(fid != k))
  cvr <- tryCatch(mboost::cvrisk(fit, folds = folds, papply = lapply), error = function(e) NULL)
  ms <- if (is.null(cvr)) N2_BOOST_MSTOP else max(1, mboost::mstop(cvr))
  fit <- fit[ms]
  lp_tr <- as.numeric(stats::predict(fit, newdata = X$tr)); lp_te <- as.numeric(stats::predict(fit, newdata = X$te))
  list(tr = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, lp_tr, lp_tr, dtr$h),
       te = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, lp_tr, lp_te, dte$h),
       info = paste0("mstop=", ms))
}

fit_rsf <- function(dtr, dte, vars, seed) {
  vars <- intersect(vars, names(dtr))
  clean <- function(d) {
    d <- d[, c("intub_to_event", "outcome_60daydeath", vars), drop = FALSE]
    for (v in vars) if (is.character(d[[v]])) d[[v]] <- factor(d[[v]])
    d
  }
  A <- clean(dtr)
  keep <- vapply(vars, function(v) sum(!is.na(A[[v]])) >= 5 &&
                   (if (is.factor(A[[v]])) nlevels(droplevels(A[[v]])) > 1 else isTRUE(sd(A[[v]], na.rm = TRUE) > 0)), logical(1))
  vars <- vars[keep]; if (!length(vars)) return(NULL)
  A <- A[, c("intub_to_event", "outcome_60daydeath", vars), drop = FALSE]
  B <- dte; for (v in setdiff(vars, names(B))) B[[v]] <- NA
  B <- B[, vars, drop = FALSE]
  for (v in vars) if (is.factor(A[[v]])) B[[v]] <- factor(as.character(B[[v]]), levels = levels(A[[v]]))
  best <- NULL
  for (ns in N2_RSF_NODESIZE) {
    f <- tryCatch(randomForestSRC::rfsrc(Surv(intub_to_event, outcome_60daydeath) ~ ., data = A,
                                         ntree = N2_RSF_NTREE, nodesize = ns, nsplit = 10,
                                         na.action = "na.impute", importance = "none", seed = -abs(seed)),
                  error = function(e) NULL)
    if (is.null(f)) next
    err <- tail(stats::na.omit(f$err.rate), 1)
    if (is.null(best) || isTRUE(err < best$err)) best <- list(fit = f, err = err, ns = ns)
  }
  if (is.null(best)) return(NULL)
  risk_at <- function(pr, h) {
    tt <- pr$time.interest; S <- pr$survival
    j <- findInterval(h, tt)
    vapply(seq_len(nrow(S)), function(i) if (j[i] == 0) 0 else 1 - S[i, j[i]], numeric(1))
  }
  p_te <- tryCatch(stats::predict(best$fit, newdata = B, na.action = "na.impute"), error = function(e) NULL)
  if (is.null(p_te)) return(NULL)
  list(tr = risk_at(best$fit, dtr$h), te = risk_at(p_te, dte$h),
       info = paste0("nodesize=", best$ns, ";p=", length(vars), ";oob_err=", round(best$err, 3)))
}

# Survival forest fallback when randomForestSRC is unavailable: ranger with
# median / mode imputation inside the training fold, min.node.size tuned on OOB error
fit_rsf_ranger <- function(dtr, dte, vars, seed) {
  X <- prep_X(dtr, dte, vars); if (is.null(X)) return(NULL)
  nm <- make.names(colnames(X$tr), unique = TRUE)
  A <- data.frame(time = pmax(dtr$intub_to_event, 1e-3), status = dtr$outcome_60daydeath, X$tr); names(A)[-(1:2)] <- nm
  B <- data.frame(X$te); names(B) <- nm
  best <- NULL
  for (ns in N2_RSF_NODESIZE) {
    f <- tryCatch(ranger::ranger(survival::Surv(time, status) ~ ., data = A, num.trees = N2_RSF_NTREE,
                                 min.node.size = ns, seed = seed, num.threads = 1),
                  error = function(e) NULL)
    if (is.null(f)) next
    if (is.null(best) || isTRUE(f$prediction.error < best$err)) best <- list(fit = f, err = f$prediction.error, ns = ns)
  }
  if (is.null(best)) return(NULL)
  risk_at <- function(S, tt, h) {
    j <- findInterval(h, tt)
    vapply(seq_len(nrow(S)), function(i) if (j[i] == 0) 0 else 1 - S[i, j[i]], numeric(1))
  }
  tt <- best$fit$unique.death.times
  p_te <- stats::predict(best$fit, data = B, num.threads = 1)
  list(tr = risk_at(best$fit$survival, tt, dtr$h), te = risk_at(p_te$survival, tt, dte$h),
       info = paste0("ranger;min.node.size=", best$ns, ";p=", ncol(X$tr), ";oob_err=", round(best$err, 3)))
}

# ------------------------------------------------------------------------------
# S. SOFA / APACHE II benchmarks (R2 Table 2 vs Supp Table 1; R4)
# ------------------------------------------------------------------------------
add_scores <- function(d) {
  if (!exists("calculate_sofa") || !exists("calculate_apache2")) stop("calculate_sofa / calculate_apache2 not found (run v18)")
  as.data.frame(calculate_apache2(calculate_sofa(d)))
}
tier_of <- function(score_tr, score_new) {
  br <- unique(quantile(score_tr, c(1/3, 2/3), na.rm = TRUE, names = FALSE))
  as.integer(cut(score_new, c(-Inf, br, Inf), labels = FALSE))
}
km_by_group <- function(time, status, g_tr, g_new, h) {
  r <- rep(NA_real_, length(g_new))
  for (l in unique(g_new)) {
    ix <- g_tr == l; j <- which(g_new == l)
    if (!any(ix, na.rm = TRUE)) next
    sf <- survfit(Surv(time[ix], status[ix]) ~ 1)
    r[j] <- 1 - c(1, sf$surv)[findInterval(h[j], sf$time) + 1]
  }
  r
}
# Severity score as a predictor: tertile tiers with KM risk, or Cox on the score
severity_preds <- function(dtr, dte, score) {
  s_tr <- dtr[[score]]; s_te <- dte[[score]]
  g_tr <- tier_of(s_tr, s_tr); g_te <- tier_of(s_tr, s_te)
  tier <- list(tr = km_by_group(dtr$intub_to_event, dtr$outcome_60daydeath, g_tr, g_tr, dtr$h),
               te = km_by_group(dtr$intub_to_event, dtr$outcome_60daydeath, g_tr, g_te, dte$h))
  cf <- coxph(Surv(pmax(dtr$intub_to_event, 1e-3), dtr$outcome_60daydeath) ~ s_tr)
  b <- unname(coef(cf)); if (!is.finite(b)) b <- 0
  cox <- list(tr = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, b * s_tr, b * s_tr, dtr$h),
              te = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, b * s_tr, b * s_te, dte$h))
  list(tier = tier, cox = cox)
}

# Bagged ctree, clinical only (mechanism as in 05 / Covid_Ctree_Bag_v7.R)
bag_usable <- function(d, cols) {
  cols <- intersect(cols, names(d))
  cols[vapply(d[, cols, drop = FALSE], function(x) {
    if (is.factor(x)) return(nlevels(droplevels(x[!is.na(x)])) > 1)
    if (is.numeric(x)) return(sum(!is.na(x)) > 10 && isTRUE(sd(x, na.rm = TRUE) > 0))
    FALSE }, logical(1))]
}
bag_ctree_one <- function(d, vars) {
  mb <- max(6, round(0.10 * sum(d$outcome_60daydeath)))
  ctrl <- party::ctree_control(testtype = "Bonferroni", teststat = "quad", mincriterion = 0.95,
                               minsplit = max(15, 2 * mb), minbucket = mb, maxdepth = 3)
  f <- tryCatch(suppressWarnings(party::ctree(
    as.formula(paste("Surv(intub_to_event, outcome_60daydeath) ~", paste(vars, collapse = " + "))),
    data = d[, c("intub_to_event", "outcome_60daydeath", vars), drop = FALSE], controls = ctrl)),
    error = function(e) NULL)
  if (is.null(f) || length(unique(party::where(f))) < 2) return(NULL)
  f
}
bag_clin_preds <- function(dtr, dte, vars, B = 50, seed = 1) {
  vars <- bag_usable(dtr, vars)
  base <- function(nd) km_by_group(dtr$intub_to_event, dtr$outcome_60daydeath, rep(1, nrow(dtr)), rep(1, nrow(nd)), nd$h)
  if (!length(vars)) return(list(tr = base(dtr), te = base(dte)))
  al <- function(nd) {
    for (v in vars) {
      if (!v %in% names(nd)) nd[[v]] <- NA
      if (is.factor(dtr[[v]])) nd[[v]] <- factor(as.character(nd[[v]]), levels = levels(dtr[[v]]))
      else nd[[v]] <- suppressWarnings(as.numeric(nd[[v]]))
    }
    nd
  }
  nds <- list(tr = al(dtr), te = al(dte))
  rows <- split(seq_len(nrow(dtr)), as.character(dtr$subject_id)); us <- names(rows)
  acc <- lapply(nds, function(nd) numeric(nrow(nd))); cnt <- 0
  set.seed(seed)
  for (b in seq_len(B)) {
    db <- dtr[unlist(rows[sample(us, length(us), replace = TRUE)], use.names = FALSE), , drop = FALSE]
    if (sum(db$outcome_60daydeath) < 3) next
    f <- bag_ctree_one(db, vars); if (is.null(f)) next
    lb <- party::where(f); ok <- TRUE; add <- list()
    for (k in names(nds)) {
      ln <- tryCatch(party::where(f, newdata = nds[[k]][, vars, drop = FALSE]), error = function(e) NULL)
      if (is.null(ln)) { ok <- FALSE; break }
      rk <- km_by_group(db$intub_to_event, db$outcome_60daydeath, lb, ln, nds[[k]]$h)
      rk[is.na(rk)] <- base(nds[[k]])[is.na(rk)]
      add[[k]] <- rk
    }
    if (!ok) next
    for (k in names(nds)) acc[[k]] <- acc[[k]] + add[[k]]
    cnt <- cnt + 1
  }
  if (cnt == 0) return(list(tr = base(dtr), te = base(dte)))
  lapply(acc, function(a) a / cnt)
}

# In sample Table 2, corrected: published v14 trees and SOFA / APACHE II on the
# same patients as Supp Table 1, scores converted to 60 day KM risk by tertile
job_table2 <- function() {
  ck <- file.path(N2_CK, "S_table2.rds")
  if (file.exists(ck)) return(invisible(NULL))
  lv <- function(f, d) if (length(f$where) == nrow(d)) f$where else leaf_of(f, d)
  boot_idi <- function(ev, p_ref, p_new, B = 1000, seed = 42) {
    set.seed(seed); e1 <- which(ev == 1); e0 <- which(ev == 0)
    v <- replicate(B, { ix <- c(sample(e1, replace = TRUE), sample(e0, replace = TRUE)); calc_idi(p_ref[ix], p_new[ix], ev[ix]) })
    unname(quantile(v, c(.025, .975), na.rm = TRUE))
  }
  cidx <- function(t, s, r) tryCatch(survival::concordance(Surv(t, s) ~ r, reverse = TRUE)$concordance, error = function(e) NA_real_)
  out <- list()
  for (mode in c("SLOPE", "LOCF")) for (nm in names(lm_locf_sets)) {
    d <- add_scores(get_model_df(nm, mode, keep_id = TRUE))
    time <- d$intub_to_event; st <- d$outcome_60daydeath; h <- rep(HORIZON, nrow(d))
    trees <- if (mode == "LOCF")
      list(clinonly4 = locf_trees_clinonly4[[nm]], parallel = locf_trees_clin_omics4[[nm]], staged = resolve_staged(locf_trees_clin_omics[[nm]]))
    else list(clinonly4 = slope_trees_clinonly4[[nm]], parallel = slope_trees_clin_omics4[[nm]], staged = resolve_staged(slope_trees_clin_omics[[nm]]))
    risk <- list(); grp <- list(); raw <- list()
    for (sc in c("total_sofa", "total_apache2")) {
      g <- tier_of(d[[sc]], d[[sc]]); lab <- if (sc == "total_sofa") "SOFA" else "APACHE_II"
      grp[[lab]] <- g; risk[[lab]] <- km_by_group(time, st, g, g, h); raw[[lab]] <- d[[sc]]
    }
    for (m in names(trees)) {
      f <- trees[[m]]; if (is.null(f) || is.null(f$frame)) next
      l <- lv(f, d); grp[[m]] <- l; risk[[m]] <- risk_from_leaf(l, node_risk_table(f, time, st, l)); raw[[m]] <- risk[[m]]
    }
    for (m in names(risk)) {
      row <- data.frame(mode = mode, landmark = nm, n = nrow(d), events = sum(st), model = m,
                        lr_chisq_per_df = unname(logrank_per_df(time, st, grp[[m]])[["chisq_per_df"]]),
                        cindex = cidx(time, st, raw[[m]]), stringsAsFactors = FALSE)
      for (ref in c("SOFA", "APACHE_II")) {
        if (m %in% c("SOFA", "APACHE_II")) { row[[paste0("idi_vs_", ref)]] <- NA; row[[paste0("idi_vs_", ref, "_lo")]] <- NA; row[[paste0("idi_vs_", ref, "_hi")]] <- NA; next }
        row[[paste0("idi_vs_", ref)]] <- calc_idi(risk[[ref]], risk[[m]], st)
        ci <- boot_idi(st, risk[[ref]], risk[[m]])
        row[[paste0("idi_vs_", ref, "_lo")]] <- ci[1]; row[[paste0("idi_vs_", ref, "_hi")]] <- ci[2]
      }
      out[[length(out) + 1]] <- row
    }
  }
  saveRDS(dplyr::bind_rows(out), ck)
  nlog("S corrected Table 2 done")
}

job_bench <- function(r) {
  ck <- file.path(N2_CK, sprintf("K_cv_r%02d.rds", r))
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  fid <- make_folds(VAL_SUBJ$strat, VAL_CV_K, VAL_SEED + r)       # identical to 02 / 05
  P <- list(); INFO <- list()
  for (k in seq_len(VAL_CV_K)) {
    test <- S_ALL[fid == k]; train <- setdiff(S_ALL, test)
    tr <- build_lm_union(train, ALL_LMS, "bsv_apriori", NULL, slopes = FALSE)
    te <- build_lm_union(test,  ALL_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
    fp <- fit_predict(tr, list(test = te), fold = k)
    P[[length(P) + 1]] <- fp$preds$test
    for (sp in SPECS) {
      dtr <- spec_df(tr, sp, "LOCF"); dte <- spec_df(te, sp, "LOCF")
      if (is.null(dtr) || is.null(dte) || !nrow(dte) || sum(dtr$outcome_60daydeath) < 8) next
      tr0 <- dtr[, setdiff(names(dtr), c("subject_id", "post_intub_daynum")), drop = FALSE]
      fl <- tr$feats[paste0("LM_", sp$lms)]
      pools <- get_pools(tr0, sp$name, "LOCF", feats = fl[[1]])
      omic <- intersect(pools$omic, own_omic_cols(fl, tr$colmap, "LOCF"))
      # severity scores and bagged clinical model on the same folds
      sc_ok <- tryCatch({
        str <- add_scores(dtr); ste <- add_scores(dte)
        for (sc in c("total_sofa", "total_apache2")) {
          sp_ <- severity_preds(str, ste, sc); lab <- if (sc == "total_sofa") "sofa" else "apache"
          P[[length(P) + 1]] <- pred_frame(sp, paste0(lab, "_tier"), k, dte, sp_$tier$te, sp_$tier$tr)
          P[[length(P) + 1]] <- pred_frame(sp, paste0(lab, "_cox"),  k, dte, sp_$cox$te,  sp_$cox$tr)
        }
        TRUE }, error = function(e) { nlog("  severity ", sp$name, " fold ", k, ": ", conditionMessage(e)); FALSE })
      if (has("party")) {
        bc <- tryCatch(bag_clin_preds(dtr, dte, pools$clin, 50, N2_SEED + 7 * r + k),
                       error = function(e) { nlog("  bag_clin ", sp$name, " fold ", k, ": ", conditionMessage(e)); NULL })
        if (!is.null(bc)) P[[length(P) + 1]] <- pred_frame(sp, "bag_clin", k, dte, bc$te, bc$tr)
      }
      for (mdl in c("enet", "boost", "rsf")) {
        need <- c(enet = "glmnet", boost = "mboost", rsf = "randomForestSRC")[[mdl]]
        use_ranger <- mdl == "rsf" && !has(need) && has("ranger")
        if (!has(need) && !use_ranger) next
        for (set in c("clin", "int")) {
          vars <- if (set == "clin") pools$clin else c(pools$clin, omic)
          fn <- switch(mdl, enet = fit_enet, boost = fit_boost, rsf = if (use_ranger) fit_rsf_ranger else fit_rsf)
          t1 <- Sys.time()
          res <- tryCatch(fn(dtr, dte, vars, N2_SEED + 100 * r + k),
                          error = function(e) { nlog("  ", mdl, "_", set, " ", sp$name, " fold ", k, ": ", conditionMessage(e)); NULL })
          if (is.null(res)) next
          P[[length(P) + 1]] <- pred_frame(sp, paste0(mdl, "_", set), k, dte, res$te, res$tr)
          INFO[[length(INFO) + 1]] <- data.frame(rep = r, fold = k, spec = sp$name, model = paste0(mdl, "_", set),
                                                 info = res$info, seconds = round(as.numeric(difftime(Sys.time(), t1, units = "secs"))))
        }
      }
    }
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  met <- dplyr::bind_rows(eval_with_ref(P, "clinonly4"),
                          if ("sofa_cox" %in% P$model) eval_with_ref(P, "sofa_cox"))
  saveRDS(list(metrics = cbind(rep = as.character(r), met), info = dplyr::bind_rows(INFO)), ck)
  nlog("K benchmark repeat ", r, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}

# ==============================================================================
# J. JOINT MODEL AND DYNFOREST (first CV repeat)
# ==============================================================================
long_markers <- function(subjects) {
  m <- intersect(N2_JM_MARKERS, unique(as.character(data_reduced$input_type)))
  d <- data_reduced %>%
    dplyr::filter(input_type %in% m, subject_id %in% subjects) %>%
    dplyr::mutate(subject_id = as.character(subject_id), value = recode_clin_value(value)) %>%
    dplyr::group_by(subject_id, post_intub_daynum, input_type) %>%
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = input_type, values_from = value) %>%
    dplyr::rename(time = post_intub_daynum) %>% as.data.frame()
  for (v in m) d[[v]][!is.finite(d[[v]])] <- NA
  base <- baseclin2 %>% dplyr::mutate(subject_id = as.character(subject_id),
                                      T = pmax(pmin(intub_to_event, 60), 0.5), D = as.integer(outcome_60daydeath == 1 & intub_to_event <= 60)) %>%
    dplyr::select(subject_id, T, D, age, sex)
  d <- dplyr::inner_join(d, base[, c("subject_id", "T")], by = "subject_id")
  d <- d[d$time <= d$T & d$time <= 60, , drop = FALSE]; d$T <- NULL
  list(long = d, base = base[base$subject_id %in% subjects, ], markers = m)
}

jm_predict_lm <- function(fit, lm_dat, ids, tt, markers) {
  nd <- lm_dat$long[lm_dat$long$subject_id %in% ids & lm_dat$long$time <= tt, , drop = FALSE]
  nd <- dplyr::left_join(nd, lm_dat$base[, c("subject_id", "age")], by = "subject_id")
  nd$T <- tt; nd$D <- 0
  p <- stats::predict(fit, newdata = nd, process = "event", times = 60, return_newdata = TRUE)
  if (is.data.frame(p) && "pred_CIF" %in% names(p)) {
    p <- p[order(p$subject_id, p$time), ]
    p <- p[!duplicated(p$subject_id, fromLast = TRUE), ]
    setNames(p$pred_CIF, p$subject_id)
  } else NULL
}

job_jm_df <- function() {
  ck <- file.path(N2_CK, "J_jm_df_r01.rds")
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  r <- 1
  fid <- make_folds(VAL_SUBJ$strat, VAL_CV_K, VAL_SEED + r)
  lm_specs <- lapply(c(7, 14, 21), function(tt) list(name = paste0("LM_", tt), lms = tt, stack = FALSE, time_var = FALSE))
  P <- list(); LOG <- list()
  for (k in seq_len(VAL_CV_K)) {
    test <- S_ALL[fid == k]; train <- setdiff(S_ALL, test)
    tr <- build_lm_union(train, c(7, 14, 21), "bsv_apriori", NULL, slopes = FALSE)
    te <- build_lm_union(test,  c(7, 14, 21), "bsv_apriori", tr$feats, slopes = FALSE)
    SPECS_keep <- SPECS; SPECS <<- lm_specs
    fp <- fit_predict(tr, list(test = te), fold = k)
    SPECS <<- SPECS_keep
    P[[length(P) + 1]] <- fp$preds$test[fp$preds$test$model == "clinonly4", ]
    Ltr <- long_markers(train); Lte <- long_markers(test)
    mk <- Ltr$markers

    # Joint model
    if (has("JMbayes2") && has("nlme")) {
      # JMbayes2 needs the same patients in every submodel
      ok_ids <- Reduce(intersect, lapply(mk, function(v) unique(Ltr$long$subject_id[!is.na(Ltr$long[[v]])])))
      jm_fit <- tryCatch({
        # JMbayes2 requires every mixed model to be fitted to the same data frame
        dd_all <- Ltr$long[Ltr$long$subject_id %in% ok_ids, c("subject_id", "time", mk)]
        lmes <- lapply(mk, function(v)
          nlme::lme(as.formula(paste(v, "~ time")), random = ~ time | subject_id, data = dd_all,
                    na.action = na.exclude, control = nlme::lmeControl(opt = "optim")))
        cx <- coxph(Surv(T, D) ~ age, data = Ltr$base[Ltr$base$subject_id %in% ok_ids, ], x = TRUE)
        JMbayes2::jm(cx, lmes, time_var = "time", id_var = "subject_id",
                     n_iter = N2_JM_ITER, n_burnin = floor(N2_JM_ITER / 3), n_chains = 1, cores = 1)
      }, error = function(e) { LOG[[length(LOG) + 1]] <<- paste("JM fit fold", k, ":", conditionMessage(e)); NULL })
      if (!is.null(jm_fit)) for (sp in lm_specs) {
        dte <- spec_df(te, sp, "LOCF"); dtr <- spec_df(tr, sp, "LOCF")
        if (is.null(dte) || !nrow(dte)) next
        tt <- sp$lms
        pr_te <- tryCatch(jm_predict_lm(jm_fit, Lte, as.character(dte$subject_id), tt, mk),
                          error = function(e) { LOG[[length(LOG) + 1]] <<- paste("JM predict", sp$name, ":", conditionMessage(e)); NULL })
        pr_tr <- tryCatch(jm_predict_lm(jm_fit, Ltr, as.character(dtr$subject_id), tt, mk), error = function(e) NULL)
        if (is.null(pr_te) || is.null(pr_tr)) next
        rte <- unname(pr_te[as.character(dte$subject_id)]); rtr <- unname(pr_tr[as.character(dtr$subject_id)])
        P[[length(P) + 1]] <- pred_frame(sp, "joint_model", k, dte, rte, rtr)
      }
    } else LOG[[length(LOG) + 1]] <- "JMbayes2 or nlme not installed"

    # DynForest
    if (has("DynForest")) {
      idmap <- setNames(seq_along(S_ALL), S_ALL)
      mkdf <- function(L) {
        td <- L$long; td$id <- unname(idmap[td$subject_id]); td$subject_id <- NULL
        fd <- L$base[, c("subject_id", "age", "sex")]; fd$id <- unname(idmap[fd$subject_id]); fd$subject_id <- NULL
        fd$sex <- factor(fd$sex)
        yd <- data.frame(id = unname(idmap[L$base$subject_id]), time = pmax(L$base$T, 0.5), event = L$base$D)
        list(td = td[, c("id", "time", mk)], fd = fd[, c("id", "age", "sex")], yd = yd)
      }
      Dtr <- mkdf(Ltr); Dte <- mkdf(Lte)
      tvm <- setNames(lapply(mk, function(v) list(fixed = as.formula(paste(v, "~ time")), random = ~ time)), mk)
      df_fun <- if ("dynforest" %in% getNamespaceExports("DynForest")) getExportedValue("DynForest", "dynforest") else
        getExportedValue("DynForest", "DynForest")
      df_fit <- tryCatch(df_fun(timeData = Dtr$td, fixedData = Dtr$fd, idVar = "id", timeVar = "time",
                                              timeVarModel = tvm, Y = list(type = "surv", Y = Dtr$yd),
                                              ntree = N2_DF_NTREE, mtry = 2, nodesize = 5, minsplit = 10,
                                              cause = 1, ncores = 1, seed = N2_SEED + k),
                         error = function(e) { LOG[[length(LOG) + 1]] <<- paste("DynForest fit fold", k, ":", conditionMessage(e)); NULL })
      df_risk <- function(D, ids, tt) {
        idn <- unname(idmap[ids])
        td <- D$td[D$td$id %in% idn & D$td$time <= tt, , drop = FALSE]
        fd <- D$fd[D$fd$id %in% idn, , drop = FALSE]
        pr <- stats::predict(df_fit, timeData = td, fixedData = fd, idVar = "id", timeVar = "time", t0 = tt)
        M <- pr$pred_indiv; tms <- pr$times
        if (is.null(M) || is.null(tms)) stop("unexpected DynForest prediction format")
        j <- max(1, findInterval(60, tms))
        rr <- setNames(as.numeric(as.matrix(M)[, j]), rownames(as.matrix(M)))
        unname(rr[as.character(idn)])
      }
      if (!is.null(df_fit)) for (sp in lm_specs) {
        dte <- spec_df(te, sp, "LOCF"); dtr <- spec_df(tr, sp, "LOCF")
        if (is.null(dte) || !nrow(dte)) next
        rte <- tryCatch(df_risk(Dte, as.character(dte$subject_id), sp$lms),
                        error = function(e) { LOG[[length(LOG) + 1]] <<- paste("DynForest predict", sp$name, ":", conditionMessage(e)); NULL })
        rtr <- tryCatch(df_risk(Dtr, as.character(dtr$subject_id), sp$lms), error = function(e) NULL)
        if (is.null(rte) || is.null(rtr)) next
        P[[length(P) + 1]] <- pred_frame(sp, "dynforest", k, dte, rte, rtr)
      }
    } else LOG[[length(LOG) + 1]] <- "DynForest not installed"
    nlog("J fold ", k, " done")
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  met <- eval_with_ref(P, "clinonly4")
  saveRDS(list(metrics = if (!is.null(met)) cbind(rep = "J1", met) else NULL, log = unlist(LOG)), ck)
  for (l in unique(unlist(LOG))) nlog("  J note: ", l)
  nlog("J joint model / DynForest done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}

if (!isTRUE(get0("N2_DEFINE_ONLY", ifnotfound = FALSE))) {   # 07 sources this file for its helpers only
# ==============================================================================
# QUEUE: MEFISTO, benchmark r1, JM/DynForest, benchmark r2..r5
# ==============================================================================
nlog("Night 2 start")
run_job <- function(label, f, ...) tryCatch(f(...), error = function(e) nlog("JOB FAILED ", label, ": ", conditionMessage(e)))
run_job("S", job_table2)
run_job("M", job_mefisto)
run_job("K1", job_bench, 1)
run_job("J", job_jm_df)
for (r in seq_len(N2_CV_REPEATS)[-1]) run_job(paste0("K", r), job_bench, r)

# ==============================================================================
# SUMMARIES
# ==============================================================================
q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
fm <- file.path(N2_CK, "M_mefisto.rds")
if (file.exists(fm)) {
  M <- readRDS(fm)
  save_out(M, "M_mefisto_breakpoint_runs.csv", "R1 (3b)", "Every MEFISTO subsample run")
  save_out(M %>% dplyr::group_by(landmark, fraction) %>%
             dplyr::summarise(runs = dplyr::n(), n_patients = round(mean(n_patients)),
                              converged = sum(converged), median_seconds = median(seconds),
                              jaccard_taxa = mean(jaccard_taxa, na.rm = TRUE),
                              jaccard_genes = mean(jaccard_genes, na.rm = TRUE), .groups = "drop"),
           "M_mefisto_breakpoint_summary.csv", "R1 (3b)",
           "MEFISTO convergence and overlap with the full data selection by subsample fraction")
}
fk <- list.files(N2_CK, "^K_cv_r\\d+\\.rds$", full.names = TRUE)
fj <- file.path(N2_CK, "J_jm_df_r01.rds")
R <- c(lapply(fk, readRDS), if (file.exists(fj)) list(readRDS(fj)))
Mx <- dplyr::bind_rows(lapply(R, `[[`, "metrics"))
if (nrow(Mx)) {
  if (!"ref" %in% names(Mx)) Mx$ref <- "clinonly4"
  Mx$ref[is.na(Mx$ref)] <- "clinonly4"
  ids <- c("rep", "ref", "spec", "eval_lm")
  refm <- Mx %>% dplyr::filter(model == ref) %>%
    dplyr::select(dplyr::all_of(ids), cindex_ref = cindex, lr_tier_ref = lr_tier, brier_ref = brier) %>%
    dplyr::distinct(rep, ref, spec, eval_lm, .keep_all = TRUE)
  Mx <- Mx %>% dplyr::left_join(refm, by = ids) %>%
    dplyr::mutate(d_cindex = cindex - cindex_ref, d_lr_tier = lr_tier - lr_tier_ref, d_brier = brier - brier_ref)
  save_out(Mx, "K_benchmarks_long.csv", "R2 RSF; R4 tuning; R3 joint model",
           "Tuned benchmarks, joint model and DynForest: pooled out of fold metrics per repeat (ref = clinonly4)")
  S <- Mx %>% dplyr::filter(!(rep == "J1" & model == "clinonly4")) %>%   # J refit duplicates repeat 1 reference
    tidyr::pivot_longer(c(cindex, lr_tier, brier, idi, d_cindex, d_lr_tier, d_brier), names_to = "metric") %>%
    dplyr::group_by(ref, spec, eval_lm, model, metric) %>%
    dplyr::summarise(repeats = sum(!is.na(value)), mean = mean(value, na.rm = TRUE),
                     lo = q(value, .025), hi = q(value, .975), .groups = "drop")
  save_out(S, "K_benchmarks_summary.csv", "R2 RSF; R4 tuning; R3 joint model",
           "Mean and 2.5 to 97.5 percentile across CV repeats (joint model and DynForest: 1 repeat)")
}
fs <- file.path(N2_CK, "S_table2.rds")
if (file.exists(fs)) save_out(readRDS(fs), "S_table2_corrected.csv", "R2 Table 2 vs Supp Table 1; R4 SOFA/APACHE",
                              "In sample: published trees vs SOFA / APACHE II (KM risk by tertile) on the Supp Table 1 risk set; IDI 95% bootstrap CI")
INFO <- dplyr::bind_rows(lapply(fk, function(f) readRDS(f)$info))
if (nrow(INFO)) save_out(INFO, "K_tuning_choices.csv", "R4 tuning", "Tuned hyperparameters and fit time per fold")
if (file.exists(fj)) { jl <- readRDS(fj)$log; if (length(jl)) writeLines(jl, file.path(OUT_DIR, "J_jm_dynforest_notes.txt")) }
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Night 2 summaries written.")

if (N2_RUN_1K2K && file.exists("04_rebuild_1k_2k.R")) {
  nlog("H: rebuilding 1,000 and 2,000 feature tree sets")
  tryCatch(source("04_rebuild_1k_2k.R"), error = function(e) nlog("H failed: ", conditionMessage(e)))
  nlog("H done.")
}
nlog("Night 2 finished.")
}   # end if (!N2_DEFINE_ONLY)
