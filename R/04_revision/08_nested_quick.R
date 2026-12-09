# Fully nested pipeline: MEFISTO, BSV and a priori selection refit inside each training fold.

Q_RUNS <- list(list(k = 5, r = 1), list(k = 3, r = 1), list(k = 3, r = 2))
Q_LMS  <- c(7, 14, 21)
if (exists("Q_OVERRIDES")) for (nm in names(Q_OVERRIDES)) assign(nm, Q_OVERRIDES[[nm]])

N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = paste0("LM_", Q_LMS))
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)
VAL_MODELS <- c("clinonly4", "parallel", "staged")
if (!exists("run_mefisto_select")) stop("run_mefisto_select not found: source Reduced_Long_Update_v18.R first")

Q_CK  <- file.path(OUT_DIR, "nested_ck"); dir.create(Q_CK, recursive = TRUE, showWarnings = FALSE)
Q_LOG <- file.path(OUT_DIR, "nested_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = Q_LOG, append = TRUE); message(msg)
}

# Wrap MEFISTO so every in-fold call is logged (success, time, features kept)
if (!exists(".mef_orig")) .mef_orig <- run_mefisto_select
MEF_CALLS <- list()
run_mefisto_select <- function(...) {
  t0 <- Sys.time()
  res <- tryCatch(.mef_orig(...), error = function(e) NULL)
  MEF_CALLS[[length(MEF_CALLS) + 1]] <<- data.frame(
    landmark = list(...)[[6]], ok = !is.null(res), seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
    n_taxa = if (is.null(res)) NA else length(res$taxa), n_genes = if (is.null(res)) NA else length(res$genes))
  if (is.null(res)) stop("MEFISTO failed") else res
}

job_nested <- function(k, r, mef) {
  tag <- sprintf("k%d_r%02d_%s", k, r, if (mef) "mefisto" else "nomefisto")
  ck <- file.path(Q_CK, paste0(tag, ".rds"))
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time(); MEF_CALLS <<- list()
  fid <- make_folds(VAL_SUBJ$strat, k, VAL_SEED + r)
  P <- list(); FE <- list()
  for (f in seq_len(k)) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    nm0 <- length(MEF_CALLS)
    tr <- build_lm_union(train, Q_LMS, "bsv_apriori", NULL, slopes = FALSE, use_mefisto = mef)
    te <- build_lm_union(test,  Q_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
    fp <- fit_predict(tr, list(test = te), fold = f)
    P[[f]] <- fp$preds$test
    for (lm in names(tr$feats)) FE[[length(FE) + 1]] <- data.frame(
      run = tag, fold = f, landmark = lm, n_taxa = length(tr$feats[[lm]]$taxa), n_genes = length(tr$feats[[lm]]$genes))
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  met <- eval_with_ref(P, "clinonly4")
  saveRDS(list(metrics = cbind(k = k, rep = r, mefisto = mef, met),
               feats = dplyr::bind_rows(FE),
               mef = if (length(MEF_CALLS)) cbind(run = tag, dplyr::bind_rows(MEF_CALLS)) else NULL), ck)
  nok <- sum(vapply(MEF_CALLS, function(x) x$ok, logical(1)))
  nlog(tag, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min",
       if (mef) paste0("; MEFISTO converged ", nok, "/", length(MEF_CALLS)) else "", ")")
}

nlog("Nested quick run start")
for (q in Q_RUNS) for (mef in c(TRUE, FALSE))
  tryCatch(job_nested(q$k, q$r, mef), error = function(e) nlog("FAILED k", q$k, " r", q$r, " mefisto=", mef, ": ", conditionMessage(e)))
run_mefisto_select <- .mef_orig

# ---- summaries ---------------------------------------------------------------
R <- lapply(list.files(Q_CK, "\\.rds$", full.names = TRUE), readRDS)
L <- dplyr::bind_rows(lapply(R, `[[`, "metrics"))
if (nrow(L)) {
  ids <- c("k", "rep", "mefisto", "spec", "eval_lm")
  refm <- L %>% dplyr::filter(model == "clinonly4") %>%
    dplyr::select(dplyr::all_of(ids), cindex_ref = cindex, lr_tier_ref = lr_tier, brier_ref = brier)
  L <- L %>% dplyr::left_join(refm, by = ids) %>%
    dplyr::mutate(d_cindex = cindex - cindex_ref, d_lr_tier = lr_tier - lr_tier_ref, d_brier = brier - brier_ref)
  save_out(L, "Q_nested_long.csv", "R1 (3), (3b); R2 Majors 1 to 3", "Fully nested pipeline (in-fold MEFISTO vs none), per run")
  S <- L %>% dplyr::filter(eval_lm == "all") %>%
    tidyr::pivot_longer(c(cindex, lr_tier, brier, idi, d_cindex, d_lr_tier, d_brier), names_to = "metric") %>%
    dplyr::group_by(k, mefisto, spec, model, metric) %>%
    dplyr::summarise(runs = sum(!is.na(value)), mean = mean(value, na.rm = TRUE),
                     min = suppressWarnings(min(value, na.rm = TRUE)), max = suppressWarnings(max(value, na.rm = TRUE)), .groups = "drop")
  save_out(S, "Q_nested_summary.csv", "R1 (3), (3b); R2 Majors 1 to 3", "Nested pipeline: mean (min, max) across repeats, by CV design and MEFISTO")
}
M <- dplyr::bind_rows(lapply(R, `[[`, "mef")); FE <- dplyr::bind_rows(lapply(R, `[[`, "feats"))
if (nrow(M)) save_out(M, "Q_mefisto_log.csv", "R1 (3b)", "Every in-fold MEFISTO fit: converged, time, features kept")
if (nrow(FE)) save_out(FE, "Q_features_per_fold.csv", "R1 (3b)", "Taxa and genes selected per training fold")
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Nested quick run finished.")
