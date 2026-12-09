# Bagged ctree and other variants on the shared cross-validation folds.

suppressPackageStartupMessages({
  library(survival); library(rpart); library(dplyr); library(tidyr); library(party)
})

# ---- settings --------------------------------------------------------------
N1_CV_REPEATS  <- 10      # same folds as 02 (seeds VAL_SEED + r)
N1_BAGS        <- 50      # trees per bagged model
N1_TOP_OMICS   <- 10      # in-fold univariate log-rank screen for the bagged model
N1_PERM_B      <- 100     # permutations (p resolution 0.01); raise later, finished chunks are kept
N1_PERM_CHUNK  <- 10      # permutations per checkpoint
N1_RUN_1K2K    <- TRUE    # rebuild Supp Fig 4 tree sets at the end
N1_SEED        <- 2026
N1_NICE        <- 10      # lower this R process's CPU priority so the Mac stays usable
if (exists("N1_OVERRIDES")) for (nm in names(N1_OVERRIDES)) assign(nm, N1_OVERRIDES[[nm]])

# ---- load 01 helpers and 02 pipeline without running them -------------------
if (!exists("lm_locf_sets") || !exists("locf_trees_clinonly4"))
  stop("Run Reduced_Long_Update_v18.R and Reduced_Rpart_Alt_v14.R first.")
if (!exists("fit_core_models") || !exists("save_out")) {
  # 01 rewrites 00_notes_for_response.txt on exit; keep the existing one
  nf <- file.path(if (exists("OUT_DIR")) OUT_DIR else "revision_out", "00_notes_for_response.txt")
  keep <- if (file.exists(nf)) readLines(nf) else NULL
  RUN_A <- FALSE; RUN_B <- FALSE; RUN_CV <- FALSE; CV_SMOKE <- FALSE
  source("01_quick_reviewer_analyses.R")
  if (!is.null(keep)) writeLines(keep, nf)
}
RUN_VALIDATION <- FALSE; VAL_SMOKE <- FALSE; VAL_AGGREGATE_ONLY <- FALSE
if (exists("VAL_OVERRIDES")) rm(VAL_OVERRIDES)
source("02_validation_suite.R")
try(tools::psnice(value = N1_NICE), silent = TRUE)

VAL_MODES <- "LOCF"
mk <- function(name, lms, stack, vent = FALSE)
  list(name = name, lms = lms, stack = stack, time_var = FALSE, vent = vent)
SPECS <- list(
  mk("LM_7", 7, FALSE), mk("LM_14", 14, FALSE), mk("LM_21", 21, FALSE),
  mk("S07_14_21", c(7, 14, 21), TRUE), mk("S07_42", c(7, 14, 21, 28, 35, 42), TRUE),
  mk("LM_14_vent", 14, FALSE, TRUE), mk("LM_21_vent", 21, FALSE, TRUE),
  mk("S07_14_21_vent", c(7, 14, 21), TRUE, TRUE))
ALL_LMS <- sort(unique(unlist(lapply(SPECS, `[[`, "lms"))))

# Ventilated risk set: restrict rows to patients on the ventilator at the landmark
if (!exists("spec_df_base")) spec_df_base <- spec_df
spec_df <- function(sets, sp, mode) {
  d <- spec_df_base(sets, sp, mode)
  if (!is.null(d) && isTRUE(sp$vent)) {
    d <- d[as.character(d$on_ventilator) %in% "1", , drop = FALSE]
    rownames(d) <- NULL
  }
  d
}

N1_CK  <- file.path(OUT_DIR, "night1_ck"); dir.create(N1_CK, recursive = TRUE, showWarnings = FALSE)
N1_LOG <- file.path(OUT_DIR, "night1_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = N1_LOG, append = TRUE); message(msg)
}

# ==============================================================================
# BAGGED CTREE (mechanism from Covid_Ctree_Bag_v7.R, inside the manuscript pipeline)
# ==============================================================================
uni_logrank_p <- function(time, event, X) {
  s <- Surv(time, event)
  vapply(names(X), function(v) {
    x <- X[[v]]
    if (!is.numeric(x) || sum(!is.na(x)) < 10 || isTRUE(sd(x, na.rm = TRUE) == 0)) return(1)
    g <- x > median(x, na.rm = TRUE)
    if (length(unique(g[!is.na(g)])) < 2) return(1)
    sd_ <- tryCatch(suppressWarnings(survdiff(s ~ g)), error = function(e) NULL)
    if (is.null(sd_) || !is.finite(sd_$chisq)) return(1)
    pchisq(sd_$chisq, df = 1, lower.tail = FALSE)
  }, numeric(1))
}

usable_cols <- function(d, cols) {
  cols <- intersect(cols, names(d))
  cols[vapply(d[, cols, drop = FALSE], function(x) {
    if (is.factor(x)) return(nlevels(droplevels(x[!is.na(x)])) > 1)
    if (is.numeric(x)) return(sum(!is.na(x)) > 10 && isTRUE(sd(x, na.rm = TRUE) > 0))
    FALSE
  }, logical(1))]
}

ctree_one <- function(d, vars) {
  n_ev <- sum(d$outcome_60daydeath)
  mb <- max(6, round(0.10 * n_ev))
  ctrl <- party::ctree_control(testtype = "Bonferroni", teststat = "quad", mincriterion = 0.95,
                               minsplit = max(15, 2 * mb), minbucket = mb, maxdepth = 3)
  f <- tryCatch(suppressWarnings(party::ctree(
    as.formula(paste("Surv(intub_to_event, outcome_60daydeath) ~", paste(vars, collapse = " + "))),
    data = d[, c("intub_to_event", "outcome_60daydeath", vars), drop = FALSE], controls = ctrl)),
    error = function(e) NULL)
  if (is.null(f) || length(unique(party::where(f))) < 2) return(NULL)
  f
}

ctree_split_vars <- function(f) {
  out <- character(0)
  walk <- function(n) if (!isTRUE(n$terminal)) {
    out <<- c(out, n$psplit$variableName); walk(n$left); walk(n$right) }
  walk(f@tree); unique(out)
}

align_levels <- function(newd, ref, vars) {
  for (v in vars) {
    if (!v %in% names(newd)) newd[[v]] <- NA
    if (is.factor(ref[[v]])) newd[[v]] <- factor(as.character(newd[[v]]), levels = levels(ref[[v]]))
    else newd[[v]] <- suppressWarnings(as.numeric(newd[[v]]))
  }
  newd
}

leaf_km_risk <- function(time, event, leaf, new_leaf, h) {
  r <- rep(NA_real_, length(new_leaf))
  for (l in unique(new_leaf)) {
    ix <- leaf == l
    if (!any(ix)) next
    sf <- survfit(Surv(time[ix], event[ix]) ~ 1)
    j <- which(new_leaf == l)
    r[j] <- 1 - c(1, sf$surv)[findInterval(h[j], sf$time) + 1]
  }
  r
}

# Fit a bagged ctree on dtr (subject level bootstrap) and predict each new data set
bag_fit_predict <- function(dtr, vars, newdata_list, B, seed) {
  vars <- usable_cols(dtr, vars)
  base_risk <- function(nd) leaf_km_risk(dtr$intub_to_event, dtr$outcome_60daydeath,
                                         rep(1, nrow(dtr)), rep(1, nrow(nd)), nd$h)
  if (length(vars) < 1) return(list(pred = lapply(newdata_list, base_risk), used = character(0), n_trees = 0))
  nd_al <- lapply(newdata_list, align_levels, ref = dtr, vars = vars)
  subj  <- as.character(dtr$subject_id); us <- unique(subj)
  rows_by_subj <- split(seq_len(nrow(dtr)), subj)
  set.seed(seed)
  acc <- lapply(newdata_list, function(nd) numeric(nrow(nd))); cnt <- 0; used <- list()
  for (b in seq_len(B)) {
    idx <- unlist(rows_by_subj[sample(us, length(us), replace = TRUE)], use.names = FALSE)
    db <- dtr[idx, , drop = FALSE]
    if (sum(db$outcome_60daydeath) < 3) next
    f <- ctree_one(db, vars)
    if (is.null(f)) next
    lf_b <- party::where(f)
    ok <- TRUE
    for (k in names(nd_al)) {
      lf_n <- tryCatch(party::where(f, newdata = nd_al[[k]][, vars, drop = FALSE]), error = function(e) NULL)
      if (is.null(lf_n)) { ok <- FALSE; break }
      rk <- leaf_km_risk(db$intub_to_event, db$outcome_60daydeath, lf_b, lf_n, nd_al[[k]]$h)
      rk[is.na(rk)] <- base_risk(nd_al[[k]])[is.na(rk)]
      acc[[k]] <- acc[[k]] + rk
    }
    if (!ok) next
    cnt <- cnt + 1; used[[cnt]] <- ctree_split_vars(f)
  }
  pred <- if (cnt == 0) lapply(newdata_list, base_risk) else lapply(acc, function(a) a / cnt)
  list(pred = pred, used = used, n_trees = cnt)
}

tertile_tier <- function(risk_train, risk_new) {
  br <- unique(quantile(risk_train, c(1/3, 2/3), na.rm = TRUE, names = FALSE))
  as.character(cut(risk_new, c(-Inf, br, Inf), labels = FALSE))
}

# Bagged clinical and clinical + omics for every spec; returns prediction rows
bag_specs <- function(tr_sets, te_sets, fold, seed) {
  rows <- list(); sel <- list()
  for (sp in SPECS) {
    dtr <- spec_df(tr_sets, sp, "LOCF"); dte <- spec_df(te_sets, sp, "LOCF")
    if (is.null(dtr) || is.null(dte) || !nrow(dte) || nrow(dtr) < VAL_MIN_TRAIN_N ||
        sum(dtr$outcome_60daydeath) < 8) next
    tr0 <- dtr[, setdiff(names(dtr), c("subject_id", "post_intub_daynum")), drop = FALSE]
    fl  <- tr_sets$feats[paste0("LM_", sp$lms)]
    pools <- get_pools(tr0, sp$name, "LOCF", feats = fl[[1]])
    omic  <- usable_cols(dtr, intersect(pools$omic, own_omic_cols(fl, tr_sets$colmap, "LOCF")))
    top   <- if (length(omic)) {
      p <- uni_logrank_p(dtr$intub_to_event, dtr$outcome_60daydeath, dtr[, omic, drop = FALSE])
      names(sort(p))[seq_len(min(N1_TOP_OMICS, length(p)))] } else character(0)
    for (m in c("bag_clin", "bag_int")) {
      vars <- if (m == "bag_clin") pools$clin else c(pools$clin, top)
      bf <- bag_fit_predict(dtr, vars, list(tr = dtr, te = dte), N1_BAGS, seed + match(m, c("bag_clin", "bag_int")))
      tier <- tertile_tier(bf$pred$tr, bf$pred$te)
      rows[[length(rows) + 1]] <- data.frame(
        mode = "LOCF", spec = sp$name, stack = sp$stack, model = m, fold = fold,
        key = seq_len(nrow(dte)), subject_id = as.character(dte$subject_id), row_lm = dte$row_lm,
        time = dte$intub_to_event, status = dte$outcome_60daydeath, h = dte$h,
        leaf = as.integer(tier), risk = bf$pred$te, tier = tier, stringsAsFactors = FALSE)
      if (m == "bag_int") {
        uv <- unlist(bf$used)
        sel[[length(sel) + 1]] <- data.frame(
          spec = sp$name, fold = fold, n_trees = bf$n_trees,
          screened_omics = paste(top, collapse = ";"),
          omics_in_trees = paste(names(table(uv[uv %in% top])), table(uv[uv %in% top]), sep = ":", collapse = ";"),
          share_trees_with_omics = if (bf$n_trees) mean(vapply(bf$used, function(u) any(u %in% top), logical(1))) else NA_real_)
      }
    }
  }
  list(preds = dplyr::bind_rows(rows), sel = dplyr::bind_rows(sel))
}

eval_with_ref <- function(PR, ref) {
  REF_MODEL <- ref
  f <- evaluate_preds; environment(f) <- environment()
  out <- f(PR[PR$model %in% unique(PR$model), , drop = FALSE], FALSE)
  if (!is.null(out) && nrow(out)) out$ref <- ref
  out
}

# ==============================================================================
# JOBS
# ==============================================================================
S_ALL <- VAL_SUBJ$subject_id

job_cv <- function(r) {
  ck <- file.path(N1_CK, sprintf("F_cv_r%02d.rds", r))
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  fid <- make_folds(VAL_SUBJ$strat, VAL_CV_K, VAL_SEED + r)      # identical to 02
  P <- list(); SEL <- list()
  for (k in seq_len(VAL_CV_K)) {
    test <- S_ALL[fid == k]; train <- setdiff(S_ALL, test)
    tr <- build_lm_union(train, ALL_LMS, "bsv_apriori", NULL, slopes = FALSE)
    te <- build_lm_union(test,  ALL_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
    fp <- fit_predict(tr, list(test = te), fold = k)                 # single rpart trees
    bg <- bag_specs(tr, te, k, N1_SEED + 1000 * r + 10 * k)          # bagged ctree
    P[[k]] <- dplyr::bind_rows(fp$preds$test, bg$preds)
    SEL[[k]] <- bg$sel
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  met <- dplyr::bind_rows(eval_with_ref(P, "clinonly4"), eval_with_ref(P, "bag_clin"))
  saveRDS(list(metrics = cbind(rep = r, met), sel = cbind(rep = r, dplyr::bind_rows(SEL))), ck)
  nlog("F cv repeat ", r, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}

# Permutation: shuffle whole omics profiles (all samples and their days) across patients
perm_builder <- function(perm_map) {
  relabel <- function(m) {
    s <- sub("_.*", "", colnames(m)); d <- sub("^[^_]*_", "", colnames(m))
    colnames(m) <- paste0(unname(perm_map[s]), "_", d); m
  }
  e <- new.env(parent = globalenv())
  e$microbiome_matrix_bin <- relabel(microbiome_matrix_bin)
  e$microbiome_matrix_clr <- relabel(microbiome_matrix_clr)
  e$transcriptome_matrix  <- relabel(transcriptome_matrix)
  f <- build_lm_union; environment(f) <- e; f
}
omics_subjects <- unique(sub("_.*", "", colnames(transcriptome_matrix)))

perm_stats <- function(b) {
  pm <- setNames(omics_subjects, omics_subjects)
  if (b > 0) { set.seed(N1_SEED + 50000 + b); pm[] <- sample(omics_subjects) }
  builder <- perm_builder(pm)
  sets <- builder(S_ALL, ALL_LMS, "bsv_apriori", NULL, slopes = FALSE)
  fp <- fit_predict(sets, list(app = NULL))
  met <- evaluate_preds(fp$preds$app, TRUE)
  if (is.null(met) || !nrow(met)) return(NULL)
  met <- met[met$eval_lm == "all", ]
  ref <- met[met$model == "clinonly4", c("spec", "lr_leaf", "lr_tier")]
  x <- merge(met[met$model != "clinonly4", c("spec", "model", "idi", "lr_leaf", "lr_tier")],
             ref, by = "spec", suffixes = c("", "_ref"))
  data.frame(b = b, spec = x$spec, model = x$model, idi = x$idi,
             d_lr_leaf = x$lr_leaf - x$lr_leaf_ref, d_lr_tier = x$lr_tier - x$lr_tier_ref)
}

job_perm <- function(chunk) {
  ck <- file.path(N1_CK, sprintf("G_perm_c%03d.rds", chunk))
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  bs <- if (chunk == 0) 0 else ((chunk - 1) * N1_PERM_CHUNK + 1):min(chunk * N1_PERM_CHUNK, N1_PERM_B)
  res <- dplyr::bind_rows(lapply(bs, function(b) {
    r <- tryCatch(perm_stats(b), error = function(e) { nlog("  perm ", b, " failed: ", conditionMessage(e)); NULL })
    gc(verbose = FALSE); r }))
  saveRDS(res, ck)
  nlog("G permutation chunk ", chunk, " (", paste(range(bs), collapse = "-"), ") done (",
       round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}

# Interleave: observed, then CV repeat, two permutation chunks, CV repeat, ...
n_chunks <- ceiling(N1_PERM_B / N1_PERM_CHUNK)
queue <- list(list("perm", 0))
pc <- 1
for (r in seq_len(N1_CV_REPEATS)) {
  queue[[length(queue) + 1]] <- list("cv", r)
  for (i in 1:2) if (pc <= n_chunks) { queue[[length(queue) + 1]] <- list("perm", pc); pc <- pc + 1 }
}
while (pc <= n_chunks) { queue[[length(queue) + 1]] <- list("perm", pc); pc <- pc + 1 }

nlog("Night 1 start: ", length(queue), " jobs; ", N1_CV_REPEATS, " CV repeats, ", N1_PERM_B, " permutations")
for (q in queue) {
  tryCatch(if (q[[1]] == "cv") job_cv(q[[2]]) else job_perm(q[[2]]),
           error = function(e) nlog("JOB FAILED ", q[[1]], " ", q[[2]], ": ", conditionMessage(e)))
}

# ==============================================================================
# SUMMARIES
# ==============================================================================
summarise_night1 <- function() {
  q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
  fcv <- list.files(N1_CK, "^F_cv_r\\d+\\.rds$", full.names = TRUE)
  if (length(fcv)) {
    R <- lapply(fcv, readRDS)
    M <- dplyr::bind_rows(lapply(R, `[[`, "metrics"))
    ids <- c("rep", "ref", "spec", "eval_lm")
    refm <- M %>% dplyr::filter(model == ref) %>%
      dplyr::select(dplyr::all_of(ids), cindex_ref = cindex, lr_tier_ref = lr_tier, brier_ref = brier)
    M <- M %>% dplyr::left_join(refm, by = ids) %>%
      dplyr::mutate(d_cindex = cindex - cindex_ref, d_lr_tier = lr_tier - lr_tier_ref, d_brier = brier - brier_ref)
    save_out(M, "F_bag_cv_long.csv", "R1 (3); R2 Majors 1 to 3",
             "Bagged ctree and single rpart trees, pooled out of fold metrics per repeat; two reference models")
    S <- M %>% dplyr::filter(model != ref) %>%
      tidyr::pivot_longer(c(idi, d_cindex, d_lr_tier, d_brier, cindex, lr_tier), names_to = "metric") %>%
      dplyr::group_by(ref, spec, eval_lm, model, metric) %>%
      dplyr::summarise(repeats = sum(!is.na(value)), mean = mean(value, na.rm = TRUE),
                       lo = q(value, .025), hi = q(value, .975),
                       prop_gt0 = mean(value > 0, na.rm = TRUE), .groups = "drop")
    C <- M %>% dplyr::filter(ref == "clinonly4", model %in% c("clinonly4", "bag_clin")) %>%
      dplyr::group_by(spec, eval_lm, model) %>%
      dplyr::summarise(repeats = dplyr::n(), cindex_mean = mean(cindex, na.rm = TRUE),
                       cindex_lo = q(cindex, .025), cindex_hi = q(cindex, .975),
                       lr_tier_mean = mean(lr_tier, na.rm = TRUE), .groups = "drop")
    save_out(S, "F_bag_cv_summary.csv", "R1 (3); R2 Majors 1 to 3",
             "Challenger minus reference across CV repeats (ref = clinonly4 rpart or bag_clin)")
    save_out(C, "F_bag_cv_clinical.csv", "R1 (3)", "Clinical only reference models: single rpart vs bagged ctree")
    SEL <- dplyr::bind_rows(lapply(R, `[[`, "sel"))
    if (nrow(SEL)) {
      scr <- SEL %>% dplyr::mutate(v = strsplit(screened_omics, ";")) %>% tidyr::unnest(v) %>%
        dplyr::filter(v != "") %>% dplyr::count(spec, v, name = "folds_screened") %>%
        dplyr::left_join(SEL %>% dplyr::count(spec, name = "n_folds"), by = "spec") %>%
        dplyr::mutate(freq = round(folds_screened / n_folds, 3)) %>% dplyr::arrange(spec, dplyr::desc(freq))
      save_out(scr, "F_bag_omics_screen_frequency.csv", "R1 (2); R2 stability",
               "Share of CV folds in which each omics feature passed the in-fold screen for the bagged model")
      save_out(SEL, "F_bag_omics_use_by_fold.csv", "R1 (2)", "Per fold: screened omics, use in bagged trees")
    }
  }
  fpm <- list.files(N1_CK, "^G_perm_c\\d+\\.rds$", full.names = TRUE)
  if (length(fpm)) {
    G <- dplyr::bind_rows(lapply(fpm, readRDS))
    save_out(G, "G_perm_null.csv", "R1 (4)", "Full pipeline permutation: observed (b = 0) and null statistics")
    obs <- G %>% dplyr::filter(b == 0)
    nul <- G %>% dplyr::filter(b > 0)
    if (nrow(obs) && nrow(nul)) {
      P <- obs %>% dplyr::select(spec, model, idi_obs = idi, d_lr_leaf_obs = d_lr_leaf, d_lr_tier_obs = d_lr_tier) %>%
        dplyr::left_join(nul %>% dplyr::group_by(spec, model) %>%
                           dplyr::summarise(B = dplyr::n(), null_idi_mean = mean(idi, na.rm = TRUE),
                                            null_idi_95 = q(idi, .95), .groups = "drop"), by = c("spec", "model")) %>%
        dplyr::rowwise() %>%
        dplyr::mutate(
          p_idi = (1 + sum(nul$idi[nul$spec == spec & nul$model == model] >= idi_obs, na.rm = TRUE)) / (B + 1),
          p_lr_leaf = (1 + sum(nul$d_lr_leaf[nul$spec == spec & nul$model == model] >= d_lr_leaf_obs, na.rm = TRUE)) / (B + 1)) %>%
        dplyr::ungroup()
      save_out(P, "G_perm_summary.csv", "R1 (4)",
               "Full pipeline permutation p values (feature selection inside every permutation)")
    }
  }
  write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
}
summarise_night1()
nlog("Night 1 summaries written.")

# ==============================================================================
# H. SUPP FIG 4 TREE SETS (optional, last; replaces session objects)
# ==============================================================================
if (N1_RUN_1K2K && file.exists("04_rebuild_1k_2k.R")) {
  nlog("H: rebuilding 1,000 and 2,000 feature tree sets")
  tryCatch(source("04_rebuild_1k_2k.R"), error = function(e) nlog("H failed: ", conditionMessage(e)))
  nlog("H done.")
}
nlog("Night 1 finished.")
