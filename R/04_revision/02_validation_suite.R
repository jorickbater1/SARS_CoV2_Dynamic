# Out-of-fold validation: feature selection, trees, node risks and tiers fit on training patients only.

suppressPackageStartupMessages({
  library(survival); library(rpart); library(dplyr); library(tidyr); library(tibble)
})

if (!exists("RUN_VALIDATION"))     RUN_VALIDATION     <- TRUE
if (!exists("VAL_SMOKE"))          VAL_SMOKE          <- FALSE
if (!exists("VAL_AGGREGATE_ONLY")) VAL_AGGREGATE_ONLY <- FALSE

need <- c("fit_core_models", "leaf_of", "get_pools", "logrank_per_df", "calc_idi",
          "assign_tier", "split_vars_of_fit", "recode_clin_value", "summarise_clin_value",
          "bsv_topup", "calc_between_subj_var_mat", "get_long", "data_reduced",
          "microbiome_matrix_bin", "microbiome_matrix_clr", "transcriptome_matrix",
          "domain_taxa_all", "domain_genes_all", "common_samples", "baseclin2",
          "numericcov", "categoricalcov", "static_vars", "SLOPE_WINDOW", "save_out")
miss <- need[!vapply(need, exists, logical(1))]
if (length(miss)) stop("Run v18, v14 and 01 first. Missing: ", paste(miss, collapse = ", "))

# ------------------------------------------------------------------------------
# CONFIG
# ------------------------------------------------------------------------------
VAL_LANDMARKS <- c(7, 10, 14, 17, 21, 28, 35, 42)
VAL_STACKS <- list(
  S07_14       = c(7, 14),
  S14_21       = c(14, 21),
  S07_14_21    = c(7, 14, 21),
  S07_21_dense = c(7, 10, 14, 17, 21),
  S07_28       = c(7, 14, 21, 28),
  S07_42       = c(7, 14, 21, 28, 35, 42)
)
VAL_STACK_TIME  <- FALSE                   # c(FALSE, TRUE) also tests landmark day as a candidate
VAL_MODES       <- c("LOCF", "SLOPE")
VAL_FEAT_MODES  <- c("bsv_apriori", "bsv_only")   # bsv_only drops Supp Table 8 (R1 issue 4)
VAL_MODELS      <- c("clinonly4", "parallel", "staged")
VAL_SCHEMES     <- c("apparent", "wave", "cv", "boot")
VAL_CV_K        <- 5
VAL_CV_REPEATS  <- 10
VAL_BOOT_B      <- 50
VAL_USE_MEFISTO <- FALSE                   # in fold MEFISTO is the separate breakpoint run
VAL_FEAT_BUDGET <- 1000
VAL_MIN_TRAIN_N <- 20
VAL_MIN_TRAIN_EVENTS <- 3
VAL_SEED        <- 2026
# Workers: each one holds its own copy of the data and builds wide landmark
# sets, so memory, not cores, is the limit. Default about one worker per 6 GB
# of RAM, at most 3, and every worker runs at low CPU priority (nice 15) so
# the laptop stays usable.
ram_gb <- tryCatch(as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 1024^3,
                   error = function(e) NA, warning = function(w) NA)
VAL_WORKERS     <- if (is.na(ram_gb)) 2 else max(1, min(3, floor(ram_gb / 6)))
VAL_NICE        <- 15
VAL_MAIN_PID    <- Sys.getpid()
VAL_PLAN        <- "auto"   # "auto" (multisession on macOS/RStudio, forking on Linux), "multisession", "multicore"

if (VAL_SMOKE) {
  VAL_LANDMARKS  <- c(14, 21)
  VAL_STACKS     <- list(S14_21 = c(14, 21))
  VAL_FEAT_MODES <- "bsv_apriori"
  VAL_CV_REPEATS <- 1
  VAL_BOOT_B     <- 2
  VAL_WORKERS    <- min(2, VAL_WORKERS)
}

# A driver can override any setting above, e.g.
#   VAL_OVERRIDES <- list(VAL_CV_REPEATS = 10, VAL_BOOT_B = 50)
if (exists("VAL_OVERRIDES")) for (nm in names(VAL_OVERRIDES)) assign(nm, VAL_OVERRIDES[[nm]])

options(future.globals.maxSize = 8 * 1024^3)

# ------------------------------------------------------------------------------
# SPECS, CHECKPOINTS, LOGGING
# ------------------------------------------------------------------------------
SPECS <- c(
  lapply(VAL_LANDMARKS, function(tt)
    list(name = paste0("LM_", tt), lms = tt, stack = FALSE, time_var = FALSE)),
  unlist(lapply(names(VAL_STACKS), function(s) lapply(VAL_STACK_TIME, function(tv)
    list(name = paste0(s, if (tv) "+t" else ""), lms = VAL_STACKS[[s]], stack = TRUE, time_var = tv))),
    recursive = FALSE)
)
ALL_LMS <- sort(unique(c(VAL_LANDMARKS, unlist(VAL_STACKS))))

cfg <- list(VAL_LANDMARKS, VAL_STACKS, VAL_STACK_TIME, VAL_MODES, VAL_MODELS, VAL_CV_K,
            VAL_USE_MEFISTO, VAL_FEAT_BUDGET, VAL_SEED, VAL_SMOKE, "v1")
tf <- tempfile(); writeLines(deparse(cfg), tf)
CFG_HASH <- substr(unname(tools::md5sum(tf)), 1, 8)
VAL_CK_DIR <- file.path(OUT_DIR, paste0("val_ck_", if (VAL_SMOKE) "smoke_" else "", CFG_HASH))
dir.create(VAL_CK_DIR, recursive = TRUE, showWarnings = FALSE)
VAL_LOG <- file.path(OUT_DIR, if (VAL_SMOKE) "val_progress_smoke.log" else "val_progress.log")
vlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = VAL_LOG, append = TRUE); message(msg)
}

# Analytic subjects, strata, waves
omics_subj <- unique(sub("_.*", "", common_samples))
VAL_SUBJ <- baseclin2 %>%
  dplyr::mutate(subject_id = as.character(subject_id),
                d60 = as.integer(outcome_60daydeath == 1 & intub_to_event <= HORIZON)) %>%
  dplyr::filter(subject_id %in% as.character(unique(data_reduced$subject_id))) %>%
  dplyr::mutate(strat = paste(ifelse(subject_id %in% omics_subj, "omics", "no_omics"), d60),
                wave  = as.character(which_wave)) %>%
  dplyr::select(subject_id, d60, strat, wave)

# Clinical wide table, built once (does not depend on features or folds)
CLIN_VARS <- unique(c(intersect(setdiff(numericcov, "age"), levels(data$input_type)),
                      intersect(categoricalcov, levels(data$input_type))))
CLIN_WIDE <- data_reduced %>%
  dplyr::filter(input_type %in% CLIN_VARS) %>%
  dplyr::mutate(subject_id = as.character(subject_id), value = recode_clin_value(value)) %>%
  dplyr::group_by(subject_id, post_intub_daynum, outcome_60daydeath,
                  intub_to_event, age, sex, ethnicity, input_type) %>%
  dplyr::summarise(value = summarise_clin_value(value, as.character(input_type)), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = input_type, values_from = value)

# ------------------------------------------------------------------------------
# LANDMARK BUILDER (one feature union per build, so landmarks can be stacked)
# ------------------------------------------------------------------------------
# Slopes by grouped least squares; identical to the per subject lm() slope in
# v18 (NA when fewer than 2 points or no spread in time), but vectorised.
fast_slopes <- function(win, targets) {
  if (!nrow(win) || !length(targets)) return(NULL)
  V <- as.matrix(win[, targets, drop = FALSE]); storage.mode(V) <- "double"
  M <- !is.na(V); V0 <- V; V0[!M] <- 0
  t <- win$post_intub_daynum; g <- win$subject_id
  n   <- rowsum(M * 1, g); St <- rowsum(M * t, g); Stt <- rowsum(M * t^2, g)
  Sv  <- rowsum(V0, g);    Stv <- rowsum(V0 * t, g)
  den <- n * Stt - St^2
  sl  <- (n * Stv - St * Sv) / den
  sl[n < 2 | abs(den) < 1e-12] <- NA
  out <- as.data.frame(sl); names(out) <- paste0(targets, "_slope")
  out$subject_id <- rownames(sl)
  out
}

select_feats <- function(lms, mb_clr, tx, dom_taxa, dom_genes, use_mefisto) {
  ct <- function(m) as.numeric(sub(".*_", "", colnames(m)))
  setNames(lapply(lms, function(tt) {
    mef_taxa <- character(0); mef_genes <- character(0)
    if (use_mefisto && exists("run_mefisto_select")) {
      s <- intersect(colnames(mb_clr)[ct(mb_clr) <= tt], colnames(tx)[ct(tx) <= tt])
      if (length(s) >= 3) {
        mr <- tryCatch(run_mefisto_select(mb_clr, tx, s, dom_taxa, dom_genes, paste0("LM_", tt)),
                       error = function(e) NULL)
        if (!is.null(mr)) { mef_taxa <- mr$taxa; mef_genes <- mr$genes }
      }
    }
    f <- bsv_topup(mef_taxa, mef_genes, calc_between_subj_var_mat(mb_clr, tt),
                   calc_between_subj_var_mat(tx, tt), dom_taxa, dom_genes, budget = VAL_FEAT_BUDGET)
    lapply(f[c("taxa", "genes")], function(z) unique(z[!is.na(z)]))
  }), paste0("LM_", lms))
}

build_lm_union <- function(subjects, lms, feat_mode = "bsv_apriori", feats_by_lm = NULL,
                           slopes = TRUE, use_mefisto = FALSE) {
  subjects <- unique(as.character(subjects))
  keep <- function(m) m[, sub("_.*", "", colnames(m)) %in% subjects, drop = FALSE]
  mb_bin <- keep(microbiome_matrix_bin); mb_clr <- keep(microbiome_matrix_clr); tx <- keep(transcriptome_matrix)
  dom_taxa  <- if (feat_mode == "bsv_only") character(0) else domain_taxa_all
  dom_genes <- if (feat_mode == "bsv_only") character(0) else domain_genes_all
  
  if (is.null(feats_by_lm)) feats_by_lm <- select_feats(lms, mb_clr, tx, dom_taxa, dom_genes, use_mefisto)
  
  u_taxa  <- intersect(unique(unlist(lapply(feats_by_lm, `[[`, "taxa"))),  rownames(microbiome_matrix_bin))
  u_genes <- intersect(unique(unlist(lapply(feats_by_lm, `[[`, "genes"))), rownames(transcriptome_matrix))
  tcol <- setNames(make.names(u_taxa,  unique = TRUE), u_taxa)
  gcol <- setNames(make.names(u_genes, unique = TRUE), u_genes)
  
  as_long <- function(m, rn) {
    if (!nrow(m) || !ncol(m)) return(NULL)
    rownames(m) <- rn
    get_long(m)
  }
  merged <- CLIN_WIDE[CLIN_WIDE$subject_id %in% subjects, , drop = FALSE]
  for (L in list(as_long(tx[u_genes, , drop = FALSE], unname(gcol[u_genes])),
                 as_long(mb_bin[u_taxa, , drop = FALSE], unname(tcol[u_taxa])),
                 as_long(mb_clr[u_taxa, , drop = FALSE], paste0(unname(tcol[u_taxa]), "_clr"))))
    if (!is.null(L)) merged <- dplyr::full_join(merged, L, by = c("subject_id", "post_intub_daynum"))
  merged <- merged %>%
    dplyr::group_by(subject_id) %>%
    tidyr::fill(dplyr::all_of(static_vars), .direction = "downup") %>%
    dplyr::ungroup()
  suppressWarnings({
    merged <- merged %>%
      dplyr::mutate(dplyr::across(dplyr::any_of(numericcov), as.numeric),
                    dplyr::across(dplyr::any_of(categoricalcov), as.factor))
  })
  
  micro_bin_vars <- unname(tcol[u_taxa])
  micro_clr_vars <- paste0(micro_bin_vars, "_clr")
  omics_locf     <- intersect(names(merged), c(unname(gcol[u_genes]), micro_bin_vars))
  all_numeric    <- names(merged)[vapply(merged, is.numeric, logical(1))]
  exclude_cols   <- c("post_intub_daynum", "outcome_60daydeath", "intub_to_event", "age")
  catcov         <- intersect(categoricalcov, names(merged))
  slope_targets  <- setdiff(all_numeric, c(exclude_cols, micro_bin_vars))
  clin_num       <- setdiff(setdiff(all_numeric, exclude_cols), c(omics_locf, micro_clr_vars))
  
  out <- list(locf = list(), slope = list(), feats = feats_by_lm,
              colmap = list(taxa = tcol, genes = gcol))
  for (tt in lms) {
    nm <- paste0("LM_", tt)
    history <- merged %>%
      dplyr::filter(intub_to_event > tt, post_intub_daynum <= tt) %>%
      dplyr::arrange(subject_id, post_intub_daynum)
    if (!nrow(history)) next
    clin_snap <- history %>%
      dplyr::group_by(subject_id) %>%
      dplyr::filter(post_intub_daynum >= (tt - SLOPE_WINDOW)) %>%
      tidyr::fill(dplyr::all_of(clin_num), .direction = "down") %>%
      tidyr::fill(dplyr::all_of(catcov),   .direction = "down") %>%
      dplyr::slice_tail(n = 1) %>%
      dplyr::select(subject_id, dplyr::all_of(setdiff(clin_num, static_vars)),
                    dplyr::all_of(setdiff(catcov, static_vars)))
    omics_snap <- history %>%
      dplyr::group_by(subject_id) %>%
      dplyr::filter(dplyr::if_any(dplyr::any_of(omics_locf), ~ !is.na(.))) %>%
      tidyr::fill(dplyr::all_of(omics_locf), .direction = "down") %>%
      dplyr::slice_tail(n = 1) %>%
      dplyr::mutate(days_since_omics = tt - post_intub_daynum) %>%
      dplyr::select(subject_id, days_since_omics, dplyr::all_of(omics_locf))
    base_subs <- history %>%
      dplyr::group_by(subject_id) %>%
      dplyr::slice_tail(n = 1) %>%
      dplyr::select(subject_id, dplyr::all_of(static_vars))
    locf_df <- base_subs %>%
      dplyr::left_join(clin_snap,  by = "subject_id") %>%
      dplyr::left_join(omics_snap, by = "subject_id") %>%
      dplyr::mutate(landmark_time = tt, time_from_landmark = intub_to_event - tt) %>%
      dplyr::ungroup() %>% as.data.frame()
    out$locf[[nm]] <- locf_df
    if (slopes) {
      win <- history[history$post_intub_daynum >= (tt - SLOPE_WINDOW), , drop = FALSE]
      sl  <- fast_slopes(win, slope_targets)
      out$slope[[nm]] <- if (is.null(sl)) locf_df else dplyr::left_join(locf_df, sl, by = "subject_id")
    }
  }
  out
}

# Repeat rows by bootstrap multiplicity
expand_sets <- function(sets, counts) {
  ex <- function(d) if (is.null(d)) NULL else d[rep(seq_len(nrow(d)), counts[as.character(d$subject_id)]), , drop = FALSE]
  sets$locf  <- lapply(sets$locf, ex)
  sets$slope <- lapply(sets$slope, ex)
  sets
}

# ------------------------------------------------------------------------------
# FIT, PREDICT, EVALUATE
# ------------------------------------------------------------------------------
own_omic_cols <- function(fl, colmap, mode) {
  tc <- unname(colmap$taxa[intersect(unique(unlist(lapply(fl, `[[`, "taxa"))),  names(colmap$taxa))])
  gc <- unname(colmap$genes[intersect(unique(unlist(lapply(fl, `[[`, "genes"))), names(colmap$genes))])
  cols <- c(tc, gc)
  if (mode == "SLOPE") cols <- c(cols, paste0(gc, "_slope"), paste0(tc, "_clr_slope"))
  cols
}

spec_df <- function(sets, sp, mode) {
  src <- if (mode == "LOCF") sets$locf else sets$slope
  d <- dplyr::bind_rows(lapply(sp$lms, function(tt) {
    x <- src[[paste0("LM_", tt)]]
    if (is.null(x) || !nrow(x)) return(NULL)
    x$row_lm <- tt; x
  }))
  if (!nrow(d)) return(NULL)
  d <- as.data.frame(d)
  d <- d[!is.na(d$intub_to_event) & !is.na(d$outcome_60daydeath), , drop = FALSE]
  if (sp$stack) { d$intub_to_event <- d$time_from_landmark; d$h <- HORIZON - d$row_lm } else d$h <- HORIZON
  if (sp$time_var) d$lm_day <- d$row_lm
  rownames(d) <- NULL
  d
}

fit_spec <- function(d, sp, mode, sets) {
  tr <- d[, setdiff(names(d), c("subject_id", "post_intub_daynum")), drop = FALSE]
  fl <- sets$feats[paste0("LM_", sp$lms)]
  pools <- get_pools(tr, sp$name, mode, feats = fl[[1]])
  pools$omic <- intersect(pools$omic, own_omic_cols(fl, sets$colmap, mode))
  if (sp$time_var) pools$clin <- c(pools$clin, "lm_day")
  fit_core_models(tr, pools, which = VAL_MODELS)
}

node_model <- function(fit, d) {
  lf <- if (length(fit$where) == nrow(d)) fit$where else leaf_of(fit, d)
  leaves <- sort(unique(lf))
  km <- lapply(leaves, function(l) {
    ix <- lf == l
    sf <- survfit(Surv(d$intub_to_event[ix], d$outcome_60daydeath[ix]) ~ 1)
    list(time = sf$time, surv = sf$surv)
  })
  names(km) <- leaves
  list(km = km, tier = setNames(assign_tier(fit$frame$yval[leaves]), leaves))
}

pred_rows <- function(fit, nmod, newd) {
  lf <- leaf_of(fit, newd)
  risk <- rep(NA_real_, nrow(newd))
  for (l in unique(lf)) {
    k <- nmod$km[[as.character(l)]]; if (is.null(k)) next
    ix <- which(lf == l)
    risk[ix] <- 1 - c(1, k$surv)[findInterval(newd$h[ix], k$time) + 1]
  }
  data.frame(leaf = lf, risk = risk, tier = unname(nmod$tier[as.character(lf)]), stringsAsFactors = FALSE)
}

# Fit every (mode, spec, model) on train once; predict each evaluation set.
# An evaluation set given as NULL means "the training data itself".
fit_predict <- function(tr_sets, eval_sets, fold = 1L) {
  preds <- setNames(lapply(eval_sets, function(x) list()), names(eval_sets))
  splits <- list()
  for (mode in VAL_MODES) for (sp in SPECS) {
    dtr <- spec_df(tr_sets, sp, mode)
    if (is.null(dtr) || nrow(dtr) < VAL_MIN_TRAIN_N || sum(dtr$outcome_60daydeath) < VAL_MIN_TRAIN_EVENTS) next
    fits <- tryCatch(fit_spec(dtr, sp, mode, tr_sets),
                     error = function(e) { vlog("  fit error ", mode, " ", sp$name, ": ", conditionMessage(e)); NULL })
    if (is.null(fits)) next
    for (m in names(fits)) {
      f <- fits[[m]]; if (is.null(f) || is.null(f$frame)) next
      nmod <- node_model(f, dtr)
      splits[[length(splits) + 1]] <- data.frame(mode = mode, spec = sp$name, model = m, fold = fold,
                                                 split_vars = paste(split_vars_of_fit(f), collapse = " > "), stringsAsFactors = FALSE)
      for (e in names(eval_sets)) {
        de <- if (is.null(eval_sets[[e]])) dtr else spec_df(eval_sets[[e]], sp, mode)
        if (is.null(de) || !nrow(de)) next
        pr <- tryCatch(pred_rows(f, nmod, de), error = function(err) NULL)
        if (is.null(pr)) next
        preds[[e]][[length(preds[[e]]) + 1]] <- data.frame(
          mode = mode, spec = sp$name, stack = sp$stack, model = m, fold = fold,
          key = seq_len(nrow(de)), subject_id = as.character(de$subject_id), row_lm = de$row_lm,
          time = de$intub_to_event, status = de$outcome_60daydeath, h = de$h, pr,
          stringsAsFactors = FALSE)
      }
    }
  }
  list(preds = lapply(preds, dplyr::bind_rows), splits = dplyr::bind_rows(splits))
}

km_risk_h <- function(time, status, h) {
  if (!length(time)) return(NA_real_)
  sf <- survfit(Surv(time, status) ~ 1)
  1 - c(1, sf$surv)[findInterval(h, sf$time) + 1]
}

ipcw_brier <- function(time, st, h, risk) {
  ok <- !is.na(risk); if (sum(ok) < 5) return(NA_real_)
  time <- time[ok]; st <- st[ok]; h <- h[ok]; risk <- risk[ok]
  cens <- survfit(Surv(time, 1 - st) ~ 1)
  G <- function(t) pmax(c(1, cens$surv)[findInterval(t, cens$time) + 1], 1e-3)
  ev <- st == 1 & time <= h
  alive <- !ev & time >= h
  w <- ifelse(ev, 1 / G(time - 1e-8), ifelse(alive, 1 / G(h - 1e-8), 0))
  mean(w * (as.integer(ev) - risk)^2)
}

calib_err <- function(P) {
  g <- split(seq_len(nrow(P)), list(P$tier, P$row_lm), drop = TRUE)
  if (!length(g)) return(NA_real_)
  e <- vapply(g, function(ix) abs(mean(P$risk[ix], na.rm = TRUE) - km_risk_h(P$time[ix], P$status[ix], P$h[ix][1])), numeric(1))
  n <- vapply(g, length, numeric(1))
  stats::weighted.mean(e, n, na.rm = TRUE)
}

metrics_one <- function(P, single_fit, is_ref) {
  ok <- !is.na(P$risk)
  cidx <- if (length(unique(P$risk[ok])) > 1)
    tryCatch(survival::concordance(Surv(P$time[ok], P$status[ok]) ~ P$risk[ok], reverse = TRUE)$concordance,
             error = function(e) NA_real_) else 0.5
  data.frame(
    n = nrow(P), events = sum(P$status),
    lr_tier = unname(logrank_per_df(P$time, P$status, P$tier)[["chisq_per_df"]]),
    lr_leaf = if (single_fit) unname(logrank_per_df(P$time, P$status, P$leaf)[["chisq_per_df"]]) else NA_real_,
    idi     = if (is_ref) NA_real_ else calc_idi(P$risk_ref, P$risk, P$status),
    cindex  = cidx,
    brier   = ipcw_brier(P$time, P$status, P$h, P$risk),
    calib   = calib_err(P))
}

# Metrics for every mode/spec/model; stacks also within each landmark
evaluate_preds <- function(PR, single_fit) {
  if (is.null(PR) || !nrow(PR)) return(NULL)
  ref <- PR[PR$model == REF_MODEL, c("mode", "spec", "fold", "key", "risk")]
  names(ref)[5] <- "risk_ref"
  PR <- merge(PR, ref, by = c("mode", "spec", "fold", "key"), all.x = TRUE)
  out <- list()
  for (gk in split(seq_len(nrow(PR)), list(PR$mode, PR$spec, PR$model), drop = TRUE)) {
    P <- PR[gk, , drop = FALSE]
    subsets <- list(all = seq_len(nrow(P)))
    if (isTRUE(P$stack[1])) for (l in sort(unique(P$row_lm))) subsets[[paste0("LM_", l)]] <- which(P$row_lm == l)
    for (sn in names(subsets)) {
      Q <- P[subsets[[sn]], , drop = FALSE]
      if (nrow(Q) < 5 || sum(Q$status) < 2) next
      out[[length(out) + 1]] <- cbind(
        data.frame(mode = P$mode[1], spec = P$spec[1], eval_lm = sn, model = P$model[1], stringsAsFactors = FALSE),
        metrics_one(Q, single_fit, P$model[1] == REF_MODEL))
    }
  }
  dplyr::bind_rows(out)
}

tag <- function(x, v) if (is.null(x) || !nrow(x)) NULL else cbind(eval_set = v, x, stringsAsFactors = FALSE)

fold_mean <- function(PR) {
  per <- dplyr::bind_rows(lapply(split(PR, PR$fold), function(x) evaluate_preds(x, TRUE)))
  if (is.null(per) || !nrow(per)) return(NULL)
  per %>%
    dplyr::group_by(mode, spec, eval_lm, model) %>%
    dplyr::summarise(n = sum(n), events = sum(events),
                     dplyr::across(c(lr_tier, lr_leaf, idi, cindex, brier, calib), ~ mean(.x, na.rm = TRUE)),
                     .groups = "drop") %>%
    as.data.frame()
}

# ------------------------------------------------------------------------------
# JOBS
# ------------------------------------------------------------------------------
make_folds <- function(strata, k, seed) {
  set.seed(seed)
  f <- integer(length(strata))
  for (s in unique(strata)) { ix <- which(strata == s); f[ix] <- sample(rep_len(seq_len(k), length(ix))) }
  f
}

build_jobs <- function() {
  # Order: every scheme for the first feature mode (primary results), then the
  # next feature mode. Within a mode: apparent, wave, cv, boot.
  jobs <- list(); id <- 0
  add <- function(j) { id <<- id + 1; j$id <- id; jobs[[id]] <<- j }
  S <- VAL_SUBJ$subject_id
  fold_list <- lapply(seq_len(VAL_CV_REPEATS), function(r) split(S, make_folds(VAL_SUBJ$strat, VAL_CV_K, VAL_SEED + r)))
  draws <- lapply(seq_len(VAL_BOOT_B), function(b) {
    set.seed(VAL_SEED + 10000 + b)
    unlist(lapply(split(S, VAL_SUBJ$strat), function(s) s[sample.int(length(s), length(s), replace = TRUE)]))
  })
  for (fm in VAL_FEAT_MODES) {
    if ("apparent" %in% VAL_SCHEMES) add(list(scheme = "apparent", feat_mode = fm, rep = "all"))
    if ("wave" %in% VAL_SCHEMES) for (w in sort(unique(VAL_SUBJ$wave)))
      if (sum(VAL_SUBJ$wave == w) >= 10 && sum(VAL_SUBJ$wave != w) >= 30)
        add(list(scheme = "wave", feat_mode = fm, rep = paste0("test_", w), test = S[VAL_SUBJ$wave == w]))
    if ("cv" %in% VAL_SCHEMES) for (r in seq_len(VAL_CV_REPEATS))
      add(list(scheme = "cv", feat_mode = fm, rep = sprintf("r%02d", r), folds = fold_list[[r]]))
    if ("boot" %in% VAL_SCHEMES) for (b in seq_len(VAL_BOOT_B))
      add(list(scheme = "boot", feat_mode = fm, rep = sprintf("b%03d", b), draw = draws[[b]]))
  }
  jobs
}

ck_file <- function(j) file.path(VAL_CK_DIR, sprintf("%s_%s_%s.rds", j$scheme, j$feat_mode, j$rep))

run_val_job <- function(j) {
  ck <- ck_file(j)
  if (file.exists(ck)) return(invisible(NULL))
  # Lower CPU priority of parallel workers only (never the RStudio session itself)
  if (VAL_NICE > 0 && Sys.getpid() != VAL_MAIN_PID) try(tools::psnice(value = VAL_NICE), silent = TRUE)
  t0 <- Sys.time()
  S <- VAL_SUBJ$subject_id
  sl <- "SLOPE" %in% VAL_MODES
  build <- function(subj, feats = NULL) build_lm_union(subj, ALL_LMS, j$feat_mode, feats, sl, VAL_USE_MEFISTO)
  res <- tryCatch({
    if (j$scheme == "apparent") {
      sets <- build(S)
      fp <- fit_predict(sets, list(app = NULL))
      met <- tag(evaluate_preds(fp$preds$app, TRUE), "apparent")
      spl <- fp$splits
    } else if (j$scheme == "wave") {
      tr <- build(setdiff(S, j$test)); te <- build(j$test, tr$feats)
      fp <- fit_predict(tr, list(test = te))
      met <- tag(evaluate_preds(fp$preds$test, TRUE), "wave_test")
      spl <- fp$splits
    } else if (j$scheme == "cv") {
      P <- list(); spl <- list()
      for (k in seq_along(j$folds)) {
        tr <- build(setdiff(S, j$folds[[k]])); te <- build(j$folds[[k]], tr$feats)
        fp <- fit_predict(tr, list(test = te), fold = k)
        P[[k]] <- fp$preds$test; spl[[k]] <- fp$splits
      }
      P <- dplyr::bind_rows(P); spl <- dplyr::bind_rows(spl)
      met <- dplyr::bind_rows(tag(evaluate_preds(P, FALSE), "cv_pooled"),
                              tag(fold_mean(P), "cv_fold_mean"))
    } else if (j$scheme == "boot") {
      counts <- table(j$draw); uniq <- names(counts)
      tr  <- build(uniq)
      trx <- expand_sets(tr, setNames(as.integer(counts), uniq))
      orig <- build(S, tr$feats)
      fp <- fit_predict(trx, list(app = NULL, orig = orig))
      oob <- fp$preds$orig[!fp$preds$orig$subject_id %in% uniq, , drop = FALSE]
      met <- dplyr::bind_rows(tag(evaluate_preds(fp$preds$app, TRUE),  "boot_app"),
                              tag(evaluate_preds(fp$preds$orig, TRUE), "boot_orig"),
                              tag(evaluate_preds(oob, TRUE),           "boot_oob"))
      spl <- fp$splits
    }
    if (is.null(met) || !nrow(met)) stop("no metrics produced")
    list(metrics = cbind(scheme = j$scheme, feat_mode = j$feat_mode, rep = j$rep, met, stringsAsFactors = FALSE),
         splits  = if (!is.null(spl) && nrow(spl)) cbind(scheme = j$scheme, feat_mode = j$feat_mode, rep = j$rep, spl) else NULL)
  }, error = function(e) { vlog("JOB FAILED ", j$scheme, " ", j$feat_mode, " ", j$rep, ": ", conditionMessage(e)); NULL })
  if (is.null(res)) return(NULL)
  res$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(res, ck)
  vlog("done ", j$scheme, " ", j$feat_mode, " ", j$rep, " (", round(res$seconds), " s)")
  rm(res); gc(verbose = FALSE)
  invisible(NULL)   # results are read back from checkpoints; keeps worker memory low
}

# ------------------------------------------------------------------------------
# RUN
# ------------------------------------------------------------------------------
if (RUN_VALIDATION) {
  message("\n=== MODULE D: validation suite", if (VAL_SMOKE) " (SMOKE)", " ===")
  jobs <- build_jobs()
  if (VAL_AGGREGATE_ONLY) jobs <- Filter(function(j) file.exists(ck_file(j)), jobs)
  todo <- Filter(function(j) !file.exists(ck_file(j)), jobs)
  vlog(length(jobs), " jobs (", length(todo), " to run), ", VAL_WORKERS, " workers",
       if (!is.na(ram_gb)) paste0(" (", round(ram_gb), " GB RAM)") else "", ", checkpoints in ", VAL_CK_DIR)
  
  if (length(todo)) {
    ran <- FALSE
    if (VAL_WORKERS > 1 && requireNamespace("future.apply", quietly = TRUE)) {
      # Forking is avoided on macOS: a session that has loaded Python (MEFISTO via
      # reticulate) can crash forked workers there.
      use_fork <- switch(VAL_PLAN, multicore = TRUE, multisession = FALSE,
                         future::supportsMulticore() && Sys.info()[["sysname"]] != "Darwin")
      if (use_fork) future::plan(future::multicore, workers = VAL_WORKERS)
      else future::plan(future::multisession, workers = VAL_WORKERS)
      vlog("parallel backend: ", if (use_fork) "multicore (forked)" else "multisession")
      ran <- tryCatch({
        future.apply::future_lapply(todo, run_val_job, future.seed = TRUE,
                                    future.packages = c("survival", "rpart", "dplyr", "tidyr", "tibble"), future.scheduling = Inf)
        TRUE
      }, error = function(e) { vlog("parallel run failed (", conditionMessage(e), "); continuing sequentially"); FALSE },
      finally = future::plan(future::sequential))   # shuts workers down, also on Esc
    }
    if (!ran) invisible(lapply(todo, function(j) { run_val_job(j); NULL }))
  }
  
  results <- Filter(Negate(is.null), lapply(jobs, function(j) if (file.exists(ck_file(j))) readRDS(ck_file(j))))
  if (!length(results)) stop("No validation jobs finished; see ", VAL_LOG)
  pfx <- if (VAL_SMOKE) "D_SMOKE_" else "D_"
  
  M <- dplyr::bind_rows(lapply(results, `[[`, "metrics"))
  timing <- data.frame(job = vapply(results, function(r) paste(r$metrics$scheme[1], r$metrics$feat_mode[1], r$metrics$rep[1]), ""),
                       seconds = vapply(results, `[[`, numeric(1), "seconds"))
  save_out(timing, paste0(pfx, "job_timing.csv"), "internal", "Seconds per validation job")
  
  # Long format with paired differences against the clinical only tree
  mcols <- c("lr_tier", "lr_leaf", "idi", "cindex", "brier", "calib")
  ids   <- c("scheme", "feat_mode", "rep", "eval_set", "mode", "spec", "eval_lm")
  ref   <- M[M$model == REF_MODEL, c(ids, mcols)]
  D <- merge(M[M$model != REF_MODEL, c(ids, "model", mcols)], ref, by = ids, suffixes = c("", "_ref"))
  for (m in setdiff(mcols, "idi")) D[[paste0("d_", m)]] <- D[[m]] - D[[paste0(m, "_ref")]]
  L <- dplyr::bind_rows(
    tidyr::pivot_longer(M[, c(ids, "model", "n", "events", mcols)], dplyr::all_of(mcols), names_to = "metric"),
    tidyr::pivot_longer(D[, c(ids, "model", paste0("d_", setdiff(mcols, "idi")))],
                        dplyr::starts_with("d_"), names_to = "metric"))
  L <- L[!is.na(L$value), , drop = FALSE]
  save_out(L, paste0(pfx, "metrics_long.csv"), "R1 (3); R2 Majors 1 to 3",
           "Every metric from every validation job; d_ = challenger minus clinical only")
  
  q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
  gkeys <- c("feat_mode", "mode", "spec", "eval_lm", "model", "metric")
  
  # CV: distribution across repeats
  cvs <- L %>% dplyr::filter(scheme == "cv") %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(c("eval_set", gkeys)))) %>%
    dplyr::summarise(repeats = dplyr::n(), mean = mean(value), sd = stats::sd(value),
                     lo = q(value, .025), hi = q(value, .975),
                     prop_gt0 = mean(value > 0), .groups = "drop")
  save_out(cvs, paste0(pfx, "cv_summary.csv"), "R1 (3); R1 (4); R2 Majors 1 to 3; R4 optimism",
           "Repeated CV: mean, SD and 2.5 to 97.5 percentiles across repeats; prop_gt0 = share of repeats with value above 0")
  
  # Bootstrap: Harrell optimism and .632
  app <- L %>% dplyr::filter(scheme == "apparent") %>% dplyr::select(dplyr::all_of(gkeys), apparent = value)
  bt  <- L %>% dplyr::filter(scheme == "boot") %>%
    dplyr::select(dplyr::all_of(c("rep", "eval_set", gkeys)), value) %>%
    tidyr::pivot_wider(names_from = eval_set, values_from = value)
  for (cn in c("boot_app", "boot_orig", "boot_oob")) if (!cn %in% names(bt)) bt[[cn]] <- NA_real_
  bts <- bt %>% dplyr::group_by(dplyr::across(dplyr::all_of(gkeys))) %>%
    dplyr::summarise(B = sum(!is.na(boot_app) & !is.na(boot_orig)),
                     optimism = mean(boot_app - boot_orig, na.rm = TRUE),
                     oob_mean = mean(boot_oob, na.rm = TRUE),
                     orig_lo = q(boot_orig, .025), orig_hi = q(boot_orig, .975), .groups = "drop") %>%
    dplyr::left_join(app, by = gkeys) %>%
    dplyr::mutate(corrected = apparent - optimism, est_632 = 0.368 * apparent + 0.632 * oob_mean)
  save_out(bts, paste0(pfx, "boot_summary.csv"), "R1 (3); R2 Major 1 (TRIPOD internal validation)",
           "Apparent, Harrell optimism, optimism corrected, and .632 estimates")
  
  # Leave one wave out
  wv <- L %>% dplyr::filter(scheme == "wave") %>%
    dplyr::select(dplyr::all_of(c("rep", gkeys)), value) %>%
    tidyr::pivot_wider(names_from = rep, values_from = value)
  save_out(wv, paste0(pfx, "wave_summary.csv"), "R3 generalizability; R2 Major 1 (external)",
           "Internal external validation: trained on other waves, tested on the named wave")
  
  # Headline: overall rows, key metrics
  hm <- c("idi", "d_cindex", "d_lr_tier", "d_brier", "cindex", "lr_tier")
  head_cv <- cvs %>% dplyr::filter(eval_set == "cv_pooled", eval_lm == "all", metric %in% hm) %>%
    dplyr::transmute(feat_mode, mode, spec, model, metric,
                     cv_pooled = sprintf("%.3f [%.3f, %.3f]", mean, lo, hi), cv_prop_gt0 = round(prop_gt0, 2))
  head_bt <- bts %>% dplyr::filter(eval_lm == "all", metric %in% hm) %>%
    dplyr::transmute(feat_mode, mode, spec, model, metric, apparent = round(apparent, 3),
                     boot_corrected = round(corrected, 3), boot_632 = round(est_632, 3))
  headline <- dplyr::full_join(head_bt, head_cv, by = c("feat_mode", "mode", "spec", "model", "metric"))
  if (nrow(wv)) {
    wcols <- setdiff(names(wv), gkeys)
    head_wv <- wv %>% dplyr::filter(eval_lm == "all", metric %in% hm) %>%
      dplyr::select(feat_mode, mode, spec, model, metric, dplyr::all_of(wcols)) %>%
      dplyr::rename_with(~ paste0("wave_", .x), dplyr::all_of(wcols))
    headline <- dplyr::left_join(headline, head_wv, by = c("feat_mode", "mode", "spec", "model", "metric"))
  }
  headline <- headline %>% dplyr::arrange(metric, feat_mode, mode, spec, model)
  save_out(headline, paste0(pfx, "headline.csv"), "R1 (3); R1 (4); R2 Majors 1 to 3; R3",
           "Key metrics per spec: apparent, bootstrap corrected, .632, pooled CV [95% range], and per wave")
  
  # Selection frequency across refits
  SP <- dplyr::bind_rows(lapply(results, `[[`, "splits"))
  if (!is.null(SP) && nrow(SP)) {
    SP$fit_id <- paste(SP$scheme, SP$rep, SP$fold)
    sel <- SP %>%
      dplyr::filter(scheme %in% c("cv", "boot")) %>%
      dplyr::mutate(var = strsplit(split_vars, " > ", fixed = TRUE)) %>%
      tidyr::unnest(var) %>%
      dplyr::filter(var != "") %>%
      dplyr::distinct(scheme, feat_mode, mode, spec, model, fit_id, var) %>%
      dplyr::group_by(scheme, feat_mode, mode, spec, model) %>%
      dplyr::mutate(n_fits = dplyr::n_distinct(fit_id)) %>%
      dplyr::group_by(scheme, feat_mode, mode, spec, model, var, n_fits) %>%
      dplyr::summarise(times_selected = dplyr::n(), .groups = "drop") %>%
      dplyr::mutate(freq = round(times_selected / n_fits, 3),
                    is_omics = is_omics_var(sub("_slope$", "", var)) & var != "lm_day") %>%
      dplyr::arrange(scheme, feat_mode, mode, spec, model, dplyr::desc(freq))
    save_out(sel, paste0(pfx, "selection_frequency.csv"), "R1 (2); R2 additional (bootstrap stability)",
             "Share of refits (CV folds, bootstrap samples) in which each variable is a split")
  }
  
  write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
  vlog("Validation summaries written (", length(results), " of ", length(jobs), " jobs).")
}