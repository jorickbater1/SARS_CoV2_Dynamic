# Out-of-fold evaluation of the final pipeline (nested cross validation).
# Sourced by 17 and 21.

N4_K_GRID   <- c(0, 25, 100)
N4_A_REPS   <- 1:5
N4_D_REPS   <- 1:10
N4_PERM_B   <- 40
N4_LMS      <- c(7, 14, 21)
N4_SPECS    <- c("LM_7", "LM_14", "LM_21", "S07_14_21")
N4_SEED     <- 4444
if (exists("N4_OVERRIDES")) for (nm in names(N4_OVERRIDES)) assign(nm, N4_OVERRIDES[[nm]])

N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = N4_SPECS)
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)
VAL_MODELS <- c("clinonly4", "parallel", "staged")
if (!exists("run_mefisto_select")) stop("source Reduced_Long_Update_v18.R first")

N4_CK  <- file.path(OUT_DIR, "night4_ck"); dir.create(N4_CK, recursive = TRUE, showWarnings = FALSE)
N4_LOG <- file.path(OUT_DIR, "night4_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = N4_LOG, append = TRUE); message(msg)
}
mins <- function(t0) round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)

# ---- feature sets ----------------------------------------------------------------
DOM_T <- intersect(domain_taxa_all, rownames(microbiome_matrix_bin))
DOM_G <- intersect(domain_genes_all, rownames(transcriptome_matrix))
LMN <- paste0("LM_", N4_LMS)
keep_subj <- function(m, s) m[, sub("_.*", "", colnames(m)) %in% s, drop = FALSE]
ctime <- function(m) as.numeric(sub(".*_", "", colnames(m)))

rank_train <- function(train, mef = FALSE) {
  mb <- keep_subj(microbiome_matrix_clr, train); tx <- keep_subj(transcriptome_matrix, train)
  setNames(lapply(N4_LMS, function(tt) {
    vm <- calc_between_subj_var_mat(mb, tt); vt <- calc_between_subj_var_mat(tx, tt)
    out <- list(bsv_taxa = setdiff(names(sort(vm[!is.na(vm)], decreasing = TRUE)), DOM_T),
                bsv_genes = setdiff(names(sort(vt[!is.na(vt)], decreasing = TRUE)), DOM_G),
                mef_taxa = character(0), mef_genes = character(0))
    if (mef) {
      s <- intersect(colnames(mb)[ctime(mb) <= tt], colnames(tx)[ctime(tx) <= tt])
      r <- NULL
      if (length(s) >= 3) invisible(utils::capture.output(
        r <- tryCatch(run_mefisto_select(mb, tx, s, character(0), character(0), paste0("LM_", tt)), error = function(e) NULL)))
      if (!is.null(r)) { out$mef_taxa <- setdiff(r$taxa, DOM_T); out$mef_genes <- setdiff(r$genes, DOM_G) }
    }
    out
  }), LMN)
}
f_apriori <- function() setNames(lapply(LMN, function(lm) list(taxa = DOM_T, genes = DOM_G)), LMN)
f_topk <- function(rk, k_by_lm, src = "bsv") setNames(lapply(LMN, function(lm) {
  x <- rk[[lm]]; k <- k_by_lm[[lm]]
  list(taxa  = unique(c(DOM_T, head(x[[paste0(src, "_taxa")]],  if (is.na(k)) length(DOM_T) else k))),
       genes = unique(c(DOM_G, head(x[[paste0(src, "_genes")]], if (is.na(k)) length(DOM_G) else k))))
}), LMN)
f_half <- function(rk, src) f_topk(rk, setNames(as.list(rep(NA, length(LMN))), LMN), src)   # NA = match a priori size

fit_eval <- function(train, test, feats, fold = 1L) {
  tr <- build_lm_union(train, N4_LMS, "bsv_apriori", feats, slopes = FALSE)
  te <- build_lm_union(test,  N4_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
  fit_predict(tr, list(test = te), fold = fold)$preds$test
}
relabel <- function(p, suffix) { p <- p[p$model != "clinonly4", ]; p$model <- paste0(p$model, "_", suffix); p }

choose_k <- function(train, seed) {
  strat <- VAL_SUBJ$strat[match(train, VAL_SUBJ$subject_id)]
  fid <- make_folds(strat, 3, seed)
  P <- setNames(vector("list", length(N4_K_GRID)), N4_K_GRID)
  for (f in 1:3) {
    itest <- train[fid == f]; itrain <- setdiff(train, itest); rk <- rank_train(itrain)
    for (k in N4_K_GRID) P[[as.character(k)]][[f]] <- fit_eval(itrain, itest, f_topk(rk, setNames(as.list(rep(k, length(LMN))), LMN)), f)
  }
  res <- dplyr::bind_rows(lapply(N4_K_GRID, function(k) {
    e <- tryCatch(eval_with_ref(dplyr::bind_rows(P[[as.character(k)]]), "clinonly4"), error = function(e) NULL)
    if (is.null(e) || !nrow(e)) return(NULL)
    e <- e[e$model == "staged" & e$eval_lm == "all", c("spec", "idi")]; if (nrow(e)) cbind(k = k, e) else NULL
  }))
  setNames(lapply(LMN, function(lm) { x <- res[res$spec == lm & is.finite(res$idi), ]
    if (!nrow(x)) 0 else x$k[which(x$idi == max(x$idi))[1]] }), LMN)
}

# One train/test split, chosen variants
run_split <- function(train, test, fold, seed, variants) {
  need_mef <- "half_mef" %in% variants
  rk <- rank_train(train, mef = need_mef)
  P <- list(); info <- list()
  pa <- fit_eval(train, test, f_apriori(), fold)
  P[[1]] <- pa[pa$model == "clinonly4", ]
  if ("apriori" %in% variants)  P[[length(P) + 1]] <- relabel(pa, "apriori")
  if ("half_bsv" %in% variants) P[[length(P) + 1]] <- relabel(fit_eval(train, test, f_half(rk, "bsv"), fold), "half_bsv")
  if ("half_mef" %in% variants && length(rk[[1]]$mef_taxa)) P[[length(P) + 1]] <- relabel(fit_eval(train, test, f_half(rk, "mef"), fold), "half_mef")
  if ("full" %in% variants)     P[[length(P) + 1]] <- relabel(fit_eval(train, test, NULL, fold), "full")
  if ("hybrid" %in% variants) {
    kk <- choose_k(train, seed)
    P[[length(P) + 1]] <- relabel(fit_eval(train, test, f_topk(rk, kk), fold), "hybrid")
    info$k <- data.frame(landmark = names(kk), k = unlist(kk))
  }
  info$mef_ok <- need_mef && length(rk[[1]]$mef_taxa) > 0
  list(P = dplyr::bind_rows(P), info = info)
}

# Pooled metrics plus fold-averaged metrics
metrics_both <- function(P) {
  pooled <- eval_with_ref(P, "clinonly4"); pooled$agg <- "pooled"
  fa <- dplyr::bind_rows(lapply(sort(unique(P$fold)), function(f) {
    e <- tryCatch(eval_with_ref(P[P$fold == f, ], "clinonly4"), error = function(e) NULL); if (is.null(e)) NULL else cbind(fold_id = f, e) }))
  if (nrow(fa)) {
    num <- intersect(c("idi", "lr_tier", "cindex", "brier", "calib", "n", "events"), names(fa))
    fa <- fa %>% dplyr::group_by(mode, spec, eval_lm, model) %>%
      dplyr::summarise(dplyr::across(dplyr::all_of(num), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
    fa$agg <- "fold_avg"
  }
  dplyr::bind_rows(pooled, fa)
}

ALL_VARIANTS <- c("hybrid", "half_bsv", "half_mef", "apriori", "full")
FIXED_VARIANTS <- c("apriori", "half_bsv", "full")

# ---- G: temporal holdout ---------------------------------------------------------
is_w1 <- grepl("^(1|first|one|wave 1|wave1|w1)$", tolower(trimws(VAL_SUBJ$wave)))
W1 <- VAL_SUBJ$subject_id[is_w1]
W2 <- VAL_SUBJ$subject_id[!is_w1 & !is.na(VAL_SUBJ$wave) & nzchar(VAL_SUBJ$wave)]
job_G <- function() {
  ck <- file.path(N4_CK, "G_temporal.rds"); if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  if (length(W1) < 30 || length(W2) < 20) { nlog("G skipped: wave labels"); return(invisible(NULL)) }
  s <- run_split(W1, W2, 1L, N4_SEED, ALL_VARIANTS)
  saveRDS(list(metrics = cbind(design = "temporal", rep = "w1_to_w2", eval_with_ref(s$P, "clinonly4")),
               P = cbind(design = "temporal", rep = "w1_to_w2", s$P),
               k = if (!is.null(s$info$k)) cbind(design = "temporal", rep = 0, fold = 1, s$info$k)), ck)
  nlog("G temporal done (", mins(t0), " min); k = ", paste(s$info$k$landmark, s$info$k$k, sep = ":", collapse = " "))
}

# ---- A: nested 5-fold CV, all variants -------------------------------------------
job_A <- function(r) {
  ck <- file.path(N4_CK, sprintf("A_cv5_r%02d.rds", r)); if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  fid <- make_folds(VAL_SUBJ$strat, 5, VAL_SEED + r)
  P <- list(); K <- list()
  for (f in 1:5) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    s <- run_split(train, test, f, N4_SEED + 100 * r + f, ALL_VARIANTS)
    P[[f]] <- s$P; K[[f]] <- cbind(design = "cv5", rep = r, fold = f, s$info$k)
    nlog("  A rep ", r, " fold ", f, " done; k = ", paste(s$info$k$landmark, s$info$k$k, sep = ":", collapse = " "),
         if (!s$info$mef_ok) "; MEFISTO unavailable" else "")
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  saveRDS(list(metrics = cbind(design = "cv5", rep = as.character(r), metrics_both(P)), P = cbind(design = "cv5", rep = r, P),
               k = dplyr::bind_rows(K)), ck)
  nlog("A repeat ", r, " done (", mins(t0), " min)")
}

# ---- D: repeated 3-fold CV, stratified by outcome x wave --------------------------
job_D <- function(r) {
  ck <- file.path(N4_CK, sprintf("D_cv3_r%02d.rds", r)); if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  fid <- make_folds(paste(VAL_SUBJ$strat, VAL_SUBJ$wave), 3, N4_SEED + 7 * r)
  P <- list()
  for (f in 1:3) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    P[[f]] <- run_split(train, test, f, N4_SEED, FIXED_VARIANTS)$P
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  m <- metrics_both(P)
  w2 <- tryCatch(eval_with_ref(P[P$subject_id %in% W2, ], "clinonly4"), error = function(e) NULL)
  if (!is.null(w2) && nrow(w2)) { w2$agg <- "pooled_wave2"; m <- dplyr::bind_rows(m, w2) }
  saveRDS(list(metrics = cbind(design = "cv3_strat", rep = as.character(r), m)), ck)
  nlog("D repeat ", r, " done (", mins(t0), " min)")
}

# ---- E: out-of-fold permutation test ----------------------------------------------
OM_ORIG <- list(bin = microbiome_matrix_bin, clr = microbiome_matrix_clr, tx = transcriptome_matrix)
permute_omics <- function(seed) {
  subj <- union(union(sub("_.*", "", colnames(OM_ORIG$bin)), sub("_.*", "", colnames(OM_ORIG$clr))), sub("_.*", "", colnames(OM_ORIG$tx)))
  set.seed(seed); map <- setNames(sample(subj), subj)
  rn <- function(m) { colnames(m) <- paste0(map[sub("_.*", "", colnames(m))], "_", sub(".*_", "", colnames(m))); m }
  microbiome_matrix_bin <<- rn(OM_ORIG$bin); microbiome_matrix_clr <<- rn(OM_ORIG$clr); transcriptome_matrix <<- rn(OM_ORIG$tx)
}
restore_omics <- function() {
  microbiome_matrix_bin <<- OM_ORIG$bin; microbiome_matrix_clr <<- OM_ORIG$clr; transcriptome_matrix <<- OM_ORIG$tx
}
perm_stats <- function(seed_perm) {
  if (!is.null(seed_perm)) permute_omics(seed_perm)
  on.exit(restore_omics())
  fid <- make_folds(VAL_SUBJ$strat, 3, VAL_SEED + 1)
  P <- list()
  for (f in 1:3) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    P[[f]] <- run_split(train, test, f, N4_SEED, c("apriori", "half_bsv"))$P
  }
  e <- eval_with_ref(dplyr::bind_rows(P), "clinonly4")
  e <- e[e$eval_lm == "all" & e$model %in% c("staged_apriori", "staged_half_bsv", "clinonly4"), ]
  ref <- e[e$model == "clinonly4", c("spec", "lr_tier")]; names(ref)[2] <- "lr_ref"
  e <- merge(e[e$model != "clinonly4", c("spec", "model", "idi", "lr_tier")], ref, by = "spec")
  data.frame(spec = e$spec, model = e$model, idi = e$idi, d_lr_tier = e$lr_tier - e$lr_ref)
}
job_E <- function() {
  t0 <- Sys.time()
  for (b in 0:N4_PERM_B) {
    ck <- file.path(N4_CK, sprintf("E_perm_%03d.rds", b)); if (file.exists(ck)) next
    st <- tryCatch(perm_stats(if (b == 0) NULL else N4_SEED + 1000 + b),
                   error = function(e) { restore_omics(); nlog("  E perm ", b, " failed: ", conditionMessage(e)); NULL })
    if (!is.null(st)) saveRDS(cbind(perm = b, st), ck)
    if (b %% 10 == 0) nlog("  E permutation ", b, "/", N4_PERM_B, " (", mins(t0), " min)")
  }
  nlog("E permutations done (", mins(t0), " min)")
}

# ==============================================================================
# QUEUE
# ==============================================================================
nlog("Night 4 start")
run_job <- function(label, f, ...) tryCatch(f(...), error = function(e) { restore_omics(); nlog("JOB FAILED ", label, ": ", conditionMessage(e)) })
run_job("G", job_G)
run_job("A1", job_A, N4_A_REPS[1])
for (r in N4_D_REPS) run_job(paste0("D", r), job_D, r)
run_job("E", job_E)
for (r in N4_A_REPS[-1]) run_job(paste0("A", r), job_A, r)

# ==============================================================================
# SUMMARIES
# ==============================================================================
q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
add_deltas <- function(L, ids) {
  refm <- L %>% dplyr::filter(model == "clinonly4") %>% dplyr::select(dplyr::all_of(ids), cindex_ref = cindex, lr_tier_ref = lr_tier, brier_ref = brier) %>%
    dplyr::distinct(dplyr::across(dplyr::all_of(ids)), .keep_all = TRUE)
  L %>% dplyr::left_join(refm, by = ids) %>% dplyr::mutate(d_cindex = cindex - cindex_ref, d_lr_tier = lr_tier - lr_tier_ref, d_brier = brier - brier_ref)
}
summ <- function(L, by) L %>% dplyr::filter(eval_lm == "all") %>%
  tidyr::pivot_longer(c(idi, lr_tier, d_lr_tier, cindex, d_cindex, brier, d_brier), names_to = "metric") %>%
  dplyr::group_by(dplyr::across(dplyr::all_of(c(by, "spec", "model", "metric")))) %>%
  dplyr::summarise(runs = sum(!is.na(value)), mean = mean(value, na.rm = TRUE), positive = sum(value > 0, na.rm = TRUE),
                   lo = q(value, .025), hi = q(value, .975), .groups = "drop")

fA <- list.files(N4_CK, "^A_cv5_r\\d+\\.rds$", full.names = TRUE); fD <- list.files(N4_CK, "^D_cv3_r\\d+\\.rds$", full.names = TRUE)
fG <- file.path(N4_CK, "G_temporal.rds")
RA <- lapply(fA, readRDS); RD <- lapply(fD, readRDS); RG <- if (file.exists(fG)) readRDS(fG) else NULL

LA <- dplyr::bind_rows(lapply(RA, `[[`, "metrics"))
if (nrow(LA)) {
  LA <- add_deltas(LA, c("design", "rep", "agg", "spec", "eval_lm"))
  save_out(LA, "N4_A_cv5_long.csv", "R1 (3), (4); R2 Majors 1 to 3", "Nested 5-fold CV, all pipeline variants, pooled and fold-averaged, per repeat")
  save_out(summ(LA, c("design", "agg")), "N4_A_cv5_summary.csv", "R1 (3), (4); R2 Majors 1 to 3",
           "Nested 5-fold CV: mean, repeats with gain > 0, 2.5 to 97.5 percentile; primary = idi, d_lr_tier")
}
LD <- dplyr::bind_rows(lapply(RD, `[[`, "metrics"))
if (nrow(LD)) {
  LD <- add_deltas(LD, c("design", "rep", "agg", "spec", "eval_lm"))
  save_out(summ(LD, c("design", "agg")), "N4_D_cv3_summary.csv", "R1 (3); R2 Major 1 (3-fold CV)",
           "Repeated 3-fold CV x 10, stratified by outcome x wave; pooled, fold-averaged, and wave 2 only")
}
if (!is.null(RG)) {
  LG <- add_deltas(RG$metrics, c("design", "rep", "spec", "eval_lm"))
  save_out(LG %>% dplyr::filter(eval_lm == "all"), "N4_G_temporal.csv", "R3 external validation; R1 (4)", "Wave 1 -> wave 2 holdout, all variants")
}
K <- dplyr::bind_rows(c(lapply(RA, `[[`, "k"), if (!is.null(RG)) list(RG$k)))
if (nrow(K)) save_out(K, "N4_k_chosen.csv", "hybrid pipeline", "Data-driven features per block chosen by inner CV (hybrid)")

# E: permutation p values (per landmark and max-statistic across landmarks x variants)
fE <- list.files(N4_CK, "^E_perm_\\d+\\.rds$", full.names = TRUE)
if (length(fE)) {
  E <- dplyr::bind_rows(lapply(fE, readRDS))
  obs <- E[E$perm == 0, ]; nul <- E[E$perm > 0, ]
  if (nrow(obs) && nrow(nul)) {
    pv <- dplyr::bind_rows(lapply(seq_len(nrow(obs)), function(i) {
      o <- obs[i, ]; n0 <- nul[nul$spec == o$spec & nul$model == o$model, ]
      data.frame(spec = o$spec, model = o$model, obs_idi = o$idi, null_mean_idi = mean(n0$idi, na.rm = TRUE),
                 p_idi = (1 + sum(n0$idi >= o$idi, na.rm = TRUE)) / (1 + sum(!is.na(n0$idi))),
                 obs_d_lr_tier = o$d_lr_tier, null_mean_d_lr = mean(n0$d_lr_tier, na.rm = TRUE),
                 p_d_lr_tier = (1 + sum(n0$d_lr_tier >= o$d_lr_tier, na.rm = TRUE)) / (1 + sum(!is.na(n0$d_lr_tier))),
                 n_perm = sum(!is.na(n0$idi)))
    }))
    mx <- nul %>% dplyr::filter(spec %in% LMN) %>% dplyr::group_by(perm) %>%
      dplyr::summarise(max_idi = max(idi, na.rm = TRUE), max_dlr = max(d_lr_tier, na.rm = TRUE), .groups = "drop")
    pv$p_idi_maxcorr <- sapply(pv$obs_idi, function(x) (1 + sum(mx$max_idi >= x)) / (1 + nrow(mx)))
    pv$p_dlr_maxcorr <- sapply(pv$obs_d_lr_tier, function(x) (1 + sum(mx$max_dlr >= x)) / (1 + nrow(mx)))
    save_out(pv, "N4_E_permutation.csv", "R1 (4); R2 Major 2",
             "Out-of-fold permutation test (omics shuffled across patients, full pipeline refit); max-corrected over landmarks x variants")
  }
}

# F: calibration by risk tier, pooled out-of-fold predictions (5-fold CV)
PA <- dplyr::bind_rows(lapply(RA, `[[`, "P"))
if (nrow(PA)) {
  km_at <- function(time, status, h) { if (length(time) < 3) return(NA_real_); sf <- survfit(Surv(time, status) ~ 1); 1 - c(1, sf$surv)[findInterval(h, sf$time) + 1] }
  CAL <- PA %>% dplyr::filter(spec %in% LMN) %>% dplyr::group_by(rep, spec, model) %>%
    dplyr::mutate(tier3 = dplyr::ntile(risk, 3)) %>% dplyr::group_by(spec, model, tier3) %>%
    dplyr::summarise(n = dplyr::n(), mean_pred = mean(risk, na.rm = TRUE), observed_km = km_at(time, status, h[1]), .groups = "drop")
  save_out(CAL, "N4_F_calibration_by_tier.csv", "R2 Major 1 (calibration)", "Mean predicted vs observed KM risk by tertile of out-of-fold risk, pooled over repeats")
}
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Night 4 finished.")
