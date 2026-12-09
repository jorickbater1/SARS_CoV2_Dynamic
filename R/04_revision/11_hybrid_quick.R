# Hybrid feature set: a priori features plus top-k data-driven features.

HY_K <- c(0, 25, 100); HY_OUTER_K <- 3; HY_REPEATS <- 1:2; HY_INNER_K <- 3; HY_LMS <- c(7, 14, 21)
if (exists("HY_OVERRIDES")) for (nm in names(HY_OVERRIDES)) assign(nm, HY_OVERRIDES[[nm]])

N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = paste0("LM_", HY_LMS))
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)
VAL_MODELS <- c("clinonly4", "parallel", "staged")

HY_CK  <- file.path(OUT_DIR, "hybrid_ck"); dir.create(HY_CK, recursive = TRUE, showWarnings = FALSE)
HY_LOG <- file.path(OUT_DIR, "hybrid_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = HY_LOG, append = TRUE); message(msg)
}

# ---- feature sets --------------------------------------------------------------
DOM_T <- intersect(domain_taxa_all, rownames(microbiome_matrix_bin))
DOM_G <- intersect(domain_genes_all, rownames(transcriptome_matrix))
keep_subj <- function(m, s) m[, sub("_.*", "", colnames(m)) %in% s, drop = FALSE]

# Between-subject variance ranking on training patients, per landmark (computed once per training set)
bsv_rank <- function(train) {
  mb <- keep_subj(microbiome_matrix_clr, train); tx <- keep_subj(transcriptome_matrix, train)
  setNames(lapply(HY_LMS, function(tt) {
    vm <- calc_between_subj_var_mat(mb, tt); vt <- calc_between_subj_var_mat(tx, tt)
    list(taxa = setdiff(names(sort(vm[!is.na(vm)], decreasing = TRUE)), DOM_T),
         genes = setdiff(names(sort(vt[!is.na(vt)], decreasing = TRUE)), DOM_G))
  }), paste0("LM_", HY_LMS))
}
feats_k <- function(rank, k_by_lm) setNames(lapply(names(rank), function(lm) {
  k <- k_by_lm[[lm]]
  list(taxa = unique(c(DOM_T, head(rank[[lm]]$taxa, k))), genes = unique(c(DOM_G, head(rank[[lm]]$genes, k))))
}), names(rank))

fit_eval <- function(train, test, feats, fold = 1L) {
  tr <- build_lm_union(train, HY_LMS, "bsv_apriori", feats, slopes = FALSE)
  te <- build_lm_union(test,  HY_LMS, "bsv_apriori", feats, slopes = FALSE)
  fit_predict(tr, list(test = te), fold = fold)$preds$test
}

# Inner CV: choose k per landmark on the training patients only
choose_k <- function(train, seed) {
  strat <- VAL_SUBJ$strat[match(train, VAL_SUBJ$subject_id)]
  fid <- make_folds(strat, HY_INNER_K, seed)
  res <- list()
  for (k in HY_K) {
    P <- list()
    for (f in seq_len(HY_INNER_K)) {
      itest <- train[fid == f]; itrain <- setdiff(train, itest)
      rk <- bsv_rank(itrain)
      P[[f]] <- fit_eval(itrain, itest, feats_k(rk, setNames(as.list(rep(k, length(HY_LMS))), names(rk))), f)
    }
    m <- tryCatch(eval_with_ref(dplyr::bind_rows(P), "clinonly4"), error = function(e) NULL)
    if (is.null(m) || !nrow(m)) next
    m <- m[m$model == "staged" & m$eval_lm == "all", c("spec", "idi")]
    if (nrow(m)) res[[length(res) + 1]] <- cbind(k = k, m)
  }
  res <- dplyr::bind_rows(res)
  setNames(lapply(paste0("LM_", HY_LMS), function(lm) {
    x <- res[res$spec == lm & is.finite(res$idi), ]
    if (!nrow(x)) 0 else x$k[which(x$idi == max(x$idi))[1]]      # HY_K is ascending, so ties -> smaller k
  }), paste0("LM_", HY_LMS))
}

relabel <- function(p, suffix) { p <- p[p$model != "clinonly4", ]; p$model <- paste0(p$model, "_", suffix); p }

run_split <- function(train, test, fold, seed) {
  kk <- choose_k(train, seed)
  rk <- bsv_rank(train)
  ph <- fit_eval(train, test, feats_k(rk, kk), fold)
  p0 <- fit_eval(train, test, feats_k(rk, lapply(kk, function(x) 0)), fold)
  list(P = dplyr::bind_rows(ph[ph$model == "clinonly4", ], relabel(ph, "hybrid"), relabel(p0, "apriori")),
       K = data.frame(landmark = names(kk), k = unlist(kk)))
}

# ---- A: nested CV ----------------------------------------------------------------
job_cv <- function(r) {
  ck <- file.path(HY_CK, sprintf("cv_k%d_r%02d.rds", HY_OUTER_K, r))
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  fid <- make_folds(VAL_SUBJ$strat, HY_OUTER_K, VAL_SEED + r)
  P <- list(); K <- list()
  for (f in seq_len(HY_OUTER_K)) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    s <- run_split(train, test, f, VAL_SEED + 100 * r + f)
    P[[f]] <- s$P; K[[f]] <- cbind(design = "cv", rep = r, fold = f, s$K)
    nlog("  cv rep ", r, " fold ", f, " done; k = ", paste(s$K$landmark, s$K$k, sep = ":", collapse = " "))
    gc(verbose = FALSE)
  }
  met <- eval_with_ref(dplyr::bind_rows(P), "clinonly4")
  saveRDS(list(metrics = cbind(design = "cv", rep = as.character(r), met), k = dplyr::bind_rows(K)), ck)
  nlog("cv repeat ", r, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}

# ---- B: temporal holdout (wave 1 -> wave 2) ---------------------------------------
job_temporal <- function() {
  ck <- file.path(HY_CK, "temporal.rds")
  if (file.exists(ck)) return(invisible(NULL))
  is_w1 <- grepl("^(1|first|one|wave 1|wave1|w1)$", tolower(trimws(VAL_SUBJ$wave)))
  train <- VAL_SUBJ$subject_id[is_w1]
  test  <- VAL_SUBJ$subject_id[!is_w1 & !is.na(VAL_SUBJ$wave) & nzchar(VAL_SUBJ$wave)]
  nlog("temporal: train wave 1 n=", length(train), ", test wave 2 n=", length(test))
  if (length(train) < 30 || length(test) < 20) { nlog("temporal skipped: wave labels not recognised"); return(invisible(NULL)) }
  s <- run_split(train, test, 1L, VAL_SEED + 999)
  met <- eval_with_ref(s$P, "clinonly4")
  saveRDS(list(metrics = cbind(design = "temporal", rep = "w1_to_w2", met), k = cbind(design = "temporal", rep = 0, fold = 1, s$K)), ck)
  nlog("temporal done; k = ", paste(s$K$landmark, s$K$k, sep = ":", collapse = " "))
}

nlog("Hybrid quick run start (k grid: ", paste(HY_K, collapse = ", "), ")")
tryCatch(job_temporal(), error = function(e) nlog("FAILED temporal: ", conditionMessage(e)))
for (r in HY_REPEATS) tryCatch(job_cv(r), error = function(e) nlog("FAILED cv repeat ", r, ": ", conditionMessage(e)))

# ---- summaries ---------------------------------------------------------------------
R <- lapply(list.files(HY_CK, "\\.rds$", full.names = TRUE), readRDS)
L <- dplyr::bind_rows(lapply(R, `[[`, "metrics"))
if (nrow(L)) {
  ids <- c("design", "rep", "spec", "eval_lm")
  refm <- L %>% dplyr::filter(model == "clinonly4") %>% dplyr::select(dplyr::all_of(ids), cindex_ref = cindex, lr_tier_ref = lr_tier, brier_ref = brier)
  L <- L %>% dplyr::left_join(refm, by = ids) %>%
    dplyr::mutate(d_cindex = cindex - cindex_ref, d_lr_tier = lr_tier - lr_tier_ref, d_brier = brier - brier_ref)
  save_out(L, "H_hybrid_long.csv", "R1 (3), (4); R2 Majors 1 to 3", "Domain-anchored hybrid (k tuned in fold) vs a priori only vs clinical tree, per run")
  S <- L %>% dplyr::filter(eval_lm == "all") %>%
    tidyr::pivot_longer(c(idi, lr_tier, d_lr_tier, cindex, d_cindex, brier, d_brier), names_to = "metric") %>%
    dplyr::group_by(design, spec, model, metric) %>%
    dplyr::summarise(runs = sum(!is.na(value)), n = round(mean(n)), events = round(mean(events)),
                     mean = mean(value, na.rm = TRUE), positive = sum(value > 0, na.rm = TRUE),
                     min = suppressWarnings(min(value, na.rm = TRUE)), max = suppressWarnings(max(value, na.rm = TRUE)), .groups = "drop")
  save_out(S, "H_hybrid_summary.csv", "R1 (3), (4); R2 Majors 1 to 3", "Mean, repeats with gain > 0, min, max; primary = idi, d_lr_tier")
}
K <- dplyr::bind_rows(lapply(R, `[[`, "k"))
if (nrow(K)) save_out(K, "H_k_chosen.csv", "hybrid pipeline", "Number of data-driven features per block chosen by inner CV")
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Hybrid quick run finished.")
