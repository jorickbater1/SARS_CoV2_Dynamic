# Data-driven feature selection at the taxon and gene level.

DD_M <- c(0, 50); DD_K <- 3; DD_REPEATS <- 1:2; DD_INNER_K <- 3; DD_LMS <- c(7, 14, 21); DD_TOP <- 500
if (exists("DD_OVERRIDES")) for (nm in names(DD_OVERRIDES)) assign(nm, DD_OVERRIDES[[nm]])

N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = paste0("LM_", DD_LMS))
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)
VAL_MODELS <- c("clinonly4", "parallel", "staged")
if (!exists("run_mefisto_select")) stop("source Reduced_Long_Update_v18.R first")

DD_CK  <- file.path(OUT_DIR, "dd_ck"); dir.create(DD_CK, recursive = TRUE, showWarnings = FALSE)
DD_LOG <- file.path(OUT_DIR, "dd_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = DD_LOG, append = TRUE); message(msg)
}

DOM_T <- intersect(domain_taxa_all, rownames(microbiome_matrix_bin))
DOM_G <- intersect(domain_genes_all, rownames(transcriptome_matrix))
keep_subj <- function(m, s) m[, sub("_.*", "", colnames(m)) %in% s, drop = FALSE]
ct <- function(m) as.numeric(sub(".*_", "", colnames(m)))
LMN <- paste0("LM_", DD_LMS)

# Data-driven rankings on training patients only: MEFISTO (ordered selection) and BSV (ordered)
dd_rank <- function(train) {
  mb <- keep_subj(microbiome_matrix_clr, train); tx <- keep_subj(transcriptome_matrix, train)
  setNames(lapply(DD_LMS, function(tt) {
    s <- intersect(colnames(mb)[ct(mb) <= tt], colnames(tx)[ct(tx) <= tt])
    mef <- NULL
    if (length(s) >= 3) invisible(utils::capture.output(
      mef <- tryCatch(run_mefisto_select(mb, tx, s, character(0), character(0), paste0("LM_", tt)), error = function(e) NULL)))
    if (is.null(mef)) mef <- list(taxa = character(0), genes = character(0))
    vm <- calc_between_subj_var_mat(mb, tt); vt <- calc_between_subj_var_mat(tx, tt)
    list(mef_taxa = mef$taxa, mef_genes = mef$genes,
         bsv_taxa = names(sort(vm[!is.na(vm)], decreasing = TRUE)),
         bsv_genes = names(sort(vt[!is.na(vt)], decreasing = TRUE)),
         mef_ok = length(mef$taxa) > 0)
  }), LMN)
}
feats_apriori <- function() setNames(lapply(LMN, function(lm) list(taxa = DOM_T, genes = DOM_G)), LMN)
feats_refined <- function(rk) setNames(lapply(LMN, function(lm) { x <- rk[[lm]]
  list(taxa  = intersect(DOM_T, union(head(x$mef_taxa, DD_TOP),  head(x$bsv_taxa, DD_TOP))),
       genes = intersect(DOM_G, union(head(x$mef_genes, DD_TOP), head(x$bsv_genes, DD_TOP)))) }), LMN)
feats_gated <- function(rk, m_by_lm) setNames(lapply(LMN, function(lm) { x <- rk[[lm]]; m <- m_by_lm[[lm]]
  list(taxa  = unique(c(DOM_T, head(setdiff(x$mef_taxa, DOM_T), m))),
       genes = unique(c(DOM_G, head(setdiff(x$mef_genes, DOM_G), m)))) }), LMN)

fit_eval <- function(train, test, feats, fold = 1L) {
  tr <- build_lm_union(train, DD_LMS, "bsv_apriori", feats, slopes = FALSE)
  te <- build_lm_union(test,  DD_LMS, "bsv_apriori", feats, slopes = FALSE)
  fit_predict(tr, list(test = te), fold = fold)$preds$test
}
relabel <- function(p, suffix) { p <- p[p$model != "clinonly4", ]; p$model <- paste0(p$model, "_", suffix); p }

choose_m <- function(train, seed) {
  strat <- VAL_SUBJ$strat[match(train, VAL_SUBJ$subject_id)]
  fid <- make_folds(strat, DD_INNER_K, seed)
  P <- setNames(vector("list", length(DD_M)), DD_M)
  for (f in seq_len(DD_INNER_K)) {
    itest <- train[fid == f]; itrain <- setdiff(train, itest)
    rk <- dd_rank(itrain)                                    # MEFISTO once per inner training set
    for (m in DD_M) P[[as.character(m)]][[f]] <- fit_eval(itrain, itest, feats_gated(rk, setNames(as.list(rep(m, length(LMN))), LMN)), f)
  }
  res <- dplyr::bind_rows(lapply(DD_M, function(m) {
    e <- tryCatch(eval_with_ref(dplyr::bind_rows(P[[as.character(m)]]), "clinonly4"), error = function(e) NULL)
    if (is.null(e) || !nrow(e)) return(NULL)
    e <- e[e$model == "staged" & e$eval_lm == "all", c("spec", "idi")]; if (nrow(e)) cbind(m = m, e) else NULL
  }))
  setNames(lapply(LMN, function(lm) {
    x <- res[res$spec == lm & is.finite(res$idi), ]
    if (!nrow(x)) 0 else x$m[which(x$idi == max(x$idi))[1]]
  }), LMN)
}

job_dd <- function(r) {
  ck <- file.path(DD_CK, sprintf("k%d_r%02d.rds", DD_K, r))
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  fid <- make_folds(VAL_SUBJ$strat, DD_K, VAL_SEED + r)
  P <- list(); SZ <- list()
  for (f in seq_len(DD_K)) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    rk <- dd_rank(train)
    mm <- choose_m(train, VAL_SEED + 100 * r + f)
    fr <- feats_refined(rk); fg <- feats_gated(rk, mm)
    pa <- fit_eval(train, test, feats_apriori(), f)
    P[[length(P) + 1]] <- pa[pa$model == "clinonly4", ]
    P[[length(P) + 1]] <- relabel(pa, "apriori")
    P[[length(P) + 1]] <- relabel(fit_eval(train, test, fr, f), "refined")
    P[[length(P) + 1]] <- relabel(fit_eval(train, test, fg, f), "gated")
    for (lm in LMN) SZ[[length(SZ) + 1]] <- data.frame(rep = r, fold = f, landmark = lm, mefisto_ok = rk[[lm]]$mef_ok,
      apriori_taxa = length(DOM_T), apriori_genes = length(DOM_G),
      refined_taxa = length(fr[[lm]]$taxa), refined_genes = length(fr[[lm]]$genes),
      gated_m = mm[[lm]], gated_taxa = length(fg[[lm]]$taxa), gated_genes = length(fg[[lm]]$genes))
    nlog("  rep ", r, " fold ", f, " done; gated m = ", paste(LMN, unlist(mm), sep = ":", collapse = " "),
         "; refined taxa/genes = ", paste(sapply(fr, function(x) paste0(length(x$taxa), "/", length(x$genes))), collapse = " "))
    gc(verbose = FALSE)
  }
  met <- eval_with_ref(dplyr::bind_rows(P), "clinonly4")
  saveRDS(list(metrics = cbind(rep = r, met), sizes = dplyr::bind_rows(SZ)), ck)
  nlog("repeat ", r, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}

nlog("Data-driven screen start (m grid: ", paste(DD_M, collapse = ", "), ")")
for (r in DD_REPEATS) tryCatch(job_dd(r), error = function(e) nlog("FAILED repeat ", r, ": ", conditionMessage(e)))

R <- lapply(list.files(DD_CK, "\\.rds$", full.names = TRUE), readRDS)
L <- dplyr::bind_rows(lapply(R, `[[`, "metrics"))
if (nrow(L)) {
  ids <- c("rep", "spec", "eval_lm")
  refm <- L %>% dplyr::filter(model == "clinonly4") %>% dplyr::select(dplyr::all_of(ids), cindex_ref = cindex, lr_tier_ref = lr_tier, brier_ref = brier)
  L <- L %>% dplyr::left_join(refm, by = ids) %>%
    dplyr::mutate(d_cindex = cindex - cindex_ref, d_lr_tier = lr_tier - lr_tier_ref, d_brier = brier - brier_ref)
  save_out(L, "DD_long.csv", "R1 (3), (4); data-driven arm", "A priori vs refined (option 2) vs gated (option 3), per repeat")
  S <- L %>% dplyr::filter(eval_lm == "all") %>%
    tidyr::pivot_longer(c(idi, lr_tier, d_lr_tier, cindex, d_cindex, brier, d_brier), names_to = "metric") %>%
    dplyr::group_by(spec, model, metric) %>%
    dplyr::summarise(runs = sum(!is.na(value)), mean = mean(value, na.rm = TRUE), positive = sum(value > 0, na.rm = TRUE),
                     min = suppressWarnings(min(value, na.rm = TRUE)), max = suppressWarnings(max(value, na.rm = TRUE)), .groups = "drop")
  save_out(S, "DD_summary.csv", "R1 (3), (4); data-driven arm", "Mean, repeats with gain > 0, min, max; primary = idi, d_lr_tier")
}
SZ <- dplyr::bind_rows(lapply(R, `[[`, "sizes"))
if (nrow(SZ)) save_out(SZ, "DD_feature_sizes.csv", "data-driven arm", "Feature counts per fold: a priori, refined, gated (m chosen)")
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Data-driven screen finished.")
