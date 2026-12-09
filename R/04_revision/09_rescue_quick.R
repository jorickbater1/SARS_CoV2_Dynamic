# Variants of the omics stage on the same folds as 08.

R_K <- 3; R_REPEATS <- 1:2; R_LMS <- c(7, 14, 21); R_SMALL <- 100
if (exists("R_OVERRIDES")) for (nm in names(R_OVERRIDES)) assign(nm, R_OVERRIDES[[nm]])

N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = paste0("LM_", R_LMS))
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)
VAL_MODELS <- c("clinonly4", "parallel", "staged")
BUDGET0 <- VAL_FEAT_BUDGET

R_CK  <- file.path(OUT_DIR, "rescue_ck"); dir.create(R_CK, recursive = TRUE, showWarnings = FALSE)
R_LOG <- file.path(OUT_DIR, "rescue_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = R_LOG, append = TRUE); message(msg)
}

apriori_feats <- function(lms) setNames(lapply(lms, function(tt) list(
  taxa = intersect(domain_taxa_all, rownames(microbiome_matrix_bin)),
  genes = intersect(domain_genes_all, rownames(transcriptome_matrix)))), paste0("LM_", lms))

omic_cols <- function(tr, dtr, sp) {
  tr0 <- dtr[, setdiff(names(dtr), c("subject_id", "post_intub_daynum")), drop = FALSE]
  fl <- tr$feats[paste0("LM_", sp$lms)]
  pools <- get_pools(tr0, sp$name, "LOCF", feats = fl[[1]])
  intersect(pools$omic, own_omic_cols(fl, tr$colmap, "LOCF"))
}
clin_risk <- function(fp, set, sp) {
  x <- fp$preds[[set]]; x <- x[x$model == "clinonly4" & x$spec == sp$name, ]
  x[order(x$key), c("risk", "tier")]
}
rp_ctrl <- function(n, depth) rpart::rpart.control(maxdepth = depth, minbucket = max(8, round(0.1 * n)),
                                                   minsplit = max(16, round(0.2 * n)), cp = 0.02, xval = 0)
omic_df <- function(d, cols) { x <- d[, intersect(cols, names(d)), drop = FALSE]; for (v in setdiff(cols, names(x))) x[[v]] <- NA; x[, cols, drop = FALSE] }

# Omics split only inside the intermediate clinical tier
middle_preds <- function(dtr, dte, ctr, cte, cols) {
  tm <- tapply(ctr$risk, ctr$tier, mean); if (length(tm) < 3) return(NULL)
  mid <- names(sort(tm))[2]
  itr <- which(ctr$tier == mid); ite <- which(cte$tier == mid)
  rtr <- ctr$risk; rte <- cte$risk
  if (length(itr) < 20 || sum(dtr$outcome_60daydeath[itr]) < 4 || !length(cols)) return(list(tr = rtr, te = rte, split = "none"))
  d <- data.frame(intub_to_event = dtr$intub_to_event[itr], outcome_60daydeath = dtr$outcome_60daydeath[itr], omic_df(dtr[itr, ], cols), check.names = FALSE)
  f <- rpart::rpart(Surv(intub_to_event, outcome_60daydeath) ~ ., data = d, method = "exp", control = rp_ctrl(length(itr), 1))
  if (nrow(f$frame) < 3) return(list(tr = rtr, te = rte, split = "none"))
  ltr <- leaf_of(f, d)
  rtr[itr] <- km_by_group(d$intub_to_event, d$outcome_60daydeath, ltr, ltr, dtr$h[itr])
  if (length(ite)) {
    de <- omic_df(dte[ite, ], cols); lte <- leaf_of(f, de)
    rk <- km_by_group(d$intub_to_event, d$outcome_60daydeath, ltr, lte, dte$h[ite])
    rte[ite] <- ifelse(is.na(rk), rte[ite], rk)
  }
  list(tr = rtr, te = rte, split = as.character(f$frame$var[1]))
}

# Omics tree on residual risk after the clinical tree (clinical risk as offset)
offset_preds <- function(dtr, dte, ctr, cte, cols) {
  cl <- function(p) log(-log(1 - pmin(pmax(p, 1e-3), 1 - 1e-3)))
  otr <- cl(ctr$risk); ote <- cl(cte$risk)
  y <- Surv(pmax(dtr$intub_to_event, 1e-3), dtr$outcome_60daydeath)
  res <- residuals(coxph(y ~ offset(otr)), type = "martingale")
  if (!length(cols)) return(NULL)
  d <- data.frame(res = res, omic_df(dtr, cols), check.names = FALSE)
  f <- rpart::rpart(res ~ ., data = d, method = "anova", control = rp_ctrl(nrow(d), 2))
  if (nrow(f$frame) < 3) return(list(tr = ctr$risk, te = cte$risk, split = "none"))
  ltr <- factor(leaf_of(f, d)); lte <- factor(leaf_of(f, omic_df(dte, cols)), levels = levels(ltr))
  cf <- coxph(y ~ offset(otr) + ltr)
  b <- c(0, coef(cf)); b[!is.finite(b)] <- 0; names(b) <- levels(ltr)
  lp_tr <- otr + b[as.character(ltr)]
  lp_te <- ote + ifelse(is.na(lte), 0, b[as.character(lte)])
  list(tr = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, lp_tr, lp_tr, dtr$h),
       te = breslow_risk(dtr$intub_to_event, dtr$outcome_60daydeath, lp_tr, lp_te, dte$h),
       split = paste(unique(as.character(f$frame$var[f$frame$var != "<leaf>"])), collapse = ";"))
}

relabel <- function(p, suffix) { p <- p[p$model != "clinonly4", ]; p$model <- paste0(p$model, "_", suffix); p }

job_rescue <- function(r) {
  ck <- file.path(R_CK, sprintf("k%d_r%02d.rds", R_K, r))
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  fid <- make_folds(VAL_SUBJ$strat, R_K, VAL_SEED + r)
  P <- list(); SPL <- list()
  for (f in seq_len(R_K)) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    # full pipeline (also gives the clinonly4 reference and the inputs for middle / offset)
    VAL_FEAT_BUDGET <<- BUDGET0
    tr <- build_lm_union(train, R_LMS, "bsv_apriori", NULL, slopes = FALSE)
    te <- build_lm_union(test,  R_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
    fp <- fit_predict(tr, list(test = te, train = NULL), fold = f)
    P[[length(P) + 1]] <- fp$preds$test[fp$preds$test$model == "clinonly4", ]
    P[[length(P) + 1]] <- relabel(fp$preds$test, "full")
    for (sp in SPECS) {
      dtr <- spec_df(tr, sp, "LOCF"); dte <- spec_df(te, sp, "LOCF")
      if (is.null(dtr) || is.null(dte) || !nrow(dte)) next
      ctr <- clin_risk(fp, "train", sp); cte <- clin_risk(fp, "test", sp)
      if (nrow(ctr) != nrow(dtr) || nrow(cte) != nrow(dte)) next
      cols <- omic_cols(tr, dtr, sp)
      for (nm in c("middle", "offset")) {
        res <- tryCatch(if (nm == "middle") middle_preds(dtr, dte, ctr, cte, cols) else offset_preds(dtr, dte, ctr, cte, cols),
                        error = function(e) { nlog("  ", nm, " ", sp$name, " fold ", f, ": ", conditionMessage(e)); NULL })
        if (is.null(res)) next
        P[[length(P) + 1]] <- pred_frame(sp, paste0(nm, "_omics"), f, dte, res$te, res$tr)
        SPL[[length(SPL) + 1]] <- data.frame(rep = r, fold = f, spec = sp$name, model = paste0(nm, "_omics"), split = res$split)
      }
    }
    # small data-driven pool (BSV only, top R_SMALL per block)
    VAL_FEAT_BUDGET <<- R_SMALL
    tr2 <- build_lm_union(train, R_LMS, "bsv_only", NULL, slopes = FALSE)
    te2 <- build_lm_union(test,  R_LMS, "bsv_only", tr2$feats, slopes = FALSE)
    P[[length(P) + 1]] <- relabel(fit_predict(tr2, list(test = te2), fold = f)$preds$test, paste0("bsv", R_SMALL))
    VAL_FEAT_BUDGET <<- BUDGET0
    # a priori only
    fa <- apriori_feats(R_LMS)
    tr3 <- build_lm_union(train, R_LMS, "bsv_apriori", fa, slopes = FALSE)
    te3 <- build_lm_union(test,  R_LMS, "bsv_apriori", fa, slopes = FALSE)
    P[[length(P) + 1]] <- relabel(fit_predict(tr3, list(test = te3), fold = f)$preds$test, "apriori")
    rm(tr, te, tr2, te2, tr3, te3); gc(verbose = FALSE)
    nlog("  rep ", r, " fold ", f, " done")
  }
  P <- dplyr::bind_rows(P)
  met <- eval_with_ref(P, "clinonly4")
  saveRDS(list(metrics = cbind(rep = r, met), splits = dplyr::bind_rows(SPL)), ck)
  nlog("rescue repeat ", r, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}

nlog("Rescue quick run start")
for (r in R_REPEATS) tryCatch(job_rescue(r), error = function(e) { VAL_FEAT_BUDGET <<- BUDGET0; nlog("FAILED repeat ", r, ": ", conditionMessage(e)) })
VAL_FEAT_BUDGET <- BUDGET0

R <- lapply(list.files(R_CK, "\\.rds$", full.names = TRUE), readRDS)
L <- dplyr::bind_rows(lapply(R, `[[`, "metrics"))
if (nrow(L)) {
  ids <- c("rep", "spec", "eval_lm")
  refm <- L %>% dplyr::filter(model == "clinonly4") %>% dplyr::select(dplyr::all_of(ids), cindex_ref = cindex, lr_tier_ref = lr_tier, brier_ref = brier)
  L <- L %>% dplyr::left_join(refm, by = ids) %>%
    dplyr::mutate(d_cindex = cindex - cindex_ref, d_lr_tier = lr_tier - lr_tier_ref, d_brier = brier - brier_ref)
  save_out(L, "R_rescue_long.csv", "R1 (3), (4); omics rescue", "Rescue variants, 3-fold nested, per repeat")
  S <- L %>% dplyr::filter(eval_lm == "all") %>%
    tidyr::pivot_longer(c(idi, lr_tier, d_lr_tier, cindex, d_cindex, brier, d_brier), names_to = "metric") %>%
    dplyr::group_by(spec, model, metric) %>%
    dplyr::summarise(runs = sum(!is.na(value)), mean = mean(value, na.rm = TRUE),
                     min = suppressWarnings(min(value, na.rm = TRUE)), max = suppressWarnings(max(value, na.rm = TRUE)), .groups = "drop")
  save_out(S, "R_rescue_summary.csv", "R1 (3), (4); omics rescue", "Rescue variants vs clinonly4: mean (min, max) across repeats; primary = idi, d_lr_tier")
}
SP <- dplyr::bind_rows(lapply(R, `[[`, "splits"))
if (nrow(SP)) save_out(SP, "R_rescue_splits.csv", "omics rescue", "Omics split chosen by middle-tier and offset models per fold")
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Rescue quick run finished.")
