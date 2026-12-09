# Calibration by tier, NRI, omics sample age, per-landmark table, included vs excluded patients,
# clinical variable table and primary vs surrogate importance.

R15_REPS <- 1:5; R15_LMS <- c(7, 14, 21)
if (exists("R15_OVERRIDES")) for (nm in names(R15_OVERRIDES)) assign(nm, R15_OVERRIDES[[nm]])

N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = c(paste0("LM_", R15_LMS), "S07_14_21"))
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)
VAL_MODELS <- c("clinonly4", "parallel", "staged")
suppressPackageStartupMessages(library(ggplot2))

R15_LOG <- file.path(OUT_DIR, "r15_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = R15_LOG, append = TRUE); message(msg) }
step <- function(label, expr) tryCatch({ force(expr); nlog(label, " done") }, error = function(e) nlog(label, " FAILED: ", conditionMessage(e)))
N4_CK <- file.path(OUT_DIR, "night4_ck")
LMN <- paste0("LM_", R15_LMS)

# ---- 1. calibration figure ---------------------------------------------------------
step("1 calibration figure", {
  f <- file.path(OUT_DIR, "N4_F_calibration_by_tier.csv"); if (!file.exists(f)) stop("N4_F_calibration_by_tier.csv not found")
  cal <- read.csv(f)
  keep <- c(clinonly4 = "Clinical", staged_apriori = "Staged, a priori", staged_hybrid = "Staged, hybrid",
            staged_half_bsv = "Staged, half BSV", staged_half_mef = "Staged, half MEFISTO")
  cal <- cal[cal$model %in% names(keep), ]
  cal$Model <- factor(keep[cal$model], levels = keep)
  cal$Landmark <- factor(paste("Day", sub("LM_", "", cal$spec)), levels = paste("Day", R15_LMS))
  p <- ggplot(cal, aes(mean_pred, observed_km, colour = Model)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_line() + geom_point(aes(size = n)) + scale_size(range = c(1.5, 3.5), guide = "none") +
    facet_wrap(~ Landmark) + coord_equal(xlim = c(0, 0.7), ylim = c(0, 0.7)) +
    labs(x = "Mean predicted 60 day mortality (out of fold)", y = "Observed (Kaplan Meier)",
         title = "Calibration by tertile of out-of-fold risk, nested 5-fold CV x 5") + theme_bw(12)
  ggsave(file.path(OUT_DIR, "R15_calibration_by_tier.png"), p, width = 11, height = 4.2, dpi = 300)
  ggsave(file.path(OUT_DIR, "R15_calibration_by_tier.pdf"), p, width = 11, height = 4.2)
})

# ---- 2. NRI ------------------------------------------------------------------------
step("2 NRI", {
  fA <- list.files(N4_CK, "^A_cv5_r\\d+\\.rds$", full.names = TRUE); if (!length(fA)) stop("night 4 A checkpoints not found")
  P <- dplyr::bind_rows(lapply(fA, function(f) readRDS(f)$P))
  P$ev  <- ifelse(P$status == 1 & P$time <= P$h, 1L, ifelse(P$time >= P$h, 0L, NA_integer_))
  rk <- P %>% dplyr::group_by(rep, spec, model, tier) %>% dplyr::summarise(m = mean(risk, na.rm = TRUE), .groups = "drop") %>%
    dplyr::group_by(rep, spec, model) %>% dplyr::mutate(tier_rank = rank(m, ties.method = "first")) %>% dplyr::ungroup()
  P <- dplyr::left_join(P, rk[, c("rep", "spec", "model", "tier", "tier_rank")], by = c("rep", "spec", "model", "tier"))
  ref <- P[P$model == "clinonly4", c("rep", "spec", "fold", "key", "risk", "tier_rank")]; names(ref)[5:6] <- c("risk0", "rank0")
  X <- dplyr::inner_join(P[P$model != "clinonly4", ], ref, by = c("rep", "spec", "fold", "key")) %>% dplyr::filter(!is.na(ev))
  nri <- X %>% dplyr::group_by(rep, spec, model) %>% dplyr::summarise(
    n_events = sum(ev == 1), n_nonevents = sum(ev == 0),
    nri_cat_events    = mean(sign(tier_rank[ev == 1] - rank0[ev == 1])),
    nri_cat_nonevents = mean(sign(rank0[ev == 0] - tier_rank[ev == 0])),
    nri_cont_events    = mean(sign(risk[ev == 1] - risk0[ev == 1])),
    nri_cont_nonevents = mean(sign(risk0[ev == 0] - risk[ev == 0])), .groups = "drop") %>%
    dplyr::mutate(nri_cat = nri_cat_events + nri_cat_nonevents, nri_cont = nri_cont_events + nri_cont_nonevents)
  save_out(nri, "R15_NRI_long.csv", "R2 Major 3 (NRI)", "Categorical (risk tier) and continuous NRI vs clinical tree, per CV repeat; events by horizon")
  S <- nri %>% tidyr::pivot_longer(dplyr::starts_with("nri_"), names_to = "metric") %>% dplyr::group_by(spec, model, metric) %>%
    dplyr::summarise(repeats = dplyr::n(), mean = mean(value, na.rm = TRUE), positive = sum(value > 0, na.rm = TRUE),
                     min = min(value, na.rm = TRUE), max = max(value, na.rm = TRUE), .groups = "drop")
  save_out(S, "R15_NRI_summary.csv", "R2 Major 3 (NRI)", "NRI vs clinical tree, nested 5-fold CV x 5: mean, repeats > 0, min, max")
})

# ---- helpers: omics sample days and sample age --------------------------------------
samp <- unique(c(colnames(transcriptome_matrix), colnames(microbiome_matrix_bin)))
SDAYS <- split(as.numeric(sub(".*_", "", samp)), sub("_.*", "", samp))
sample_age <- function(subj, lm) mapply(function(s, t) {
  d <- SDAYS[[as.character(s)]]; d <- d[!is.na(d) & d <= t]; if (length(d)) t - max(d) else NA_real_ }, subj, lm)

# ---- 3. omics sample age as a covariate ----------------------------------------------
run3 <- function() {
  DOM_T <- intersect(domain_taxa_all, rownames(microbiome_matrix_bin)); DOM_G <- intersect(domain_genes_all, rownames(transcriptome_matrix))
  fa <- setNames(lapply(LMN, function(lm) list(taxa = DOM_T, genes = DOM_G)), LMN)
  spec_df_orig <- spec_df; own_orig <- own_omic_cols
  with_age <- function(on) {
    if (on) {
      spec_df <<- function(sets, sp, mode) { d <- spec_df_orig(sets, sp, mode); if (!is.null(d)) d$omics_sample_age <- sample_age(d$subject_id, d$row_lm); d }
      own_omic_cols <<- function(fl, colmap, mode) c(own_orig(fl, colmap, mode), "omics_sample_age")
    } else { spec_df <<- spec_df_orig; own_omic_cols <<- own_orig }
  }
  on.exit(with_age(FALSE), add = TRUE)
  rel <- function(p, s) { p <- p[p$model != "clinonly4", ]; p$model <- paste0(p$model, "_", s); p }
  out <- list()
  for (r in R15_REPS) {
    fid <- make_folds(VAL_SUBJ$strat, 3, VAL_SEED + r); P <- list()
    for (f in 1:3) {
      test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
      with_age(FALSE)
      tr <- build_lm_union(train, R15_LMS, "bsv_apriori", fa, slopes = FALSE); te <- build_lm_union(test, R15_LMS, "bsv_apriori", fa, slopes = FALSE)
      p0 <- fit_predict(tr, list(test = te), fold = f)$preds$test
      with_age(TRUE)
      p1 <- fit_predict(tr, list(test = te), fold = f)$preds$test
      with_age(FALSE)
      P[[f]] <- dplyr::bind_rows(p0[p0$model == "clinonly4", ], rel(p0, "apriori"), rel(p1, "apriori_age"))
    }
    out[[r]] <- cbind(rep = r, eval_with_ref(dplyr::bind_rows(P), "clinonly4"))
    nlog("  3 sample age: repeat ", r, " done")
  }
  L <- dplyr::bind_rows(out) %>% dplyr::filter(eval_lm == "all")
  ref <- L %>% dplyr::filter(model == "clinonly4") %>% dplyr::select(rep, spec, c_ref = cindex, lr_ref = lr_tier)
  L <- L %>% dplyr::left_join(ref, by = c("rep", "spec")) %>% dplyr::mutate(d_cindex = cindex - c_ref, d_lr_tier = lr_tier - lr_ref)
  S <- L %>% tidyr::pivot_longer(c(idi, d_lr_tier, d_cindex, brier), names_to = "metric") %>% dplyr::group_by(spec, model, metric) %>%
    dplyr::summarise(repeats = sum(!is.na(value)), mean = mean(value, na.rm = TRUE), positive = sum(value > 0, na.rm = TRUE), .groups = "drop")
  save_out(S, "R15_sample_age_covariate.csv", "R1 (1)", "Staged / parallel a priori trees with and without omics sample age as a candidate, nested 3-fold CV x 5")
}
step("3 sample age covariate", run3())

# ---- 4. per landmark table ----------------------------------------------------------------
step("4 per landmark table", {
  tab <- dplyr::bind_rows(lapply(names(lm_locf_sets), function(nm) {
    d <- get_model_df(nm, "LOCF", keep_id = TRUE); tt <- as.numeric(sub("LM_", "", nm))
    a <- sample_age(d$subject_id, rep(tt, nrow(d)))
    data.frame(landmark = tt, n_at_risk = nrow(d), deaths_by_60 = sum(d$outcome_60daydeath == 1),
               censored_before_60 = sum(d$outcome_60daydeath == 0 & d$intub_to_event < 60),
               with_omics = sum(!is.na(a)), pct_with_omics = round(100 * mean(!is.na(a)), 1),
               sample_age_median = median(a, na.rm = TRUE), sample_age_q1 = unname(quantile(a, .25, na.rm = TRUE)),
               sample_age_q3 = unname(quantile(a, .75, na.rm = TRUE)),
               same_day = sum(a == 0, na.rm = TRUE), within_7d = sum(a > 0 & a <= 7, na.rm = TRUE),
               d8_14 = sum(a > 7 & a <= 14, na.rm = TRUE), over_14d = sum(a > 14, na.rm = TRUE))
  }))
  save_out(tab, "R15_per_landmark_table.csv", "R1 (1), (5)", "Risk set, deaths, censoring, omics availability and age of most recent omics sample per landmark")
})

# ---- 5. included vs excluded ------------------------------------------------------------
step("5 included vs excluded", {
  B <- if (exists("baseclin")) as.data.frame(baseclin) else as.data.frame(baseclin2)
  B$subject_id <- as.character(B$subject_id); B <- B[!duplicated(B$subject_id), ]
  B$group <- ifelse(B$subject_id %in% VAL_SUBJ$subject_id, "included", "excluded")
  vars <- intersect(c("age", "sex", "ethnicity", "outcome_60daydeath", "intub_to_event", "which_wave",
                      grep("sofa|apache|bmi", names(B), value = TRUE, ignore.case = TRUE)), names(B))
  res <- dplyr::bind_rows(lapply(vars, function(v) {
    x <- B[[v]]
    if (is.numeric(x) && length(unique(na.omit(x))) > 2) {
      p <- tryCatch(wilcox.test(x ~ B$group)$p.value, error = function(e) NA)
      data.frame(variable = v, level = "median [IQR]",
                 included = sprintf("%.1f [%.1f, %.1f]", median(x[B$group == "included"], na.rm = TRUE), quantile(x[B$group == "included"], .25, na.rm = TRUE), quantile(x[B$group == "included"], .75, na.rm = TRUE)),
                 excluded = sprintf("%.1f [%.1f, %.1f]", median(x[B$group == "excluded"], na.rm = TRUE), quantile(x[B$group == "excluded"], .25, na.rm = TRUE), quantile(x[B$group == "excluded"], .75, na.rm = TRUE)),
                 p_value = p)
    } else {
      tb <- table(as.character(x), B$group); p <- tryCatch(fisher.test(tb, simulate.p.value = TRUE)$p.value, error = function(e) NA)
      pc <- function(g) sprintf("%d (%.0f%%)", tb[, g], 100 * tb[, g] / sum(tb[, g]))
      data.frame(variable = v, level = rownames(tb), included = if ("included" %in% colnames(tb)) pc("included") else NA,
                 excluded = if ("excluded" %in% colnames(tb)) pc("excluded") else NA, p_value = p)
    }
  }))
  res <- rbind(data.frame(variable = "N", level = "", included = sum(B$group == "included"), excluded = sum(B$group == "excluded"), p_value = NA), res)
  save_out(res, "R15_included_vs_excluded.csv", "R4 selection bias", "Included vs excluded patients (excluded = in the baseline file but not in the analytic cohort)")
})

# ---- 6. clinical variable table -------------------------------------------------------------
step("6 clinical variable table", {
  cv <- unique(c(numericcov, categoricalcov))
  dr <- data_reduced[data_reduced$input_type %in% cv, ]
  cov <- dr %>% dplyr::group_by(input_type) %>% dplyr::summarise(
    patients_measured = dplyr::n_distinct(subject_id), patient_days = dplyr::n_distinct(paste(subject_id, post_intub_daynum)), .groups = "drop") %>%
    dplyr::mutate(days_per_patient = round(patient_days / patients_measured, 1))
  miss <- dplyr::bind_rows(lapply(names(lm_locf_sets), function(nm) {
    d <- get_model_df(nm, "LOCF", keep_id = TRUE); v <- intersect(cv, names(d))
    data.frame(input_type = v, landmark = nm, pct_missing = round(100 * colMeans(is.na(d[, v, drop = FALSE])), 1))
  })) %>% tidyr::pivot_wider(names_from = landmark, values_from = pct_missing, names_prefix = "pct_missing_")
  tab <- data.frame(input_type = cv, type = ifelse(cv %in% categoricalcov, "categorical", "numeric"), definition = "") %>%
    dplyr::left_join(cov, by = "input_type") %>% dplyr::left_join(miss, by = "input_type")
  save_out(tab, "R15_clinical_variable_table.csv", "R4 clinical feature list", "Clinical variables: type, coverage, patient-days measured, missingness at each landmark (definition column to fill)")
})

# ---- 7. importance: primary vs surrogate ----------------------------------------------------
step("7 importance decomposition", {
  prim <- function(fit) {
    fr <- fit$frame; if (is.null(fr) || !any(fr$var != "<leaf>")) return(numeric(0))
    nodes <- as.integer(rownames(fr)); dev <- setNames(fr$dev, nodes); int <- fr$var != "<leaf>"
    imp <- vapply(nodes[int], function(n) { k <- as.character(c(2 * n, 2 * n + 1)); if (all(k %in% names(dev))) dev[[as.character(n)]] - sum(dev[k]) else 0 }, numeric(1))
    tapply(imp, as.character(fr$var[int]), sum)
  }
  srcs <- list(LOCF_clin = locf_trees_clinonly4, LOCF_parallel = locf_trees_clin_omics4,
               LOCF_staged = lapply(locf_trees_clin_omics, resolve_staged))
  out <- dplyr::bind_rows(lapply(names(srcs), function(s) dplyr::bind_rows(lapply(names(srcs[[s]]), function(lm) {
    f <- srcs[[s]][[lm]]; if (is.null(f) || is.null(f$frame)) return(NULL)
    tot <- f$variable.importance; pr <- prim(f); if (is.null(tot) || !length(tot)) return(NULL)
    v <- union(names(tot), names(pr))
    data.frame(tree_set = s, landmark = lm, variable = v, total = as.numeric(tot[v]), primary = as.numeric(pr[v]))
  }))))
  out$total[is.na(out$total)] <- 0; out$primary[is.na(out$primary)] <- 0
  out$surrogate <- pmax(out$total - out$primary, 0)
  out$surrogate_share <- ifelse(out$total > 0, round(out$surrogate / out$total, 3), NA)
  out$used_as_primary_split <- out$primary > 0
  save_out(out[order(out$tree_set, out$landmark, -out$total), ], "R15_importance_primary_vs_surrogate.csv", "R2 importance",
           "Published trees: total rpart importance split into primary split and surrogate contributions")
})
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("15 finished.")
