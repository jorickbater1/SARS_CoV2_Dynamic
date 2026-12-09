# Out-of-fold Table 2 (vs SOFA and APACHE II) and whole-pipeline permutation test.

N7_B <- 500; N7_SEED <- 7777
N7_MODELS <- c("clinonly4", "staged_apriori", "parallel_apriori")
N6_PERM_B <- 1000                         # forced: an old value left in the session stopped night 7 at 689
if (exists("N7_PERM_TARGET")) N6_PERM_B <- N7_PERM_TARGET
if (!exists("N7_RUN_E"))  N7_RUN_E  <- TRUE

N4_OVERRIDES <- list(N4_PERM_B = 40)          # helpers only; night 4 jobs are saved and skip
source("14_overnight_night4.R")
rm(N4_OVERRIDES)

N7_CK  <- file.path(OUT_DIR, "night7_ck"); dir.create(N7_CK, recursive = TRUE, showWarnings = FALSE)
FIG_OUT <- file.path(OUT_DIR, "figures"); dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)
N7_LOG <- file.path(OUT_DIR, "night7_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = N7_LOG, append = TRUE); message(msg) }
step <- function(label, expr) { t0 <- Sys.time(); nlog("start ", label)
  tryCatch({ force(expr); nlog("done ", label, " (", mins(t0), " min)") },
           error = function(e) { restore_omics(); nlog("FAILED ", label, ": ", conditionMessage(e)) }) }
cidx1 <- function(t, s, r) { if (length(unique(r)) < 2) return(0.5)
  tryCatch(survival::concordance(Surv(t, s) ~ r, reverse = TRUE)$concordance, error = function(e) NA_real_) }
lr_df <- function(t, s, g, rho = 0) {
  ok <- !is.na(g); g <- g[ok]; if (length(unique(g)) < 2) return(NA_real_)
  sd <- tryCatch(survival::survdiff(Surv(t[ok], s[ok]) ~ g, rho = rho), error = function(e) NULL)
  if (is.null(sd)) NA_real_ else unname(sd$chisq / (length(sd$n) - 1))
}
# tiers -> low / medium / high (works for labels or integer ranks; set inside each training fold)
tier3 <- function(x) {
  x <- as.character(x); lx <- tolower(x)
  if (all(lx[!is.na(lx)] %in% c("low", "medium", "intermediate", "high"))) return(ifelse(lx == "intermediate", "medium", lx))
  v <- suppressWarnings(as.numeric(x)); out <- rep("medium", length(v))
  out[v == min(v, na.rm = TRUE)] <- "low"; out[v == max(v, na.rm = TRUE)] <- "high"; out[is.na(v)] <- NA; out
}
library(ggplot2)
pal <- c("Clinical only" = "#6E6E6E", "Staged (a priori)" = "#7A5195", "Parallel (a priori)" = "#C44E52")
mlab <- c(clinonly4 = "Clinical only", staged_apriori = "Staged (a priori)", parallel_apriori = "Parallel (a priori)")
slab <- c(LM_7 = "Day 7", LM_14 = "Day 14", LM_21 = "Day 21", S07_14_21 = "Stacked 7-21")
theme_pub <- function(base = 14) theme_minimal(base_size = base) + theme(
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(color = "grey90"),
  axis.line = element_line(color = "black", linewidth = 0.5), axis.text = element_text(color = "black"),
  strip.text = element_text(face = "bold", size = base, hjust = 0), legend.position = "bottom")
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG_OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIG_OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
}

nlog("Night 7 start (permutation target ", N6_PERM_B, ")")

# ---- night 4 A out-of-fold predictions (used by SK and W) -------------------------------
fA <- list.files(N4_CK, "^A_cv5_r\\d+\\.rds$", full.names = TRUE)
PA <- if (length(fA)) dplyr::bind_rows(lapply(fA, function(f) readRDS(f)$P)) else NULL
if (!is.null(PA)) { PA$rep <- as.integer(PA$rep); PA <- PA[PA$model %in% N7_MODELS, ]; PA$tier3 <- NA_character_
  for (g in split(seq_len(nrow(PA)), list(PA$rep, PA$fold, PA$spec, PA$model), drop = TRUE)) PA$tier3[g] <- tier3(PA$tier[g]) }
nlog("night 4 A: ", length(fA), " repeats, ", if (is.null(PA)) 0 else nrow(PA), " rows")

# ==============================================================================
# T2: out-of-fold Table 2 vs SOFA and APACHE II
# ==============================================================================
job_T2 <- function(r) {
  ck <- file.path(N7_CK, sprintf("T2_r%02d.rds", r)); if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time(); fid <- make_folds(VAL_SUBJ$strat, 5, VAL_SEED + r)    # identical to night 4 A
  P <- list()
  for (f in 1:5) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    tr <- build_lm_union(train, N4_LMS, "bsv_apriori", f_apriori(), slopes = FALSE)
    te <- build_lm_union(test,  N4_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
    fp <- fit_predict(tr, list(test = te), fold = f)$preds$test
    fp$model[fp$model != "clinonly4"] <- paste0(fp$model[fp$model != "clinonly4"], "_apriori")
    P[[length(P) + 1]] <- fp[, c("spec", "model", "fold", "subject_id", "row_lm", "time", "status", "risk", "tier")]
    for (sp in SPECS) {
      dtr <- spec_df(tr, sp, "LOCF"); dte <- spec_df(te, sp, "LOCF"); if (is.null(dtr) || is.null(dte) || !nrow(dte)) next
      str <- add_scores(dtr); ste <- add_scores(dte)
      for (sc in c("total_sofa", "total_apache2")) {
        lab <- if (sc == "total_sofa") "SOFA" else "APACHE_II"
        s <- tryCatch(severity_preds(str, ste, sc), error = function(e) { nlog("  ", lab, " ", sp$name, " fold ", f, ": ", conditionMessage(e)); NULL })
        if (is.null(s)) next
        for (ty in c("tier", "cox")) {
          pf <- pred_frame(sp, paste0(lab, "_", ty), f, dte, s[[ty]]$te, s[[ty]]$tr)
          P[[length(P) + 1]] <- pf[, c("spec", "model", "fold", "subject_id", "row_lm", "time", "status", "risk", "tier")]
        }
      }
    }
    gc(verbose = FALSE)
  }
  saveRDS(cbind(rep = r, dplyr::bind_rows(P)), ck)
  nlog("  T2 repeat ", r, " done (", mins(t0), " min)")
}
step("T2 fits", for (r in 1:5) job_T2(r))
step("T2 summary", {
  P <- dplyr::bind_rows(lapply(list.files(N7_CK, "^T2_r\\d+\\.rds$", full.names = TRUE), readRDS))
  P$status <- as.integer(P$status == 1)
  refs <- c("SOFA_tier", "APACHE_II_tier", "SOFA_cox", "APACHE_II_cox")
  out <- list()
  for (sp in unique(P$spec)) for (rf in refs) {
    R <- P[P$spec == sp & P$model == rf, c("rep", "subject_id", "row_lm", "risk")]; names(R)[4] <- "risk_ref"
    for (m in N7_MODELS) {
      Q <- merge(P[P$spec == sp & P$model == m, ], R, by = c("rep", "subject_id", "row_lm"))
      Q <- Q[is.finite(Q$risk) & is.finite(Q$risk_ref), ]; if (!nrow(Q)) next
      est_fun <- function(Z) mean(vapply(split(Z, Z$rep), function(z) calc_idi(z$risk_ref, z$risk, z$status), numeric(1)), na.rm = TRUE)
      est <- est_fun(Q); subj <- unique(Q$subject_id); idx <- split(seq_len(nrow(Q)), Q$subject_id)
      set.seed(N7_SEED); bt <- vapply(seq_len(N7_B), function(b) est_fun(Q[unlist(idx[sample(subj, length(subj), TRUE)], use.names = FALSE), ]), numeric(1))
      out[[length(out) + 1]] <- data.frame(spec = sp, model = m, ref = rf, n_rows_per_rep = round(nrow(Q) / length(unique(Q$rep))),
        events_per_rep = round(sum(Q$status) / length(unique(Q$rep))), idi = est,
        ci_lo = unname(quantile(bt, .025, na.rm = TRUE)), ci_hi = unname(quantile(bt, .975, na.rm = TRUE)), boot_pr_gt0 = mean(bt > 0, na.rm = TRUE))
    }
  }
  T2 <- dplyr::bind_rows(out)
  # each model's own separation and discrimination (scores included), averaged over repeats
  own <- P %>% dplyr::group_by(spec, model, rep) %>%
    dplyr::summarise(lr_tier = lr_df(time, status, tier), cindex = cidx1(time, status, risk), .groups = "drop") %>%
    dplyr::group_by(spec, model) %>% dplyr::summarise(lr_tier = mean(lr_tier, na.rm = TRUE), cindex = mean(cindex, na.rm = TRUE), .groups = "drop")
  save_out(T2, "N7_T2_vs_sofa_apache.csv", "R2 Table 2; R4 SOFA/APACHE",
           "Out of fold (nested 5-fold x 5): IDI of each landmark tree vs SOFA / APACHE II risk fit on the same training folds; subject-level bootstrap 95% CI")
  save_out(own, "N7_T2_own_metrics.csv", "R2 Table 2; R4 SOFA/APACHE", "Out of fold tier log rank chi2/df and C index of trees and scores, mean over 5 repeats")
  print(as.data.frame(T2[T2$ref %in% c("SOFA_tier", "APACHE_II_tier"), ]), digits = 3)
})

# ==============================================================================
# OV: overlap count for the a priori list
# ==============================================================================
step("OV overlap", {
  subj_of <- function(m) unique(sub("_.*", "", colnames(m)))
  om <- union(subj_of(transcriptome_matrix), subj_of(microbiome_matrix_bin))
  fs <- file.path(OUT_DIR, "sulaiman2021_ids.csv")
  ov <- if (file.exists(fs)) intersect(S_ALL, as.character(read.csv(fs)$subject_id)) else intersect(W1, om)
  per_lm <- if (!is.null(PA)) PA %>% dplyr::filter(rep == 1, model == "clinonly4", spec %in% c("LM_7", "LM_14", "LM_21")) %>%
    dplyr::group_by(spec) %>% dplyr::summarise(risk_set = dplyr::n_distinct(subject_id), overlap = sum(unique(subject_id) %in% ov), .groups = "drop") else NULL
  OV <- dplyr::bind_rows(data.frame(spec = "all", risk_set = length(S_ALL), overlap = length(ov)), per_lm)
  OV$basis <- if (file.exists(fs)) "exact (sulaiman2021_ids.csv)" else "upper bound: wave 1 patients with omics"
  OV$wave1 <- sum(S_ALL %in% W1); OV$wave2 <- sum(S_ALL %in% W2)
  save_out(OV, "N7_overlap_count.csv", "R1 (4)", "Patients who may overlap with Sulaiman 2021 (the a priori source), overall and per landmark risk set")
  print(OV)
})

# ==============================================================================
# SK: out-of-fold Sankeys and reclassification numbers
# ==============================================================================
step("SK sankey", {
  if (is.null(PA)) stop("night 4 A predictions missing")
  S1 <- PA %>% dplyr::filter(spec %in% c("LM_7", "LM_14", "LM_21")) %>%
    dplyr::mutate(lm = as.integer(sub("LM_", "", spec))) %>% dplyr::select(rep, model, subject_id, lm, tier3, time, status)
  # Fig 5 analogue: clinical tier vs integrated tier per landmark (counts per repeat, averaged)
  W <- tidyr::pivot_wider(S1, id_cols = c(rep, subject_id, lm), names_from = model, values_from = tier3)
  X5 <- dplyr::bind_rows(lapply(c("staged_apriori", "parallel_apriori"), function(m) W %>% dplyr::filter(!is.na(clinonly4), !is.na(.data[[m]])) %>%
    dplyr::count(rep, lm, clinical = clinonly4, integrated = .data[[m]]) %>% dplyr::mutate(model = m))) %>%
    dplyr::group_by(model, lm, clinical, integrated) %>% dplyr::summarise(n_mean = mean(n), n_min = min(n), n_max = max(n), .groups = "drop")
  save_out(X5, "N7_SK_fig5_clinical_vs_integrated.csv", "Fig 5 (out of fold)", "Out of fold tier cross-tab, clinical vs integrated tree, per landmark; mean (min, max) over 5 repeats")
  # Fig 6 analogue: per patient trajectory day 7 -> 14 -> 21 -> outcome
  outc <- S1 %>% dplyr::group_by(subject_id) %>% dplyr::summarise(time = max(time), status = max(status), .groups = "drop") %>%
    dplyr::mutate(outcome = ifelse(status == 1, "Death", "Alive / censored"))
  TR <- S1 %>% dplyr::select(rep, model, subject_id, lm, tier3) %>%
    tidyr::pivot_wider(names_from = lm, values_from = tier3, names_prefix = "d") %>% dplyr::left_join(outc, by = "subject_id")
  for (k in c("d7", "d14", "d21")) if (!k %in% names(TR)) TR[[k]] <- NA
  TR <- TR %>% dplyr::mutate(dplyr::across(c(d7, d14, d21), ~ ifelse(is.na(.x), "Not at risk", .x)))
  save_out(TR, "N7_SK_fig6_trajectories.csv", "Fig 6 (out of fold)", "Out of fold tier per patient at days 7, 14, 21 and outcome, by repeat and model")
  # text numbers: medium at day 7 -> day 21; death rate among those moved to high
  RC <- TR %>% dplyr::filter(d7 == "medium") %>% dplyr::group_by(model, rep) %>%
    dplyr::summarise(n_medium_d7 = dplyr::n(), pct_low_d21 = 100 * mean(d21 == "low"), pct_high_d21 = 100 * mean(d21 == "high"),
                     pct_reclassified = 100 * mean(d21 %in% c("low", "high")),
                     n_to_high = sum(d21 == "high"), death_pct_to_high = if (sum(d21 == "high")) 100 * mean(status[d21 == "high"]) else NA_real_, .groups = "drop") %>%
    dplyr::group_by(model) %>% dplyr::summarise(dplyr::across(-rep, ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  MG <- S1 %>% dplyr::group_by(model, rep, lm, tier3) %>% dplyr::summarise(n = dplyr::n(), mortality = 100 * mean(status), .groups = "drop") %>%
    dplyr::group_by(model, lm, tier3) %>% dplyr::summarise(n = mean(n), mortality = mean(mortality), .groups = "drop")
  trend <- S1 %>% dplyr::filter(rep == 1) %>% dplyr::group_by(model, lm) %>% dplyr::group_modify(~ {
    o <- match(.x$tier3, c("low", "medium", "high")); tb <- table(factor(o, 1:3), factor(.x$status, 0:1)); tb <- tb[rowSums(tb) > 0, , drop = FALSE]
    p <- if (nrow(tb) > 1) tryCatch(prop.trend.test(tb[, 2], rowSums(tb))$p.value, error = function(e) NA) else NA
    data.frame(cochran_armitage_p = p) }) %>% dplyr::ungroup()
  save_out(RC, "N7_SK_reclassification_numbers.csv", "Results text (Sankey)", "Medium risk at day 7: share low / high at day 21, and death among those moved to high (out of fold, mean of 5 repeats)")
  save_out(MG, "N7_SK_mortality_by_tier.csv", "Supp Table 4 (out of fold)", "Out of fold 60 day mortality by tier and landmark, mean of 5 repeats")
  save_out(trend, "N7_SK_trend_tests.csv", "Supp Table 4 (out of fold)", "Cochran-Armitage trend test across out of fold tiers (repeat 1)")
  print(as.data.frame(RC), digits = 3); print(as.data.frame(trend), digits = 3)
  # plots (repeat 1) if ggalluvial is installed
  if (requireNamespace("ggalluvial", quietly = TRUE)) {
    tcol <- c(low = "#3B6FB6", medium = "#E0B040", high = "#C44E52", "Not at risk" = "grey80", Death = "black", "Alive / censored" = "grey55")
    lv <- c("low", "medium", "high", "Not at risk")
    for (m in c("parallel_apriori", "staged_apriori")) {
      d6 <- TR %>% dplyr::filter(rep == 1, model == m) %>% dplyr::count(d7, d14, d21, outcome) %>%
        dplyr::mutate(d7 = factor(d7, lv), d14 = factor(d14, lv), d21 = factor(d21, lv))
      p6 <- ggplot(d6, aes(axis1 = d7, axis2 = d14, axis3 = d21, axis4 = outcome, y = n)) +
        ggalluvial::geom_alluvium(aes(fill = d7), alpha = .7, width = 1/6) + ggalluvial::geom_stratum(width = 1/6, fill = "white", color = "grey30") +
        geom_text(stat = ggalluvial::StatStratum, aes(label = after_stat(stratum)), size = 3) +
        scale_x_discrete(limits = c("Day 7", "Day 14", "Day 21", "Outcome"), expand = c(.05, .05)) +
        scale_fill_manual(values = tcol, name = "Tier at day 7") + labs(x = NULL, y = "Patients") + theme_pub()
      save_fig(p6, paste0("N7_Fig6_sankey_oof_", m), 10, 6)
      d5 <- W %>% dplyr::filter(rep == 1, !is.na(clinonly4), !is.na(.data[[m]])) %>% dplyr::count(lm, clinical = clinonly4, integrated = .data[[m]]) %>%
        dplyr::mutate(clinical = factor(clinical, lv), integrated = factor(integrated, lv), lm = factor(paste("Day", lm), paste("Day", c(7, 14, 21))))
      p5 <- ggplot(d5, aes(axis1 = clinical, axis2 = integrated, y = n)) +
        ggalluvial::geom_alluvium(aes(fill = clinical), alpha = .7, width = 1/5) + ggalluvial::geom_stratum(width = 1/5, fill = "white", color = "grey30") +
        geom_text(stat = ggalluvial::StatStratum, aes(label = after_stat(stratum)), size = 3) +
        scale_x_discrete(limits = c("Clinical", mlab[[m]]), expand = c(.08, .08)) + facet_wrap(~ lm) +
        scale_fill_manual(values = tcol, name = "Clinical tier") + labs(x = NULL, y = "Patients") + theme_pub()
      save_fig(p5, paste0("N7_Fig5_sankey_oof_", m), 12, 5)
    }
  } else nlog("  ggalluvial not installed: Sankey CSVs written, plots skipped")
})

# ==============================================================================
# W: Supp Fig 4, Wilcoxon (Peto) vs log-rank across out-of-fold tiers
# ==============================================================================
step("W wilcoxon", {
  if (is.null(PA)) stop("night 4 A predictions missing")
  WX <- PA %>% dplyr::mutate(status = as.integer(status == 1)) %>% dplyr::group_by(spec, model, rep) %>%
    dplyr::summarise(logrank = lr_df(time, status, tier3, 0), wilcoxon = lr_df(time, status, tier3, 1), .groups = "drop")
  WS <- WX %>% dplyr::group_by(spec, model) %>% dplyr::summarise(dplyr::across(c(logrank, wilcoxon), list(mean = ~ mean(.x, na.rm = TRUE),
          lo = ~ min(.x, na.rm = TRUE), hi = ~ max(.x, na.rm = TRUE))), .groups = "drop")
  save_out(WS, "N7_W_wilcoxon_vs_logrank.csv", "R4 Supp Fig 4", "Out of fold tier separation: log-rank vs Peto-Wilcoxon chi2/df, mean (range) over 5 repeats")
  d <- WS %>% dplyr::mutate(model = factor(mlab[model], mlab), spec = factor(slab[spec], slab))
  p <- ggplot(d, aes(logrank_mean, wilcoxon_mean, color = model, shape = spec)) +
    geom_abline(linetype = 2, color = "grey60") +
    geom_errorbar(aes(ymin = wilcoxon_lo, ymax = wilcoxon_hi), width = 0, alpha = .5) +
    geom_errorbar(aes(xmin = logrank_lo, xmax = logrank_hi), orientation = "y", width = 0, alpha = .5) +
    geom_point(size = 3) + scale_color_manual(values = pal, name = NULL) + labs(shape = NULL,
      x = expression("Log-rank " * chi^2 * "/df (out of fold)"), y = expression("Peto-Wilcoxon " * chi^2 * "/df (out of fold)")) + theme_pub()
  save_fig(p, "N7_SuppFig4_wilcoxon_vs_logrank", 7.5, 6.5)
})

# ==============================================================================
# E: permutations to N6_PERM_B (night 6 script; F and R skip)
# ==============================================================================
if (N7_RUN_E) step("E permutations (night 6 script)", source("20_overnight_night6.R"))
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = N7_LOG, append = TRUE); message(msg) }   # 20 redefines nlog

# ==============================================================================
# T1: out-of-fold Table 1 from saved outputs
# ==============================================================================
step("T1 table", {
  rd <- function(f) { p <- file.path(OUT_DIR, f); if (file.exists(p)) read.csv(p, stringsAsFactors = FALSE) else { nlog("  missing ", f); NULL } }
  CI <- rd("R19_bootstrap_ci.csv"); PV <- rd("N4_E_permutation.csv")
  A <- NULL
  if (!is.null(CI)) A <- CI %>% dplyr::filter(metric %in% c("idi", "d_lr_tier", "d_cindex")) %>%
    dplyr::transmute(spec, method = model, metric, estimate, lo = ci_lo, hi = ci_hi, interval = "subject bootstrap 95% CI")
  B <- dplyr::bind_rows(lapply(c("K_benchmarks_summary.csv", "ALL_benchmarks_summary.csv"), function(f) { x <- rd(f)
    if (is.null(x) || !all(c("spec", "model", "metric", "mean", "lo", "hi") %in% names(x))) return(NULL)
    if ("ref" %in% names(x)) x <- x[is.na(x$ref) | x$ref == "clinonly4", ]
    if ("eval_lm" %in% names(x)) x <- x[x$eval_lm == "all", ]
    x %>% dplyr::filter(metric %in% c("idi", "d_lr_tier", "d_cindex"), model != "clinonly4") %>%
      dplyr::transmute(spec, method = model, metric, estimate = mean, lo, hi, interval = "2.5-97.5 percentile over CV repeats") }))
  T1 <- dplyr::bind_rows(A, B) %>% dplyr::distinct(spec, method, metric, .keep_all = TRUE)
  if (!is.null(PV)) T1 <- T1 %>% dplyr::left_join(PV %>% dplyr::select(spec, method = model, n_perm, p_idi, p_d_lr_tier, p_idi_maxcorr_incl_stack, p_dlr_maxcorr_incl_stack),
                                                  by = c("spec", "method"))
  save_out(T1, "N7_T1_out_of_fold.csv", "Table 1 (out of fold)",
           "Out of fold gain over the clinical tree: landmark trees (nested 5-fold x 5, bootstrap CI) and benchmarks (same CV folds), with permutation p values (uncorrected and max-corrected incl. stack)")
  print(head(as.data.frame(T1), 40), digits = 3)
})
step("omics share", { x <- file.path(OUT_DIR, "R15_per_landmark_table.csv"); if (file.exists(x)) print(read.csv(x)) })
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Night 7 finished.")
