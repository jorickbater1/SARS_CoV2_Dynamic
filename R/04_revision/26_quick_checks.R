# Omics availability indicator and wave 2 replication checks.

N4_OVERRIDES <- list(N4_PERM_B = 40)
source("14_overnight_night4.R")
rm(N4_OVERRIDES)
Q_LOG <- file.path(OUT_DIR, "q26_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = Q_LOG, append = TRUE); message(msg) }
Q_JOBS <- get0("Q_JOBS", ifnotfound = c("Q1", "Q2", "Q4", "Q5", "Q6"))
step <- function(label, expr) { if (!substr(label, 1, 2) %in% Q_JOBS) return(invisible(NULL)); t0 <- Sys.time(); nlog("start ", label)
  tryCatch({ force(expr); nlog("done ", label, " (", mins(t0), " min)") }, error = function(e) nlog("FAILED ", label, ": ", conditionMessage(e))) }
LMS <- c(7, 14, 21); MODULE <- c("TLR4", "IL18R1", "IL1R2", "IFITM3")
cidx1 <- function(t, s, r) { ok <- !is.na(r); if (length(unique(r[ok])) < 2) return(0.5)
  tryCatch(survival::concordance(Surv(t[ok], s[ok]) ~ r[ok], reverse = TRUE)$concordance, error = function(e) NA_real_) }
lrd <- function(t, s, g) tryCatch(unname(logrank_per_df(t, s, g)[["chisq_per_df"]]), error = function(e) NA_real_)

# ---- stacked landmark data (same construction as night 8 SUPER) -----------------------
trS <- build_lm_union(S_ALL, LMS, "bsv_apriori", f_apriori(), slopes = FALSE)
cmap0 <- c(setNames(rep("taxon", length(trS$colmap$taxa)), unname(trS$colmap$taxa)),
           setNames(rep("gene",  length(trS$colmap$genes)), unname(trS$colmap$genes)))
gcols <- unname(trS$colmap$genes); om_cols <- unname(c(trS$colmap$taxa, trS$colmap$genes))
ST <- dplyr::bind_rows(lapply(LMS, function(tt) {
  d <- as.data.frame(trS$locf[[paste0("LM_", tt)]]); d$subject_id <- as.character(d$subject_id)
  G <- sapply(intersect(gcols, names(d)), function(v) { x <- suppressWarnings(as.numeric(d[[v]]))
    if (sum(!is.na(x)) > 2 && isTRUE(sd(x, na.rm = TRUE) > 0)) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) else rep(NA_real_, length(x)) })
  sev <- tryCatch(add_scores(d), error = function(e) NULL)
  data.frame(subject_id = d$subject_id, lm = tt, tstart = tt, tstop = pmax(pmin(d$intub_to_event, HORIZON), tt + 0.5),
             status = as.integer(d$outcome_60daydeath == 1 & d$intub_to_event <= HORIZON),
             omics_avail = as.integer(rowSums(!is.na(d[, intersect(om_cols, names(d)), drop = FALSE])) > 0),
             sample_age = if ("days_since_omics" %in% names(d)) d$days_since_omics else NA_real_,
             fio2_max = suppressWarnings(as.numeric(d$fio2_max)),
             sofa = if (!is.null(sev) && "total_sofa" %in% names(sev)) sev$total_sofa else NA_real_,
             G, check.names = FALSE)
}))
ST$wave2 <- ST$subject_id %in% W2
nlog("stacked rows ", nrow(ST), "; genes ", length(intersect(gcols, names(ST))), "; wave 2 rows ", sum(ST$wave2))
cox1 <- function(D, fo) tryCatch(suppressWarnings(survival::coxph(fo, data = D)), error = function(e) NULL)
tidy1 <- function(f, term) { if (is.null(f) || !term %in% names(coef(f))) return(c(log_hr = NA, se = NA, p = NA))
  b <- unname(coef(f)[term]); se <- sqrt(diag(f$var))[which(names(coef(f)) == term)]; c(log_hr = b, se = se, p = 2 * pnorm(-abs(b / se))) }

# ---- Q1 indicator direction ------------------------------------------------------------
step("Q1 indicator", {
  out <- dplyr::bind_rows(lapply(c(LMS, 0), function(tt) {
    D <- if (tt == 0) ST else ST[ST$lm == tt, ]; st <- if (tt == 0) " + strata(lm) + cluster(subject_id)" else ""
    f0 <- cox1(D, as.formula(paste0("Surv(tstart, tstop, status) ~ omics_avail", st)))
    f1 <- cox1(D, as.formula(paste0("Surv(tstart, tstop, status) ~ omics_avail + fio2_max + sofa", st)))
    rbind(data.frame(landmark = if (tt == 0) "stacked 7-21" else as.character(tt), model = "unadjusted", pct_with_omics = round(100 * mean(D$omics_avail), 1),
                     mort_with = round(100 * mean(D$status[D$omics_avail == 1]), 1), mort_without = round(100 * mean(D$status[D$omics_avail == 0]), 1), t(tidy1(f0, "omics_avail"))),
          data.frame(landmark = if (tt == 0) "stacked 7-21" else as.character(tt), model = "adjusted FiO2 + SOFA", pct_with_omics = NA, mort_with = NA, mort_without = NA, t(tidy1(f1, "omics_avail"))))
  }))
  save_out(out, "Q26_indicator_direction.csv", "block missingness", "Omics-available indicator: mortality with vs without omics, Cox log HR unadjusted and adjusted for FiO2 and SOFA")
  print(out, digits = 3)
})

# ---- Q2 / Q3 supermodel: wave 2 replication and module score ----------------------------------
step("Q2 Q3 supermodel", {
  sm <- function(D, v) { f <- cox1(D[!is.na(D[[v]]), ], as.formula(paste0("Surv(tstart, tstop, status) ~ `", v, "` + strata(lm) + cluster(subject_id)")))
    tidy1(f, if (is.null(f)) v else names(coef(f))[1]) }
  mz <- intersect(make.names(MODULE), names(ST))
  ST$module_IL1_innate <- rowMeans(ST[, mz, drop = FALSE], na.rm = TRUE); ST$module_IL1_innate[is.nan(ST$module_IL1_innate)] <- NA
  feats <- c(intersect(gcols, names(ST)), "module_IL1_innate")
  res <- dplyr::bind_rows(lapply(feats, function(v) { a <- sm(ST, v); w <- sm(ST[ST$wave2, ], v)
    data.frame(feature = v, log_hr_all = a[["log_hr"]], p_all = a[["p"]], log_hr_wave2 = w[["log_hr"]], p_wave2 = w[["p"]]) }))
  res$q_all <- p.adjust(res$p_all, "BH"); res$q_wave2 <- p.adjust(res$p_wave2, "BH")
  res$replicates_wave2 <- sign(res$log_hr_all) == sign(res$log_hr_wave2) & res$p_wave2 < 0.05
  res <- res[order(res$p_all), ]
  save_out(res, "Q26_supermodel_wave2_module.csv", "R2 biology; R1 (4)", "Gene supermodel in all patients vs wave 2 only (no overlap with the a priori source); IL-1 / innate module score (genes fixed from script 22)")
  key <- res[res$feature %in% c("TLR4", "IL18R1", "TPST1", "SERPINB2", "RPL14", "CXCL5", "module_IL1_innate"), ]
  print(key, digits = 3)
  nlog("  wave 2: genes p < .05 = ", sum(res$p_wave2 < .05, na.rm = TRUE), " of ", sum(!is.na(res$p_wave2)), " (", round(.05 * sum(!is.na(res$p_wave2)), 1), " expected); q < .10 = ", sum(res$q_wave2 < .1, na.rm = TRUE))
})

# ---- night 4 A predictions for Q4 to Q6 ------------------------------------------------------
fA <- list.files(N4_CK, "^A_cv5_r\\d+\\.rds$", full.names = TRUE)
PA <- dplyr::bind_rows(lapply(fA, function(f) readRDS(f)$P)); PA$rep <- as.integer(PA$rep); PA$status <- as.integer(PA$status == 1)
PA <- PA[PA$model %in% c("clinonly4", "staged_apriori", "parallel_apriori") & PA$spec %in% paste0("LM_", LMS), ]
PA$lm <- as.integer(sub("LM_", "", PA$spec))
PA <- merge(PA, ST[, c("subject_id", "lm", "sample_age", "omics_avail")], by = c("subject_id", "lm"), all.x = TRUE)
gain_tab <- function(P, label) {
  R <- P[P$model == "clinonly4", c("rep", "spec", "subject_id", "risk", "tier")]; names(R)[4:5] <- c("risk_ref", "tier_ref")
  Q <- merge(P[P$model != "clinonly4", ], R, by = c("rep", "spec", "subject_id"))
  Q %>% dplyr::group_by(spec, model, rep) %>%
    dplyr::summarise(n = dplyr::n(), events = sum(status), idi = calc_idi(risk_ref, risk, status),
                     d_lr_tier = lrd(time, status, tier) - lrd(time, status, tier_ref), d_cindex = cidx1(time, status, risk) - cidx1(time, status, risk_ref), .groups = "drop") %>%
    dplyr::group_by(spec, model) %>% dplyr::summarise(group = label, n = round(mean(n)), events = round(mean(events)),
      idi = mean(idi, na.rm = TRUE), d_lr_tier = mean(d_lr_tier, na.rm = TRUE), d_cindex = mean(d_cindex, na.rm = TRUE), .groups = "drop")
}

# ---- Q4 fresh vs old omics --------------------------------------------------------------------
step("Q4 sample age", {
  out <- dplyr::bind_rows(
    gain_tab(PA[!is.na(PA$sample_age) & PA$sample_age <= 7, ], "omics <= 7 days old"),
    gain_tab(PA[!is.na(PA$sample_age) & PA$sample_age > 7, ], "omics > 7 days old"),
    gain_tab(PA[is.na(PA$sample_age) | PA$omics_avail == 0, ], "no omics yet"),
    gain_tab(PA, "all"))
  save_out(out, "Q26_gain_by_sample_age.csv", "R1 (1)", "Out-of-fold gains (night 4 A, same predictions) by age of the omics sample at the landmark; mean of 5 repeats")
  print(as.data.frame(out[out$model == "staged_apriori", ]), digits = 3)
})

# ---- Q5 shorter horizon -----------------------------------------------------------------------
step("Q5 28 day horizon", {
  P28 <- PA; cut <- P28$lm + 28; ev <- P28$status == 1 & P28$time <= cut
  P28$status <- as.integer(ev); P28$time <- pmin(P28$time, cut)
  out <- dplyr::bind_rows(gain_tab(PA, "60 days from intubation (primary)"), gain_tab(P28, "landmark + 28 days"))
  save_out(out, "Q26_gain_28day.csv", "R1 (1); horizon", "Out-of-fold gains with follow-up cut at landmark + 28 days (tiers and risks unchanged; IDI uses 60-day risks)")
  print(as.data.frame(out[out$model == "staged_apriori", ]), digits = 3)
})

# ---- Q6 out-of-fold gene score added to the clinical tree -----------------------------------
step("Q6 gene score", {
  gz <- intersect(gcols, names(ST)); C0 <- PA[PA$model == "clinonly4", ]
  rows <- list()
  for (r in sort(unique(C0$rep))) for (tt in LMS) {
    Cr <- C0[C0$rep == r & C0$lm == tt, ]; S_t <- ST[ST$lm == tt, ]
    sc <- rep(NA_real_, nrow(Cr))
    for (f in sort(unique(Cr$fold))) {
      tr <- S_t[!S_t$subject_id %in% Cr$subject_id[Cr$fold == f], ]
      pv <- vapply(gz, function(v) { x <- tr[[v]]; if (sum(!is.na(x)) < 20) return(c(NA, NA))
        fi <- cox1(data.frame(t = tr$tstop, s = tr$status, x = x), Surv(t, s) ~ x); if (is.null(fi)) c(NA, NA) else c(coef(fi), summary(fi)$coefficients[, 5]) }, numeric(2))
      top <- head(names(sort(pv[2, ])), 4); sg <- sign(pv[1, top])
      te <- match(Cr$subject_id[Cr$fold == f], S_t$subject_id)
      Z <- sweep(as.matrix(S_t[te, top, drop = FALSE]), 2, sg, `*`); sc[Cr$fold == f] <- rowMeans(Z, na.rm = TRUE)
      rows[[length(rows) + 1]] <- data.frame(rep = r, landmark = tt, fold = f, genes = paste(top, collapse = " "))
    }
    sc[is.nan(sc)] <- NA
    D <- data.frame(t = Cr$time, s = Cr$status, clin = qlogis(pmin(pmax(Cr$risk, 0.01), 0.99)), score_f = sc)
    D <- D[!is.na(D$score_f), ]                     # patients with omics only: tests the gene content, not availability
    f0 <- cox1(D, Surv(t, s) ~ clin); f1 <- cox1(D, Surv(t, s) ~ clin + score_f)
    lr <- if (is.null(f0) || is.null(f1)) NA else 2 * (f1$loglik[2] - f0$loglik[2])
    rows[[length(rows) + 1]] <- data.frame(rep = r, landmark = tt, fold = NA, genes = NA,
      n = nrow(D), events = sum(D$s), lr_chisq = lr, p_lr = pchisq(lr, 1, lower.tail = FALSE), log_hr_score = tidy1(f1, "score_f")[["log_hr"]],
      c_clin = cidx1(D$t, D$s, stats::predict(f0, type = "lp")), c_clin_score = cidx1(D$t, D$s, stats::predict(f1, type = "lp")))
  }
  R <- dplyr::bind_rows(rows)
  res <- R[!is.na(R$lr_chisq), c("rep", "landmark", "n", "events", "lr_chisq", "p_lr", "log_hr_score", "c_clin", "c_clin_score")]
  smry <- res %>% dplyr::group_by(landmark) %>% dplyr::summarise(repeats = dplyr::n(), median_p = median(p_lr), max_p = max(p_lr),
    log_hr_score = mean(log_hr_score), d_cindex = mean(c_clin_score - c_clin), .groups = "drop")
  genes <- R[!is.na(R$genes), ] %>% dplyr::mutate(g = strsplit(genes, " ")) %>% tidyr::unnest(g) %>% dplyr::count(landmark, g, sort = TRUE)
  save_out(res, "Q26_gene_score_long.csv", "R1 (3); R2 biology", "Out-of-fold 4-gene score (chosen inside each training fold) added to the clinical tree's out-of-fold risk: LR test (1 df), patients with omics only, per repeat")
  save_out(smry, "Q26_gene_score_summary.csv", "R1 (3); R2 biology", "Median LR p across repeats and C index change from adding the in-fold gene score")
  save_out(genes, "Q26_gene_score_genes.csv", "R2 biology", "How often each gene was picked for the score across training folds")
  print(as.data.frame(smry), digits = 3); print(head(as.data.frame(genes), 15))
})
nlog("26 finished.")
