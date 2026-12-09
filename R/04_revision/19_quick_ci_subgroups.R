# Bootstrap intervals, time-dependent AUC and subgroup results from saved predictions.

R19_B <- 500; R19_SEED <- 1919
R19_MODELS <- c("staged_apriori", "staged_half_bsv", "staged_hybrid", "parallel_apriori", "parallel_half_bsv")
if (exists("R19_OVERRIDES")) for (nm in names(R19_OVERRIDES)) assign(nm, R19_OVERRIDES[[nm]])

N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = c("LM_7", "LM_14", "LM_21", "S07_14_21"))
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)

R19_LOG <- file.path(OUT_DIR, "r19_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = R19_LOG, append = TRUE); message(msg) }
step <- function(label, expr) { t0 <- Sys.time(); nlog("start ", label)
  tryCatch({ force(expr); nlog("done ", label, " (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)") },
           error = function(e) nlog("FAILED ", label, ": ", conditionMessage(e))) }

fA <- list.files(file.path(OUT_DIR, "night4_ck"), "^A_cv5_r\\d+\\.rds$", full.names = TRUE)
if (!length(fA)) stop("night 4 A checkpoints not found in revision_out/night4_ck")
PA <- dplyr::bind_rows(lapply(fA, function(f) readRDS(f)$P))
PA$rep <- as.integer(PA$rep)
ref <- PA[PA$model == "clinonly4", c("rep", "spec", "fold", "key", "risk", "tier")]
names(ref)[5:6] <- c("risk_ref", "tier_ref")
PA <- merge(PA[PA$model %in% R19_MODELS, ], ref, by = c("rep", "spec", "fold", "key"))
nlog("loaded ", length(fA), " repeats; ", nrow(PA), " prediction rows; models: ", paste(unique(PA$model), collapse = ", "))

# deltas on one set of rows (one repeat): IDI, tier log rank chi2/df, C index
cidx1 <- function(t, s, r) { if (length(unique(r)) < 2) return(0.5)
  tryCatch(survival::concordance(Surv(t, s) ~ r, reverse = TRUE)$concordance, error = function(e) NA_real_) }
deltas <- function(Q) c(
  idi = calc_idi(Q$risk_ref, Q$risk, Q$status),
  d_lr_tier = unname(logrank_per_df(Q$time, Q$status, Q$tier)[["chisq_per_df"]] - logrank_per_df(Q$time, Q$status, Q$tier_ref)[["chisq_per_df"]]),
  d_cindex = cidx1(Q$time, Q$status, Q$risk) - cidx1(Q$time, Q$status, Q$risk_ref))
avg_over_reps <- function(Q) colMeans(do.call(rbind, lapply(split(Q, Q$rep), deltas)), na.rm = TRUE)

# ---- 1. subject-level bootstrap CIs ------------------------------------------------
step("1 bootstrap CIs", {
  out <- list()
  for (g in split(PA, list(PA$spec, PA$model), drop = TRUE)) {
    est <- avg_over_reps(g)
    subj <- unique(g$subject_id); idx <- split(seq_len(nrow(g)), g$subject_id)
    set.seed(R19_SEED)
    bt <- t(vapply(seq_len(R19_B), function(b) {
      s <- sample(subj, length(subj), replace = TRUE)
      rows <- unlist(idx[s], use.names = FALSE)
      avg_over_reps(g[rows, ])
    }, numeric(3)))
    out[[length(out) + 1]] <- data.frame(spec = g$spec[1], model = g$model[1], metric = names(est), estimate = unname(est),
      ci_lo = apply(bt, 2, quantile, .025, na.rm = TRUE), ci_hi = apply(bt, 2, quantile, .975, na.rm = TRUE),
      boot_pr_gt0 = colMeans(bt > 0, na.rm = TRUE), row.names = NULL)
    nlog("  ", g$spec[1], " ", g$model[1], " done")
  }
  CI <- dplyr::bind_rows(out)
  save_out(CI, "R19_bootstrap_ci.csv", "R2 Major 1", "Subject-level bootstrap 95% CI of out-of-fold deltas vs clinical tree (nested 5-fold x 5, averaged over repeats)")
  print(CI[CI$model %in% c("staged_apriori", "staged_half_bsv"), ], digits = 3)
})

# ---- 2. time-dependent AUC (IPCW cumulative/dynamic at each row's horizon) ------------
auc_h <- function(t, s, r, h) {
  ok <- !is.na(r); t <- t[ok]; s <- s[ok]; r <- r[ok]
  cs <- survfit(Surv(t, 1 - s) ~ 1); G <- function(x) pmax(c(1, cs$surv)[findInterval(x, cs$time) + 1], 1e-3)
  ca <- which(s == 1 & t <= h); co <- which(t >= h & !(s == 1 & t <= h))   # survivors are censored exactly at the horizon
  if (!length(ca) || !length(co)) return(NA_real_)
  wc <- 1 / G(t[ca] - 1e-8); wo <- 1 / G(h)
  cmp <- outer(r[ca], r[co], function(a, b) (a > b) + 0.5 * (a == b))
  sum(wc * cmp * wo) / (sum(wc) * length(co) * wo)
}
step("2 time-dependent AUC", {
  base <- PA[!duplicated(PA[, c("rep", "spec", "fold", "key")]), ]; base$model <- "clinonly4"; base$risk <- base$risk_ref
  ALL <- rbind(PA[, names(base)], base)
  AU <- dplyr::bind_rows(lapply(split(ALL, list(ALL$rep, ALL$spec, ALL$model), drop = TRUE), function(Q) {
    per_lm <- lapply(split(Q, Q$row_lm), function(z) c(auc = auc_h(z$time, z$status, z$risk, z$h[1]), n = nrow(z)))
    m <- do.call(rbind, per_lm)
    data.frame(rep = Q$rep[1], spec = Q$spec[1], model = Q$model[1], tdauc = stats::weighted.mean(m[, "auc"], m[, "n"], na.rm = TRUE))
  }))
  r0 <- AU[AU$model == "clinonly4", c("rep", "spec", "tdauc")]; names(r0)[3] <- "tdauc_ref"
  AU <- merge(AU, r0, by = c("rep", "spec")); AU$d_tdauc <- AU$tdauc - AU$tdauc_ref
  S <- AU %>% dplyr::group_by(spec, model) %>% dplyr::summarise(repeats = dplyr::n(), tdauc = mean(tdauc), d_tdauc = mean(d_tdauc),
                                                                 positive = sum(d_tdauc > 0), .groups = "drop")
  save_out(S, "R19_tdauc.csv", "R2 Major 3", "Out-of-fold time-dependent AUC at the 60 day horizon (IPCW cumulative/dynamic; stacks averaged over landmarks), nested 5-fold x 5")
  print(as.data.frame(S), digits = 3)
})

# ---- 3. subgroups ----------------------------------------------------------------------
step("3 subgroups", {
  B <- as.data.frame(baseclin2); B$subject_id <- as.character(B$subject_id); B <- B[!duplicated(B$subject_id), ]
  info <- data.frame(subject_id = B$subject_id,
                     age_group = ifelse(B$age >= 65, "age >= 65", "age < 65"),
                     sex = paste("sex", as.character(B$sex)))
  info$wave <- paste("wave", VAL_SUBJ$wave[match(info$subject_id, VAL_SUBJ$subject_id)])
  Q <- merge(PA, info, by = "subject_id")
  out <- list()
  for (v in c("age_group", "sex", "wave")) for (lv in sort(unique(Q[[v]]))) {
    Z <- Q[Q[[v]] == lv, ]
    for (g in split(Z, list(Z$spec, Z$model), drop = TRUE)) {
      if (sum(g$status) / length(unique(g$rep)) < 5) next
      e <- avg_over_reps(g)
      out[[length(out) + 1]] <- data.frame(subgroup = v, level = lv, spec = g$spec[1], model = g$model[1],
        n = round(nrow(g) / length(unique(g$rep))), events = round(sum(g$status) / length(unique(g$rep))),
        idi = e[["idi"]], d_lr_tier = e[["d_lr_tier"]], d_cindex = e[["d_cindex"]])
    }
  }
  SG <- dplyr::bind_rows(out)
  save_out(SG, "R19_subgroups.csv", "TRIPOD+AI fairness", "Out-of-fold deltas vs clinical tree by age group, sex and wave (nested 5-fold x 5, averaged over repeats; cells with < 5 events dropped)")
  print(SG[SG$model == "staged_apriori", ], digits = 3)
})

# ---- 4. checks ---------------------------------------------------------------------------
step("4 checks", {
  txt <- character(0); add <- function(...) { txt <<- c(txt, paste0(...)); message(paste0(...)) }
  fa <- setNames(lapply(c(7, 14, 21), function(tt) list(taxa = intersect(domain_taxa_all, rownames(microbiome_matrix_bin)),
                                                         genes = intersect(domain_genes_all, rownames(transcriptome_matrix)))), paste0("LM_", c(7, 14, 21)))
  tr <- build_lm_union(S_ALL, c(7, 14, 21), "bsv_apriori", fa, slopes = FALSE)
  for (sp in SPECS) {
    d <- spec_df(tr, sp, "LOCF"); if (is.null(d)) next
    d2 <- d[, setdiff(names(d), c("subject_id", "post_intub_daynum")), drop = FALSE]
    pl <- get_pools(d2, sp$name, "LOCF", feats = tr$feats[[paste0("LM_", sp$lms[1])]])
    sev <- grep("sofa|apache|saps|charlson", c(pl$clin, pl$omic), value = TRUE, ignore.case = TRUE)
    add(sp$name, ": ", length(pl$clin), " clinical candidates; severity scores in pools: ", if (length(sev)) paste(sev, collapse = ", ") else "none",
        "; age in clinical pool: ", "age" %in% pl$clin, "; sex: ", "sex" %in% pl$clin)
  }
  f15 <- file.path(OUT_DIR, "R15_included_vs_excluded.csv")
  if (file.exists(f15)) { x <- read.csv(f15); m <- x[grepl("outcome|death|dead", x$variable, ignore.case = TRUE), ]
    add("Included vs excluded, outcome rows: ", if (nrow(m)) paste(apply(m, 1, paste, collapse = " | "), collapse = " ;; ") else "none (mortality not in table)") }
  B0 <- as.data.frame(baseclin); B0$subject_id <- as.character(B0$subject_id); B0 <- B0[!duplicated(B0$subject_id), ]
  if ("outcome_dead_or_alive" %in% names(B0)) {
    g <- ifelse(B0$subject_id %in% VAL_SUBJ$subject_id, "included", "excluded"); dead <- B0$outcome_dead_or_alive == "Dead"
    tb <- table(g, dead); p <- tryCatch(fisher.test(tb)$p.value, error = function(e) NA)
    add("Hospital mortality: included ", sum(dead[g == "included"], na.rm = TRUE), "/", sum(g == "included"), " (", round(100 * mean(dead[g == "included"], na.rm = TRUE)), "%), excluded ",
        sum(dead[g == "excluded"], na.rm = TRUE), "/", sum(g == "excluded"), " (", round(100 * mean(dead[g == "excluded"], na.rm = TRUE)), "%), Fisher p = ", signif(p, 2)) }
  fq <- file.path(OUT_DIR, "Q_mefisto_log.csv")
  if (file.exists(fq)) { q <- read.csv(fq); cv <- intersect(c("converged", "ok", "status"), names(q))
    add("In-fold MEFISTO fits (script 08): ", nrow(q), if (length(cv)) paste0("; converged: ", sum(as.logical(q[[cv[1]]]), na.rm = TRUE)) else paste0("; columns: ", paste(names(q), collapse = ", "))) }
  l4 <- file.path(OUT_DIR, "night4_progress.log")
  if (file.exists(l4)) { L <- readLines(l4)
    add("Night 4 A folds: ", sum(grepl("A rep .* fold .* done", L)), " fold lines, ", sum(grepl("MEFISTO unavailable", L)), " with MEFISTO unavailable") }
  writeLines(txt, file.path(OUT_DIR, "R19_checks.txt"))
})
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("19 finished.")
