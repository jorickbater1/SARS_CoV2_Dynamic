# Main out-of-fold analysis: repeated 10-fold cross validation (20 repeats).

C27_REPS <- 1:20; C27_K <- 10
N8_JOBS <- character(0)                         # load night 8 helpers only (delta_ci, build_pair, relab, ...)
source("25_overnight_night8.R")
C27_CK <- file.path(OUT_DIR, "cv10_ck"); dir.create(C27_CK, recursive = TRUE, showWarnings = FALSE)
C27_LOG <- file.path(OUT_DIR, "c27_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = C27_LOG, append = TRUE); message(msg) }

dec <- file.path(OUT_DIR, "C27_declaration.txt")
if (!file.exists(dec)) writeLines(c(paste("Declared:", format(Sys.time())),
  "One rerun, reported whatever it shows: repeated stratified 10-fold CV x 20, a priori pipeline refit in every fold.",
  "Comparison: staged and parallel trees vs clinical tree at days 7, 14, 21 and stacked; tier log rank chi2/df, IDI, C index.",
  "Two-sided 95% patient bootstrap CI (500 draws); reported next to the nested 5-fold x 5 result.",
  "Declared secondary (time-aware): landmark supermodel Cox on the out-of-fold predictions, days 7, 14, 21 stacked,",
  "strata = landmark, entry at the landmark, robust SE clustered on patient: HR per SD of the integrated tree's",
  "out-of-fold risk (logit), adjusted for the clinical tree's out-of-fold risk (logit). Two-sided 95% CI."), dec)

for (r in C27_REPS) {
  ck <- file.path(C27_CK, sprintf("r%02d.rds", r)); if (file.exists(ck)) next
  t0 <- Sys.time(); fid <- make_folds(VAL_SUBJ$strat, C27_K, VAL_SEED + 1000 + r); P <- list()
  for (f in seq_len(C27_K)) {
    b <- build_pair(S_ALL[fid != f], S_ALL[fid == f])
    P[[f]] <- relab(fit_predict(b$tr, list(test = b$te), fold = f)$preds$test, "apriori")[, keep_cols]
    gc(verbose = FALSE)
  }
  saveRDS(cbind(rep = r, dplyr::bind_rows(P)), ck)
  nlog("10-fold repeat ", r, " done (", mins(t0), " min)")
}
P10 <- dplyr::bind_rows(lapply(list.files(C27_CK, "^r\\d+\\.rds$", full.names = TRUE), readRDS))
P10 <- P10[P10$model %in% c("clinonly4", "staged_apriori", "parallel_apriori"), ]
mods <- c("staged_apriori", "parallel_apriori")
one_sided <- function(D, label) { x <- delta_ci(D, mods, label = label, alpha = 0.10)        # 90% two-sided = 95% one-sided lower bound
  x$one_sided_95_lower <- x$ci_lo; x[, c("analysis", "spec", "model", "metric", "one_sided_95_lower")] }
out <- dplyr::bind_rows(delta_ci(P10, mods, label = "10-fold x 20 (declared)"), delta_ci(PA, mods, label = "nested 5-fold x 5 (night 4 A)"))
os  <- dplyr::bind_rows(one_sided(P10, "10-fold x 20 (declared)"), one_sided(PA, "nested 5-fold x 5 (night 4 A)"))
out <- merge(out, os, by = c("analysis", "spec", "model", "metric"), all.x = TRUE)
save_out(out, "C27_cv10_gains.csv", "R1 (3); primary result", "Declared rerun: 10-fold x 20 vs nested 5-fold x 5; two-sided 95% and one-sided 95% patient bootstrap bounds")
print(as.data.frame(out[out$metric %in% c("d_lr_tier", "idi") & out$spec %in% c("LM_14", "LM_21", "S07_14_21"),
                        c("analysis", "spec", "model", "metric", "estimate", "ci_lo", "ci_hi", "boot_pr_gt0", "one_sided_95_lower")]), digits = 3)

# ---- declared secondary: landmark supermodel on out-of-fold risks ------------------------------
lsm <- function(P, label) dplyr::bind_rows(lapply(mods, function(m) {
  P <- P[P$spec %in% c("LM_7", "LM_14", "LM_21"), ]; P$status <- as.integer(P$status == 1)
  C <- P[P$model == "clinonly4", c("rep", "spec", "subject_id", "risk")]; names(C)[4] <- "r_clin"
  D <- merge(P[P$model == m, ], C, by = c("rep", "spec", "subject_id"))
  lg <- function(x) qlogis(pmin(pmax(x, 0.005), 0.995))
  D$z_int <- as.numeric(scale(lg(D$risk))); D$z_clin <- as.numeric(scale(lg(D$r_clin)))
  D$lm <- as.integer(sub("LM_", "", D$spec)); D$tstop <- pmax(pmin(D$time, HORIZON), D$lm + 0.5)
  f <- survival::coxph(Surv(lm, tstop, status) ~ z_int + z_clin + strata(lm) + cluster(subject_id), data = D)
  b <- unname(coef(f)["z_int"]); se <- sqrt(f$var[1, 1])
  data.frame(analysis = label, model = m, repeats = length(unique(D$rep)), rows_per_rep = round(nrow(D) / length(unique(D$rep))),
             hr_per_sd = exp(b), ci_lo = exp(b - 1.96 * se), ci_hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)),
             hr_clin_per_sd = exp(unname(coef(f)["z_clin"])))
}))
L <- dplyr::bind_rows(lsm(P10, "10-fold x 20 (declared)"), lsm(PA, "nested 5-fold x 5 (night 4 A)"))
save_out(L, "C27_landmark_supermodel.csv", "R1 (3); primary result (time-aware)",
         "Declared secondary: days 7-21 stacked Cox on out-of-fold risks, strata = landmark, robust SE by patient; HR per SD of integrated-tree risk adjusted for clinical-tree risk")
print(L, digits = 3)
nlog("27 finished.")
