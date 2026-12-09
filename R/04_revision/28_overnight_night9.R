# External cohorts, permutation test and time-aware hazard ratio on the 10-fold design.

N9_PERM_B <- 300; N9_EXT_REPS <- 1:10; N9_SIM_SEEDS <- 1:30; N9_SIM_N <- c(150, 300); N9_SIM_K <- c(3, 5, 10)
if (exists("N9_OVERRIDES")) for (nm in names(N9_OVERRIDES)) assign(nm, N9_OVERRIDES[[nm]])
N9_JOBS <- get0("N9_JOBS", ifnotfound = c("EXT", "PERM", "SIM"))

N8_JOBS <- character(0); source("25_overnight_night8.R")          # COVID helpers (build_pair, relab, keep_cols, lrd, ...)
N9_CK <- file.path(OUT_DIR, "night9_ck"); dir.create(N9_CK, recursive = TRUE, showWarnings = FALSE)
N9_LOG <- file.path(OUT_DIR, "night9_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = N9_LOG, append = TRUE); message(msg) }
step9 <- function(label, expr) { if (!label %in% N9_JOBS) return(invisible(NULL)); t0 <- Sys.time(); nlog("start ", label)
  tryCatch({ force(expr); nlog("done ", label, " (", mins(t0), " min)") },
           error = function(e) { restore_omics(); nlog("FAILED ", label, ": ", conditionMessage(e)) }) }
dec <- file.path(OUT_DIR, "N9_declaration.txt")
if (!file.exists(dec)) writeLines(c(paste("Declared:", format(Sys.time())),
  "EXT: TEDDY and HMP2, repeated 10-fold CV x 10, all six integrated variants reported; tier log-rank gain and time-aware HR",
  "     (strata = landmark, robust SE by subject); TEDDY full, half without omics, one sample carried forward.",
  "PERM: COVID 10-fold (repeat 1 folds), omics shuffled across patients, whole pipeline refit, 300 permutations;",
  "     statistics: day 14 tier gain and days 7-21 HR, staged and parallel; uncorrected and max-corrected p.",
  "SIM: plasmode on HMP2 omics; null, clinical only, omics signal; n = 150 and 300; 3-, 5-, 10-fold; 30 seeds;",
  "     rejection rate of the HR test (p < 0.05, HR > 1) and mean tier gain, all variants reported."), dec)

# ---- external-cohort helpers (script 18 loaded in its own environment) --------------------------------
EXT <- new.env(parent = globalenv())
assign("EXT_DEFINE_ONLY", TRUE, envir = EXT); assign("EXT_OVERRIDES", list(EXT_CORES = 1, EXT_OUT = file.path(OUT_DIR, "ext")), envir = EXT)
sys.source("18_external_cohorts.R", envir = EXT)
lgz <- function(x) as.numeric(scale(qlogis(pmin(pmax(x, 0.005), 0.995))))
# time-aware HR on external-cohort predictions (landmark specs only; times are from the landmark)
hr_ext <- function(P, specs) {
  P <- P[!grepl("^S_", P$spec), ]
  P$subject <- mapply(function(sn, r) specs[[sn]]$subject_id[r], P$spec, P$row_id)
  C <- P[P$model == "clin", c("rep", "spec", "row_id", "risk")]; names(C)[4] <- "r_clin"
  dplyr::bind_rows(lapply(setdiff(unique(P$model), "clin"), function(m) {
    D <- merge(P[P$model == m, ], C, by = c("rep", "spec", "row_id")); D$z_int <- lgz(D$risk); D$z_clin <- lgz(D$r_clin)
    f <- tryCatch(survival::coxph(Surv(time, status) ~ z_int + z_clin + strata(spec) + cluster(subject), data = D), error = function(e) NULL)
    if (is.null(f)) return(NULL); b <- unname(coef(f)["z_int"]); se <- sqrt(f$var[1, 1])
    data.frame(model = m, hr = exp(b), ci_lo = exp(b - 1.96 * se), ci_hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)))
  }))
}

# ==============================================================================
# EXT: TEDDY and HMP2 with the declared 10-fold design
# ==============================================================================
step9("EXT", {
  assign("EXT_K", 10, envir = EXT)
  for (nm in c("TEDDY", "HMP2")) {
    co <- tryCatch(EXT$load_cohort(nm), error = function(e) { nlog("  cannot load ", nm, ": ", conditionMessage(e)); NULL }); if (is.null(co)) next
    om <- unique(unlist(lapply(co$D, function(d) grep("_(tm|gm)$", names(d), value = TRUE)))); subj <- sort(unique(unlist(lapply(co$D, `[[`, "subject_id"))))
    has_om <- function(d) rowSums(!is.na(d[, intersect(om, names(d)), drop = FALSE])) > 0
    mask <- function(D) { set.seed(N8_SEED); drop <- sample(subj, round(.5 * length(subj)))
      lapply(D, function(d) { oc <- intersect(om, names(d)); d[d$subject_id %in% drop, oc] <- NA; d }) }
    single <- function(D) { first <- NULL
      for (l in names(D)) { d <- D[[l]]; oc <- intersect(om, names(d))
        if (!is.null(first)) { m <- match(d$subject_id, first$subject_id); ix <- which(!is.na(m)); cc <- intersect(oc, names(first)); d[ix, cc] <- first[m[ix], cc] }
        new <- d[has_om(d) & !(d$subject_id %in% if (is.null(first)) character(0) else first$subject_id), c("subject_id", oc), drop = FALSE]
        first <- if (is.null(first)) new else dplyr::bind_rows(first, new); D[[l]] <- d }
      D }
    SC <- if (nm == "TEDDY") list(full = identity, half_no_omics = mask, one_sample = single) else list(full = identity)
    for (sn in names(SC)) {
      ck <- file.path(N9_CK, sprintf("EXT_%s_%s.rds", nm, sn)); if (file.exists(ck)) next
      t0 <- Sys.time(); specs <- EXT$make_specs(SC[[sn]](co$D))
      res <- EXT$run_design(specs, co$clin, co$h, N9_EXT_REPS, EXT$EXT_SEED + 900)
      saveRDS(list(M = cbind(cohort = nm, scenario = sn, EXT$eval_P(res$P)), HR = cbind(cohort = nm, scenario = sn, hr_ext(res$P, specs))), ck)
      nlog("  EXT ", nm, " ", sn, " done (", mins(t0), " min)")
    }
  }
  X <- lapply(list.files(N9_CK, "^EXT_.*\\.rds$", full.names = TRUE), readRDS)
  M <- dplyr::bind_rows(lapply(X, `[[`, "M")); HR <- dplyr::bind_rows(lapply(X, `[[`, "HR"))
  S <- EXT$summarise_M(M, c("cohort", "scenario"))
  save_out(S[S$metric %in% c("idi", "d_lr_tier", "d_cindex"), ], "N9_EXT_cv10.csv", "R3 generalizability (declared 10-fold)", "TEDDY / HMP2, repeated 10-fold CV x 10: gains over the clinical tree, all variants")
  save_out(HR, "N9_EXT_time_aware_HR.csv", "R3 generalizability (declared 10-fold)", "Time-aware HR per SD of integrated-tree held-out risk adjusted for clinical-tree risk (strata = landmark, robust SE by subject)")
  print(HR, digits = 3)
})

# ==============================================================================
# PERM: COVID permutation test for the 10-fold headline
# ==============================================================================
perm10 <- function(seed) {
  if (!is.null(seed)) permute_omics(seed); on.exit(restore_omics())
  fid <- make_folds(VAL_SUBJ$strat, 10, VAL_SEED + 1000 + 1)              # = declared rerun, repeat 1
  P <- dplyr::bind_rows(lapply(1:10, function(f) { b <- build_pair(S_ALL[fid != f], S_ALL[fid == f])
    relab(fit_predict(b$tr, list(test = b$te), fold = f)$preds$test, "apriori")[, keep_cols] }))
  P <- P[P$model %in% c("clinonly4", "staged_apriori", "parallel_apriori"), ]; P$status <- as.integer(P$status == 1)
  out <- list()
  for (m in c("staged_apriori", "parallel_apriori")) {
    q <- P[P$spec == "LM_14", ]
    dl <- lrd(q$time[q$model == m], q$status[q$model == m], q$tier[q$model == m]) - lrd(q$time[q$model == "clinonly4"], q$status[q$model == "clinonly4"], q$tier[q$model == "clinonly4"])
    S <- P[P$spec %in% c("LM_7", "LM_14", "LM_21"), ]; C <- S[S$model == "clinonly4", c("spec", "subject_id", "risk")]; names(C)[3] <- "r_clin"
    D <- merge(S[S$model == m, ], C, by = c("spec", "subject_id")); D$z_int <- lgz(D$risk); D$z_clin <- lgz(D$r_clin)
    D$lm <- as.integer(sub("LM_", "", D$spec)); D$tstop <- pmax(pmin(D$time, HORIZON), D$lm + 0.5)
    f <- survival::coxph(Surv(lm, tstop, status) ~ z_int + z_clin + strata(lm) + cluster(subject_id), data = D)
    out[[m]] <- data.frame(model = m, d_lr_tier_14 = dl, log_hr = unname(coef(f)["z_int"]), z_hr = unname(coef(f)["z_int"]) / sqrt(f$var[1, 1]))
  }
  dplyr::bind_rows(out)
}
step9("PERM", {
  t0 <- Sys.time()
  for (b in 0:N9_PERM_B) {
    ck <- file.path(N9_CK, sprintf("PERM_%03d.rds", b)); if (file.exists(ck)) next
    st <- tryCatch(perm10(if (b == 0) NULL else N4_SEED + 9000 + b), error = function(e) { restore_omics(); nlog("  perm ", b, " failed: ", conditionMessage(e)); NULL })
    if (!is.null(st)) saveRDS(cbind(perm = b, st), ck)
    if (b %% 10 == 0) nlog("  PERM ", b, "/", N9_PERM_B, " (", mins(t0), " min)")
  }
  E <- dplyr::bind_rows(lapply(list.files(N9_CK, "^PERM_\\d+\\.rds$", full.names = TRUE), readRDS))
  obs <- E[E$perm == 0, ]; nul <- E[E$perm > 0, ]
  mx <- nul %>% dplyr::group_by(perm) %>% dplyr::summarise(m_dl = max(d_lr_tier_14), m_hr = max(log_hr), .groups = "drop")
  # max over the four statistics after putting each on its null scale (rank-based)
  rk <- function(x, ref) vapply(x, function(v) mean(ref >= v), numeric(1))
  pv <- dplyr::bind_rows(lapply(seq_len(nrow(obs)), function(i) { o <- obs[i, ]; z <- nul[nul$model == o$model, ]
    data.frame(model = o$model, n_perm = nrow(z), obs_d_lr_tier_14 = o$d_lr_tier_14,
               p_d_lr_tier_14 = (1 + sum(z$d_lr_tier_14 >= o$d_lr_tier_14)) / (1 + nrow(z)),
               obs_hr = exp(o$log_hr), p_hr = (1 + sum(z$log_hr >= o$log_hr)) / (1 + nrow(z)),
               p_d_lr_maxcorr = (1 + sum(mx$m_dl >= o$d_lr_tier_14)) / (1 + nrow(mx)), p_hr_maxcorr = (1 + sum(mx$m_hr >= o$log_hr)) / (1 + nrow(mx))) }))
  save_out(pv, "N9_PERM_cv10.csv", "R1 (4); primary result", "Out-of-fold permutation test (10-fold, whole pipeline refit): day 14 tier gain and days 7-21 time-aware HR; uncorrected and max-corrected over models")
  print(pv, digits = 3)
})

# ==============================================================================
# SIM: does the HR test hold its error rate, and which CV design is best?
# ==============================================================================
step9("SIM", {
  if (!file.exists("hmp2_setup_cache.rds")) stop("hmp2_setup_cache.rds not found")
  base <- as.data.frame(readRDS("hmp2_setup_cache.rds")$datasets[["8"]]); base <- base[, grep("_(tm|gm)$", names(base)), drop = FALSE]
  sim_clin <- c("age", "sex", "BMI", "Disease_course", "smoking.status")
  for (n in N9_SIM_N) for (sc in c("null", "clinical_only", "omics_signal")) for (k in N9_SIM_K) {
    ck <- file.path(N9_CK, sprintf("SIM_%s_n%d_k%d.rds", sc, n, k)); if (file.exists(ck)) next
    t0 <- Sys.time(); assign("EXT_K", k, envir = EXT)
    per <- lapply(N9_SIM_SEEDS, function(s) tryCatch({
      sd <- 90000 + 1000 * match(sc, c("null", "clinical_only", "omics_signal")) + 10 * n + s
      g <- EXT$gen_sim(base, n, sd, sc)
      d <- EXT$prep_lm(g$d, "8", EXT$SIM_H); d$row_id <- seq_len(nrow(d)); specs <- list(SIM = d)
      res <- EXT$run_design(specs, sim_clin, EXT$SIM_H, 1L, sd, ks = c(25, Inf))
      M <- EXT$eval_P(res$P); M <- M[M$model != "clin", c("model", "events", "idi", "d_lr_tier", "d_cindex")]
      P <- res$P; C <- P[P$model == "clin", c("row_id", "risk")]; names(C)[2] <- "r_clin"
      H <- dplyr::bind_rows(lapply(setdiff(unique(P$model), "clin"), function(m) { D <- merge(P[P$model == m, ], C, by = "row_id")
        D$z_int <- lgz(D$risk); D$z_clin <- lgz(D$r_clin)
        f <- tryCatch(survival::coxph(Surv(time, status) ~ z_int + z_clin, data = D), error = function(e) NULL)
        if (is.null(f) || !is.finite(coef(f)[1])) return(data.frame(model = m, log_hr = NA, p_hr = NA))
        data.frame(model = m, log_hr = unname(coef(f)[1]), p_hr = summary(f)$coefficients[1, 5]) }))
      cbind(scenario = sc, n = n, k = k, seed = s, merge(M, H, by = "model"))
    }, error = function(e) NULL))
    L <- dplyr::bind_rows(per); saveRDS(L, ck)
    nlog("  SIM ", sc, " n=", n, " k=", k, " done (", mins(t0), " min, ", length(unique(L$seed)), " seeds)")
  }
  L <- dplyr::bind_rows(lapply(list.files(N9_CK, "^SIM_.*\\.rds$", full.names = TRUE), readRDS))
  S <- L %>% dplyr::group_by(scenario, n, k, model) %>%
    dplyr::summarise(seeds = dplyr::n(), events = round(mean(events)), hr_test_rejects = mean(p_hr < .05 & log_hr > 0, na.rm = TRUE),
                     mean_hr = exp(mean(log_hr, na.rm = TRUE)), mean_d_lr_tier = mean(d_lr_tier, na.rm = TRUE), pct_d_lr_gt0 = 100 * mean(d_lr_tier > 0, na.rm = TRUE),
                     mean_idi = mean(idi, na.rm = TRUE), .groups = "drop")
  save_out(S, "N9_SIM_hr_and_cv.csv", "HR test validity; CV design", "Plasmode simulation: rejection rate of the time-aware HR test (type I error under null / clinical only, power under omics signal) and mean tier gain by CV design")
  print(as.data.frame(S), digits = 3)
})
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Night 9 finished.")
