# Supplementary analyses on the 10-fold design.

N10_SPL_REPS <- 1:15; N10_VEN_REPS <- 1:5; N10_TRE_REPS <- 1:5; N10_RAND_B <- 500; N10_K <- 10
if (exists("N10_OVERRIDES")) for (nm in names(N10_OVERRIDES)) assign(nm, N10_OVERRIDES[[nm]])
N10_JOBS <- get0("N10_JOBS", ifnotfound = c("SUM", "SPL", "VEN", "TRE", "RND"))

N8_JOBS <- character(0); source("25_overnight_night8.R")          # helpers: build_pair, relab, keep_cols, delta_ci, dstats, lrd
N10_CK <- file.path(OUT_DIR, "night10_ck"); dir.create(N10_CK, recursive = TRUE, showWarnings = FALSE)
N10_LOG <- file.path(OUT_DIR, "night10_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = N10_LOG, append = TRUE); message(msg) }
step10 <- function(label, expr) { if (!label %in% N10_JOBS) return(invisible(NULL)); t0 <- Sys.time(); nlog("start ", label)
  tryCatch({ force(expr); nlog("done ", label, " (", mins(t0), " min)") },
           error = function(e) { restore_omics(); vent_off(); tree_off(); nlog("FAILED ", label, ": ", conditionMessage(e)) }) }
dec <- file.path(OUT_DIR, "N10_declaration.txt")
if (!file.exists(dec)) writeLines(c(paste("Declared:", format(Sys.time())),
  "All supplementary analyses moved to the declared 10-fold design (same folds as 27_cv10_declared.R); reported whatever they show.",
  "SUM: calibration by tertile, wave 2 patients only and subgroups from the saved 10-fold x 20 predictions.",
  "SPL: split recurrence over 150 training-fold trees (10-fold x 15). VEN: ventilated risk set, 10-fold x 5.",
  "TRE: deeper trees (+1 level) and larger leaves (>= 15), 10-fold x 5. RND: random feature sets, 10-fold, repeat 1 folds."), dec)

MODS <- c("staged_apriori", "parallel_apriori"); SPECS10 <- c("LM_7", "LM_14", "LM_21", "S07_14_21")
folds10 <- function(r) make_folds(VAL_SUBJ$strat, N10_K, VAL_SEED + 1000 + r)          # = 27_cv10_declared.R
run10 <- function(r, feats = NULL, keep_splits = FALSE) {
  fid <- folds10(r); P <- list(); S <- list()
  for (f in seq_len(N10_K)) {
    tr_s <- S_ALL[fid != f]; te_s <- S_ALL[fid == f]
    if (is.null(feats)) b <- build_pair(tr_s, te_s) else {
      tr <- build_lm_union(tr_s, N4_LMS, "bsv_apriori", feats, slopes = FALSE)
      b <- list(tr = tr, te = build_lm_union(te_s, N4_LMS, "bsv_apriori", tr$feats, slopes = FALSE)) }
    out <- fit_predict(b$tr, list(test = b$te), fold = f)
    P[[f]] <- relab(out$preds$test, "apriori")[, keep_cols]
    if (keep_splits && !is.null(out$splits) && nrow(out$splits)) S[[f]] <- cbind(rep = r, out$splits)
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P); P$rep <- r
  list(P = P[P$model %in% c("clinonly4", MODS), ], S = dplyr::bind_rows(S))
}
P10 <- dplyr::bind_rows(lapply(list.files(file.path(OUT_DIR, "cv10_ck"), "^r\\d+\\.rds$", full.names = TRUE), readRDS))
P10 <- P10[P10$model %in% c("clinonly4", MODS), ]

# ==============================================================================
# SUM: no refit
# ==============================================================================
step10("SUM", {
  B <- as.data.frame(baseclin2); B$subject_id <- as.character(B$subject_id); B <- B[!duplicated(B$subject_id), ]
  info <- data.frame(subject_id = B$subject_id, age_group = ifelse(B$age >= 65, "age >= 65", "age < 65"),
                     sex = paste("sex", as.character(B$sex)))
  info$wave <- paste("wave", VAL_SUBJ$wave[match(info$subject_id, VAL_SUBJ$subject_id)])
  save_out(info, "N10_subject_info.csv", "figures", "age group, sex and wave per subject")
  P10$subject_id <- as.character(P10$subject_id)
  # wave 2 patients only (held out from the full-cohort 10-fold fits)
  w2 <- info$subject_id[info$wave == "wave Second"]; if (!length(w2)) stop("no wave 2 subjects found: check VAL_SUBJ$wave labels")
  W2 <- delta_ci(P10[P10$subject_id %in% w2, ], MODS, label = "Wave 2 patients only", B = 200)
  save_out(W2, "N10_wave2.csv", "R1 (4) overlap", "10-fold x 20 held-out predictions restricted to wave 2 patients; patient bootstrap CI")
  # subgroups (descriptive; mean over repeats, cells with < 5 events dropped)
  Q <- merge(P10, info, by = "subject_id"); Q$status <- as.integer(Q$status == 1)
  R <- Q[Q$model == "clinonly4", c("rep", "spec", "subject_id", "row_lm", "risk", "tier")]; names(R)[5:6] <- c("risk_ref", "tier_ref")
  Q <- merge(Q[Q$model %in% MODS, ], R, by = c("rep", "spec", "subject_id", "row_lm"))
  SG <- list()
  for (v in c("age_group", "sex", "wave")) for (lv in sort(unique(Q[[v]]))) for (g in split(Q[Q[[v]] == lv, ], list(Q$spec[Q[[v]] == lv], Q$model[Q[[v]] == lv]), drop = TRUE)) {
    if (sum(g$status) / length(unique(g$rep)) < 5) next
    e <- colMeans(do.call(rbind, lapply(split(g, g$rep), dstats)), na.rm = TRUE)
    SG[[length(SG) + 1]] <- data.frame(subgroup = v, level = lv, spec = g$spec[1], model = g$model[1],
      events = round(sum(g$status) / length(unique(g$rep))), idi = e[["idi"]], d_lr_tier = e[["d_lr_tier"]], d_cindex = e[["d_cindex"]])
  }
  save_out(dplyr::bind_rows(SG), "N10_subgroups.csv", "TRIPOD+AI fairness", "10-fold x 20: gains vs clinical tree by age group, sex and wave (mean over repeats)")
  # calibration: tertiles of held-out risk within each repeat, KM observed 60-day risk
  CA <- P10 %>% dplyr::filter(spec %in% c("LM_7", "LM_14", "LM_21")) %>% dplyr::mutate(status = as.integer(status == 1)) %>%
    dplyr::group_by(rep, spec, model) %>% dplyr::mutate(tert = dplyr::ntile(risk, 3)) %>%
    dplyr::group_by(rep, spec, model, tert) %>%
    dplyr::summarise(pred = mean(risk), obs = { s <- survival::survfit(Surv(pmin(time, HORIZON), ifelse(time > HORIZON, 0L, status)) ~ 1)
                                                1 - tail(s$surv[s$time <= HORIZON], 1) }, n = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(spec, model, tert) %>% dplyr::summarise(pred = mean(pred), obs = mean(obs), n = mean(n), .groups = "drop")
  save_out(CA, "N10_calibration.csv", "R2 Major 1", "10-fold x 20: mean predicted vs Kaplan-Meier observed 60-day risk by tertile of held-out risk")
})

# ==============================================================================
# SPL: split recurrence over 150 training-fold trees
# ==============================================================================
step10("SPL", {
  for (r in N10_SPL_REPS) { ck <- file.path(N10_CK, sprintf("SPL_r%02d.rds", r)); if (file.exists(ck)) next
    t0 <- Sys.time(); saveRDS(run10(r, keep_splits = TRUE)$S, ck); nlog("SPL repeat ", r, " (", mins(t0), " min)") }
  S <- dplyr::bind_rows(lapply(list.files(N10_CK, "^SPL_r\\d+\\.rds$", full.names = TRUE), readRDS))
  S$v <- strsplit(S$split_vars, " > ", fixed = TRUE)
  tot <- S %>% dplyr::count(spec, model, name = "fits")
  F <- S %>% tidyr::unnest(v) %>% dplyr::filter(nzchar(v)) %>% dplyr::distinct(rep, fold, spec, model, v) %>%
    dplyr::count(spec, model, v, name = "folds_split") %>% dplyr::left_join(tot, by = c("spec", "model")) %>%
    dplyr::mutate(freq = folds_split / fits, omics = !v %in% c(numericcov, categoricalcov)) %>% dplyr::arrange(spec, model, dplyr::desc(freq))
  save_out(F, "N10_split_recurrence.csv", "R1 (2); R2.8", "Share of 150 training-fold trees (10-fold x 15) using each variable as a split")
})

# ==============================================================================
# VEN: ventilated-at-landmark risk set
# ==============================================================================
spec_df_n10 <- spec_df
vent_on  <- function() spec_df <<- function(sets, sp, mode) { d <- spec_df_n10(sets, sp, mode); if (is.null(d)) return(d)
  if (!"on_ventilator" %in% names(d)) stop("on_ventilator column not found")
  d <- d[as.character(d$on_ventilator) %in% "1", , drop = FALSE]; rownames(d) <- NULL; d }
vent_off <- function() spec_df <<- spec_df_n10
step10("VEN", {
  for (r in N10_VEN_REPS) { ck <- file.path(N10_CK, sprintf("VEN_r%02d.rds", r)); if (file.exists(ck)) next
    t0 <- Sys.time(); vent_on(); P <- tryCatch(run10(r)$P, finally = vent_off()); saveRDS(P, ck); nlog("VEN repeat ", r, " (", mins(t0), " min)") }
  P <- dplyr::bind_rows(lapply(list.files(N10_CK, "^VEN_r\\d+\\.rds$", full.names = TRUE), readRDS))
  save_out(delta_ci(P, MODS, label = "Ventilated at landmark", B = 200), "N10_ventilated.csv", "R1 (5); estimand", "Ventilated-at-landmark risk set, 10-fold x 5")
})

# ==============================================================================
# TRE: tree size
# ==============================================================================
T_SET <- list(deep = list(add = 1, mb = NULL), bigleaf = list(add = 0, mb = 15))
tree_on <- function(s) { cfg <- T_SET[[s]]
  assign("rpart", function(formula, data, ..., control = rpart::rpart.control()) {
    control$maxdepth <- control$maxdepth + cfg$add
    if (!is.null(cfg$mb)) { control$minbucket <- cfg$mb; control$minsplit <- 2 * cfg$mb }
    rpart::rpart(formula, data = data, ..., control = control) }, envir = globalenv()) }
tree_off <- function() if (exists("rpart", envir = globalenv(), inherits = FALSE)) rm("rpart", envir = globalenv())
step10("TRE", {
  for (s in names(T_SET)) for (r in N10_TRE_REPS) { ck <- file.path(N10_CK, sprintf("TRE_%s_r%02d.rds", s, r)); if (file.exists(ck)) next
    t0 <- Sys.time(); tree_on(s); P <- tryCatch(run10(r)$P, finally = tree_off()); saveRDS(cbind(setting = s, P), ck)
    nlog("TRE ", s, " repeat ", r, " (", mins(t0), " min)") }
  P <- dplyr::bind_rows(lapply(list.files(N10_CK, "^TRE_.*\\.rds$", full.names = TRUE), readRDS))
  out <- dplyr::bind_rows(lapply(split(P, P$setting), function(x) delta_ci(x[, setdiff(names(x), "setting")], MODS, B = 200,
           label = c(deep = "Deeper trees (+1 level)", bigleaf = "Larger leaves (>= 15)")[[x$setting[1]]])))
  save_out(out, "N10_treesize.csv", "R4.1 defaults", "Deeper trees and larger leaves, 10-fold x 5")
})

# ==============================================================================
# RND: random feature sets of the same size, 10-fold (repeat 1 folds)
# ==============================================================================
ALL_T <- setdiff(rownames(microbiome_matrix_bin), DOM_T); ALL_G <- setdiff(rownames(transcriptome_matrix), DOM_G)
rstat <- function(P) {                     # one repeat: gains vs clinical tree per spec and model
  P$status <- as.integer(P$status == 1)
  R <- P[P$model == "clinonly4", c("spec", "subject_id", "row_lm", "risk", "tier")]; names(R)[4:5] <- c("risk_ref", "tier_ref")
  Q <- merge(P[P$model %in% MODS, ], R, by = c("spec", "subject_id", "row_lm"))
  dplyr::bind_rows(lapply(split(Q, list(Q$spec, Q$model), drop = TRUE), function(g) { e <- dstats(g)
    data.frame(spec = g$spec[1], model = g$model[1], idi = e[["idi"]], d_lr_tier = e[["d_lr_tier"]], d_cindex = e[["d_cindex"]]) }))
}
step10("RND", {
  t0 <- Sys.time()
  for (b in 0:N10_RAND_B) { ck <- file.path(N10_CK, sprintf("RND_%03d.rds", b)); if (file.exists(ck)) next
    st <- tryCatch({
      if (b == 0) P <- P10[P10$rep == 1, ] else {
        set.seed(N4_SEED + 10000 + b)
        ft <- sample(ALL_T, min(length(DOM_T), length(ALL_T))); fg <- sample(ALL_G, min(length(DOM_G), length(ALL_G)))
        P <- run10(1, feats = setNames(lapply(LMN, function(lm) list(taxa = ft, genes = fg)), LMN))$P }
      cbind(draw = b, rstat(P)) }, error = function(e) { nlog("  RND ", b, " failed: ", conditionMessage(e)); NULL })
    if (!is.null(st)) saveRDS(st, ck)
    if (b %% 10 == 0) nlog("  RND ", b, "/", N10_RAND_B, " (", mins(t0), " min)") }
  E <- dplyr::bind_rows(lapply(list.files(N10_CK, "^RND_\\d+\\.rds$", full.names = TRUE), readRDS))
  save_out(E, "N10_random_draws.csv", "R1 (4) double dipping", "draw 0 = a priori list (10-fold repeat 1); draws 1+ = random taxa/genes of the same size, same folds, whole pipeline refit")
  o <- E[E$draw == 0, ]; z <- E[E$draw > 0, ]
  cmp <- dplyr::bind_rows(lapply(seq_len(nrow(o)), function(i) { zz <- z[z$spec == o$spec[i] & z$model == o$model[i], ]
    data.frame(spec = o$spec[i], model = o$model[i], draws = nrow(zz), apriori_idi = o$idi[i], apriori_d_lr = o$d_lr_tier[i],
               p_idi = (1 + sum(zz$idi >= o$idi[i], na.rm = TRUE)) / (1 + sum(!is.na(zz$idi))),
               p_d_lr = (1 + sum(zz$d_lr_tier >= o$d_lr_tier[i], na.rm = TRUE)) / (1 + sum(!is.na(zz$d_lr_tier)))) }))
  save_out(cmp, "N10_random_features.csv", "R1 (4) double dipping", "A priori list vs random feature sets, 10-fold")
  print(cmp, digits = 3)
})
nlog("night 10 finished")
