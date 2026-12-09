# Stability of split variables across training folds and random feature sets.

if (!exists("N6_RAND_B")) N6_RAND_B <- 500    # random-feature draws (~10 s each)
if (!exists("N6_PERM_B")) N6_PERM_B <- 1000   # permutation target (~2.1 min each; resumable across nights)
if (!exists("N6_F_REPS")) N6_F_REPS <- 1:50   # split-stability repeats (~20 s each)

N4_OVERRIDES <- list(N4_PERM_B = 40)          # helpers only; all night 4 jobs are already saved
source("14_overnight_night4.R")
rm(N4_OVERRIDES)

N6_CK  <- file.path(OUT_DIR, "night6_ck"); dir.create(N6_CK, recursive = TRUE, showWarnings = FALSE)
N6_LOG <- file.path(OUT_DIR, "night6_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = N6_LOG, append = TRUE); message(msg) }
FOLDS_D <- function(r) make_folds(paste(VAL_SUBJ$strat, VAL_SUBJ$wave), 3, N4_SEED + 7 * r)   # identical to night 4 D

# ---- F: split stability ---------------------------------------------------------------
job_F <- function(r) {
  ck <- file.path(N6_CK, sprintf("F_r%02d.rds", r)); if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time(); fid <- FOLDS_D(r); S <- list()
  for (f in 1:3) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    tr <- build_lm_union(train, N4_LMS, "bsv_apriori", f_apriori(), slopes = FALSE)
    te <- build_lm_union(test,  N4_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
    res <- fit_predict(tr, list(test = te), fold = f)
    if (!is.null(res$splits) && nrow(res$splits)) S[[f]] <- cbind(rep = r, res$splits)
    gc(verbose = FALSE)
  }
  saveRDS(dplyr::bind_rows(S), ck)
  nlog("F repeat ", r, " done (", mins(t0), " min)")
}

# ---- R: random-feature control ------------------------------------------------------------
ALL_T <- setdiff(rownames(microbiome_matrix_bin), DOM_T)
ALL_G <- setdiff(rownames(transcriptome_matrix), DOM_G)
rand_stats <- function(b) {
  set.seed(N4_SEED + 7000 + b)
  ft <- sample(ALL_T, min(length(DOM_T), length(ALL_T))); fg <- sample(ALL_G, min(length(DOM_G), length(ALL_G)))
  feats <- setNames(lapply(LMN, function(lm) list(taxa = ft, genes = fg)), LMN)
  fid <- make_folds(VAL_SUBJ$strat, 3, VAL_SEED + 1)                  # same folds as the permutation test
  P <- list()
  for (f in 1:3) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    p <- fit_eval(train, test, feats, f)
    P[[f]] <- dplyr::bind_rows(p[p$model == "clinonly4", ], relabel(p, "random"))
  }
  e <- eval_with_ref(dplyr::bind_rows(P), "clinonly4"); e <- e[e$eval_lm == "all", ]
  r0 <- e[e$model == "clinonly4", c("spec", "lr_tier")]; names(r0)[2] <- "lr_ref"
  e <- merge(e[e$model != "clinonly4", c("spec", "model", "idi", "lr_tier", "cindex")], r0, by = "spec")
  data.frame(draw = b, spec = e$spec, model = e$model, idi = e$idi, d_lr_tier = e$lr_tier - e$lr_ref, cindex = e$cindex)
}
job_R <- function() {
  t0 <- Sys.time()
  for (b in seq_len(N6_RAND_B)) {
    ck <- file.path(N6_CK, sprintf("R_%03d.rds", b)); if (file.exists(ck)) next
    st <- tryCatch(rand_stats(b), error = function(e) { nlog("  R draw ", b, " failed: ", conditionMessage(e)); NULL })
    if (!is.null(st)) saveRDS(st, ck)
    if (b %% 10 == 0) { nlog("  R random draw ", b, "/", N6_RAND_B, " (", mins(t0), " min)"); gc(verbose = FALSE) }
  }
}

# ==============================================================================
# QUEUE
# ==============================================================================
nlog("Night 6 start (random draws ", N6_RAND_B, ", permutation target ", N6_PERM_B, ")")
run6 <- function(label, f, ...) tryCatch(f(...), error = function(e) { restore_omics(); nlog("JOB FAILED ", label, ": ", conditionMessage(e)) })
for (r in N6_F_REPS) run6(paste0("F", r), job_F, r)
run6("R", job_R)
N4_PERM_B <- N6_PERM_B
run6("E", job_E)                                   # serial, adds permutations 201.. to night 4 checkpoints

# ==============================================================================
# SUMMARIES
# ==============================================================================
SF <- dplyr::bind_rows(lapply(list.files(N6_CK, "^F_r\\d+\\.rds$", full.names = TRUE), readRDS))
if (nrow(SF)) {
  SF$v <- strsplit(SF$split_vars, " > ")
  tot <- SF %>% dplyr::count(spec, model, name = "fits")
  fq <- SF %>% tidyr::unnest(v) %>% dplyr::filter(nzchar(v)) %>% dplyr::distinct(rep, fold, spec, model, v) %>%
    dplyr::count(spec, model, v, name = "folds_split") %>% dplyr::left_join(tot, by = c("spec", "model")) %>%
    dplyr::mutate(freq = folds_split / fits, omics = !v %in% c(numericcov, categoricalcov)) %>%
    dplyr::arrange(spec, model, dplyr::desc(freq))
  save_out(fq, "N6_F_split_stability.csv", "R2 importance / biology", paste0("How often each variable is a split across ", 3 * length(unique(SF$rep)), " training folds (stratified 3-fold), a priori pipeline"))
}
RR <- dplyr::bind_rows(lapply(list.files(N6_CK, "^R_\\d+\\.rds$", full.names = TRUE), readRDS))
fE <- list.files(N4_CK, "^E_perm_\\d+\\.rds$", full.names = TRUE)
E  <- dplyr::bind_rows(lapply(fE, readRDS))
if (nrow(RR) && nrow(E)) {
  obs <- E[E$perm == 0 & E$model == "staged_apriori", ]
  rs <- RR[RR$model == "staged_random", ]
  cmp <- dplyr::bind_rows(lapply(seq_len(nrow(obs)), function(i) { o <- obs[i, ]; z <- rs[rs$spec == o$spec, ]
    data.frame(spec = o$spec, draws = nrow(z),
               apriori_idi = o$idi, random_idi_mean = mean(z$idi, na.rm = TRUE), random_idi_q95 = unname(quantile(z$idi, .95, na.rm = TRUE)),
               p_idi_vs_random = (1 + sum(z$idi >= o$idi, na.rm = TRUE)) / (1 + sum(!is.na(z$idi))),
               apriori_d_lr = o$d_lr_tier, random_d_lr_mean = mean(z$d_lr_tier, na.rm = TRUE), random_d_lr_q95 = unname(quantile(z$d_lr_tier, .95, na.rm = TRUE)),
               p_dlr_vs_random = (1 + sum(z$d_lr_tier >= o$d_lr_tier, na.rm = TRUE)) / (1 + sum(!is.na(z$d_lr_tier)))) }))
  save_out(cmp, "N6_R_random_features.csv", "R1 (4) double dipping",
           "Staged tree with the a priori list vs with random taxa/genes of the same size, same folds, whole pipeline refit")
  print(cmp, digits = 3)
}
if (nrow(E)) {   # permutation p values with all permutations done so far (same rules as night 5)
  obs <- E[E$perm == 0, ]; nul <- E[E$perm > 0, ]
  mx <- function(specs) nul %>% dplyr::filter(spec %in% specs) %>% dplyr::group_by(perm) %>%
    dplyr::summarise(mi = max(idi, na.rm = TRUE), ml = max(d_lr_tier, na.rm = TRUE), .groups = "drop")
  m1 <- mx(LMN); m2 <- mx(unique(nul$spec))
  pv <- dplyr::bind_rows(lapply(seq_len(nrow(obs)), function(i) { o <- obs[i, ]; n0 <- nul[nul$spec == o$spec & nul$model == o$model, ]
    data.frame(spec = o$spec, model = o$model, n_perm = sum(!is.na(n0$idi)), obs_idi = o$idi,
               p_idi = (1 + sum(n0$idi >= o$idi, na.rm = TRUE)) / (1 + sum(!is.na(n0$idi))), obs_d_lr_tier = o$d_lr_tier,
               p_d_lr_tier = (1 + sum(n0$d_lr_tier >= o$d_lr_tier, na.rm = TRUE)) / (1 + sum(!is.na(n0$d_lr_tier))),
               p_idi_maxcorr = (1 + sum(m1$mi >= o$idi)) / (1 + nrow(m1)), p_dlr_maxcorr = (1 + sum(m1$ml >= o$d_lr_tier)) / (1 + nrow(m1)),
               p_idi_maxcorr_incl_stack = (1 + sum(m2$mi >= o$idi)) / (1 + nrow(m2)), p_dlr_maxcorr_incl_stack = (1 + sum(m2$ml >= o$d_lr_tier)) / (1 + nrow(m2))) }))
  save_out(pv, "N4_E_permutation.csv", "R1 (4); R2 Major 2", "Out-of-fold permutation test, all permutations so far; max-corrected over landmarks x variants (and incl. stack)")
}
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Night 6 finished.")
