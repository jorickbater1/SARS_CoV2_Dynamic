# Ventilated-at-landmark risk set and related sensitivity analyses.

if (!exists("N5_PERM_B"))     N5_PERM_B     <- 1000   # total permutations (1 to 200 already saved are reused)
if (!exists("N5_PERM_CORES")) N5_PERM_CORES <- 3      # forked workers for E2 (use Rscript from Terminal on a Mac)
if (!exists("N5_FRESH"))      N5_FRESH      <- FALSE  # TRUE: delete night 5 checkpoints so V and T recompute
N5_V_REPS <- 1:10; N5_T_REPS <- 1:5

# Load night 4 helpers only (queue skipped: all night 4 checkpoints already exist,
# and N4_PERM_B = 40 so E adds nothing yet)
N4_OVERRIDES <- list(N4_PERM_B = 40)
source("14_overnight_night4.R")
rm(N4_OVERRIDES)

N5_CK  <- file.path(OUT_DIR, "night5_ck")
if (isTRUE(N5_FRESH)) unlink(N5_CK, recursive = TRUE)
dir.create(N5_CK, recursive = TRUE, showWarnings = FALSE)
N5_LOG <- file.path(OUT_DIR, "night5_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = N5_LOG, append = TRUE); message(msg)
}
FOLDS_D <- function(r) make_folds(paste(VAL_SUBJ$strat, VAL_SUBJ$wave), 3, N4_SEED + 7 * r)   # identical to night 4 D

# ---- V: ventilated risk set --------------------------------------------------------
spec_df_n5 <- spec_df
vent_on  <- function() spec_df <<- function(sets, sp, mode) {
  d <- spec_df_n5(sets, sp, mode)
  if (is.null(d)) return(d)
  if (!"on_ventilator" %in% names(d)) stop("on_ventilator column not found")
  d <- d[as.character(d$on_ventilator) %in% "1", , drop = FALSE]; rownames(d) <- NULL; d
}
vent_off <- function() spec_df <<- spec_df_n5

job_V <- function(r) {
  ck <- file.path(N5_CK, sprintf("V_r%02d.rds", r)); if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time(); vent_on(); on.exit(vent_off())
  fid <- FOLDS_D(r); P <- list()
  for (f in 1:3) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    P[[f]] <- run_split(train, test, f, N4_SEED, c("apriori", "half_bsv"))$P
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  saveRDS(list(metrics = cbind(design = "cv3_vent", rep = as.character(r), metrics_both(P))), ck)
  nlog("V repeat ", r, " done (", mins(t0), " min); test rows per spec: ",
       paste(names(table(P$spec[P$model == "clinonly4"])), table(P$spec[P$model == "clinonly4"]), sep = "=", collapse = " "))
}

# ---- T: tree size sensitivity ------------------------------------------------------
# Every tree in the pipeline calls rpart(); a global wrapper changes the control settings
T_SET <- list(deep = list(add = 1, mb = NULL), bigleaf = list(add = 0, mb = 15))
tree_on <- function(s) {
  cfg <- T_SET[[s]]
  # assign() into globalenv: `<<-` would walk on to the locked package:rpart binding
  assign("rpart", function(formula, data, ..., control = rpart::rpart.control()) {
    control$maxdepth <- control$maxdepth + cfg$add
    if (!is.null(cfg$mb)) { control$minbucket <- cfg$mb; control$minsplit <- 2 * cfg$mb }
    rpart::rpart(formula, data = data, ..., control = control)
  }, envir = globalenv())
}
tree_off <- function() if (exists("rpart", envir = globalenv(), inherits = FALSE)) rm("rpart", envir = globalenv())

job_T <- function(s, r) {
  ck <- file.path(N5_CK, sprintf("T_%s_r%02d.rds", s, r)); if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time(); tree_on(s); on.exit(tree_off())
  fid <- FOLDS_D(r); P <- list()
  for (f in 1:3) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    P[[f]] <- run_split(train, test, f, N4_SEED, c("apriori", "half_bsv"))$P
    gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  lv <- P %>% dplyr::group_by(spec, model, fold) %>% dplyr::summarise(leaves = dplyr::n_distinct(leaf), .groups = "drop")
  saveRDS(list(metrics = cbind(design = paste0("cv3_", s), rep = as.character(r), metrics_both(P)),
               leaves = cbind(setting = s, rep = r, lv)), ck)
  nlog("T ", s, " repeat ", r, " done (", mins(t0), " min); mean test leaves = ", round(mean(lv$leaves), 1))
}

# ==============================================================================
# QUEUE  (V and T first so they finish; E2 is resumable)
# ==============================================================================
nlog("Night 5 start (E2 target ", N5_PERM_B, " permutations)")
run5 <- function(label, f, ...) tryCatch(f(...), error = function(e) {
  vent_off(); tree_off(); restore_omics(); nlog("JOB FAILED ", label, ": ", conditionMessage(e)) })
for (r in N5_V_REPS) run5(paste0("V", r), job_V, r)
for (s in names(T_SET)) for (r in N5_T_REPS) run5(paste0("T_", s, r), job_T, s, r)
# E2 in parallel: each worker is a forked copy, so permuting its omics matrices cannot
# affect the others; one checkpoint per permutation, same seeds as night 4 (resumable)
job_E2 <- function() {
  t0 <- Sys.time()
  todo <- Filter(function(b) !file.exists(file.path(N4_CK, sprintf("E_perm_%03d.rds", b))), 0:N5_PERM_B)
  nlog("E2: ", length(todo), " permutations to run on ", N5_PERM_CORES, " cores")
  if (!length(todo)) return(invisible(NULL))
  chunks <- split(todo, ceiling(seq_along(todo) / 10))
  one <- function(b) {
    st <- tryCatch(perm_stats(if (b == 0) NULL else N4_SEED + 1000 + b), error = function(e) { restore_omics(); NULL })
    if (!is.null(st)) saveRDS(cbind(perm = b, st), file.path(N4_CK, sprintf("E_perm_%03d.rds", b)))
    !is.null(st)
  }
  for (ch in chunks) {
    res <- if (N5_PERM_CORES > 1 && .Platform$OS.type == "unix")
      parallel::mclapply(ch, one, mc.cores = N5_PERM_CORES, mc.preschedule = FALSE) else lapply(ch, one)
    ok <- vapply(res, isTRUE, logical(1))
    done <- sum(file.exists(file.path(N4_CK, sprintf("E_perm_%03d.rds", 1:N5_PERM_B))))
    nlog("  E2 ", done, "/", N5_PERM_B, " permutations saved (", mins(t0), " min", if (any(!ok)) paste0("; ", sum(!ok), " failed in this chunk") else "", ")")
    gc(verbose = FALSE)
  }
}
run5("E2", job_E2)

# ==============================================================================
# SUMMARIES (deltas vs the clinical tree fit on the same rows and settings)
# ==============================================================================
RV <- lapply(list.files(N5_CK, "^V_r\\d+\\.rds$", full.names = TRUE), readRDS)
LV <- dplyr::bind_rows(lapply(RV, `[[`, "metrics"))
if (nrow(LV)) save_out(summ(add_deltas(LV, c("design", "rep", "agg", "spec", "eval_lm")), c("design", "agg")),
  "N5_V_vent_summary.csv", "R1 (5); estimand", "Ventilated-at-landmark risk set, stratified 3-fold x 10 (same folds as N4_D)")

RT <- lapply(list.files(N5_CK, "^T_.*\\.rds$", full.names = TRUE), readRDS)
LT <- dplyr::bind_rows(lapply(RT, `[[`, "metrics"))
if (nrow(LT)) {
  save_out(summ(add_deltas(LT, c("design", "rep", "agg", "spec", "eval_lm")), c("design", "agg")),
    "N5_T_treesize_summary.csv", "R4 (defaults, depth)", "Deeper trees and larger leaves, 3-fold x 5 (same folds as N4_D repeats 1 to 5)")
  save_out(dplyr::bind_rows(lapply(RT, `[[`, "leaves")) %>% dplyr::group_by(setting, spec, model) %>%
    dplyr::summarise(mean_leaves = mean(leaves), .groups = "drop"), "N5_T_leaves.csv", "R4", "Mean terminal nodes reached in test folds")
}

fE <- list.files(N4_CK, "^E_perm_\\d+\\.rds$", full.names = TRUE)
E <- dplyr::bind_rows(lapply(fE, readRDS)); obs <- E[E$perm == 0, ]; nul <- E[E$perm > 0, ]
if (nrow(obs) && nrow(nul)) {
  pv <- dplyr::bind_rows(lapply(seq_len(nrow(obs)), function(i) {
    o <- obs[i, ]; n0 <- nul[nul$spec == o$spec & nul$model == o$model, ]
    data.frame(spec = o$spec, model = o$model, obs_idi = o$idi, null_mean_idi = mean(n0$idi, na.rm = TRUE),
               p_idi = (1 + sum(n0$idi >= o$idi, na.rm = TRUE)) / (1 + sum(!is.na(n0$idi))),
               obs_d_lr_tier = o$d_lr_tier, null_mean_d_lr = mean(n0$d_lr_tier, na.rm = TRUE),
               p_d_lr_tier = (1 + sum(n0$d_lr_tier >= o$d_lr_tier, na.rm = TRUE)) / (1 + sum(!is.na(n0$d_lr_tier))),
               n_perm = sum(!is.na(n0$idi)))
  }))
  mx_all <- function(specs) nul %>% dplyr::filter(spec %in% specs) %>% dplyr::group_by(perm) %>%
    dplyr::summarise(max_idi = max(idi, na.rm = TRUE), max_dlr = max(d_lr_tier, na.rm = TRUE), .groups = "drop")
  mx <- mx_all(LMN); mx2 <- mx_all(unique(nul$spec))          # landmarks only; landmarks + stack
  pv$p_idi_maxcorr <- sapply(pv$obs_idi, function(x) (1 + sum(mx$max_idi >= x)) / (1 + nrow(mx)))
  pv$p_dlr_maxcorr <- sapply(pv$obs_d_lr_tier, function(x) (1 + sum(mx$max_dlr >= x)) / (1 + nrow(mx)))
  pv$p_idi_maxcorr_incl_stack <- sapply(pv$obs_idi, function(x) (1 + sum(mx2$max_idi >= x)) / (1 + nrow(mx2)))
  pv$p_dlr_maxcorr_incl_stack <- sapply(pv$obs_d_lr_tier, function(x) (1 + sum(mx2$max_dlr >= x)) / (1 + nrow(mx2)))
  save_out(pv, "N4_E_permutation.csv", "R1 (4); R2 Major 2",
           "Out-of-fold permutation test, all permutations; max-corrected over landmarks x variants (and incl. stack)")
}
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Night 5 finished.")
