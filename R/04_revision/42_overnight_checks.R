# Permutation p values for the in-sample parallel tree (Table 1).

suppressPackageStartupMessages({ library(survival); library(rpart); library(dplyr); library(parallel) })
setwd("~/Desktop/Huilin Research")
sink("42_overnight_log.txt", split = TRUE)
set.seed(20261208)
B     <- 1000
CORES <- 1          # no forking: parallel workers crashed the Mac
LMS   <- paste0("LM_", c(7, 14, 21, 28, 35, 42))
cat("Started", format(Sys.time()), " B =", B, " cores =", CORES, "\n")

# Table 1 values to reproduce (parallel tree, SLOPE)
T1 <- data.frame(landmark = LMS,
                 lr_gain  = c(15.05, 26.59, 14.25, 2.30, 0.71, 2.95),
                 idi_gain = c(0.04, 0.13, 0.18, 0.01, 0.01, 0.03))

sets <- readRDS("lm_slope_sets_mefandbsv.rds")
tc   <- readRDS("slope_trees_clinonly4.rds")
tp   <- readRDS("slope_trees_clin_omics4.rds")

# ---- helpers ------------------------------------------------------------------
prep <- function(l) {
  df <- as.data.frame(dplyr::ungroup(sets[[l]]))
  df <- df[!is.na(df$intub_to_event) & !is.na(df$outcome_60daydeath), ]
  keep <- unique(c("intub_to_event", "outcome_60daydeath",
                   attr(terms(tp[[l]]), "term.labels"), attr(terms(tc[[l]]), "term.labels")))
  df <- df[, intersect(keep, names(df)), drop = FALSE]   # only columns the trees use
  rownames(df) <- NULL
  df
}
groups <- function(fit, df) factor(round(stats::predict(fit, newdata = df), 10))
lr_df <- function(fit, df) {
  g <- groups(fit, df)
  if (nlevels(g) < 2) return(0)
  survdiff(Surv(intub_to_event, outcome_60daydeath) ~ g, data = df)$chisq / (nlevels(g) - 1)
}
# 60-day mortality per patient from Kaplan-Meier within each leaf (km) or raw leaf death rate (rate)
risk <- function(fit, df, type = c("km", "rate")) {
  type <- match.arg(type); g <- groups(fit, df); p <- numeric(nrow(df))
  for (lv in levels(g)) {
    i <- which(g == lv)
    p[i] <- if (type == "rate") mean(df$outcome_60daydeath[i]) else {
      s <- survfit(Surv(intub_to_event, outcome_60daydeath) ~ 1, data = df[i, ])
      1 - summary(s, times = 60, extend = TRUE)$surv
    }
  }
  p
}
idi <- function(pn, po, y) (mean(pn[y == 1]) - mean(po[y == 1])) - (mean(pn[y == 0]) - mean(po[y == 0]))
refit <- function(fit, df) {
  # parms are left out on purpose: for method "exp" rpart stores them in a coded form it rejects,
  # and the original trees used the defaults
  do.call(rpart, list(formula = formula(fit), data = df, method = fit$method, control = fit$control))
}
vars_of <- function(fit) attr(terms(fit), "term.labels")

# ---- A. permutations ---------------------------------------------------------------
cat("\n================ A. Table 1 permutation check (parallel tree, SLOPE) ================\n")
DATA <- setNames(lapply(LMS, prep), LMS)
rm(sets); invisible(gc())                                 # free the full landmark object
res <- if (file.exists("42_overnight_partA.rds")) readRDS("42_overnight_partA.rds") else list()
for (l in LMS) {
  if (!is.null(res[[l]])) { cat("\n", l, ": already done, skipping\n", sep = ""); next }
  df   <- DATA[[l]]; y <- df$outcome_60daydeath
  omic <- setdiff(vars_of(tp[[l]]), vars_of(tc[[l]]))
  omic <- intersect(omic, names(df))
  cat(sprintf("\n%s: n = %d, deaths = %d, omics columns permuted = %d\n", l, nrow(df), sum(y), length(omic)))

  # 1) does refitting on the real data reproduce the saved tree?
  tp0 <- refit(tp[[l]], df)
  same <- isTRUE(all.equal(lr_df(tp0, df), lr_df(tp[[l]], df)))
  cat("   refit reproduces saved parallel tree:", same, "\n")

  po_km <- risk(tc[[l]], df, "km");  po_rt <- risk(tc[[l]], df, "rate")
  obs_lr  <- lr_df(tp[[l]], df) - lr_df(tc[[l]], df)
  obs_km  <- idi(risk(tp[[l]], df, "km"),   po_km, y)
  obs_rt  <- idi(risk(tp[[l]], df, "rate"), po_rt, y)
  t1 <- T1[T1$landmark == l, ]
  cat(sprintf("   observed LR gain %.2f (Table 1: %.2f) | IDI km %.3f, rate %.3f (Table 1: %.2f)\n",
              obs_lr, t1$lr_gain, obs_km, obs_rt, t1$idi_gain))

  # 2) permutations: shuffle the omics block across patients, refit, recompute gains
  one <- function(b) {
    d <- df; d[, omic] <- df[sample.int(nrow(df)), omic, drop = FALSE]
    f <- tryCatch(refit(tp[[l]], d), error = function(e) NULL)
    if (is.null(f)) return(c(NA, NA, NA))
    c(lr_df(f, d) - lr_df(tc[[l]], d),
      idi(risk(f, d, "km"), po_km, y),
      idi(risk(f, d, "rate"), po_rt, y))
  }
  pm <- matrix(NA_real_, B, 3)
  for (b in seq_len(B)) {
    pm[b, ] <- one(b)
    if (b %% 100 == 0) { cat(sprintf("   %s: %d / %d permutations  %s\n", l, b, B, format(Sys.time(), "%H:%M"))); invisible(gc()) }
  }
  pv <- function(o, v) (1 + sum(v >= o, na.rm = TRUE)) / (1 + sum(!is.na(v)))
  r <- data.frame(landmark = l, refit_ok = same, lr_gain = obs_lr, lr_p = pv(obs_lr, pm[, 1]),
                  idi_km = obs_km, idi_km_p = pv(obs_km, pm[, 2]),
                  idi_rate = obs_rt, idi_rate_p = pv(obs_rt, pm[, 3]),
                  perm_lr_median = median(pm[, 1], na.rm = TRUE), n_failed = sum(is.na(pm[, 1])))
  print(r, row.names = FALSE, digits = 3)
  res[[l]] <- r
  saveRDS(res, "42_overnight_partA.rds")   # saved after each landmark
  rm(pm); invisible(gc())
}
cat("\n---- Summary A (compare with Table 1 stars: * p<0.05, ** p<0.01) ----\n")
print(do.call(rbind, res), row.names = FALSE, digits = 3)
cat("Note: use the IDI column (km or rate) whose observed value matches Table 1.\n")
cat("If perm_lr_median is ~0 at every landmark and every p is 1/(B+1), the permutation is degenerate.\n")

# ---- B. where do Supplementary Table 11 and the staged tree come from? ---------------
cat("\n================ B. Sources for Supplementary Table 11 and the staged tree ================\n")
rs <- list.files(".", pattern = "\\.R$", recursive = TRUE)
rs <- rs[!grepl("_ck/", rs)]
show_hits <- function(label, pat) {
  h <- rs[vapply(rs, function(x) any(grepl(pat, tryCatch(readLines(x, warn = FALSE), error = function(e) ""))), logical(1))]
  cat("\n", label, ":\n", paste0("   ", h, collapse = "\n"), "\n", sep = "")
}
show_hits("Benchmark scripts (TabPFN / horseshoe / DeepSurv)", "TabPFN|tabpfn|horseshoe|DeepSurv")
show_hits("Staged-tree scripts", "staged|clin\\+omics\"|stage_tree|fit_staged")
show_hits("Tree permutation scripts (Table 1 p values)", "IDI_pval|LR_pval|n_perm|perm_idi|perm_lr")

cat("\nSaved results in revision_out (no checkpoints):\n")
ro <- list.files("revision_out", pattern = "\\.(rds|csv)$", recursive = TRUE, full.names = TRUE)
ro <- ro[!grepl("_ck/", ro)]
print(ro)

# print any saved table that has day 14 log-rank results for parallel / clinical trees
peek <- function(x, path) {
  if (is.data.frame(x)) {
    nm <- names(x)
    lr <- grep("logrank|log_rank|lr|chisq", nm, value = TRUE, ignore.case = TRUE)
    lmc <- grep("landmark|^lm$|day", nm, value = TRUE, ignore.case = TRUE)
    if (length(lr) && length(lmc)) {
      keep <- grepl("14", as.character(x[[lmc[1]]]))
      tx <- apply(x[keep, , drop = FALSE], 1, paste, collapse = " ")
      keep2 <- grepl("parallel|clin.?omics|clinical|clinonly", tx, ignore.case = TRUE)
      if (any(keep2)) { cat("\n==", path, "\n"); print(x[keep, , drop = FALSE][keep2, , drop = FALSE], row.names = FALSE) }
    }
  } else if (is.list(x) && length(x) < 200) {
    for (k in seq_along(x)) peek(x[[k]], paste0(path, "$", names(x)[k]))
  }
}
for (f in ro) {
  x <- tryCatch(if (grepl("\\.csv$", f)) read.csv(f) else readRDS(f), error = function(e) NULL)
  if (!is.null(x)) peek(x, f)
}
cat("\nFinished", format(Sys.time()), "\n")
sink()
