# Omics features with a consistent direction across waves and landmarks.

R21_B <- 100; R21_LMS <- c(7, 14, 21); R21_R <- 0.6; R21_SEED <- 2121
R21_BAGGED <- c("SNCA", "TLR4", "MMP7", "IL18R1")          # stable in the bagged ctree analysis
if (exists("R21_OVERRIDES")) for (nm in names(R21_OVERRIDES)) assign(nm, R21_OVERRIDES[[nm]])

N4_OVERRIDES <- list(N4_PERM_B = 40)                        # helpers only
source("14_overnight_night4.R")
rm(N4_OVERRIDES)
R21_LOG <- file.path(OUT_DIR, "r21_progress.log")
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = R21_LOG, append = TRUE); message(msg) }

tr <- build_lm_union(S_ALL, R21_LMS, "bsv_apriori", f_apriori(), slopes = FALSE)
cmap <- c(setNames(rep("taxon", length(tr$colmap$taxa)), unname(tr$colmap$taxa)),
          setNames(rep("gene",  length(tr$colmap$genes)), unname(tr$colmap$genes)))
is_w1 <- grepl("^(1|first|one|wave 1|wave1|w1)$", tolower(trimws(VAL_SUBJ$wave)))
W1 <- VAL_SUBJ$subject_id[is_w1]; W2 <- VAL_SUBJ$subject_id[!is_w1 & !is.na(VAL_SUBJ$wave) & nzchar(VAL_SUBJ$wave)]

# split frequency per variable from night 6 F (150 training folds)
SF <- dplyr::bind_rows(lapply(list.files(file.path(OUT_DIR, "night6_ck"), "^F_r\\d+\\.rds$", full.names = TRUE), readRDS))
if (!nrow(SF)) stop("night 6 F checkpoints not found (revision_out/night6_ck)")
SF$fit_id <- paste(SF$rep, SF$fold, SF$spec, SF$model)
SFv <- tidyr::unnest(dplyr::mutate(SF, v = strsplit(split_vars, " > ")), v)
split_freq <- function(spec, model, vars) {
  f <- SF$fit_id[SF$spec == spec & SF$model == model]; if (!length(f)) return(NA_real_)
  hit <- unique(SFv$fit_id[SFv$spec == spec & SFv$model == model & SFv$v %in% vars])
  length(hit) / length(unique(f))
}

cox_b <- function(t, s, x) {
  ok <- !is.na(x); if (sum(ok) < 15 || sum(s[ok]) < 5 || length(unique(x[ok])) < 2) return(c(b = NA, se = NA))
  f <- tryCatch(suppressWarnings(survival::coxph(Surv(t[ok], s[ok]) ~ x[ok])), error = function(e) NULL)
  if (is.null(f) || !is.finite(coef(f))) c(b = NA, se = NA) else c(b = unname(coef(f)), se = sqrt(vcov(f)[1, 1]))
}

# ---- A: per feature x landmark ---------------------------------------------------------
A <- list(); MODS <- list()
cmap0 <- cmap
for (tt in R21_LMS) {
  t0 <- Sys.time(); lm <- paste0("LM_", tt); cmap <- cmap0
  d <- as.data.frame(tr$locf[[lm]]); d$subject_id <- as.character(d$subject_id)
  d$time <- d$intub_to_event; d$status <- as.integer(d$outcome_60daydeath == 1 & d$intub_to_event <= HORIZON)
  feats <- intersect(names(cmap), names(d))
  X <- sapply(feats, function(v) { x <- suppressWarnings(as.numeric(d[[v]]))
    if (cmap[[v]] == "gene" && sum(!is.na(x)) > 2 && isTRUE(sd(x, na.rm = TRUE) > 0)) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) else x })
  # taxa: presence needs >= 10% in each class; also add CLR abundance (last sample <= landmark, per SD)
  for (v in feats[cmap[feats] == "taxon"]) { x <- X[, v]; p1 <- mean(x > 0, na.rm = TRUE); if (!is.finite(p1) || p1 < 0.1 || p1 > 0.9) X[, v] <- NA }
  colnames(X) <- feats
  ctx <- names(tr$colmap$taxa)[match(feats[cmap[feats] == "taxon"], unname(tr$colmap$taxa))]   # original taxon names
  mb <- microbiome_matrix_clr[intersect(ctx, rownames(microbiome_matrix_clr)), , drop = FALSE]
  sj <- sub("_.*", "", colnames(mb)); dy <- as.numeric(sub(".*_", "", colnames(mb)))
  last <- sapply(d$subject_id, function(s) { k <- which(sj == s & dy <= tt); if (length(k)) k[which.max(dy[k])] else NA_integer_ })
  CL <- sapply(rownames(mb), function(g) { x <- ifelse(is.na(last), NA, mb[g, pmax(last, 1)])
    if (sum(!is.na(x)) > 2 && isTRUE(sd(x, na.rm = TRUE) > 0)) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) else rep(NA_real_, length(x)) })
  if (length(CL)) { CL <- matrix(CL, nrow = nrow(d)); colnames(CL) <- paste0(make.names(rownames(mb)), "_clr")
    X <- cbind(X, CL); feats <- c(feats, colnames(CL)); cmap[colnames(CL)] <- "taxon_clr" }
  cmap[cmap == "taxon"] <- "taxon_presence"
  set.seed(R21_SEED + tt)
  boots <- replicate(R21_B, sample(nrow(d), replace = TRUE), simplify = FALSE)
  w1 <- d$subject_id %in% W1; w2 <- d$subject_id %in% W2
  res <- lapply(feats, function(v) {
    x <- X[, v]; if (all(is.na(x))) return(NULL); full <- cox_b(d$time, d$status, x)
    if (!is.finite(full[["b"]])) return(NULL)
    b1 <- cox_b(d$time[w1], d$status[w1], x[w1])[["b"]]; b2 <- cox_b(d$time[w2], d$status[w2], x[w2])[["b"]]
    bs <- vapply(boots, function(ix) cox_b(d$time[ix], d$status[ix], x[ix])[["b"]], numeric(1))
    data.frame(landmark = tt, feature = v, type = cmap[[v]], n = sum(!is.na(x)), events = sum(d$status[!is.na(x)]),
               log_hr = full[["b"]], p = 2 * pnorm(-abs(full[["b"]] / full[["se"]])),
               log_hr_wave1 = b1, log_hr_wave2 = b2,
               same_sign_waves = is.finite(b1) & is.finite(b2) & sign(b1) == sign(b2) & sign(b1) == sign(full[["b"]]),
               boot_sign_stability = mean(sign(bs) == sign(full[["b"]]), na.rm = TRUE),
               split_freq_staged = split_freq(lm, "staged", sub("_clr$", "", v)), split_freq_parallel = split_freq(lm, "parallel", sub("_clr$", "", v)))
  })
  R <- dplyr::bind_rows(res); R$q <- p.adjust(R$p, "BH"); A[[lm]] <- R

  # ---- B: modules at this landmark ----
  ok <- colSums(!is.na(X)) >= 15 & apply(X, 2, function(z) length(unique(na.omit(z))) > 1)
  C <- suppressWarnings(cor(X[, ok], use = "pairwise.complete.obs")); C[!is.finite(C)] <- 0
  cl <- cutree(hclust(as.dist(1 - abs(C)), "average"), h = 1 - R21_R)
  MODS[[lm]] <- dplyr::bind_rows(lapply(split(names(cl), cl), function(m) {
    rr <- R[R$feature %in% m, ]
    data.frame(landmark = tt, module_size = length(m),
               members = paste(head(m[order(-pmax(0, rr$split_freq_staged[match(m, rr$feature)], na.rm = TRUE))], 8), collapse = ", "),
               split_freq_staged = split_freq(lm, "staged", m), split_freq_parallel = split_freq(lm, "parallel", m),
               members_consistent_direction = if (nrow(rr)) mean(sign(rr$log_hr) == sign(median(rr$log_hr))) else NA,
               median_log_hr = if (nrow(rr)) median(rr$log_hr) else NA,
               members_same_sign_waves = if (nrow(rr)) mean(rr$same_sign_waves) else NA)
  })) %>% dplyr::arrange(dplyr::desc(split_freq_staged))
  nlog(lm, " done: ", nrow(R), " features, ", length(unique(cl)), " modules (", mins(t0), " min)")
}
AF <- dplyr::bind_rows(A)
AF$criteria_met <- AF$same_sign_waves & AF$boot_sign_stability >= 0.9
AF$bagged_ctree_stable <- AF$feature %in% R21_BAGGED
save_out(AF, "R21_feature_consistency.csv", "R2 biology; R1 (4)", "Per a priori feature and landmark: Cox effect, wave 1 / wave 2 sign agreement, bootstrap sign stability, split frequency")

CS <- AF %>% dplyr::group_by(feature, type) %>%
  dplyr::summarise(landmarks_meeting = sum(criteria_met, na.rm = TRUE),
                   which_landmarks = paste(landmark[criteria_met %in% TRUE], collapse = "/"),
                   direction = paste(unique(ifelse(log_hr[criteria_met %in% TRUE] > 0, "higher risk", "lower risk")), collapse = "/"),
                   min_q = min(q, na.rm = TRUE), max_split_freq_staged = suppressWarnings(max(split_freq_staged, na.rm = TRUE)),
                   bagged_ctree_stable = any(bagged_ctree_stable), .groups = "drop") %>%
  dplyr::filter(landmarks_meeting >= 2) %>% dplyr::arrange(dplyr::desc(landmarks_meeting), min_q)
save_out(CS, "R21_consistent_features.csv", "R2 biology; R1 (4)", "Features meeting the pre-specified consistency criteria at >= 2 landmarks")
MS <- dplyr::bind_rows(MODS)
save_out(MS, "R21_module_stability.csv", "R2 biology", "Correlation modules (|r| >= 0.6) and how often any member is a split across 150 training-fold trees")
message("\nConsistent features (>= 2 landmarks): ", nrow(CS)); print(head(as.data.frame(CS), 25))
message("\nTop modules by split frequency:"); print(head(as.data.frame(MS[, c("landmark", "module_size", "split_freq_staged", "members_consistent_direction", "members")]), 15))
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("21 finished.")
