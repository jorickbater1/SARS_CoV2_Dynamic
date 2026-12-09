# Permutation null for the number of consistent features in 21.

R22_PERMS <- 100; R22_B <- 50; R22_LMS <- c(7, 14, 21); R22_SEED <- 2222
R22_EXCLUDE <- "coronavirus|SARS|Tenacibaculum"
if (exists("R22_OVERRIDES")) for (nm in names(R22_OVERRIDES)) assign(nm, R22_OVERRIDES[[nm]])

N4_OVERRIDES <- list(N4_PERM_B = 40)
source("14_overnight_night4.R")
rm(N4_OVERRIDES)
R22_TAG <- if (nzchar(R22_EXCLUDE)) "R22x" else "R22"
R22_CK <- file.path(OUT_DIR, paste0(tolower(R22_TAG), "_ck")); dir.create(R22_CK, recursive = TRUE, showWarnings = FALSE)
R22_LOG <- file.path(OUT_DIR, paste0(tolower(R22_TAG), "_progress.log"))
nlog <- function(...) { msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...)); cat(msg, "\n", file = R22_LOG, append = TRUE); message(msg) }

tr <- build_lm_union(S_ALL, R22_LMS, "bsv_apriori", f_apriori(), slopes = FALSE)
cmap0 <- c(setNames(rep("taxon", length(tr$colmap$taxa)), unname(tr$colmap$taxa)),
           setNames(rep("gene",  length(tr$colmap$genes)), unname(tr$colmap$genes)))
is_w1 <- grepl("^(1|first|one|wave 1|wave1|w1)$", tolower(trimws(VAL_SUBJ$wave)))
W1 <- VAL_SUBJ$subject_id[is_w1]; W2 <- VAL_SUBJ$subject_id[!is_w1 & !is.na(VAL_SUBJ$wave) & nzchar(VAL_SUBJ$wave)]

cox_b <- function(t, s, x) {
  ok <- !is.na(x); if (sum(ok) < 15 || sum(s[ok]) < 5 || length(unique(x[ok])) < 2) return(NA_real_)
  f <- tryCatch(suppressWarnings(survival::coxph(Surv(t[ok], s[ok]) ~ x[ok])), error = function(e) NULL)
  if (is.null(f) || !is.finite(coef(f))) NA_real_ else unname(coef(f))
}

# feature matrices per landmark (same construction as script 21), built once
LMD <- lapply(R22_LMS, function(tt) {
  d <- as.data.frame(tr$locf[[paste0("LM_", tt)]]); d$subject_id <- as.character(d$subject_id)
  d$time <- d$intub_to_event; d$status <- as.integer(d$outcome_60daydeath == 1 & d$intub_to_event <= HORIZON)
  d <- d[order(d$subject_id), ]
  cm <- cmap0; feats <- intersect(names(cm), names(d))
  X <- sapply(feats, function(v) { x <- suppressWarnings(as.numeric(d[[v]]))
    if (cm[[v]] == "gene" && sum(!is.na(x)) > 2 && isTRUE(sd(x, na.rm = TRUE) > 0)) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) else x })
  colnames(X) <- feats
  for (v in feats[cm[feats] == "taxon"]) { p1 <- mean(X[, v] > 0, na.rm = TRUE); if (!is.finite(p1) || p1 < 0.1 || p1 > 0.9) X[, v] <- NA }
  ctx <- names(tr$colmap$taxa)[match(feats[cm[feats] == "taxon"], unname(tr$colmap$taxa))]
  mb <- microbiome_matrix_clr[intersect(ctx, rownames(microbiome_matrix_clr)), , drop = FALSE]
  sj <- sub("_.*", "", colnames(mb)); dy <- as.numeric(sub(".*_", "", colnames(mb)))
  last <- sapply(d$subject_id, function(s) { k <- which(sj == s & dy <= tt); if (length(k)) k[which.max(dy[k])] else NA_integer_ })
  CL <- sapply(rownames(mb), function(g) { x <- ifelse(is.na(last), NA, mb[g, pmax(last, 1)])
    if (sum(!is.na(x)) > 2 && isTRUE(sd(x, na.rm = TRUE) > 0)) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) else rep(NA_real_, length(x)) })
  if (length(CL)) { CL <- matrix(CL, nrow = nrow(d)); colnames(CL) <- paste0(make.names(rownames(mb)), "_clr"); X <- cbind(X, CL); cm[colnames(CL)] <- "taxon_clr" }
  cm[cm == "taxon"] <- "taxon_presence"
  keep <- colSums(!is.na(X)) >= 15
  if (nzchar(R22_EXCLUDE)) {                      # match on original taxon names and on column names
    orig <- names(tr$colmap$taxa)[match(sub("_clr$", "", colnames(X)), make.names(names(tr$colmap$taxa)))]
    orig2 <- names(tr$colmap$taxa)[match(colnames(X), unname(tr$colmap$taxa))]
    drop <- grepl(R22_EXCLUDE, colnames(X), ignore.case = TRUE) | grepl(R22_EXCLUDE, ifelse(is.na(orig), "", orig), ignore.case = TRUE) |
            grepl(R22_EXCLUDE, ifelse(is.na(orig2), "", orig2), ignore.case = TRUE)
    if (tt == R22_LMS[1]) message("R22: excluded ", paste(colnames(X)[drop], collapse = ", "))
    keep <- keep & !drop
  }
  list(tt = tt, d = d, X = X[, keep, drop = FALSE], type = cm[colnames(X)[keep]])
})
names(LMD) <- paste0("LM_", R22_LMS)

one_run <- function(seed) {                       # seed NULL = observed outcomes
  all_s <- sort(unique(unlist(lapply(LMD, function(z) z$d$subject_id))))
  if (!is.null(seed)) { set.seed(seed); key <- setNames(runif(length(all_s)), all_s) }
  out <- lapply(LMD, function(z) {
    d <- z$d
    if (!is.null(seed)) { idx <- match(d$subject_id[order(key[d$subject_id])], d$subject_id); d$time <- d$time[idx]; d$status <- d$status[idx] }
    set.seed(R22_SEED + z$tt); boots <- replicate(R22_B, sample(nrow(d), replace = TRUE), simplify = FALSE)
    w1 <- d$subject_id %in% W1; w2 <- d$subject_id %in% W2
    dplyr::bind_rows(lapply(colnames(z$X), function(v) { x <- z$X[, v]
      b <- cox_b(d$time, d$status, x); if (!is.finite(b)) return(NULL)
      b1 <- cox_b(d$time[w1], d$status[w1], x[w1]); b2 <- cox_b(d$time[w2], d$status[w2], x[w2])
      bs <- vapply(boots, function(ix) cox_b(d$time[ix], d$status[ix], x[ix]), numeric(1))
      data.frame(landmark = z$tt, feature = v, type = z$type[[v]], sign = sign(b),
                 met = is.finite(b1) && is.finite(b2) && sign(b1) == sign(b2) && sign(b1) == sign(b) && mean(sign(bs) == sign(b), na.rm = TRUE) >= 0.9)
    }))
  })
  R <- dplyr::bind_rows(out)
  F <- R %>% dplyr::filter(met) %>% dplyr::group_by(feature, type) %>%
    dplyr::summarise(n_lm = dplyr::n(), one_direction = dplyr::n_distinct(sign) == 1, .groups = "drop")
  list(R = R, F = F,
       counts = dplyr::bind_rows(lapply(c("all", "gene", "taxon_clr", "taxon_presence"), function(ty) { G <- if (ty == "all") F else F[F$type == ty, ]
         data.frame(type = ty, ge2_same_dir = sum(G$n_lm >= 2 & G$one_direction), all3_same_dir = sum(G$n_lm == 3 & G$one_direction)) })),
       per_lm = R %>% dplyr::group_by(landmark, type) %>% dplyr::summarise(pass_rate = mean(met), .groups = "drop"))
}

nlog("22 start (", R22_PERMS, " permutations, B = ", R22_B, ")")
t0 <- Sys.time()
for (b in 0:R22_PERMS) {
  ck <- file.path(R22_CK, sprintf("p_%03d.rds", b)); if (file.exists(ck)) next
  r <- tryCatch(one_run(if (b == 0) NULL else R22_SEED + b), error = function(e) { nlog("  perm ", b, " failed: ", conditionMessage(e)); NULL })
  if (!is.null(r)) saveRDS(if (b == 0) r else r[c("counts", "per_lm")], ck)
  if (b %% 10 == 0) nlog("  permutation ", b, "/", R22_PERMS, " (", mins(t0), " min)")
}

# ---- summary ----------------------------------------------------------------------------
obs <- readRDS(file.path(R22_CK, "p_000.rds"))
fn  <- list.files(R22_CK, "^p_\\d+\\.rds$", full.names = TRUE)
nul <- lapply(fn[basename(fn) != "p_000.rds"], readRDS)
NC <- dplyr::bind_rows(lapply(seq_along(nul), function(i) cbind(perm = i, nul[[i]]$counts)))
NL <- dplyr::bind_rows(lapply(seq_along(nul), function(i) cbind(perm = i, nul[[i]]$per_lm)))
S <- dplyr::bind_rows(lapply(seq_len(nrow(obs$counts)), function(i) { o <- obs$counts[i, ]; z <- NC[NC$type == o$type, ]
  data.frame(type = o$type, perms = nrow(z),
             observed_ge2 = o$ge2_same_dir, null_mean_ge2 = mean(z$ge2_same_dir), null_q95_ge2 = unname(quantile(z$ge2_same_dir, .95)),
             p_ge2 = (1 + sum(z$ge2_same_dir >= o$ge2_same_dir)) / (1 + nrow(z)),
             observed_all3 = o$all3_same_dir, null_mean_all3 = mean(z$all3_same_dir), null_q95_all3 = unname(quantile(z$all3_same_dir, .95)),
             p_all3 = (1 + sum(z$all3_same_dir >= o$all3_same_dir)) / (1 + nrow(z))) }))
PL <- obs$per_lm %>% dplyr::rename(observed_pass_rate = pass_rate) %>%
  dplyr::left_join(NL %>% dplyr::group_by(landmark, type) %>% dplyr::summarise(null_mean_pass_rate = mean(pass_rate), null_q95_pass_rate = unname(quantile(pass_rate, .95)), .groups = "drop"),
                   by = c("landmark", "type"))
save_out(dplyr::bind_rows(cbind(table = "counts", S), cbind(table = "per_landmark", PL)), paste0(R22_TAG, "_consistency_null.csv"), "R2 biology",
         "Features meeting the consistency criteria: observed vs outcome-permutation null (same criteria and bootstrap settings)")
save_out(obs$F %>% dplyr::filter(n_lm >= 2, one_direction) %>% dplyr::arrange(dplyr::desc(n_lm), feature), paste0(R22_TAG, "_observed_features.csv"), "R2 biology",
         "Observed features meeting the criteria at >= 2 landmarks with one direction (B = R22_B bootstraps)")
print(S, digits = 3); print(as.data.frame(PL), digits = 3)
nlog("22 finished.")
