# Checks on the saved 10-fold predictions (per repeat gains, influence, calibration slope).

suppressPackageStartupMessages({ library(survival); library(dplyr) })
OUT_DIR <- get0("OUT_DIR", ifnotfound = "revision_out"); HORIZON <- get0("HORIZON", ifnotfound = 60)
ck <- list.files(file.path(OUT_DIR, "cv10_ck"), "^r\\d+\\.rds$", full.names = TRUE)
if (!length(ck)) stop("no cv10_ck predictions found under ", OUT_DIR)
P <- bind_rows(lapply(ck, readRDS)); P$status <- as.integer(P$status == 1)
P <- P[P$model %in% c("clinonly4", "staged_apriori", "parallel_apriori"), ]
mods <- c("staged_apriori", "parallel_apriori")
lr <- function(d) { k <- length(unique(d$tier)); if (k < 2) return(0)
  unname(survdiff(Surv(time, status) ~ tier, data = d)$chisq / (k - 1)) }
gain14 <- function(D, m) {   # D: LM_14 rows of one repeat
  lr(D[D$model == m, ]) - lr(D[D$model == "clinonly4", ]) }
D14 <- P[P$spec == "LM_14", ]

# V1 ---------------------------------------------------------------------------
V1 <- bind_rows(lapply(mods, function(m) {
  g <- sapply(split(D14, D14$rep), gain14, m = m)
  data.frame(model = m, repeats = length(g), mean = mean(g), median = median(g), min = min(g), max = max(g),
             pct_repeats_gain_gt0 = 100 * mean(g > 0))
}))
write.csv(V1, file.path(OUT_DIR, "V35_V1_per_repeat.csv"), row.names = FALSE); print(V1, digits = 3)

# V2 ---------------------------------------------------------------------------
V2 <- bind_rows(lapply(mods, function(m) {
  ids <- unique(D14$subject_id); base <- mean(sapply(split(D14, D14$rep), gain14, m = m))
  infl <- sapply(ids, function(i) { d <- D14[D14$subject_id != i, ]; base - mean(sapply(split(d, d$rep), gain14, m = m)) })
  top <- names(sort(infl, decreasing = TRUE))
  bind_rows(lapply(c(0, 1, 3, 5), function(k) { d <- D14[!D14$subject_id %in% head(top, k), ]
    data.frame(model = m, dropped = k, gain = mean(sapply(split(d, d$rep), gain14, m = m)),
               deaths_dropped = sum(!duplicated(D14$subject_id) & D14$subject_id %in% head(top, k) & D14$status == 1)) }))
}))
write.csv(V2, file.path(OUT_DIR, "V35_V2_influence.csv"), row.names = FALSE); print(V2, digits = 3)

# V3 ---------------------------------------------------------------------------
lg <- function(x) qlogis(pmin(pmax(x, 0.005), 0.995))
sm <- function(D, scale_fn, strata = TRUE) {
  D$z_int <- as.numeric(scale(scale_fn(D$risk))); D$z_clin <- as.numeric(scale(scale_fn(D$r_clin)))
  D$lm <- as.integer(sub("LM_", "", D$spec)); D$tstop <- pmax(pmin(D$time, HORIZON), D$lm + 0.5)
  f <- if (strata) coxph(Surv(lm, tstop, status) ~ z_int + z_clin + strata(lm) + cluster(subject_id), data = D)
       else coxph(Surv(lm, tstop, status) ~ z_int + z_clin + cluster(subject_id), data = D)
  b <- unname(coef(f)["z_int"]); se <- sqrt(f$var[1, 1])
  c(hr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)))
}
pct <- function(x) rank(x) / length(x)
V3 <- bind_rows(lapply(mods, function(m) {
  Q <- P[P$spec %in% c("LM_7", "LM_14", "LM_21"), ]
  C <- Q[Q$model == "clinonly4", c("rep", "spec", "subject_id", "risk")]; names(C)[4] <- "r_clin"
  D <- merge(Q[Q$model == m, ], C, by = c("rep", "spec", "subject_id"))
  rows <- list(c(what = "all landmarks, logit scale (as reported)", sm(D, lg)),
               c(what = "all landmarks, percentile scale", sm(D, pct)),
               c(what = "repeat 1 only", sm(D[D$rep == min(D$rep), ], lg)))
  for (s in c("LM_7", "LM_14", "LM_21")) rows[[length(rows) + 1]] <- c(what = paste("only", s), sm(D[D$spec == s, ], lg, strata = FALSE))
  cbind(model = m, as.data.frame(do.call(rbind, rows)))
}))
V3[, c("hr", "lo", "hi", "p")] <- lapply(V3[, c("hr", "lo", "hi", "p")], function(x) round(as.numeric(x), 3))
write.csv(V3, file.path(OUT_DIR, "V35_V3_supermodel_checks.csv"), row.names = FALSE); print(V3)

# V4 ---------------------------------------------------------------------------
V4 <- bind_rows(lapply(c("clinonly4", mods), function(m) {
  d <- D14[D14$model == m, ]; d$tstop <- pmax(pmin(d$time, HORIZON), 14.5)
  f <- coxph(Surv(rep(14, nrow(d)), tstop, status) ~ lg(risk) + cluster(subject_id), data = d)
  data.frame(model = m, calibration_slope = unname(coef(f)), lo = (coef(f) - 1.96 * sqrt(f$var[1, 1])),
             hi = coef(f) + 1.96 * sqrt(f$var[1, 1]))
}))
write.csv(V4, file.path(OUT_DIR, "V35_V4_calibration_slope.csv"), row.names = FALSE); print(V4, digits = 3)
message("35 done: send revision_out/V35_*.csv")
