# Time-aware hazard ratio with tuned trees.

suppressPackageStartupMessages({ library(survival); library(dplyr) })
OUT_DIR <- get0("OUT_DIR", ifnotfound = "revision_out"); HORIZON <- get0("HORIZON", ifnotfound = 60)
ck <- list.files(file.path(OUT_DIR, "o34_ck"), "^TUNE_r\\d+\\.rds$", full.names = TRUE)
if (!length(ck)) stop("no TUNE checkpoints found under ", file.path(OUT_DIR, "o34_ck"))
P <- bind_rows(lapply(ck, function(f) readRDS(f)$P)); P$status <- as.integer(P$status == 1)
P <- P[P$spec %in% c("LM_7", "LM_14", "LM_21"), ]
lg <- function(x) qlogis(pmin(pmax(x, 0.005), 0.995))
sm <- function(Q, m) {
  C <- Q[Q$model == "clinonly4", c("rep", "spec", "subject_id", "risk")]; names(C)[4] <- "r_clin"
  D <- merge(Q[Q$model == m, ], C, by = c("rep", "spec", "subject_id"))
  D$z_int <- as.numeric(scale(lg(D$risk))); D$z_clin <- as.numeric(scale(lg(D$r_clin)))
  D$lm <- as.integer(sub("LM_", "", D$spec)); D$tstop <- pmax(pmin(D$time, HORIZON), D$lm + 0.5)
  f <- coxph(Surv(lm, tstop, status) ~ z_int + z_clin + strata(lm) + cluster(subject_id), data = D)
  b <- unname(coef(f)["z_int"]); se <- sqrt(f$var[1, 1])
  data.frame(model = m, repeats = length(unique(D$rep)), rows = nrow(D),
             hr_per_sd = exp(b), ci_lo = exp(b - 1.96 * se), ci_hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)))
}
out <- bind_rows(lapply(c("default", "tuned"), function(v) {
  Q <- P[P$version == v, ]
  cbind(trees = v, bind_rows(lapply(c("staged_apriori", "parallel_apriori"), function(m) sm(Q, m))))
}))
write.csv(out, file.path(OUT_DIR, "V37_tuned_supermodel.csv"), row.names = FALSE)
print(out, digits = 3)
message("37 done: send revision_out/V37_tuned_supermodel.csv")
