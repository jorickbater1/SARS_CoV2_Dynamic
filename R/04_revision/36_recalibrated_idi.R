# Out-of-fold IDI after cross-fitted recalibration of leaf risks.

suppressPackageStartupMessages({ library(dplyr) })
OUT_DIR <- get0("OUT_DIR", ifnotfound = "revision_out"); B <- get0("V36_B", ifnotfound = 500)
ck <- list.files(file.path(OUT_DIR, "cv10_ck"), "^r\\d+\\.rds$", full.names = TRUE)
if (!length(ck)) stop("no cv10_ck predictions found under ", OUT_DIR)
P <- bind_rows(lapply(ck, readRDS)); P$status <- as.integer(P$status == 1)
P <- P[P$model %in% c("clinonly4", "staged_apriori", "parallel_apriori") & P$spec %in% c("LM_7", "LM_14", "LM_21", "S07_14_21"), ]
lg <- function(x) qlogis(pmin(pmax(x, 0.005), 0.995))

# cross-fitted recalibration within repeat x spec x model
recal <- function(d) {
  d$risk_cal <- NA_real_
  for (f in unique(d$fold)) {
    tr <- d[d$fold != f, ]; te <- d$fold == f
    fit <- suppressWarnings(stats::glm(status ~ lg(risk), family = binomial, data = tr))
    d$risk_cal[te] <- stats::predict(fit, newdata = d[te, ], type = "response")
  }
  d
}
P <- bind_rows(lapply(split(P, list(P$rep, P$spec, P$model), drop = TRUE), recal))
slopes <- P %>% group_by(spec, model) %>%
  summarise(slope = unname(stats::coef(suppressWarnings(stats::glm(status ~ lg(risk), family = binomial)))[2]), .groups = "drop")

idi <- function(r0, r1, e) (mean(r1[e == 1]) - mean(r0[e == 1])) - (mean(r1[e == 0]) - mean(r0[e == 0]))
one <- function(g, col) mean(sapply(split(g, g$rep), function(z) idi(z[[paste0(col, "_ref")]], z[[col]], z$status)))
R <- P[P$model == "clinonly4", c("rep", "spec", "subject_id", "row_lm", "risk", "risk_cal")]
names(R)[5:6] <- c("risk_ref", "risk_cal_ref")
Q <- merge(P[P$model != "clinonly4", ], R, by = c("rep", "spec", "subject_id", "row_lm"))
out <- bind_rows(lapply(split(Q, list(Q$spec, Q$model), drop = TRUE), function(g) {
  subj <- unique(g$subject_id); idx <- split(seq_len(nrow(g)), g$subject_id); set.seed(2026)
  bt <- replicate(B, { s <- g[unlist(idx[sample(subj, length(subj), TRUE)], use.names = FALSE), ]
    c(one(s, "risk"), one(s, "risk_cal")) })
  data.frame(spec = g$spec[1], model = g$model[1],
             idi_raw = one(g, "risk"), raw_lo = quantile(bt[1, ], .025), raw_hi = quantile(bt[1, ], .975),
             idi_recal = one(g, "risk_cal"), recal_lo = quantile(bt[2, ], .025), recal_hi = quantile(bt[2, ], .975),
             recal_pr_gt0 = mean(bt[2, ] > 0), row.names = NULL)
}))
out <- out[order(out$model, match(out$spec, c("LM_7", "LM_14", "LM_21", "S07_14_21"))), ]
write.csv(out, file.path(OUT_DIR, "V36_recalibrated_idi.csv"), row.names = FALSE)
print(as.data.frame(slopes), digits = 3); print(out, digits = 3)
message("36 done: send revision_out/V36_recalibrated_idi.csv")
