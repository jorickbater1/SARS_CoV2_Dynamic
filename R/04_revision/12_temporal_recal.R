# Wave 1 to wave 2 holdout with recalibration in the large.

T_LMS <- c(7, 14, 21)
N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = paste0("LM_", T_LMS))
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)
VAL_MODELS <- c("clinonly4", "parallel", "staged")

is_w1 <- grepl("^(1|first|one|wave 1|wave1|w1)$", tolower(trimws(VAL_SUBJ$wave)))
train <- VAL_SUBJ$subject_id[is_w1]
test  <- VAL_SUBJ$subject_id[!is_w1 & !is.na(VAL_SUBJ$wave) & nzchar(VAL_SUBJ$wave)]
message("train wave 1 n=", length(train), "; test wave 2 n=", length(test))

fa <- setNames(lapply(T_LMS, function(tt) list(
  taxa = intersect(domain_taxa_all, rownames(microbiome_matrix_bin)),
  genes = intersect(domain_genes_all, rownames(transcriptome_matrix)))), paste0("LM_", T_LMS))
tr <- build_lm_union(train, T_LMS, "bsv_apriori", fa, slopes = FALSE)
te <- build_lm_union(test,  T_LMS, "bsv_apriori", fa, slopes = FALSE)
P  <- fit_predict(tr, list(test = te), fold = 1L)$preds$test

km_at <- function(time, status, h) { sf <- survfit(Surv(time, status) ~ 1); 1 - c(1, sf$surv)[findInterval(h, sf$time) + 1] }
cll <- function(p) log(-log(1 - pmin(pmax(p, 1e-4), 1 - 1e-4)))
inv <- function(x) 1 - exp(-exp(x))

recal <- function(P) {
  out <- P
  for (g in split(seq_len(nrow(P)), list(P$model, P$spec), drop = TRUE)) {
    obs <- km_at(P$time[g], P$status[g], P$h[g][1])
    ok <- is.finite(P$risk[g])
    if (!is.finite(obs) || !any(ok)) next
    f <- function(d) mean(inv(cll(P$risk[g][ok]) + d)) - obs
    d <- tryCatch(uniroot(f, c(-10, 10))$root, error = function(e) 0)
    out$risk[g][ok] <- inv(cll(P$risk[g][ok]) + d)
  }
  out
}
citl <- function(P) dplyr::bind_rows(lapply(split(P, list(P$model, P$spec), drop = TRUE), function(x)
  data.frame(model = x$model[1], spec = x$spec[1], mean_pred = mean(x$risk, na.rm = TRUE),
             observed_km = km_at(x$time, x$status, x$h[1]))))

M0 <- cbind(version = "as_trained", eval_with_ref(P, "clinonly4"))
M1 <- cbind(version = "recalibrated", eval_with_ref(recal(P), "clinonly4"))
M  <- dplyr::bind_rows(M0, M1) %>% dplyr::filter(eval_lm == "all") %>%
  dplyr::left_join(citl(P), by = c("model", "spec"))
ref <- M %>% dplyr::filter(model == "clinonly4") %>% dplyr::select(version, spec, c_ref = cindex, lr_ref = lr_tier, b_ref = brier)
M  <- M %>% dplyr::left_join(ref, by = c("version", "spec")) %>%
  dplyr::mutate(d_cindex = cindex - c_ref, d_lr_tier = lr_tier - lr_ref, d_brier = brier - b_ref) %>%
  dplyr::select(version, spec, model, n, events, mean_pred, observed_km, idi, lr_tier, d_lr_tier, cindex, d_cindex, brier, d_brier, calib)
save_out(M, "T_temporal_recal.csv", "R1 (3), (4); R3 external validation",
         "Wave 1 -> wave 2, a priori omics: metrics as trained and after one-parameter recalibration-in-the-large per model")
print(M %>% dplyr::filter(model != "clinonly4") %>% dplyr::select(version, spec, model, idi, d_lr_tier, d_cindex, d_brier), digits = 3)
