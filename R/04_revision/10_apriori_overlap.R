# A priori features scored separately on wave 1 and wave 2 patients (overlap with the source analysis).

O_K <- 3; O_REPEATS <- 1:4; O_LMS <- c(7, 14, 21)
if (exists("O_OVERRIDES")) for (nm in names(O_OVERRIDES)) assign(nm, O_OVERRIDES[[nm]])

N2_DEFINE_ONLY <- TRUE
N2_OVERRIDES <- list(N2_SPECS = paste0("LM_", O_LMS))
source("06_overnight_night2.R")
rm(N2_DEFINE_ONLY, N2_OVERRIDES)
VAL_MODELS <- c("clinonly4", "parallel", "staged")

O_CK  <- file.path(OUT_DIR, "overlap_ck"); dir.create(O_CK, recursive = TRUE, showWarnings = FALSE)
O_LOG <- file.path(OUT_DIR, "overlap_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = O_LOG, append = TRUE); message(msg)
}

# ---- subsets -----------------------------------------------------------------
subj_of <- function(m) unique(sub("_.*", "", colnames(m)))
omics_subj <- union(subj_of(transcriptome_matrix), subj_of(microbiome_matrix_bin))
is_w1 <- grepl("^(1|first|one|wave 1|wave1|w1)$", tolower(trimws(VAL_SUBJ$wave)))
SUBSETS <- list(
  all    = VAL_SUBJ$subject_id,
  no_ovl = VAL_SUBJ$subject_id[!(is_w1 & VAL_SUBJ$subject_id %in% omics_subj)],
  wave2  = VAL_SUBJ$subject_id[!is_w1 & !is.na(VAL_SUBJ$wave) & nzchar(VAL_SUBJ$wave)])
nlog("Subsets: ", paste(names(SUBSETS), lengths(SUBSETS), sep = "=", collapse = ", "),
     " (waves: ", paste(names(table(VAL_SUBJ$wave)), table(VAL_SUBJ$wave), sep = "=", collapse = ", "), ")")
if (length(SUBSETS$wave2) < 20) nlog("WARNING: wave labels may not be recognised; check VAL_SUBJ$wave")

apriori_feats <- function(lms) setNames(lapply(lms, function(tt) list(
  taxa = intersect(domain_taxa_all, rownames(microbiome_matrix_bin)),
  genes = intersect(domain_genes_all, rownames(transcriptome_matrix)))), paste0("LM_", lms))
relabel <- function(p, suffix) { p <- p[p$model != "clinonly4", ]; p$model <- paste0(p$model, "_", suffix); p }

job_overlap <- function(r) {
  ck <- file.path(O_CK, sprintf("k%d_r%02d.rds", O_K, r))
  if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time()
  fid <- make_folds(VAL_SUBJ$strat, O_K, VAL_SEED + r)
  P <- list()
  for (f in seq_len(O_K)) {
    test <- S_ALL[fid == f]; train <- setdiff(S_ALL, test)
    tr <- build_lm_union(train, O_LMS, "bsv_apriori", NULL, slopes = FALSE)
    te <- build_lm_union(test,  O_LMS, "bsv_apriori", tr$feats, slopes = FALSE)
    fp <- fit_predict(tr, list(test = te), fold = f)$preds$test
    P[[length(P) + 1]] <- fp[fp$model == "clinonly4", ]
    P[[length(P) + 1]] <- relabel(fp, "full")
    fa <- apriori_feats(O_LMS)
    tr3 <- build_lm_union(train, O_LMS, "bsv_apriori", fa, slopes = FALSE)
    te3 <- build_lm_union(test,  O_LMS, "bsv_apriori", fa, slopes = FALSE)
    P[[length(P) + 1]] <- relabel(fit_predict(tr3, list(test = te3), fold = f)$preds$test, "apriori")
    rm(tr, te, tr3, te3); gc(verbose = FALSE)
  }
  P <- dplyr::bind_rows(P)
  met <- dplyr::bind_rows(lapply(names(SUBSETS), function(s) {
    m <- eval_with_ref(P[P$subject_id %in% SUBSETS[[s]], ], "clinonly4")
    if (is.null(m) || !nrow(m)) NULL else cbind(subset = s, m)
  }))
  saveRDS(list(metrics = cbind(rep = r, met)), ck)
  nlog("repeat ", r, " done (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}

nlog("Overlap check start")
for (r in O_REPEATS) tryCatch(job_overlap(r), error = function(e) nlog("FAILED repeat ", r, ": ", conditionMessage(e)))

R <- lapply(list.files(O_CK, "\\.rds$", full.names = TRUE), readRDS)
L <- dplyr::bind_rows(lapply(R, `[[`, "metrics"))
if (nrow(L)) {
  ids <- c("rep", "subset", "spec", "eval_lm")
  refm <- L %>% dplyr::filter(model == "clinonly4") %>% dplyr::select(dplyr::all_of(ids), cindex_ref = cindex, lr_tier_ref = lr_tier, brier_ref = brier)
  L <- L %>% dplyr::left_join(refm, by = ids) %>%
    dplyr::mutate(d_cindex = cindex - cindex_ref, d_lr_tier = lr_tier - lr_tier_ref, d_brier = brier - brier_ref)
  save_out(L, "O_overlap_long.csv", "R1 (4)", "A priori vs full omics, scored on all / non-overlap / wave 2 patients, per repeat")
  S <- L %>% dplyr::filter(eval_lm == "all") %>%
    tidyr::pivot_longer(c(idi, lr_tier, d_lr_tier, cindex, d_cindex, brier, d_brier), names_to = "metric") %>%
    dplyr::group_by(subset, spec, model, metric) %>%
    dplyr::summarise(runs = sum(!is.na(value)), n = round(mean(n)), events = round(mean(events)),
                     mean = mean(value, na.rm = TRUE), positive = sum(value > 0, na.rm = TRUE),
                     min = suppressWarnings(min(value, na.rm = TRUE)), max = suppressWarnings(max(value, na.rm = TRUE)), .groups = "drop")
  save_out(S, "O_overlap_summary.csv", "R1 (4)", "Mean, repeats with gain > 0, min, max; primary = idi, d_lr_tier")
}
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
nlog("Overlap check finished.")
