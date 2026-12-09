# Check that the omics sample age covariate from 15 reaches the trees.

fa <- setNames(lapply(LMN, function(lm) list(
  taxa = intersect(domain_taxa_all, rownames(microbiome_matrix_bin)),
  genes = intersect(domain_genes_all, rownames(transcriptome_matrix)))), LMN)
fid <- make_folds(VAL_SUBJ$strat, 3, VAL_SEED + 1)
train <- S_ALL[fid != 1]
tr <- build_lm_union(train, R15_LMS, "bsv_apriori", fa, slopes = FALSE)

cat("in vars_to_exclude:", "omics_sample_age" %in% vars_to_exclude, "\n")
for (sp in SPECS) {
  d <- spec_df(tr, sp, "LOCF")
  d$omics_sample_age <- sample_age(d$subject_id, d$row_lm)
  tr2 <- d[, setdiff(names(d), c("subject_id", "post_intub_daynum"))]
  fl <- tr$feats[paste0("LM_", sp$lms)]
  pools <- get_pools(tr2, sp$name, "LOCF", feats = fl[[1]])
  pools$omic <- intersect(pools$omic, c(own_omic_cols(fl, tr$colmap, "LOCF"), "omics_sample_age"))
  fits <- fit_core_models(tr2, pools, which = c("parallel", "staged"))
  use <- sapply(fits, function(f) {
    if (is.null(f$splits)) return("no splits")
    v <- rownames(f$splits); prim <- unique(f$frame$var[f$frame$var != "<leaf>"])
    if ("omics_sample_age" %in% prim) "PRIMARY" else if ("omics_sample_age" %in% v) "surrogate/competitor only" else "not used"
  })
  cat(sprintf("%-10s n=%d  non-NA age=%d  median=%.0f  in pool=%s  | %s\n", sp$name, nrow(d),
              sum(!is.na(d$omics_sample_age)), median(d$omics_sample_age, na.rm = TRUE),
              "omics_sample_age" %in% pools$omic, paste(names(use), use, sep = ": ", collapse = "; ")))
}
