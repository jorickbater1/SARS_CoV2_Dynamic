# Rebuild the 1,000 and 2,000 feature tree sets (Supplementary Fig. 3).

V18 <- "Reduced_Long_Update_v18.R"
V14 <- "Reduced_Rpart_Alt_v14.R"
OUT <- c(`2000` = "2000f_v18", `1000` = "1000f_v18")

rds_files <- c(
  "lm_feature_selections_mefandbsv.rds", "lm_locf_sets_mefandbsv.rds",
  "lm_locf_sets_sofa_mefandbsv.rds", "lm_slope_sets_mefandbsv.rds",
  "lm_slope_sets_sofa_mefandbsv.rds",
  paste0(rep(c("locf_trees_", "slope_trees_"), each = 6),
         c("clin_omics", "clin_omics4", "clinonly", "clinonly4", "omics4", "clin_micro4"), ".rds"))

for (b in names(OUT)) {
  message("\n===== FEATURE BUDGET ", b, " =====")
  FEAT_BUDGET <- as.integer(b)
  t_start <- Sys.time()
  source(V18)
  # v14 ends with gtsave(), which can fail when run unattended; the trees are
  # saved before that point, so carry on if they were written in this pass
  tryCatch(source(V14), error = function(e) message("v14 stopped: ", conditionMessage(e)))
  tree_rds <- grep("trees_", rds_files, value = TRUE)
  fresh <- file.exists(tree_rds) & file.mtime(tree_rds) >= t_start
  if (!all(fresh)) stop("v14 did not save all trees for budget ", b, ": ", paste(tree_rds[!fresh], collapse = ", "))
  dir.create(OUT[[b]], showWarnings = FALSE)
  ok <- file.copy(rds_files, file.path(OUT[[b]], rds_files), overwrite = TRUE)
  if (!all(ok)) warning("Not copied: ", paste(rds_files[!ok], collapse = ", "))
  message("Saved ", sum(ok), " files to ", OUT[[b]])
}
rm(FEAT_BUDGET)
message("\nDone. Now source the IDI script (for calculate_all_idi), then Reduced_1kvs2k_v3.R")
