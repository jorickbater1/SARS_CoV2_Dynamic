# =====================================================================
# TEDDY multi-omics longitudinal pipeline , data.allsubjects.RData (v3)
# - Single source: data.allsubjects.RData
# - Cross-modality key: NIDDK.id + COLLINTERVAL
# - NO k-over-A prevalence filter (all taxa/genes pass through)
# - Per-landmark budget: 500 taxa + 500 genes (250 MEFISTO + 250 BSV each)
# =====================================================================

setwd("~/Desktop/Huilin Research")

library(dplyr)
library(tidyr)
library(tibble)
library(phyloseq)
library(MOFA2)

USE_GE <- TRUE

# ---- Per-landmark budgets -------------------------------------------
TAXA_BUDGET     <- 500
GENE_BUDGET     <- 500
MEFISTO_TAXA    <- 250
MEFISTO_GENES   <- 250

# ---- Clinical variable lists (curated, no outcome leakage) ----------
numericcov <- c(
  "birth_weight", "gestational_age", "apgar_score", "Maternal_BMI",
  "Maternal_WeightGain_Pregnancy",
  "time_to_brstfed_stop", "time_to_excl_stop",
  "age_at_solid_start", "age_at_cow_milk_start", "age_at_gluten_start",
  "age_at_cereals_start", "age_at_meats_start",
  "age_at_vegetables_start", "age_at_fruits_start",
  "mom_num_antibiotics", "time_since_abx", "Household_Siblings",
  "shannon_div", "AlphaDiv_OTUs_16S", "AlphaDiv_Shannon_16S",
  "AlphaDiv_OTUs_138shotgun", "AlphaDiv_Shannon_138shotgun",
  "Microbiota_Age_16S", "MAZ_16S"
)

categoricalcov <- c(
  "Sex", "country", "race_ethnicity", "fdr",
  "hla_5grps", "HLA_Category",
  "delivery_simple", "Birth_Mode", "Preterm", "birth_month",
  "maternal_diabetes", "Maternal_Diabetes_Medication",
  "Maternal_Antibiotics", "maternal_ab_exp", "Antibioticsduringpregnancy",
  "Maternal_Probiotics", "Maternal_PreEclampsia_Toxemia",
  "Maternal_BMI_Category",
  "ever_brstfed", "brst_fed", "breastfeeding", "Breastmilk_Combined",
  "solid_food", "cows_milk", "gluten", "cereal",
  "meat", "vegetables", "fruits", "Formula_Any",
  "probiotic_supplemental_ever", "probiotics_ongoing",
  "Probiotic", "Vitamin_D",
  "Antibiotics", "last_abx_type",
  "Daycare_Exposure", "Child_Lives_On_Farm_With_Animals",
  "Household_Furry", "Household_Fluffy",
  "Celiac_Disease", "Any_Chronic", "Any_Acute",
  "DMM_Cluster_138shotgun", "DMM_Cluster_16S", "Bacteroides_yesno_16S"
)

exclude_leakage <- c(
  "MIAA_pos", "GAD_pos", "IA2A_pos",
  "age_first_MIAA", "age_first_GAD", "age_first_IA2A", "age_first_pos",
  "age_mult_persist",
  "single_persist_conf", "two_persist_conf", "three_persist_conf",
  "two_or_more_persistent", "num_persistent", "persistency_category",
  "t1d", "age_t1d", "t1d_sero_control",
  "IA_casecontrol_ind", "IA_casecontrol_outcome",
  "T1D_casecontrol_ind", "T1D_casecontrol_outcome",
  "IA_Outcome", "T1D_Outcome"
)

# =====================================================================
# 1. LOAD data.allsubjects.RData
# =====================================================================
load("data.allsubjects.RData")

physeq  <- both.data$physeq
ge      <- both.data$geneexpression
meta_ge <- both.data$meta.geneexpression

# ---- Microbiome from phyloseq ---------------------------------------
otu <- as(otu_table(physeq), "matrix")
if (taxa_are_rows(physeq)) otu <- t(otu)
otu_df <- as.data.frame(otu, check.names = FALSE) %>%
  tibble::rownames_to_column("phy_sample_id")

# Canonical subject_id across modalities = NIDDK.id
samp_df <- as(sample_data(physeq), "data.frame") %>%
  tibble::rownames_to_column("phy_sample_id") %>%
  mutate(subject_id_orig = subject_id,
         subject_id      = as.integer(as.character(NIDDK.id)))

need_cols <- c("subject_id", "COLLINTERVAL", "age_at_collection",
               "age_first_GAD", "GAD_pos",
               "age_first_MIAA", "MIAA_pos",
               "age_first_IA2A", "IA2A_pos")
missing <- setdiff(need_cols, names(samp_df))
if (length(missing) > 0)
  stop("Missing required sam_data columns: ", paste(missing, collapse = ", "))

data_micro <- samp_df %>%
  left_join(otu_df, by = "phy_sample_id") %>%
  arrange(subject_id, COLLINTERVAL) %>%
  distinct(phy_sample_id, subject_id, COLLINTERVAL, age_at_collection,
           .keep_all = TRUE)

# NO k-over-A filter , keep all taxa
taxa_keep <- setdiff(colnames(otu_df), "phy_sample_id")
cat("Microbiome: keeping all", length(taxa_keep), "taxa (no prevalence filter)\n")

# Drop empty samples, convert raw counts to relative abundance
rs <- rowSums(as.matrix(data_micro[, taxa_keep]), na.rm = TRUE)
data_micro <- data_micro[is.finite(rs) & rs > 0, ]
feat_mat <- as.matrix(data_micro[, taxa_keep])
data_micro[, taxa_keep] <- feat_mat / rowSums(feat_mat, na.rm = TRUE)

# ---- Survival labels ------------------------------------------------
data_surv <- samp_df %>%
  arrange(subject_id, COLLINTERVAL) %>%
  select(phy_sample_id, subject_id, COLLINTERVAL, age_at_collection,
         age_first_GAD, GAD_pos, age_first_MIAA, MIAA_pos,
         age_first_IA2A, IA2A_pos) %>%
  mutate(
    across(c(GAD_pos, MIAA_pos, IA2A_pos), \(x) coalesce(as.logical(x), FALSE),
           .names = "{.col}_d"),
    delta_any  = GAD_pos_d | MIAA_pos_d | IA2A_pos_d,
    delta_time = if_else(
      delta_any,
      pmin(if_else(GAD_pos_d,  age_first_GAD,  Inf),
           if_else(MIAA_pos_d, age_first_MIAA, Inf),
           if_else(IA2A_pos_d, age_first_IA2A, Inf), na.rm = TRUE),
      pmin(age_first_GAD, age_first_MIAA, age_first_IA2A, na.rm = TRUE)
    ),
    delta_time = na_if(delta_time, Inf)
  ) %>%
  distinct()

data_surv <- data_surv %>%
  group_by(subject_id) %>%
  mutate(delta_time       = coalesce(delta_time, last(age_at_collection)),
         delta_time_years = delta_time / 365.25) %>%
  ungroup() %>%
  select(-age_first_GAD, -GAD_pos, -GAD_pos_d,
         -age_first_MIAA, -MIAA_pos, -MIAA_pos_d,
         -age_first_IA2A, -IA2A_pos, -IA2A_pos_d,
         -delta_time) %>%
  distinct(phy_sample_id, subject_id, COLLINTERVAL, .keep_all = TRUE) %>%
  arrange(subject_id, COLLINTERVAL) %>%
  group_by(subject_id) %>%
  mutate(visit_idx = dense_rank(COLLINTERVAL)) %>%
  ungroup()

# ---- Clinical covariates --------------------------------------------
clin_keep <- intersect(c(numericcov, categoricalcov), names(samp_df))
clin_long <- samp_df %>%
  distinct(phy_sample_id, subject_id, COLLINTERVAL, .keep_all = TRUE) %>%
  select(phy_sample_id, subject_id, COLLINTERVAL, all_of(clin_keep))

data_long_final <- data_surv %>%
  left_join(clin_long, by = c("phy_sample_id", "subject_id", "COLLINTERVAL")) %>%
  left_join(
    data_micro %>%
      distinct(phy_sample_id, subject_id, COLLINTERVAL, .keep_all = TRUE) %>%
      select(phy_sample_id, subject_id, COLLINTERVAL, all_of(taxa_keep)),
    by = c("phy_sample_id", "subject_id", "COLLINTERVAL")
  ) %>%
  mutate(age_at_collection_years = age_at_collection / 365.25) %>%
  select(-any_of(exclude_leakage), -age_at_collection)

micro_cols <- intersect(taxa_keep, colnames(data_long_final))

subj <- data_long_final %>%
  arrange(subject_id, visit_idx) %>%
  group_by(subject_id) %>%
  summarise(event   = max(delta_any, na.rm = TRUE),
            T_tilde = delta_time_years[which.max(visit_idx)], .groups = "drop")
cat("N =", nrow(subj), "| Events:", sum(subj$event),
    "| Censored:", sum(!subj$event), "\n")

# =====================================================================
# 2. GENE EXPRESSION (joined on NIDDK.id + COLLINTERVAL)
# =====================================================================
if (USE_GE) {
  ge_df <- as.data.frame(ge, check.names = FALSE) %>%
    tibble::rownames_to_column("ge_sample_id")
  
  ge_long <- ge_df %>%
    left_join(
      meta_ge %>%
        mutate(ge_sample_id = as.character(sample_id),
               subject_id   = as.integer(as.character(NIDDK.id)),
               COLLINTERVAL = as.numeric(collinterval)) %>%
        select(ge_sample_id, subject_id, COLLINTERVAL),
      by = "ge_sample_id"
    ) %>%
    select(-ge_sample_id)
  
  ge_cols <- setdiff(names(ge_long), c("subject_id", "COLLINTERVAL"))
  
  merged_all <- data_long_final %>%
    mutate(subject_id = as.integer(subject_id)) %>%
    left_join(
      ge_long %>% distinct(subject_id, COLLINTERVAL, .keep_all = TRUE),
      by = c("subject_id", "COLLINTERVAL")
    ) %>%
    mutate(subject_id = as.character(subject_id))
  
  ge_in_merged <- intersect(ge_cols, names(merged_all))
  cat("[INFO] GE merged: ", length(ge_in_merged), "gene cols\n")
} else {
  merged_all   <- data_long_final %>% mutate(subject_id = as.character(subject_id))
  ge_cols      <- character(0)
  ge_in_merged <- character(0)
}

merged_all <- merged_all %>%
  mutate(across(any_of(categoricalcov), as.factor))

cat("merged_all dims:", nrow(merged_all), "x", ncol(merged_all),
    "| GE cols present:", length(ge_in_merged), "\n")

# =====================================================================
# 3. VARIABLE SETS
# =====================================================================
static_vars <- c("delta_any", "delta_time_years")
omics_vars  <- c(micro_cols, ge_in_merged)

numericcov     <- intersect(numericcov,     names(merged_all))
categoricalcov <- intersect(categoricalcov, names(merged_all))

cat("Microbiome features:", length(micro_cols),
    "| GE features:", length(ge_in_merged),
    "| Clinical num:", length(numericcov),
    "| Clinical cat:", length(categoricalcov), "\n")

# =====================================================================
# 4. BUILD OMICS MATRICES , NO k-over-A FILTER
# =====================================================================
# Drop rows with NA age (would produce malformed "subject_NA" sample labels)
n_before <- nrow(merged_all)
merged_all <- merged_all %>% dplyr::filter(!is.na(age_at_collection_years))
cat("Dropped", n_before - nrow(merged_all), "rows with NA age_at_collection_years\n")

# Round age to 6 decimals so pastetoparse round-trip is lossless
merged_all <- merged_all %>%
  dplyr::mutate(age_at_collection_years = round(age_at_collection_years, 6))

sample_labels <- paste0(merged_all$subject_id, "_",
                        formatC(merged_all$age_at_collection_years,
                                format = "f", digits = 6))

# --- Microbiome: raw rel-abundance, CLR, binary -----------------------
micro_mat_obs_x_taxa <- as.matrix(merged_all[, micro_cols, drop = FALSE])
microbiome_matrix_raw <- t(micro_mat_obs_x_taxa)
colnames(microbiome_matrix_raw) <- sample_labels
rownames(microbiome_matrix_raw) <- micro_cols

clr_sample <- function(x) {
  x <- as.numeric(x)
  pos <- x[x > 0 & !is.na(x)]
  if (length(pos) == 0) return(rep(0, length(x)))
  eps <- min(pos) / 2
  x[is.na(x) | x == 0] <- eps
  log_x <- log(x)
  log_x - mean(log_x)
}
microbiome_matrix_clr <- apply(microbiome_matrix_raw, 2, clr_sample)
rownames(microbiome_matrix_clr) <- rownames(microbiome_matrix_raw)
colnames(microbiome_matrix_clr) <- colnames(microbiome_matrix_raw)

microbiome_matrix_bin <- ifelse(microbiome_matrix_raw > 0 & !is.na(microbiome_matrix_raw),
                                1, 0)

cat("Microbiome matrices:", nrow(microbiome_matrix_raw), "taxa x",
    ncol(microbiome_matrix_raw), "samples (NO prevalence filter)\n")

# --- Transcriptome ----------------------------------------------------
if (USE_GE && length(ge_in_merged) > 0) {
  ge_mat_obs_x_genes <- as.matrix(merged_all[, ge_in_merged, drop = FALSE])
  transcriptome_matrix <- t(ge_mat_obs_x_genes)
  colnames(transcriptome_matrix) <- sample_labels
  
  # Drop only fully empty rows/cols (housekeeping, not prevalence filtering)
  row_ok <- apply(transcriptome_matrix, 1, function(x) !all(is.na(x) | x == 0))
  transcriptome_matrix <- transcriptome_matrix[row_ok, , drop = FALSE]
  col_ok <- apply(transcriptome_matrix, 2, function(x) !all(is.na(x) | x == 0))
  transcriptome_matrix <- transcriptome_matrix[, col_ok, drop = FALSE]
  transcriptome_matrix[is.na(transcriptome_matrix)] <- 0
  
  cat("Transcriptome matrix:", nrow(transcriptome_matrix), "genes x",
      ncol(transcriptome_matrix), "samples (NO prevalence filter)\n")
} else {
  transcriptome_matrix <- matrix(0, 0, 0)
}

# =====================================================================
# 5. HELPERS
# =====================================================================
get_subj <- function(ids) sub("_.*", "", ids)
get_time <- function(ids) {
  t <- suppressWarnings(as.numeric(sub(".*_", "", ids)))
  if (any(is.na(t))) warning("get_time: ", sum(is.na(t)),
                             " labels failed to parse — check sample_labels")
  t
}

calc_between_subj_var_mat <- function(mat, max_t) {
  if (ncol(mat) == 0 || nrow(mat) == 0)
    return(setNames(rep(NA_real_, nrow(mat)), rownames(mat)))
  col_times <- get_time(colnames(mat))
  m <- mat[, col_times <= max_t, drop = FALSE]
  if (ncol(m) == 0) return(setNames(rep(NA_real_, nrow(mat)), rownames(mat)))
  ids <- get_subj(colnames(m))
  apply(m, 1, function(x) {
    sm <- tapply(x, ids, function(v) if (sum(!is.na(v)) >= 1) mean(v, na.rm = TRUE) else NA)
    var(sm, na.rm = TRUE)
  })
}

get_long <- function(mat) {
  if (nrow(mat) == 0 || ncol(mat) == 0)
    return(data.frame(subject_id = character(0),
                      age_at_collection_years = numeric(0)))
  ids <- colnames(mat)
  df <- as.data.frame(t(mat), check.names = FALSE, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  df$subject_id <- sub("_.*", "", ids)
  df$age_at_collection_years <- round(as.numeric(sub(".*_", "", ids)), 6)
  df
}

# =====================================================================
# 6. MEFISTO + BSV FEATURE SELECTION
# =====================================================================
reticulate::py_require("h5py")
reticulate::py_require("mofapy2")
reticulate::py_run_string("
import h5py
_h5py_original_create_dataset = h5py.Group.create_dataset
")

run_mefisto_select <- function(mb_clr_lm, tx_lm, sample_ids, lm_name,
                               budget_taxa, budget_genes) {
  budget_taxa  <- min(budget_taxa,  nrow(mb_clr_lm))
  budget_genes <- min(budget_genes, nrow(tx_lm))
  
  times     <- get_time(sample_ids)
  clean_ids <- paste0("s", seq_along(sample_ids))
  
  mb_m <- mb_clr_lm[, sample_ids, drop = FALSE]
  tx_m <- tx_lm[,    sample_ids, drop = FALSE]
  
  taxa_map <- setNames(rownames(mb_m), paste0("taxa_", seq_len(nrow(mb_m))))
  gene_map <- setNames(rownames(tx_m), paste0("gene_", seq_len(nrow(tx_m))))
  rownames(mb_m) <- names(taxa_map); rownames(tx_m) <- names(gene_map)
  colnames(mb_m) <- clean_ids; colnames(tx_m) <- clean_ids
  
  mofa_obj <- MOFA2::create_mofa(list(microbiome = mb_m, transcriptome = tx_m))
  mofa_obj <- MOFA2::set_covariates(mofa_obj,
                                    covariates = data.frame(sample = clean_ids, covariate = "time", value = times))
  mo  <- MOFA2::get_default_model_options(mofa_obj);    mo$num_factors <- 10
  to  <- MOFA2::get_default_training_options(mofa_obj); to$seed <- 42
  to$verbose <- FALSE; to$maxiter <- 1000
  mefo <- MOFA2::get_default_mefisto_options(mofa_obj)
  mofa_obj <- MOFA2::prepare_mofa(mofa_obj, model_options = mo,
                                  training_options = to, mefisto_options = mefo)
  
  reticulate::py_run_string("
import h5py, numpy as np
def patched(self, name, data=None, **kw):
    if data is not None and hasattr(data,'dtype') and data.dtype.kind=='U':
        data = data.astype('S')
    return _h5py_original_create_dataset(self, name, data=data, **kw)
h5py.Group.create_dataset = patched
")
  
  fit <- tryCatch(MOFA2::run_mofa(mofa_obj, outfile = tempfile(fileext = ".hdf5"),
                                  use_basilisk = FALSE, save_data = FALSE),
                  error = function(e) { message(" MEFISTO failed: ", conditionMessage(e)); NULL })
  if (is.null(fit)) return(NULL)
  
  L_mb <- MOFA2::get_weights(fit, views = "microbiome",    as.data.frame = TRUE)
  L_tx <- MOFA2::get_weights(fit, views = "transcriptome", as.data.frame = TRUE)
  L_mb$feature <- taxa_map[as.character(L_mb$feature)]
  L_tx$feature <- gene_map[as.character(L_tx$feature)]
  
  r2 <- MOFA2::get_variance_explained(fit)$r2_per_factor[[1]]
  r2_mb <- r2[, "microbiome"]; r2_tx <- r2[, "transcriptome"]
  
  largest_remainder <- function(r2v, b) {
    w <- sqrt(pmax(r2v, 0)); if (sum(w) == 0) return(rep(0L, length(r2v)))
    e <- w / sum(w) * b; f <- floor(e); r <- e - f
    f[order(r, decreasing = TRUE)[seq_len(b - sum(f))]] <-
      f[order(r, decreasing = TRUE)[seq_len(b - sum(f))]] + 1L
    as.integer(f)
  }
  s_mb <- largest_remainder(r2_mb, budget_taxa)
  s_tx <- largest_remainder(r2_tx, budget_genes)
  
  pick <- function(L, slots, r2v, b) {
    facs <- sort(unique(L$factor)); sel <- character(0)
    for (k in seq_along(facs)) {
      if (slots[k] <= 0) next
      sel <- unique(c(sel,
                      L %>% dplyr::filter(factor == facs[k]) %>%
                        dplyr::slice_max(abs(value), n = slots[k], with_ties = FALSE) %>%
                        dplyr::pull(feature) %>% as.character()))
    }
    if (length(sel) < b) {
      bf <- facs[which.max(r2v)]
      pool <- L %>% dplyr::filter(factor == bf, !feature %in% sel) %>%
        dplyr::arrange(desc(abs(value))) %>% dplyr::pull(feature) %>% as.character()
      sel <- unique(c(sel, head(pool, b - length(sel))))
    }
    head(sel, b)
  }
  
  list(taxa  = pick(L_mb, s_mb, r2_mb, budget_taxa),
       genes = pick(L_tx, s_tx, r2_tx, budget_genes))
}

bsv_topup <- function(mef_taxa, mef_genes, mb_vars, tx_vars,
                      budget_taxa, budget_genes) {
  st <- unique(mef_taxa)
  ft <- names(sort(mb_vars[setdiff(names(mb_vars[!is.na(mb_vars)]), st)],
                   decreasing = TRUE))[seq_len(max(0, budget_taxa - length(st)))]
  sg <- unique(mef_genes)
  fg <- if (length(tx_vars))
    names(sort(tx_vars[setdiff(names(tx_vars[!is.na(tx_vars)]), sg)],
               decreasing = TRUE))[seq_len(max(0, budget_genes - length(sg)))]
  else character(0)
  list(taxa  = head(unique(c(st, ft)), budget_taxa),
       genes = head(unique(c(sg, fg)), budget_genes))
}

# =====================================================================
# 7. LANDMARK LOOP , survival outcome
# =====================================================================
LMs <- c(0.5, 1, 1.5, 2,2.5)
SLOPE_WINDOW <- 0.5
cat("\nLandmarks (years):", round(LMs, 2),
    "| Slope window:", round(SLOPE_WINDOW, 2), "yrs\n")
cat("Budgets — taxa:", TAXA_BUDGET, "(MEFISTO:", MEFISTO_TAXA, "+ BSV:",
    TAXA_BUDGET - MEFISTO_TAXA, ") | genes:", GENE_BUDGET,
    "(MEFISTO:", MEFISTO_GENES, "+ BSV:", GENE_BUDGET - MEFISTO_GENES, ")\n")

lm_locf_sets          <- vector("list", length(LMs))
lm_slope_sets         <- vector("list", length(LMs))
lm_feature_selections <- vector("list", length(LMs))
lm_names <- paste0("LM_", round(LMs, 2))
names(lm_locf_sets) <- names(lm_slope_sets) <- names(lm_feature_selections) <- lm_names
lm_errors <- character(0)

cat("\n=== LANDMARK LOOP ===\n")
for (i in seq_along(LMs)) {
  tt <- LMs[i]; lm_name <- lm_names[i]
  cat("\n", lm_name, " (t =", round(tt, 2), "yrs)\n")
  
  mb_vars_lm <- calc_between_subj_var_mat(microbiome_matrix_clr, tt)
  tx_vars_lm <- if (USE_GE) calc_between_subj_var_mat(transcriptome_matrix, tt)
  else        setNames(numeric(0), character(0))
  
  mb_budget <- min(TAXA_BUDGET, nrow(microbiome_matrix_clr))
  ge_budget <- if (USE_GE) min(GENE_BUDGET, nrow(transcriptome_matrix)) else 0
  
  mef_taxa  <- character(0); mef_genes <- character(0)
  if (USE_GE && nrow(transcriptome_matrix) > 0) {
    ct_mb <- get_time(colnames(microbiome_matrix_clr))
    ct_tx <- get_time(colnames(transcriptome_matrix))
    paired <- intersect(colnames(microbiome_matrix_clr)[ct_mb <= tt],
                        colnames(transcriptome_matrix)[ct_tx <= tt])
    
    if (length(paired) >= 3) {
      cat("  MEFISTO on", length(paired), "paired samples...\n")
      mr <- run_mefisto_select(microbiome_matrix_clr, transcriptome_matrix,
                               paired, lm_name,
                               budget_taxa  = min(MEFISTO_TAXA,  mb_budget),
                               budget_genes = min(MEFISTO_GENES, ge_budget))
      if (!is.null(mr)) { mef_taxa <- mr$taxa; mef_genes <- mr$genes }
    } else {
      msg <- paste0("[WARN] ", lm_name, ": only ", length(paired),
                    " paired samples — BSV only.")
      message(msg); lm_errors <- c(lm_errors, msg)
    }
  }
  
  feats <- bsv_topup(mef_taxa, mef_genes, mb_vars_lm, tx_vars_lm,
                     budget_taxa  = mb_budget,
                     budget_genes = ge_budget)
  cat(sprintf("  Features | taxa: %d (MEFISTO: %d) | genes: %d (MEFISTO: %d)\n",
              length(feats$taxa), length(mef_taxa),
              length(feats$genes), length(mef_genes)))
  lm_feature_selections[[lm_name]] <- c(feats, list(clin = numericcov))
  
  mb_lm_bin <- microbiome_matrix_bin[feats$taxa, , drop = FALSE]
  mb_lm_clr <- microbiome_matrix_clr[feats$taxa, , drop = FALSE]
  rownames(mb_lm_bin) <- make.names(rownames(mb_lm_bin), unique = TRUE)
  rownames(mb_lm_clr) <- paste0(make.names(rownames(mb_lm_clr), unique = TRUE), "_clr")
  
  tx_lm_m <- if (USE_GE && length(feats$genes) > 0)
    transcriptome_matrix[intersect(feats$genes, rownames(transcriptome_matrix)),
                         , drop = FALSE]
  else matrix(0, 0, 0)
  if (nrow(tx_lm_m) > 0) rownames(tx_lm_m) <- make.names(rownames(tx_lm_m), unique = TRUE)
  
  merged_lm <- merged_all %>%
    dplyr::select(subject_id, age_at_collection_years,
                  all_of(static_vars),
                  all_of(c(numericcov, categoricalcov))) %>%
    dplyr::distinct() %>%
    dplyr::full_join(get_long(mb_lm_bin),
                     by = c("subject_id", "age_at_collection_years")) %>%
    dplyr::full_join(get_long(mb_lm_clr),
                     by = c("subject_id", "age_at_collection_years"))
  if (nrow(tx_lm_m) > 0) {
    merged_lm <- merged_lm %>%
      dplyr::full_join(get_long(tx_lm_m),
                       by = c("subject_id", "age_at_collection_years"))
  }
  
  merged_lm <- merged_lm %>%
    dplyr::group_by(subject_id) %>%
    tidyr::fill(all_of(static_vars), .direction = "downup") %>%
    dplyr::ungroup()
  
  micro_bin_vars_lm  <- rownames(mb_lm_bin)
  micro_clr_vars_lm  <- rownames(mb_lm_clr)
  gene_vars_lm       <- if (nrow(tx_lm_m) > 0) rownames(tx_lm_m) else character(0)
  omics_locf_vars_lm <- intersect(names(merged_lm), c(gene_vars_lm, micro_bin_vars_lm))
  all_numeric_lm     <- names(merged_lm)[vapply(merged_lm, is.numeric, logical(1))]
  exclude_cols       <- c("age_at_collection_years", "delta_time_years",
                          "delta_any", "visit_idx")
  cat_lm             <- intersect(categoricalcov, names(merged_lm))
  slope_targets_lm   <- setdiff(all_numeric_lm, c(exclude_cols, micro_bin_vars_lm))
  clin_num_vars_lm   <- setdiff(setdiff(all_numeric_lm, exclude_cols),
                                c(omics_locf_vars_lm, micro_clr_vars_lm))
  
  history <- merged_lm %>%
    dplyr::filter(delta_time_years > tt, age_at_collection_years <= tt) %>%
    dplyr::arrange(subject_id, age_at_collection_years)
  
  # ---- LOCF snapshot ----
  clin_snap <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::filter(age_at_collection_years >= (tt - SLOPE_WINDOW)) %>%
    tidyr::fill(all_of(clin_num_vars_lm), .direction = "down") %>%
    tidyr::fill(all_of(cat_lm),           .direction = "down") %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::select(subject_id,
                  all_of(setdiff(clin_num_vars_lm, static_vars)),
                  all_of(setdiff(cat_lm,           static_vars)))
  
  omics_snap <- if (length(omics_locf_vars_lm) > 0) {
    history %>%
      dplyr::group_by(subject_id) %>%
      dplyr::filter(if_any(any_of(omics_locf_vars_lm), ~ !is.na(.))) %>%
      tidyr::fill(all_of(omics_locf_vars_lm), .direction = "down") %>%
      dplyr::slice_tail(n = 1) %>%
      dplyr::mutate(years_since_omics = tt - age_at_collection_years) %>%
      dplyr::select(subject_id, years_since_omics, all_of(omics_locf_vars_lm))
  } else {
    history %>% dplyr::distinct(subject_id)
  }
  
  base_subs <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::select(subject_id, all_of(static_vars))
  
  locf_df <- base_subs %>%
    dplyr::left_join(clin_snap,  by = "subject_id") %>%
    dplyr::left_join(omics_snap, by = "subject_id") %>%
    dplyr::mutate(landmark_time      = tt,
                  time_from_landmark = delta_time_years - tt)
  
  lm_locf_sets[[lm_name]] <- locf_df
  cat("  LOCF subjects:", nrow(locf_df), "\n")
  
  # ---- Slopes ----
  slopes_df <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::summarise(across(all_of(slope_targets_lm), function(vals) {
      times <- age_at_collection_years; idx <- times >= (tt - SLOPE_WINDOW)
      v <- vals[idx]; t <- times[idx]; ok <- !is.na(v) & !is.na(t)
      if (sum(ok) >= 2) tryCatch(coef(lm(v[ok] ~ t[ok]))[2],
                                 error = function(e) 0) else NA
    }), .groups = "drop") %>%
    dplyr::rename_with(~ paste0(., "_slope"), .cols = all_of(slope_targets_lm))
  
  lm_slope_sets[[lm_name]] <- locf_df %>%
    dplyr::left_join(slopes_df, by = "subject_id")
  cat("  Slope subjects:", nrow(lm_slope_sets[[lm_name]]), "\n")
}

# =====================================================================
# 8. SUMMARY + SAVE
# =====================================================================
cat("\n=== DONE ===\n")
for (lm_name in names(lm_feature_selections)) {
  f <- lm_feature_selections[[lm_name]]
  cat(lm_name, "- taxa:", length(f$taxa),
      "| genes:", length(f$genes),
      "| clin:", length(f$clin), "\n")
}
if (length(lm_errors) > 0) {
  cat("\nWARNINGS:\n"); cat(paste(lm_errors, collapse = "\n"), "\n")
}

saveRDS(lm_feature_selections, "teddy_lm_feature_selections.rds")
saveRDS(lm_locf_sets,          "teddy_lm_locf_sets.rds")
saveRDS(lm_slope_sets,         "teddy_lm_slope_sets.rds")