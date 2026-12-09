# ---- Packages ----
library(dplyr)
library(tidyr)
library(phyloseq)
library(edgeR)
library(rpart)
library(rpart.plot)
library(tibble)
library(vegan)
library(MOFA2)

# ---- Load data ----
longclin  <- read.csv("day_by_day_output.csv")
baseclin  <- read.csv("baseline_output.csv")
meta      <- read.csv("COVIDonly_allairways_counts_taxa_03292023.txt", sep = "\t")
seqblood  <- read.csv("wave1to3_metadatamapping_covidpos_sequenced_bloodupperlowerbkgairway.csv")
Hosttrans <- read.delim2("COVIDonly_RNAHost_NYUonly_01262023.txt")
contam_df <- read.csv("combined_contaminant_table.csv")

# ---- Variable lists ----
numericcov <- c(
  "age","ddimer_max","hemoglobin_min","hemoglobin_max","pt_min","aptt_min",
  "fibrinogen_min","ph_min","lactate_max","num_pressor_infusions","hr_min",
  "hr_max","map_min","map_max","lymphocytes_absolute_max","wbc_max",
  "num_antibiotics","temp_min","temp_max","crp_max","ferritin_max",
  "ldh_max","bilirubin_total_max","alt_max","platelet_count_max",
  "pred_equivalent_dose","alkaline_phosphatase_max","ast_max",
  "creatinine_max","potassium_max","pco2_max","ptof_min","fio2_max",
  "peep_max","num_sedative_infusions","peak_airway_pressure_max",
  "spo2_min","rr_max","plateau_max","min_vent_avg","vent_ratio_max",
  "vent_ratio_mean","ecmo_sweep_min","ecmo_rpm_min","ecmo_flow_min","ecmo_fio2_min"
)

categoricalcov <- c(
  "sex","ethnicity","rbc_transfusion","anticoagulation","on_antiplatelet",
  "cva_hemorrhagic","clot_byimage","cva_ischemic","on_inotrope",
  "cardiac_dysfunction","blood_culture_pos","sputum_culture_pos",
  "urine_culture_pos","on_antifungal","on_antiviral","post_tocilizumab",
  "dialysis","on_diuretic","proned","ecmo","on_ventilator",
  "on_inhaled_vasodilators","on_paralytic"
)

keep_clin_vars_sofa_apache <- c(
  "ptof_min","on_ventilator","platelet_count_max","bilirubin_total_max","map_min",
  "on_inotrope","creatinine_max","dialysis","num_pressor_infusions",
  "temp_min","temp_max","hr_min","hr_max","ph_min","potassium_max","map_max","wbc_max"
)

# ---- Baseline ----
baseclin2 <- baseclin[, c("subject_id","admit_to_intubation","outcome_hospital_los",
                          "outcome_dead_or_alive","age","sex","ethnicity","which_wave","apache_intub")]
baseclin2 <- baseclin2[baseclin2$subject_id %in% unique(longclin$subject_id), ]
baseclin2 <- transform(
  baseclin2,
  intub_to_event     = pmax(outcome_hospital_los - admit_to_intubation, 0),
  outcome_60daydeath = ifelse(outcome_dead_or_alive == "Dead", 1, 0),
  sex                = factor(sex),
  ethnicity          = factor(ethnicity)
)
baseclin2$admit_to_intubation <- NULL
baseclin2$outcome_hospital_los <- NULL

dat            <- merge(longclin, baseclin2, by = "subject_id")
dat$input_type <- as.factor(dat$input_type)

# ---- Microbiome ----
seqblood <- seqblood[, c("is_sample_id","subject_id","sample_type","collection_date","intub_to_sample_days")]
seqblood <- seqblood[seqblood$intub_to_sample_days != "NULL", ]
seqblood$intub_to_sample_days <- as.integer(seqblood$intub_to_sample_days)
seqblood <- subset(seqblood, sample_type %in% c("TA","BAL"))
seqblood <- seqblood[seqblood$is_sample_id %in% colnames(meta), ]
meta     <- meta[, colnames(meta) %in% seqblood$is_sample_id]

original_n_events <- length(unique(seqblood$is_sample_id))
cat("\nOriginal sampling events:", original_n_events, "\n")

contam_taxa    <- contam_df$Row.names[contam_df$contaminant == TRUE]
taxa_to_remove <- intersect(rownames(meta), contam_taxa)
if (length(taxa_to_remove) > 0) meta <- meta[!(rownames(meta) %in% taxa_to_remove), ]

metatab           <- merge(seqblood, baseclin2, by = "subject_id")
rownames(metatab) <- metatab$is_sample_id
phylodat          <- phyloseq(otu_table(meta, taxa_are_rows = TRUE), sample_data(metatab))
phylodat@sam_data$outcome_60daydeath <- as.factor(phylodat@sam_data$outcome_60daydeath)

# ---- Host transcriptome ----
Hosttrans <- Hosttrans[!grepl("^\\d", Hosttrans$X), ]
rownames(Hosttrans) <- Hosttrans$X
Hosttrans <- Hosttrans[, setdiff(1:ncol(Hosttrans), grep("BKG", colnames(Hosttrans)))]
Hosttranscount <- Hosttrans[, seqblood$is_sample_id]
n_genes_prefilter_raw <- nrow(Hosttranscount)
Hosttranscount <- Hosttranscount[, colSums(Hosttranscount) >= 4000]
Hosttrans      <- cbind(Hosttrans[, 1, drop = FALSE], Hosttranscount)
Hosttrans      <- Hosttrans[apply(Hosttrans[, -1, drop = FALSE], 1,
                                  function(x) sum(x >= 400) >= 45), ]
Hosttrans$X <- NULL
Hosttrans$`Hosttrans[, 1]` <- NULL

# ---- Format clinical data ----
data <- dat
data$X <- NULL; data$index <- NULL; data$study_id <- NULL
data$subject_id        <- as.character(data$subject_id)
data$post_intub_daynum <- as.numeric(data$post_intub_daynum)
seqblood$subject_id           <- as.character(seqblood$subject_id)
seqblood$intub_to_sample_days <- as.numeric(seqblood$intub_to_sample_days)

data <- data[data$post_intub_daynum <= 60, ]
data$outcome_60daydeath <- ifelse(data$intub_to_event <= 60 & data$outcome_60daydeath == 1, 1, 0)
data$intub_to_event     <- pmin(data$intub_to_event, 60)

# ---- Sample IDs ----
microbiome_sample_data           <- data.frame(sample_data(phylodat))
microbiome_sample_data$time      <- as.integer(microbiome_sample_data$intub_to_sample_days)
microbiome_sample_data$sample_id <- paste0(microbiome_sample_data$subject_id, "_",
                                           microbiome_sample_data$time)
sample_names(phylodat) <- microbiome_sample_data$sample_id

Hosttrans_t              <- data.frame(t(Hosttrans))
Hosttrans_t$is_sample_id <- rownames(Hosttrans_t)
Hosttrans_t <- merge(Hosttrans_t,
                     seqblood[, c("is_sample_id","subject_id","intub_to_sample_days")],
                     by = "is_sample_id", all.x = TRUE)
rownames(Hosttrans_t)             <- paste0(Hosttrans_t$subject_id, "_",
                                            Hosttrans_t$intub_to_sample_days)
Hosttrans_t$intub_to_sample_days <- NULL
Hosttrans_t$subject_id           <- NULL
Hosttrans_t$is_sample_id         <- NULL

common_samples       <- intersect(rownames(Hosttrans_t), sample_names(phylodat))
phylodat_filtered    <- prune_samples(common_samples, phylodat)
Hosttrans_t_filtered <- Hosttrans_t[common_samples, , drop = FALSE]

cat("\n=== SAMPLE RETENTION ===\n")
cat("Original:", original_n_events,
    "| Microbiome:", nsamples(phylodat),
    "| Transcriptome:", ncol(Hosttranscount),
    "| Paired:", length(common_samples), "\n\n")

# ================================================================
# BUILD RAW MATRICES
# ================================================================
microbiome_matrix_raw <- matrix(otu_table(phylodat_filtered),
                                nrow = ntaxa(phylodat_filtered),
                                ncol = nsamples(phylodat_filtered))
rownames(microbiome_matrix_raw) <- taxa_names(phylodat_filtered)
colnames(microbiome_matrix_raw) <- sample_names(phylodat_filtered)
if (!taxa_are_rows(phylodat_filtered)) microbiome_matrix_raw <- t(microbiome_matrix_raw)

transcriptome_matrix <- as.matrix(t(Hosttrans_t_filtered))
microbiome_matrix_raw <- microbiome_matrix_raw[,
                                               match(colnames(transcriptome_matrix),
                                                     colnames(microbiome_matrix_raw)), drop = FALSE]

cat("=== STEP 1: Sample-level Filtering ===\n")
keep_taxa <- rowSums(microbiome_matrix_raw >= 100) >= 1
microbiome_matrix_raw <- microbiome_matrix_raw[keep_taxa, , drop = FALSE]
cat(sprintf("Taxa after filter (>=100 reads in >=1 sample): %d\n",
            nrow(microbiome_matrix_raw)))

# ---- Per-timepoint normalization ----
cat("\n=== STEP 2: Per-timepoint Normalization ===\n")

microbiome_matrix_bin <- microbiome_matrix_raw
microbiome_matrix_clr <- microbiome_matrix_raw

mb_time <- sub(".*_", "", colnames(microbiome_matrix_raw))
tx_time <- sub(".*_", "", colnames(transcriptome_matrix))
all_t   <- sort(unique(as.numeric(mb_time)))

for (tt in all_t) {
  mb_idx <- which(mb_time == as.character(tt))
  if (length(mb_idx) > 0) {
    mb_sub <- microbiome_matrix_raw[, mb_idx, drop = FALSE]
    microbiome_matrix_bin[, mb_idx] <- ifelse(mb_sub > 0, 1, 0)
    microbiome_matrix_clr[, mb_idx] <- apply(mb_sub, 2,
                                             function(x) { log(x + 1) - mean(log(x + 1)) })
  }
  tx_idx <- which(tx_time == as.character(tt))
  if (length(tx_idx) > 0) {
    tx_sub <- transcriptome_matrix[, tx_idx, drop = FALSE]
    y      <- edgeR::calcNormFactors(edgeR::DGEList(counts = tx_sub))
    transcriptome_matrix[, tx_idx] <- edgeR::cpm(y, normalized.lib.sizes = TRUE, log = TRUE)
  }
}

# ================================================================
# DOMAIN FEATURE LISTS (Supp Table 8)
# ================================================================
supp8 <- read.csv("supp_table8_features.csv", stringsAsFactors = FALSE)

# MG + MT -> taxa (substring match against rownames; fixed = TRUE handles brackets/special chars)
supp8_taxa_patterns <- supp8$Feature[supp8$Type %in% c("MG", "MT")]
rn_mb <- rownames(microbiome_matrix_bin)
domain_taxa_all <- unique(unlist(lapply(supp8_taxa_patterns, function(p)
  rn_mb[grepl(tolower(p), tolower(rn_mb), fixed = TRUE)])))

# HT -> genes (exact match against rownames)
supp8_genes      <- supp8$Feature[supp8$Type == "HT"]
domain_genes_all <- intersect(supp8_genes, rownames(transcriptome_matrix))

cat(sprintf("Supp 8 features loaded | taxa patterns: %d (matched: %d) | genes: %d (matched: %d)\n",
            length(supp8_taxa_patterns), length(domain_taxa_all),
            length(supp8_genes),         length(domain_genes_all)))

# ================================================================
# CLINICAL DATA
# ================================================================
all_clin_to_keep <- unique(c(numericcov, categoricalcov))

subjects_pool <- data %>%
  dplyr::filter(input_type %in% keep_clin_vars_sofa_apache) %>%
  dplyr::pull(subject_id) %>% unique()

data_reduced <- data %>%
  dplyr::filter(subject_id %in% subjects_pool,
                input_type %in% all_clin_to_keep) %>%
  dplyr::select(subject_id, post_intub_daynum, input_type, value,
                outcome_60daydeath, intub_to_event, age, sex, ethnicity)

cat("Clinical input_types available:", length(unique(data_reduced$input_type)), "\n")

# ================================================================
# HELPERS
# ================================================================
calc_between_subj_var_mat <- function(mat, max_day) {
  col_times <- as.numeric(sub(".*_", "", colnames(mat)))
  mat_lm    <- mat[, col_times <= max_day, drop = FALSE]
  if (ncol(mat_lm) == 0) return(setNames(rep(NA_real_, nrow(mat)), rownames(mat)))
  subj_ids  <- sub("_.*", "", colnames(mat_lm))
  apply(mat_lm, 1, function(x) {
    sm <- tapply(x, subj_ids, function(v) if (sum(!is.na(v)) >= 1) mean(v, na.rm = TRUE) else NA)
    var(sm, na.rm = TRUE)
  })
}

get_long <- function(mat) {
  as.data.frame(t(mat)) |>
    tibble::rownames_to_column("col_id") |>
    tidyr::separate(col_id, into = c("subject_id","post_intub_daynum"),
                    sep = "_", remove = TRUE) |>
    dplyr::mutate(subject_id        = as.character(subject_id),
                  post_intub_daynum = as.numeric(post_intub_daynum))
}

# ================================================================
# MEFISTO FEATURE SELECTION
# ================================================================

reticulate::py_require("h5py")
reticulate::py_require("mofapy2")

reticulate::py_run_string("
import h5py
import numpy as np
_h5py_original_create_dataset = h5py.Group.create_dataset
")

run_mefisto_select <- function(mb_clr_lm, tx_lm, sample_ids,
                               domain_taxa, domain_genes, lm_name) {
  times     <- as.numeric(regmatches(sample_ids, regexpr("[^_]+$", sample_ids)))
  clean_ids <- paste0("s", seq_along(sample_ids))
  
  mb_mat <- mb_clr_lm[, sample_ids, drop = FALSE]
  tx_mat <- tx_lm[, sample_ids, drop = FALSE]
  
  taxa_map <- setNames(rownames(mb_mat), paste0("taxa_", seq_len(nrow(mb_mat))))
  gene_map <- setNames(rownames(tx_mat), paste0("gene_", seq_len(nrow(tx_mat))))
  
  rownames(mb_mat) <- paste0("taxa_", seq_len(nrow(mb_mat)))
  rownames(tx_mat) <- paste0("gene_", seq_len(nrow(tx_mat)))
  colnames(mb_mat) <- clean_ids
  colnames(tx_mat) <- clean_ids
  
  mofa_data <- list(microbiome = mb_mat, transcriptome = tx_mat)
  mofa_obj  <- MOFA2::create_mofa(mofa_data)
  
  time_df  <- data.frame(sample = clean_ids, covariate = "time", value = times)
  mofa_obj <- MOFA2::set_covariates(mofa_obj, covariates = time_df)
  
  model_opts             <- MOFA2::get_default_model_options(mofa_obj)
  model_opts$num_factors <- 10
  train_opts             <- MOFA2::get_default_training_options(mofa_obj)
  train_opts$seed        <- 42
  train_opts$verbose     <- FALSE
  train_opts$maxiter     <- 1000
  mefisto_opts           <- MOFA2::get_default_mefisto_options(mofa_obj)
  
  mofa_obj <- MOFA2::prepare_mofa(mofa_obj,
                                  model_options    = model_opts,
                                  training_options = train_opts,
                                  mefisto_options  = mefisto_opts)
  
  reticulate::py_run_string("
import h5py
import numpy as np

def patched_create_dataset(self, name, data=None, **kwargs):
    if data is not None and hasattr(data, 'dtype') and data.dtype.kind == 'U':
        data = data.astype('S')
    return _h5py_original_create_dataset(self, name, data=data, **kwargs)

h5py.Group.create_dataset = patched_create_dataset
")
  
  outfile <- tempfile(fileext = ".hdf5")
  
  mofa_fit <- tryCatch(
    MOFA2::run_mofa(mofa_obj,
                    outfile      = outfile,
                    use_basilisk = FALSE,
                    save_data    = FALSE),
    error = function(e) {
      message("  [ERROR] MEFISTO failed at ", lm_name, ": ", conditionMessage(e))
      NULL
    }
  )
  
  if (is.null(mofa_fit)) return(NULL)
  
  loadings_mb <- MOFA2::get_weights(mofa_fit, views = "microbiome",    as.data.frame = TRUE)
  loadings_tx <- MOFA2::get_weights(mofa_fit, views = "transcriptome", as.data.frame = TRUE)
  
  loadings_mb$feature <- taxa_map[as.character(loadings_mb$feature)]
  loadings_tx$feature <- gene_map[as.character(loadings_tx$feature)]
  
  r2_list <- MOFA2::get_variance_explained(mofa_fit)
  r2_mb   <- r2_list$r2_per_factor[[1]][, "microbiome"]
  r2_tx   <- r2_list$r2_per_factor[[1]][, "transcriptome"]
  
  cat("    --- Factor R² ---\n")
  for (k in seq_along(r2_mb)) {
    cat(sprintf("      Factor %2d | microbiome R²: %5.2f%% | transcriptome R²: %5.2f%%\n",
                k, r2_mb[k], r2_tx[k]))
  }
  
  largest_remainder_slots <- function(r2_vec, budget = 500) {
    weights    <- sqrt(pmax(r2_vec, 0))
    total_w    <- sum(weights)
    if (total_w == 0) return(rep(0L, length(r2_vec)))
    exact      <- weights / total_w * budget
    floors     <- floor(exact)
    remainders <- exact - floors
    deficit    <- budget - sum(floors)
    top_up     <- order(remainders, decreasing = TRUE)[seq_len(deficit)]
    floors[top_up] <- floors[top_up] + 1L
    as.integer(floors)
  }
  
  slots_mb <- largest_remainder_slots(r2_mb)
  slots_tx <- largest_remainder_slots(r2_tx)
  
  cat("    --- Slots allocated per factor ---\n")
  for (k in seq_along(slots_mb)) {
    cat(sprintf("      Factor %2d | microbiome: %d | transcriptome: %d\n",
                k, slots_mb[k], slots_tx[k]))
  }
  cat(sprintf("      Total slots | microbiome: %d | transcriptome: %d\n",
              sum(slots_mb), sum(slots_tx)))
  
  select_top_features <- function(loadings_df, slots, r2_vec, budget = 500) {
    factors  <- sort(unique(loadings_df$factor))
    selected <- character(0)
    for (k in seq_along(factors)) {
      n_k <- slots[k]
      if (n_k <= 0) next
      top_k <- loadings_df %>%
        dplyr::filter(factor == factors[k]) %>%
        dplyr::slice_max(abs(value), n = n_k, with_ties = FALSE) %>%
        dplyr::pull(feature) %>%
        as.character()
      selected <- unique(c(selected, top_k))
    }
    if (length(selected) < budget) {
      best_factor <- factors[which.max(r2_vec)]
      remaining_pool <- loadings_df %>%
        dplyr::filter(factor == best_factor, !feature %in% selected) %>%
        dplyr::arrange(desc(abs(value))) %>%
        dplyr::pull(feature) %>%
        as.character()
      n_needed <- budget - length(selected)
      selected <- unique(c(selected, head(remaining_pool, n_needed)))
    }
    head(selected, budget)
  }
  
  top_taxa  <- select_top_features(loadings_mb, slots_mb, r2_mb)
  top_genes <- select_top_features(loadings_tx, slots_tx, r2_tx)
  
  cat(sprintf("    MEFISTO features | taxa: %d | genes: %d\n",
              length(top_taxa), length(top_genes)))
  
  list(taxa = top_taxa, genes = top_genes)
}

# ================================================================
# BSV FEATURE SELECTION (top-up to 1000)
# ================================================================
bsv_topup <- function(mef_taxa, mef_genes, mb_vars, tx_vars,
                      domain_taxa, domain_genes, budget = 1000) {
  
  # --- Taxa ---
  domain_mb  <- intersect(domain_taxa, names(mb_vars[!is.na(mb_vars)]))
  seed_taxa  <- unique(c(domain_mb, mef_taxa))
  n_fill_mb  <- max(0, budget - length(seed_taxa))
  fill_taxa  <- names(sort(mb_vars[setdiff(names(mb_vars[!is.na(mb_vars)]), seed_taxa)],
                           decreasing = TRUE))[seq_len(n_fill_mb)]
  final_taxa <- head(unique(c(seed_taxa, fill_taxa)), budget)
  
  # --- Genes ---
  domain_tx  <- intersect(domain_genes, names(tx_vars[!is.na(tx_vars)]))
  seed_genes <- unique(c(domain_tx, mef_genes))
  n_fill_tx  <- max(0, budget - length(seed_genes))
  fill_genes <- names(sort(tx_vars[setdiff(names(tx_vars[!is.na(tx_vars)]), seed_genes)],
                           decreasing = TRUE))[seq_len(n_fill_tx)]
  final_genes <- head(unique(c(seed_genes, fill_genes)), budget)
  
  list(taxa = final_taxa, genes = final_genes)
}

# ================================================================
# LANDMARK LOOP
# ================================================================
LMs          <- c(7, 14, 21, 28, 35, 42)
SLOPE_WINDOW <- 7
static_vars  <- c("outcome_60daydeath","intub_to_event","age","sex","ethnicity")

lm_locf_sets          <- vector("list", length(LMs)); names(lm_locf_sets)          <- paste0("LM_", LMs)
lm_slope_sets         <- vector("list", length(LMs)); names(lm_slope_sets)         <- paste0("LM_", LMs)
lm_feature_selections <- vector("list", length(LMs)); names(lm_feature_selections) <- paste0("LM_", LMs)
lm_errors             <- character(0)

cat("\n=== LANDMARK LOOP ===\n")

for (i in seq_along(LMs)) {
  tt      <- LMs[i]
  lm_name <- paste0("LM_", tt)
  cat("\n  Processing", lm_name, "...\n")
  
  # ---- (a) Clinical variables ----
  clin_vars_lm <- unique(c(
    intersect(setdiff(numericcov, "age"), levels(data$input_type)),
    intersect(categoricalcov,             levels(data$input_type))
  ))
  cat("    Clinical vars:", length(clin_vars_lm), "\n")
  
  # ---- (b) BSV scores (always computed, needed for top-up) ----
  mb_vars_lm <- calc_between_subj_var_mat(microbiome_matrix_clr, tt)
  tx_vars_lm <- calc_between_subj_var_mat(transcriptome_matrix,  tt)
  
  # ---- (c) MEFISTO on paired samples within landmark window ----
  col_times_mb <- as.numeric(regmatches(colnames(microbiome_matrix_clr),
                                        regexpr("[^_]+$", colnames(microbiome_matrix_clr))))
  col_times_tx <- as.numeric(regmatches(colnames(transcriptome_matrix),
                                        regexpr("[^_]+$", colnames(transcriptome_matrix))))
  lm_samples <- intersect(
    colnames(microbiome_matrix_clr)[col_times_mb <= tt],
    colnames(transcriptome_matrix)[col_times_tx  <= tt]
  )
  
  mef_taxa  <- character(0)
  mef_genes <- character(0)
  
  if (length(lm_samples) >= 3) {
    cat("    Running MEFISTO on", length(lm_samples), "paired samples...\n")
    mef_result <- run_mefisto_select(
      mb_clr_lm    = microbiome_matrix_clr,
      tx_lm        = transcriptome_matrix,
      sample_ids   = lm_samples,
      domain_taxa  = domain_taxa_all,
      domain_genes = domain_genes_all,
      lm_name      = lm_name
    )
    if (!is.null(mef_result)) {
      mef_taxa  <- mef_result$taxa
      mef_genes <- mef_result$genes
    } else {
      msg <- paste0("[WARN] ", lm_name, ": MEFISTO failed — BSV only.")
      message(msg); lm_errors <- c(lm_errors, msg)
    }
  } else {
    msg <- paste0("[WARN] ", lm_name, ": too few paired samples (n=",
                  length(lm_samples), ") — BSV only.")
    message(msg); lm_errors <- c(lm_errors, msg)
  }
  
  # ---- (d) BSV top-up to 1000 ----
  feats <- bsv_topup(mef_taxa, mef_genes, mb_vars_lm, tx_vars_lm,
                     domain_taxa_all, domain_genes_all, budget = 1000)
  
  cat(sprintf("    Final features | taxa: %d (MEFISTO: %d) | genes: %d (MEFISTO: %d)\n",
              length(feats$taxa), length(mef_taxa),
              length(feats$genes), length(mef_genes)))
  
  lm_feature_selections[[lm_name]] <- c(feats, list(clin = clin_vars_lm))
  
  # ---- Subset omics matrices ----
  mb_lm_bin <- microbiome_matrix_bin[feats$taxa, , drop = FALSE]
  mb_lm_clr <- microbiome_matrix_clr[feats$taxa, , drop = FALSE]
  tx_lm     <- transcriptome_matrix[feats$genes,  , drop = FALSE]
  
  rownames(mb_lm_bin) <- make.names(rownames(mb_lm_bin), unique = TRUE)
  rownames(mb_lm_clr) <- paste0(make.names(rownames(mb_lm_clr), unique = TRUE), "_clr")
  rownames(tx_lm)     <- make.names(rownames(tx_lm), unique = TRUE)
  
  # ---- Merge: clinical + omics ----
  merged_lm <- data_reduced %>%
    dplyr::filter(input_type %in% clin_vars_lm) %>%
    dplyr::mutate(value = suppressWarnings(as.numeric(value))) %>%
    dplyr::group_by(subject_id, post_intub_daynum, outcome_60daydeath,
                    intub_to_event, age, sex, ethnicity, input_type) %>%
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = input_type, values_from = value) %>%
    dplyr::full_join(get_long(tx_lm),     by = c("subject_id","post_intub_daynum")) %>%
    dplyr::full_join(get_long(mb_lm_bin), by = c("subject_id","post_intub_daynum")) %>%
    dplyr::full_join(get_long(mb_lm_clr), by = c("subject_id","post_intub_daynum"))
  
  merged_lm <- merged_lm %>%
    dplyr::group_by(subject_id) %>%
    tidyr::fill(all_of(static_vars), .direction = "downup") %>%
    dplyr::ungroup()
  
  suppressWarnings({
    merged_lm <- merged_lm %>%
      mutate(across(intersect(names(.), numericcov),     as.numeric),
             across(intersect(names(.), categoricalcov), as.factor))
  })
  
  # ---- Variable pools ----
  micro_bin_vars_lm  <- rownames(mb_lm_bin)
  micro_clr_vars_lm  <- rownames(mb_lm_clr)
  omics_locf_vars_lm <- intersect(names(merged_lm), c(rownames(tx_lm), micro_bin_vars_lm))
  all_numeric_lm     <- names(merged_lm)[vapply(merged_lm, is.numeric, logical(1))]
  exclude_cols       <- c("post_intub_daynum","outcome_60daydeath","intub_to_event","age")
  categoricalcov_lm  <- intersect(categoricalcov, names(merged_lm))
  
  slope_targets_lm <- setdiff(all_numeric_lm, c(exclude_cols, micro_bin_vars_lm))
  clin_num_vars_lm <- setdiff(
    setdiff(all_numeric_lm, exclude_cols),
    c(omics_locf_vars_lm, micro_clr_vars_lm)
  )
  
  # ---- History window ----
  history <- merged_lm %>%
    dplyr::filter(intub_to_event > tt, post_intub_daynum <= tt) %>%
    dplyr::arrange(subject_id, post_intub_daynum)
  
  # ---- LOCF snapshot ----
  clin_snap <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::filter(post_intub_daynum >= (tt - SLOPE_WINDOW)) %>%
    tidyr::fill(all_of(clin_num_vars_lm),  .direction = "down") %>%
    tidyr::fill(all_of(categoricalcov_lm), .direction = "down") %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::select(subject_id,
                  all_of(setdiff(clin_num_vars_lm,  static_vars)),
                  all_of(setdiff(categoricalcov_lm, static_vars)))
  
  omics_snap <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::filter(if_any(any_of(omics_locf_vars_lm), ~ !is.na(.))) %>%
    tidyr::fill(all_of(omics_locf_vars_lm), .direction = "down") %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::mutate(days_since_omics = tt - post_intub_daynum) %>%
    dplyr::select(subject_id, days_since_omics, all_of(omics_locf_vars_lm))
  
  base_subs <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::select(subject_id, all_of(static_vars))
  
  locf_df <- base_subs %>%
    dplyr::left_join(clin_snap,  by = "subject_id") %>%
    dplyr::left_join(omics_snap, by = "subject_id") %>%
    dplyr::mutate(landmark_time = tt, time_from_landmark = intub_to_event - tt)
  
  lm_locf_sets[[lm_name]] <- locf_df
  cat("    LOCF subjects:", nrow(locf_df), "\n")
  
  # ---- Slopes ----
  slopes_df <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::summarise(across(all_of(slope_targets_lm), function(vals) {
      times  <- post_intub_daynum
      idx    <- times >= (tt - SLOPE_WINDOW)
      vals_r <- vals[idx]; times_r <- times[idx]
      valid  <- !is.na(vals_r) & !is.na(times_r)
      if (sum(valid) >= 2)
        tryCatch(coef(lm(vals_r[valid] ~ times_r[valid]))[2], error = function(e) 0)
      else NA
    }), .groups = "drop") %>%
    dplyr::rename_with(~ paste0(., "_slope"), .cols = all_of(slope_targets_lm))
  
  lm_slope_sets[[lm_name]] <- locf_df %>%
    dplyr::left_join(slopes_df, by = "subject_id")
  
  cat("    Slope subjects:", nrow(lm_slope_sets[[lm_name]]), "\n")
}

# ================================================================
# SOFA + APACHE II SCORES
# ================================================================
calculate_sofa <- function(df) {
  df %>% mutate(
    sofa_resp  = case_when(ptof_min<100 & on_ventilator=="1"~4, ptof_min<200 & on_ventilator=="1"~3,
                           ptof_min<300~2, ptof_min<400~1, TRUE~0),
    sofa_coag  = case_when(platelet_count_max<20~4, platelet_count_max<50~3,
                           platelet_count_max<100~2, platelet_count_max<150~1, TRUE~0),
    sofa_liver = case_when(bilirubin_total_max>=12~4, bilirubin_total_max>=6~3,
                           bilirubin_total_max>=2~2,  bilirubin_total_max>=1.2~1, TRUE~0),
    sofa_cv    = case_when(num_pressor_infusions>1~4,
                           num_pressor_infusions==1|on_inotrope=="1"~3,
                           map_min<70~1, TRUE~0),
    sofa_renal = case_when(dialysis=="1"|creatinine_max>=5~4, creatinine_max>=3.5~3,
                           creatinine_max>=2~2, creatinine_max>=1.2~1, TRUE~0),
    sofa_cns   = 0
  ) %>%
    rowwise() %>%
    mutate(total_sofa = sum(c(sofa_resp,sofa_coag,sofa_liver,sofa_cv,sofa_renal,sofa_cns), na.rm=TRUE)) %>%
    ungroup()
}

calculate_apache2 <- function(df) {
  df %>% mutate(
    ap_temp = case_when(temp_max>=41|temp_min<=29.9~4, temp_max>=39|temp_min<=31.9~3,
                        temp_min<=33.9~2, temp_min<=35.9|temp_max>=38.5~1, TRUE~0),
    ap_map  = case_when(map_min<=49|map_max>=160~4, map_max>=130~3, map_min<=69|map_max>=110~2, TRUE~0),
    ap_hr   = case_when(hr_max>=180|hr_min<=39~4, hr_max>=140|hr_min<=54~3, hr_max>=110|hr_min<=69~2, TRUE~0),
    ap_ph   = case_when(ph_min<7.15~4, ph_min<7.25~3, ph_min<7.33~2, TRUE~0),
    ap_o2   = case_when(ptof_min<200~4, ptof_min<300~3, ptof_min<350~2, TRUE~0),
    ap_k    = case_when(potassium_max>=7|potassium_max<2.5~4, potassium_max>=6~3, potassium_max<3~2, TRUE~0),
    ap_cr   = case_when(dialysis=="1"|creatinine_max>=3.5~4, creatinine_max>=2~3, creatinine_max>=1.5~2, TRUE~0),
    ap_wbc  = case_when(wbc_max>=40|wbc_max<1~4, wbc_max>=20~2, wbc_max<3~2, TRUE~0),
    ap_age  = case_when(age>=75~6, age>=65~5, age>=55~3, age>=45~2, TRUE~0),
    total_apache2 = ap_temp+ap_map+ap_hr+ap_ph+ap_o2+ap_k+ap_cr+ap_wbc+ap_age
  )
}

lm_locf_sets_sofa  <- lapply(lapply(lm_locf_sets,  calculate_sofa), calculate_apache2)
lm_slope_sets_sofa <- lapply(lapply(lm_slope_sets, calculate_sofa), calculate_apache2)

# ================================================================
# SUMMARY
# ================================================================
samples_per_patient <- data.frame(sample_id = common_samples) %>%
  tidyr::separate(sample_id, into = c("subject_id","time"), sep = "_", remove = FALSE) %>%
  dplyr::count(subject_id, name = "n_samples")

cat("\n=== DATA PROCESSING COMPLETE ===\n")
cat("  Subjects:", length(unique(samples_per_patient$subject_id)), "\n")
cat("  Total paired samples:", nrow(samples_per_patient), "\n")
cat("  Median samples/patient:", median(samples_per_patient$n_samples), "\n")
cat("  Omics feature selection: MEFISTO (up to 500) + BSV top-up to 1000\n")
cat("  Clinical selection: all available variables\n")
cat("  Slope window:", SLOPE_WINDOW, "days\n")
cat("  Microbiome LOCF: binary | Microbiome slopes: CLR\n\n")

if (length(lm_errors) > 0) {
  cat("=== WARNINGS ===\n")
  cat(paste(lm_errors, collapse = "\n"), "\n\n")
}

cat("=== FEATURE SELECTION SUMMARY ===\n")
for (lm_name in names(lm_feature_selections)) {
  f <- lm_feature_selections[[lm_name]]
  if (is.null(f)) {
    cat(lm_name, "- SKIPPED\n")
  } else {
    cat(lm_name, "- taxa:", length(f$taxa),
        "| genes:", length(f$genes),
        "| clin:", length(f$clin), "\n")
  }
}

saveRDS(lm_feature_selections, file = "lm_feature_selections_mefandbsv.rds")
saveRDS(lm_locf_sets, file = "lm_locf_sets_mefandbsv.rds")
saveRDS(lm_locf_sets_sofa, file = "lm_locf_sets_sofa_mefandbsv.rds")
saveRDS(lm_slope_sets, file = "lm_slope_sets_mefandbsv.rds")
saveRDS(lm_slope_sets_sofa, file = "lm_slope_sets_sofa_mefandbsv.rds")

library(survival)
library(rpart)
library(dplyr)
library(gt)

# ---- helpers ---------------------------------------------------------------

logrank_chisq <- function(time, status, grp) {
  if (is.null(grp) || length(unique(grp)) < 2L) return(0)
  s <- try(survival::survdiff(Surv(time, status) ~ grp), silent = TRUE)
  if (inherits(s, "try-error")) return(0)
  unname(if (is.null(s$chisq)) 0 else s$chisq)
}

leaf_deviance <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return(NA_real_)
  fr <- fit$frame
  sum(fr$dev[fr$var == "<leaf>"])
}

grab_var_explained <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return(NA_real_)
  fr <- fit$frame
  root_dev <- fr$dev[1]
  leaf_dev <- sum(fr$dev[fr$var == "<leaf>"])
  if (is.na(root_dev) || root_dev == 0) return(NA_real_)
  1 - (leaf_dev / root_dev)
}

grab_xerror <- function(fit) {
  if (is.null(fit) || is.null(fit$cptable)) return(NA_real_)
  suppressWarnings(min(fit$cptable[, "xerror"], na.rm = TRUE))
}

leaf_event_spread <- function(fit) {
  if (is.null(fit$y) || is.null(fit$where)) return(NA_real_)
  status <- fit$y[, 2]
  grp    <- fit$where
  leaf_rates <- tapply(status, grp, function(z) mean(z, na.rm = TRUE))
  leaf_rates <- as.numeric(leaf_rates)
  if (!length(leaf_rates) || all(is.na(leaf_rates))) return(NA_real_)
  if (length(leaf_rates) <= 1L) return(0)
  max(leaf_rates, na.rm = TRUE) - min(leaf_rates, na.rm = TRUE)
}

split_vars_of_fit <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return(character(0))
  as.character(fit$frame$var[fit$frame$var != "<leaf>"])
}

# fit rpart with maxdepth=2 (max 4 leaves), fall back to no-split if error
fit_rpart_4leaves <- function(formula, data, ...) {
  fit <- try(rpart(formula, data = data, method = "exp",
                   control = rpart.control(maxdepth = 2), ...),
             silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  fit
}

# staged clin+omics: 1 clin split (maxdepth=1) then omics (maxdepth=2)
build_staged_clin_omics <- function(df_use, clin_pool, omic_pool) {
  
  time   <- df_use$intub_to_event
  status <- df_use$outcome_60daydeath
  
  ## 1) clinical-only, maxdepth=1
  fit_clin <- try(rpart(
    Surv(intub_to_event, outcome_60daydeath) ~ .,
    data    = df_use[, c("intub_to_event", "outcome_60daydeath", clin_pool), drop = FALSE],
    method  = "exp",
    control = rpart.control(maxdepth = 1)
  ), silent = TRUE)
  
  if (inherits(fit_clin, "try-error") || is.null(fit_clin$frame)) {
    return(list(clin = NULL, combined = NULL,
                logrank_before = NA, logrank_after = NA,
                vexp_before = NA, vexp_after = NA,
                evsp_before = NA, evsp_after = NA))
  }
  
  base_lr   <- logrank_chisq(time, status, factor(fit_clin$where))
  base_vexp <- grab_var_explained(fit_clin)
  base_evsp <- leaf_event_spread(fit_clin)
  clin_used <- split_vars_of_fit(fit_clin)
  
  if (!length(clin_used)) {
    return(list(clin = fit_clin, combined = NULL,
                logrank_before = base_lr, logrank_after = base_lr,
                vexp_before = base_vexp, vexp_after = base_vexp,
                evsp_before = base_evsp, evsp_after = base_evsp))
  }
  
  ## 2) combined: anchor clin + omics, maxdepth=2
  anchor_clin     <- intersect(clin_used, names(df_use))
  omic_vars_in_df <- intersect(names(df_use), omic_pool)
  
  if (!length(anchor_clin) || !length(omic_vars_in_df)) {
    return(list(clin = fit_clin, combined = NULL,
                logrank_before = base_lr, logrank_after = base_lr,
                vexp_before = base_vexp, vexp_after = base_vexp,
                evsp_before = base_evsp, evsp_after = base_evsp))
  }
  
  all_vars <- setdiff(c(anchor_clin, omic_vars_in_df),
                      c("intub_to_event", "outcome_60daydeath"))
  
  fit_comb <- try(rpart(
    Surv(intub_to_event, outcome_60daydeath) ~ .,
    data    = df_use[, c("intub_to_event", "outcome_60daydeath", all_vars), drop = FALSE],
    method  = "exp",
    control = rpart.control(maxdepth = 2)
  ), silent = TRUE)
  
  if (inherits(fit_comb, "try-error") || is.null(fit_comb$frame)) {
    return(list(clin = fit_clin, combined = NULL,
                logrank_before = base_lr, logrank_after = base_lr,
                vexp_before = base_vexp, vexp_after = base_vexp,
                evsp_before = base_evsp, evsp_after = base_evsp))
  }
  
  sv <- split_vars_of_fit(fit_comb)
  valid <- length(sv) > 0 &&
    all(anchor_clin %in% sv) &&
    any(sv %in% omic_vars_in_df)
  
  if (!valid) {
    list(clin = fit_clin, combined = NULL,
         logrank_before = base_lr, logrank_after = base_lr,
         vexp_before = base_vexp, vexp_after = base_vexp,
         evsp_before = base_evsp, evsp_after = base_evsp)
  } else {
    best_m <- list(
      logrank       = logrank_chisq(time, status, factor(fit_comb$where)),
      var_explained = grab_var_explained(fit_comb),
      evsp          = leaf_event_spread(fit_comb)
    )
    list(clin = fit_clin, combined = fit_comb,
         logrank_before = base_lr,        logrank_after = best_m$logrank,
         vexp_before    = base_vexp,      vexp_after    = best_m$var_explained,
         evsp_before    = base_evsp,      evsp_after    = best_m$evsp)
  }
}

count_splits_leaves_staged <- function(obj) {
  fit <- if (!is.null(obj$combined) && !is.null(obj$combined$frame)) obj$combined else obj$clin
  if (is.null(fit) || is.null(fit$frame)) return(list(n_splits = 0L, n_leaves = 1L))
  list(
    n_splits = min(3L, sum(fit$frame$var != "<leaf>")),
    n_leaves  = min(4L, sum(fit$frame$var == "<leaf>"))
  )
}

# ---- main loop -------------------------------------------------------------

locf_trees_clin_omics   <- list()
locf_trees_clin_omics4  <- list()
locf_trees_clinonly     <- list()
locf_trees_clinonly4    <- list()
locf_trees_omics4       <- list()
locf_trees_clin_micro4  <- list()

slope_trees_clin_omics  <- list()
slope_trees_clin_omics4 <- list()
slope_trees_clinonly    <- list()
slope_trees_clinonly4   <- list()
slope_trees_omics4      <- list()
slope_trees_clin_micro4 <- list()

vars_to_exclude <- c("intub_to_event", "outcome_60daydeath", "time_from_landmark",
                     "landmark_time", "last_omics_day", "subject_id",
                     "post_intub_daynum", "days_since_omics")

for (nm in names(lm_locf_sets)) {
  
  gene_names_to_exclude  <- make.names(lm_feature_selections[[nm]]$genes)
  gene_slopes_to_exclude <- paste0(gene_names_to_exclude, "_slope")
  all_genes_and_slopes   <- c(gene_names_to_exclude, gene_slopes_to_exclude)
  
  # ==========================================================================
  # MODE 1: LOCF
  # ==========================================================================
  df     <- lm_locf_sets[[nm]]
  df     <- df[!is.na(df$intub_to_event) & !is.na(df$outcome_60daydeath), , drop = FALSE]
  df_use <- df[, setdiff(names(df), c("subject_id", "post_intub_daynum")), drop = FALSE]
  
  clin_pool       <- intersect(names(df_use), c(numericcov, categoricalcov))
  omic_pool       <- setdiff(names(df_use), c(clin_pool, vars_to_exclude))
  clin_micro_pool <- setdiff(c(clin_pool, omic_pool), gene_names_to_exclude)
  
  make_f <- function(vars)
    as.formula(paste("Surv(intub_to_event, outcome_60daydeath) ~",
                     paste(vars, collapse = " + ")))
  
  # 1. clin-only, maxdepth=1
  locf_trees_clinonly[[nm]] <- try(rpart(
    make_f(clin_pool), data = df_use, method = "exp",
    control = rpart.control(maxdepth = 1)), silent = TRUE) |>
    (\(x) if (inherits(x, "try-error")) NULL else x)()
  
  # 2. clin-only, maxdepth=2 (≤4 leaves)
  locf_trees_clinonly4[[nm]] <- fit_rpart_4leaves(make_f(clin_pool), df_use)
  
  # 3. staged clin+omics
  locf_trees_clin_omics[[nm]] <- build_staged_clin_omics(df_use, clin_pool, omic_pool)
  
  # 4. non-staged clin+omics, maxdepth=2
  if (length(omic_pool) > 0L)
    locf_trees_clin_omics4[[nm]] <- fit_rpart_4leaves(
      make_f(c(clin_pool, omic_pool)), df_use)
  
  # 5. omics-only, maxdepth=2
  if (length(omic_pool) > 0L)
    locf_trees_omics4[[nm]] <- fit_rpart_4leaves(make_f(omic_pool), df_use)
  
  # 6. clin+micro, maxdepth=2
  if (length(clin_micro_pool) > 0L)
    locf_trees_clin_micro4[[nm]] <- fit_rpart_4leaves(make_f(clin_micro_pool), df_use)
  
  # ==========================================================================
  # MODE 2: SLOPE
  # ==========================================================================
  df2     <- lm_slope_sets[[nm]]
  df2     <- df2[!is.na(df2$intub_to_event) & !is.na(df2$outcome_60daydeath), , drop = FALSE]
  df2_use <- df2[, setdiff(names(df2), c("subject_id", "post_intub_daynum")), drop = FALSE]
  
  clin_slopes      <- grep("_slope$", names(df2_use), value = TRUE)
  clin_slopes_only <- intersect(clin_slopes, paste0(numericcov, "_slope"))
  clin_pool2       <- c(intersect(names(df2_use), c(numericcov, categoricalcov)), clin_slopes_only)
  omic_pool2       <- setdiff(names(df2_use), c(clin_pool2, vars_to_exclude))
  clin_micro_pool2 <- setdiff(c(clin_pool2, omic_pool2), all_genes_and_slopes)
  
  make_f2 <- function(vars)
    as.formula(paste("Surv(intub_to_event, outcome_60daydeath) ~",
                     paste(vars, collapse = " + ")))
  
  # 1. slope clin-only, maxdepth=1
  slope_trees_clinonly[[nm]] <- try(rpart(
    make_f2(clin_pool2), data = df2_use, method = "exp",
    control = rpart.control(maxdepth = 1)), silent = TRUE) |>
    (\(x) if (inherits(x, "try-error")) NULL else x)()
  
  # 2. slope clin-only, maxdepth=2
  slope_trees_clinonly4[[nm]] <- fit_rpart_4leaves(make_f2(clin_pool2), df2_use)
  
  # 3. staged clin+omics
  slope_trees_clin_omics[[nm]] <- build_staged_clin_omics(df2_use, clin_pool2, omic_pool2)
  
  # 4. non-staged clin+omics, maxdepth=2
  if (length(omic_pool2) > 0L)
    slope_trees_clin_omics4[[nm]] <- fit_rpart_4leaves(
      make_f2(c(clin_pool2, omic_pool2)), df2_use)
  
  # 5. omics-only, maxdepth=2
  if (length(omic_pool2) > 0L)
    slope_trees_omics4[[nm]] <- fit_rpart_4leaves(make_f2(omic_pool2), df2_use)
  
  # 6. clin+micro, maxdepth=2
  if (length(clin_micro_pool2) > 0L)
    slope_trees_clin_micro4[[nm]] <- fit_rpart_4leaves(make_f2(clin_micro_pool2), df2_use)
}

# LOCF trees
saveRDS(locf_trees_clin_omics,   "locf_trees_clin_omics.rds")
saveRDS(locf_trees_clin_omics4,  "locf_trees_clin_omics4.rds")
saveRDS(locf_trees_clinonly,     "locf_trees_clinonly.rds")
saveRDS(locf_trees_clinonly4,    "locf_trees_clinonly4.rds")
saveRDS(locf_trees_omics4,       "locf_trees_omics4.rds")
saveRDS(locf_trees_clin_micro4,  "locf_trees_clin_micro4.rds")

# Slope trees
saveRDS(slope_trees_clin_omics,   "slope_trees_clin_omics.rds")
saveRDS(slope_trees_clin_omics4,  "slope_trees_clin_omics4.rds")
saveRDS(slope_trees_clinonly,     "slope_trees_clinonly.rds")
saveRDS(slope_trees_clinonly4,    "slope_trees_clinonly4.rds")
saveRDS(slope_trees_omics4,       "slope_trees_omics4.rds")
saveRDS(slope_trees_clin_micro4,  "slope_trees_clin_micro4.rds")

# ---- summary functions -----------------------------------------------------

summarise_clinonly <- function(lst, mode_label, tree_label = "clinonly") {
  if (!length(lst)) return(NULL)
  do.call(rbind, lapply(names(lst), function(nm) {
    fit <- lst[[nm]]
    if (is.null(fit) || is.null(fit$frame) || is.null(fit$where) || is.null(fit$y))
      return(NULL)
    
    grp    <- factor(fit$where)
    time   <- fit$y[, 1]
    status <- fit$y[, 2]
    
    data.frame(
      landmark          = nm,
      mode              = mode_label,
      tree              = tree_label,
      n_splits          = min(3L, sum(fit$frame$var != "<leaf>")),
      n_leaves          = min(4L, sum(fit$frame$var == "<leaf>")),
      split_vars        = paste(split_vars_of_fit(fit), collapse = " > "),
      logrank           = logrank_chisq(time, status, grp),
      deviance          = leaf_deviance(fit),
      xerror            = grab_xerror(fit),
      var_explained     = grab_var_explained(fit),
      leaf_event_spread = leaf_event_spread(fit),
      stringsAsFactors  = FALSE
    )
  }))
}

summarise_staged <- function(lst, mode_label) {
  if (!length(lst)) return(NULL)
  do.call(rbind, lapply(names(lst), function(nm) {
    obj <- lst[[nm]]
    fit <- if (!is.null(obj$combined) && !is.null(obj$combined$frame)) obj$combined else obj$clin
    if (is.null(fit) || is.null(fit$frame) || is.null(fit$where) || is.null(fit$y))
      return(NULL)
    
    grp    <- factor(fit$where)
    time   <- fit$y[, 1]
    status <- fit$y[, 2]
    sv     <- split_vars_of_fit(fit)
    
    clin_all  <- intersect(sv, c(numericcov, categoricalcov, paste0(numericcov, "_slope")))
    omics_all <- setdiff(sv, c(clin_all, "intub_to_event", "outcome_60daydeath"))
    counts    <- count_splits_leaves_staged(obj)
    
    data.frame(
      landmark          = nm,
      mode              = mode_label,
      tree              = "clin+omics",
      n_splits          = counts$n_splits,
      n_leaves          = counts$n_leaves,
      split_vars        = paste0(
        "CLIN: ", paste(clin_all, collapse = " > "),
        if (length(omics_all)) paste0(" || OMICS: ", paste(omics_all, collapse = " > ")) else ""
      ),
      logrank           = logrank_chisq(time, status, grp),
      deviance          = leaf_deviance(fit),
      xerror            = grab_xerror(fit),
      var_explained     = grab_var_explained(fit),
      leaf_event_spread = leaf_event_spread(fit),
      stringsAsFactors  = FALSE
    )
  }))
}

# ---- assemble split_summary ------------------------------------------------

split_summary <- do.call(rbind, list(
  summarise_staged(locf_trees_clin_omics,     "LOCF"),
  summarise_clinonly(locf_trees_clin_omics4,  "LOCF", "clin+omics4"),
  summarise_clinonly(locf_trees_clinonly,     "LOCF", "clinonly"),
  summarise_clinonly(locf_trees_clinonly4,    "LOCF", "clinonly4"),
  summarise_clinonly(locf_trees_omics4,       "LOCF", "omicsonly4"),
  summarise_clinonly(locf_trees_clin_micro4,  "LOCF", "clin+micro4"),
  summarise_staged(slope_trees_clin_omics,    "SLOPE"),
  summarise_clinonly(slope_trees_clin_omics4, "SLOPE", "clin+omics4"),
  summarise_clinonly(slope_trees_clinonly,    "SLOPE", "clinonly"),
  summarise_clinonly(slope_trees_clinonly4,   "SLOPE", "clinonly4"),
  summarise_clinonly(slope_trees_omics4,      "SLOPE", "omicsonly4"),
  summarise_clinonly(slope_trees_clin_micro4, "SLOPE", "clin+micro4")
))

write.csv(split_summary, "split_summary.csv", row.names = FALSE)

# # ---- mean metrics table ----------------------------------------------------
# 
# mean_metrics_table <- split_summary %>%
#   dplyr::select(mode, tree, logrank, deviance, xerror, var_explained, leaf_event_spread) %>%
#   mutate(
#     tree = factor(tree, levels = c("clinonly", "clinonly4", "omicsonly4",
#                                    "clin+micro4", "clin+omics", "clin+omics4")),
#     mode = factor(mode, levels = c("LOCF", "SLOPE"))
#   ) %>%
#   group_by(tree, mode) %>%
#   summarise(
#     mean_logrank          = mean(logrank,           na.rm = TRUE),
#     mean_deviance         = mean(deviance,          na.rm = TRUE),
#     mean_xerror           = mean(xerror,            na.rm = TRUE),
#     mean_var_explained    = mean(var_explained,     na.rm = TRUE),
#     mean_eventrate_spread = mean(leaf_event_spread, na.rm = TRUE),
#     .groups = "drop"
#   ) %>%
#   mutate(across(where(is.numeric), ~ signif(.x, 2)))
# 
# gt_mean_metrics <- mean_metrics_table %>%
#   gt() %>%
#   fmt_number(columns = where(is.numeric), decimals = 2,
#              drop_trailing_zeros = TRUE, use_seps = TRUE) %>%
#   tab_options(
#     table.font.size                   = px(12),
#     heading.title.font.size           = px(14),
#     column_labels.font.weight         = "bold",
#     data_row.padding                  = px(4),
#     table.width                       = pct(100),
#     table.border.top.style            = "none",
#     table.border.bottom.style         = "solid",
#     table.border.bottom.width         = px(1),
#     table.border.bottom.color         = "black",
#     column_labels.border.bottom.style = "solid",
#     column_labels.border.bottom.width = px(1),
#     column_labels.border.bottom.color = "black"
#   ) %>%
#   cols_align(align = "center", columns = where(is.numeric))
# 
# gtsave(data = gt_mean_metrics, filename = "mean_metrics_table.png")
# 
# # write.csv(split_summary, "split_summary_bsv.csv", row.names = FALSE)
# # write.csv(split_summary, "split_summary_mef.csv", row.names = FALSE)
# # write.csv(split_summary, "split_summary_mefbsv.csv", row.names = FALSE)

