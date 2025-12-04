# ---- Packages ----
library(dplyr)
library(tidyr)
library(phyloseq)
library(edgeR)
library(MOFA2)
library(compositions)
library(rpart)
library(rpart.plot)
library(tibble)

setwd("~/Desktop/Huilin Research")

# ---- Load data ----
longclin <- read.csv("day_by_day_output.csv")
baseclin <- read.csv("baseline_output.csv")
meta <- read.csv("COVIDonly_allairways_counts_taxa_03292023.txt", sep = "\t")
seqblood <- read.csv("wave1to3_metadatamapping_covidpos_sequenced_bloodupperlowerbkgairway.csv")
Hosttrans <- read.delim2("COVIDonly_RNAHost_NYUonly_01262023.txt")

# ---- NEW: Load Contaminant File ----
contam_df <- read.csv("contaminant_preval_negC_BKG_compare_lung_tissuethres_0.25_OP_MT.csv")

## ---- Clinical & Survival Input ----
numericcov = c("age", "ddimer_max","hemoglobin_min","hemoglobin_max","pt_min","aptt_min",
               "fibrinogen_min","ph_min","lactate_max","num_pressor_infusions","hr_min",
               "hr_max","map_min","map_max","lymphocytes_absolute_max","wbc_max",
               "num_antibiotics","temp_min","temp_max","crp_max","ferritin_max",
               "ldh_max","bilirubin_total_max","alt_max","platelet_count_max",
               "pred_equivalent_dose","alkaline_phosphatase_max","ast_max",
               "creatinine_max","potassium_max","pco2_max","ptof_min","fio2_max",
               "peep_max","num_sedative_infusions","peak_airway_pressure_max")

categoricalcov = c("sex", "ethnicity", "rbc_transfusion","anticoagulation","on_antiplatelet",
                   "cva_hemorrhagic","clot_byimage","cva_ischemic","on_inotrope",
                   "cardiac_dysfunction","blood_culture_pos","sputum_culture_pos",
                   "urine_culture_pos","on_antifungal","on_antiviral","post_tocilizumab",
                   "dialysis","on_diuretic","proned","ecmo","on_ventilator",
                   "on_inhaled_vasodilators","on_paralytic")

# ---- Baseline: keep rows that appear in longclin ----
baseclin2 <- baseclin[, c("subject_id","admit_to_intubation","outcome_hospital_los",
                          "outcome_dead_or_alive","age","sex","ethnicity", "which_wave")]
baseclin2 <- baseclin2[baseclin2$subject_id %in% unique(longclin$subject_id), ]

# Compact baseline formatting
baseclin2 <- transform(
  baseclin2,
  intub_to_event = pmax(outcome_hospital_los - admit_to_intubation, 0),
  outcome_60daydeath = ifelse(outcome_dead_or_alive == "Dead", 1, 0),
  sex = factor(sex),
  ethnicity = factor(ethnicity)
)
baseclin2$admit_to_intubation <- NULL
baseclin2$outcome_hospital_los <- NULL

# Merge
dat <- merge(longclin, baseclin2, by = "subject_id")
dat$input_type <- as.factor(dat$input_type)

## ---- Microbiome Input & Decontamination ----
seqblood <- seqblood[, c("is_sample_id","subject_id","sample_type","collection_date","intub_to_sample_days")]
seqblood <- seqblood[seqblood$intub_to_sample_days != "NULL", ]
seqblood$intub_to_sample_days <- as.integer(seqblood$intub_to_sample_days)
seqblood <- subset(seqblood, sample_type %in% c("TA","BAL"))

# Intersect samples with meta columns
seqblood <- seqblood[seqblood$is_sample_id %in% colnames(meta), ]
meta <- meta[, colnames(meta) %in% seqblood$is_sample_id]

# ---- NEW: Remove Contaminants BEFORE Normalization ----
# Identify contaminant taxa names
contam_taxa <- contam_df$Row.names[contam_df$contaminant == TRUE]

# Filter them out of the count matrix
# Check intersection to avoid errors if names don't match perfectly
taxa_to_remove <- intersect(rownames(meta), contam_taxa)
if(length(taxa_to_remove) > 0) {
  meta <- meta[!(rownames(meta) %in% taxa_to_remove), ]
  message(paste("Removed", length(taxa_to_remove), "contaminant taxa."))
} else {
  message("No matching contaminant taxa found to remove.")
}

metatab <- merge(seqblood, baseclin2, by = "subject_id")
rownames(metatab) <- metatab$is_sample_id

OTU <- otu_table(meta, taxa_are_rows = TRUE)
samples <- sample_data(metatab)
phylodat <- phyloseq(OTU, samples)
phylodat@sam_data$outcome_60daydeath <- as.factor(phylodat@sam_data$outcome_60daydeath)

## ---- Host Transcriptome Input ----
Hosttrans <- Hosttrans[!grepl("^\\d", Hosttrans$X), ]
rownames(Hosttrans) <- Hosttrans$X
Hosttrans <- Hosttrans[, setdiff(1:ncol(Hosttrans), grep("BKG", colnames(Hosttrans)))]

Hosttranscount <- Hosttrans[, seqblood$is_sample_id]
Hosttranscount <- Hosttranscount[, colSums(Hosttranscount) >= 4000]
Hosttrans <- cbind(Hosttrans[, 1, drop = FALSE], Hosttranscount)
Hosttrans <- Hosttrans[apply(Hosttrans[, -1, drop = FALSE], 1, function(x) sum(x >= 400) >= 45), ]

Hosttrans$X <- NULL
Hosttrans$`Hosttrans[, 1]` <- NULL

## ---- Formatting & truncation ----
data <- dat
data$X <- NULL; data$index <- NULL; data$study_id <- NULL
data$subject_id <- as.character(data$subject_id)
data$post_intub_daynum <- as.numeric(data$post_intub_daynum)

seqblood$subject_id <- as.character(seqblood$subject_id)
seqblood$intub_to_sample_days <- as.numeric(seqblood$intub_to_sample_days)

# Filter max days
data <- data[data$post_intub_daynum <= 60, ]

# FIX 1: Check outcome BEFORE truncating time to handle administrative censoring correctly
data$outcome_60daydeath <- ifelse(data$intub_to_event <= 60 & data$outcome_60daydeath == 1, 1, 0)
data$intub_to_event <- pmin(data$intub_to_event, 60)

# Microbiome: sample_id = subject_time
microbiome_sample_data <- data.frame(sample_data(phylodat))
microbiome_sample_data$time <- as.integer(microbiome_sample_data$intub_to_sample_days)
microbiome_sample_data$sample_id <- paste0(microbiome_sample_data$subject_id, "_", microbiome_sample_data$time)
sample_names(phylodat) <- microbiome_sample_data$sample_id

# Transcriptome: sample_id = subject_time
Hosttrans_t <- data.frame(t(Hosttrans))
Hosttrans_t$is_sample_id <- rownames(Hosttrans_t)
Hosttrans_t <- merge(
  Hosttrans_t,
  seqblood[, c("is_sample_id","subject_id","intub_to_sample_days")],
  by = "is_sample_id",
  all.x = TRUE
)
rownames(Hosttrans_t) <- paste0(Hosttrans_t$subject_id, "_", Hosttrans_t$intub_to_sample_days)
Hosttrans_t$intub_to_sample_days <- NULL
Hosttrans_t$subject_id <- NULL
Hosttrans_t$is_sample_id <- NULL

# Common samples
common_samples <- intersect(rownames(Hosttrans_t), sample_names(phylodat))
phylodat_filtered <- prune_samples(common_samples, phylodat)
Hosttrans_t_filtered <- Hosttrans_t[common_samples, , drop = FALSE]

# Microbiome
microbiome_matrix <- as.matrix(otu_table(phylodat_filtered))
if (!taxa_are_rows(phylodat_filtered)) microbiome_matrix <- t(microbiome_matrix)

# Transcriptome
transcriptome_matrix <- as.matrix(t(Hosttrans_t_filtered))
microbiome_matrix <- microbiome_matrix[, match(colnames(transcriptome_matrix), colnames(microbiome_matrix))]

# ---- per-timepoint normalization ----
mb_time <- sub(".*_", "", colnames(microbiome_matrix))
tx_time <- sub(".*_", "", colnames(transcriptome_matrix))
all_t   <- sort(unique(as.numeric(mb_time))) 

for (tt in all_t) {
  # microbiome: CLR within this timepoint
  mb_idx <- which(mb_time == as.character(tt))
  if(length(mb_idx) > 0) {
    mb_sub <- microbiome_matrix[, mb_idx, drop = FALSE]
    mb_sub_clr <- apply(mb_sub, 2, function(x) compositions::clr(x + 1)) 
    microbiome_matrix[, mb_idx] <- mb_sub_clr
  }
  
  # transcriptome: TMM (edgeR) within this timepoint
  tx_idx <- which(tx_time == as.character(tt))
  if(length(tx_idx) > 0) {
    tx_sub <- transcriptome_matrix[, tx_idx, drop = FALSE]
    y <- edgeR::DGEList(counts = tx_sub)
    y <- edgeR::calcNormFactors(y)
    tx_sub_tmm <- edgeR::cpm(y, normalized.lib.sizes = TRUE, log = FALSE)
    transcriptome_matrix[, tx_idx] <- tx_sub_tmm
  }
}

## ---- Reduce to useful clinical / microbiome / transcriptome set ----

## 1) CLINICAL (Keep Fixed List ~15)
keep_clin_vars <- c(
  "ddimer_max",
  "lactate_max", "num_pressor_infusions",
  "lymphocytes_absolute_max", "wbc_max", "num_antibiotics", "on_antifungal",
  "crp_max", "ferritin_max", "ldh_max",  
  "creatinine_max", "dialysis",
  "fio2_max", "peep_max", "ecmo"
)

data_reduced <- data %>%
  dplyr::filter(input_type %in% keep_clin_vars) %>%
  dplyr::select(subject_id, post_intub_daynum, input_type, value,
                outcome_60daydeath, intub_to_event, age, sex, ethnicity)

## 2) MICROBIOME (Hybrid: Domain Knowledge + Variance Filter -> Top 20)
taxa_patterns <- c(
  # --- Existing (Found in your data) ---
  "Metamycoplasma hominis",      # Previously found Winner
  "Metamycoplasma salivarium",   # Grouping with hominis
  "Staphylococcus aureus",       # Major Pathogen
  "Staphylococcus epidermidis",  # Skin/Opportunist
  "Streptococcus anginosus",     # Anginosus group
  "Streptococcus intermedius",   # Anginosus group
  
  # --- New Replacements (Found in rownames.csv) ---
  "Pseudomonas aeruginosa",      # REPLACEMENT 1: Major VAP Pathogen
  "Klebsiella pneumoniae",       # REPLACEMENT 2: Major VAP Pathogen
  "Acinetobacter baumannii",     # REPLACEMENT 3: High mortality ICU bug
  "Prevotella melaninogenica"    # REPLACEMENT 4: Oral/Aspiration marker (replacing P. oris)
)
# Identify the domain knowledge taxa in the actual matrix
domain_taxa_idx <- unique(unlist(lapply(taxa_patterns, function(p) {
  grep(p, rownames(microbiome_matrix), ignore.case = TRUE, value = TRUE)
})))

# Calculate variance for ALL taxa
mb_vars <- apply(microbiome_matrix, 1, var, na.rm = TRUE)
all_taxa_sorted <- names(sort(mb_vars, decreasing = TRUE))

# Hybrid Selection Logic:
# 1. Keep all Domain Taxa
# 2. Fill remaining slots (up to 20) with high-variance taxa NOT in domain list
n_total_mb <- 20
remaining_slots <- n_total_mb - length(domain_taxa_idx)

if(remaining_slots > 0) {
  discovery_taxa <- setdiff(all_taxa_sorted, domain_taxa_idx)[1:remaining_slots]
  final_taxa_idx <- c(domain_taxa_idx, discovery_taxa)
} else {
  final_taxa_idx <- domain_taxa_idx # If domain list > 20, just keep domain
}

microbiome_reduced <- microbiome_matrix[final_taxa_idx, , drop = FALSE]

## 3) HOST TRANSCRIPTOME (Hybrid: Domain Knowledge + Variance Filter -> Top 25)
genes_keep_list <- c(
  "CXCL5",  # WINNER (Multiple LMs)
  "NR1H3",  # WINNER (LM_7)
  "MAPK9",  # WINNER (LM_7)
  "ACSL4",  # WINNER (LM_14, LM_35)
  "TXNIP",  # WINNER (LM_14)
  "CAV1",   # WINNER (LM_21)
  "PPARG",  # WINNER (LM_21)
  "CSF3",   # WINNER (LM_28)
  "EGR1",   # WINNER (LM_42)
  "IL1R2",   # Collaborator Request
  "CFTR",   # Collaborator Request
  "IFITM3"  # Viral Response Marker
)
# Identify domain genes that exist in the matrix
domain_genes_idx <- intersect(genes_keep_list, rownames(transcriptome_matrix))

# Calculate variance for ALL genes
tx_vars <- apply(transcriptome_matrix, 1, var, na.rm = TRUE)
all_genes_sorted <- names(sort(tx_vars, decreasing = TRUE))

# Hybrid Selection Logic:
# 1. Keep all Domain Genes
# 2. Fill remaining slots (up to 25) with high-variance genes NOT in domain list
n_total_tx <- 25
remaining_slots_tx <- n_total_tx - length(domain_genes_idx)

if(remaining_slots_tx > 0) {
  discovery_genes <- setdiff(all_genes_sorted, domain_genes_idx)[1:remaining_slots_tx]
  final_genes_idx <- c(domain_genes_idx, discovery_genes)
} else {
  final_genes_idx <- domain_genes_idx
}

transcriptome_reduced <- transcriptome_matrix[final_genes_idx, , drop = FALSE]

# ---- FIX: Sanitize Names ----
# Replace spaces and special chars with dots to prevent modeling crashes
rownames(microbiome_reduced) <- make.names(rownames(microbiome_reduced))
rownames(transcriptome_reduced) <- make.names(rownames(transcriptome_reduced))

## 4) Align and Merge with FULL_JOIN
get_long <- function(mat) {
  as.data.frame(t(mat)) |>
    tibble::rownames_to_column("col_id") |>
    tidyr::separate(col_id, into = c("subject_id","post_intub_daynum"), sep = "_", remove = TRUE) |>
    dplyr::mutate(subject_id = as.character(subject_id),
                  post_intub_daynum = as.numeric(post_intub_daynum))
}

trans_long <- get_long(transcriptome_reduced)
micro_long <- get_long(microbiome_reduced)

# Ensure main data numeric day matches
data_reduced$post_intub_daynum <- as.numeric(data_reduced$post_intub_daynum)

# MERGE: Use FULL_JOIN to keep all data points
merged_all <- data_reduced %>%
  pivot_wider(names_from = input_type, values_from = value) %>%
  dplyr::full_join(trans_long, by = c("subject_id", "post_intub_daynum")) %>%
  dplyr::full_join(micro_long, by = c("subject_id", "post_intub_daynum"))

# FILL STATIC VARS: Essential for full_join
static_vars <- c("outcome_60daydeath", "intub_to_event", "age", "sex", "ethnicity")

merged_all <- merged_all %>%
  dplyr::group_by(subject_id) %>%
  tidyr::fill(all_of(static_vars), .direction = "downup") %>%
  dplyr::ungroup()

# Formatting types
suppressWarnings({
  merged_all <- merged_all %>%
    mutate(across(intersect(names(.), numericcov), as.numeric),
           across(intersect(names(.), categoricalcov), as.factor))
})

# FIX: Re-define lists based on what actually exists in merged_all to prevent errors
categoricalcov <- intersect(categoricalcov, names(merged_all))
numericcov <- intersect(numericcov, names(merged_all))

# Identify column groups
all_numeric_cols <- names(merged_all)[vapply(merged_all, is.numeric, logical(1))]
exclude_cols <- c("post_intub_daynum", "outcome_60daydeath", "intub_to_event", "age")
slope_targets <- setdiff(all_numeric_cols, exclude_cols)

# FIX: Use ROWNAMES from the original matrices before they were transposed
omics_vars <- c(rownames(transcriptome_reduced), rownames(microbiome_reduced))
omics_vars <- intersect(names(merged_all), omics_vars) # Safety check
clin_num_vars <- setdiff(slope_targets, omics_vars)    # Numeric clinical vars

# -----------------------------------------------------------------------------
# LANDMARK ANALYSIS: HYBRID LOCF
# -----------------------------------------------------------------------------

LMs <- c(7, 14, 21, 28, 35, 42)
CLIN_WINDOW <- 4 # Strict window for clinical data (days)

# --- SET 1: Hybrid LOCF Only ---
lm_locf_sets <- lapply(LMs, function(tt) {
  
  # 1. Filter history (No peeking, At-risk)
  history <- merged_all %>%
    dplyr::filter(intub_to_event > tt) %>%
    dplyr::filter(post_intub_daynum <= tt) %>%
    dplyr::arrange(subject_id, post_intub_daynum)
  
  # 2. Clinical Snapshot: Strict Window (LOCF within last 4 days)
  clin_snap <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::filter(post_intub_daynum >= (tt - CLIN_WINDOW)) %>%
    tidyr::fill(all_of(clin_num_vars), .direction = "down") %>%
    tidyr::fill(all_of(categoricalcov), .direction = "down") %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::select(subject_id, all_of(clin_num_vars), all_of(categoricalcov))
  
  # 3. Omics Snapshot: Unrestricted LOCF + Recency Calculation
  omics_snap <- history %>%
    dplyr::group_by(subject_id) %>%
    # FIX: Use if_any to safely check for existence of ANY omics data in the row
    dplyr::filter(if_any(any_of(omics_vars), ~ !is.na(.))) %>%
    tidyr::fill(all_of(omics_vars), .direction = "down") %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::mutate(days_since_omics = tt - post_intub_daynum) %>%
    dplyr::select(subject_id, days_since_omics, all_of(omics_vars))
  
  # 4. Base subjects (everyone at risk) + Static Vars
  base_subs <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::select(subject_id, all_of(static_vars))
  
  # 5. Join All
  final_df <- base_subs %>%
    dplyr::left_join(clin_snap, by = "subject_id") %>%
    dplyr::left_join(omics_snap, by = "subject_id") %>%
    dplyr::mutate(
      landmark_time = tt,
      time_from_landmark = intub_to_event - tt
    )
  
  return(final_df)
})
names(lm_locf_sets) <- paste0("LM_", LMs)


# --- SET 2: Hybrid Slope & Recency (Combined Logic) ---
lm_slope_sets <- lapply(LMs, function(tt) {
  
  history <- merged_all %>%
    dplyr::filter(intub_to_event > tt) %>%
    dplyr::filter(post_intub_daynum <= tt) %>%
    dplyr::arrange(subject_id, post_intub_daynum)
  
  # Calculate Slopes
  slopes_df <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::summarise(across(all_of(slope_targets), function(vals) {
      times <- post_intub_daynum
      col_name <- cur_column()
      
      # Define window based on variable type
      if (col_name %in% clin_num_vars) {
        idx <- times >= (tt - 7) # Recent 7 days for Clinical
      } else {
        idx <- TRUE # All history for Omics
      }
      
      vals_recent <- vals[idx]
      times_recent <- times[idx]
      valid_idx <- !is.na(vals_recent) & !is.na(times_recent)
      
      if (sum(valid_idx) >= 2) {
        tryCatch({
          coef(lm(vals_recent[valid_idx] ~ times_recent[valid_idx]))[2]
        }, error = function(e) 0)
      } else {
        NA 
      }
    }), .groups = "drop")
  
  # Rename slopes
  slopes_df <- slopes_df %>%
    dplyr::rename_with(~ paste0(., "_slope"), .cols = all_of(slope_targets))
  
  # Merge with the Hybrid LOCF data (Set 1) to get Magnitude + Recency + Static
  base_locf <- lm_locf_sets[[paste0("LM_", tt)]]
  
  final_df <- base_locf %>%
    dplyr::left_join(slopes_df, by = "subject_id")
  
  return(final_df)
})
names(lm_slope_sets) <- paste0("LM_", LMs)
