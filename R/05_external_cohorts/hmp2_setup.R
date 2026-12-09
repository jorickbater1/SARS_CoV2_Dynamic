# =====================================================================
# IBD multi-omics longitudinal pipeline — RECURRENCE VERSION
# - Outcome: time to first RECURRENCE event among subjects in stable
#   baseline remission (no flare AND inactive across first 2+ visits
#   in weeks 0-4). Composite event = reported flare OR HBI>=5 (CD) /
#   SCCAI>=5 (UC).
# - Feature selection (MEFISTO + BSV) uses the FULL pre-filter cohort
#   to preserve paired MB+TX samples; survival modeling uses the strict
#   remission cohort.
# - Time anchor: week_num, normalized per subject (first sample = week 0)
# - Modalities: HUMAnN pathway abundances + host transcriptome counts
# - Output: lm_locf_sets, lm_slope_sets at landmark weeks
# =====================================================================

library(dplyr)
library(tidyr)
library(edgeR)
library(compositions)
library(tibble)
library(MOFA2)

setwd("~/Desktop/Huilin Research")
DATA_DIR <- "IBD"

# ---- Load data ----
meta_raw <- read.csv(file.path(DATA_DIR, "hmp2_metadata_2018-08-20.csv"),
                     stringsAsFactors = FALSE, check.names = TRUE)
tax_raw <- read.delim(file.path(DATA_DIR, "taxonomic_profiles_3.tsv"),
                      check.names = FALSE, stringsAsFactors = FALSE)
host_raw <- read.delim(file.path(DATA_DIR, "host_tx_counts.tsv"),
                       check.names = FALSE, stringsAsFactors = FALSE)

# =====================================================================
# 0. OUTCOME LEAKAGE GUARD
# =====================================================================
flare_col       <- "Has.the.subject.experienced.a.flare.since.the.last.study.visit."
flare_count_col <- "If.yes..how.many.times."

hbi_sccai_components <- c(
  "hbi", "sccai",
  "General.wellbeing", "Abdominal.pain",
  "Number.of.liquid.or.very.soft.stools.in.the.past.24.hours.",
  "Abdominal.mass", "Arthralgia",
  "Bowel.frequency.during.the.day", "Bowel.frequency.during.the.night",
  "Urgency.of.defecation", "Blood.in.the.stool",
  "General.well.being.over.the.past.24.hours"
)

symptom_items <- grep("^X[235][a-z]\\.", names(meta_raw), value = TRUE)

outcome_related_cols <- unique(c(flare_col, flare_count_col,
                                 hbi_sccai_components, symptom_items))

# =====================================================================
# 1. METADATA: pivot from one-row-per-assay to one-row-per-(subject, week)
# =====================================================================
numericcov <- c(
  "consent_age", "Age.at.diagnosis", "BMI", "Height", "Weight",
  "fecalcal", "CRP..mg.L.", "ESR..mm.hr.",
  "SIBDQ.Score", "interval_days"
)

categoricalcov <- c(
  "sex", "race", "Hispanic.or.Latino.Origin", "smoking.status",
  "baseline_montreal_location", "Disease_course",
  "is_inflamed",
  "Has.the.subject.been.hospitalized.for.any.reason.since.the.last.study.visit.",
  "Has.the.subject.used.any.antibiotics.since.the.last.visit.",
  "Antibiotics", "Immunosuppressants..e.g..oral.corticosteroids.",
  "Prednisone", "Remicade..Infliximab.", "Humira..Adalimumab.",
  "Asacol..mesalamine.", "Pentasa..mesalamine.", "Lialda..mesalamine.",
  "Azathioprine..Imuran..Azasan.", "Mercaptopurine..Purinethol..6MP.",
  "Methotrexate"
)

static_vars <- c("diagnosis", "consent_age", "sex", "race",
                 "Age.at.diagnosis", "baseline_montreal_location",
                 "Disease_course")

for (v in c(intersect(numericcov, names(meta_raw)), "hbi", "sccai")) {
  meta_raw[[v]] <- suppressWarnings(as.numeric(meta_raw[[v]]))
}

first_non_na <- function(x) {
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) NA else x[1]
}

keep_cols <- unique(c("Participant.ID", "External.ID", "week_num",
                      "data_type", "site_sub_coll",
                      numericcov, categoricalcov, static_vars,
                      "hbi", "sccai", flare_col))
keep_cols <- intersect(keep_cols, names(meta_raw))

meta_long <- meta_raw[, keep_cols] %>%
  dplyr::filter(!is.na(week_num))

meta_visit <- meta_long %>%
  dplyr::group_by(Participant.ID, week_num) %>%
  dplyr::summarise(across(everything(), first_non_na), .groups = "drop") %>%
  dplyr::rename(subject_id = Participant.ID)

meta_visit <- meta_visit %>%
  dplyr::group_by(subject_id) %>%
  tidyr::fill(all_of(intersect(static_vars, names(meta_visit))),
              .direction = "downup") %>%
  dplyr::ungroup()

meta_visit <- meta_visit %>%
  dplyr::filter(!is.na(diagnosis), diagnosis != "",
                diagnosis %in% c("UC", "CD")) %>%
  dplyr::mutate(diagnosis = factor(diagnosis, levels = c("UC", "CD")))

meta_visit <- meta_visit %>%
  dplyr::group_by(subject_id) %>%
  dplyr::mutate(week_t0 = week_num - min(week_num, na.rm = TRUE)) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(subject_id, week_t0)

cat("IBD subjects (pre-remission filter):",
    length(unique(meta_visit$subject_id)), "\n")

# =====================================================================
# 1b. RECURRENCE LABELS
# =====================================================================
meta_visit <- meta_visit %>%
  dplyr::mutate(
    flare_reported = tolower(trimws(.data[[flare_col]])) %in%
      c("yes", "y", "true", "1"),
    active_score   = dplyr::case_when(
      diagnosis == "CD" & !is.na(hbi)   & hbi   >= 5 ~ TRUE,
      diagnosis == "UC" & !is.na(sccai) & sccai >= 5 ~ TRUE,
      TRUE ~ FALSE
    ),
    recurrence_visit = flare_reported | active_score
  )

BASELINE_WINDOW <- 4

baseline_status <- meta_visit %>%
  dplyr::filter(week_t0 <= BASELINE_WINDOW) %>%
  dplyr::group_by(subject_id) %>%
  dplyr::summarise(stable_remission = all(!recurrence_visit),
                   n_baseline = dplyr::n(),
                   .groups = "drop") %>%
  dplyr::filter(stable_remission, n_baseline >= 2)

remission_subjects <- baseline_status$subject_id
cat("Subjects in stable baseline remission (>=2 visits, weeks 0-",
    BASELINE_WINDOW, "):", length(remission_subjects), "\n")

# Preserve full cohort for omics + MEFISTO
meta_visit_full <- meta_visit

# Build survival labels (on full cohort; we'll filter to remission below)
subj_surv <- meta_visit_full %>%
  dplyr::filter(subject_id %in% remission_subjects) %>%
  dplyr::group_by(subject_id) %>%
  dplyr::summarise(
    first_event_week = {
      idx <- which(recurrence_visit & week_t0 > BASELINE_WINDOW)
      if (length(idx)) week_t0[min(idx)] else NA_real_
    },
    last_week = max(week_t0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    flare_event = !is.na(first_event_week),
    flare_time  = dplyr::if_else(flare_event, first_event_week, last_week)
  ) %>%
  dplyr::select(subject_id, flare_event, flare_time)

cat("Recurrence events:", sum(subj_surv$flare_event),
    "| Censored:",        sum(!subj_surv$flare_event), "\n")
cat("Event time summary (weeks):\n")
print(summary(subj_surv$flare_time[subj_surv$flare_event]))

# Restrict survival-modeling cohort
meta_visit <- meta_visit %>%
  dplyr::filter(subject_id %in% remission_subjects)

# Drop outcome-related cols from BOTH cohorts (predictor leakage guard)
drop_cols <- intersect(c("recurrence_visit", "flare_reported", "active_score",
                         outcome_related_cols),
                       names(meta_visit))
meta_visit[, drop_cols]      <- NULL
meta_visit_full[, intersect(names(meta_visit_full), drop_cols)] <- NULL

cat("Diagnosis breakdown (remission cohort):\n")
print(table(meta_visit %>% dplyr::distinct(subject_id, diagnosis) %>%
              dplyr::pull(diagnosis)))

# =====================================================================
# 2. SAMPLE → (subject_id, week_t0) MAPPING — use FULL cohort
# =====================================================================
sample_map <- meta_raw %>%
  dplyr::select(External.ID, Participant.ID, week_num, data_type) %>%
  dplyr::filter(!is.na(week_num), External.ID != "") %>%
  dplyr::rename(subject_id = Participant.ID) %>%
  dplyr::left_join(
    meta_visit_full %>% dplyr::select(subject_id, week_num, week_t0),
    by = c("subject_id", "week_num")
  ) %>%
  dplyr::filter(!is.na(week_t0))

build_id <- function(df) paste0(df$subject_id, "_", df$week_t0)

# =====================================================================
# 3. TAXONOMIC PROFILES — species-level taxa
# =====================================================================
tax_feat_col <- names(tax_raw)[1]

# Keep species-level rows only
tax_species <- tax_raw[grepl("s__", tax_raw[[tax_feat_col]]), ]

# Optional: remove unknown / unclassified species labels
tax_species <- tax_species[!grepl("UNKNOWN|unclassified", tax_species[[tax_feat_col]], 
                                  ignore.case = TRUE), ]

rownames(tax_species) <- tax_species[[tax_feat_col]]
tax_species[[tax_feat_col]] <- NULL

# Strip HMP2 taxonomic profile suffixes
colnames(tax_species) <- sub("(_P)?_profile$", "", colnames(tax_species))

cat("\n--- ID FORMAT CHECK ---\n")
cat("Taxa colnames (head):", head(colnames(tax_species), 3), "\n")
cat("Host-tx colnames (head):", head(colnames(host_raw), 3), "\n")

mgx_map <- sample_map %>% dplyr::filter(data_type == "metagenomics")
mgx_keep <- intersect(colnames(tax_species), mgx_map$External.ID)

if (length(mgx_keep) == 0) {
  cat("[INFO] External.ID didn't match — trying site_sub_coll\n")
  alt_map <- meta_raw %>%
    dplyr::filter(data_type == "metagenomics", !is.na(week_num)) %>%
    dplyr::select(site_sub_coll, Participant.ID, week_num) %>%
    dplyr::rename(subject_id = Participant.ID, External.ID = site_sub_coll) %>%
    dplyr::left_join(meta_visit_full %>% dplyr::select(subject_id, week_num, week_t0),
                     by = c("subject_id", "week_num")) %>%
    dplyr::filter(!is.na(week_t0))
  mgx_map  <- alt_map
  mgx_keep <- intersect(colnames(tax_species), mgx_map$External.ID)
}

mgx_map <- mgx_map[match(mgx_keep, mgx_map$External.ID), ]
cat("Taxa samples matched:", length(mgx_keep), "\n")
stopifnot(length(mgx_keep) > 0)

tax_mat <- as.matrix(tax_species[, mgx_keep, drop = FALSE])
tax_mat <- apply(tax_mat, 2, as.numeric)
rownames(tax_mat) <- rownames(tax_species)

colnames(tax_mat) <- build_id(mgx_map)
cat("Taxa matrix:", nrow(tax_mat), "taxa x", ncol(tax_mat), "samples\n")

# =====================================================================
# 4. HOST TRANSCRIPTOME — log-CPM with edgeR
# =====================================================================
host_feat_col <- names(host_raw)[1]
rownames(host_raw) <- host_raw[[host_feat_col]]
host_raw[[host_feat_col]] <- NULL

htx_map <- sample_map %>% dplyr::filter(data_type == "host_transcriptomics")
htx_keep <- intersect(colnames(host_raw), htx_map$External.ID)

if (length(htx_keep) == 0) {
  cat("[INFO] Host-tx External.ID didn't match — trying site_sub_coll\n")
  alt_htx <- meta_raw %>%
    dplyr::filter(data_type == "host_transcriptomics", !is.na(week_num)) %>%
    dplyr::select(site_sub_coll, Participant.ID, week_num) %>%
    dplyr::rename(subject_id = Participant.ID, External.ID = site_sub_coll) %>%
    dplyr::left_join(meta_visit_full %>% dplyr::select(subject_id, week_num, week_t0),
                     by = c("subject_id", "week_num")) %>%
    dplyr::filter(!is.na(week_t0))
  htx_map  <- alt_htx
  htx_keep <- intersect(colnames(host_raw), htx_map$External.ID)
}

htx_map <- htx_map[match(htx_keep, htx_map$External.ID), ]
cat("Host-tx samples matched:", length(htx_keep), "\n")

host_mat <- as.matrix(host_raw[, htx_keep, drop = FALSE])
host_mat <- host_mat[, colSums(host_mat) >= 4000, drop = FALSE]
htx_map  <- htx_map[match(colnames(host_mat), htx_map$External.ID), ]

n_subj_host <- length(unique(htx_map$subject_id))
k_subj_host <- ceiling(0.01 * n_subj_host)
count_ok_host <- apply(host_mat, 1, function(row) {
  length(unique(htx_map$subject_id[row > 100]))
})
host_mat <- host_mat[count_ok_host >= k_subj_host, , drop = FALSE]
cat(sprintf("Host k-over-A: kept %d genes (>100 counts in >=%d/%d subjects)\n",
            nrow(host_mat), k_subj_host, n_subj_host))

colnames(host_mat) <- build_id(htx_map)

# =====================================================================
# 5. MICROBIOME k-over-A (subject-level)
# =====================================================================
mb_subj_ids   <- sub("_.*", "", colnames(tax_mat))
n_subjects_mb <- length(unique(mb_subj_ids))
k_subj_mb     <- ceiling(0.01 * n_subjects_mb)

count_ok_mb <- apply(tax_mat, 1, function(row) {
  length(unique(mb_subj_ids[row > 0]))
})

tax_mat <- tax_mat[count_ok_mb >= k_subj_mb, , drop = FALSE]

cat(sprintf("Taxa k-over-A: kept %d taxa (>0 abundance in >=%d/%d subjects)\n",
            nrow(tax_mat), k_subj_mb, n_subjects_mb))

# =====================================================================
# 6. PER-TIMEPOINT NORMALIZATION
# =====================================================================
mb_bin <- tax_mat
mb_clr <- tax_mat
tx_log <- host_mat

mb_time <- as.numeric(sub(".*_", "", colnames(tax_mat)))
tx_time <- as.numeric(sub(".*_", "", colnames(host_mat)))
all_t   <- sort(unique(c(mb_time, tx_time)))

for (tt in all_t) {
  mb_idx <- which(mb_time == tt)
  if (length(mb_idx) > 0) {
    sub_mb <- tax_mat[, mb_idx, drop = FALSE]
    mb_bin[, mb_idx] <- ifelse(sub_mb > 0, 1, 0)
    mb_clr[, mb_idx] <- apply(sub_mb, 2, function(x) log(x + 1e-6) - mean(log(x + 1e-6)))
  }
  tx_idx <- which(tx_time == tt)
  if (length(tx_idx) > 0) {
    sub_tx <- host_mat[, tx_idx, drop = FALSE]
    if (ncol(sub_tx) >= 2) {
      y <- edgeR::calcNormFactors(edgeR::DGEList(counts = sub_tx))
      tx_log[, tx_idx] <- edgeR::cpm(y, normalized.lib.sizes = TRUE, log = TRUE)
    } else {
      tx_log[, tx_idx] <- log2(sub_tx / max(sum(sub_tx), 1) * 1e6 + 1)
    }
  }
}

# =====================================================================
# 7. HELPERS
# =====================================================================
calc_between_subj_var_mat <- function(mat, max_t) {
  col_times <- as.numeric(sub(".*_", "", colnames(mat)))
  m <- mat[, col_times <= max_t, drop = FALSE]
  if (ncol(m) == 0) return(setNames(rep(NA_real_, nrow(mat)), rownames(mat)))
  ids <- sub("_.*", "", colnames(m))
  apply(m, 1, function(x) {
    sm <- tapply(x, ids, function(v) if (sum(!is.na(v)) >= 1) mean(v, na.rm = TRUE) else NA)
    var(sm, na.rm = TRUE)
  })
}

get_long <- function(mat) {
  as.data.frame(t(mat)) |>
    tibble::rownames_to_column("col_id") |>
    tidyr::separate(col_id, into = c("subject_id", "week_t0"),
                    sep = "_", remove = TRUE) |>
    dplyr::mutate(subject_id = as.character(subject_id),
                  week_t0    = as.numeric(week_t0))
}

# =====================================================================
# 8. MEFISTO + BSV FEATURE SELECTION
# =====================================================================
reticulate::py_require("h5py")
reticulate::py_require("mofapy2")
reticulate::py_run_string("
import h5py
_h5py_original_create_dataset = h5py.Group.create_dataset
")

run_mefisto_select <- function(mb_clr_lm, tx_lm, sample_ids, lm_name) {
  times     <- as.numeric(regmatches(sample_ids, regexpr("[^_]+$", sample_ids)))
  clean_ids <- paste0("s", seq_along(sample_ids))
  
  mb_m <- mb_clr_lm[, sample_ids, drop = FALSE]
  tx_m <- tx_lm[,    sample_ids, drop = FALSE]
  
  taxa_map <- setNames(rownames(mb_m), paste0("taxa_", seq_len(nrow(mb_m))))
  gene_map <- setNames(rownames(tx_m), paste0("gene_", seq_len(nrow(tx_m))))
  rownames(mb_m) <- names(taxa_map); rownames(tx_m) <- names(gene_map)
  colnames(mb_m) <- clean_ids; colnames(tx_m) <- clean_ids
  
  mofa_obj <- MOFA2::create_mofa(list(microbiome = mb_m, transcriptome = tx_m))
  mofa_obj <- MOFA2::set_covariates(mofa_obj,
                                    covariates = data.frame(sample = clean_ids,
                                                            covariate = "time",
                                                            value = times))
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
  
  largest_remainder <- function(r2v, budget = 200) {
    w <- sqrt(pmax(r2v, 0)); if (sum(w) == 0) return(rep(0L, length(r2v)))
    e <- w / sum(w) * budget; f <- floor(e); r <- e - f
    f[order(r, decreasing = TRUE)[seq_len(budget - sum(f))]] <-
      f[order(r, decreasing = TRUE)[seq_len(budget - sum(f))]] + 1L
    as.integer(f)
  }
  s_mb <- largest_remainder(r2_mb); s_tx <- largest_remainder(r2_tx)
  
  pick <- function(L, slots, r2v, budget = 200) {
    facs <- sort(unique(L$factor)); sel <- character(0)
    for (k in seq_along(facs)) {
      if (slots[k] <= 0) next
      sel <- unique(c(sel,
                      L %>% dplyr::filter(factor == facs[k]) %>%
                        dplyr::slice_max(abs(value), n = slots[k], with_ties = FALSE) %>%
                        dplyr::pull(feature) %>% as.character()))
    }
    if (length(sel) < budget) {
      bf <- facs[which.max(r2v)]
      pool <- L %>% dplyr::filter(factor == bf, !feature %in% sel) %>%
        dplyr::arrange(desc(abs(value))) %>% dplyr::pull(feature) %>% as.character()
      sel <- unique(c(sel, head(pool, budget - length(sel))))
    }
    head(sel, budget)
  }
  
  list(taxa = pick(L_mb, s_mb, r2_mb), genes = pick(L_tx, s_tx, r2_tx))
}

bsv_topup <- function(mef_taxa, mef_genes, mb_vars, tx_vars, budget = 400) {
  st <- unique(mef_taxa)
  ft <- names(sort(mb_vars[setdiff(names(mb_vars[!is.na(mb_vars)]), st)],
                   decreasing = TRUE))[seq_len(max(0, budget - length(st)))]
  sg <- unique(mef_genes)
  fg <- names(sort(tx_vars[setdiff(names(tx_vars[!is.na(tx_vars)]), sg)],
                   decreasing = TRUE))[seq_len(max(0, budget - length(sg)))]
  list(taxa  = head(unique(c(st, ft)), budget),
       genes = head(unique(c(sg, fg)), budget))
}

# =====================================================================
# 9. LANDMARK LOOP
# =====================================================================
LMs          <- c(8, 16, 24, 32)
SLOPE_WINDOW <- 8
clin_vars_all <- intersect(c(numericcov, categoricalcov), names(meta_visit))

# data_reduced uses the STRICT remission cohort (for survival modeling)
data_reduced <- meta_visit %>%
  dplyr::select(subject_id, week_t0, diagnosis,
                all_of(intersect(static_vars, names(meta_visit))),
                all_of(clin_vars_all)) %>%
  dplyr::distinct() %>%
  dplyr::left_join(subj_surv, by = "subject_id")

surv_vars <- c("flare_event", "flare_time")

lm_locf_sets          <- vector("list", length(LMs))
lm_slope_sets         <- vector("list", length(LMs))
lm_feature_selections <- vector("list", length(LMs))
names(lm_locf_sets) <- names(lm_slope_sets) <-
  names(lm_feature_selections) <- paste0("LM_", LMs)
lm_errors <- character(0)

cat("\n=== LANDMARK LOOP ===\n")

for (i in seq_along(LMs)) {
  tt <- LMs[i]; lm_name <- paste0("LM_", tt)
  cat("\n", lm_name, "\n")
  
  # BSV and MEFISTO on FULL cohort omics (uses all subjects with omics
  # in the landmark window, not just the remission cohort)
  mb_vars_lm <- calc_between_subj_var_mat(mb_clr, tt)
  tx_vars_lm <- calc_between_subj_var_mat(tx_log, tt)
  
  ct_mb <- as.numeric(sub(".*_", "", colnames(mb_clr)))
  ct_tx <- as.numeric(sub(".*_", "", colnames(tx_log)))
  paired <- intersect(colnames(mb_clr)[ct_mb <= tt],
                      colnames(tx_log)[ct_tx <= tt])
  
  mef_taxa <- character(0); mef_genes <- character(0)
  if (length(paired) >= 3) {
    cat("  MEFISTO on", length(paired), "paired samples...\n")
    mr <- run_mefisto_select(mb_clr, tx_log, paired, lm_name)
    if (!is.null(mr)) { mef_taxa <- mr$taxa; mef_genes <- mr$genes }
  } else {
    msg <- paste0("[WARN] ", lm_name, ": only ", length(paired), " paired samples — BSV only.")
    message(msg); lm_errors <- c(lm_errors, msg)
  }
  
  feats <- bsv_topup(mef_taxa, mef_genes, mb_vars_lm, tx_vars_lm, budget = 400)
  cat(sprintf("  Final | taxa: %d (MEFISTO: %d) | genes: %d (MEFISTO: %d)\n",
              length(feats$taxa), length(mef_taxa),
              length(feats$genes), length(mef_genes)))
  lm_feature_selections[[lm_name]] <- c(feats, list(clin = clin_vars_all))
  
  mb_lm_bin <- mb_bin[feats$taxa, , drop = FALSE]
  mb_lm_clr <- mb_clr[feats$taxa, , drop = FALSE]
  tx_lm_m   <- tx_log[feats$genes, , drop = FALSE]
  rownames(mb_lm_bin) <- make.names(rownames(mb_lm_bin), unique = TRUE)
  rownames(mb_lm_clr) <- paste0(make.names(rownames(mb_lm_clr), unique = TRUE), "_clr")
  rownames(tx_lm_m)   <- make.names(rownames(tx_lm_m), unique = TRUE)
  
  merged_lm <- data_reduced %>%
    dplyr::full_join(get_long(tx_lm_m),   by = c("subject_id", "week_t0")) %>%
    dplyr::full_join(get_long(mb_lm_bin), by = c("subject_id", "week_t0")) %>%
    dplyr::full_join(get_long(mb_lm_clr), by = c("subject_id", "week_t0"))
  
  merged_lm <- merged_lm %>%
    dplyr::group_by(subject_id) %>%
    tidyr::fill(all_of(intersect(c(static_vars, surv_vars), names(merged_lm))),
                .direction = "downup") %>%
    dplyr::ungroup()
  
  suppressWarnings({
    merged_lm <- merged_lm %>%
      mutate(across(intersect(names(.), numericcov),     as.numeric),
             across(intersect(names(.), categoricalcov), as.factor))
  })
  
  micro_bin_vars_lm  <- rownames(mb_lm_bin)
  micro_clr_vars_lm  <- rownames(mb_lm_clr)
  omics_locf_vars_lm <- intersect(names(merged_lm),
                                  c(rownames(tx_lm_m), micro_bin_vars_lm))
  all_numeric_lm     <- names(merged_lm)[vapply(merged_lm, is.numeric, logical(1))]
  exclude_cols       <- c("week_t0", "week_num", "flare_time", "flare_event")
  cat_lm             <- intersect(categoricalcov, names(merged_lm))
  slope_targets_lm   <- setdiff(all_numeric_lm, c(exclude_cols, micro_bin_vars_lm))
  clin_num_vars_lm   <- setdiff(setdiff(all_numeric_lm, exclude_cols),
                                c(omics_locf_vars_lm, micro_clr_vars_lm))
  
  # At-risk filter: subjects in remission cohort whose recurrence (if any)
  # is strictly after the landmark. Non-remission subjects dropped here
  # because they have NA flare_time from the data_reduced left_join.
  history <- merged_lm %>%
    dplyr::filter(week_t0 <= tt, !is.na(flare_time), flare_time > tt) %>%
    dplyr::arrange(subject_id, week_t0)
  
  cat("  At-risk subjects at LM:", length(unique(history$subject_id)), "\n")
  
  clin_snap <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::filter(week_t0 >= (tt - SLOPE_WINDOW)) %>%
    tidyr::fill(all_of(clin_num_vars_lm), .direction = "down") %>%
    tidyr::fill(all_of(cat_lm),           .direction = "down") %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::select(subject_id,
                  all_of(setdiff(clin_num_vars_lm, c(static_vars, surv_vars))),
                  all_of(setdiff(cat_lm,           static_vars)))
  
  omics_snap <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::filter(if_any(any_of(omics_locf_vars_lm), ~ !is.na(.))) %>%
    tidyr::fill(all_of(omics_locf_vars_lm), .direction = "down") %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::mutate(weeks_since_omics = tt - week_t0) %>%
    dplyr::select(subject_id, weeks_since_omics, all_of(omics_locf_vars_lm))
  
  base_subs <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::select(subject_id,
                  all_of(intersect(static_vars, names(history))),
                  flare_event, flare_time)
  
  locf_df <- base_subs %>%
    dplyr::left_join(clin_snap,  by = "subject_id") %>%
    dplyr::left_join(omics_snap, by = "subject_id") %>%
    dplyr::mutate(landmark_week      = tt,
                  time_from_landmark = flare_time - tt)
  
  lm_locf_sets[[lm_name]] <- locf_df
  cat("  LOCF subjects:", nrow(locf_df),
      "| events:", sum(locf_df$flare_event),
      "| censored:", sum(!locf_df$flare_event), "\n")
  
  slopes_df <- history %>%
    dplyr::group_by(subject_id) %>%
    dplyr::summarise(across(all_of(slope_targets_lm), function(vals) {
      times <- week_t0; idx <- times >= (tt - SLOPE_WINDOW)
      v <- vals[idx]; t <- times[idx]; ok <- !is.na(v) & !is.na(t)
      if (sum(ok) >= 2) tryCatch(coef(lm(v[ok] ~ t[ok]))[2],
                                 error = function(e) NA_real_) else NA_real_
    }), .groups = "drop") %>%
    dplyr::rename_with(~ paste0(., "_slope"), .cols = all_of(slope_targets_lm))
  
  lm_slope_sets[[lm_name]] <- locf_df %>%
    dplyr::left_join(slopes_df, by = "subject_id")
  cat("  Slope subjects:", nrow(lm_slope_sets[[lm_name]]), "\n")
}

# =====================================================================
# 10. SUMMARY + SAVE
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

saveRDS(lm_feature_selections, "ibd_lm_feature_selections.rds")
saveRDS(lm_locf_sets,          "ibd_lm_locf_sets.rds")
saveRDS(lm_slope_sets,         "ibd_lm_slope_sets.rds")

# For the tree script: use rpart with method = "exp" and
# Surv(time_from_landmark, flare_event) ~ .