## ---- Packages -------------------------------------------------------------
library(dplyr)
library(tidyr)
library(tibble)
library(gt)

## ---- Define variables to show in Table 1 ----------------------------------
# From previous code:
#   keep_clin_vars          (15 clinical vars, including ecmo/on_antifungal/dialysis)
#   microbiome_reduced      (20 taxa, CLR-transformed)
#   transcriptome_reduced   (25 genes after hybrid selection + variance)

# 1) Clinical: use all reduced clinical variables,
#    but drop IDs, time, outcomes, and demographics (handled separately)
clin_vars_show <- setdiff(
  keep_clin_vars,
  c(
    "subject_id",
    "post_intub_daynum",
    "outcome_60dayextub",
    "outcome_dead_or_alive",
    "outcome_60daydeath",
    "intub_to_event",
    "age",
    "sex",
    "ethnicity"
  )
)

# Binary ever/never variables (Y/N style), handled like ECMO
clin_binary_ever <- c("ecmo", "on_antifungal", "dialysis")

# Continuous clinical variables (exclude ECMO, on_antifungal, dialysis)
clin_vars_cont <- setdiff(clin_vars_show, clin_binary_ever)

# 2) Host transcriptome: all 25 reduced genes (sanitized names)
host_genes_show <- rownames(transcriptome_reduced)

# 3) Microbiome: all 20 taxa kept in the reduced matrix (sanitized names)
mb_taxa_show <- rownames(microbiome_reduced)

# make sure time is numeric
merged_all$post_intub_daynum <- as.numeric(merged_all$post_intub_daynum)

# only keep variables that actually exist in merged_all
clin_use <- intersect(clin_vars_cont, names(merged_all))
host_use <- intersect(host_genes_show, names(merged_all))
mb_use   <- intersect(mb_taxa_show,  names(merged_all))

## ---- Build subj_all2: one row per subject, 60-day averages ----------------
subj_all2 <- merged_all %>%
  dplyr::filter(post_intub_daynum <= 60) %>%      # restrict to ≤60 days
  dplyr::arrange(subject_id, post_intub_daynum) %>%
  dplyr::group_by(subject_id) %>%
  dplyr::summarise(
    # subject-level info (temporary outcome; will overwrite from baseclin2)
    outcome_60daydeath = dplyr::first(outcome_60daydeath),
    age                 = dplyr::first(age),
    sex                 = dplyr::first(sex),
    ethnicity           = dplyr::first(ethnicity),
    
    # ECMO: ever on ECMO within 60 days (merged_all$ecmo coded as "Y"/"N")
    ecmo = {
      x <- as.character(ecmo)
      x <- x[!is.na(x)]
      if (!length(x)) {
        NA_character_
      } else {
        any_on <- any(x == "Y")
        ifelse(any_on, "Yes", "No")
      }
    },
    
    # Antifungal therapy: ever on antifungal within 60 days
    on_antifungal = {
      x <- as.character(on_antifungal)
      x <- x[!is.na(x)]
      if (!length(x)) {
        NA_character_
      } else {
        any_on <- any(x == "Y")
        ifelse(any_on, "Yes", "No")
      }
    },
    
    # Dialysis: ever on dialysis within 60 days
    dialysis = {
      x <- as.character(dialysis)
      x <- x[!is.na(x)]
      if (!length(x)) {
        NA_character_
      } else {
        any_on <- any(x == "Y")
        ifelse(any_on, "Yes", "No")
      }
    },
    
    # clinical continuous vars: 60-day mean per subject
    dplyr::across(
      dplyr::all_of(clin_use),
      ~ {
        x_num <- suppressWarnings(as.numeric(.x))
        if (all(is.na(x_num))) NA_real_ else mean(x_num, na.rm = TRUE)
      }
    ),
    
    # host genes: 60-day mean per subject
    dplyr::across(
      dplyr::all_of(host_use),
      ~ {
        x_num <- suppressWarnings(as.numeric(.x))
        if (all(is.na(x_num))) NA_real_ else mean(x_num, na.rm = TRUE)
      }
    ),
    
    # microbiome taxa: 60-day mean per subject
    dplyr::across(
      dplyr::all_of(mb_use),
      ~ {
        x_num <- suppressWarnings(as.numeric(.x))
        if (all(is.na(x_num))) NA_real_ else mean(x_num, na.rm = TRUE)
      }
    ),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    sex           = as.factor(sex),
    ethnicity     = as.factor(ethnicity),
    ecmo          = as.factor(ecmo),
    on_antifungal = as.factor(on_antifungal),
    dialysis      = as.factor(dialysis)
  )

## ---- Overwrite outcome_60daydeath from baseclin2 (truth for all 208) ------
# baseclin2 already has intub_to_event and outcome_dead_or_alive from your earlier code
# ensure subject_id types match (character vs integer) inside the join

subj_all2 <- subj_all2 %>%
  dplyr::mutate(subject_id = as.character(subject_id)) %>%
  dplyr::select(-outcome_60daydeath) %>%
  dplyr::left_join(
    baseclin2 %>%
      dplyr::mutate(
        subject_id = as.character(subject_id),
        # define 60-day death at the subject level (same logic as in `data`)
        outcome_60daydeath_60 = ifelse(
          intub_to_event <= 60 & outcome_dead_or_alive == "Dead",
          1, 0
        )
      ) %>%
      dplyr::select(subject_id, outcome_60daydeath_60, which_wave),
    by = "subject_id"
  ) %>%
  dplyr::rename(outcome_60daydeath = outcome_60daydeath_60)

## ---- Rebuild clinical vars from long format (data_reduced), 60-day means --
# make sure time is numeric here too
data_reduced$post_intub_daynum <- as.numeric(data_reduced$post_intub_daynum)

clin_wide <- data_reduced %>%
  dplyr::filter(
    input_type %in% clin_vars_cont,   # only continuous vars here (no ECMO/antifungal/dialysis)
    post_intub_daynum <= 60
  ) %>%
  dplyr::group_by(subject_id, input_type) %>%
  dplyr::summarise(
    value = {
      v_num <- suppressWarnings(as.numeric(value))
      if (all(is.na(v_num))) NA_real_ else mean(v_num, na.rm = TRUE)
    },
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(
    id_cols    = subject_id,
    names_from = input_type,
    values_from = value
  )

# drop continuous vars that will be overwritten, then merge
subj_all2 <- subj_all2 %>%
  dplyr::select(-dplyr::any_of(clin_vars_cont)) %>%  # do NOT drop ecmo / on_antifungal / dialysis
  dplyr::left_join(clin_wide %>% mutate(subject_id = as.character(subject_id)),
                   by = "subject_id")

## ---- Define 60-day death vs alive -----------------------------------------
subj_all2 <- subj_all2 %>%
  dplyr::mutate(
    death60_flag = ifelse(outcome_60daydeath == 1, "Death_60d", "Alive_60d")
  )

n_total   <- nrow(subj_all2)
n_death60 <- sum(subj_all2$death60_flag == "Death_60d", na.rm = TRUE)
n_alive60 <- sum(subj_all2$death60_flag == "Alive_60d", na.rm = TRUE)

## ---- Helper functions to force a specific category (Consistency Fix) --------
summ_num <- function(x, dec = 2) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]
  if (!length(x)) return("NA")
  m  <- median(x)
  q1 <- quantile(x, 0.25)
  q3 <- quantile(x, 0.75)
  fmt <- paste0("%.", dec, "f (%.", dec, "f–%.", dec, "f)")
  sprintf(fmt, m, q1, q3)
}

summ_cat <- function(x, total_n) {
  x <- as.character(x)
  x[is.na(x)] <- "Missing"
  tab <- table(x)
  if (!length(tab)) return("NA")
  lev <- names(tab)[which.max(tab)]
  n   <- as.integer(tab[lev])
  sprintf("%s: %d (%.1f%%)", lev, n, 100 * n / total_n)
}

summ_cat_group <- function(x, grp, grp_label) {
  idx <- grp == grp_label
  xg  <- as.character(x[idx])
  xg[is.na(xg)] <- "Missing"
  if (!length(xg)) return("NA")
  tab <- table(xg)
  lev <- names(tab)[which.max(tab)]
  n   <- as.integer(tab[lev])
  sprintf("%s: %d (%.1f%%)", lev, n, 100 * n / sum(idx, na.rm = TRUE))
}
summ_cat_force <- function(x, total_n, target_label) {
  x <- as.character(x)
  n <- sum(x == target_label, na.rm = TRUE)
  sprintf("%s: %d (%.1f%%)", target_label, n, 100 * n / total_n)
}

summ_cat_group_force <- function(x, grp, grp_label, target_label) {
  idx <- grp == grp_label
  xg  <- as.character(x[idx])
  n   <- sum(xg == target_label, na.rm = TRUE)
  total_grp <- sum(idx, na.rm = TRUE)
  sprintf("%s: %d (%.1f%%)", target_label, n, 100 * n / total_grp)
}

## ---- 3) Demographic rows --------------------------------------------------
rows_demo <- bind_rows(
  tibble(
    category = "Demographics",
    variable = "Age (years)",
    overall  = summ_num(subj_all2$age, dec = 1),
    death    = summ_num(subj_all2$age[subj_all2$death60_flag == "Death_60d"], dec = 1),
    alive    = summ_num(subj_all2$age[subj_all2$death60_flag == "Alive_60d"], dec = 1)
  ),
  tibble(
    category = "Demographics",
    variable = "Sex",
    # Force "M" (Male) or "F" depending on what you prefer. Assuming "M" based on table.
    overall  = summ_cat_force(subj_all2$sex, n_total, "M"),
    death    = summ_cat_group_force(subj_all2$sex, subj_all2$death60_flag, "Death_60d", "M"),
    alive    = summ_cat_group_force(subj_all2$sex, subj_all2$death60_flag, "Alive_60d", "M")
  ),
  tibble(
    category = "Demographics",
    variable = "Ethnicity",
    # Force "Not Hispanic or Latino" (since it's the majority)
    overall  = summ_cat_force(subj_all2$ethnicity, n_total, "Not Hispanic or Latino"),
    death    = summ_cat_group_force(subj_all2$ethnicity, subj_all2$death60_flag, "Death_60d", "Not Hispanic or Latino"),
    alive    = summ_cat_group_force(subj_all2$ethnicity, subj_all2$death60_flag, "Alive_60d", "Not Hispanic or Latino")
  ),
  tibble(
    category = "Demographics",
    variable = "COVID-19 Wave",
    # Force "First" to appear in ALL columns
    overall  = summ_cat_force(subj_all2$which_wave, n_total, "First"),
    death    = summ_cat_group_force(subj_all2$which_wave, subj_all2$death60_flag, "Death_60d", "First"),
    alive    = summ_cat_group_force(subj_all2$which_wave, subj_all2$death60_flag, "Alive_60d", "First")
  )
)

## ---- 4) Clinical rows (60-day averages) -----------------------------------
# continuous clinical variables
rows_clin_cont <- lapply(clin_vars_cont, function(vv) {
  tibble(
    category = "Clinical (60-day average)",
    variable = vv,
    overall  = summ_num(subj_all2[[vv]]),
    death    = summ_num(subj_all2[[vv]][subj_all2$death60_flag == "Death_60d"]),
    alive    = summ_num(subj_all2[[vv]][subj_all2$death60_flag == "Alive_60d"])
  )
}) |> bind_rows()

# ECMO as categorical (ever vs never within 60 days)
rows_clin_ecmo <- tibble(
  category = "Clinical (60-day average)",
  variable = "ECMO (ever on support ≤60d)",
  overall  = summ_cat(subj_all2$ecmo, n_total),
  death    = summ_cat_group(subj_all2$ecmo, subj_all2$death60_flag, "Death_60d"),
  alive    = summ_cat_group(subj_all2$ecmo, subj_all2$death60_flag, "Alive_60d")
)

# Antifungal therapy as categorical (ever vs never within 60 days)
rows_clin_antifungal <- tibble(
  category = "Clinical (60-day average)",
  variable = "Antifungal therapy (ever ≤60d)",
  overall  = summ_cat(subj_all2$on_antifungal, n_total),
  death    = summ_cat_group(subj_all2$on_antifungal, subj_all2$death60_flag, "Death_60d"),
  alive    = summ_cat_group(subj_all2$on_antifungal, subj_all2$death60_flag, "Alive_60d")
)

# Dialysis as categorical (ever vs never within 60 days)
rows_clin_dialysis <- tibble(
  category = "Clinical (60-day average)",
  variable = "Dialysis (ever ≤60d)",
  overall  = summ_cat(subj_all2$dialysis, n_total),
  death    = summ_cat_group(subj_all2$dialysis, subj_all2$death60_flag, "Death_60d"),
  alive    = summ_cat_group(subj_all2$dialysis, subj_all2$death60_flag, "Alive_60d")
)

rows_clin <- bind_rows(
  rows_clin_cont,
  rows_clin_ecmo,
  rows_clin_antifungal,
  rows_clin_dialysis
)

## ---- 5) Host transcriptome rows (60-day averages) -------------------------
rows_host <- lapply(host_genes_show, function(g) {
  tibble(
    category = "Host transcriptome (60-day average)",
    variable = g,
    overall  = summ_num(subj_all2[[g]]),
    death    = summ_num(subj_all2[[g]][subj_all2$death60_flag == "Death_60d"]),
    alive    = summ_num(subj_all2[[g]][subj_all2$death60_flag == "Alive_60d"])
  )
}) |> bind_rows()

## ---- 6) Microbiome rows (60-day averages) ---------------------------------
rows_mb <- lapply(mb_taxa_show, function(tx) {
  tibble(
    category = "Lower-airway microbiome (CLR, 60-day average)",
    variable = tx,
    overall  = summ_num(subj_all2[[tx]]),
    death    = summ_num(subj_all2[[tx]][subj_all2$death60_flag == "Death_60d"]),
    alive    = summ_num(subj_all2[[tx]][subj_all2$death60_flag == "Alive_60d"])
  )
}) |> bind_rows()

## ---- 7) Combine into a single cohort table --------------------------------
cohort_tbl <- bind_rows(
  tibble(
    category = "Sample size",
    variable = "Total n",
    overall  = as.character(n_total),
    death    = as.character(n_death60),
    alive    = as.character(n_alive60)
  ),
  rows_demo,
  rows_clin,
  rows_host,
  rows_mb
)

## ---- 8) Render gt table ---------------------------------------------------
gt_tbl <- cohort_tbl %>%
  gt(groupname_col = "category") %>%
  tab_header(
    title = md(sprintf("**Table 1. Cohort, 60-day averaged clinical variables, and omics features (n = %d)**", n_total)),
    subtitle = md(sprintf("Defined by 60-day mortality status: death by 60 days (n = %d), alive at 60 days (n = %d)", n_death60, n_alive60))
  ) %>%
  cols_label(
    variable = "Variable",
    overall  = "Overall",
    death    = "Death ≤60 days",
    alive    = "Alive at 60 days"
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_column_labels(everything())
  ) %>%
  tab_options(
    table.font.size     = 12,
    data_row.padding    = px(3),
    row_group.as_column = TRUE
  ) %>%
  tab_source_note(
    md("*Continuous variables shown as median (IQR) of per-subject 60-day averages; categorical variables (sex, ethnicity, ECMO, antifungal therapy, dialysis) shown as counts (percent); transcriptome and microbiome entries are per-subject 60-day aggregates across samples ≤60 days, stratified by 60-day mortality.*")
  )

gt_tbl

gtsave(
  data = gt_tbl,
  filename = "Reduced_cohort_table_60daydeath.png",
  path = getwd()
)
