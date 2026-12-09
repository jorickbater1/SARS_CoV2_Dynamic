# Quick checks on the in-sample trees. Run after 01.

suppressPackageStartupMessages({
  library(survival); library(rpart); library(dplyr); library(tidyr)
})

need <- c("baseclin", "baseclin2", "data_reduced", "common_samples", "lm_locf_sets",
          "get_model_df", "get_pools", "fit_core_models", "resolve_staged", "leaf_of",
          "node_risk_table", "risk_from_leaf", "logrank_per_df", "calc_idi",
          "split_vars_of_fit", "is_omics_var", "recode_clin_value", "save_out",
          "locf_trees_clinonly4", "locf_trees_clin_omics4", "locf_trees_clin_omics",
          "slope_trees_clinonly4", "slope_trees_clin_omics4", "slope_trees_clin_omics")
miss <- need[!vapply(need, exists, logical(1))]
if (length(miss)) stop("Run v18, v14 and 01 first. Missing: ", paste(miss, collapse = ", "))

# Optional inputs (set before sourcing if available)
if (!exists("SULAIMAN_IDS"))       SULAIMAN_IDS       <- NULL   # character vector of subject ids
if (!exists("SULAIMAN_LAST_DATE")) SULAIMAN_LAST_DATE <- NA     # e.g. "2020-06-30"
VAP_MIN_DAY <- 3     # culture positive on or after day 3 after intubation (>= 48 h)

E_notes <- character(0)
enote <- function(...) E_notes <<- c(E_notes, paste0(...))

LM_NAMES <- names(lm_locf_sets)
lm_day   <- function(nm) as.integer(sub("LM_", "", nm))
MODES    <- c("LOCF", "SLOPE")

trees_for <- function(mode) {
  if (mode == "LOCF")
    list(clinonly4 = locf_trees_clinonly4, parallel = locf_trees_clin_omics4,
         staged = lapply(locf_trees_clin_omics, resolve_staged))
  else
    list(clinonly4 = slope_trees_clinonly4, parallel = slope_trees_clin_omics4,
         staged = lapply(slope_trees_clin_omics, resolve_staged))
}
leaves_for <- function(f, d) if (length(f$where) == nrow(d)) f$where else leaf_of(f, d)
drop_ids   <- function(d) d[, setdiff(names(d), c("subject_id", "post_intub_daynum")), drop = FALSE]

# In sample metrics for a list of fits on data d (rows aligned)
insample <- function(d, fits, label = list()) {
  time <- d$intub_to_event; st <- d$outcome_60daydeath
  ref  <- fits[[REF_MODEL]]
  if (is.null(ref)) return(NULL)
  lr_ref <- leaves_for(ref, d)
  p_ref  <- risk_from_leaf(lr_ref, node_risk_table(ref, time, st, lr_ref))
  do.call(rbind, lapply(names(fits), function(m) {
    f <- fits[[m]]; if (is.null(f) || is.null(f$frame)) return(NULL)
    lf <- leaves_for(f, d)
    p  <- risk_from_leaf(lf, node_risk_table(f, time, st, lf))
    sv <- split_vars_of_fit(f)
    data.frame(label, model = m, n = nrow(d), events = sum(st),
               n_leaves = length(unique(lf)),
               lr_chisq_per_df = unname(logrank_per_df(time, st, lf)[["chisq_per_df"]]),
               idi_vs_ref = if (m == REF_MODEL) NA_real_ else calc_idi(p_ref, p, st),
               split_vars = paste(sv, collapse = " > "),
               n_omics_splits = sum(is_omics_var(sv)), stringsAsFactors = FALSE)
  }))
}

# Baseline outcome information for every subject
B <- baseclin
B$subject_id   <- as.character(B$subject_id)
B$t_raw        <- pmax(B$outcome_hospital_los - B$admit_to_intubation, 0)
B$dead_hosp    <- B$outcome_dead_or_alive == "Dead"
B$disch_loc    <- if ("outcome_discharge_location" %in% names(B)) as.character(B$outcome_discharge_location) else NA
B$hospice      <- grepl("hospice", tolower(B$disch_loc))
B$vent_days    <- if ("outcome_vent_days" %in% names(B)) suppressWarnings(as.numeric(B$outcome_vent_days)) else NA
B$analytic     <- B$subject_id %in% as.character(baseclin2$subject_id)
Ba <- B[B$analytic, ]

# ------------------------------------------------------------------------------
# E1. OUTCOME AND CENSORING INVENTORY
# ------------------------------------------------------------------------------
message("\n=== E1: outcome and censoring inventory ===")
Ba$group <- dplyr::case_when(
  Ba$dead_hosp & Ba$t_raw <= 60                ~ "died in hospital by day 60",
  Ba$dead_hosp & Ba$t_raw >  60                ~ "died in hospital after day 60",
  !Ba$dead_hosp & Ba$t_raw <  60 & Ba$hospice  ~ "discharged to hospice before day 60",
  !Ba$dead_hosp & Ba$t_raw <  60               ~ "discharged alive before day 60",
  TRUE                                         ~ "alive in hospital at day 60")
E1a <- Ba %>% dplyr::count(group, name = "n") %>% dplyr::mutate(pct = round(100 * n / sum(n), 1))
save_out(E1a, "E1_outcome_groups.csv", "R1 (5); R2 estimand",
         "Analytic cohort by in hospital outcome relative to day 60")
E1b <- Ba %>% dplyr::filter(!dead_hosp, t_raw < 60) %>%
  dplyr::count(discharge_location = disch_loc, name = "n") %>% dplyr::arrange(dplyr::desc(n))
save_out(E1b, "E1_discharge_locations.csv", "R1 (5); R2 estimand",
         "Discharge locations of patients discharged alive before day 60")
if ("outcome_60dayextub" %in% names(Ba)) {
  E1c <- Ba %>% dplyr::count(extubated_by_60 = outcome_60dayextub, group, name = "n")
  save_out(E1c, "E1_extubation_by_outcome.csv", "R1 (5)",
           "Extubation by day 60 (baseline flag) by outcome group")
}
vital_cols <- grep("dead|death|vital|mortal|follow|alive", names(baseclin), value = TRUE, ignore.case = TRUE)
enote("Analytic cohort: ", nrow(Ba), " patients; died in hospital by day 60: ",
      sum(Ba$group == "died in hospital by day 60"), " (manuscript states 71).")
enote("Outcome related columns in baseline file: ", paste(vital_cols, collapse = ", "),
      ". outcome_dead_or_alive is status at hospital discharge; no column records vital status after discharge.")
enote("Discharged alive before day 60: ", sum(grepl("^discharged", Ba$group)),
      " (to hospice: ", sum(Ba$group == "discharged to hospice before day 60"), "). ",
      "These are censored at discharge in the published analysis.")

# ------------------------------------------------------------------------------
# E2. OUTCOME DEFINITION SENSITIVITY
#   A  published: discharge censored at discharge (KM)
#   B  discharged alive assumed alive at day 60; hospice discharge counted as death
#   C  competing risks: discharge alive is a competing event (Aalen Johansen CIF,
#      Fine and Gray test across terminal nodes); hospice counted as death
# ------------------------------------------------------------------------------
message("\n=== E2: outcome definition sensitivity ===")
outcome_defs <- function(d) {
  info <- B[match(as.character(d$subject_id), B$subject_id), ]
  t0 <- d$intub_to_event; s0 <- d$outcome_60daydeath
  disch_alive <- s0 == 0 & t0 < 60 & !info$dead_hosp
  hosp <- disch_alive & info$hospice
  tB <- t0; sB <- s0
  tB[disch_alive & !hosp] <- 60
  sB[hosp] <- 1
  sC <- s0; sC[disch_alive & !hosp] <- 2; sC[hosp] <- 1
  list(A = list(time = t0, status = s0),
       B = list(time = tB, status = sB),
       C = list(time = t0, status = sC))
}

cif_death_at <- function(time, st, h = HORIZON) {
  if (!length(time) || !any(st == 1)) return(0)
  if (!any(st == 2)) return(km_risk_at(time, as.integer(st == 1), h))
  fs <- factor(st, levels = 0:2, labels = c("censor", "death", "discharge"))
  fit <- tryCatch(survfit(Surv(time, fs) ~ 1), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  s <- summary(fit, times = min(h, max(time)), extend = TRUE)
  j <- match("death", fit$states)
  if (is.na(j)) return(NA_real_)
  unname(tail(s$pstate[, j], 1))
}
fg_test <- function(time, st, leaf) {
  leaf <- factor(leaf)
  if (nlevels(droplevels(leaf)) < 2 || !any(st == 1)) return(c(chisq = 0, df = 0))
  dd <- data.frame(time = time, fs = factor(st, levels = 0:2, labels = c("censor", "death", "discharge")),
                   leaf = droplevels(leaf))
  out <- tryCatch({
    fg <- finegray(Surv(time, fs) ~ ., data = dd, etype = "death")
    # nodes without deaths give infinite coefficients; the score test is still valid
    cf <- suppressWarnings(coxph(Surv(fgstart, fgstop, fgstatus) ~ leaf, weights = fgwt, data = fg))
    c(chisq = unname(cf$score), df = length(coef(cf)))
  }, error = function(e) c(chisq = NA_real_, df = NA_real_))
  out
}

eval_def <- function(def, leaves_by_model, o) {
  time <- o$time; st <- o$status; ev <- as.integer(st == 1)
  risk_by_model <- lapply(leaves_by_model, function(lf) {
    lv <- sort(unique(lf))
    r <- vapply(lv, function(l) {
      ix <- lf == l
      if (def == "C") cif_death_at(time[ix], st[ix]) else km_risk_at(time[ix], st[ix])
    }, numeric(1))
    r[match(lf, lv)]
  })
  p_ref <- risk_by_model[[REF_MODEL]]
  do.call(rbind, lapply(names(leaves_by_model), function(m) {
    lf <- leaves_by_model[[m]]
    sep <- if (def == "C") fg_test(time, st, lf) else {
      x <- logrank_per_df(time, ev, lf); c(chisq = unname(x[["chisq"]]), df = unname(x[["df"]])) }
    data.frame(model = m, n = length(time), deaths = sum(st == 1), competing_discharges = sum(st == 2),
               separation_test = if (def == "C") "Fine-Gray score" else "log rank",
               chisq = sep[["chisq"]], df = sep[["df"]],
               chisq_per_df = if (isTRUE(sep[["df"]] > 0)) sep[["chisq"]] / sep[["df"]] else 0,
               idi_vs_ref = if (m == REF_MODEL) NA_real_ else calc_idi(p_ref, risk_by_model[[m]], ev),
               stringsAsFactors = FALSE)
  }))
}

E2 <- list()
for (mode in MODES) {
  tl <- trees_for(mode)
  for (nm in LM_NAMES) {
    d <- get_model_df(nm, mode, keep_id = TRUE)
    fits <- lapply(tl, `[[`, nm)
    fits <- fits[!vapply(fits, function(f) is.null(f) || is.null(f$frame), logical(1))]
    if (!REF_MODEL %in% names(fits)) next
    lvs <- lapply(fits, leaves_for, d = d)
    od <- outcome_defs(d)
    for (def in c("A", "B", "C"))
      E2[[length(E2) + 1]] <- cbind(landmark = nm, mode = mode, definition = def, trees = "published",
                                    eval_def(def, lvs, od[[def]]))
    # Refit under definition B (a different outcome, so the trees can change)
    dB <- d; dB$intub_to_event <- od$B$time; dB$outcome_60daydeath <- od$B$status
    fB <- fit_core_models(drop_ids(dB), get_pools(drop_ids(dB), nm, mode))
    fB <- fB[!vapply(fB, is.null, logical(1))]
    if (REF_MODEL %in% names(fB)) {
      res <- eval_def("B", lapply(fB, leaves_for, d = dB), od$B)
      res$split_vars <- vapply(res$model, function(m) paste(split_vars_of_fit(fB[[m]]), collapse = " > "), "")
      E2[[length(E2) + 1]] <- cbind(landmark = nm, mode = mode, definition = "B", trees = "refit", res)
    }
  }
}
E2 <- dplyr::bind_rows(E2)
E2$definition <- dplyr::recode(E2$definition,
                               A = "A published (discharge censored)",
                               B = "B discharged alive = alive at 60",
                               C = "C competing risk (discharge)")
save_out(E2, "E2_outcome_definition_sensitivity.csv", "R1 (5); R2 estimand",
         "Tier separation and IDI under three outcome definitions; published trees and trees refit under B")

# ------------------------------------------------------------------------------
# E3. RISK SET RESTRICTED TO VENTILATED PATIENTS
# ------------------------------------------------------------------------------
message("\n=== E3: ventilated at landmark risk set ===")
E3_agree <- list(); E3 <- list()
for (mode in MODES) for (nm in LM_NAMES) {
  tt <- lm_day(nm)
  d  <- get_model_df(nm, mode, keep_id = TRUE)
  v_daily <- as.character(d$on_ventilator) == "1"
  v_base  <- B$vent_days[match(as.character(d$subject_id), B$subject_id)] > tt
  if (mode == "LOCF")
    E3_agree[[length(E3_agree) + 1]] <- data.frame(
      landmark = nm, n_at_risk = nrow(d),
      vent_daily_yes = sum(v_daily, na.rm = TRUE), vent_daily_missing = sum(is.na(v_daily)),
      vent_days_gt_landmark = sum(v_base, na.rm = TRUE), vent_days_missing = sum(is.na(v_base)),
      both_yes = sum(v_daily & v_base, na.rm = TRUE),
      deaths_all = sum(d$outcome_60daydeath),
      deaths_vent_daily = sum(d$outcome_60daydeath[v_daily %in% TRUE]),
      deaths_vent_days = sum(d$outcome_60daydeath[v_base %in% TRUE]))
  sets <- list(all_hospitalized = rep(TRUE, nrow(d)),
               vent_daily_flag  = v_daily %in% TRUE,
               vent_days_gt_lm  = v_base %in% TRUE)
  for (s in names(sets)) {
    ds <- d[sets[[s]], , drop = FALSE]
    if (nrow(ds) < 20 || sum(ds$outcome_60daydeath) < 3) next
    fits <- fit_core_models(drop_ids(ds), get_pools(drop_ids(ds), nm, mode))
    res <- insample(ds, fits, list(landmark = nm, mode = mode, risk_set = s))
    if (!is.null(res)) E3[[length(E3) + 1]] <- res
  }
}
save_out(dplyr::bind_rows(E3_agree), "E3_ventilated_definitions.csv", "R1 (5); estimand",
         "Patients at risk who are ventilated at the landmark: daily flag vs baseline ventilator days")
save_out(dplyr::bind_rows(E3), "E3_ventilated_risk_set.csv", "R1 (5); estimand",
         "Trees refit on the ventilated risk set vs all hospitalized patients (in sample)")

# ------------------------------------------------------------------------------
# E4. INTERCURRENT INFECTION EVENTS (VAP PROXY)
#   VAP proxy: first positive sputum culture on or after day VAP_MIN_DAY.
# ------------------------------------------------------------------------------
message("\n=== E4: intercurrent infection events ===")
cult <- data_reduced %>%
  dplyr::filter(input_type %in% c("sputum_culture_pos", "blood_culture_pos")) %>%
  dplyr::mutate(subject_id = as.character(subject_id), pos = recode_clin_value(value)) %>%
  dplyr::filter(pos == 1, post_intub_daynum >= VAP_MIN_DAY) %>%
  dplyr::group_by(subject_id, input_type) %>%
  dplyr::summarise(first_day = min(post_intub_daynum), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = input_type, values_from = first_day)
if (!"sputum_culture_pos" %in% names(cult)) cult$sputum_culture_pos <- NA_real_
if (!"blood_culture_pos"  %in% names(cult)) cult$blood_culture_pos  <- NA_real_
vap_day <- setNames(cult$sputum_culture_pos, cult$subject_id)
bsi_day <- setNames(cult$blood_culture_pos,  cult$subject_id)

lm_days <- sort(vapply(LM_NAMES, lm_day, numeric(1)))
E4a <- do.call(rbind, lapply(LM_NAMES, function(nm) {
  tt <- lm_day(nm); nxt <- c(lm_days[lm_days > tt], Inf)[1]
  d  <- get_model_df(nm, "LOCF", keep_id = TRUE)
  vd <- unname(vap_day[as.character(d$subject_id)])
  bd <- unname(bsi_day[as.character(d$subject_id)])
  data.frame(landmark = nm, n_at_risk = nrow(d),
             vap_before_lm = sum(vd <= tt, na.rm = TRUE),
             vap_1_3_days_before = sum(vd > tt - 3 & vd <= tt, na.rm = TRUE),
             vap_4_7_days_before = sum(vd > tt - 7 & vd <= tt - 3, na.rm = TRUE),
             vap_before_next_lm  = sum(vd > tt & vd <= nxt, na.rm = TRUE),
             deaths_vap_before_next_lm = sum(d$outcome_60daydeath[which(vd > tt & vd <= nxt)]),
             bsi_before_lm = sum(bd <= tt, na.rm = TRUE),
             bsi_before_next_lm = sum(bd > tt & bd <= nxt, na.rm = TRUE))
}))
save_out(E4a, "E4_infection_event_counts.csv", "R3 intercurrent events",
         "VAP proxy (first positive sputum culture from day 3) and bloodstream infection relative to each landmark")

E4b <- list(); E4c <- list()
for (mode in MODES) {
  tl <- trees_for(mode)
  for (nm in LM_NAMES) {
    tt <- lm_day(nm)
    d  <- get_model_df(nm, mode, keep_id = TRUE)
    vd <- unname(vap_day[as.character(d$subject_id)])
    recent <- !is.na(vd) & vd <= tt & vd > tt - 7
    fits <- lapply(tl, `[[`, nm)
    fits <- fits[!vapply(fits, function(f) is.null(f) || is.null(f$frame), logical(1))]
    if (REF_MODEL %in% names(fits) && sum(recent) >= 5) {
      lvs <- lapply(fits, leaves_for, d = d)
      for (g in c(TRUE, FALSE)) {
        ix <- recent == g
        if (sum(ix) < 5 || sum(d$outcome_60daydeath[ix]) < 1) next
        time <- d$intub_to_event; st <- d$outcome_60daydeath
        p_ref <- risk_from_leaf(lvs[[REF_MODEL]], node_risk_table(fits[[REF_MODEL]], time, st, lvs[[REF_MODEL]]))
        for (m in names(fits)) {
          p <- risk_from_leaf(lvs[[m]], node_risk_table(fits[[m]], time, st, lvs[[m]]))
          E4b[[length(E4b) + 1]] <- data.frame(
            landmark = nm, mode = mode, model = m,
            subgroup = if (g) "VAP in prior 7 days" else "no VAP in prior 7 days",
            n = sum(ix), events = sum(st[ix]),
            lr_chisq_per_df = unname(logrank_per_df(time[ix], st[ix], lvs[[m]][ix])[["chisq_per_df"]]),
            idi_vs_ref = if (m == REF_MODEL) NA_real_ else calc_idi(p_ref[ix], p[ix], st[ix]))
        }
      }
    }
    # VAP timing as split candidates
    d$vap_recent7    <- as.integer(recent)
    d$days_since_vap <- ifelse(!is.na(vd) & vd <= tt, tt - vd, NA)
    pools <- get_pools(drop_ids(d), nm, mode)
    pools$clin <- unique(c(pools$clin, "vap_recent7", "days_since_vap"))
    pools$omic <- setdiff(pools$omic, c("vap_recent7", "days_since_vap"))
    fv <- fit_core_models(drop_ids(d), pools, which = c(REF_MODEL, "parallel"))
    res <- insample(d, fv, list(landmark = nm, mode = mode))
    if (!is.null(res)) {
      res$vap_split <- grepl("vap", res$split_vars)
      E4c[[length(E4c) + 1]] <- res
    }
  }
}
if (length(E4b)) save_out(dplyr::bind_rows(E4b), "E4_performance_by_vap.csv", "R3 intercurrent events",
                          "Published trees within patients with and without VAP in the 7 days before the landmark (exploratory)")
save_out(dplyr::bind_rows(E4c), "E4_vap_as_candidate.csv", "R3 intercurrent events",
         "Trees refit with recent VAP and days since VAP allowed as split candidates")
enote("VAP proxy = first positive sputum culture on or after day ", VAP_MIN_DAY,
      "; subjects with a VAP proxy event: ", sum(!is.na(vap_day[as.character(Ba$subject_id)])), ".")

# ------------------------------------------------------------------------------
# E5. OVERLAP WITH SULAIMAN 2021
# ------------------------------------------------------------------------------
message("\n=== E5: overlap with Sulaiman 2021 ===")
omics_subj <- unique(sub("_.*", "", common_samples))
first_samp <- tapply(as.numeric(sub(".*_", "", common_samples)), sub("_.*", "", common_samples), min)
Ba$has_omics  <- Ba$subject_id %in% omics_subj
Ba$first_omic <- unname(first_samp[Ba$subject_id])
Ba$intub_date <- suppressWarnings(as.Date(Ba$intubation_date))
cand <- Ba$has_omics & grepl("^(1|first|one|wave 1|w1)$", tolower(trimws(as.character(Ba$which_wave))))
if (!is.na(SULAIMAN_LAST_DATE)) cand <- cand & !is.na(Ba$intub_date) & Ba$intub_date <= as.Date(SULAIMAN_LAST_DATE)
E5 <- Ba %>%
  dplyr::group_by(wave = as.character(which_wave)) %>%
  dplyr::summarise(n_analytic = dplyr::n(), n_with_paired_omics = sum(has_omics),
                   n_first_sample_by_day7 = sum(first_omic <= 7, na.rm = TRUE),
                   deaths_by_60 = sum(dead_hosp & t_raw <= 60),
                   first_intubation = as.character(min(intub_date, na.rm = TRUE)),
                   last_intubation  = as.character(max(intub_date, na.rm = TRUE)), .groups = "drop")
save_out(E5, "E5_cohort_by_wave.csv", "R1 (4)", "Analytic cohort and omics availability by wave")
if (!is.null(SULAIMAN_IDS)) {
  ov <- intersect(as.character(SULAIMAN_IDS), Ba$subject_id[Ba$has_omics])
  enote("Overlap with Sulaiman 2021 (exact, from supplied ids): ", length(ov), " of ", sum(Ba$has_omics),
        " patients with paired omics.")
} else {
  enote("Overlap with Sulaiman 2021 (upper bound, wave 1 patients with paired omics",
        if (!is.na(SULAIMAN_LAST_DATE)) paste0(" intubated by ", SULAIMAN_LAST_DATE) else "", "): ",
        sum(cand), " of ", sum(Ba$has_omics), " patients with paired omics. Set SULAIMAN_IDS for an exact count.")
}

# ------------------------------------------------------------------------------
# E6. SOFA / APACHE II COMPONENTS (v18 coding)
# ------------------------------------------------------------------------------
message("\n=== E6: SOFA / APACHE II components ===")
if (exists("lm_locf_sets_sofa")) {
  comp <- c("sofa_resp", "sofa_coag", "sofa_liver", "sofa_cv", "sofa_renal", "sofa_cns")
  E6 <- do.call(rbind, lapply(names(lm_locf_sets_sofa), function(nm) {
    d <- as.data.frame(lm_locf_sets_sofa[[nm]])
    pct <- vapply(comp, function(cc) if (cc %in% names(d)) round(100 * mean(d[[cc]] > 0, na.rm = TRUE), 1) else NA_real_, numeric(1))
    data.frame(landmark = nm, n = nrow(d), t(setNames(pct, paste0("pct_", comp, "_gt0"))),
               mean_total_sofa = round(mean(d$total_sofa, na.rm = TRUE), 2),
               mean_total_apache2 = round(mean(d$total_apache2, na.rm = TRUE), 2),
               n_on_ventilator = sum(as.character(d$on_ventilator) == "1", na.rm = TRUE),
               n_dialysis = sum(as.character(d$dialysis) == "1", na.rm = TRUE),
               n_inotrope = sum(as.character(d$on_inotrope) == "1", na.rm = TRUE))
  }))
  save_out(E6, "E6_sofa_apache_components.csv", "R4 modified SOFA/APACHE; Table 2.2",
           "Share of patients scoring on each SOFA component and mean totals per landmark (v18 coding)")
  if (all(E6$n_dialysis == 0 & E6$n_inotrope == 0 & E6$n_on_ventilator == 0))
    enote("WARNING: dialysis, inotrope and ventilator all zero in the SOFA sets; the sets predate the v18 fix.")
  enote("SOFA modifications to state: CNS component fixed at 0 (no GCS); respiratory uses PaO2/FiO2 with ",
        "on_ventilator; cardiovascular uses pressor count, inotrope and MAP rather than vasopressor doses.")
} else enote("lm_locf_sets_sofa not found; E6 skipped.")

# ------------------------------------------------------------------------------
# E7. MANUSCRIPT TABLES FROM THE VALIDATION RUN
# ------------------------------------------------------------------------------
message("\n=== E7: validation tables ===")
fcv <- file.path(OUT_DIR, "D_cv_summary.csv"); fbt <- file.path(OUT_DIR, "D_boot_summary.csv")
fwv <- file.path(OUT_DIR, "D_wave_summary.csv"); fsl <- file.path(OUT_DIR, "D_selection_frequency.csv")
if (all(file.exists(c(fcv, fbt)))) {
  cv <- read.csv(fcv); bt <- read.csv(fbt); wv <- if (file.exists(fwv)) read.csv(fwv) else NULL
  spec_order <- c("LM_7", "LM_10", "LM_14", "LM_17", "LM_21", "LM_28", "LM_35", "LM_42",
                  "S07_14", "S14_21", "S07_14_21", "S07_21_dense", "S07_28", "S07_42")
  pick <- function(model, metric) {
    a <- bt %>% dplyr::filter(feat_mode == "bsv_apriori", mode == "LOCF", eval_lm == "all",
                              model == !!model, metric == !!metric) %>%
      dplyr::transmute(spec, apparent = round(apparent, 3), est_632 = round(est_632, 3))
    b <- cv %>% dplyr::filter(eval_set == "cv_pooled", feat_mode == "bsv_apriori", mode == "LOCF",
                              eval_lm == "all", model == !!model, metric == !!metric) %>%
      dplyr::transmute(spec, cv_pooled = sprintf("%.3f (%.3f, %.3f)", mean, lo, hi))
    x <- dplyr::full_join(a, b, by = "spec")
    if (!is.null(wv)) {
      wc <- grep("^test_", names(wv), value = TRUE)
      w <- wv %>% dplyr::filter(feat_mode == "bsv_apriori", mode == "LOCF", eval_lm == "all",
                                model == !!model, metric == !!metric) %>%
        dplyr::select(spec, dplyr::all_of(wc)) %>% dplyr::mutate(dplyr::across(dplyr::all_of(wc), ~ round(.x, 3)))
      x <- dplyr::left_join(x, w, by = "spec")
    }
    x$model <- model; x$metric <- metric
    x[order(match(x$spec, spec_order)), ]
  }
  E7 <- dplyr::bind_rows(pick("clinonly4", "cindex"), pick("clinonly4", "lr_tier"),
                         pick("parallel", "idi"), pick("parallel", "d_cindex"),
                         pick("staged", "idi"), pick("staged", "d_cindex"))
  save_out(E7, "E7_validation_table.csv", "R1 (3); R2 Majors 1 to 3; R3",
           "Manuscript table: apparent, .632 bootstrap, pooled CV (95% range across repeats), leave one wave out")
  if (file.exists(fsl)) {
    sl <- read.csv(fsl)
    E7b <- sl %>% dplyr::filter(scheme == "cv", feat_mode == "bsv_apriori", mode == "LOCF",
                                model == "parallel", is_omics) %>%
      dplyr::group_by(spec) %>% dplyr::slice_max(freq, n = 3, with_ties = FALSE) %>%
      dplyr::ungroup() %>% dplyr::select(spec, variable = var, cv_selection_freq = freq)
    E7b <- E7b[order(match(E7b$spec, spec_order), -E7b$cv_selection_freq), ]
    save_out(E7b, "E7_omics_selection_stability.csv", "R1 (2); R2 bootstrap stability",
             "Top three omics split variables per spec and share of CV refits selecting them")
  }
} else enote("Validation outputs not found in ", OUT_DIR, "; E7 skipped.")

# ------------------------------------------------------------------------------
writeLines(c("Facts for the response letter (03_quick_checks.R).", "", E_notes),
           file.path(OUT_DIR, "E0_notes.txt"))
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
message("\nDone. See ", OUT_DIR, "/E0_notes.txt and E*.csv")