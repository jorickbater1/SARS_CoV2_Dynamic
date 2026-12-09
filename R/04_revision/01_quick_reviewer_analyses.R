# Descriptive tables and helper functions for the reviewer analyses.
# Run after 01_preprocessing/03 and the tree fits.

suppressPackageStartupMessages({
  library(survival)
  library(rpart)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

# ------------------------------------------------------------------------------
# 0. CONFIG
# ------------------------------------------------------------------------------
OUT_DIR      <- "revision_out"
REF_MODEL    <- "clinonly4"   # clinical only reference for IDI (maxdepth 2)
CHAL_MODELS  <- c("parallel", "staged")   # integrated challengers
STALE_CAPS   <- c(14, 7)      # carry forward caps in days (R1 issue 1)
RECENT_DAYS  <- 7             # "recent" omics for recency groups
HORIZON      <- 60

# Run flags can be preset by a driver script (e.g. run_overnight.R)
if (!exists("RUN_A")) RUN_A <- TRUE
if (!exists("RUN_B")) RUN_B <- TRUE

# Module C. Leave RUN_CV = FALSE for now (overnight run).
# CV_SMOKE = TRUE runs a tiny version (1 repeat, 2 landmarks, 1 feature mode)
# to check the code path end to end in a few minutes.
if (!exists("RUN_CV"))   RUN_CV   <- FALSE
if (!exists("CV_SMOKE")) CV_SMOKE <- FALSE
CV_K                <- 5
CV_REPEATS          <- 10
CV_FEAT_MODES       <- c("bsv_apriori", "bsv_only")  # bsv_only = no Supp Table 8
CV_USE_MEFISTO      <- FALSE      # MEFISTO in fold: separate breakpoint run
CV_LANDMARKS        <- LMs        # from v17
CV_SEED             <- 42
CV_WORKERS          <- max(1, parallel::detectCores() - 1)

CK_DIR <- file.path(OUT_DIR, if (CV_SMOKE) "cv_checkpoints_smoke" else "cv_checkpoints")
dir.create(OUT_DIR, showWarnings = FALSE)
dir.create(CK_DIR,  showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 0b. CHECK THE SESSION HAS WHAT WE NEED
# ------------------------------------------------------------------------------
needed <- c(
  # from v17
  "lm_locf_sets", "lm_slope_sets", "lm_feature_selections", "numericcov",
  "categoricalcov", "data_reduced", "baseclin2", "common_samples",
  "subjects_pool", "microbiome_matrix_bin", "microbiome_matrix_clr",
  "transcriptome_matrix", "domain_taxa_all", "domain_genes_all", "LMs",
  "SLOPE_WINDOW", "static_vars", "calc_between_subj_var_mat", "get_long",
  "bsv_topup", "data",
  # from v14
  "fit_rpart_4leaves", "build_staged_clin_omics", "split_vars_of_fit",
  "vars_to_exclude", "locf_trees_clinonly4", "locf_trees_clin_omics4",
  "locf_trees_clin_omics", "slope_trees_clinonly4", "slope_trees_clin_omics4",
  "slope_trees_clin_omics"
)
missing_objs <- needed[!vapply(needed, exists, logical(1))]
if (length(missing_objs)) {
  stop("Run v17 and v14 first. Missing: ", paste(missing_objs, collapse = ", "))
}

# ------------------------------------------------------------------------------
# 0c. OUTPUT HELPERS
# ------------------------------------------------------------------------------
manifest <- data.frame(file = character(0), reviewer_row = character(0),
                       description = character(0), stringsAsFactors = FALSE)
notes <- character(0)

save_out <- function(df, file, row, desc) {
  path <- file.path(OUT_DIR, file)
  write.csv(df, path, row.names = FALSE)
  manifest[nrow(manifest) + 1, ] <<- c(file, row, desc)
  message("  wrote ", path)
  invisible(df)
}
add_note <- function(...) notes <<- c(notes, paste0(...))

# ------------------------------------------------------------------------------
# 1. SHARED HELPERS
# ------------------------------------------------------------------------------

# Categorical recode (defined in v18; fallback so the CV builder is correct
# even if the landmark sets came from v17).
if (!exists("recode_clin_value")) {
  recode_clin_value <- function(v) {
    v <- trimws(as.character(v))
    out <- suppressWarnings(as.numeric(v))
    up <- toupper(v)
    out[up %in% c("Y", "YES", "TRUE", "T")] <- 1
    out[up %in% c("N", "NO", "FALSE", "F")] <- 0
    out[up %in% c("NULL", "NA", "")]       <- NA
    out
  }
}
if (!exists("summarise_clin_value")) {
  summarise_clin_value <- function(value, input_type) {
    if (all(is.na(value))) return(NA_real_)
    if (input_type[1] %in% categoricalcov) max(value, na.rm = TRUE) else mean(value, na.rm = TRUE)
  }
}
# Flag if the session's landmark sets were built with the v17 bug
cat_cols <- intersect(setdiff(categoricalcov, c("sex", "ethnicity")), names(lm_locf_sets[[1]]))
V17_CATEGORICAL_BUG <- length(cat_cols) > 0 &&
  all(vapply(cat_cols, function(v) all(as.character(lm_locf_sets[[1]][[v]]) %in% c("NaN", NA)), logical(1)))
if (V17_CATEGORICAL_BUG) {
  warning("Landmark sets have all categorical clinical variables as NaN (v17 bug). Rerun with Reduced_Long_Update_v18.R.")
  add_note("WARNING: landmark sets were built with the v17 categorical bug (all daily categorical clinical ",
           "variables NaN; SOFA/APACHE components using dialysis, inotrope, ventilator were always 0). ",
           "Rerun Reduced_Long_Update_v18.R then v14 before using these outputs.")
} else {
  add_note("Categorical clinical variables present and coded 0/1 (v18 or later).")
}
clin_names_all <- c(numericcov, categoricalcov, paste0(numericcov, "_slope"))
is_omics_var   <- function(v) !(v %in% clin_names_all) & !(v %in% vars_to_exclude)

# Rebuild the exact modelling frame v14 used for landmark nm and mode
get_model_df <- function(nm, mode = c("LOCF", "SLOPE"), keep_id = TRUE) {
  mode <- match.arg(mode)
  df <- if (mode == "LOCF") lm_locf_sets[[nm]] else lm_slope_sets[[nm]]
  df <- as.data.frame(dplyr::ungroup(df))
  df <- df[!is.na(df$intub_to_event) & !is.na(df$outcome_60daydeath), , drop = FALSE]
  rownames(df) <- NULL
  if (!keep_id) df <- df[, setdiff(names(df), c("subject_id", "post_intub_daynum")), drop = FALSE]
  df
}

# Variable pools, identical to v14
get_pools <- function(df_use, nm, mode, feats = NULL) {
  if (is.null(feats)) feats <- lm_feature_selections[[nm]]
  gene_names <- make.names(feats$genes)
  all_genes_and_slopes <- c(gene_names, paste0(gene_names, "_slope"))
  nms <- setdiff(names(df_use), c("subject_id", "post_intub_daynum"))
  if (mode == "LOCF") {
    clin <- intersect(nms, c(numericcov, categoricalcov))
    omic <- setdiff(nms, c(clin, vars_to_exclude))
    clin_micro <- setdiff(c(clin, omic), gene_names)
  } else {
    clin_slopes <- intersect(grep("_slope$", nms, value = TRUE), paste0(numericcov, "_slope"))
    clin <- c(intersect(nms, c(numericcov, categoricalcov)), clin_slopes)
    omic <- setdiff(nms, c(clin, vars_to_exclude))
    clin_micro <- setdiff(c(clin, omic), all_genes_and_slopes)
  }
  list(clin = clin, omic = omic, clin_micro = clin_micro)
}

make_f <- function(vars) {
  as.formula(paste("Surv(intub_to_event, outcome_60daydeath) ~",
                   paste(vars, collapse = " + ")))
}

# Fit the models used in the paper. Returns plain rpart fits (staged resolved).
fit_core_models <- function(df_use, pools, which = c(REF_MODEL, CHAL_MODELS)) {
  out <- list()
  if ("clinonly4" %in% which)
    out$clinonly4 <- fit_rpart_4leaves(make_f(pools$clin), df_use)
  if ("parallel" %in% which && length(pools$omic))
    out$parallel <- fit_rpart_4leaves(make_f(c(pools$clin, pools$omic)), df_use)
  if ("staged" %in% which && length(pools$omic)) {
    st <- build_staged_clin_omics(df_use, pools$clin, pools$omic)
    out$staged <- if (!is.null(st$combined)) st$combined else st$clin
  }
  if ("omics4" %in% which && length(pools$omic))
    out$omics4 <- fit_rpart_4leaves(make_f(pools$omic), df_use)
  out
}

resolve_staged <- function(obj) {
  if (is.null(obj)) return(NULL)
  if (inherits(obj, "rpart")) return(obj)
  if (!is.null(obj$combined)) obj$combined else obj$clin
}

# Leaf (frame row) for new data, honoring surrogates. Same path predict.rpart uses.
align_newdata <- function(fit, newdata) {
  vars <- attr(delete.response(fit$terms), "term.labels")
  for (v in setdiff(vars, names(newdata))) newdata[[v]] <- NA
  xlev <- attr(fit, "xlevels")
  for (v in vars) {
    if (v %in% names(xlev)) {
      x <- as.character(newdata[[v]])
      x[!x %in% xlev[[v]]] <- NA
      newdata[[v]] <- factor(x, levels = xlev[[v]])
    } else {
      newdata[[v]] <- suppressWarnings(as.numeric(newdata[[v]]))
    }
  }
  newdata
}
leaf_of <- function(fit, newdata) {
  newdata <- align_newdata(fit, newdata)
  Terms <- delete.response(fit$terms)
  mf <- model.frame(Terms, newdata, na.action = na.pass, xlev = attr(fit, "xlevels"))
  rpart:::pred.rpart(fit, rpart:::rpart.matrix(mf))
}

# KM risk of death by HORIZON within each leaf (training data)
km_risk_at <- function(time, status, horizon = HORIZON) {
  if (length(time) == 0) return(NA_real_)
  sf <- survfit(Surv(time, status) ~ 1)
  s  <- summary(sf, times = min(horizon, max(time)), extend = TRUE)$surv
  if (!length(s)) return(NA_real_)
  1 - tail(s, 1)
}
node_risk_table <- function(fit, time, status, leaf = fit$where) {
  leaves <- sort(unique(leaf))
  data.frame(
    leaf     = leaves,
    node_id  = as.integer(rownames(fit$frame))[leaves],
    n        = as.integer(table(factor(leaf, levels = leaves))),
    events   = vapply(leaves, function(l) sum(status[leaf == l]), numeric(1)),
    km_risk  = vapply(leaves, function(l) km_risk_at(time[leaf == l], status[leaf == l]), numeric(1))
  )
}
risk_from_leaf <- function(leaf, nrt) nrt$km_risk[match(leaf, nrt$leaf)]

logrank_per_df <- function(time, status, grp) {
  grp <- factor(grp)
  k <- nlevels(droplevels(grp))
  if (k < 2) return(c(chisq = 0, df = 0, chisq_per_df = 0))
  s <- try(survdiff(Surv(time, status) ~ grp), silent = TRUE)
  if (inherits(s, "try-error")) return(c(chisq = NA, df = k - 1, chisq_per_df = NA))
  c(chisq = unname(s$chisq), df = k - 1, chisq_per_df = unname(s$chisq) / (k - 1))
}
calc_idi <- function(p_ref, p_chal, event) {
  ok <- !is.na(p_ref) & !is.na(p_chal)
  p_ref <- p_ref[ok]; p_chal <- p_chal[ok]; event <- event[ok]
  if (sum(event == 1) == 0 || sum(event == 0) == 0) return(NA_real_)
  (mean(p_chal[event == 1]) - mean(p_ref[event == 1])) -
    (mean(p_chal[event == 0]) - mean(p_ref[event == 0]))
}

# Tier rule as described in the manuscript: rank leaves by KM risk,
# lowest = low, highest = high, anything in between collapsed to medium.
assign_tier <- function(km_risk) {
  k <- length(km_risk)
  if (k <= 1) return(rep("single node", k))
  r <- rank(km_risk, ties.method = "first")
  ifelse(r == 1, "low", ifelse(r == k, "high", "medium"))
}

# Node ids on the path from root to each subject's leaf
path_nodes <- function(leaf_node_id) {
  out <- integer(0); n <- leaf_node_id
  while (n >= 1) { out <- c(n, out); n <- n %/% 2 }
  out
}

# Splits table indexed by internal node: primary, competitors, surrogates
split_index <- function(fit) {
  fr <- fit$frame
  internal <- which(fr$var != "<leaf>")
  if (!length(internal) || is.null(fit$splits)) return(NULL)
  sp <- fit$splits
  pos <- 1L
  lapply(internal, function(i) {
    nc <- fr$ncompete[i]; ns <- fr$nsurrogate[i]
    prim <- pos
    sur  <- if (ns > 0) (pos + 1 + nc):(pos + nc + ns) else integer(0)
    pos <<- pos + 1 + nc + ns
    list(frame_row = i, node_id = as.integer(rownames(fr))[i],
         var = as.character(fr$var[i]),
         primary_row = prim, surrogate_rows = sur,
         surrogate_vars = rownames(sp)[sur],
         improve = sp[prim, "improve"],
         agree = if (length(sur)) sp[sur, "improve"] else numeric(0),
         adj   = if (length(sur)) sp[sur, "adj"] else numeric(0))
  })
}

# Paired omics samples per subject (used in A and B)
spp <- data.frame(sample_id = common_samples, stringsAsFactors = FALSE) %>%
  tidyr::separate(sample_id, into = c("subject_id", "time"), sep = "_", remove = FALSE) %>%
  dplyr::mutate(time = as.numeric(time))
spp_n <- dplyr::count(spp, subject_id, name = "n_samples")

# ------------------------------------------------------------------------------
# A. DESCRIPTIVE
# ------------------------------------------------------------------------------
if (RUN_A) {
  message("\n=== MODULE A: descriptive ===")
  
  # A1. Per landmark risk set, outcomes, omics availability and age -----------
  A1 <- do.call(rbind, lapply(names(lm_locf_sets), function(nm) {
    df <- get_model_df(nm, "LOCF")
    tt <- as.integer(sub("LM_", "", nm))
    dso <- df$days_since_omics
    vent <- if ("on_ventilator" %in% names(df)) as.character(df$on_ventilator) else NA
    data.frame(
      landmark                 = nm,
      n_at_risk                = nrow(df),
      n_on_ventilator_at_lm    = sum(vent == "1", na.rm = TRUE),
      n_vent_status_missing    = sum(is.na(vent)),
      deaths_by_60             = sum(df$outcome_60daydeath == 1),
      discharged_alive_lt60    = sum(df$outcome_60daydeath == 0 & df$intub_to_event < HORIZON),
      in_hospital_alive_at_60  = sum(df$outcome_60daydeath == 0 & df$intub_to_event >= HORIZON),
      omics_available          = sum(!is.na(dso)),
      omics_none               = sum(is.na(dso)),
      omics_age_same_day       = sum(dso == 0, na.rm = TRUE),
      omics_age_1_7            = sum(dso >= 1 & dso <= 7, na.rm = TRUE),
      omics_age_8_14           = sum(dso >= 8 & dso <= 14, na.rm = TRUE),
      omics_age_gt14           = sum(dso > 14, na.rm = TRUE),
      omics_age_median         = suppressWarnings(median(dso, na.rm = TRUE)),
      omics_age_q1             = suppressWarnings(quantile(dso, 0.25, na.rm = TRUE, names = FALSE)),
      omics_age_q3             = suppressWarnings(quantile(dso, 0.75, na.rm = TRUE, names = FALSE)),
      stringsAsFactors = FALSE
    )
  }))
  save_out(A1, "R1_1_R1_5_landmark_table.csv", "R1 (1); R1 (5); R2 estimand",
           "Per landmark risk set, deaths, discharges, ventilation status, omics availability and age of most recent omics sample")
  
  add_note("Risk set at landmark t (code): subjects with intub_to_event > t and at least one record by day t. ",
           "This is 'still hospitalized', not necessarily 'still ventilated'; see n_on_ventilator_at_lm in the landmark table.")
  add_note("Event time = hospital LOS minus admit to intubation; outcome = death in hospital. ",
           "Patients discharged alive before day 60 are censored at discharge. ",
           "No post discharge vital status is used anywhere in the code; check whether the source data hold it (R1 issue 5, R2 estimand).")
  
  # A2. Clinical variable list with missingness --------------------------------
  clin_all <- unique(c(numericcov, categoricalcov))
  meas <- data_reduced %>%
    dplyr::filter(input_type %in% clin_all) %>%
    dplyr::mutate(value = suppressWarnings(as.numeric(value)))
  A2 <- data.frame(variable = clin_all,
                   type = ifelse(clin_all %in% numericcov, "numeric", "categorical"),
                   stringsAsFactors = FALSE)
  A2$source <- ifelse(A2$variable %in% c("age", "sex", "ethnicity"), "baseline", "daily")
  per_var <- meas %>%
    dplyr::group_by(input_type) %>%
    dplyr::summarise(n_subjects = dplyr::n_distinct(subject_id),
                     n_records  = dplyr::n(),
                     .groups = "drop") %>%
    dplyr::mutate(input_type = as.character(input_type))
  per_subj <- meas %>%
    dplyr::count(input_type, subject_id) %>%
    dplyr::group_by(input_type) %>%
    dplyr::summarise(median_records_per_subject = median(n), .groups = "drop") %>%
    dplyr::mutate(input_type = as.character(input_type))
  A2 <- A2 %>%
    dplyr::left_join(per_var,  by = c("variable" = "input_type")) %>%
    dplyr::left_join(per_subj, by = c("variable" = "input_type"))
  for (nm in names(lm_locf_sets)) {
    df <- get_model_df(nm, "LOCF")
    A2[[paste0("pct_missing_", nm)]] <- vapply(A2$variable, function(v)
      if (v %in% names(df)) round(100 * mean(is.na(df[[v]])), 1) else NA_real_, numeric(1))
  }
  A2$definition <- ""   # fill in by hand for the supplement
  save_out(A2, "R4_clinical_variable_list.csv", "R4 clinical feature list",
           "All clinical candidates with type, records, and percent missing at each landmark (LOCF set)")
  add_note("Clinical candidates in code: ", length(clin_all), " (numericcov + categoricalcov); ",
           sum(!is.na(A2$n_subjects)), " daily variables with records plus ",
           sum(A2$source == "baseline"), " baseline variables. Manuscript states 69.")
  
  # Ventilator coding check: report raw values so the landmark table can be trusted
  vent_vals <- unlist(lapply(lm_locf_sets, function(d) as.character(d$on_ventilator)))
  add_note("on_ventilator values across LOCF sets: ",
           paste(names(table(vent_vals, useNA = "ifany")), table(vent_vals, useNA = "ifany"),
                 sep = "=", collapse = "; "),
           ". n_on_ventilator_at_lm counts value '1'; if 0 everywhere, the coding differs.")
  
  # A3. Included vs excluded ----------------------------------------------------
  # Use the raw baseline file (full cohort) when available: baseclin2 is already
  # restricted to the analytic subjects, so it has no excluded group.
  if (exists("baseclin")) {
    b <- baseclin
    b$intub_to_event     <- pmax(b$outcome_hospital_los - b$admit_to_intubation, 0)
    b$outcome_60daydeath <- as.integer(b$outcome_dead_or_alive == "Dead")
  } else {
    b <- baseclin2
  }
  b$subject_id <- as.character(b$subject_id)
  b$death60    <- as.integer(b$outcome_60daydeath == 1 & b$intub_to_event <= HORIZON)
  omics_subj   <- unique(sub("_.*", "", common_samples))
  b$analytic   <- b$subject_id %in% as.character(baseclin2$subject_id)
  b$in_pool    <- b$subject_id %in% subjects_pool
  b$has_omics  <- b$subject_id %in% omics_subj
  lm_subj      <- unique(unlist(lapply(lm_locf_sets, function(d) as.character(d$subject_id))))
  b$in_any_lm  <- b$subject_id %in% lm_subj
  
  compare_groups <- function(flag, label) {
    g1 <- b[flag, ]; g0 <- b[!flag, ]
    cont <- function(v) {
      x1 <- suppressWarnings(as.numeric(g1[[v]])); x0 <- suppressWarnings(as.numeric(g0[[v]]))
      p <- tryCatch(wilcox.test(x1, x0)$p.value, error = function(e) NA)
      data.frame(comparison = label, variable = v,
                 included = sprintf("%.1f [%.1f, %.1f]", median(x1, na.rm = TRUE),
                                    quantile(x1, .25, na.rm = TRUE), quantile(x1, .75, na.rm = TRUE)),
                 excluded = sprintf("%.1f [%.1f, %.1f]", median(x0, na.rm = TRUE),
                                    quantile(x0, .25, na.rm = TRUE), quantile(x0, .75, na.rm = TRUE)),
                 p_value = p)
    }
    catg <- function(v) {
      x <- as.character(b[[v]])
      tab <- table(factor(flag, levels = c(TRUE, FALSE)), x)
      p <- tryCatch(fisher.test(tab, simulate.p.value = ncol(tab) > 2)$p.value, error = function(e) NA)
      fmt <- function(row) paste(sprintf("%s %d (%.0f%%)", colnames(tab), tab[row, ],
                                         100 * tab[row, ] / max(1, sum(tab[row, ]))), collapse = "; ")
      data.frame(comparison = label, variable = v,
                 included = fmt("TRUE"), excluded = fmt("FALSE"), p_value = p)
    }
    rbind(
      data.frame(comparison = label, variable = "n",
                 included = as.character(nrow(g1)), excluded = as.character(nrow(g0)), p_value = NA),
      cont("age"), cont("apache_intub"), cont("intub_to_event"),
      catg("sex"), catg("ethnicity"), catg("which_wave"), catg("death60")
    )
  }
  A3 <- rbind(
    compare_groups(b$analytic,  "analytic cohort vs rest of baseline file"),
    compare_groups(b$has_omics, "paired omics vs none"),
    compare_groups(b$in_any_lm, "in any landmark risk set vs not")
  )
  add_note("Baseline file used for selection comparison: ", if (exists("baseclin")) "baseclin (full)" else "baseclin2 (analytic only)",
           "; ", nrow(b), " subjects, ", sum(b$analytic), " in analytic cohort.")
  save_out(A3, "R4_selection_bias_included_vs_excluded.csv", "R4 selection bias",
           "Baseline comparison of included vs excluded subjects (three definitions of inclusion)")
  
  # A4. Samples per patient and multi sample subjects per landmark --------------
  A4a <- as.data.frame(table(n_samples = spp_n$n_samples))
  A4a$pct <- round(100 * A4a$Freq / sum(A4a$Freq), 1)
  save_out(A4a, "R1_2_samples_per_patient.csv", "R1 (2)",
           "Distribution of paired omics samples per subject")
  A4b <- do.call(rbind, lapply(names(lm_locf_sets), function(nm) {
    tt  <- as.integer(sub("LM_", "", nm))
    ids <- as.character(get_model_df(nm, "LOCF")$subject_id)
    k   <- spp %>% dplyr::filter(subject_id %in% ids, time <= tt) %>%
      dplyr::count(subject_id, name = "k")
    data.frame(landmark = nm, n_at_risk = length(ids),
               n_with_0 = length(ids) - nrow(k),
               n_with_1 = sum(k$k == 1), n_with_2plus = sum(k$k >= 2))
  }))
  save_out(A4b, "R1_2_multi_sample_by_landmark.csv", "R1 (2)",
           "Subjects at risk with 0, 1, or 2+ omics samples collected by each landmark")
  add_note("Subjects with exactly one paired sample: ", sum(spp_n$n_samples == 1), " of ",
           nrow(spp_n), " (", round(100 * mean(spp_n$n_samples == 1), 1), "%).")
}

# ------------------------------------------------------------------------------
# B. IN SAMPLE REFITS AND TREE PARSING
# ------------------------------------------------------------------------------
if (RUN_B) {
  message("\n=== MODULE B: in sample refits ===")
  
  # B0. Reproduction check: refit core models and compare with v14 objects -----
  B0 <- do.call(rbind, lapply(names(lm_locf_sets), function(nm) {
    do.call(rbind, lapply(c("LOCF", "SLOPE"), function(mode) {
      df    <- get_model_df(nm, mode, keep_id = FALSE)
      pools <- get_pools(df, nm, mode)
      refit <- fit_core_models(df, pools)
      orig  <- list(
        clinonly4 = if (mode == "LOCF") locf_trees_clinonly4[[nm]]  else slope_trees_clinonly4[[nm]],
        parallel  = if (mode == "LOCF") locf_trees_clin_omics4[[nm]] else slope_trees_clin_omics4[[nm]],
        staged    = resolve_staged(if (mode == "LOCF") locf_trees_clin_omics[[nm]] else slope_trees_clin_omics[[nm]])
      )
      do.call(rbind, lapply(names(orig), function(m) {
        a <- paste(split_vars_of_fit(orig[[m]]), collapse = " > ")
        b <- paste(split_vars_of_fit(refit[[m]]), collapse = " > ")
        data.frame(landmark = nm, mode = mode, model = m,
                   splits_v14 = a, splits_refit = b, identical = identical(a, b))
      }))
    }))
  }))
  save_out(B0, "00_reproduction_check.csv", "internal",
           "Refit with this script's code vs objects from v14; all should be TRUE")
  if (!all(B0$identical)) warning("Reproduction check failed for some models; inspect 00_reproduction_check.csv")
  
  # B1. Staleness: caps, sample age as candidate, recency groups ---------------
  # rpart drops rows whose predictors are ALL missing, so fit$where can be
  # shorter than the data. Route every row through the tree instead.
  leaves_all <- function(f, d) if (length(f$where) == nrow(d)) f$where else leaf_of(f, d)
  
  insample_metrics <- function(df_id, pools, fits) {
    time <- df_id$intub_to_event; status <- df_id$outcome_60daydeath
    ref <- fits[[REF_MODEL]]
    p_ref <- if (!is.null(ref)) {
      lr_ref <- leaves_all(ref, df_id)
      risk_from_leaf(lr_ref, node_risk_table(ref, time, status, lr_ref))
    } else rep(NA_real_, length(time))
    do.call(rbind, lapply(intersect(names(fits), c(REF_MODEL, CHAL_MODELS)), function(m) {
      f <- fits[[m]]
      if (is.null(f)) return(NULL)
      lf  <- leaves_all(f, df_id)
      nrt <- node_risk_table(f, time, status, lf)
      p   <- risk_from_leaf(lf, nrt)
      lr  <- logrank_per_df(time, status, lf)
      sv  <- split_vars_of_fit(f)
      data.frame(model = m, n = length(time), events = sum(status),
                 n_leaves = nrow(nrt), lr_chisq_per_df = lr[["chisq_per_df"]],
                 idi_vs_ref = if (m == REF_MODEL) NA else calc_idi(p_ref, p, status),
                 split_vars = paste(sv, collapse = " > "),
                 n_omics_splits = sum(is_omics_var(sv)),
                 days_since_omics_split = "days_since_omics" %in% sv)
    }))
  }
  
  B1_caps <- list(); B1_dso <- list(); B1_grp <- list()
  for (nm in names(lm_locf_sets)) for (mode in c("LOCF", "SLOPE")) {
    df_id <- get_model_df(nm, mode, keep_id = TRUE)
    df    <- df_id[, setdiff(names(df_id), c("subject_id", "post_intub_daynum")), drop = FALSE]
    pools <- get_pools(df, nm, mode)
    
    # (a) uncapped (published) and capped
    for (cap in c(Inf, STALE_CAPS)) {
      dfc <- df
      stale <- !is.na(dfc$days_since_omics) & dfc$days_since_omics > cap
      if (any(stale)) dfc[stale, pools$omic] <- NA
      fits <- fit_core_models(dfc, pools)
      res  <- insample_metrics(dfc, pools, fits)
      if (!is.null(res)) B1_caps[[length(B1_caps) + 1]] <-
        cbind(landmark = nm, mode = mode, cap_days = cap,
              n_omics_set_missing = sum(stale), res)
    }
    
    # (b) days_since_omics allowed as a candidate split
    pools_dso <- pools; pools_dso$omic <- c(pools$omic, "days_since_omics")
    fits <- fit_core_models(df, pools_dso, which = c(REF_MODEL, "parallel"))
    res  <- insample_metrics(df, pools_dso, fits)
    if (!is.null(res)) B1_dso[[length(B1_dso) + 1]] <- cbind(landmark = nm, mode = mode, res)
    
    # (c) published fits, performance by recency group
    fits <- fit_core_models(df, pools)
    time <- df$intub_to_event; status <- df$outcome_60daydeath
    grp  <- dplyr::case_when(is.na(df$days_since_omics) ~ "none",
                             df$days_since_omics <= RECENT_DAYS ~ paste0("recent (<=", RECENT_DAYS, "d)"),
                             TRUE ~ paste0("stale (>", RECENT_DAYS, "d)"))
    ref <- fits[[REF_MODEL]]
    if (is.null(ref)) next
    lr_ref <- leaves_all(ref, df)
    p_ref  <- risk_from_leaf(lr_ref, node_risk_table(ref, time, status, lr_ref))
    for (m in intersect(CHAL_MODELS, names(fits))) {
      f <- fits[[m]]; if (is.null(f)) next
      lf <- leaves_all(f, df)
      p  <- risk_from_leaf(lf, node_risk_table(f, time, status, lf))
      for (g in unique(grp)) {
        ix <- grp == g
        lr <- logrank_per_df(time[ix], status[ix], lf[ix])
        B1_grp[[length(B1_grp) + 1]] <- data.frame(
          landmark = nm, mode = mode, model = m, recency_group = g,
          n = sum(ix), events = sum(status[ix]),
          n_leaves_occupied = length(unique(lf[ix])),
          lr_chisq_per_df = lr[["chisq_per_df"]],
          idi_vs_ref = calc_idi(p_ref[ix], p[ix], status[ix]))
      }
    }
  }
  save_out(do.call(rbind, B1_caps), "R1_1_staleness_caps.csv", "R1 (1)",
           "Refit with omics set to missing when older than the cap (Inf = published)")
  save_out(do.call(rbind, B1_dso), "R1_1_sample_age_as_candidate.csv", "R1 (1)",
           "Refit with days_since_omics allowed as a split candidate")
  save_out(do.call(rbind, B1_grp), "R1_1_performance_by_recency.csv", "R1 (1)",
           "Published fits evaluated within recent, stale, and no omics subgroups (exploratory, small n)")
  
  # B2. Routing counts and surrogate agreement --------------------------------
  model_lists <- list(
    LOCF  = list(clinonly4 = locf_trees_clinonly4,  parallel = locf_trees_clin_omics4,
                 staged = lapply(locf_trees_clin_omics, resolve_staged)),
    SLOPE = list(clinonly4 = slope_trees_clinonly4, parallel = slope_trees_clin_omics4,
                 staged = lapply(slope_trees_clin_omics, resolve_staged))
  )
  
  B2_nodes <- list(); B2_subj <- list(); B3 <- list()
  for (mode in names(model_lists)) for (m in names(model_lists[[mode]])) {
    for (nm in names(model_lists[[mode]][[m]])) {
      fit <- model_lists[[mode]][[m]][[nm]]
      if (is.null(fit) || is.null(fit$frame)) next
      df  <- get_model_df(nm, mode, keep_id = FALSE)
      if (length(fit$where) != nrow(df)) {
        warning("Row mismatch for ", mode, " ", m, " ", nm, "; skipping"); next
      }
      si <- split_index(fit)
      leaf_ids <- as.integer(rownames(fit$frame))[fit$where]
      paths <- lapply(leaf_ids, path_nodes)
      
      # per subject: did an observed omics value decide at least one split on the path?
      used_obs_omics <- rep(FALSE, nrow(df)); passes_omics <- rep(FALSE, nrow(df))
      
      if (!is.null(si)) for (s in si) {
        reach <- vapply(paths, function(p) s$node_id %in% p, logical(1))
        prim_obs <- !is.na(df[[s$var]])
        n_reach  <- sum(reach)
        n_prim   <- sum(reach & prim_obs)
        miss_ix  <- which(reach & !prim_obs)
        sur_used <- vapply(miss_ix, function(i) {
          hit <- which(!is.na(unlist(df[i, s$surrogate_vars, drop = TRUE])))
          if (length(hit)) s$surrogate_vars[hit[1]] else NA_character_
        }, character(1))
        n_sur <- sum(!is.na(sur_used)); n_maj <- sum(is.na(sur_used))
        B2_nodes[[length(B2_nodes) + 1]] <- data.frame(
          landmark = nm, mode = mode, model = m, node_id = s$node_id,
          primary_var = s$var, primary_is_omics = is_omics_var(s$var),
          n_reaching = n_reach, n_primary = n_prim, n_surrogate = n_sur, n_majority = n_maj,
          pct_primary = round(100 * n_prim / max(1, n_reach), 1),
          surrogates_used = if (n_sur) paste(names(table(sur_used)), table(sur_used),
                                             sep = ":", collapse = "; ") else "",
          surrogate_agreement = if (length(s$agree)) paste(sprintf("%s=%.2f", s$surrogate_vars, s$agree), collapse = "; ") else "",
          surrogate_adj       = if (length(s$adj))   paste(sprintf("%s=%.2f", s$surrogate_vars, s$adj),   collapse = "; ") else "",
          stringsAsFactors = FALSE)
        if (is_omics_var(s$var)) {
          passes_omics   <- passes_omics | reach
          used_obs_omics <- used_obs_omics | (reach & prim_obs)
        }
      }
      B2_subj[[length(B2_subj) + 1]] <- data.frame(
        landmark = nm, mode = mode, model = m, n = nrow(df),
        n_through_omics_split = sum(passes_omics),
        n_classified_by_observed_omics = sum(used_obs_omics),
        pct_classified_by_observed_omics = round(100 * mean(used_obs_omics), 1))
      
      # B3. importance decomposition (rpart definition:
      # primary improve + improve * adj for each surrogate appearance)
      if (!is.null(si)) {
        rows <- do.call(rbind, lapply(si, function(s) rbind(
          data.frame(variable = s$var, primary = s$improve, surrogate = 0),
          if (length(s$surrogate_vars))
            data.frame(variable = s$surrogate_vars, primary = 0, surrogate = s$improve * s$adj)
        )))
        imp <- rows %>% dplyr::group_by(variable) %>%
          dplyr::summarise(primary = sum(primary), surrogate = sum(surrogate), .groups = "drop") %>%
          dplyr::mutate(total = primary + surrogate,
                        rpart_importance = unname(fit$variable.importance[variable]),
                        frac_surrogate = round(surrogate / total, 3),
                        is_omics = is_omics_var(variable))
        B3[[length(B3) + 1]] <- cbind(landmark = nm, mode = mode, model = m, imp)
      }
    }
  }
  save_out(do.call(rbind, B2_nodes), "R2_M4_routing_by_split.csv", "R2 Major 4; Special imputation summary",
           "Per split: subjects reaching node, routed by primary, surrogate, majority; surrogate agreement and adjusted agreement")
  save_out(do.call(rbind, B2_subj), "R2_M4_observed_omics_share.csv", "R2 Major 4",
           "Per tree: share of subjects whose classification used an observed omics value")
  
  B3 <- do.call(rbind, B3)
  save_out(B3, "R2_VIMP_primary_vs_surrogate.csv", "R2 additional (variable importance)",
           "Importance split into primary and surrogate parts; total should match rpart_importance")
  if (any(abs(B3$total - B3$rpart_importance) > 1e-6 * pmax(1, B3$rpart_importance), na.rm = TRUE))
    add_note("Importance decomposition does not exactly match rpart's variable.importance for some rows; ",
             "check R2_VIMP_primary_vs_surrogate.csv before reporting.")
  
  # Manuscript style summary: scaled 0 to 1 within landmark, averaged over landmarks
  B3_sum <- B3 %>%
    dplyr::group_by(mode, model, landmark) %>%
    dplyr::mutate(scale = max(total, na.rm = TRUE),
                  primary_scaled = primary / scale, surrogate_scaled = surrogate / scale) %>%
    dplyr::group_by(mode, model, variable, is_omics) %>%
    dplyr::summarise(n_landmarks = dplyr::n(),
                     mean_primary_scaled = mean(primary_scaled),
                     mean_surrogate_scaled = mean(surrogate_scaled),
                     .groups = "drop") %>%
    dplyr::arrange(mode, model, dplyr::desc(mean_primary_scaled + mean_surrogate_scaled))
  save_out(B3_sum, "R2_VIMP_summary_scaled.csv", "R2 additional (variable importance)",
           "Primary and surrogate importance, scaled within landmark and averaged across landmarks")
  
  # B4. Terminal node to risk tier mapping ------------------------------------
  B4 <- list()
  for (mode in names(model_lists)) for (m in names(model_lists[[mode]])) {
    for (nm in names(model_lists[[mode]][[m]])) {
      fit <- model_lists[[mode]][[m]][[nm]]
      if (is.null(fit) || is.null(fit$frame)) next
      df <- get_model_df(nm, mode, keep_id = FALSE)
      if (length(fit$where) != nrow(df)) next
      nrt <- node_risk_table(fit, df$intub_to_event, df$outcome_60daydeath)
      nrt$tier <- assign_tier(nrt$km_risk)
      nrt$rule <- vapply(nrt$leaf, function(l) {
        p <- try(path.rpart(fit, nodes = as.integer(rownames(fit$frame))[l], print.it = FALSE), silent = TRUE)
        if (inherits(p, "try-error")) "" else paste(p[[1]][-1], collapse = " & ")
      }, character(1))
      B4[[length(B4) + 1]] <- cbind(landmark = nm, mode = mode, model = m, nrt)
    }
  }
  save_out(do.call(rbind, B4), "R4_node_to_tier_mapping.csv", "R4 terminal node mapping",
           "Each terminal node: rule, n, events, KM 60 day risk, assigned tier (lowest = low, highest = high, rest = medium)")
  add_note("Tier cut points are data driven: tiers come from ranking observed node KM risks within each fitted tree.")
  
  # B5. Within patient change among subjects with 2+ samples (R1 issue 2) ------
  split_feats <- unique(unlist(lapply(c("LOCF", "SLOPE"), function(mode)
    lapply(model_lists[[mode]][c("parallel", "staged")], function(lst)
      lapply(lst, function(f) if (!is.null(f)) split_vars_of_fit(f))))))
  split_feats <- unique(sub("_slope$", "", split_feats[is_omics_var(split_feats)]))
  
  map_tx  <- setNames(rownames(transcriptome_matrix),  make.names(rownames(transcriptome_matrix), unique = TRUE))
  map_bin <- setNames(rownames(microbiome_matrix_bin), make.names(rownames(microbiome_matrix_bin), unique = TRUE))
  map_clr <- setNames(rownames(microbiome_matrix_clr),
                      paste0(make.names(rownames(microbiome_matrix_clr), unique = TRUE), "_clr"))
  
  death60 <- baseclin2 %>%
    dplyr::mutate(subject_id = as.character(subject_id),
                  d60 = as.integer(outcome_60daydeath == 1 & intub_to_event <= HORIZON)) %>%
    dplyr::select(subject_id, d60)
  
  multi <- spp_n$subject_id[spp_n$n_samples >= 2]
  B5 <- do.call(rbind, lapply(split_feats, function(v) {
    src <- if (v %in% names(map_tx)) list(transcriptome_matrix, map_tx[[v]], "gene") else
      if (v %in% names(map_clr)) list(microbiome_matrix_clr, map_clr[[v]], "taxon (CLR)") else
        if (v %in% names(map_bin)) list(microbiome_matrix_bin, map_bin[[v]], "taxon (presence)") else NULL
    if (is.null(src)) return(NULL)
    x <- src[[1]][src[[2]], , drop = TRUE]
    d <- data.frame(sample_id = names(x), value = as.numeric(x)) %>%
      tidyr::separate(sample_id, into = c("subject_id", "time"), sep = "_") %>%
      dplyr::mutate(time = as.numeric(time)) %>%
      dplyr::filter(subject_id %in% multi) %>%
      dplyr::arrange(subject_id, time) %>%
      dplyr::group_by(subject_id) %>%
      dplyr::summarise(first = dplyr::first(value), last = dplyr::last(value),
                       gap_days = dplyr::last(time) - dplyr::first(time), .groups = "drop") %>%
      dplyr::mutate(delta = last - first) %>%
      dplyr::left_join(death60, by = "subject_id")
    if (nrow(d) < 5) return(NULL)
    data.frame(
      feature = v, source = src[[3]], n_subjects = nrow(d),
      median_gap_days = median(d$gap_days),
      spearman_first_last = suppressWarnings(cor(d$first, d$last, method = "spearman")),
      median_abs_change = median(abs(d$delta)),
      pct_changed = round(100 * mean(d$delta != 0), 1),
      median_delta_died = median(d$delta[d$d60 == 1]),
      median_delta_survived = median(d$delta[d$d60 == 0]),
      p_delta_by_outcome = tryCatch(wilcox.test(delta ~ d60, data = d)$p.value, error = function(e) NA)
    )
  }))
  if (!is.null(B5) && nrow(B5))
    save_out(B5, "R1_2_within_patient_change.csv", "R1 (2)",
             "Selected omics split features: first vs last sample stability and change by outcome, subjects with 2+ samples (exploratory)")
}

# ------------------------------------------------------------------------------
# C. ALIGNED CROSS VALIDATION  (adapted from Reduced_CV_Inv_v12.R)
#    Same preprocessing, feature selection, trees, and metrics as the
#    manuscript; everything outcome dependent is fit on training subjects only.
# ------------------------------------------------------------------------------

# Landmark builder restricted to a subject set. If feats_by_lm is NULL the
# features are selected on these subjects' samples (training fold); otherwise the
# supplied features are used (test fold). Mirrors the v17 landmark loop.
build_lm_sets <- function(subjects, lms, feat_mode = "bsv_apriori",
                          feats_by_lm = NULL, use_mefisto = FALSE) {
  subjects <- as.character(subjects)
  keep_cols <- function(mat) mat[, sub("_.*", "", colnames(mat)) %in% subjects, drop = FALSE]
  mb_bin <- keep_cols(microbiome_matrix_bin)
  mb_clr <- keep_cols(microbiome_matrix_clr)
  tx     <- keep_cols(transcriptome_matrix)
  dr     <- data_reduced[as.character(data_reduced$subject_id) %in% subjects, , drop = FALSE]
  
  dom_taxa  <- if (feat_mode == "bsv_only") character(0) else domain_taxa_all
  dom_genes <- if (feat_mode == "bsv_only") character(0) else domain_genes_all
  
  out <- list(locf = list(), slope = list(), feats = list())
  for (tt in lms) {
    lm_name <- paste0("LM_", tt)
    clin_vars_lm <- unique(c(intersect(setdiff(numericcov, "age"), levels(data$input_type)),
                             intersect(categoricalcov, levels(data$input_type))))
    
    if (is.null(feats_by_lm)) {
      mef_taxa <- character(0); mef_genes <- character(0)
      if (use_mefisto) {
        ct <- function(m) as.numeric(sub(".*_", "", colnames(m)))
        lm_samples <- intersect(colnames(mb_clr)[ct(mb_clr) <= tt], colnames(tx)[ct(tx) <= tt])
        if (length(lm_samples) >= 3) {
          mr <- run_mefisto_select(mb_clr, tx, lm_samples, dom_taxa, dom_genes, lm_name)
          if (!is.null(mr)) { mef_taxa <- mr$taxa; mef_genes <- mr$genes }
        }
      }
      feats <- bsv_topup(mef_taxa, mef_genes,
                         calc_between_subj_var_mat(mb_clr, tt),
                         calc_between_subj_var_mat(tx, tt),
                         dom_taxa, dom_genes, budget = 1000)
      feats <- lapply(feats, function(z) z[!is.na(z)])
    } else {
      feats <- feats_by_lm[[lm_name]]
    }
    out$feats[[lm_name]] <- c(feats[c("taxa", "genes")], list(clin = clin_vars_lm))
    
    taxa  <- intersect(feats$taxa,  rownames(mb_bin))
    genes <- intersect(feats$genes, rownames(tx))
    mb_lm_bin <- mb_bin[taxa, , drop = FALSE]
    mb_lm_clr <- mb_clr[taxa, , drop = FALSE]
    tx_lm     <- tx[genes, , drop = FALSE]
    rownames(mb_lm_bin) <- make.names(rownames(mb_lm_bin), unique = TRUE)
    rownames(mb_lm_clr) <- paste0(make.names(rownames(mb_lm_clr), unique = TRUE), "_clr")
    rownames(tx_lm)     <- make.names(rownames(tx_lm), unique = TRUE)
    
    merged_lm <- dr %>%
      dplyr::filter(input_type %in% clin_vars_lm) %>%
      dplyr::mutate(value = recode_clin_value(value)) %>%
      dplyr::group_by(subject_id, post_intub_daynum, outcome_60daydeath,
                      intub_to_event, age, sex, ethnicity, input_type) %>%
      dplyr::summarise(value = summarise_clin_value(value, as.character(input_type)),
                       .groups = "drop") %>%
      tidyr::pivot_wider(names_from = input_type, values_from = value)
    if (ncol(tx_lm))     merged_lm <- dplyr::full_join(merged_lm, get_long(tx_lm),     by = c("subject_id", "post_intub_daynum"))
    if (ncol(mb_lm_bin)) merged_lm <- dplyr::full_join(merged_lm, get_long(mb_lm_bin), by = c("subject_id", "post_intub_daynum"))
    if (ncol(mb_lm_clr)) merged_lm <- dplyr::full_join(merged_lm, get_long(mb_lm_clr), by = c("subject_id", "post_intub_daynum"))
    
    merged_lm <- merged_lm %>%
      dplyr::group_by(subject_id) %>%
      tidyr::fill(dplyr::all_of(static_vars), .direction = "downup") %>%
      dplyr::ungroup()
    suppressWarnings({
      merged_lm <- merged_lm %>%
        dplyr::mutate(dplyr::across(dplyr::any_of(numericcov), as.numeric),
                      dplyr::across(dplyr::any_of(categoricalcov), as.factor))
    })
    
    micro_bin_vars <- rownames(mb_lm_bin)
    micro_clr_vars <- rownames(mb_lm_clr)
    omics_locf     <- intersect(names(merged_lm), c(rownames(tx_lm), micro_bin_vars))
    all_numeric    <- names(merged_lm)[vapply(merged_lm, is.numeric, logical(1))]
    exclude_cols   <- c("post_intub_daynum", "outcome_60daydeath", "intub_to_event", "age")
    catcov         <- intersect(categoricalcov, names(merged_lm))
    slope_targets  <- setdiff(all_numeric, c(exclude_cols, micro_bin_vars))
    clin_num       <- setdiff(setdiff(all_numeric, exclude_cols), c(omics_locf, micro_clr_vars))
    
    history <- merged_lm %>%
      dplyr::filter(intub_to_event > tt, post_intub_daynum <= tt) %>%
      dplyr::arrange(subject_id, post_intub_daynum)
    if (!nrow(history)) next
    
    clin_snap <- history %>%
      dplyr::group_by(subject_id) %>%
      dplyr::filter(post_intub_daynum >= (tt - SLOPE_WINDOW)) %>%
      tidyr::fill(dplyr::all_of(clin_num), .direction = "down") %>%
      tidyr::fill(dplyr::all_of(catcov),   .direction = "down") %>%
      dplyr::slice_tail(n = 1) %>%
      dplyr::select(subject_id, dplyr::all_of(setdiff(clin_num, static_vars)),
                    dplyr::all_of(setdiff(catcov, static_vars)))
    omics_snap <- history %>%
      dplyr::group_by(subject_id) %>%
      dplyr::filter(dplyr::if_any(dplyr::any_of(omics_locf), ~ !is.na(.))) %>%
      tidyr::fill(dplyr::all_of(omics_locf), .direction = "down") %>%
      dplyr::slice_tail(n = 1) %>%
      dplyr::mutate(days_since_omics = tt - post_intub_daynum) %>%
      dplyr::select(subject_id, days_since_omics, dplyr::all_of(omics_locf))
    base_subs <- history %>%
      dplyr::group_by(subject_id) %>%
      dplyr::slice_tail(n = 1) %>%
      dplyr::select(subject_id, dplyr::all_of(static_vars))
    
    locf_df <- base_subs %>%
      dplyr::left_join(clin_snap,  by = "subject_id") %>%
      dplyr::left_join(omics_snap, by = "subject_id") %>%
      dplyr::mutate(landmark_time = tt, time_from_landmark = intub_to_event - tt) %>%
      dplyr::ungroup()
    out$locf[[lm_name]] <- locf_df
    
    slopes_df <- history %>%
      dplyr::group_by(subject_id) %>%
      dplyr::summarise(dplyr::across(dplyr::all_of(slope_targets), function(vals) {
        times <- post_intub_daynum
        idx <- times >= (tt - SLOPE_WINDOW)
        v <- vals[idx]; t <- times[idx]
        ok <- !is.na(v) & !is.na(t)
        if (sum(ok) >= 2) tryCatch(unname(coef(lm(v[ok] ~ t[ok]))[2]), error = function(e) 0) else NA_real_
      }), .groups = "drop") %>%
      dplyr::rename_with(~ paste0(., "_slope"), .cols = dplyr::all_of(slope_targets))
    out$slope[[lm_name]] <- dplyr::left_join(locf_df, slopes_df, by = "subject_id")
  }
  out
}

# Out of fold evaluation for one landmark and mode
eval_fold <- function(train_df, test_df, nm, mode, feats) {
  train_df <- as.data.frame(train_df); test_df <- as.data.frame(test_df)
  train_df <- train_df[!is.na(train_df$intub_to_event) & !is.na(train_df$outcome_60daydeath), , drop = FALSE]
  test_df  <- test_df[!is.na(test_df$intub_to_event) & !is.na(test_df$outcome_60daydeath), , drop = FALSE]
  if (nrow(train_df) < 20 || nrow(test_df) < 5) return(NULL)
  
  tr <- train_df[, setdiff(names(train_df), c("subject_id", "post_intub_daynum")), drop = FALSE]
  pools <- get_pools(tr, nm, mode, feats = feats)
  fits  <- fit_core_models(tr, pools)
  if (is.null(fits[[REF_MODEL]])) return(NULL)
  
  t_tr <- tr$intub_to_event;      s_tr <- tr$outcome_60daydeath
  t_te <- test_df$intub_to_event; s_te <- test_df$outcome_60daydeath
  
  preds <- lapply(fits, function(f) {
    if (is.null(f)) return(NULL)
    nrt <- node_risk_table(f, t_tr, s_tr)
    lf  <- tryCatch(leaf_of(f, test_df), error = function(e) NULL)
    if (is.null(lf)) return(NULL)
    list(leaf = lf, risk = risk_from_leaf(lf, nrt), nrt = nrt)
  })
  p_ref <- preds[[REF_MODEL]]$risk
  
  do.call(rbind, lapply(names(preds), function(m) {
    pr <- preds[[m]]; if (is.null(pr)) return(NULL)
    lr <- logrank_per_df(t_te, s_te, pr$leaf)
    cidx <- tryCatch(survival::concordance(Surv(t_te, s_te) ~ pr$risk, reverse = TRUE)$concordance,
                     error = function(e) NA)
    # Brier at horizon with IPCW (censoring KM from test fold)
    brier <- tryCatch({
      cens <- survfit(Surv(t_te, 1 - s_te) ~ 1)
      G <- function(t) c(1, cens$surv)[findInterval(t, cens$time) + 1]
      h <- HORIZON - 1e-8
      y <- as.integer(t_te <= h & s_te == 1)
      w <- ifelse(t_te <= h & s_te == 1, 1 / G(t_te),
                  ifelse(t_te > h, 1 / G(h), 0))
      mean(w * (y - pr$risk)^2, na.rm = TRUE)
    }, error = function(e) NA)
    tdauc <- if (requireNamespace("timeROC", quietly = TRUE)) tryCatch(
      unname(tail(timeROC::timeROC(T = t_te, delta = s_te, marker = pr$risk, cause = 1,
                                   times = HORIZON - 1, iid = FALSE)$AUC, 1)),
      error = function(e) NA) else NA
    tier_tr <- setNames(assign_tier(pr$nrt$km_risk), pr$nrt$leaf)
    tier_te <- tier_tr[as.character(pr$leaf)]
    calib <- do.call(rbind, lapply(unique(tier_te), function(tg) {
      ix <- tier_te == tg & !is.na(tier_te)
      data.frame(tier = tg, n = sum(ix),
                 predicted = mean(pr$risk[ix], na.rm = TRUE),
                 observed  = km_risk_at(t_te[ix], s_te[ix]))
    }))
    data.frame(model = m, n_train = nrow(tr), events_train = sum(s_tr),
               n_test = length(t_te), events_test = sum(s_te),
               n_leaves = nrow(pr$nrt), n_leaves_test_occupied = length(unique(pr$leaf)),
               lr_chisq_per_df = lr[["chisq_per_df"]],
               idi_vs_ref = if (m == REF_MODEL) NA else calc_idi(p_ref, pr$risk, s_te),
               cindex = cidx, brier60 = brier, tdauc60 = tdauc,
               calib_abs_err = if (!is.null(calib) && nrow(calib))
                 weighted.mean(abs(calib$predicted - calib$observed), calib$n, na.rm = TRUE) else NA,
               split_vars = paste(split_vars_of_fit(fits[[m]]), collapse = " > "))
  }))
}

run_cv_job <- function(job, strat_df, lms) {
  ck <- file.path(CK_DIR, sprintf("rep%02d_fold%02d_%s.rds", job$rep, job$fold, job$feat_mode))
  if (file.exists(ck)) return(readRDS(ck))
  test_subj  <- job$test
  train_subj <- setdiff(strat_df$subject_id, test_subj)
  tr <- build_lm_sets(train_subj, lms, job$feat_mode, NULL, CV_USE_MEFISTO)
  te <- build_lm_sets(test_subj,  lms, job$feat_mode, tr$feats, FALSE)
  res <- list()
  for (nm in names(tr$locf)) for (mode in c("LOCF", "SLOPE")) {
    trd <- if (mode == "LOCF") tr$locf[[nm]] else tr$slope[[nm]]
    ted <- if (mode == "LOCF") te$locf[[nm]] else te$slope[[nm]]
    if (is.null(trd) || is.null(ted)) next
    r <- tryCatch(eval_fold(trd, ted, nm, mode, tr$feats[[nm]]),
                  error = function(e) { message("  eval error ", nm, " ", mode, ": ", e$message); NULL })
    if (!is.null(r)) res[[length(res) + 1]] <-
      cbind(rep = job$rep, fold = job$fold, feat_mode = job$feat_mode, landmark = nm, mode = mode, r)
  }
  res <- do.call(rbind, res)
  saveRDS(res, ck)
  res
}

if (RUN_CV || CV_SMOKE) {
  message("\n=== MODULE C: aligned cross validation ===")
  if (CV_SMOKE) {
    CV_REPEATS <- 1; CV_FEAT_MODES <- "bsv_apriori"
    CV_LANDMARKS <- intersect(c(14, 21), LMs)
    unlink(file.path(CK_DIR, "*"))
  }
  
  # Universe: subjects in the clinical pool. 60 day death, not any death.
  omics_subj <- unique(sub("_.*", "", common_samples))
  strat_df <- baseclin2 %>%
    dplyr::mutate(subject_id = as.character(subject_id),
                  d60 = as.integer(outcome_60daydeath == 1 & intub_to_event <= HORIZON)) %>%
    dplyr::filter(subject_id %in% as.character(unique(data_reduced$subject_id))) %>%
    dplyr::mutate(strat = paste(ifelse(subject_id %in% omics_subj, "omics", "no_omics"), d60))
  
  make_folds <- function(strata, k, seed) {
    set.seed(seed)
    f <- integer(length(strata))
    for (s in unique(strata)) {
      ix <- which(strata == s)
      f[ix] <- sample(rep_len(seq_len(k), length(ix)))
    }
    f
  }
  jobs <- list()
  for (r in seq_len(CV_REPEATS)) {
    fid <- make_folds(strat_df$strat, CV_K, CV_SEED + r)
    for (k in seq_len(CV_K)) for (fm in CV_FEAT_MODES)
      jobs[[length(jobs) + 1]] <- list(rep = r, fold = k, feat_mode = fm,
                                       test = strat_df$subject_id[fid == k])
  }
  message("  ", length(jobs), " jobs")
  
  if (requireNamespace("future.apply", quietly = TRUE) && CV_WORKERS > 1 && !CV_SMOKE) {
    future::plan(future::multisession, workers = CV_WORKERS)
    cv_raw <- future.apply::future_lapply(jobs, run_cv_job, strat_df = strat_df,
                                          lms = CV_LANDMARKS, future.seed = TRUE,
                                          future.packages = c("survival", "rpart", "dplyr", "tidyr", "tibble"))
    future::plan(future::sequential)
  } else {
    cv_raw <- lapply(jobs, run_cv_job, strat_df = strat_df, lms = CV_LANDMARKS)
  }
  cv_all <- do.call(rbind, cv_raw)
  save_out(cv_all, if (CV_SMOKE) "CV_SMOKE_per_fold.csv" else "R1_3_R2_M1_M3_cv_per_fold.csv",
           "R1 (3); R1 (3b); R1 (4); R2 Majors 1 to 3; R4 optimism; Special summaries",
           "Out of fold metrics per repeat, fold, feature mode, landmark, mode, model")
  
  q <- function(x, p) quantile(x, p, na.rm = TRUE, names = FALSE)
  cv_sum <- cv_all %>%
    dplyr::group_by(feat_mode, landmark, mode, model) %>%
    dplyr::summarise(
      n_fits = dplyr::n(), median_test_events = median(events_test),
      dplyr::across(c(lr_chisq_per_df, idi_vs_ref, cindex, brier60, tdauc60, calib_abs_err),
                    list(mean = ~ mean(.x, na.rm = TRUE), sd = ~ sd(.x, na.rm = TRUE),
                         lo = ~ q(.x, .025), hi = ~ q(.x, .975))),
      .groups = "drop")
  save_out(cv_sum, if (CV_SMOKE) "CV_SMOKE_summary.csv" else "R1_3_R2_M1_M3_cv_summary.csv",
           "R1 (3); R1 (4); R2 Majors 1 to 3",
           "Mean, SD and 2.5 to 97.5 percentile of out of fold metrics across folds and repeats")
}

# ------------------------------------------------------------------------------
# WRITE MANIFEST AND NOTES
# ------------------------------------------------------------------------------
write.csv(manifest, file.path(OUT_DIR, "00_manifest.csv"), row.names = FALSE)
writeLines(c("Facts derived from the code and data for the response letter.", "", notes),
           file.path(OUT_DIR, "00_notes_for_response.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "00_sessionInfo.txt"))
message("\nDone. See ", OUT_DIR, "/00_manifest.csv")