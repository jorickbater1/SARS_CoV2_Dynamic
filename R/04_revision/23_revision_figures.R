# Revision figures from saved outputs.

suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
if (!exists("FIG_IN"))  FIG_IN  <- "revision_out"
if (!exists("FIG_EXT")) FIG_EXT <- file.path(FIG_IN, "ext")
FIG_OUT <- file.path(FIG_IN, "figures"); dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)

# ---- shared style -------------------------------------------------------------------
model_lab <- c(clinonly4 = "Clinical only", clin = "Clinical only",
               staged_apriori = "Staged (a priori)", parallel_apriori = "Parallel (a priori)",
               staged_half_bsv = "Staged (half and half)", parallel_half_bsv = "Parallel (half and half)",
               staged_hybrid = "Staged (hybrid)", staged_bsv25 = "Staged", parallel_bsv25 = "Parallel")
model_col <- c("Clinical only" = "#6E6E6E", "Parallel (a priori)" = "#C44E52", "Staged (a priori)" = "#7A5195",
               "Parallel (half and half)" = "#E39A9C", "Staged (half and half)" = "#B29BC8", "Staged (hybrid)" = "#4B2E6B",
               "Parallel" = "#C44E52", "Staged" = "#7A5195")
spec_lab <- c(LM_7 = "Day 7", LM_14 = "Day 14", LM_21 = "Day 21", S07_14_21 = "Stacked 7-21")
design_col <- c("5-fold CV x 5 (bootstrap CI)" = "#3B6FB6", "3-fold CV x 10" = "#7A5195",
                "Wave 2 patients (3-fold CV)" = "#C44E52", "Wave 1 to wave 2 holdout" = "#E69F00")
type_col <- c(gene = "#0072B2", taxon_clr = "#D55E00", taxon_presence = "#E69F00")
type_lab <- c(gene = "Host gene", taxon_clr = "Metagenomic (abundance)", taxon_presence = "Metagenomic (presence)")
theme_pub <- function(base = 14) theme_minimal(base_size = base) + theme(
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(color = "grey90"),
  axis.line = element_line(color = "black", linewidth = 0.5), axis.text = element_text(color = "black"),
  strip.text = element_text(face = "bold", size = base, hjust = 0),
  plot.title = element_blank(), plot.subtitle = element_blank(),        # titles go in the legends
  legend.position = "bottom", plot.tag = element_text(size = base + 4, face = "bold"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG_OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIG_OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  message("saved ", name)
}
rd <- function(f, dir = FIG_IN) { p <- file.path(dir, f); if (file.exists(p)) read.csv(p, stringsAsFactors = FALSE) else { message("missing ", p); NULL } }
# Only Fig 4 (consistent signals; no cross validation) is still made here; every out-of-fold figure
# now comes from 29_supp_oof_figures.R on the declared 10-fold design. Set FIG_ONLY to run others.
if (!exists("FIG_ONLY")) FIG_ONLY <- "Fig 4"
fig <- function(label, expr) { if (!label %in% FIG_ONLY) return(invisible(NULL))
  tryCatch(force(expr), error = function(e) message("FAILED ", label, ": ", conditionMessage(e))) }
specs <- names(spec_lab)
lm_factor <- function(x) factor(spec_lab[x], levels = spec_lab)

# ==============================================================================
# Fig 2: out-of-fold gains across designs
# ==============================================================================
fig("Fig 2", {
  MODELS <- c("staged_apriori", "parallel_apriori")
  ci <- rd("R19_bootstrap_ci.csv"); d3 <- rd("N4_D_cv3_summary.csv"); g <- rd("N4_G_temporal.csv"); au <- rd("R19_tdauc.csv")
  L <- list()
  if (!is.null(ci)) L$a <- ci %>% filter(model %in% MODELS) %>%
      transmute(spec, model, metric, est = estimate, lo = ci_lo, hi = ci_hi, design = "5-fold CV x 5 (bootstrap CI)")
  if (!is.null(d3)) L$b <- d3 %>% filter(model %in% MODELS, agg %in% c("pooled", "pooled_wave2"), metric %in% c("idi", "d_lr_tier", "d_cindex")) %>%
      transmute(spec, model, metric, est = mean, lo, hi,
                design = ifelse(agg == "pooled", "3-fold CV x 10", "Wave 2 patients (3-fold CV)"))
  if (!is.null(g)) L$c <- g %>% filter(model %in% MODELS, if ("eval_lm" %in% names(g)) eval_lm == "all" else TRUE) %>%
      select(spec, model, idi, d_lr_tier, d_cindex) %>% pivot_longer(c(idi, d_lr_tier, d_cindex), names_to = "metric", values_to = "est") %>%
      mutate(lo = NA_real_, hi = NA_real_, design = "Wave 1 to wave 2 holdout")
  D <- bind_rows(L) %>% filter(spec %in% specs) %>%
    mutate(Landmark = lm_factor(spec), Model = factor(model_lab[model], levels = model_lab[MODELS]),
           design = factor(design, levels = names(design_col)))
  pd <- position_dodge(width = 0.6)
  panel <- function(m, ylab) {
    ggplot(D %>% filter(metric == m), aes(Landmark, est, color = design)) +
      geom_hline(yintercept = 0, color = "grey30", linewidth = 0.5) +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.8, position = pd, na.rm = TRUE) +
      geom_point(size = 2.6, position = pd) +
      facet_wrap(~ Model, nrow = 1) + scale_color_manual(values = design_col, name = NULL, drop = FALSE) +
      labs(x = NULL, y = ylab) + theme_pub()
  }
  pa <- panel("d_lr_tier", expression(paste(Delta, " log-rank ", chi^2, " / df across tiers")))
  pb <- panel("idi", "IDI vs clinical tree")
  dc <- D %>% filter(metric == "d_cindex", design == "5-fold CV x 5 (bootstrap CI)") %>% mutate(what = "C index")
  if (!is.null(au)) dc <- bind_rows(dc, au %>% filter(model %in% MODELS, spec %in% specs) %>%
      transmute(spec, model, est = d_tdauc, lo = NA_real_, hi = NA_real_, Landmark = lm_factor(spec),
                Model = factor(model_lab[model], levels = model_lab[MODELS]), what = "Time-dependent AUC (60 days)"))
  pc <- ggplot(dc, aes(Landmark, est, color = what)) +
    geom_hline(yintercept = 0, color = "grey30", linewidth = 0.5) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.8, position = pd, na.rm = TRUE) +
    geom_point(size = 2.6, position = pd) + facet_wrap(~ Model, nrow = 1) +
    scale_color_manual(values = c("C index" = "#3B6FB6", "Time-dependent AUC (60 days)" = "#6E6E6E"), name = NULL) +
    labs(x = NULL, y = "Change vs clinical tree") + theme_pub()
  p <- (pa / pb / pc) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a",
    title = "Out-of-fold gain of integrated trees over the clinical tree",
    subtitle = "Every step refit inside training folds. Points: estimate; bars: 95% bootstrap CI (5-fold) or 2.5-97.5 percentile across repeats (3-fold).") &
    theme(plot.tag = element_text(size = 18, face = "bold"), legend.position = "bottom")
  save_fig(p, "Fig2_out_of_fold_gains", 11, 13)
})

# ==============================================================================
# Fig 3c: split recurrence across training folds
# ==============================================================================
fig("Fig 3c", {
  sf <- rd("N6_F_split_stability.csv"); if (is.null(sf)) stop("no split stability file")
  S <- sf %>% filter(model == "staged", spec %in% specs) %>% group_by(spec) %>% slice_max(freq, n = 10, with_ties = FALSE) %>% ungroup() %>%
    mutate(Landmark = lm_factor(spec), kind = ifelse(omics, "Omics", "Clinical"),
           v_lab = paste0(v, "___", spec))
  S$v_lab <- factor(S$v_lab, levels = S$v_lab[order(S$spec, S$freq)])
  p <- ggplot(S, aes(freq, v_lab, fill = kind)) + geom_col(width = 0.7) +
    facet_wrap(~ Landmark, scales = "free_y", nrow = 1) +
    scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
    scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
    scale_fill_manual(values = c(Clinical = "#6E6E6E", Omics = "#0072B2"), name = NULL) +
    labs(x = "Share of 150 training-fold trees using the variable as a split", y = NULL,
         title = "Split recurrence across training folds (staged tree)") + theme_pub(12) +
    theme(panel.grid.major.x = element_line(color = "grey90"), panel.grid.major.y = element_blank())
  save_fig(p, "Fig3c_split_recurrence", 14, 5)
})

# ==============================================================================
# Fig 4: consistent signals
# ==============================================================================
fig("Fig 4", {
  EXCL <- "coronavirus|SARS|Tenacibaculum"         # infecting virus and likely contaminant, excluded in 22 as well
  TAG <- if (file.exists(file.path(FIG_IN, "R22x_observed_features.csv"))) "R22x" else { message("R22x outputs missing: rerun 22 (exclusions)"); "R22" }
  fc <- rd("R21_feature_consistency.csv"); ob <- rd(paste0(TAG, "_observed_features.csv")); nu <- rd(paste0(TAG, "_consistency_null.csv"))
  fc <- fc %>% filter(!grepl(EXCL, feature, ignore.case = TRUE))
  if (is.null(fc)) stop("no feature consistency file")
  keep <- if (!is.null(ob)) ob$feature[ob$n_lm == 3 & ob$one_direction] else
    names(which(tapply(fc$criteria_met, fc$feature, sum, na.rm = TRUE) == 3))
  F <- fc %>% filter(feature %in% keep) %>%
    select(landmark, feature, type, log_hr, log_hr_wave1, log_hr_wave2) %>%
    pivot_longer(c(log_hr, log_hr_wave1, log_hr_wave2), names_to = "who", values_to = "b") %>%
    mutate(who = recode(who, log_hr = "All patients", log_hr_wave1 = "Wave 1", log_hr_wave2 = "Wave 2"),
           Landmark = factor(paste("Day", landmark), levels = paste("Day", c(7, 14, 21))),
           label = gsub("\\.", " ", sub("_clr$", "", feature)), label = sub("Severe acute respiratory syndrome related coronavirus", "SARS-CoV-2", label))
  ordr <- F %>% filter(who == "All patients") %>% group_by(label, type) %>% summarise(m = mean(b), .groups = "drop") %>% arrange(type, m)
  F$label <- factor(F$label, levels = ordr$label)
  pa <- ggplot(F, aes(exp(b), label, shape = who, color = type)) +
    geom_vline(xintercept = 1, color = "grey30", linewidth = 0.5) +
    geom_point(size = 2.4, position = position_dodge(width = 0.6)) +
    facet_wrap(~ Landmark, nrow = 1) + scale_x_log10() +
    scale_color_manual(values = type_col, labels = type_lab, name = NULL) +
    scale_shape_manual(values = c("All patients" = 16, "Wave 1" = 2, "Wave 2" = 0), name = NULL) +
    labs(x = "Hazard ratio for 60-day mortality (per SD; log scale)", y = NULL,
         title = "Features with the same direction at all three landmarks and in both waves") +
    theme_pub(12) + theme(panel.grid.major.x = element_line(color = "grey90"), panel.grid.major.y = element_line(color = "grey95"))
  # null distribution from checkpoints if available, else the summary line
  ckf <- list.files(file.path(FIG_IN, paste0(tolower(TAG), "_ck")), "^p_\\d+\\.rds$", full.names = TRUE); ckf <- ckf[basename(ckf) != "p_000.rds"]
  if (length(ckf)) {
    NC <- bind_rows(lapply(ckf, function(f) readRDS(f)$counts)) %>% filter(type %in% c("all", "gene", "taxon_clr"))
    OBS <- readRDS(file.path(FIG_IN, paste0(tolower(TAG), "_ck"), "p_000.rds"))$counts %>% filter(type %in% c("all", "gene", "taxon_clr"))
    lab3 <- c(all = "All features", gene = "Host genes", taxon_clr = "Metagenomic features (abundance)")
    NC$Type <- factor(lab3[NC$type], levels = lab3); OBS$Type <- factor(lab3[OBS$type], levels = lab3)
    pv <- nu %>% filter(table == "counts", type %in% names(lab3)) %>% mutate(Type = factor(lab3[type], levels = lab3), lab = paste0("p = ", formatC(p_all3, format = "f", digits = 2)))
    pb <- ggplot(NC, aes(all3_same_dir)) + geom_histogram(binwidth = 1, fill = "grey75", color = "white") +
      geom_vline(data = OBS, aes(xintercept = all3_same_dir), color = "#C44E52", linewidth = 1) +
      geom_text(data = pv, aes(x = -Inf, y = Inf, label = lab), hjust = -0.1, vjust = 1.5, size = 4, inherit.aes = FALSE) +
      scale_x_continuous(breaks = function(l) seq(0, ceiling(l[2]), by = max(1, ceiling(l[2] / 6)))) +
      facet_wrap(~ Type, scales = "free", nrow = 1) +
      labs(x = "Features consistent at all three landmarks", y = "Permutations",
           title = "Observed count (red) vs outcome-permutation null") + theme_pub(12)
  } else pb <- NULL
  p <- if (is.null(pb)) pa else (pa / pb) + plot_layout(heights = c(2.2, 1)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 18, face = "bold"))
  save_fig(p, "Fig4_consistent_signals", 13, 10)
})

# ==============================================================================
# Fig 7: generalizability (TEDDY, HMP2, simulation)
# ==============================================================================
fig("Fig 7", {
  xs <- rd("X_cv_summary.csv", FIG_EXT); sm <- rd("X_sim_summary.csv", FIG_EXT)
  out <- list()
  if (!is.null(xs)) {
    X <- xs %>% filter(model %in% c("staged_bsv25", "parallel_bsv25"), metric %in% c("idi", "d_cindex")) %>%
      mutate(Model = factor(model_lab[model], levels = c("Staged", "Parallel")),
             Metric = factor(recode(metric, idi = "IDI", d_cindex = "Change in C index"), levels = c("IDI", "Change in C index")),
             Spec = ifelse(grepl("^S_", spec), "Stacked", paste0(ifelse(cohort == "TEDDY", "Year ", "Week "), sub("LM_", "", spec))))
    X$Spec <- factor(X$Spec, levels = unique(X$Spec[order(grepl("Stacked", X$Spec), suppressWarnings(as.numeric(sub("\\D+", "", X$Spec))))]))
    out$a <- ggplot(X, aes(Spec, mean, color = Model)) + geom_hline(yintercept = 0, color = "grey30", linewidth = 0.5) +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.8, position = position_dodge(0.5)) +
      geom_point(size = 2.6, position = position_dodge(0.5)) + facet_grid(Metric ~ cohort, scales = "free") +
      scale_color_manual(values = model_col, name = NULL) +
      labs(x = NULL, y = "Gain over clinical tree (out of fold)", title = "Same pipeline in TEDDY and HMP2",
           subtitle = "Top 25 BSV features per block chosen in each training fold; bars: 2.5-97.5 percentile across 10 repeats") + theme_pub(12)
  }
  if (!is.null(sm)) {
    S <- sm %>% filter(model == "staged_bsv25") %>%
      mutate(Scenario = factor(recode(scenario, omics_signal = "Omics signal", clinical_only = "Clinical signal only", null = "No signal"),
                               levels = c("Omics signal", "Clinical signal only", "No signal")),
             N = factor(ifelse(n_label == "real", paste0(n, " (real)"), n_label), levels = unique(ifelse(n_label == "real", paste0(n, " (real)"), n_label)[order(n)])),
             se = sd / sqrt(seeds))
    sc_col <- c("Omics signal" = "#7A5195", "Clinical signal only" = "#6E6E6E", "No signal" = "#3B6FB6")
    out$b <- ggplot(S %>% filter(metric == "idi"), aes(N, mean, color = Scenario, group = Scenario)) +
      geom_hline(yintercept = 0, color = "grey30", linewidth = 0.5) +
      geom_line(linewidth = 1.1) + geom_errorbar(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), width = 0, linewidth = 0.8) +
      geom_point(size = 2.6) + scale_color_manual(values = sc_col, name = NULL) +
      labs(x = "Patients (plasmode simulation on real HMP2 omics)", y = "IDI vs clinical tree (staged)",
           title = "Simulation: gain appears only with real omics signal and enough events") + theme_pub(12)
    out$c <- ggplot(S %>% filter(metric == "planted_split_rate"), aes(N, mean, color = Scenario, group = Scenario)) +
      geom_line(linewidth = 1.1) + geom_point(size = 2.6) + scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
      scale_color_manual(values = sc_col, name = NULL) +
      labs(x = "Patients", y = "Trees splitting on a planted feature", title = "Recovery of planted features") + theme_pub(12)
  }
  if (!length(out)) stop("no external cohort files")
  p <- wrap_plots(out, ncol = 1, heights = c(1.4, 1, 0.8)[seq_along(out)]) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 18, face = "bold"))
  save_fig(p, "Fig7_generalizability", 11, 14)
})

# ==============================================================================
# Supplementary figures
# ==============================================================================
fig("S calibration", {
  cl <- rd("N4_F_calibration_by_tier.csv"); if (is.null(cl)) stop("no calibration file")
  C <- cl %>% filter(model %in% c("clinonly4", "staged_apriori", "parallel_apriori"), spec %in% specs) %>%
    mutate(Model = model_lab[model], Landmark = lm_factor(spec))
  p <- ggplot(C, aes(mean_pred, observed_km, color = Model)) + geom_abline(linetype = "dashed", color = "grey40") +
    geom_line(linewidth = 1) + geom_point(aes(size = n)) + facet_wrap(~ Landmark, nrow = 1) +
    scale_color_manual(values = model_col, name = NULL) + scale_size_area(max_size = 5, guide = "none") +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Mean predicted 60-day risk (tertile of out-of-fold risk)", y = "Observed risk (Kaplan-Meier)",
         title = "Calibration by risk tertile, out of fold (5-fold CV x 5)") + theme_pub(12)
  save_fig(p, "S_calibration_by_tier", 13, 5)
})

fig("S permutation", {
  ff <- list.files(file.path(FIG_IN, "night4_ck"), "^E_perm_\\d+\\.rds$", full.names = TRUE)
  if (!length(ff)) stop("no permutation checkpoints")
  E <- bind_rows(lapply(ff, readRDS)) %>% filter(model == "staged_apriori", spec %in% specs) %>% mutate(Landmark = lm_factor(spec))
  pv <- rd("N4_E_permutation.csv")
  E2 <- E %>% pivot_longer(c(idi, d_lr_tier), names_to = "metric") %>% mutate(Metric = recode(metric, idi = "IDI", d_lr_tier = "Delta log-rank chi2/df"))
  obs <- E2 %>% filter(perm == 0)
  p <- ggplot(E2 %>% filter(perm > 0), aes(value)) + geom_histogram(bins = 30, fill = "grey75", color = "white") +
    geom_vline(data = obs, aes(xintercept = value), color = "#C44E52", linewidth = 1) +
    facet_grid(Metric ~ Landmark, scales = "free") +
    labs(x = "Gain of staged tree (a priori) over clinical tree", y = "Permutations",
         title = paste0("Out-of-fold permutation test (", sum(E$perm > 0 & E$spec == "LM_14"), " permutations, whole pipeline refit)"),
         subtitle = "Red: observed. Omics profiles shuffled across patients.") + theme_pub(12)
  save_fig(p, "S_permutation_null", 13, 6)
})

fig("S random features", {
  ff <- list.files(file.path(FIG_IN, "night6_ck"), "^R_\\d+\\.rds$", full.names = TRUE)
  E <- bind_rows(lapply(list.files(file.path(FIG_IN, "night4_ck"), "^E_perm_000\\.rds$", full.names = TRUE), readRDS))
  if (!length(ff) || !nrow(E)) stop("no random-feature or observed checkpoints")
  R <- bind_rows(lapply(ff, readRDS)) %>% filter(model == "staged_random", spec %in% specs) %>%
    pivot_longer(c(idi, d_lr_tier), names_to = "metric") %>% mutate(Landmark = lm_factor(spec))
  O <- E %>% filter(model == "staged_apriori", spec %in% specs) %>% pivot_longer(c(idi, d_lr_tier), names_to = "metric") %>% mutate(Landmark = lm_factor(spec))
  R$Metric <- recode(R$metric, idi = "IDI", d_lr_tier = "Delta log-rank chi2/df"); O$Metric <- recode(O$metric, idi = "IDI", d_lr_tier = "Delta log-rank chi2/df")
  p <- ggplot(R, aes(value)) + geom_histogram(bins = 30, fill = "grey75", color = "white") +
    geom_vline(data = O, aes(xintercept = value), color = "#7A5195", linewidth = 1) +
    facet_grid(Metric ~ Landmark, scales = "free") +
    labs(x = "Gain of staged tree over clinical tree", y = "Random feature sets",
         title = paste0("A priori features (purple) vs ", length(unique(R$draw)), " random feature sets of the same size"),
         subtitle = "Same folds, whole pipeline refit for every set") + theme_pub(12)
  save_fig(p, "S_random_features", 13, 6)
})

fig("S sensitivity", {
  d3 <- rd("N4_D_cv3_summary.csv"); v <- rd("N5_V_vent_summary.csv"); ts <- rd("N5_T_treesize_summary.csv")
  pick <- function(x, lab, agg = "pooled") if (is.null(x)) NULL else x %>%
    filter(agg == !!agg, model == "staged_apriori", metric %in% c("d_lr_tier", "idi", "d_cindex"), spec %in% specs) %>%
    transmute(spec, metric, mean, lo, hi, analysis = if (is.function(lab)) lab(design) else lab)
  Z <- bind_rows(pick(d3, "Reference (3-fold CV x 10)"), pick(d3, "Wave 2 patients only", "pooled_wave2"),
                 pick(v, "Ventilated at landmark"),
                 pick(ts, function(d) recode(d, cv3_deep = "Deeper trees (+1 level)", cv3_bigleaf = "Larger leaves (>= 15)"))) %>%
    mutate(Landmark = lm_factor(spec), Metric = factor(recode(metric, d_lr_tier = "Delta log-rank chi2/df", idi = "IDI", d_cindex = "Change in C index"),
                           levels = c("Delta log-rank chi2/df", "IDI", "Change in C index")),
           analysis = factor(analysis, levels = rev(c("Reference (3-fold CV x 10)", "Wave 2 patients only", "Ventilated at landmark", "Larger leaves (>= 15)", "Deeper trees (+1 level)"))))
  p <- ggplot(Z, aes(mean, analysis)) + geom_vline(xintercept = 0, color = "grey30", linewidth = 0.5) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0, linewidth = 0.8, color = "#7A5195") +
    geom_point(size = 2.4, color = "#7A5195") + facet_grid(Landmark ~ Metric, scales = "free_x") +
    labs(x = "Gain of staged tree (a priori) over clinical tree; bars: 2.5-97.5 percentile across repeats", y = NULL,
         title = "Sensitivity analyses, out of fold") + theme_pub(12) + theme(panel.grid.major.x = element_line(color = "grey90"))
  save_fig(p, "S_sensitivity", 13, 9)
})

fig("S subgroups", {
  sg <- rd("R19_subgroups.csv"); if (is.null(sg)) stop("no subgroup file")
  G <- sg %>% filter(model == "staged_apriori", spec %in% specs) %>%
    pivot_longer(c(idi, d_lr_tier, d_cindex), names_to = "metric") %>%
    mutate(Landmark = lm_factor(spec), Metric = factor(recode(metric, d_lr_tier = "Delta log-rank chi2/df", idi = "IDI", d_cindex = "Change in C index"),
                           levels = c("Delta log-rank chi2/df", "IDI", "Change in C index")),
           level = paste0(level, " (", events, " deaths)"))
  p <- ggplot(G, aes(value, level, color = subgroup)) + geom_vline(xintercept = 0, color = "grey30", linewidth = 0.5) +
    geom_point(size = 2.4) + facet_grid(Landmark ~ Metric, scales = "free") +
    scale_color_manual(values = c(age_group = "#3B6FB6", sex = "#C44E52", wave = "#E69F00"), guide = "none") +
    labs(x = "Gain of staged tree (a priori) over clinical tree, out of fold (5-fold CV x 5)", y = NULL,
         title = "Subgroups (descriptive)") + theme_pub(11)
  save_fig(p, "S_subgroups", 13, 11)
})

message("Figures written to ", FIG_OUT)
