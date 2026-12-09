# Out-of-fold versions of Figs. 2, 5 and 6 (supplement).

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggrepel); library(survival)
  library(ggalluvial); library(survminer); library(patchwork); library(purrr)
})
OUT_DIR <- "revision_out"; FIG_OUT <- file.path(OUT_DIR, "figures")
dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)
SANKEY_REP <- 1                                   # repeat shown in the Sankeys (counts in text are means over repeats)
LMS <- c(LM_7 = 7, LM_14 = 14, LM_21 = 21)

# ---- held-out predictions ----------------------------------------------------
P10 <- bind_rows(lapply(list.files(file.path(OUT_DIR, "cv10_ck"), "^r\\d+\\.rds$", full.names = TRUE), readRDS)) %>%
  filter(model %in% c("clinonly4", "staged_apriori", "parallel_apriori"), spec %in% names(LMS)) %>%
  mutate(status = as.integer(status == 1), lm = unname(LMS[spec]), subject_id = as.character(subject_id))

tier3 <- function(x) {                            # same rule as the manuscript: lowest node low, highest high, rest medium
  x <- as.character(x); lx <- tolower(x)
  if (all(lx[!is.na(lx)] %in% c("low", "medium", "intermediate", "high"))) return(ifelse(lx == "intermediate", "medium", lx))
  v <- suppressWarnings(as.numeric(x)); out <- rep("medium", length(v))
  out[v == min(v, na.rm = TRUE)] <- "low"; out[v == max(v, na.rm = TRUE)] <- "high"; out[is.na(v)] <- NA; out
}
P10 <- P10 %>% group_by(rep, fold, spec, model) %>% mutate(tier3 = tier3(tier)) %>% ungroup()

lr_df <- function(t, s, g) {                      # log-rank chi2 / df across held-out tiers
  g <- droplevels(factor(g)); if (nlevels(g) < 2) return(NA_real_)
  t <- pmin(t, 60); s <- ifelse(t >= 60, 0L, s)
  sd <- tryCatch(survdiff(Surv(t, s) ~ g), error = function(e) NULL)
  if (is.null(sd)) NA_real_ else sd$chisq / (nlevels(g) - 1)
}

# ---- labels and colours (as in the original figures) ---------------------------
lab  <- c(clinonly4 = "Clinical Only", parallel_apriori = "Parallel Int.", staged_apriori = "Staged Int.")
cols <- c("Clinical Only" = "#6E6E6E", "Parallel Int." = "#C44E52", "Staged Int." = "#7A5195")
theme_orig <- function() theme_minimal(base_size = 14) + theme(
  legend.position = "none", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(color = "grey90"), axis.line = element_line(color = "black", linewidth = 0.5),
  axis.text = element_text(color = "black"), strip.text = element_text(face = "bold", size = 14, hjust = 0),
  plot.title = element_blank(), plot.subtitle = element_blank(), plot.tag = element_text(size = 18, face = "bold"))
save2 <- function(p, name, w, h) {
  ggsave(file.path(FIG_OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIG_OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
}

# ==============================================================================
# A. Fig 2 analogue: out-of-fold log-rank chi2/df (a) and IDI gain (b)
# ==============================================================================
LR <- P10 %>% group_by(rep, spec, lm, model) %>% summarise(lr = lr_df(time, status, tier3), .groups = "drop") %>%
  group_by(lm, model) %>% summarise(lr_mean = mean(lr, na.rm = TRUE), lr_lo = quantile(lr, .025, na.rm = TRUE),
                                    lr_hi = quantile(lr, .975, na.rm = TRUE), .groups = "drop") %>%
  mutate(tree_label = factor(lab[model], levels = lab), line_style = ifelse(model == "clinonly4", "Baseline", "Novel"))
write.csv(LR, file.path(OUT_DIR, "S29_oof_logrank_by_model.csv"), row.names = FALSE)

p_lr <- ggplot(LR, aes(lm, lr_mean, group = tree_label, color = tree_label)) +
  geom_ribbon(aes(ymin = lr_lo, ymax = lr_hi, fill = tree_label), alpha = 0.12, color = NA) +
  geom_line(aes(linetype = line_style), linewidth = 1.2) +
  geom_point(size = 2.5, color = "white") + geom_point(size = 1.5) +
  geom_text_repel(data = ~ filter(.x, lm == max(lm)), aes(label = tree_label), nudge_x = 1.5, direction = "y",
                  hjust = 0, fontface = "bold", size = 4, segment.size = 0.2, segment.color = "grey50") +
  scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
  scale_linetype_manual(values = c(Baseline = "dotted", Novel = "solid")) +
  scale_x_continuous(breaks = unname(LMS), limits = c(7, 26)) +
  labs(x = "Landmark Time (days)", y = expression(paste("Log-rank ", chi^2, " / df"))) + theme_orig()

G <- read.csv(file.path(OUT_DIR, "C27_cv10_gains.csv")) %>%
  filter(analysis == "10-fold x 20 (declared)", metric == "idi", spec %in% names(LMS)) %>%
  mutate(lm = unname(LMS[spec]), tree_label = factor(lab[model], levels = lab))
G <- bind_rows(G, data.frame(lm = LMS, estimate = 0, ci_lo = 0, ci_hi = 0,
                             tree_label = factor("Clinical Only", levels = lab))) %>%
  mutate(line_style = ifelse(tree_label == "Clinical Only", "Baseline", "Novel"))

p_idi <- ggplot(G, aes(lm, estimate, group = tree_label, color = tree_label)) +
  geom_hline(yintercept = 0, color = "grey30", linewidth = 0.5) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi, fill = tree_label), alpha = 0.15, color = NA) +
  geom_line(aes(linetype = line_style), linewidth = 1.2) +
  geom_point(size = 2.5, color = "white") + geom_point(size = 1.5) +
  geom_text_repel(data = ~ filter(.x, lm == max(lm), tree_label != "Clinical Only"), aes(label = tree_label),
                  nudge_x = 1.5, direction = "y", hjust = 0, fontface = "bold", size = 4, segment.size = 0.2, segment.color = "grey50") +
  scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
  scale_linetype_manual(values = c(Baseline = "dotted", Novel = "solid")) +
  scale_x_continuous(breaks = unname(LMS), limits = c(7, 26)) +
  labs(x = "Landmark Time (days)", y = "IDI (Gain over Clinical Model)") + theme_orig()

save2(p_lr, "SuppFig_OOF_logrank", 8, 6); save2(p_idi, "SuppFig_OOF_IDI", 8, 6)
save2(p_lr + p_idi + plot_annotation(tag_levels = "a"), "SuppFig_OOF_Fig2", 14, 6)

# ==============================================================================
# B. Fig 5 analogue: clinical vs parallel (and staged) tiers per landmark, one repeat
# ==============================================================================
S1 <- P10 %>% filter(rep == SANKEY_REP) %>% select(subject_id, lm, model, tier3, time, status)
W <- S1 %>% select(subject_id, lm, model, tier3) %>% pivot_wider(names_from = model, values_from = tier3) %>%
  filter(!is.na(clinonly4)) %>%
  transmute(subject_id, Landmark = factor(paste("Day", lm), levels = paste("Day", LMS)),
            Clinical = clinonly4, Parallel = parallel_apriori, Staged = staged_apriori)
L5 <- to_lodes_form(W, key = "Model", value = "Risk", id = "subject_id", axes = c("Clinical", "Parallel", "Staged"))
levels(L5$Model) <- c("Clinical", "Clinical+Omics (Parallel)", "Clinical+Omics (Staged)")
L5$Risk <- factor(tools::toTitleCase(as.character(L5$Risk)), levels = c("Low", "Medium", "High"))
cols_risk <- c(Low = "#59A14F", Medium = "#F28E2B", High = "#4E79A7")
p5 <- ggplot(L5, aes(x = Model, stratum = Risk, alluvium = subject_id, fill = Risk, label = Risk)) +
  geom_flow(stat = "alluvium", lode.guidance = "frontback", color = "gray", alpha = 0.5) +
  geom_stratum(width = 1/3, color = "black") + scale_fill_manual(values = cols_risk) +
  facet_grid(Landmark ~ ., scales = "free_y", space = "free_y") +
  labs(x = "", y = "Number of Patients") + theme_bw() +
  theme(strip.text.y = element_text(angle = 0, face = "bold", size = 11),
        axis.text.x = element_text(face = "bold", size = 11), legend.position = "bottom")
ggsave(file.path(FIG_OUT, "SuppFig_OOF_Sankey_reclass.png"), p5, width = 8, height = 8, dpi = 300, bg = "white")

# ==============================================================================
# C. Fig 6 analogue: parallel-tree trajectory day 7 -> 14 -> 21 with KM thumbnails, one repeat
# ==============================================================================
outc <- P10 %>% group_by(subject_id) %>% summarise(time = max(time), status = max(status), .groups = "drop")
TR <- S1 %>% filter(model == "parallel_apriori") %>% select(subject_id, lm, tier3) %>%
  mutate(tier3 = tools::toTitleCase(tier3)) %>%
  pivot_wider(names_from = lm, values_from = tier3, names_prefix = "Risk_LM_") %>% left_join(outc, by = "subject_id")
fill_status <- function(r, tp, o, t) ifelse(is.na(r), ifelse(t <= tp, ifelse(o == 1, "Died", "Extubated"), "Censored/Missing"), r)
TR <- TR %>% mutate(Risk_LM_14 = fill_status(Risk_LM_14, 14, status, time),
                    Risk_LM_21 = fill_status(Risk_LM_21, 21, status, time)) %>% filter(!is.na(Risk_LM_7))
L6 <- to_lodes_form(TR, key = "Timepoint", value = "Status", id = "subject_id", axes = c("Risk_LM_7", "Risk_LM_14", "Risk_LM_21"))
L6$Timepoint <- factor(L6$Timepoint, levels = c("Risk_LM_7", "Risk_LM_14", "Risk_LM_21"), labels = c("Day 7", "Day 14", "Day 21"))
L6$Status <- factor(L6$Status, levels = c("Extubated", "Low", "Medium", "High", "Died", "Censored/Missing"))
cols_dynamic <- c(Low = "#59A14F", Medium = "#F28E2B", High = "#4E79A7", Extubated = "#e7298a", Died = "#000000", "Censored/Missing" = "gray90")
p6 <- ggplot(L6, aes(x = Timepoint, stratum = Status, alluvium = subject_id, fill = Status, label = Status)) +
  geom_flow(stat = "alluvium", lode.guidance = "frontback", color = "gray50", alpha = 0.6) +
  geom_stratum(width = 1/3, color = "black", alpha = 0.9) + scale_fill_manual(values = cols_dynamic) +
  labs(x = "", y = "Number of Patients") + theme_minimal() +
  theme(axis.text.x = element_text(face = "bold", size = 12), legend.position = "bottom",
        legend.title = element_blank(), panel.grid.major.x = element_blank())

make_mini_km <- function(lm_t) {                  # KM by held-out tier, time from the landmark
  d <- S1 %>% filter(model == "parallel_apriori", lm == lm_t) %>%
    transmute(time = time - lm_t, status, risk = factor(tools::toTitleCase(tier3), levels = c("Low", "Medium", "High"))) %>%
    filter(time >= 0) %>% droplevels()
  fit <- survfit(Surv(time, status) ~ risk, data = d)
  pal <- unname(cols_risk[sub("risk=", "", names(fit$strata))])
  ggsurvplot(fit, data = d, palette = pal, conf.int = FALSE, censor = FALSE, size = 0.85,
             legend = "none", xlab = "Days from landmark", ylab = "Survival")$plot +
    coord_cartesian(ylim = c(0, 1), xlim = c(0, 60 - lm_t)) +
    scale_y_continuous(breaks = c(0, 0.5, 1)) + theme_minimal(base_size = 9) +
    theme(legend.position = "none", panel.grid.minor = element_blank(), panel.border = element_rect(color = "gray75", fill = NA, linewidth = 0.3),
          axis.text = element_text(color = "black"), plot.margin = margin(2, 2, 2, 2))
}
top_row <- wrap_plots(map(LMS, make_mini_km), nrow = 1) & theme(plot.margin = margin(2, 10, 2, 10))
ragg::agg_png(file.path(FIG_OUT, "SuppFig_OOF_Sankey_trajectory_KM.png"), width = 9, height = 8.5, units = "in", res = 300)
print(top_row / p6 + plot_layout(heights = c(0.9, 4))); dev.off()



# ==============================================================================
# D. Further supplementary figures, all on the declared 10-fold design
# ==============================================================================
rd <- function(f, dir = OUT_DIR) { p <- file.path(dir, f); if (file.exists(p)) read.csv(p, stringsAsFactors = FALSE) else { message("missing ", p); NULL } }
fig <- function(label, expr) tryCatch(force(expr), error = function(e) message("skipped ", label, ": ", conditionMessage(e)))
spec_lab <- c(LM_7 = "Day 7", LM_14 = "Day 14", LM_21 = "Day 21", S07_14_21 = "Stacked 7-21")
mlab2 <- c(clinonly4 = "Clinical only", staged_apriori = "Staged", parallel_apriori = "Parallel")
mcol2 <- c("Clinical only" = "#6E6E6E", "Staged" = "#7A5195", "Parallel" = "#C44E52")
metric_lab <- c(d_lr_tier = "\u0394 log-rank \u03c7\u00b2/df", idi = "IDI", d_cindex = "Change in C index")
theme_s <- function(base = 12) theme_orig() + theme(legend.position = "bottom", legend.title = element_blank(),
  strip.text = element_text(face = "bold", size = base, hjust = 0), axis.text = element_text(size = base - 1, color = "black"))

fig("calibration", {
  CA <- rd("N10_calibration.csv"); if (is.null(CA)) stop("run 31 (SUM)")
  CA <- CA %>% mutate(Landmark = factor(spec_lab[spec], levels = spec_lab), Model = factor(mlab2[model], levels = mlab2))
  p <- ggplot(CA, aes(pred, obs, color = Model)) + geom_abline(linetype = "dashed", color = "grey40") +
    geom_errorbar(aes(ymin = pmax(0, obs - 1.96 * sqrt(obs * (1 - obs) / n)), ymax = pmin(1, obs + 1.96 * sqrt(obs * (1 - obs) / n))),
                  width = 0.02, linewidth = 0.5) +   # approximate 95% CI (binomial, ignores censoring)
    geom_line(linewidth = 0.9) + geom_point(size = 3) + facet_wrap(~ Landmark, nrow = 1) +
    scale_color_manual(values = mcol2) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Mean predicted 60-day risk (tertile of held-out risk)", y = "Observed risk (Kaplan-Meier)") + theme_s()
  save2(p, "SuppFig_calibration", 12, 5)
})

fig("sensitivity", {
  G <- rd("C27_cv10_gains.csv"); if (is.null(G)) stop("C27_cv10_gains.csv missing")
  G <- G %>% filter(analysis == "10-fold x 20 (declared)") %>% mutate(analysis = "Main analysis (10-fold CV x 20)")
  Z <- bind_rows(G, rd("N10_wave2.csv"), rd("N10_ventilated.csv"), rd("N10_treesize.csv")) %>%
    filter(model == "staged_apriori", metric %in% names(metric_lab), spec %in% names(spec_lab)) %>%
    mutate(Landmark = factor(spec_lab[spec], levels = spec_lab), Metric = factor(metric_lab[metric], levels = metric_lab),
           analysis = factor(analysis, levels = rev(c("Main analysis (10-fold CV x 20)", "Wave 2 patients only", "Ventilated at landmark",
                                                      "Larger leaves (>= 15)", "Deeper trees (+1 level)"))))
  p <- ggplot(Z, aes(estimate, analysis)) + geom_vline(xintercept = 0, color = "grey30", linewidth = 0.5) +
    geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), orientation = "y", width = 0, linewidth = 0.8, color = "#7A5195") +
    geom_point(size = 2.4, color = "#7A5195") + facet_grid(Landmark ~ Metric, scales = "free_x") +
    labs(x = "Gain of the staged tree over the clinical tree (95% patient bootstrap CI)", y = NULL) +
    theme_s() + theme(panel.grid.major.x = element_line(color = "grey90"))
  save2(p, "SuppFig_sensitivity", 13, 9)
})

fig("subgroups", {
  SG <- rd("N10_subgroups.csv"); if (is.null(SG)) stop("run 31 (SUM)")
  SG <- SG %>% filter(model == "staged_apriori", spec %in% names(spec_lab)) %>%
    pivot_longer(c(d_lr_tier, idi, d_cindex), names_to = "metric", values_to = "value") %>%
    mutate(Landmark = factor(spec_lab[spec], levels = spec_lab), Metric = factor(metric_lab[metric], levels = metric_lab),
           row = paste0(level, " (", events, " deaths)"), subgroup = recode(subgroup, age_group = "Age", sex = "Sex", wave = "Wave"))
  p <- ggplot(SG, aes(value, row, color = subgroup)) + geom_vline(xintercept = 0, color = "grey30", linewidth = 0.5) +
    geom_point(size = 2.4) + facet_grid(Landmark ~ Metric, scales = "free", space = "free_y") +
    scale_color_manual(values = c(Age = "#3B6FB6", Sex = "#C44E52", Wave = "#E69F00")) +
    labs(x = "Gain of the staged tree over the clinical tree (mean over 20 repeats of 10-fold CV)", y = NULL) + theme_s()
  save2(p, "SuppFig_subgroups", 13, 11)
})

fig("split recurrence", {
  F <- rd("N10_split_recurrence.csv"); if (is.null(F)) stop("run 31 (SPL)")
  F <- F %>% filter(grepl("staged", model), spec %in% names(spec_lab)) %>% group_by(spec) %>% slice_max(freq, n = 10, with_ties = FALSE) %>% ungroup() %>%
    mutate(Landmark = factor(spec_lab[spec], levels = spec_lab), Type = ifelse(omics, "Omics", "Clinical"),
           v = recode(v, fio2_max = "FiO2 (max)", peak_airway_pressure_max = "Peak airway pressure (max)", age = "Age", ecmo = "ECMO",
                      aptt_min = "aPTT (min)", rr_max = "Respiratory rate (max)", sofa = "SOFA", peep_max = "PEEP (max)"),
           v_ord = paste(v, spec, sep = "___"))
  F$v_ord <- factor(F$v_ord, levels = F$v_ord[order(F$spec, F$freq)])
  p <- ggplot(F, aes(freq, v_ord, fill = Type)) + geom_col(width = 0.7) + facet_wrap(~ Landmark, scales = "free_y", nrow = 1) +
    scale_y_discrete(labels = function(x) sub("___.*$", "", x)) + scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
    scale_fill_manual(values = c(Clinical = "#6E6E6E", Omics = "#0072B2")) +
    labs(x = "Share of 150 training-fold trees (10-fold CV x 15) using the variable as a split", y = NULL) + theme_s()
  save2(p, "SuppFig_split_recurrence", 14, 5)
})

fig("random features", {
  E <- rd("N10_random_draws.csv"); if (is.null(E)) stop("run 31 (RND)")
  E <- E %>% filter(model == "staged_apriori", spec %in% names(spec_lab)) %>% pivot_longer(c(d_lr_tier, idi), names_to = "metric", values_to = "value") %>%
    mutate(Landmark = factor(spec_lab[spec], levels = spec_lab), Metric = factor(metric_lab[metric], levels = metric_lab))
  p <- ggplot(filter(E, draw > 0), aes(value)) + geom_histogram(bins = 30, fill = "grey75", color = "white") +
    geom_vline(data = filter(E, draw == 0), aes(xintercept = value), color = "#7A5195", linewidth = 1.1) +
    facet_wrap(Metric ~ Landmark, scales = "free", nrow = 2) + labs(x = "Gain of the staged tree over the clinical tree", y = "Random feature sets") + theme_s()
  save2(p, "SuppFig_random_features", 13, 6)
})

fig("permutation", {
  ff <- list.files(file.path(OUT_DIR, "night9_ck"), "^PERM_\\d+\\.rds$", full.names = TRUE); if (!length(ff)) stop("night 9 PERM checkpoints missing")
  E <- bind_rows(lapply(ff, readRDS)) %>% mutate(hr = exp(log_hr), Model = factor(mlab2[model], levels = mlab2)) %>%
    pivot_longer(c(d_lr_tier_14, hr), names_to = "stat", values_to = "value") %>%
    mutate(Stat = factor(recode(stat, d_lr_tier_14 = "Day 14 \u0394 log-rank \u03c7\u00b2/df", hr = "Time-aware HR per SD (days 7-21)"),
                         levels = c("Day 14 \u0394 log-rank \u03c7\u00b2/df", "Time-aware HR per SD (days 7-21)")))
  p <- ggplot(filter(E, perm > 0), aes(value)) + geom_histogram(bins = 30, fill = "grey75", color = "white") +
    geom_vline(data = filter(E, perm == 0), aes(xintercept = value), color = "#C44E52", linewidth = 1.1) +
    facet_grid(Model ~ Stat, scales = "free") + labs(x = "Statistic with permuted omics (grey) and observed (red)", y = "Permutations") + theme_s()
  save2(p, "SuppFig_permutation", 12, 6)
})

fig("external and simulation", {
  X <- rd("N9_EXT_cv10.csv"); H <- rd("N9_EXT_time_aware_HR.csv"); S <- rd("N9_SIM_hr_and_cv.csv")
  if (is.null(X) || is.null(H)) stop("night 9 EXT CSVs missing")
  wk <- function(s) ifelse(grepl("^S_", s), "Stacked", ifelse(s %in% c("LM_2", "LM_2.5", "LM_3"), paste("Year", sub("LM_", "", s)), paste("Week", sub("LM_", "", s))))
  ml <- c(staged_bsv25 = "Staged", parallel_bsv25 = "Parallel"); mc <- c(Staged = "#7A5195", Parallel = "#C44E52")
  XA <- X %>% filter(scenario == "full", model %in% names(ml), metric %in% c("idi", "d_cindex")) %>%
    mutate(Model = factor(ml[model], levels = ml), Spec = factor(wk(spec), levels = c("Week 8", "Week 12", "Week 16", "Year 2", "Year 2.5", "Year 3", "Stacked")),
           Metric = factor(recode(metric, idi = "IDI", d_cindex = "Change in C index"), levels = c("IDI", "Change in C index")))
  pa <- ggplot(XA, aes(Spec, mean, color = Model)) + geom_hline(yintercept = 0, color = "grey30") +
    geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5)) +
    facet_grid(Metric ~ cohort, scales = "free") + scale_color_manual(values = mc) +
    labs(x = NULL, y = "Gain over the clinical tree (out of fold)") + theme_s()
  scen <- c(full = "", half_no_omics = " (half without omics)", one_sample = " (one sample carried forward)")
  HB <- H %>% filter(model %in% names(ml)) %>% mutate(Model = factor(ml[model], levels = ml), Cohort = paste0(cohort, scen[scenario]))
  HB$Cohort <- factor(HB$Cohort, levels = rev(c("HMP2", "TEDDY", "TEDDY (half without omics)", "TEDDY (one sample carried forward)")))
  pb <- ggplot(HB, aes(hr, Cohort, color = Model)) + geom_vline(xintercept = 1, color = "grey30") +
    geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), position = position_dodge(width = 0.5)) +
    scale_x_log10(breaks = c(0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4)) +
    scale_color_manual(values = mc) +
    labs(x = "Time-aware hazard ratio per SD of integrated-tree risk, adjusted for clinical-tree risk", y = NULL) + theme_s()
  p <- pa / pb + plot_layout(heights = c(1.3, 0.8))
  if (!is.null(S)) {
    SC <- S %>% filter(k == 10, model %in% names(ml)) %>% mutate(Model = factor(ml[model], levels = ml),
      Scenario = factor(recode(scenario, null = "No signal", clinical_only = "Clinical signal only", omics_signal = "Omics signal"),
                        levels = c("No signal", "Clinical signal only", "Omics signal")), N = paste0("n = ", n))
    pc <- ggplot(SC, aes(Scenario, hr_test_rejects, fill = Model)) + geom_col(position = position_dodge(width = 0.7), width = 0.6) +
      geom_hline(yintercept = 0.05, linetype = "dashed", color = "grey30") + facet_wrap(~ N) +
      scale_fill_manual(values = mc) + scale_y_continuous(labels = scales::percent) +
      labs(x = NULL, y = "Cohorts with HR test p < 0.05") + theme_s()
    p <- pa / pb / pc + plot_layout(heights = c(1.3, 0.8, 1))
  }
  save2(p + plot_annotation(tag_levels = "a"), "SuppFig_external_simulation", 12, 14)
})
message("29 done: figures in ", FIG_OUT)
