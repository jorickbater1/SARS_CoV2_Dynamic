# Pipeline applied to TEDDY, HMP2 and a plasmode simulation. Run 05_external_cohorts first.

suppressMessages({ library(survival); library(rpart); library(dplyr); library(parallel) })

EXT_REPS      <- 10
EXT_K         <- 5
EXT_BSV_K     <- c(25, 100)
EXT_PERM_B    <- 200
EXT_SIM_SEEDS <- 20
EXT_SIM_REPS  <- 2
EXT_SIM_N     <- c("real", "300", "500")
TEDDY_H       <- 1.5        # years after landmark
HMP2_H        <- 18         # weeks after landmark
SIM_H         <- 8          # weeks after landmark (as in Sim_Ctree_Bag)
EXT_SEED      <- 1818
EXT_CORES     <- if (.Platform$OS.type == "unix") max(1, min(3, parallel::detectCores() - 1)) else 1
if (!exists("EXT_OUT")) EXT_OUT <- "revision_out/ext"
if (exists("EXT_OVERRIDES")) for (nm in names(EXT_OVERRIDES)) assign(nm, EXT_OVERRIDES[[nm]])

HMP2_NUM <- c("consent_age", "Age.at.diagnosis", "BMI", "Height", "Weight", "interval_days")
HMP2_CAT <- c("sex", "race", "Hispanic.or.Latino.Origin", "smoking.status",
              "baseline_montreal_location", "Disease_course")

CK  <- file.path(EXT_OUT, "ck"); dir.create(CK, recursive = TRUE, showWarnings = FALSE)
LOG <- file.path(EXT_OUT, "ext_progress.log")
nlog <- function(...) {
  msg <- paste0(format(Sys.time(), "%m-%d %H:%M:%S"), "  ", paste0(...))
  cat(msg, "\n", file = LOG, append = TRUE); message(msg)
}
mins <- function(t0) round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
Sys.unsetenv("MallocStackLogging"); Sys.unsetenv("MallocStackLoggingNoCompact")
par_lapply <- function(X, FUN) if (EXT_CORES > 1) parallel::mclapply(X, FUN, mc.cores = EXT_CORES) else lapply(X, FUN)

# ==============================================================================
# TREES (same rules as the manuscript; xval = 0 only skips rpart's internal CV,
# which is never used here, so the fitted trees are identical)
# ==============================================================================
CTRL <- function(depth) rpart::rpart.control(maxdepth = depth, xval = 0)
fit_tree <- function(d, vars, depth) {
  vars <- unique(vars); if (!length(vars)) return(NULL)
  f <- try(rpart::rpart(Surv(time, status) ~ ., data = d[, c("time", "status", vars), drop = FALSE],
                        method = "exp", control = CTRL(depth)), silent = TRUE)
  if (inherits(f, "try-error") || is.null(f$frame)) NULL else f
}
split_vars <- function(f) if (is.null(f)) character(0) else unique(as.character(f$frame$var[f$frame$var != "<leaf>"]))
fit_staged <- function(d, clin, omic) {
  fc <- fit_tree(d, clin, 1); if (is.null(fc)) return(NULL)
  anc <- split_vars(fc); if (!length(anc) || !length(omic)) return(fc)
  fb <- fit_tree(d, c(anc, omic), 2); if (is.null(fb)) return(fc)
  sv <- split_vars(fb)
  if (all(anc %in% sv) && any(sv %in% omic)) fb else fc
}
leaf_of <- function(fit, nd) {
  tt <- delete.response(fit$terms); vars <- attr(tt, "term.labels"); xl <- attr(fit, "xlevels")
  for (v in setdiff(vars, names(nd))) nd[[v]] <- NA
  for (v in vars) {
    if (v %in% names(xl)) { x <- as.character(nd[[v]]); x[!x %in% xl[[v]]] <- NA; nd[[v]] <- factor(x, levels = xl[[v]]) }
    else nd[[v]] <- suppressWarnings(as.numeric(nd[[v]]))
  }
  mf <- model.frame(tt, nd, na.action = na.pass, xlev = xl)
  rpart:::pred.rpart(fit, rpart:::rpart.matrix(mf))
}
km_h <- function(t, s, h) {
  if (!length(t)) return(NA_real_)
  sf <- survfit(Surv(t, s) ~ 1); 1 - c(1, sf$surv)[findInterval(h, sf$time) + 1]
}
assign_tier <- function(r) { k <- length(r); if (k <= 1) return(rep("single", k))
  q <- rank(r, ties.method = "first"); ifelse(q == 1, "low", ifelse(q == k, "high", "medium")) }
predict_fit <- function(f, tr, te, h) {
  lf_tr <- f$where; L <- sort(unique(lf_tr))
  risk <- setNames(vapply(L, function(l) km_h(tr$time[lf_tr == l], tr$status[lf_tr == l], h), numeric(1)), L)
  tier <- setNames(assign_tier(f$frame$yval[L]), L)
  lf <- leaf_of(f, te)
  data.frame(leaf = lf, risk = unname(risk[as.character(lf)]), tier = unname(tier[as.character(lf)]))
}

# ==============================================================================
# METRICS
# ==============================================================================
lr_df <- function(t, s, g) {
  g <- factor(g); k <- nlevels(droplevels(g)); if (k < 2) return(0)
  x <- try(survdiff(Surv(t, s) ~ g), silent = TRUE); if (inherits(x, "try-error")) NA_real_ else unname(x$chisq) / (k - 1)
}
idi_h <- function(pr, pc, t, s, h) {
  ev <- s == 1; ne <- s == 0 & t >= h; ok <- (ev | ne) & !is.na(pr) & !is.na(pc)
  if (!any(ev & ok) || !any(ne & ok)) return(NA_real_)
  (mean(pc[ev & ok]) - mean(pr[ev & ok])) - (mean(pc[ne & ok]) - mean(pr[ne & ok]))
}
cidx <- function(t, s, r) { ok <- !is.na(r); if (length(unique(r[ok])) < 2) return(0.5)
  tryCatch(survival::concordance(Surv(t[ok], s[ok]) ~ r[ok], reverse = TRUE)$concordance, error = function(e) NA_real_) }
ipcw_brier <- function(t, s, h, r) {
  ok <- !is.na(r); if (sum(ok) < 5) return(NA_real_)
  t <- t[ok]; s <- s[ok]; r <- r[ok]
  cs <- survfit(Surv(t, 1 - s) ~ 1); G <- function(x) pmax(c(1, cs$surv)[findInterval(x, cs$time) + 1], 1e-3)
  ev <- s == 1 & t <= h; al <- !ev & t >= h
  w <- ifelse(ev, 1 / G(t - 1e-8), ifelse(al, 1 / G(h - 1e-8), 0)); mean(w * (as.integer(ev) - r)^2)
}
# P: preds for one design run, with columns rep, spec, model, row_id, time, status, h, risk, tier
eval_P <- function(P) {
  ref <- P[P$model == "clin", c("rep", "spec", "row_id", "risk")]; names(ref)[4] <- "risk_ref"
  P <- merge(P, ref, by = c("rep", "spec", "row_id"), all.x = TRUE)
  out <- lapply(split(P, list(P$rep, P$spec, P$model), drop = TRUE), function(Q) data.frame(
    rep = Q$rep[1], spec = Q$spec[1], model = Q$model[1], n = nrow(Q), events = sum(Q$status),
    lr_tier = lr_df(Q$time, Q$status, Q$tier),
    idi = if (Q$model[1] == "clin") NA_real_ else idi_h(Q$risk_ref, Q$risk, Q$time, Q$status, Q$h[1]),
    cindex = cidx(Q$time, Q$status, Q$risk), brier = ipcw_brier(Q$time, Q$status, Q$h[1], Q$risk)))
  M <- dplyr::bind_rows(out)
  r0 <- M[M$model == "clin", c("rep", "spec", "lr_tier", "cindex", "brier")]; names(r0)[3:5] <- c("lr_ref", "c_ref", "b_ref")
  M <- merge(M, r0, by = c("rep", "spec"))
  M$d_lr_tier <- M$lr_tier - M$lr_ref; M$d_cindex <- M$cindex - M$c_ref; M$d_brier <- M$brier - M$b_ref
  M[, setdiff(names(M), c("lr_ref", "c_ref", "b_ref"))]
}
summarise_M <- function(M, by) M %>%
  tidyr::pivot_longer(c(idi, lr_tier, d_lr_tier, cindex, d_cindex, brier, d_brier), names_to = "metric") %>%
  dplyr::group_by(dplyr::across(dplyr::all_of(c(by, "spec", "model", "metric")))) %>%
  dplyr::summarise(runs = sum(!is.na(value)), n = round(mean(n)), events = round(mean(events)),
                   mean = mean(value, na.rm = TRUE), positive = sum(value > 0, na.rm = TRUE),
                   lo = unname(quantile(value, .025, na.rm = TRUE)), hi = unname(quantile(value, .975, na.rm = TRUE)), .groups = "drop")

# ==============================================================================
# DATA
# ==============================================================================
prep_lm <- function(d, L, h) {
  d <- as.data.frame(d)
  d <- d[!is.na(d$event) & !is.na(d$time_to_event) & d$time_to_event > 0, , drop = FALSE]
  d$subject_id <- as.character(d$subject_id)
  d$time <- pmin(d$time_to_event, h); d$status <- as.integer(d$event == 1 & d$time_to_event <= h)
  for (v in setdiff(names(d), "subject_id")) if (is.character(d[[v]]) || is.logical(d[[v]])) d[[v]] <- factor(d[[v]])
  d$lm <- L
  d[order(d$subject_id), , drop = FALSE]
}
make_specs <- function(D) {
  S <- setNames(D, paste0("LM_", names(D)))
  if (length(D) > 1) { cm <- Reduce(intersect, lapply(D, names))
    S[[paste0("S_", paste(names(D), collapse = "_"))]] <- do.call(rbind, lapply(D, function(d) d[, cm, drop = FALSE])) }
  lapply(S, function(d) { rownames(d) <- NULL; d$row_id <- seq_len(nrow(d)); d })
}
clin_pool_of <- function(d, clin) {
  v <- intersect(clin, names(d))
  v[vapply(v, function(x) { z <- d[[x]]
    if (is.factor(z)) { k <- nlevels(droplevels(z[!is.na(z)])); k > 1 && k <= 15 }   # >15 levels: exhaustive split search is too slow
    else is.numeric(z) && sum(!is.na(z)) > 10 && isTRUE(sd(z, na.rm = TRUE) > 0) }, logical(1))]
}
load_cohort <- function(name) {
  if (name == "TEDDY") {
    if (!file.exists("teddy_setup_cache.rds")) stop("teddy_setup_cache.rds not found (run Teddy_Ctree_Bag_v7.R setup once)")
    cc <- readRDS("teddy_setup_cache.rds"); lms <- c("2", "2.5", "3"); h <- TEDDY_H
    clin <- c(cc$numericcov, cc$categoricalcov)
  } else {
    if (!file.exists("hmp2_setup_cache.rds")) stop("hmp2_setup_cache.rds not found (run IBD_Ctree_Bag_v5.R setup once)")
    cc <- readRDS("hmp2_setup_cache.rds"); lms <- c("8", "12", "16"); h <- HMP2_H
    clin <- c(HMP2_NUM, HMP2_CAT)
  }
  D <- lapply(intersect(lms, names(cc$datasets)), function(L) prep_lm(cc$datasets[[L]], L, h))
  names(D) <- intersect(lms, names(cc$datasets))
  list(name = name, D = D, h = h, clin = clin)
}

# ==============================================================================
# ONE CV DESIGN (folds on subjects, stratified by any event within h)
# ==============================================================================
make_folds <- function(strata, k, seed) {
  set.seed(seed); f <- integer(length(strata))
  for (s in unique(strata)) { ix <- which(strata == s); f[ix] <- sample(rep_len(seq_len(k), length(ix))) }
  f
}
bsv_rank <- function(tr, cols) {
  if (!length(cols)) return(character(0))
  M <- as.matrix(tr[, cols, drop = FALSE])
  sm <- rowsum(M, tr$subject_id, na.rm = TRUE) / rowsum(1 * !is.na(M), tr$subject_id)
  v <- apply(sm, 2, var, na.rm = TRUE); names(sort(v[is.finite(v)], decreasing = TRUE))
}
fit_models <- function(tr, clin, om_t, om_g, ks) {
  out <- list(clin = fit_tree(tr, clin, 2))
  rt <- bsv_rank(tr, om_t); rg <- bsv_rank(tr, om_g)
  for (k in ks) {
    lab <- if (is.finite(k)) paste0("bsv", k) else "all"
    sel <- c(head(rt, k), head(rg, k))
    out[[paste0("parallel_", lab)]] <- fit_tree(tr, c(clin, sel), 2)
    out[[paste0("staged_", lab)]]   <- fit_staged(tr, clin, sel)
  }
  out
}
run_design <- function(specs, clin, h, reps, seed0, ks = c(EXT_BSV_K, Inf), planted = NULL) {
  subj <- sort(unique(unlist(lapply(specs, `[[`, "subject_id"))))
  ev <- tapply(unlist(lapply(specs, `[[`, "status")), unlist(lapply(specs, `[[`, "subject_id")), max)[subj]
  P <- list(); SV <- list()
  for (r in reps) {
    fid <- make_folds(ev, EXT_K, seed0 + r)
    for (f in seq_len(EXT_K)) {
      test_s <- subj[fid == f]
      for (sn in names(specs)) {
        d <- specs[[sn]]; tr <- d[!d$subject_id %in% test_s, , drop = FALSE]; te <- d[d$subject_id %in% test_s, , drop = FALSE]
        if (sum(tr$status) < 5 || !nrow(te)) next
        cl <- clin_pool_of(tr, clin)
        om_t <- grep("_tm$", names(d), value = TRUE); om_g <- grep("_gm$", names(d), value = TRUE)
        fits <- fit_models(tr, cl, om_t, om_g, ks)
        for (m in names(fits)) {
          fi <- fits[[m]]; if (is.null(fi)) next
          pr <- tryCatch(predict_fit(fi, tr, te, h), error = function(e) NULL); if (is.null(pr)) next
          P[[length(P) + 1]] <- data.frame(rep = r, fold = f, spec = sn, model = m, row_id = te$row_id,
                                           time = te$time, status = te$status, h = h, pr)
          if (m != "clin") { sv <- split_vars(fi); oms <- sv[grepl("_(tm|gm)$", sv)]
            SV[[length(SV) + 1]] <- data.frame(rep = r, fold = f, spec = sn, model = m,
              omics_split = length(oms) > 0, planted_split = length(planted) > 0 && any(sv %in% planted),
              omics_vars = paste(oms, collapse = " "), stringsAsFactors = FALSE) }
        }
      }
    }
  }
  list(P = dplyr::bind_rows(P), SV = dplyr::bind_rows(SV))
}

# ==============================================================================
# C: TEDDY and HMP2 nested CV
# ==============================================================================
job_C <- function(co) {
  ck <- file.path(CK, paste0("C_", co$name, ".rds")); if (file.exists(ck)) return(invisible(NULL))
  t0 <- Sys.time(); specs <- make_specs(co$D)
  res <- run_design(specs, co$clin, co$h, seq_len(EXT_REPS), EXT_SEED)
  M <- eval_P(res$P)
  sz <- dplyr::bind_rows(lapply(names(specs), function(sn) { d <- specs[[sn]]
    data.frame(cohort = co$name, spec = sn, rows = nrow(d), subjects = length(unique(d$subject_id)), events_by_h = sum(d$status),
               horizon = co$h, pct_with_omics = round(100 * mean(rowSums(!is.na(d[, grep("_(tm|gm)$", names(d)), drop = FALSE])) > 0), 1),
               n_taxa = length(grep("_tm$", names(d))), n_genes = length(grep("_gm$", names(d))),
               n_clinical = length(clin_pool_of(d, co$clin))) }))
  saveRDS(list(M = cbind(cohort = co$name, M), SV = cbind(cohort = co$name, res$SV), sizes = sz), ck)
  nlog("C ", co$name, " done (", mins(t0), " min): ", paste(sz$spec, sz$rows, sz$events_by_h, sep = "/", collapse = " "))
}

# ==============================================================================
# S: plasmode simulation on real HMP2 omics
# ==============================================================================
plant_pos <- function(k, P) if (k <= 0) integer(0) else head(seq(1, P, by = max(1, floor(P / k))), k)
gen_sim <- function(base, n, seed, scenario) {
  set.seed(seed)
  rd <- if (n != nrow(base)) base[sample(nrow(base), n, replace = TRUE), , drop = FALSE] else base
  tc <- grep("_tm$", names(rd), value = TRUE); gc <- grep("_gm$", names(rd), value = TRUE)
  zc <- function(M) { Z <- scale(M); Z[is.na(Z)] <- 0; Z }
  Zt <- zc(as.matrix(rd[, tc, drop = FALSE])); Zg <- zc(as.matrix(rd[, gc, drop = FALSE]))
  pl <- c(tc[plant_pos(2, length(tc))], gc[plant_pos(1, length(gc))])
  ne <- nrow(rd)
  cl <- data.frame(age = pmax(18, pmin(80, rnorm(ne, 35, 12))), sex = factor(sample(c("M", "F"), ne, TRUE)),
                   BMI = rnorm(ne, 25, 4),
                   Disease_course = factor(sample(c("chronic_active", "chronic_quiescent", "intermittent"), ne, TRUE, c(.4, .3, .3))),
                   smoking.status = factor(sample(c("never", "former", "current"), ne, TRUE, c(.6, .3, .1))))
  za <- as.numeric(scale(cl$age)); dca <- as.numeric(cl$Disease_course == "chronic_active")
  lp <- numeric(ne)
  if (scenario != "null") lp <- 0.70 * za + 0.60 * dca
  if (scenario == "omics_signal") {
    for (v in pl[grepl("_tm$", pl)]) lp <- lp + 0.35 * Zt[, v]
    for (v in pl[grepl("_gm$", pl)]) lp <- lp + 0.35 * Zg[, v]
    lp <- lp + 0.50 * Zt[, pl[1]] * dca
  }
  et <- rexp(ne, 0.025 * exp(lp)); ctm <- runif(ne, 18, 30)
  d <- cbind(data.frame(subject_id = sprintf("P%05d", seq_len(ne)), time_to_event = pmin(et, ctm),
                        event = as.integer(et <= ctm)), cl, rd[, c(tc, gc), drop = FALSE])
  list(d = d, planted = pl)
}
job_S <- function() {
  if (!file.exists("hmp2_setup_cache.rds")) { nlog("S skipped: hmp2_setup_cache.rds not found"); return(invisible(NULL)) }
  base <- as.data.frame(readRDS("hmp2_setup_cache.rds")$datasets[["8"]])
  base <- base[, grep("_(tm|gm)$", names(base)), drop = FALSE]
  sim_clin <- c("age", "sex", "BMI", "Disease_course", "smoking.status")
  for (sc in c("omics_signal", "clinical_only", "null")) for (nn in EXT_SIM_N) {
    ck <- file.path(CK, sprintf("S_%s_%s.rds", sc, nn)); if (file.exists(ck)) next
    t0 <- Sys.time(); n <- if (nn == "real") nrow(base) else as.integer(nn)
    seeds <- EXT_SEED + 10000 * match(sc, c("omics_signal", "clinical_only", "null")) + 100 * match(nn, EXT_SIM_N) + seq_len(EXT_SIM_SEEDS)
    per <- par_lapply(seeds, function(sd) tryCatch({
      g <- gen_sim(base, n, sd, sc)
      specs <- list(SIM = { d <- prep_lm(g$d, "8", SIM_H); d$row_id <- seq_len(nrow(d)); d })
      res <- run_design(specs, sim_clin, SIM_H, seq_len(EXT_SIM_REPS), sd, ks = c(EXT_BSV_K[1], Inf), planted = g$planted)
      M <- eval_P(res$P) %>% dplyr::group_by(model) %>%
        dplyr::summarise(dplyr::across(c(n, events, idi, lr_tier, d_lr_tier, cindex, d_cindex, brier, d_brier), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
      sv <- res$SV %>% dplyr::group_by(model) %>% dplyr::summarise(omics_split_rate = mean(omics_split), planted_split_rate = mean(planted_split), .groups = "drop")
      cbind(scenario = sc, n_label = nn, seed = sd, dplyr::left_join(M, sv, by = "model"))
    }, error = function(e) NULL))
    L <- dplyr::bind_rows(per[!vapply(per, is.null, logical(1))])
    saveRDS(L, ck)
    nlog("S ", sc, " n=", nn, " done (", mins(t0), " min, ", length(unique(L$seed)), " seeds)")
  }
}

# ==============================================================================
# P: permutation test (omics block shuffled across subjects within each landmark,
# same mapping for the same subject set; whole pipeline refit; repeat-1 folds)
# ==============================================================================
permute_D <- function(D, seed) {
  set.seed(seed); all_s <- sort(unique(unlist(lapply(D, `[[`, "subject_id")))); key <- setNames(runif(length(all_s)), all_s)
  lapply(D, function(d) { om <- grep("_(tm|gm)$", names(d), value = TRUE); s <- d$subject_id
    idx <- match(s[order(key[s])], s); d[, om] <- d[idx, om, drop = FALSE]; d })
}
perm_stat <- function(co, seed) {
  D <- if (is.null(seed)) co$D else permute_D(co$D, seed)
  res <- run_design(make_specs(D), co$clin, co$h, 1L, EXT_SEED)
  M <- eval_P(res$P); M <- M[M$model != "clin", ]
  data.frame(spec = M$spec, model = M$model, idi = M$idi, d_lr_tier = M$d_lr_tier)
}
job_P <- function(co) {
  t0 <- Sys.time()
  for (b in 0:EXT_PERM_B) {
    ck <- file.path(CK, sprintf("P_%s_%03d.rds", co$name, b)); if (file.exists(ck)) next
    st <- tryCatch(perm_stat(co, if (b == 0) NULL else EXT_SEED + 5000 + b), error = function(e) { nlog("  P ", co$name, " perm ", b, " failed: ", conditionMessage(e)); NULL })
    if (!is.null(st)) saveRDS(cbind(perm = b, st), ck)
    if (b %% 20 == 0) nlog("  P ", co$name, " permutation ", b, "/", EXT_PERM_B, " (", mins(t0), " min)")
  }
}

# ==============================================================================
# QUEUE
# ==============================================================================
nlog("External cohorts start (reps ", EXT_REPS, ", perms ", EXT_PERM_B, ", sim seeds ", EXT_SIM_SEEDS, ", cores ", EXT_CORES, ")")
COH <- list()
for (nm in c("TEDDY", "HMP2")) COH[[nm]] <- tryCatch(load_cohort(nm), error = function(e) { nlog("cannot load ", nm, ": ", conditionMessage(e)); NULL })
COH <- COH[!vapply(COH, is.null, logical(1))]
for (co in COH) tryCatch(job_C(co), error = function(e) nlog("JOB FAILED C ", co$name, ": ", conditionMessage(e)))
tryCatch(job_S(), error = function(e) nlog("JOB FAILED S: ", conditionMessage(e)))
for (co in COH) tryCatch(job_P(co), error = function(e) nlog("JOB FAILED P ", co$name, ": ", conditionMessage(e)))

# ==============================================================================
# SUMMARIES
# ==============================================================================
wcsv <- function(x, f) { write.csv(x, file.path(EXT_OUT, f), row.names = FALSE); nlog("wrote ", f) }
RC <- lapply(list.files(CK, "^C_.*\\.rds$", full.names = TRUE), readRDS)
if (length(RC)) {
  MC <- dplyr::bind_rows(lapply(RC, `[[`, "M"))
  wcsv(MC, "X_cv_long.csv"); wcsv(summarise_M(MC, "cohort"), "X_cv_summary.csv")
  wcsv(dplyr::bind_rows(lapply(RC, `[[`, "sizes")), "X_cohort_sizes.csv")
  SV <- dplyr::bind_rows(lapply(RC, `[[`, "SV"))
  if (nrow(SV)) {
    fq <- SV %>% dplyr::filter(nzchar(omics_vars)) %>% dplyr::mutate(v = strsplit(omics_vars, " ")) %>% tidyr::unnest(v) %>%
      dplyr::count(cohort, spec, model, v, name = "folds_split") %>%
      dplyr::left_join(SV %>% dplyr::count(cohort, spec, model, name = "folds_total"), by = c("cohort", "spec", "model")) %>%
      dplyr::mutate(freq = folds_split / folds_total) %>% dplyr::arrange(cohort, spec, model, dplyr::desc(freq))
    wcsv(fq, "X_split_freq.csv")
  }
}
RS <- lapply(list.files(CK, "^S_.*\\.rds$", full.names = TRUE), readRDS)
LS <- dplyr::bind_rows(RS)
if (nrow(LS)) {
  wcsv(LS, "X_sim_long.csv")
  SS <- LS %>% tidyr::pivot_longer(c(idi, d_lr_tier, d_cindex, d_brier, omics_split_rate, planted_split_rate), names_to = "metric") %>%
    dplyr::group_by(scenario, n_label, model, metric) %>%
    dplyr::summarise(seeds = sum(!is.na(value)), n = round(mean(n)), events = round(mean(events)), mean = mean(value, na.rm = TRUE),
                     sd = sd(value, na.rm = TRUE), positive = sum(value > 0, na.rm = TRUE), .groups = "drop")
  wcsv(SS, "X_sim_summary.csv")
}
fP <- list.files(CK, "^P_.*\\.rds$", full.names = TRUE)
if (length(fP)) {
  E <- dplyr::bind_rows(lapply(fP, function(f) cbind(cohort = sub("^P_(.*)_\\d+\\.rds$", "\\1", basename(f)), readRDS(f))))
  pv <- dplyr::bind_rows(lapply(split(E, E$cohort), function(Ec) {
    obs <- Ec[Ec$perm == 0, ]; nul <- Ec[Ec$perm > 0, ]; if (!nrow(obs) || !nrow(nul)) return(NULL)
    mx <- nul %>% dplyr::group_by(perm) %>% dplyr::summarise(mi = max(idi, na.rm = TRUE), ml = max(d_lr_tier, na.rm = TRUE), .groups = "drop")
    dplyr::bind_rows(lapply(seq_len(nrow(obs)), function(i) { o <- obs[i, ]; n0 <- nul[nul$spec == o$spec & nul$model == o$model, ]
      data.frame(cohort = o$cohort, spec = o$spec, model = o$model, n_perm = sum(!is.na(n0$idi)),
                 obs_idi = o$idi, null_mean_idi = mean(n0$idi, na.rm = TRUE),
                 p_idi = (1 + sum(n0$idi >= o$idi, na.rm = TRUE)) / (1 + sum(!is.na(n0$idi))),
                 obs_d_lr_tier = o$d_lr_tier, null_mean_d_lr = mean(n0$d_lr_tier, na.rm = TRUE),
                 p_d_lr_tier = (1 + sum(n0$d_lr_tier >= o$d_lr_tier, na.rm = TRUE)) / (1 + sum(!is.na(n0$d_lr_tier))),
                 p_idi_maxcorr = (1 + sum(mx$mi >= o$idi, na.rm = TRUE)) / (1 + nrow(mx)),
                 p_dlr_maxcorr = (1 + sum(mx$ml >= o$d_lr_tier, na.rm = TRUE)) / (1 + nrow(mx))) }))
  }))
  if (nrow(pv)) wcsv(pv, "X_permutation.csv")
}
nlog("External cohorts finished.")
