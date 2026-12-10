# intero2023_breathshape_mixed.R -- EXPLORATORY E28 (b, c), LOC-AB / E29 (timing models, inhale:exhale ratio in the
# BOLD models) and E30 (HRV paths), Preregistration/{localizer_,}deviations.md, 2026-12-10.
# Logged and committed (178b839) before any value was computed.
#
#   Rscript Scripts/intero2023_breathshape_mixed.R e28      # detection / confidence ~ phase; bias, type-2 aROC, MAIA
#   Rscript Scripts/intero2023_breathshape_mixed.R timing   # LOC-AB (a, c) and E29 (b, c)
#   Rscript Scripts/intero2023_breathshape_mixed.R e30      # HRV path a, path b, mediation, between-person
#
# Inputs (outside the repo): $OUT/loc_c3/breathshape/*.csv (intero2023_breathshape.py), LOC-G block table,
# E21 / E23 epoch table, Data/breathing_trials.csv, Data/maia_scores.csv (gitignored; read only).
# Random effects (1 | subject) + (1 | run) throughout (lme4 / lmerTest; Satterthwaite df). Only group tables are written.

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 200)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args_all <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args_all[grep("--file=", args_all)])))
repo <- dirname(here)
rd <- file.path(repo, "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
od <- file.path(out, "loc_c3", "breathshape")
part <- commandArgs(trailingOnly = TRUE)[1]
SEED <- 20261210
NB <- as.integer(Sys.getenv("BS_NB", "2000"))
NCORE <- as.integer(Sys.getenv("BS_CORES", "16"))
CTRL <- lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
GCTRL <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
key <- c("subject", "bids_entity", "trial_type", "epoch_index")

lmf <- function(f, d, reml = TRUE) suppressMessages(suppressWarnings(
  lmerTest::lmer(as.formula(paste(f, "+ (1 | subject) + (1 | run_id)")), data = d, REML = reml, control = CTRL)))
fxd <- function(f, d) lme4::fixef(lmf(f, d))
cont <- function(m, v, nm) {
  cf <- names(lme4::fixef(m)); L <- setNames(rep(0, length(cf)), cf); L[names(v)] <- v
  ct <- lmerTest::contest1D(m, L, confint = TRUE, level = 0.95)
  tibble::tibble(term = nm, estimate = ct$Estimate, se = ct$`Std. Error`, df = ct$df, t = ct$`t value`,
                 p = ct$`Pr(>|t|)`, ci_lo = ct$lower, ci_hi = ct$upper, singular = lme4::isSingular(m))
}
coef_row <- function(m, term) {
  s <- summary(m)$coefficients
  ci <- s[term, "Estimate"] + c(-1, 1) * qt(.975, s[term, "df"]) * s[term, "Std. Error"]
  tibble::tibble(term = term, estimate = s[term, "Estimate"], se = s[term, "Std. Error"], df = s[term, "df"],
                 t = s[term, "t value"], p = s[term, "Pr(>|t|)"], ci_lo = ci[1], ci_hi = ci[2],
                 singular = lme4::isSingular(m))
}
relabel <- function(by_s, ids) dplyr::bind_rows(lapply(seq_along(ids), function(i) {
  x <- by_s[[ids[i]]]; x$subject <- paste0(x$subject, "#", i); x$run_id <- paste0(x$run_id, "#", i); x }))
qci <- function(x, a = .05) unname(quantile(x, c(a / 2, 1 - a / 2), na.rm = TRUE))
jzs_corr_bf10 <- function(r, n, s = 1) {         # Wetzels & Wagenmakers (2012), as E9
  a <- s^2 * n / 2
  f <- function(g) exp(0.5 * log(a) - lgamma(0.5) - 1.5 * log(g) - a / g + (n - 2) / 2 * log1p(g) -
                         (n - 1) / 2 * log1p((1 - r^2) * g))
  integrate(f, 0, Inf, rel.tol = 1e-8, subdivisions = 1000L)$value
}
cor_test <- function(x, y, nperm = 10000, nboot = 5000) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; n <- length(x)
  rho <- cor(x, y, method = "spearman"); r <- cor(x, y)
  set.seed(SEED); pn <- replicate(nperm, cor(x, sample(y), method = "spearman"))
  set.seed(SEED); bs <- replicate(nboot, { i <- sample.int(n, n, TRUE); suppressWarnings(cor(x[i], y[i], method = "spearman")) })
  tibble::tibble(n = n, rho = rho, rho_ci_lo = qci(bs)[1], rho_ci_hi = qci(bs)[2],
                 p_perm = (1 + sum(abs(pn) >= abs(rho) - 1e-12)) / (nperm + 1), pearson_r = r,
                 bf10_jzs = jzs_corr_bf10(r, n))
}
# within-run unique R2 (LOC-T style): y and predictors demeaned within run; OLS R2 differences
unique_r2 <- function(d, y, base, add) {
  dm <- function(v) v - ave(v, d$run_id)
  Y <- dm(d[[y]])
  X <- sapply(c(base, add), function(v) dm(d[[v]]))
  r2 <- function(cols) { Xc <- X[, cols, drop = FALSE]; b <- qr.solve(Xc, Y); 1 - sum((Y - Xc %*% b)^2) / sum(Y^2) }
  full <- r2(c(base, add))
  c(r2_full = full, unique_add = full - r2(base))
}
boot_unique <- function(d, y, base, add, add2 = NULL) {
  est <- unique_r2(d, y, base, add)
  if (!is.null(add2)) est <- c(est, unique_dr = unname(unique_r2(d, y, setdiff(c(base, add), add2), add2)["unique_add"]))
  by_s <- split(d, d$subject); ids <- names(by_s)
  set.seed(SEED)
  bb <- t(sapply(seq_len(NB), function(k) {
    db <- relabel(by_s, sample(ids, length(ids), replace = TRUE))
    e <- unique_r2(db, y, base, add)
    if (!is.null(add2)) e <- c(e, unique_dr = unname(unique_r2(db, y, setdiff(c(base, add), add2), add2)["unique_add"]))
    e
  }))
  tibble::tibble(quantity = names(est), estimate = unname(est), ci_lo = apply(bb, 2, qci)[1, ], ci_hi = apply(bb, 2, qci)[2, ])
}
cond_dummies <- function(d) { d$c_intero <- as.numeric(d$condition == "intero"); d$c_match <- as.numeric(d$condition == "match"); d }

# ===================================================================== E28 (b, c)
if (part == "e28") {
  Tr <- readr::read_csv(file.path(od, "brun_trial_phases.csv")) |>
    dplyr::mutate(run_id = paste(subject, bids_entity), correct = as.integer(accuracy))
  det_fit <- function(d, ph, outcome, label) {
    d <- d |> dplyr::filter(is.finite(.data[[ph]])) |>
      dplyr::mutate(s = sin(.data[[ph]]), c = cos(.data[[ph]]), y = .data[[outcome]])
    m0 <- suppressMessages(lme4::glmer(y ~ salience + change_direction + (1 | subject), data = d, family = binomial, control = GCTRL))
    m1 <- suppressMessages(lme4::glmer(y ~ s + c + salience + change_direction + (1 | subject), data = d, family = binomial, control = GCTRL))
    a <- anova(m0, m1); cf <- summary(m1)$coefficients
    tibble::tibble(analysis = label, phase = ph, n_trials = nrow(d), n_participants = dplyr::n_distinct(d$subject),
                   rate = mean(d$y), b_sin = cf["s", 1], se_sin = cf["s", 2], b_cos = cf["c", 1], se_cos = cf["c", 2],
                   amplitude_logodds = sqrt(cf["s", 1]^2 + cf["c", 1]^2),
                   preferred_phase_rad = atan2(cf["s", 1], cf["c", 1]) %% (2 * pi),
                   lrt_chisq = a$Chisq[2], lrt_df = a$Df[2], lrt_p = a$`Pr(>Chisq)`[2], singular = lme4::isSingular(m1))
  }
  ch <- Tr |> dplyr::filter(change_direction %in% c("Faster", "Slower"))
  hm <- ch |> dplyr::filter(sdt_class %in% c("hit", "miss")) |> dplyr::mutate(hit = as.integer(sdt_class == "hit"))
  dm <- ch |> dplyr::filter(sdt_class %in% c("hit", "miss", "wrong_direction")) |>
    dplyr::mutate(detected = as.integer(sdt_class != "miss"))
  D <- dplyr::bind_rows(
    det_fit(hm, "phi_change", "hit", "PRIMARY hit vs miss, phase at change (phi, polarity-resolved)"),
    det_fit(dm, "phi_change", "detected", "detected (hit + wrong direction) vs miss, phase at change (phi)"),
    det_fit(hm, "phi_rating_onset", "hit", "hit vs miss, phase at rating onset (phi)"),
    det_fit(hm |> dplyr::mutate(theta_change = ifelse(polarity == 0 | polarity == 1 | polarity == -1, theta_change, NA)),
            "theta_change", "hit", "sensitivity: hit vs miss, recorded-orientation theta, all participants"))
  readr::write_csv(D, file.path(rd, "EXPLORATORY_E28_detection.csv")); print(D)

  conf_fit <- function(d, ph, label) {
    d <- d |> dplyr::filter(is.finite(.data[[ph]]), is.finite(confidence), is.finite(correct)) |>
      dplyr::mutate(s = sin(.data[[ph]]), c = cos(.data[[ph]]))
    f0 <- "confidence ~ correct + salience + change_direction"
    m0 <- lmf(f0, d, FALSE); m1 <- lmf(paste(f0, "+ s + c"), d, FALSE); m2 <- lmf(paste(f0, "+ s + c + correct:s + correct:c"), d, FALSE)
    a1 <- anova(m0, m1); a2 <- anova(m1, m2); c1 <- summary(m1)$coefficients; c2 <- summary(m2)$coefficients
    tibble::tibble(analysis = label, phase = ph, n_trials = nrow(d), n_participants = dplyr::n_distinct(d$subject),
                   b_correct = c1["correct", 1], p_correct = c1["correct", 5],
                   bias_b_sin = c1["s", 1], bias_b_cos = c1["c", 1], bias_amplitude = sqrt(c1["s", 1]^2 + c1["c", 1]^2),
                   bias_lrt_chisq = a1$Chisq[2], bias_lrt_p = a1$`Pr(>Chisq)`[2],
                   meta_b_correct_sin = c2["correct:s", 1], meta_b_correct_cos = c2["correct:c", 1],
                   meta_lrt_chisq = a2$Chisq[2], meta_lrt_p = a2$`Pr(>Chisq)`[2])
  }
  cc <- ch |> dplyr::filter(sdt_class %in% c("hit", "miss", "wrong_direction"))
  C <- dplyr::bind_rows(conf_fit(cc, "phi_change", "PRIMARY change epochs, phase at change (phi)"),
                        conf_fit(cc, "phi_rating_onset", "change epochs, phase at rating onset (phi)"),
                        conf_fit(cc, "theta_change", "sensitivity: theta, all participants"))
  readr::write_csv(C, file.path(rd, "EXPLORATORY_E28_confidence.csv")); print(C)

  # participant level: all paced epochs in the registered runs
  RL <- readr::read_csv(file.path(od, "brun_registered_runs.csv"))
  B <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", "")) |>
    dplyr::semi_join(RL, by = c("subject", "bids_entity")) |> dplyr::filter(trial_type == "paced_breathing")
  aroc <- function(conf, acc) {
    a <- conf[acc == 1]; b <- conf[acc == 0]
    if (length(a) < 3 || length(b) < 3) return(NA_real_)
    mean(outer(a, b, ">")) + 0.5 * mean(outer(a, b, "=="))
  }
  P <- B |> dplyr::group_by(subject) |>
    dplyr::summarise(n_paced = dplyr::n(), conf_bias = mean(confidence, na.rm = TRUE),
                     p_correct = mean(accuracy, na.rm = TRUE),
                     n_correct = sum(accuracy == 1, na.rm = TRUE), n_incorrect = sum(accuracy == 0, na.rm = TRUE),
                     type2_aroc = aroc(confidence[is.finite(accuracy)], accuracy[is.finite(accuracy)]), .groups = "drop")
  PS <- tibble::tibble(quantity = c("participants", "paced epochs", "confidence bias mean", "confidence bias SD",
                                    "type-2 aROC participants", "type-2 aROC mean", "type-2 aROC SD",
                                    "rho(bias, aROC)", "rho(bias, p_correct)"),
                       value = c(nrow(P), sum(P$n_paced), mean(P$conf_bias), sd(P$conf_bias), sum(is.finite(P$type2_aroc)),
                                 mean(P$type2_aroc, na.rm = TRUE), sd(P$type2_aroc, na.rm = TRUE),
                                 cor(P$conf_bias, P$type2_aroc, method = "spearman", use = "complete.obs"),
                                 cor(P$conf_bias, P$p_correct, method = "spearman")))
  readr::write_csv(PS, file.path(rd, "EXPLORATORY_E28_participant.csv")); print(PS)
  M <- readr::read_csv(file.path(repo, "Data", "maia_scores.csv")) |>
    dplyr::select(subject, attention_regulation, emotional_awareness) |> dplyr::inner_join(P, by = "subject")
  MA <- dplyr::bind_rows(
    cor_test(M$attention_regulation, M$conf_bias) |> dplyr::mutate(x = "MAIA Attention Regulation", y = "confidence bias", role = "primary"),
    cor_test(M$emotional_awareness, M$conf_bias) |> dplyr::mutate(x = "MAIA Emotional Awareness", y = "confidence bias", role = "secondary"),
    cor_test(M$attention_regulation, M$type2_aroc) |> dplyr::mutate(x = "MAIA Attention Regulation", y = "type-2 aROC", role = "descriptive"),
    cor_test(M$emotional_awareness, M$type2_aroc) |> dplyr::mutate(x = "MAIA Emotional Awareness", y = "type-2 aROC", role = "descriptive")) |>
    dplyr::relocate(x, y, role)
  readr::write_csv(MA, file.path(rd, "EXPLORATORY_E28_maia.csv")); print(MA)
}

# ===================================================================== LOC-AB / E29
if (part == "timing") {
  lev <- c("extero", "intero", "match")
  Tm <- readr::read_csv(file.path(od, "loc_block_timing.csv")) |>
    dplyr::mutate(run_id = paste(subject, run), condition = factor(condition, levels = lev),
                  log_rate = log(rate_brpm), log_ti = log(ti), log_te = log(te))
  meas <- c(log_ie = "log Ti/Te", log_rate = "log rate", log_ti = "log Ti", log_te = "log Te")
  rows <- list()
  for (v in names(meas)) {
    d <- Tm; d$y <- d[[v]]; m <- lmf("y ~ condition", d)
    rows[[length(rows) + 1]] <- dplyr::bind_rows(cont(m, c(conditionintero = 1), "intero - extero"),
                                                 cont(m, c(conditionmatch = 1, conditionintero = -1), "match - intero"),
                                                 cont(m, c(conditionmatch = 1), "match - extero")) |>
      dplyr::mutate(dataset = "localizer", measure = meas[[v]], n_units = nrow(d), n_participants = dplyr::n_distinct(d$subject))
  }
  # breathing runs
  bt <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", "")) |>
    dplyr::filter(trial_type == "paced_breathing") |> dplyr::select(subject, bids_entity, epoch_index, change_direction)
  W <- readr::read_csv(file.path(od, "brun_epoch_timing.csv")) |>
    dplyr::mutate(run_id = paste(subject, bids_entity), log_ti = log(ti), log_te = log(te)) |>
    dplyr::left_join(bt |> dplyr::mutate(type = "paced"), by = c("subject", "bids_entity", "epoch_index", "type")) |>
    dplyr::mutate(type4 = factor(ifelse(type == "free", "free", change_direction), levels = c("free", "Faster", "No Change", "Slower")),
                  type = factor(type, levels = c("free", "paced")))
  measw <- c(log_ie = "log Ti/Te", log_rate = "log rate", log_ti = "log Ti", log_te = "log Te")
  for (v in names(measw)) {
    d <- W; d$y <- d[[v]]
    m <- lmf("y ~ type", d); m4 <- lmf("y ~ type4", d)
    rows[[length(rows) + 1]] <- dplyr::bind_rows(
      cont(m, c(typepaced = 1), "paced - free"),
      cont(m4, c(type4Faster = 1), "paced Faster - free"), cont(m4, c(`type4No Change` = 1), "paced No Change - free"),
      cont(m4, c(type4Slower = 1), "paced Slower - free"), cont(m4, c(type4Slower = 1, type4Faster = -1), "paced Slower - Faster")) |>
      dplyr::mutate(dataset = "breathing runs", measure = measw[[v]], n_units = nrow(d), n_participants = dplyr::n_distinct(d$subject))
  }
  R <- dplyr::bind_rows(rows) |> dplyr::relocate(dataset, measure)
  R$p_holm4 <- NA_real_
  ix <- which(R$dataset == "localizer" & R$term == "intero - extero"); R$p_holm4[ix] <- p.adjust(R$p[ix], "holm")
  ix <- which(R$dataset == "breathing runs" & R$term == "paced - free"); R$p_holm4[ix] <- p.adjust(R$p[ix], "holm")
  desc <- dplyr::bind_rows(
    Tm |> dplyr::group_by(group = as.character(condition)) |>
      dplyr::summarise(dataset = "localizer", n = dplyr::n(), ti_s = exp(mean(log_ti)), te_s = exp(mean(log_te)),
                       ie_ratio = exp(mean(log_ie)), duty = mean(duty), rate_brpm = exp(mean(log_rate)), .groups = "drop"),
    W |> dplyr::group_by(group = as.character(type4)) |>
      dplyr::summarise(dataset = "breathing runs", n = dplyr::n(), ti_s = exp(mean(log_ti)), te_s = exp(mean(log_te)),
                       ie_ratio = exp(mean(log_ie)), duty = mean(duty), rate_brpm = exp(mean(log_rate_new)), .groups = "drop"))
  readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_AB_timing.csv"))
  readr::write_csv(desc, file.path(rd, "EXPLORATORY_LOC_AB_timing_descriptives.csv"))
  print(R |> dplyr::select(dataset, measure, term, estimate, ci_lo, ci_hi, p, p_holm4), n = 50); print(desc)

  # (c) ratio in the BOLD models
  G <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv")) |>
    dplyr::inner_join(Tm |> dplyr::select(subject, run, block_index, log_ie), by = c("subject", "run", "block_index")) |>
    dplyr::mutate(run_id = paste(subject, run), condition = factor(condition, levels = lev)) |>
    dplyr::group_by(run_id) |> dplyr::mutate(c_logie = log_ie - mean(log_ie)) |> dplyr::ungroup() |> cond_dummies()
  E <- readr::read_csv(file.path(out, "e23", "epoch_model_table.csv")) |>
    dplyr::inner_join(W |> dplyr::mutate(type = as.character(type)) |> dplyr::select(subject, bids_entity, epoch_index, type, log_ie),
                      by = c("subject", "bids_entity", "epoch_index", "type"), relationship = "one-to-one") |>
    dplyr::mutate(run_id = paste(subject, bids_entity), type = factor(type, levels = c("free", "paced")),
                  c_paced = as.numeric(type == "paced")) |>
    dplyr::group_by(run_id) |> dplyr::mutate(c_logie = log_ie - mean(log_ie)) |> dplyr::ungroup()
  stopifnot(nrow(G) == 332, nrow(E) == 513)
  mr <- list(); ur <- list()
  LR <- c("cortex_gm", "caren_AInsL", "caren_AInsR", "caren_dACC")
  for (roi in LR) {
    d <- G; d$y <- d[[roi]]
    m1 <- lmf("y ~ condition + c_logdepth + c_lograte", d); m2 <- lmf("y ~ condition + c_logdepth + c_lograte + c_logie", d)
    mr[[length(mr) + 1]] <- dplyr::bind_rows(coef_row(m2, "c_logie") |> dplyr::mutate(model = "M1 + ratio"),
                                             coef_row(m2, "c_logdepth") |> dplyr::mutate(model = "M1 + ratio"),
                                             coef_row(m1, "conditionintero") |> dplyr::mutate(model = "M1"),
                                             coef_row(m2, "conditionintero") |> dplyr::mutate(model = "M1 + ratio"),
                                             coef_row(m1, "c_logdepth") |> dplyr::mutate(model = "M1")) |>
      dplyr::mutate(dataset = "localizer", roi = roi, n_units = nrow(d), n_participants = dplyr::n_distinct(d$subject))
    ur[[length(ur) + 1]] <- boot_unique(d, roi, c("c_intero", "c_match", "c_logdepth", "c_lograte"), "c_logie",
                                        add2 = c("c_logdepth", "c_lograte")) |> dplyr::mutate(dataset = "localizer", roi = roi)
  }
  ER <- c("cortex_gm", "caren_PIns", "caren_COper", "caren_SM", "caren_AInsL", "caren_AInsR", "caren_dACC")
  for (roi in ER) {
    d <- E; d$y <- d[[roi]]
    m1 <- lmf("y ~ type + c_logdepth + c_lograte", d); m2 <- lmf("y ~ type + c_logdepth + c_lograte + c_logie", d)
    mr[[length(mr) + 1]] <- dplyr::bind_rows(coef_row(m2, "c_logie") |> dplyr::mutate(model = "M1 + ratio"),
                                             coef_row(m2, "c_logdepth") |> dplyr::mutate(model = "M1 + ratio"),
                                             coef_row(m1, "typepaced") |> dplyr::mutate(model = "M1"),
                                             coef_row(m2, "typepaced") |> dplyr::mutate(model = "M1 + ratio"),
                                             coef_row(m1, "c_logdepth") |> dplyr::mutate(model = "M1")) |>
      dplyr::mutate(dataset = "breathing runs", roi = roi, n_units = nrow(d), n_participants = dplyr::n_distinct(d$subject))
    ur[[length(ur) + 1]] <- boot_unique(d, roi, c("c_paced", "c_logdepth", "c_lograte"), "c_logie",
                                        add2 = c("c_logdepth", "c_lograte")) |> dplyr::mutate(dataset = "breathing runs", roi = roi)
  }
  MR <- dplyr::bind_rows(mr) |> dplyr::relocate(dataset, roi, model)
  MR$p_adj <- NA_real_
  ix <- which(MR$dataset == "localizer" & MR$term == "c_logie" & MR$roi != "cortex_gm"); MR$p_adj[ix] <- p.adjust(MR$p[ix], "holm")
  ix <- which(MR$dataset == "breathing runs" & MR$term == "c_logie" & MR$roi != "cortex_gm"); MR$p_adj[ix] <- p.adjust(MR$p[ix], "BH")
  UR <- dplyr::bind_rows(ur) |> dplyr::relocate(dataset, roi) |>
    dplyr::mutate(quantity = dplyr::recode(quantity, unique_add = "unique R2 of c_logie", unique_dr = "unique R2 of depth + rate",
                                           r2_full = "within-run R2, full model"))
  readr::write_csv(MR |> dplyr::filter(dataset == "localizer"), file.path(rd, "EXPLORATORY_LOC_AB_ratio_models.csv"))
  readr::write_csv(UR |> dplyr::filter(dataset == "localizer"), file.path(rd, "EXPLORATORY_LOC_AB_unique_r2.csv"))
  readr::write_csv(MR |> dplyr::filter(dataset == "breathing runs"), file.path(rd, "EXPLORATORY_E29_ratio_models.csv"))
  readr::write_csv(UR |> dplyr::filter(dataset == "breathing runs"), file.path(rd, "EXPLORATORY_E29_unique_r2.csv"))
  readr::write_csv(R |> dplyr::filter(dataset == "breathing runs"), file.path(rd, "EXPLORATORY_E29_timing.csv"))
  print(MR |> dplyr::select(dataset, roi, model, term, estimate, ci_lo, ci_hi, p, p_adj), n = 80); print(UR, n = 60)
}

# ===================================================================== E30
if (part == "e30") {
  b <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", "")) |>
    dplyr::select(dplyr::all_of(key), change_direction, change_amount, salience)
  H <- readr::read_csv(file.path(od, "hrv_epochs.csv")) |> dplyr::filter(usable)
  E <- readr::read_csv(file.path(out, "e23", "epoch_model_table.csv")) |>
    dplyr::filter(type == "paced") |> dplyr::left_join(b, by = key) |>
    dplyr::mutate(z_end = log(change_amount), chg = as.integer(change_direction %in% c("Faster", "Slower")),
                  sal = dplyr::case_when(salience == "high" ~ 0.5, salience == "low" ~ -0.5, TRUE ~ 0),
                  run_id = paste(subject, bids_entity)) |>
    dplyr::group_by(run_id) |> dplyr::mutate(depth = log_amp - mean(log_amp), rate = log_rate - mean(log_rate)) |>
    dplyr::ungroup()
  stopifnot(nrow(E) == 269)
  E <- E |> dplyr::inner_join(H |> dplyr::select(subject, bids_entity, epoch_index, rmssd_ms, rsa_ms, hr_bpm),
                              by = c("subject", "bids_entity", "epoch_index")) |>
    dplyr::mutate(ln_rmssd = log(rmssd_ms), ln_rsa = log(rsa_ms), ln_hr = log(hr_bpm),
                  insula = (caren_AInsL + caren_AInsR) / 2) |>
    dplyr::group_by(run_id) |>
    dplyr::mutate(c_rmssd = ln_rmssd - mean(ln_rmssd), c_rsa = ln_rsa - mean(ln_rsa, na.rm = TRUE)) |> dplyr::ungroup()
  cat("E30 epochs", nrow(E), "participants", dplyr::n_distinct(E$subject), "\n"); print(table(E$change_direction))
  ROIS <- c("cortex_gm", "caren_AInsL", "caren_AInsR", "caren_dACC", "caren_PIns")
  paths <- function(d, med) {
    a <- fxd(paste(med, "~ z_end + chg + sal"), d)["z_end"]
    r <- c(a = unname(a))
    cm <- if (med == "ln_rmssd") "c_rmssd" else "c_rsa"
    for (roi in ROIS) {
      d$y <- d[[roi]]
      tot <- fxd("y ~ z_end + chg + sal", d)["z_end"]
      dr <- fxd(paste("y ~ z_end + chg + sal + depth + rate +", cm), d)
      r[paste0(roi, "__total")] <- unname(tot); r[paste0(roi, "__direct")] <- unname(dr["z_end"])
      r[paste0(roi, "__b")] <- unname(dr[cm]); r[paste0(roi, "__indirect")] <- unname(a * dr[cm])
    }
    r
  }
  by_s <- split(E, E$subject); ids <- names(by_s)
  set.seed(SEED); draws <- lapply(seq_len(NB), function(k) sample(ids, length(ids), replace = TRUE))
  rows <- list()
  for (med in c("ln_rmssd", "ln_rsa")) {
    d0 <- E |> dplyr::filter(is.finite(.data[[med]]))
    est <- paths(d0, med)
    bs <- d0 |> split(d0$subject)
    bb <- do.call(rbind, parallel::mclapply(seq_len(NB), function(k) {
      x <- draws[[k]][draws[[k]] %in% names(bs)]; paths(relabel(bs, x), med) }, mc.cores = NCORE))
    cm <- if (med == "ln_rmssd") "c_rmssd" else "c_rsa"
    ma <- lmf(paste(med, "~ z_end + chg + sal"), d0)
    rows[[length(rows) + 1]] <- coef_row(ma, "z_end") |>
      dplyr::mutate(mediator = med, roi = "(path a)", path = "a: mediator ~ z_end", boot_lo = qci(bb[, "a"])[1], boot_hi = qci(bb[, "a"])[2])
    for (roi in ROIS) {
      d0$y <- d0[[roi]]
      mt <- lmf("y ~ z_end + chg + sal", d0); mb <- lmf(paste("y ~ z_end + chg + sal + depth + rate +", cm), d0)
      for (pp in c("total", "direct", "b", "indirect")) {
        nm <- paste0(roi, "__", pp)
        s <- switch(pp, total = coef_row(mt, "z_end"), direct = coef_row(mb, "z_end"), b = coef_row(mb, cm),
                    indirect = tibble::tibble(term = "a x b", estimate = est[[nm]], se = NA, df = NA, t = NA,
                                              p = 2 * min(mean(bb[, nm] <= 0), mean(bb[, nm] >= 0)), ci_lo = NA, ci_hi = NA, singular = NA))
        rows[[length(rows) + 1]] <- s |> dplyr::mutate(mediator = med, roi = roi, path = pp,
                                                       boot_lo = qci(bb[, nm])[1], boot_hi = qci(bb[, nm])[2])
      }
    }
  }
  # HR path a (secondary)
  mh <- lmf("ln_hr ~ z_end + chg + sal", E)
  rows[[length(rows) + 1]] <- coef_row(mh, "z_end") |> dplyr::mutate(mediator = "ln_hr", roi = "(path a)", path = "a: mediator ~ z_end")
  Rp <- dplyr::bind_rows(rows) |> dplyr::relocate(mediator, roi, path) |>
    dplyr::mutate(n_epochs = nrow(E), n_participants = dplyr::n_distinct(E$subject))
  Rp$p_bh4 <- NA_real_
  for (med in c("ln_rmssd", "ln_rsa")) for (pp in c("b", "indirect")) {
    ix <- which(Rp$mediator == med & Rp$path == pp & Rp$roi %in% ROIS[-1]); Rp$p_bh4[ix] <- p.adjust(Rp$p[ix], "BH")
  }
  readr::write_csv(Rp, file.path(rd, "EXPLORATORY_E30_paths.csv"))
  print(Rp |> dplyr::select(mediator, roi, path, estimate, ci_lo, ci_hi, p, boot_lo, boot_hi, p_bh4), n = 60)
  # between-person
  S <- E |> dplyr::filter(change_direction %in% c("Slower", "Faster")) |>
    dplyr::group_by(subject, change_direction) |>
    dplyr::summarise(dplyr::across(c(ln_rmssd, ln_rsa, insula, caren_PIns, cortex_gm), ~ mean(.x, na.rm = TRUE)), .groups = "drop") |>
    tidyr::pivot_wider(names_from = change_direction, values_from = c(ln_rmssd, ln_rsa, insula, caren_PIns, cortex_gm)) |>
    dplyr::mutate(d_rmssd = ln_rmssd_Slower - ln_rmssd_Faster, d_rsa = ln_rsa_Slower - ln_rsa_Faster,
                  d_insula = insula_Slower - insula_Faster, d_pins = caren_PIns_Slower - caren_PIns_Faster,
                  d_gm = cortex_gm_Slower - cortex_gm_Faster)
  BW <- dplyr::bind_rows(
    cor_test(S$d_rmssd, S$d_insula) |> dplyr::mutate(x = "slower - faster ln RMSSD", y = "insula (AInsL/AInsR mean)", role = "primary"),
    cor_test(S$d_rmssd, S$d_pins) |> dplyr::mutate(x = "slower - faster ln RMSSD", y = "PIns", role = "secondary"),
    cor_test(S$d_rmssd, S$d_gm) |> dplyr::mutate(x = "slower - faster ln RMSSD", y = "cortical GM", role = "secondary"),
    cor_test(S$d_rsa, S$d_insula) |> dplyr::mutate(x = "slower - faster ln RSA", y = "insula (AInsL/AInsR mean)", role = "secondary")) |>
    dplyr::relocate(x, y, role) |>
    dplyr::bind_cols(tibble::tibble(mean_d_rmssd = mean(S$d_rmssd, na.rm = TRUE), mean_d_insula = mean(S$d_insula, na.rm = TRUE)))
  readr::write_csv(BW, file.path(rd, "EXPLORATORY_E30_between.csv")); print(BW)
}
