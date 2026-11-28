# intero2023_explore_arousal.R -- EXPLORATORY E16a (deviations.md, "After the update", 2026-11-28).
# Behaviour only. Does the per-epoch arousal rating (1-7) follow the participant's measured breathing,
# or the task (epoch type, pacer rate, instructed change)?
#
#   Rscript Scripts/intero2023_explore_arousal.R --qc       # label-free: counts and predictor VIFs (no arousal read)
#   Rscript Scripts/intero2023_explore_arousal.R --dryrun   # code check: arousal and confidence permuted within
#                                                           # participant (seed 1); outputs to $E16_DRYRUN_DIR / tempdir()
#   Rscript Scripts/intero2023_explore_arousal.R            # the logged analysis
#
# Inputs : Data/breathing_trials.csv (arousal, confidence, response, sdt_class, change_amount, salience),
#          Data/resp_epochs.csv (belt usability flag `measured`), Data/events/*_pacertrace.tsv (pacer base
#          rate), Data/regressors/<sub>_<ent>_petco2.tsv (per-volume end-tidal CO2, petco2_raw; capnogram-
#          valid runs only), and the per-breath belt tables ../sourcedata/physio/cache/<sub>_resp.rds
#          (not in the repo). sub-070's breath cache is stale (Data/STALE_TABLES.md) and is not used.
# Outputs: Analysis/results/EXPLORATORY_E16_{counts,primary,secondary,measurement_error,descriptive}.csv
#
# Per-epoch measured breathing (Biopac belt; epochs with `measured` TRUE and >= 3 contained kept breaths):
#   rate_wc  = log(60 / median breath period), centred within participant over the analysed epochs
#   depth_wr = log(median breath amplitude), centred within run (scale-free: removes the belt gain)
#   co2_wr   = mean petco2_raw (%CO2) over the epoch's volumes, centred within run (capnography subset)
# Task terms: paced (1 paced, 0 free); chg (1 paced change epoch); z_end = log(change_amount) (signed
#   instructed endpoint, 0 for No Change and free); sal (+1/2 step, -1/2 ramp, 0 otherwise);
#   pacer_base = log base pacer rate (brpm, from pulse 2 of the epoch's pacer trace), centred within
#   participant over paced epochs, 0 for free.

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "ordinal", "lme4", "lmerTest")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 160)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE,
                                         verbose = FALSE))
}

args_all <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args_all[grep("--file=", args_all)])))
repo <- dirname(here)
targs <- commandArgs(trailingOnly = TRUE)
dryrun <- "--dryrun" %in% targs
qc_only <- "--qc" %in% targs
cache <- file.path(dirname(repo), "sourcedata", "physio", "cache")
rd <- if (dryrun) Sys.getenv("E16_DRYRUN_DIR", tempdir()) else file.path(repo, "Analysis", "results")
dir.create(rd, showWarnings = FALSE, recursive = TRUE)

SEED <- 20261128
NBOOT <- if (dryrun) 100 else 2000
STALE_CACHE <- "sub-070"
MIN_BREATHS <- 3
LAMBDA_ILLUSTR <- c(0.75, 0.50, 0.25)

# Data ---------
key <- c("subject", "bids_entity", "trial_type", "epoch_index")
b <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", ""))
r <- readr::read_csv(file.path(repo, "Data", "resp_epochs.csv"), na = c("NA", "n/a", ""))
stopifnot(!anyDuplicated(b[, key]), !anyDuplicated(r[, key]))
if (qc_only) b <- b |> dplyr::mutate(arousal = NA_real_, confidence = NA_real_)   # never read in --qc
if (dryrun) {
  set.seed(1)
  b <- b |> dplyr::group_by(subject) |>
    dplyr::mutate(arousal = sample(arousal), confidence = sample(confidence)) |> dplyr::ungroup()
  cat("DRY RUN: arousal and confidence permuted within participant\n")
}

# pacer base rate per paced epoch (pulse 2 half-cycle period)
pt <- purrr::map_dfr(unique(paste(b$subject, b$bids_entity)), function(se) {
  s <- strsplit(se, " ")[[1]]
  f <- file.path(repo, "Data", "events", sprintf("%s_%s_pacertrace.tsv", s[1], s[2]))
  if (!file.exists(f)) return(tibble::tibble())
  readr::read_tsv(f, na = c("n/a", "NA")) |> dplyr::filter(pulse_index == 2) |>
    dplyr::transmute(subject = s[1], bids_entity = s[2], epoch_index, base_half = period_s)
})

d <- b |>
  dplyr::left_join(r |> dplyr::select(dplyr::all_of(key), measured), by = key) |>
  dplyr::left_join(pt, by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::mutate(paced = as.integer(trial_type == "paced_breathing"),
                chg = as.integer(paced == 1 & change_direction %in% c("Faster", "Slower")),
                z_end = ifelse(paced == 1, log(change_amount), 0),
                sal = dplyr::case_when(paced == 1 & salience == "high" ~ 0.5,
                                       paced == 1 & salience == "low" ~ -0.5, TRUE ~ 0),
                pacer_lograte = ifelse(paced == 1, log(60 / (2 * base_half)), NA_real_))
stopifnot(all(is.finite(d$pacer_lograte[d$paced == 1])))
d <- d |> dplyr::group_by(subject) |>
  dplyr::mutate(pacer_base = ifelse(paced == 1, pacer_lograte - mean(pacer_lograte[paced == 1]), 0)) |>
  dplyr::ungroup()

# Breath cache: per-epoch contained, kept breaths ---------
rows <- list()
for (s in setdiff(unique(d$subject), STALE_CACHE)) {
  f <- file.path(cache, paste0(s, "_resp.rds"))
  if (!file.exists(f)) next
  bx <- readRDS(f)$breaths
  ev <- d |> dplyr::filter(subject == s)
  for (k in seq_len(nrow(ev))) {
    bt <- bx[[ev$bids_entity[k]]]
    if (is.null(bt)) next
    w <- bt$t_start >= ev$onset[k] & bt$t_end <= ev$onset[k] + ev$duration[k] & bt$keep %in% TRUE
    bb <- bt[w, , drop = FALSE]
    bb <- bb[is.finite(bb$duration) & bb$duration > 0 & is.finite(bb$amplitude) & bb$amplitude > 0, ]
    n <- nrow(bb)
    rows[[length(rows) + 1]] <- tibble::tibble(
      subject = s, bids_entity = ev$bids_entity[k], trial_type = ev$trial_type[k],
      epoch_index = ev$epoch_index[k], n_cont = n,
      log_rate = if (n) log(60 / median(bb$duration)) else NA_real_,
      log_amp = if (n) log(median(bb$amplitude)) else NA_real_,
      # sampling variance of a median of n log values ~ (pi/2) var / n (normal approximation)
      u2_rate = if (n >= 2) (pi / 2) * var(log(bb$duration)) / n else NA_real_,
      u2_amp = if (n >= 2) (pi / 2) * var(log(bb$amplitude)) / n else NA_real_)
  }
}
bc <- dplyr::bind_rows(rows)

# PetCO2: per-epoch mean of the per-volume end-tidal series (volume k sampled at k * TR) ---------
co2 <- purrr::map_dfr(unique(paste(d$subject, d$bids_entity)), function(se) {
  s <- strsplit(se, " ")[[1]]
  f <- file.path(repo, "Data", "regressors", sprintf("%s_%s_petco2.tsv", s[1], s[2]))
  if (!file.exists(f)) return(tibble::tibble())
  x <- readr::read_tsv(f, na = c("n/a", "NA"))$petco2_raw
  tv <- (seq_along(x) - 1) * 2
  ev <- d |> dplyr::filter(subject == s[1], bids_entity == s[2])
  tibble::tibble(subject = s[1], bids_entity = s[2], trial_type = ev$trial_type, epoch_index = ev$epoch_index,
                 co2 = purrr::map2_dbl(ev$onset, ev$duration, function(o, du) {
                   v <- x[tv >= o & tv < o + du]
                   if (length(v) && mean(is.finite(v)) >= 0.5) mean(v, na.rm = TRUE) else NA_real_ }))
})

d <- d |> dplyr::left_join(bc, by = key) |> dplyr::left_join(co2, by = key)

# Analysis sets ---------
all_set <- d |> dplyr::filter(!is.na(arousal) | qc_only)
belt <- d |> dplyr::filter(measured %in% TRUE, n_cont >= MIN_BREATHS, is.finite(log_rate), is.finite(log_amp),
                           !is.na(arousal) | qc_only) |>
  dplyr::group_by(subject) |> dplyr::mutate(rate_wc = log_rate - mean(log_rate)) |>
  dplyr::group_by(subject, bids_entity) |> dplyr::mutate(depth_wr = log_amp - mean(log_amp)) |>
  dplyr::ungroup() |> dplyr::mutate(subject = factor(subject))
co2set <- belt |> dplyr::filter(is.finite(co2)) |>
  dplyr::group_by(subject, bids_entity) |> dplyr::mutate(co2_wr = co2 - mean(co2)) |> dplyr::ungroup() |>
  dplyr::mutate(subject = droplevels(subject))

nrun <- function(x) dplyr::n_distinct(paste(x$subject, x$bids_entity))
counts <- dplyr::bind_rows(lapply(list(all = all_set, belt = belt, belt_co2 = co2set), function(x)
  tibble::tibble(epochs = nrow(x), paced = sum(x$paced == 1), free = sum(x$paced == 0),
                 participants = dplyr::n_distinct(x$subject), runs = nrun(x)))) |>
  dplyr::mutate(set = c("all epochs with arousal", "belt-measured epochs", "belt + PetCO2 epochs"), .before = 1)
cat("\nCOUNTS\n"); print(as.data.frame(counts))

TASK <- c("paced", "chg", "z_end", "sal", "pacer_base")
MEAS <- c("rate_wc", "depth_wr")
vif_tab <- function(x, vars) purrr::map_dfr(vars, function(v)
  tibble::tibble(term = v, vif = 1 / (1 - summary(lm(reformulate(setdiff(vars, v), v), x))$r.squared)))
vifs <- dplyr::bind_rows(vif_tab(belt, c(TASK, MEAS)) |> dplyr::mutate(set = "belt"),
                         vif_tab(co2set, c(TASK, MEAS, "co2_wr")) |> dplyr::mutate(set = "belt_co2"))
cors <- tibble::tibble(
  set = "belt", term = c("r(rate_wc, depth_wr)", "r(rate_wc, z_end) paced", "r(rate_wc, pacer_base) paced",
                         "r(co2_wr, rate_wc) [co2 set]", "r(co2_wr, depth_wr) [co2 set]"),
  est = c(cor(belt$rate_wc, belt$depth_wr),
          with(belt[belt$paced == 1, ], cor(rate_wc, z_end)), with(belt[belt$paced == 1, ], cor(rate_wc, pacer_base)),
          cor(co2set$co2_wr, co2set$rate_wc), cor(co2set$co2_wr, co2set$depth_wr)))
cat("\nVIF\n"); print(as.data.frame(vifs), digits = 3); print(as.data.frame(cors), digits = 3)

# Measurement error (label-free): lambda = 1 - mean(sigma_u^2) / Var(x | task terms, participant) ---------
me_lambda <- function(x, v, u2) {
  res <- resid(lm(reformulate(c(TASK, "subject"), v), x))
  tibble::tibble(term = v, var_resid = var(res), sigma_u2 = mean(x[[u2]], na.rm = TRUE),
                 lambda = 1 - mean(x[[u2]], na.rm = TRUE) / var(res))
}
lam <- dplyr::bind_rows(
  purrr::map_dfr(list(all = belt, paced = belt[belt$paced == 1, ], free = belt[belt$paced == 0, ]), function(x)
    dplyr::bind_rows(me_lambda(x, "rate_wc", "u2_rate"), me_lambda(x, "depth_wr", "u2_amp")), .id = "epoch_set"))
cat("\nRELIABILITY OF THE MEASURED TERMS BEYOND THE TASK TERMS\n"); print(as.data.frame(lam), digits = 3)

if (qc_only) {
  readr::write_csv(dplyr::bind_rows(counts |> dplyr::mutate(kind = "counts"),
                                    vifs |> dplyr::mutate(kind = "vif"), cors |> dplyr::mutate(kind = "cor"),
                                    lam |> dplyr::mutate(kind = "lambda")),
                   file.path(tempdir(), "E16_qc.csv"))
  quit(save = "no")
}

# 1. Primary: lmer(arousal ~ task + measured + (1 | subject)) ---------
f_full <- arousal ~ paced + chg + z_end + sal + pacer_base + rate_wc + depth_wr + (1 | subject)
f_task <- arousal ~ paced + chg + z_end + sal + pacer_base + (1 | subject)
m1 <- lmerTest::lmer(f_full, data = belt, REML = TRUE)
cs <- coef(summary(m1))
ci <- function(est, se, df) cbind(est - qt(.975, df) * se, est + qt(.975, df) * se)
lmer_tab <- function(m, terms) {
  cs <- coef(summary(m)); cc <- ci(cs[terms, 1], cs[terms, 2], cs[terms, 3])
  tibble::tibble(term = terms, est = cs[terms, 1], se = cs[terms, 2], df = cs[terms, 3],
                 lo = cc[, 1], hi = cc[, 2], t = cs[terms, 4], p = cs[terms, 5])
}
sd_within <- c(rate_wc = sd(belt$rate_wc), depth_wr = sd(belt$depth_wr))
prim <- lmer_tab(m1, c(MEAS, TASK)) |>
  dplyr::mutate(role = c("primary", "primary", rep("task term", length(TASK))),
                p_holm = c(p.adjust(p[1:2], "holm"), rep(NA, length(TASK))),
                sd_pred = c(sd_within, rep(NA, length(TASK))),
                est_per_sd = est * sd_pred, lo_per_sd = lo * sd_pred, hi_per_sd = hi * sd_pred)
lrt <- anova(lme4::lmer(f_task, data = belt, REML = FALSE), lme4::lmer(f_full, data = belt, REML = FALSE))
lrt_row <- tibble::tibble(term = "LRT: rate_wc + depth_wr beyond task terms (ML, 2 df)",
                          est = lrt$Chisq[2], df = lrt$Df[2], p = lrt$`Pr(>Chisq)`[2], role = "primary (joint)")
vc <- as.data.frame(lme4::VarCorr(m1))
prim <- dplyr::bind_rows(prim, lrt_row,
                         tibble::tibble(term = c("participant intercept SD", "residual SD"), est = vc$sdcor,
                                        role = "variance"))
prim <- prim |> dplyr::mutate(epochs = nrow(belt), participants = dplyr::n_distinct(belt$subject),
                              runs = nrun(belt), .before = 1)
cat("\nPRIMARY (lmer, Satterthwaite)\n"); print(as.data.frame(prim), digits = 3)

# Ordinal sensitivity: clmm probit, same terms
belt$arousal_o <- factor(belt$arousal, ordered = TRUE)
m1o <- ordinal::clmm(arousal_o ~ paced + chg + z_end + sal + pacer_base + rate_wc + depth_wr + (1 | subject),
                     data = belt, link = "probit", Hess = TRUE)
co <- coef(summary(m1o))
ord <- tibble::tibble(term = c(MEAS, TASK), est = co[c(MEAS, TASK), 1], se = co[c(MEAS, TASK), 2]) |>
  dplyr::mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, z = est / se, p = 2 * pnorm(-abs(z)),
                model = "clmm probit (sensitivity)", cond_H = summary(m1o)$info$cond.H)

# 2. Secondary ---------
# (a) task-only model, all epochs with arousal (all participants)
alld <- all_set |> dplyr::mutate(subject = factor(subject))
m_task_all <- lmerTest::lmer(f_task, data = alld, REML = TRUE)
sec_a <- lmer_tab(m_task_all, TASK) |> dplyr::mutate(model = "task only, all epochs",
                                                     epochs = nrow(alld), participants = dplyr::n_distinct(alld$subject))
# (b) measured slopes by epoch type (free slope = main term; paced slope = main + interaction)
belt2 <- belt |> dplyr::mutate(rate_p = rate_wc * paced, rate_f = rate_wc * (1 - paced),
                               depth_p = depth_wr * paced, depth_f = depth_wr * (1 - paced))
m_int <- lmerTest::lmer(arousal ~ paced + chg + z_end + sal + pacer_base + rate_p + rate_f + depth_p + depth_f +
                          (1 | subject), data = belt2, REML = TRUE)
sec_b <- lmer_tab(m_int, c("rate_p", "rate_f", "depth_p", "depth_f")) |>
  dplyr::mutate(model = "measured slopes by epoch type", epochs = nrow(belt2),
                participants = dplyr::n_distinct(belt2$subject))
# (c) + PetCO2 in the capnography subset
m_co2 <- lmerTest::lmer(arousal ~ paced + chg + z_end + sal + pacer_base + rate_wc + depth_wr + co2_wr +
                          (1 | subject), data = co2set, REML = TRUE)
sec_c <- lmer_tab(m_co2, c("co2_wr", MEAS)) |>
  dplyr::mutate(model = "+ PetCO2 (belt + capnography subset)", epochs = nrow(co2set),
                participants = dplyr::n_distinct(co2set$subject), sd_pred = c(sd(co2set$co2_wr), NA, NA))
sec <- dplyr::bind_rows(ord, sec_a, sec_b, sec_c)
cat("\nSECONDARY / SENSITIVITY\n"); print(as.data.frame(sec), digits = 3)

# 3. Measurement error: b / lambda (single-term linear regression-calibration approximation) ---------
mer <- purrr::map_dfr(MEAS, function(v) {
  b0 <- prim |> dplyr::filter(term == v)
  lam_est <- lam |> dplyr::filter(epoch_set == "all", term == v) |> dplyr::pull(lambda)
  purrr::map_dfr(c(estimated = lam_est, setNames(LAMBDA_ILLUSTR, paste0("illustr_", LAMBDA_ILLUSTR))),
                 function(l) tibble::tibble(lambda = l), .id = "lambda_label") |>
    dplyr::mutate(term = v, b_obs = b0$est, lo_obs = b0$lo, hi_obs = b0$hi,
                  b_corrected = ifelse(lambda > 0, b_obs / lambda, NA), lo_corrected = ifelse(lambda > 0, lo_obs / lambda, NA),
                  hi_corrected = ifelse(lambda > 0, hi_obs / lambda, NA), .before = 1)
})
mer <- dplyr::bind_rows(lam |> dplyr::mutate(kind = "reliability", .before = 1),
                        mer |> dplyr::mutate(kind = "corrected", .before = 1))
cat("\nMEASUREMENT ERROR\n"); print(as.data.frame(mer), digits = 3)

# 4. Descriptive (all epochs with arousal; participant-centred; participant-cluster bootstrap CIs) ---------
dd <- alld |> dplyr::group_by(subject) |>
  dplyr::mutate(arousal_c = arousal - mean(arousal), conf_c = confidence - mean(confidence)) |> dplyr::ungroup() |>
  dplyr::mutate(outcome = ifelse(paced == 1, paste0("paced: ", sdt_class), paste0("free: report ", response)),
                direction = ifelse(paced == 1, paste0("paced: ", change_direction), "free"))
boot_mean <- function(x, grp) {
  set.seed(SEED); ss <- unique(as.character(x$subject))
  v <- replicate(NBOOT, { k <- sample(ss, length(ss), replace = TRUE)
    mean(dplyr::bind_rows(lapply(k, function(s) x[as.character(x$subject) == s, ]))$arousal_c) })
  unname(quantile(v, c(.025, .975)))
}
desc_by <- function(var) dd |> dplyr::group_by(level = .data[[var]]) |>
  dplyr::group_modify(function(x, k) { cc <- boot_mean(x); tibble::tibble(
    epochs = nrow(x), participants = dplyr::n_distinct(x$subject), arousal_raw_mean = mean(x$arousal),
    arousal_centred_mean = mean(x$arousal_c), lo = cc[1], hi = cc[2]) }) |>
  dplyr::ungroup() |> dplyr::mutate(by = var, .before = 1)
desc <- dplyr::bind_rows(desc_by("outcome"), desc_by("direction"))
# arousal-confidence association
wr <- function(x) x |> dplyr::group_by(subject) |>
  dplyr::filter(sd(arousal) > 0, sd(confidence) > 0, dplyr::n() >= 3) |>
  dplyr::summarise(r = cor(arousal, confidence), .groups = "drop")
assoc <- purrr::map_dfr(list(all = dd, paced = dd[dd$paced == 1, ], free = dd[dd$paced == 0, ]), function(x) {
  w <- wr(x); set.seed(SEED); bs <- replicate(NBOOT, mean(sample(w$r, replace = TRUE)))
  m <- lmerTest::lmer(arousal ~ conf_c + (1 | subject), data = x, REML = TRUE); cs <- coef(summary(m))["conf_c", ]
  tibble::tibble(n_participants_r = nrow(w), mean_within_r = mean(w$r), r_lo = quantile(bs, .025),
                 r_hi = quantile(bs, .975), median_within_r = median(w$r),
                 lmer_slope = cs[1], lmer_lo = cs[1] - qt(.975, cs[3]) * cs[2], lmer_hi = cs[1] + qt(.975, cs[3]) * cs[2],
                 epochs = nrow(x), participants = dplyr::n_distinct(x$subject)) }, .id = "level") |>
  dplyr::mutate(by = "arousal-confidence", .before = 1)
sdw <- dd |> dplyr::group_by(subject) |> dplyr::summarise(sd = sd(arousal), n_distinct = dplyr::n_distinct(arousal))
desc <- dplyr::bind_rows(desc, assoc,
                         tibble::tibble(by = "within-participant SD of arousal", level = "all",
                                        arousal_raw_mean = mean(sdw$sd), epochs = nrow(dd),
                                        participants = nrow(sdw), median_within_r = median(sdw$sd)))
cat("\nDESCRIPTIVE\n"); print(as.data.frame(desc), digits = 3)

readr::write_csv(counts, file.path(rd, "EXPLORATORY_E16_counts.csv"))
readr::write_csv(dplyr::bind_rows(prim, vifs |> dplyr::mutate(role = "VIF"),
                                  cors |> dplyr::mutate(role = "correlation")),
                 file.path(rd, "EXPLORATORY_E16_primary.csv"))
readr::write_csv(sec, file.path(rd, "EXPLORATORY_E16_secondary.csv"))
readr::write_csv(mer, file.path(rd, "EXPLORATORY_E16_measurement_error.csv"))
readr::write_csv(desc, file.path(rd, "EXPLORATORY_E16_descriptive.csv"))
cat("\nwrote", rd, "\n")
