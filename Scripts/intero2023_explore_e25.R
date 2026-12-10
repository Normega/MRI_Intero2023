# intero2023_explore_e25.R -- EXPLORATORY E25 (Preregistration/deviations.md, 2026-12-10), logged and committed
# (df0c185) before any value was computed. Behaviour only: does arousal follow breathing on slower or lagged
# time scales (within run)?
#
#   Rscript Scripts/intero2023_explore_e25.R
#
# Inputs : Data/breathing_trials.csv (arousal, change_direction, change_amount, salience),
#          $OUT/e20/epoch_breath.csv (E16a's per-epoch log depth / log rate; usable = belt-measured, >= 3 breaths)
# Outputs: Analysis/results/EXPLORATORY_E25_{models,bounds}.csv
# Terms (E16a): paced, chg, z_end, sal; depth_wr (log depth centred within run), rate_wc (log rate centred within
# participant); time = onset (min) from run start, centred. Lag terms = the preceding epoch's depth_wr / rate_wc
# (k = 1) or the mean of the two preceding epochs (k = 2), which must be belt-usable.
# A1/A2 lag models; B1-B3 drift; C1 free epochs only. lmerTest REML (ML for LRTs), (1 | participant).
# Standardised slope = b x within-run SD(predictor) / within-participant SD(arousal); SESOI +/-0.10 (TOST, 90% CI);
# BF01 normal approximation (LOC-M), prior SD 0.3 (0.15, 0.5).

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 200)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
repo <- dirname(here)
rd <- file.path(repo, "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
SESOI <- 0.10
TAU <- c(primary = 0.3, low = 0.15, high = 0.5)

key <- c("subject", "bids_entity", "trial_type", "epoch_index")
b <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", ""))
eb <- readr::read_csv(file.path(out, "e20", "epoch_breath.csv"), na = c("NA", "n/a", "")) |>
  dplyr::select(dplyr::all_of(key), log_amp, log_rate, usable)
d <- b |> dplyr::left_join(eb, by = key) |>
  dplyr::mutate(usable = usable %in% TRUE & subject != "sub-070",
                paced = as.integer(trial_type == "paced_breathing"),
                chg = as.integer(paced == 1 & change_direction %in% c("Faster", "Slower")),
                z_end = ifelse(paced == 1, log(change_amount), 0),
                sal = dplyr::case_when(paced == 1 & salience == "high" ~ 0.5, paced == 1 & salience == "low" ~ -0.5,
                                       TRUE ~ 0)) |>
  dplyr::arrange(subject, bids_entity, onset)
# belt-set centring (E16a): depth within run, rate within participant, over usable rated epochs
bs <- d$usable & !is.na(d$arousal)
d <- d |> dplyr::mutate(bs = bs) |>
  dplyr::group_by(subject) |>
  dplyr::mutate(rate_wc = ifelse(bs, log_rate - mean(log_rate[bs]), NA_real_)) |>
  dplyr::group_by(subject, bids_entity) |>
  dplyr::mutate(depth_wr = ifelse(bs, log_amp - mean(log_amp[bs]), NA_real_),
                depth_lag1 = dplyr::lag(depth_wr, 1), rate_lag1 = dplyr::lag(rate_wc, 1),
                depth_lag2m = (dplyr::lag(depth_wr, 1) + dplyr::lag(depth_wr, 2)) / 2,
                rate_lag2m = (dplyr::lag(rate_wc, 1) + dplyr::lag(rate_wc, 2)) / 2,
                prev_chg = dplyr::lag(chg, 1), prev_z_end = dplyr::lag(z_end, 1), prev_sal = dplyr::lag(sal, 1),
                time = onset / 60) |>
  dplyr::ungroup() |>
  dplyr::mutate(time = time - mean(time[bs]))
belt <- d |> dplyr::filter(bs) |> dplyr::mutate(subject = factor(subject))
cat("belt set:", nrow(belt), "epochs,", dplyr::n_distinct(belt$subject), "participants\n")

TASK <- "paced + chg + z_end + sal"
SETS <- list(
  A1 = list(data = belt |> dplyr::filter(is.finite(depth_lag1), is.finite(rate_lag1)),
            f = paste("arousal ~", TASK, "+ depth_wr + rate_wc + depth_lag1 + rate_lag1"),
            lrt_drop = c("depth_lag1", "rate_lag1")),
  A2 = list(data = belt |> dplyr::filter(is.finite(depth_lag2m), is.finite(rate_lag2m)),
            f = paste("arousal ~", TASK, "+ depth_wr + rate_wc + depth_lag2m + rate_lag2m"),
            lrt_drop = c("depth_lag2m", "rate_lag2m")),
  B1 = list(data = belt, f = paste("arousal ~", TASK, "+ time")),
  B2 = list(data = belt, f = paste("arousal ~", TASK, "+ time + depth_wr + rate_wc"), lrt_drop = c("depth_wr", "rate_wc")),
  B3_depth = list(data = belt, f = paste("depth_wr ~", TASK, "+ time")),
  B3_rate = list(data = belt, f = paste("rate_wc ~", TASK, "+ time")),
  C1 = list(data = belt |> dplyr::filter(paced == 0, is.finite(depth_lag1), is.finite(rate_lag1)),
            f = "arousal ~ depth_wr + rate_wc + depth_lag1 + rate_lag1 + time + prev_chg + prev_z_end + prev_sal",
            lrt_drop = c("depth_lag1", "rate_lag1")))

wsd_run <- function(dd, v) sd(dd[[v]] - ave(dd[[v]], dd$subject, dd$bids_entity))
bf01 <- function(b, se, tau) dnorm(b, 0, se) / dnorm(b, 0, sqrt(se^2 + tau^2))

rows <- list(); lrts <- list()
for (nm in names(SETS)) {
  S <- SETS[[nm]]; dd <- S$data |> dplyr::mutate(subject = droplevels(factor(subject)))
  m <- lmerTest::lmer(as.formula(paste(S$f, "+ (1 | subject)")), data = dd, REML = TRUE)
  s <- summary(m)$coefficients
  ci <- confint(m, method = "Wald", parm = "beta_")
  yv <- all.vars(as.formula(S$f))[1]
  ysd <- sd(dd[[yv]] - ave(dd[[yv]], dd$subject))
  for (tm in setdiff(rownames(s), "(Intercept)")) {
    xsd <- if (tm %in% names(dd) && is.numeric(dd[[tm]])) wsd_run(dd, tm) else NA_real_
    k <- if (yv == "arousal") xsd / ysd else NA_real_
    rows[[length(rows) + 1]] <- tibble::tibble(
      model = nm, outcome = yv, term = tm, estimate = s[tm, "Estimate"], se = s[tm, "Std. Error"], df = s[tm, "df"],
      t = s[tm, "t value"], p = s[tm, "Pr(>|t|)"], ci_lo = ci[tm, 1], ci_hi = ci[tm, 2],
      sd_within_run_predictor = xsd, sd_within_participant_outcome = ysd, std_slope = s[tm, "Estimate"] * k,
      std_se = s[tm, "Std. Error"] * k, epochs = nrow(dd), participants = dplyr::n_distinct(dd$subject),
      runs = dplyr::n_distinct(paste(dd$subject, dd$bids_entity)))
  }
  if (!is.null(S$lrt_drop)) {
    m1 <- lme4::lmer(as.formula(paste(S$f, "+ (1 | subject)")), data = dd, REML = FALSE)
    f0 <- paste(S$f, paste("-", S$lrt_drop, collapse = " "))
    m0 <- lme4::lmer(as.formula(paste(f0, "+ (1 | subject)")), data = dd, REML = FALSE)
    a <- anova(m0, m1)
    lrts[[nm]] <- tibble::tibble(model = nm, outcome = "arousal", term = paste("LRT:", paste(S$lrt_drop, collapse = " + ")),
                                 chisq = a$Chisq[2], df = a$Df[2], p = a$`Pr(>Chisq)`[2],
                                 bic_bf01 = exp((BIC(m1) - BIC(m0)) / 2), epochs = nrow(dd))
  }
}
M <- dplyr::bind_rows(rows)
M$p_holm2 <- NA_real_
ix <- which(M$model == "A1" & M$term %in% c("depth_lag1", "rate_lag1"))
M$p_holm2[ix] <- p.adjust(M$p[ix], method = "holm")
M <- dplyr::bind_rows(M, dplyr::bind_rows(lrts))
readr::write_csv(M, file.path(rd, "EXPLORATORY_E25_models.csv"))

BR <- M |> dplyr::filter(outcome == "arousal", !is.na(std_slope),
                         grepl("depth|rate|time", term)) |>
  dplyr::mutate(z90 = qnorm(.95), std_ci90_lo = std_slope - z90 * std_se, std_ci90_hi = std_slope + z90 * std_se,
                tost_equivalent = std_ci90_lo > -SESOI & std_ci90_hi < SESOI, sesoi = SESOI,
                BF01_prior0.3 = bf01(std_slope, std_se, TAU[["primary"]]),
                BF01_prior0.15 = bf01(std_slope, std_se, TAU[["low"]]),
                BF01_prior0.5 = bf01(std_slope, std_se, TAU[["high"]]),
                reading = dplyr::case_when(tost_equivalent & BF01_prior0.3 > 3 ~ "evidence for no association (TOST and BF01 > 3)",
                                           tost_equivalent ~ "bounded within +/-0.10 (TOST); BF inconclusive",
                                           p < .05 ~ "association (p < .05)",
                                           TRUE ~ "inconclusive")) |>
  dplyr::select(model, term, std_slope, std_se, std_ci90_lo, std_ci90_hi, sesoi, tost_equivalent, p,
                BF01_prior0.3, BF01_prior0.15, BF01_prior0.5, reading, epochs, participants)
readr::write_csv(BR, file.path(rd, "EXPLORATORY_E25_bounds.csv"))
print(as.data.frame(M |> dplyr::select(model, outcome, term, estimate, ci_lo, ci_hi, p, p_holm2, std_slope, chisq, bic_bf01, epochs) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
print(as.data.frame(BR |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
