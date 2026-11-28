# intero2023_loc_svm_transfer_mixed.R -- EXPLORATORY (localizer_deviations.md, 2026-11-28, "SVM transfer"):
# mixed models on the per-epoch localizer-SVM score (Scripts/intero2023_loc_svm_transfer.py run).
#
#   Rscript Scripts/intero2023_loc_svm_transfer_mixed.R            # reads/writes Analysis/results
#   SVMT_DRYRUN_DIR=<dir> Rscript ...                              # dry run on the shuffled table in <dir>
#
# S1  lmer(score_z ~ outcome + sal + dir + run + (1 | subject)), paced epochs; outcome unaware (reference) /
#     aware / wrong direction / No Change; sal +1/2 step, -1/2 ramp, 0 No Change; dir +1/2 Faster, -1/2 Slower,
#     0 No Change; run a factor. Tested: aware - unaware (two-sided, Satterthwaite).
# S2  lmer(conf_w ~ score_z + outcome + sal + dir + (1 | subject)), conf_w = confidence centred on the
#     participant's paced mean. Tested: the score slope.
# B   breathing control: S1 and S2 on paced change epochs with all four breathing features (epoch RVT,
#     direction-aligned period-ratio deviation, paced PLV, MAE), without and with the four features
#     (each centred within participant on that subset); and S1 + the epoch's mean beta (full sample).
# score_z = the SAL u SMN Intero-Extero pattern score, centred on the participant x run paced mean and
# divided by the pooled within-run SD of the centred paced scores.

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest")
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
dry <- Sys.getenv("SVMT_DRYRUN_DIR", "")
rd <- if (nzchar(dry)) dry else file.path(repo, "Analysis", "results")
TAG <- "EXPLORATORY_LOC_svmtransfer"

e <- readr::read_csv(file.path(rd, paste0(TAG, "_epochs.csv")), na = c("NA", ""))
p <- e |>
  dplyr::filter(epoch_type == "paced") |>
  dplyr::group_by(subject) |>
  dplyr::mutate(conf_w = confidence - mean(confidence, na.rm = TRUE)) |>
  dplyr::ungroup() |>
  dplyr::mutate(outcome = factor(outcome, levels = c("unaware", "aware", "wrongdir", "nochange")),
                run = factor(run), subject = factor(subject), score_z = s_ie_pattern_z)
stopifnot(!anyNA(p$outcome), !anyNA(p$sal), !anyNA(p$dir))

coef_row <- function(fit, term, family, model, note = "") {
  cs <- summary(fit)$coefficients
  ci <- cs[term, "Estimate"] + c(-1, 1) * qt(.975, cs[term, "df"]) * cs[term, "Std. Error"]
  tibble::tibble(family = family, model = model, term = term, est = cs[term, "Estimate"],
                 se = cs[term, "Std. Error"], lo = ci[1], hi = ci[2], df = cs[term, "df"],
                 t = cs[term, "t value"], p = cs[term, "Pr(>|t|)"], n_epochs = nobs(fit),
                 n_participants = lme4::ngrps(fit)[["subject"]], note = note)
}
fitl <- function(f, d) lmerTest::lmer(f, data = d, REML = TRUE)

out <- list()
# S1
s1 <- fitl(score_z ~ outcome + sal + dir + run + (1 | subject), p)
out[[1]] <- coef_row(s1, "outcomeaware", "S1", "score_z ~ outcome + sal + dir + run + (1|subject)")
out[[2]] <- coef_row(s1, "outcomewrongdir", "S1 (descriptive)", "same model: wrong direction - unaware")
out[[3]] <- coef_row(s1, "outcomenochange", "S1 (descriptive)", "same model: No Change - unaware")
a1 <- anova(s1)
out[[4]] <- tibble::tibble(family = "S1 (descriptive)", model = "same model: outcome F", term = "outcome",
                           est = a1["outcome", "F value"], df = a1["outcome", "DenDF"], p = a1["outcome", "Pr(>F)"],
                           n_epochs = nobs(s1), n_participants = lme4::ngrps(s1)[["subject"]])
# S2
pc <- p |> dplyr::filter(!is.na(conf_w))
s2 <- fitl(conf_w ~ score_z + outcome + sal + dir + (1 | subject), pc)
out[[5]] <- coef_row(s2, "score_z", "S2", "conf_w ~ score_z + outcome + sal + dir + (1|subject)")
# B: breathing control on the complete-physiology change epochs
ph <- p |>
  dplyr::filter(outcome != "nochange", !is.na(rvt), !is.na(ratio_dev), !is.na(plv), !is.na(mae), !is.na(conf_w)) |>
  dplyr::group_by(subject) |>
  dplyr::mutate(dplyr::across(c(rvt, ratio_dev, plv, mae), ~ .x - mean(.x), .names = "{.col}_w")) |>
  dplyr::ungroup() |>
  dplyr::mutate(outcome = droplevels(outcome), subject = droplevels(subject))
b0 <- fitl(score_z ~ outcome + sal + dir + run + (1 | subject), ph)
b1 <- fitl(score_z ~ outcome + sal + dir + run + rvt_w + ratio_dev_w + plv_w + mae_w + (1 | subject), ph)
out[[6]] <- coef_row(b0, "outcomeaware", "B", "S1 on the physiology subset, no breathing covariates")
out[[7]] <- coef_row(b1, "outcomeaware", "B", "S1 on the physiology subset + RVT, ratio deviation, PLV, MAE")
for (v in c("rvt_w", "ratio_dev_w", "plv_w", "mae_w"))
  out[[length(out) + 1]] <- coef_row(b1, v, "B (descriptive)", "S1 + breathing: covariate")
c0 <- fitl(conf_w ~ score_z + outcome + sal + dir + (1 | subject), ph)
c1 <- fitl(conf_w ~ score_z + outcome + sal + dir + rvt_w + ratio_dev_w + plv_w + mae_w + (1 | subject), ph)
out[[length(out) + 1]] <- coef_row(c0, "score_z", "B", "S2 on the physiology subset, no breathing covariates")
out[[length(out) + 1]] <- coef_row(c1, "score_z", "B", "S2 on the physiology subset + RVT, ratio deviation, PLV, MAE")
# B: the epoch's mean beta as a competing predictor (full sample)
m1 <- fitl(score_z ~ outcome + sal + dir + run + mean_beta_c + (1 | subject), p)
out[[length(out) + 1]] <- coef_row(m1, "outcomeaware", "B", "S1 + epoch mean beta (centred within run)")
out[[length(out) + 1]] <- coef_row(m1, "mean_beta_c", "B (descriptive)", "S1 + epoch mean beta: covariate")
mm <- dplyr::bind_rows(out)
readr::write_csv(mm, file.path(rd, paste0(TAG, "_mixed.csv")))
if (!nzchar(dry)) print(as.data.frame(mm), digits = 3) else cat("dry run: mixed models fitted,", nrow(mm), "rows\n")
