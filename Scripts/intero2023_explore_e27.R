# intero2023_explore_e27.R -- EXPLORATORY E27 (Preregistration/deviations.md, 2026-12-10), logged and committed
# (e702d06) before any value was computed. Does end-tidal CO2 rise with a slower pacer while BOLD falls?
#
#   python Scripts/intero2023_explore_e27.py && Rscript Scripts/intero2023_explore_e27.R
#
# Inputs : $OUT/loc_c3/locyz/e27_epochs.csv, Data/breathing_trials.csv
# Output : Analysis/results/EXPLORATORY_E27_models.csv
# Paced epochs (E26). z_end = log(change_amount); chg; sal (+/-1/2); depth, rate re-centred within run (E26).
# (1) PetCO2 (late epoch, primary; post = end + 0-12 s, secondary) ~ z_end + chg + sal [+ depth + rate]
# (2) E26 total effect on the PetCO2 subset: BOLD ~ z_end + chg + sal
# (3) rating-window BOLD ~ z_end + chg + sal (all paced epochs and the PetCO2 subset)
# lmerTest, (1 | subject) + (1 | run); participant-cluster bootstrap (2,000, seed 20261210), percentile 95% CIs.

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest", "parallel")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 220)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
repo <- dirname(here)
rd <- file.path(repo, "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
NB <- as.integer(Sys.getenv("E27_NB", "2000"))
CTRL <- lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
ROIS <- c("cortex_gm", "caren_PIns", "caren_COper", "caren_SM", "caren_AInsL", "caren_AInsR", "caren_dACC",
          "ieat_ACCsphere")

key <- c("subject", "bids_entity", "trial_type", "epoch_index")
b <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", "")) |>
  dplyr::select(dplyr::all_of(key), change_direction, change_amount, salience)
E <- readr::read_csv(file.path(out, "loc_c3", "locyz", "e27_epochs.csv")) |>
  dplyr::left_join(b, by = key) |>
  dplyr::mutate(z_end = log(change_amount), chg = as.integer(change_direction %in% c("Faster", "Slower")),
                sal = dplyr::case_when(salience == "high" ~ 0.5, salience == "low" ~ -0.5, TRUE ~ 0),
                run_id = paste(subject, bids_entity)) |>
  dplyr::group_by(run_id) |>
  dplyr::mutate(depth = log_amp - mean(log_amp), rate = log_rate - mean(log_rate)) |>
  dplyr::ungroup()
stopifnot(nrow(E) == 269, all(is.finite(E$z_end)))
Ec <- E |> dplyr::filter(!is.na(petco2_late))
cat("paced epochs", nrow(E), "; PetCO2 subset", nrow(Ec), "epochs,", dplyr::n_distinct(Ec$subject), "participants\n")
print(table(Ec$change_direction))

# analyses: name, outcome column, data subset, formula
AN <- list()
for (w in c("late", "post")) {
  AN[[length(AN) + 1]] <- list(analysis = paste0("PetCO2 ", w), outcome = paste0("petco2_", w), roi = "",
                               subset = "PetCO2", f = "z_end + chg + sal")
  AN[[length(AN) + 1]] <- list(analysis = paste0("PetCO2 ", w, " + depth + rate"), outcome = paste0("petco2_", w), roi = "",
                               subset = "PetCO2", f = "z_end + chg + sal + depth + rate")
}
for (roi in ROIS) {
  AN[[length(AN) + 1]] <- list(analysis = "E26 total effect (epoch BOLD)", outcome = roi, roi = roi, subset = "PetCO2",
                               f = "z_end + chg + sal")
  AN[[length(AN) + 1]] <- list(analysis = "E26 total effect (epoch BOLD)", outcome = roi, roi = roi, subset = "all",
                               f = "z_end + chg + sal")
  AN[[length(AN) + 1]] <- list(analysis = "rating-window BOLD", outcome = paste0("rating__", roi), roi = roi,
                               subset = "PetCO2", f = "z_end + chg + sal")
  AN[[length(AN) + 1]] <- list(analysis = "rating-window BOLD", outcome = paste0("rating__", roi), roi = roi,
                               subset = "all", f = "z_end + chg + sal")
}
dat <- function(a, d) {
  d <- if (a$subset == "PetCO2") d |> dplyr::filter(!is.na(petco2_late), !is.na(petco2_post)) else d
  d$y <- d[[a$outcome]]
  d |> dplyr::filter(!is.na(y))
}
fitm <- function(a, d) suppressMessages(suppressWarnings(
  lmerTest::lmer(as.formula(paste("y ~", a$f, "+ (1 | subject) + (1 | run_id)")), data = d, REML = TRUE, control = CTRL)))
zcoef <- function(a, d) unname(lme4::fixef(suppressMessages(suppressWarnings(
  lme4::lmer(as.formula(paste("y ~", a$f, "+ (1 | subject) + (1 | run_id)")), data = d, control = CTRL))))["z_end"])

by_s <- split(E, E$subject); ids <- names(by_s)
set.seed(20261210)
draws <- lapply(seq_len(NB), function(k) sample(ids, length(ids), replace = TRUE))
BT <- do.call(rbind, parallel::mclapply(seq_len(NB), function(k) {
  db <- dplyr::bind_rows(lapply(seq_along(draws[[k]]), function(i) {
    x <- by_s[[draws[[k]][i]]]; x$subject <- paste0(x$subject, "#", i); x$run_id <- paste0(x$run_id, "#", i); x }))
  sapply(AN, function(a) { d <- dat(a, db); if (dplyr::n_distinct(d$subject) < 3) NA_real_ else zcoef(a, d) })
}, mc.cores = 8))

rows <- list()
for (j in seq_along(AN)) {
  a <- AN[[j]]; d <- dat(a, E); m <- fitm(a, d)
  s <- summary(m)$coefficients; ci <- confint(m, method = "Wald", parm = "beta_")
  for (tm in intersect(c("z_end", "chg", "sal", "depth", "rate"), rownames(s))) {
    rows[[length(rows) + 1]] <- tibble::tibble(
      analysis = a$analysis, outcome = a$outcome, roi = a$roi, subset = a$subset, formula = a$f, term = tm,
      estimate = s[tm, "Estimate"], se = s[tm, "Std. Error"], df = s[tm, "df"], p = s[tm, "Pr(>|t|)"],
      ci_lo = ci[tm, 1], ci_hi = ci[tm, 2],
      boot_lo = if (tm == "z_end") quantile(BT[, j], .025, na.rm = TRUE) else NA_real_,
      boot_hi = if (tm == "z_end") quantile(BT[, j], .975, na.rm = TRUE) else NA_real_,
      n_epochs = nrow(d), n_participants = dplyr::n_distinct(d$subject))
  }
}
R <- dplyr::bind_rows(rows) |>
  dplyr::mutate(units = ifelse(grepl("PetCO2", analysis), "PetCO2 (raw units of petco2_raw) per log unit of the period ratio",
                               "PSC per log unit of the period ratio"))
readr::write_csv(R, file.path(rd, "EXPLORATORY_E27_models.csv"))
# descriptive: mean PetCO2 by instructed direction (PetCO2 subset, run-centred)
desc <- Ec |> dplyr::group_by(run_id) |>
  dplyr::mutate(dplyr::across(c(petco2_late, petco2_post), ~ .x - mean(.x, na.rm = TRUE), .names = "c_{.col}")) |>
  dplyr::group_by(change_direction) |>
  dplyr::summarise(n = dplyr::n(), late_mean = mean(petco2_late), c_late = mean(c_petco2_late, na.rm = TRUE),
                   c_post = mean(c_petco2_post, na.rm = TRUE), .groups = "drop")
print(as.data.frame(desc))
print(as.data.frame(R |> dplyr::filter(term == "z_end") |>
                      dplyr::select(analysis, roi, subset, estimate, ci_lo, ci_hi, boot_lo, boot_hi, p, n_epochs, n_participants) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
