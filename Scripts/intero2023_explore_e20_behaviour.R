# intero2023_explore_e20_behaviour.R -- EXPLORATORY E20c (Preregistration/deviations.md, 2026-11-29;
# logged and committed f220e7f before any value): does breathing depth link arousal to hits?
#
#   Rscript Scripts/intero2023_explore_e20_behaviour.R
#
# Epochs: paced change epochs classed hit (aware) or miss (unaware), with usable breath
# ($OUT/e20/epoch_breath.csv, E16a's measures). depth_wr = log depth centred within run;
# rate_wc = log rate centred within participant. Covariates: |log instructed endpoint|, salience.
# lmer (REML, Satterthwaite), participant intercept:
#   (a) depth_wr ~ hit + cov    (b) arousal ~ hit + depth_wr + rate_wc + cov    (c) arousal ~ hit + cov
# Indirect = a x b(depth); participant-cluster bootstrap 95% CI, 2,000 draws, seed 20261128.
# Output: Analysis/results/EXPLORATORY_E20_behaviour.csv

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args_all <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args_all[grep("--file=", args_all)])))
repo <- dirname(here)
out <- file.path(Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm"), "e20")
rd <- file.path(repo, "Analysis", "results")
SEED <- 20261128; NBOOT <- 2000
key <- c("subject", "bids_entity", "trial_type", "epoch_index")

b <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", ""))
e <- readr::read_csv(file.path(out, "epoch_breath.csv"))
d <- b |> dplyr::filter(trial_type == "paced_breathing", sdt_class %in% c("hit", "miss")) |>
  dplyr::left_join(e |> dplyr::select(dplyr::all_of(key), usable, log_rate, log_amp), by = key) |>
  dplyr::filter(usable %in% TRUE, !is.na(arousal)) |>
  dplyr::mutate(hit = as.integer(sdt_class == "hit"), absz = abs(log(change_amount)),
                sal = ifelse(salience == "high", 0.5, -0.5)) |>
  dplyr::group_by(subject) |> dplyr::mutate(rate_wc = log_rate - mean(log_rate)) |>
  dplyr::group_by(subject, bids_entity) |> dplyr::mutate(depth_wr = log_amp - mean(log_amp)) |>
  dplyr::ungroup() |> dplyr::mutate(subject = factor(subject))

fa <- depth_wr ~ hit + absz + sal + (1 | subject)
fb <- arousal ~ hit + depth_wr + rate_wc + absz + sal + (1 | subject)
fc <- arousal ~ hit + absz + sal + (1 | subject)
fit <- function(f, x) suppressMessages(suppressWarnings(lmerTest::lmer(f, data = x, REML = TRUE)))
coef_rows <- function(m, model) {
  s <- summary(m)$coefficients; ci <- confint(m, method = "Wald", parm = "beta_")
  tibble::tibble(model = model, term = rownames(s), estimate = s[, "Estimate"], se = s[, "Std. Error"],
                 df = s[, "df"], t = s[, "t value"], p = s[, "Pr(>|t|)"],
                 ci_lo = ci[rownames(s), 1], ci_hi = ci[rownames(s), 2])
}
ma <- fit(fa, d); mb <- fit(fb, d); mc <- fit(fc, d)
R <- dplyr::bind_rows(coef_rows(ma, "(a) depth ~ hit"), coef_rows(mb, "(b) arousal ~ hit + depth + rate"),
                      coef_rows(mc, "(c) arousal ~ hit (total)"))

ind <- function(x) {
  a <- lme4::fixef(fit(fa, x))[["hit"]]; bb <- lme4::fixef(fit(fb, x))
  cc <- lme4::fixef(fit(fc, x))[["hit"]]
  c(indirect = a * bb[["depth_wr"]], direct = bb[["hit"]], total = cc, share = a * bb[["depth_wr"]] / cc)
}
pt <- ind(d)
set.seed(SEED)
subs <- levels(d$subject)
bt <- t(replicate(NBOOT, {
  s <- sample(subs, length(subs), replace = TRUE)
  x <- dplyr::bind_rows(lapply(seq_along(s), function(i) d |> dplyr::filter(subject == s[i]) |>
                                 dplyr::mutate(subject = paste0("b", i))))
  x$subject <- factor(x$subject)
  ind(x)
}))
B <- tibble::tibble(model = "indirect via depth (a x b)", term = names(pt), estimate = unname(pt),
                    ci_lo = apply(bt, 2, quantile, .025, na.rm = TRUE), ci_hi = apply(bt, 2, quantile, .975, na.rm = TRUE))
R <- dplyr::bind_rows(R, B) |>
  dplyr::mutate(n_epochs = nrow(d), n_participants = dplyr::n_distinct(d$subject),
                n_hit = sum(d$hit), n_miss = sum(1 - d$hit))
readr::write_csv(R, file.path(rd, "EXPLORATORY_E20_behaviour.csv"))
print(as.data.frame(R |> dplyr::filter(term %in% c("hit", "depth_wr", "rate_wc", "indirect", "direct", "total", "share")) |>
                      dplyr::select(model, term, estimate, ci_lo, ci_hi, p) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
cat("epochs", nrow(d), "participants", dplyr::n_distinct(d$subject), "hits", sum(d$hit), "misses", sum(1 - d$hit), "\n")
