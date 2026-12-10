# intero2023_loc_v_mixed.R -- EXPLORATORY LOC-V (Preregistration/localizer_deviations.md, 2026-12-10), logged and
# committed (df0c185) before any value was computed. Does the block depth slope differ by condition?
#
#   python Scripts/intero2023_loc_t.py tables && Rscript Scripts/intero2023_loc_v_mixed.R
#
# Input : $OUT/loc_c3/loct/input_{ours,2023}.csv; existing MX rows of EXPLORATORY_LOC_block_models.csv and
#         EXPLORATORY_LOC_farb2023_block_models.csv
# Output: Analysis/results/EXPLORATORY_LOC_V_{mx_existing,pooled,depth_range}.csv
# Depth and rate standardised within data set (run-centred value / its SD over the data set's blocks).
# PM: y ~ dataset * condition + z_depth + dataset:z_depth + dataset * z_rate + (1 + z_depth | pid) + (1 | run)
# PX: PM with condition x z_depth. Fallback: drop the random slope. Dataset sum-coded, so slopes are averaged
# over data sets (emtrends). delta = |PM depth slope| / 2; TOST with the 90% CI.

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest", "emmeans")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 200)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}
emm_options(lmer.df = "satterthwaite", lmerTest.limit = 5000)

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
rd <- file.path(dirname(here), "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm", "caren_PIns", "caren_COper", "caren_SM")
PRIMARY <- ROIS[1:3]

# (a) existing MX rows (already seen) ---------
mx <- dplyr::bind_rows(
  readr::read_csv(file.path(rd, "EXPLORATORY_LOC_block_models.csv")) |> dplyr::filter(model == "MX") |>
    dplyr::mutate(dataset = "ours (LOC-G)"),
  readr::read_csv(file.path(rd, "EXPLORATORY_LOC_farb2023_block_models.csv")) |>
    dplyr::filter(model == "MX", variant == "base", set == "active") |> dplyr::mutate(dataset = "2023 (LOC-I)")) |>
  dplyr::filter(grepl("c_logdepth", term)) |>
  dplyr::select(dataset, roi, model, term, estimate, se, df, t, p, ci_lo, ci_hi, random_effects, n_blocks)
readr::write_csv(mx, file.path(rd, "EXPLORATORY_LOC_V_mx_existing.csv"))

# data ---------
rd_in <- function(ds) readr::read_csv(file.path(out, "loc_c3", "loct", sprintf("input_%s.csv", ds))) |>
  dplyr::mutate(dataset = ds)
d <- dplyr::bind_rows(rd_in("ours"), rd_in("2023")) |>
  dplyr::group_by(dataset) |>
  dplyr::mutate(sd_depth = sd(c_logdepth), sd_rate = sd(c_lograte),
                z_depth = c_logdepth / sd_depth, z_rate = c_lograte / sd_rate) |>
  dplyr::ungroup() |>
  dplyr::mutate(dataset = factor(dataset, levels = c("ours", "2023")),
                condition = factor(condition, levels = c("extero", "intero", "match")))
contrasts(d$dataset) <- contr.sum(2)

rng <- d |> dplyr::group_by(dataset, condition) |>
  dplyr::summarise(n_blocks = dplyr::n(), sd_c_logdepth = sd(c_logdepth), q05 = quantile(c_logdepth, .05),
                   q95 = quantile(c_logdepth, .95), min = min(c_logdepth), max = max(c_logdepth),
                   sd_dataset = dplyr::first(sd_depth), .groups = "drop")
readr::write_csv(rng, file.path(rd, "EXPLORATORY_LOC_V_depth_range.csv"))
print(as.data.frame(rng |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))))

bad_fit <- function(m) {
  msg <- m@optinfo$conv$lme4$messages
  isSingular(m) || (!is.null(msg) && length(msg) > 0)
}
fit_fb <- function(fixed, data) {
  for (re in c("(1 + z_depth | pid)", "(1 | pid)")) {
    m <- suppressMessages(suppressWarnings(lmerTest::lmer(as.formula(paste("y ~", fixed, "+", re, "+ (1 | run_id)")),
                                                          data = data, REML = TRUE, control = CTRL)))
    if (!bad_fit(m)) return(list(m = m, re = re))
  }
  list(m = m, re = paste(re, "(still singular)"))
}

FPM <- "dataset * condition + z_depth + dataset:z_depth + dataset * z_rate"
FPX <- "dataset * condition + condition * z_depth + dataset:z_depth + dataset * z_rate"
F3 <- "dataset * condition * z_depth + dataset * z_rate"
res <- list()
for (roi in ROIS) {
  d$y <- d[[roi]]
  pm <- fit_fb(FPM, d); px <- fit_fb(FPX, d)
  main <- summary(emmeans::emtrends(pm$m, ~ 1, var = "z_depth"), infer = c(TRUE, TRUE))
  delta <- abs(main$z_depth.trend) / 2
  res[[length(res) + 1]] <- tibble::tibble(roi = roi, model = "PM", term = "depth slope (per SD, avg over data sets)",
                                           estimate = main$z_depth.trend, se = main$SE, df = main$df,
                                           ci_lo = main$lower.CL, ci_hi = main$upper.CL, p = main$p.value,
                                           delta = delta, random_effects = pm$re)
  tr <- emmeans::emtrends(px$m, ~ condition, var = "z_depth")
  ts <- summary(tr, infer = c(TRUE, TRUE))
  res[[length(res) + 1]] <- tibble::tibble(roi = roi, model = "PX", term = paste0("depth slope: ", ts$condition),
                                           estimate = ts$z_depth.trend, se = ts$SE, df = ts$df, ci_lo = ts$lower.CL,
                                           ci_hi = ts$upper.CL, p = ts$p.value, delta = delta, random_effects = px$re)
  ct <- emmeans::contrast(tr, list("intero - extero" = c(-1, 1, 0), "match - extero" = c(-1, 0, 1),
                                   "match - intero" = c(0, -1, 1)))
  c95 <- summary(ct, infer = c(TRUE, TRUE)); c90 <- summary(ct, infer = c(TRUE, TRUE), level = 0.90)
  p_lo <- pt((c95$estimate + delta) / c95$SE, c95$df, lower.tail = FALSE)
  p_hi <- pt((c95$estimate - delta) / c95$SE, c95$df, lower.tail = TRUE)
  res[[length(res) + 1]] <- tibble::tibble(roi = roi, model = "PX", term = paste0("slope difference: ", c95$contrast),
                                           estimate = c95$estimate, se = c95$SE, df = c95$df, ci_lo = c95$lower.CL,
                                           ci_hi = c95$upper.CL, p = c95$p.value, ci90_lo = c90$lower.CL,
                                           ci90_hi = c90$upper.CL, delta = delta, p_tost = pmax(p_lo, p_hi),
                                           equivalent = c90$lower.CL > -delta & c90$upper.CL < delta,
                                           random_effects = px$re)
  m3 <- suppressMessages(suppressWarnings(lmerTest::lmer(as.formula(paste("y ~", F3, "+ (1 | pid) + (1 | run_id)")),
                                                         data = d, REML = TRUE, control = CTRL)))
  t3 <- summary(emmeans::emtrends(m3, ~ condition | dataset, var = "z_depth"), infer = c(TRUE, TRUE))
  res[[length(res) + 1]] <- tibble::tibble(roi = roi, model = "three-way (descriptive)",
                                           term = paste0("depth slope: ", t3$dataset, " ", t3$condition),
                                           estimate = t3$z_depth.trend, se = t3$SE, df = t3$df, ci_lo = t3$lower.CL,
                                           ci_hi = t3$upper.CL, p = t3$p.value, random_effects = "(1 | pid) + (1 | run)")
}
R <- dplyr::bind_rows(res) |> dplyr::mutate(role = ifelse(roi %in% PRIMARY, "primary", "secondary"),
                                            n_blocks = nrow(d), n_participants = dplyr::n_distinct(d$pid),
                                            units = "PSC per within-data-set SD of run-centred log depth")
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_V_pooled.csv"))
print(as.data.frame(R |> dplyr::filter(model != "three-way (descriptive)") |>
                      dplyr::select(roi, model, term, estimate, ci_lo, ci_hi, p, ci90_lo, ci90_hi, delta, p_tost,
                                    equivalent, random_effects) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
