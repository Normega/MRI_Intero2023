# intero2023_explore_e21_mixed.R -- EXPLORATORY E21 (Preregistration/deviations.md, 2026-12-01):
# is H1 (paced < free) explained by epoch-level breathing depth and rate? LOC-G's model on the breathing runs.
#
#   Rscript Scripts/intero2023_explore_e21_mixed.R
#
# Input : $OUT/e21/epoch_model_table.csv (intero2023_explore_e21.py betas)
# Output: Analysis/results/EXPLORATORY_E21_models.csv
# Models (reference = free; covariates centred within run; same epochs within each set):
#   M0 : type
#   M1 : type + c_logdepth + c_lograte                              [primary: paced coefficient, H1 masks, Holm x3]
#   MX : type * c_logdepth + c_lograte                              (depth slope by epoch type)
#   M1 (PetCO2 epochs) and M2 = M1 + c_petco2 on the epochs with PetCO2 (secondary)
# Random effects: LOC-G's fallback (random depth slope first), (1 | run) throughout. lme4 REML, Satterthwaite df.

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
rd <- file.path(dirname(here), "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
d0 <- readr::read_csv(file.path(out, "e21", "epoch_model_table.csv")) |>
  dplyr::mutate(subject = factor(subject), run_id = factor(paste(subject, bids_entity)),
                type = factor(type, levels = c("free", "paced")))

ROIS <- c("caren_PIns", "caren_COper", "caren_SM", "cortex_gm")
H1 <- c("caren_PIns", "caren_COper", "caren_SM")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
bad_fit <- function(m) {
  msg <- m@optinfo$conv$lme4$messages
  isSingular(m) || (!is.null(msg) && length(msg) > 0)
}
re_terms <- function(slope) {
  c(full = sprintf("(1 + type + %s | subject)", slope),
    uncorr = sprintf("(1 + type + %s || subject)", slope),
    noslope = "(1 + type | subject)",
    nocond = "(1 | subject)")
}
fit_seq <- function(fixed, data, slope) {
  res <- NULL
  for (nm in names(re_terms(slope))) {
    if (is.na(slope) && nm %in% c("full", "uncorr")) next
    f <- as.formula(paste("y ~", fixed, "+", re_terms(slope)[[nm]], "+ (1 | run_id)"))
    m <- suppressMessages(suppressWarnings(lmerTest::lmer(f, data = data, REML = TRUE, control = CTRL)))
    res <- list(m = m, re = nm)
    if (!bad_fit(m)) return(res)
  }
  res$re <- paste0(res$re, " (still singular)")
  res
}
rows_of <- function(fr, roi, model, data) {
  s <- summary(fr$m)$coefficients
  ci <- confint(fr$m, method = "Wald", parm = "beta_")
  tibble::tibble(roi = roi, model = model, term = rownames(s), estimate = s[, "Estimate"], se = s[, "Std. Error"],
                 df = s[, "df"], t = s[, "t value"], p = s[, "Pr(>|t|)"],
                 ci_lo = ci[rownames(s), 1], ci_hi = ci[rownames(s), 2],
                 random_effects = fr$re, n_participants = dplyr::n_distinct(data$subject),
                 n_runs = dplyr::n_distinct(data$run_id), n_epochs = nrow(data))
}

base <- "type + c_logdepth + c_lograte"
res <- list()
for (roi in ROIS) {
  d <- d0 |> dplyr::mutate(y = .data[[roi]])
  res[[length(res) + 1]] <- rows_of(fit_seq("type", d, NA), roi, "M0", d)
  res[[length(res) + 1]] <- rows_of(fit_seq(base, d, "c_logdepth"), roi, "M1", d)
  res[[length(res) + 1]] <- rows_of(fit_seq("type * c_logdepth + c_lograte", d, "c_logdepth"), roi, "MX", d)
  d2 <- d |> dplyr::filter(!is.na(c_petco2))
  res[[length(res) + 1]] <- rows_of(fit_seq(base, d2, "c_logdepth"), roi, "M1 (PetCO2 epochs)", d2)
  res[[length(res) + 1]] <- rows_of(fit_seq(paste(base, "+ c_petco2"), d2, "c_logdepth"), roi, "M2", d2)
}
R <- dplyr::bind_rows(res)
R$p_holm3 <- NA_real_
for (tm in c("typepaced", "c_logdepth")) {
  ix <- which(R$model == "M1" & R$term == tm & R$roi %in% H1)
  R$p_holm3[ix] <- p.adjust(R$p[ix], method = "holm")
}
sh <- R |> dplyr::filter(term == "typepaced", model %in% c("M0", "M1")) |>
  dplyr::select(roi, model, estimate) |> tidyr::pivot_wider(names_from = model, values_from = estimate) |>
  dplyr::mutate(model = "M1 vs M0", term = "share removed (1 - M1/M0)", estimate = 1 - M1 / M0) |>
  dplyr::select(roi, model, term, estimate)
R <- dplyr::bind_rows(R, sh)
readr::write_csv(R, file.path(rd, "EXPLORATORY_E21_models.csv"))
show <- R |> dplyr::filter(term %in% c("typepaced", "c_logdepth", "c_lograte", "typepaced:c_logdepth", "c_petco2",
                                       "share removed (1 - M1/M0)")) |>
  dplyr::select(roi, model, term, estimate, ci_lo, ci_hi, p, p_holm3, random_effects, n_epochs)
print(as.data.frame(show |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
