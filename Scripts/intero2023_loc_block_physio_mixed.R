# intero2023_loc_block_physio_mixed.R -- EXPLORATORY LOC-G (Preregistration/localizer_deviations.md,
# 2026-11-29): within-person block-level breathing models of the localizer contrasts.
# Logged and committed (475ad06) before any block beta was computed.
#
#   Rscript Scripts/intero2023_loc_block_physio_mixed.R
#
# Input : $OUT/loc_c3/block_physio/block_model_table.csv (intero2023_loc_block_physio.py table)
# Output: Analysis/results/EXPLORATORY_LOC_block_models.csv
# M0: beta ~ condition + (1 + condition | subject) + (1 | run)
# M1: beta ~ condition + c_logdepth + c_lograte + (1 + condition + c_logdepth | subject) + (1 | run)   [primary]
# M2: M1 + c_petco2, blocks with PetCO2 (M0 / M1 refitted on the same blocks for context)
# MX: M1 with condition x c_logdepth
# Random-effects fallback when singular / not converged: uncorrelated, then drop the random depth
# slope, then drop the random condition slope. Condition reference = Extero.
# lme4 REML, lmerTest Satterthwaite df; Match - Intero via emmeans (covariates at 0 = run mean).

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest", "emmeans")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE)
}
emm_options(lmer.df = "satterthwaite")

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
rd <- file.path(dirname(here), "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
d0 <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv")) |>
  dplyr::mutate(subject = factor(subject), run_id = factor(paste(subject, run)),
                condition = factor(condition, levels = c("extero", "intero", "match")))

ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

bad_fit <- function(m) {
  msg <- m@optinfo$conv$lme4$messages
  isSingular(m) || (!is.null(msg) && length(msg) > 0)
}

# random-effects structures in fallback order; `slope` is the covariate given a random slope
re_terms <- function(slope) {
  c(full   = sprintf("(1 + condition + %s | subject)", slope),
    uncorr = sprintf("(1 + condition + %s || subject)", slope),
    noslope = "(1 + condition | subject)",
    nocond = "(1 | subject)")
}

fit_seq <- function(fixed, data, slope) {
  res <- NULL
  for (nm in names(re_terms(slope))) {
    re <- re_terms(slope)[[nm]]
    if (is.na(slope) && nm %in% c("full", "uncorr")) next
    f <- as.formula(paste("y ~", fixed, "+", re, "+ (1 | run_id)"))
    m <- suppressMessages(suppressWarnings(lmerTest::lmer(f, data = data, REML = TRUE, control = CTRL)))
    res <- list(m = m, re = nm)
    if (!bad_fit(m)) return(res)
  }
  res$re <- paste0(res$re, " (still singular)")
  res
}

rows_of <- function(fr, roi, model, data) {
  m <- fr$m
  s <- summary(m)$coefficients
  ci <- confint(m, method = "Wald", parm = "beta_")
  fx <- tibble::tibble(roi = roi, model = model, term = rownames(s), estimate = s[, "Estimate"],
                       se = s[, "Std. Error"], df = s[, "df"], t = s[, "t value"], p = s[, "Pr(>|t|)"],
                       ci_lo = ci[rownames(s), 1], ci_hi = ci[rownames(s), 2])
  em <- emmeans::emmeans(m, ~ condition)
  pr <- summary(emmeans::contrast(em, list("match - intero" = c(0, -1, 1))), infer = c(TRUE, TRUE))
  ct <- tibble::tibble(roi = roi, model = model, term = paste0("contrast: ", pr$contrast),
                       estimate = pr$estimate, se = pr$SE, df = pr$df, t = pr$t.ratio, p = pr$p.value,
                       ci_lo = pr$lower.CL, ci_hi = pr$upper.CL)
  dplyr::bind_rows(fx, ct) |>
    dplyr::mutate(random_effects = fr$re, n_participants = dplyr::n_distinct(data$subject),
                  n_runs = dplyr::n_distinct(data$run_id), n_blocks = nrow(data))
}

res <- list()
for (roi in ROIS) {
  d <- d0 |> dplyr::mutate(y = .data[[roi]])
  d2 <- d |> dplyr::filter(!is.na(c_petco2))
  res[[length(res) + 1]] <- rows_of(fit_seq("condition", d, NA), roi, "M0", d)
  res[[length(res) + 1]] <- rows_of(fit_seq("condition + c_logdepth + c_lograte", d, "c_logdepth"), roi, "M1", d)
  res[[length(res) + 1]] <- rows_of(fit_seq("condition * c_logdepth + c_lograte", d, "c_logdepth"), roi, "MX", d)
  res[[length(res) + 1]] <- rows_of(fit_seq("condition", d2, NA), roi, "M0 (PetCO2 blocks)", d2)
  res[[length(res) + 1]] <- rows_of(fit_seq("condition + c_logdepth + c_lograte", d2, "c_logdepth"), roi,
                                    "M1 (PetCO2 blocks)", d2)
  res[[length(res) + 1]] <- rows_of(fit_seq("condition + c_logdepth + c_lograte + c_petco2", d2, "c_logdepth"),
                                    roi, "M2", d2)
}
R <- dplyr::bind_rows(res)

# Holm x3 over the CAREN masks: primary (M1 Intero - Extero) and the M1 depth slope, separately
caren <- c("caren_AInsL", "caren_AInsR", "caren_dACC")
R$p_holm3 <- NA_real_
for (tm in c("conditionintero", "c_logdepth")) {
  ix <- which(R$model == "M1" & R$term == tm & R$roi %in% caren)
  R$p_holm3[ix] <- p.adjust(R$p[ix], method = "holm")
}
# share removed: 1 - M1 / M0, Intero - Extero
sh <- R |> dplyr::filter(term == "conditionintero", model %in% c("M0", "M1")) |>
  dplyr::select(roi, model, estimate) |> tidyr::pivot_wider(names_from = model, values_from = estimate) |>
  dplyr::mutate(model = "M1 vs M0", term = "share of Intero - Extero removed (1 - M1/M0)",
                estimate = 1 - M1 / M0) |> dplyr::select(roi, model, term, estimate)
R <- dplyr::bind_rows(R, sh)
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_block_models.csv"))

show <- R |> dplyr::filter(term %in% c("conditionintero", "conditionmatch", "contrast: match - intero",
                                       "c_logdepth", "c_lograte", "c_petco2",
                                       "share of Intero - Extero removed (1 - M1/M0)") |
                             grepl(":", term, fixed = TRUE)) |>
  dplyr::select(roi, model, term, estimate, ci_lo, ci_hi, p, p_holm3, random_effects, n_participants, n_blocks)
print(as.data.frame(show |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
