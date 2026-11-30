# intero2023_loc_farb2023_block_mixed.R -- EXPLORATORY LOC-I (Preregistration/localizer_deviations.md,
# 2026-11-30): LOC-G's within-person block-level breathing models on the Farb et al. (2023) localizer.
#
#   Rscript Scripts/intero2023_loc_farb2023_block_mixed.R
#
# Input : $OUT/farb2023/block/block_model_table.csv (intero2023_loc_farb2023_block.py table)
# Output: Analysis/results/EXPLORATORY_LOC_farb2023_block_models.csv
# Active set (AI = intero, AE = extero, Match; reference extero), as LOC-G:
#   M0: y ~ condition + (1 + condition | subject) + (1 | run)
#   M1: y ~ condition + c_logdepth + c_lograte + (1 + condition + c_logdepth | subject) + (1 | run)   [primary]
#   MX: M1 with condition x c_logdepth
# Passive set (PI = p_intero vs PE = p_extero; secondary): M0, M1.
# LSA variants: "base" (primary; no per-volume respiratory regressors) and "2cov" (2023 freqcov + rvtcov kept).
# Blocks entirely inside the run only (n_vol >= 12). Random-effects fallback as LOC-G.

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest", "emmeans")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}
emm_options(lmer.df = "satterthwaite")

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
rd <- file.path(dirname(here), "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
d0 <- readr::read_csv(file.path(out, "farb2023", "block", "block_model_table.csv")) |>
  dplyr::filter(n_vol >= 12) |>
  dplyr::mutate(subject = factor(subject), run_id = factor(run_id))

ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm", "pub_AEvAI")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

bad_fit <- function(m) {
  msg <- m@optinfo$conv$lme4$messages
  isSingular(m) || (!is.null(msg) && length(msg) > 0)
}
re_terms <- function(slope) {
  c(full   = sprintf("(1 + condition + %s | subject)", slope),
    uncorr = sprintf("(1 + condition + %s || subject)", slope),
    noslope = "(1 + condition | subject)",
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
rows_of <- function(fr, roi, model, data, variant, set) {
  m <- fr$m
  s <- summary(m)$coefficients
  ci <- confint(m, method = "Wald", parm = "beta_")
  R <- tibble::tibble(roi = roi, model = model, term = rownames(s), estimate = s[, "Estimate"],
                      se = s[, "Std. Error"], df = s[, "df"], t = s[, "t value"], p = s[, "Pr(>|t|)"],
                      ci_lo = ci[rownames(s), 1], ci_hi = ci[rownames(s), 2])
  if (set == "active") {
    em <- emmeans::emmeans(m, ~ condition)
    pr <- summary(emmeans::contrast(em, list("match - intero" = c(0, -1, 1))), infer = c(TRUE, TRUE))
    R <- dplyr::bind_rows(R, tibble::tibble(roi = roi, model = model, term = paste0("contrast: ", pr$contrast),
                                            estimate = pr$estimate, se = pr$SE, df = pr$df, t = pr$t.ratio,
                                            p = pr$p.value, ci_lo = pr$lower.CL, ci_hi = pr$upper.CL))
  }
  R |> dplyr::mutate(variant = variant, set = set, random_effects = fr$re,
                     n_participants = dplyr::n_distinct(data$subject),
                     n_runs = dplyr::n_distinct(data$run_id), n_blocks = nrow(data))
}

res <- list()
for (variant in c("base", "2cov")) {
  for (set in c("active", "passive")) {
    lev <- if (set == "active") c("extero", "intero", "match") else c("p_extero", "p_intero")
    dv <- d0 |> dplyr::filter(variant == !!variant, condition %in% lev) |>
      dplyr::mutate(condition = factor(condition, levels = lev))
    for (roi in ROIS) {
      d <- dv |> dplyr::mutate(y = .data[[roi]])
      res[[length(res) + 1]] <- rows_of(fit_seq("condition", d, NA), roi, "M0", d, variant, set)
      res[[length(res) + 1]] <- rows_of(fit_seq("condition + c_logdepth + c_lograte", d, "c_logdepth"),
                                        roi, "M1", d, variant, set)
      if (set == "active" && variant == "base")
        res[[length(res) + 1]] <- rows_of(fit_seq("condition * c_logdepth + c_lograte", d, "c_logdepth"),
                                          roi, "MX", d, variant, set)
    }
  }
}
R <- dplyr::bind_rows(res)

# Holm x3 over the CAREN masks, primary variant and set: M1 Intero - Extero and the M1 depth slope, separately
caren <- c("caren_AInsL", "caren_AInsR", "caren_dACC")
R$p_holm3 <- NA_real_
for (tm in c("conditionintero", "c_logdepth")) {
  ix <- which(R$variant == "base" & R$set == "active" & R$model == "M1" & R$term == tm & R$roi %in% caren)
  R$p_holm3[ix] <- p.adjust(R$p[ix], method = "holm")
}
sh <- R |> dplyr::filter(term %in% c("conditionintero", "conditionp_intero"), model %in% c("M0", "M1")) |>
  dplyr::select(variant, set, roi, model, estimate) |>
  tidyr::pivot_wider(names_from = model, values_from = estimate) |>
  dplyr::mutate(model = "M1 vs M0", term = "share of Intero - Extero removed (1 - M1/M0)",
                estimate = 1 - M1 / M0) |> dplyr::select(variant, set, roi, model, term, estimate)
R <- dplyr::bind_rows(R, sh)
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_farb2023_block_models.csv"))

show <- R |> dplyr::filter(term %in% c("conditionintero", "conditionp_intero", "contrast: match - intero",
                                       "c_logdepth", "c_lograte", "share of Intero - Extero removed (1 - M1/M0)") |
                             grepl(":", term, fixed = TRUE)) |>
  dplyr::select(variant, set, roi, model, term, estimate, ci_lo, ci_hi, p, p_holm3, random_effects, n_blocks)
print(as.data.frame(show |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
