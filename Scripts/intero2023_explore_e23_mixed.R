# intero2023_explore_e23_mixed.R -- EXPLORATORY E23 (Preregistration/deviations.md, 2026-12-01):
# does MAIA x paced - free (H6) survive epoch-level breathing depth and rate?
#
#   Rscript Scripts/intero2023_explore_e23_mixed.R
#
# Inputs : $OUT/e23/epoch_model_table.csv (intero2023_explore_e23.py betas); Data/maia_scores.csv (gitignored).
# Output : Analysis/results/EXPLORATORY_E23_{physio,models}.csv (group level only).
# Models (reference = free; covariates centred within run; MAIA IEAT total centred over participants):
#   M0 : type * maia_c ; M1 : type * maia_c + c_logdepth + c_lograte (primary) ; M1x : M1 + maia_c:c_logdepth
# Random effects: E21's fallback (random depth slope first), (1 | run) throughout. lme4 REML, Satterthwaite df.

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
repo <- dirname(here); rd <- file.path(repo, "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
maia <- readr::read_csv(file.path(repo, "Data", "maia_scores.csv")) |> dplyr::select(subject, maia_ieat_total)
d0 <- readr::read_csv(file.path(out, "e23", "epoch_model_table.csv")) |>
  dplyr::inner_join(maia, by = "subject") |>
  dplyr::mutate(subject = factor(subject), run_id = factor(paste(subject, bids_entity)),
                type = factor(type, levels = c("free", "paced")))
mc <- d0 |> dplyr::distinct(subject, maia_ieat_total)
d0$maia_c <- d0$maia_ieat_total - mean(mc$maia_ieat_total)
stopifnot(dplyr::n_distinct(d0$subject) == 27)

# (a) physiology ---------
set.seed(20261201)
pp <- d0 |> dplyr::group_by(subject, type) |>
  dplyr::summarise(depth = mean(c_logdepth), rate = mean(c_lograte), maia = dplyr::first(maia_ieat_total), .groups = "drop") |>
  tidyr::pivot_wider(names_from = type, values_from = c(depth, rate)) |>
  dplyr::mutate(d_depth = depth_paced - depth_free, d_rate = rate_paced - rate_free)
phys <- list()
for (v in c("d_depth", "d_rate")) {
  rho <- cor(pp$maia, pp[[v]], method = "spearman")
  null <- replicate(10000, cor(sample(pp$maia), pp[[v]], method = "spearman"))
  bs <- replicate(10000, { i <- sample(nrow(pp), replace = TRUE); cor(pp$maia[i], pp[[v]][i], method = "spearman") })
  phys[[v]] <- tibble::tibble(measure = paste("paced - free", sub("d_", "", v)), n = nrow(pp), rho = rho,
                              ci_lo = quantile(bs, .025, na.rm = TRUE), ci_hi = quantile(bs, .975, na.rm = TRUE),
                              p_perm = mean(abs(null) >= abs(rho)), mean_diff = mean(pp[[v]]), sd_diff = sd(pp[[v]]))
}
PH <- dplyr::bind_rows(phys)
readr::write_csv(PH, file.path(rd, "EXPLORATORY_E23_physio.csv"))
print(as.data.frame(PH), digits = 3)

# (b) brain ---------
ROIS <- c("ieat_ACCsphere", "caren_dACC", "caren_AInsL", "caren_AInsR", "caren_PIns", "caren_COper", "caren_SM", "cortex_gm")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
bad_fit <- function(m) { msg <- m@optinfo$conv$lme4$messages; isSingular(m) || (!is.null(msg) && length(msg) > 0) }
re_terms <- function(slope) c(full = sprintf("(1 + type + %s | subject)", slope),
                              uncorr = sprintf("(1 + type + %s || subject)", slope),
                              noslope = "(1 + type | subject)", nocond = "(1 | subject)")
fit_seq <- function(fixed, data, slope) {
  res <- NULL
  for (nm in names(re_terms(slope))) {
    if (is.na(slope) && nm %in% c("full", "uncorr")) next
    f <- as.formula(paste("y ~", fixed, "+", re_terms(slope)[[nm]], "+ (1 | run_id)"))
    m <- suppressMessages(suppressWarnings(lmerTest::lmer(f, data = data, REML = TRUE, control = CTRL)))
    res <- list(m = m, re = nm)
    if (!bad_fit(m)) return(res)
  }
  res$re <- paste0(res$re, " (still singular)"); res
}
rows_of <- function(fr, roi, model) {
  s <- summary(fr$m)$coefficients; ci <- confint(fr$m, method = "Wald", parm = "beta_")
  k <- rownames(s) %in% c("typepaced", "maia_c", "typepaced:maia_c", "c_logdepth", "c_lograte", "maia_c:c_logdepth")
  tibble::tibble(roi = roi, model = model, term = rownames(s)[k], estimate = s[k, "Estimate"], se = s[k, "Std. Error"],
                 df = s[k, "df"], t = s[k, "t value"], p = s[k, "Pr(>|t|)"], ci_lo = ci[rownames(s)[k], 1],
                 ci_hi = ci[rownames(s)[k], 2], random_effects = fr$re, n_participants = dplyr::n_distinct(d0$subject),
                 n_epochs = nrow(d0))
}
res <- list()
for (roi in ROIS) {
  d <- d0 |> dplyr::mutate(y = .data[[roi]])
  res[[length(res) + 1]] <- rows_of(fit_seq("type * maia_c", d, NA), roi, "M0")
  res[[length(res) + 1]] <- rows_of(fit_seq("type * maia_c + c_logdepth + c_lograte", d, "c_logdepth"), roi, "M1")
  res[[length(res) + 1]] <- rows_of(fit_seq("type * maia_c + c_logdepth + c_lograte + maia_c:c_logdepth", d, "c_logdepth"), roi, "M1x")
}
R <- dplyr::bind_rows(res)
R$p_fdr7 <- NA_real_
ix <- which(R$model == "M1" & R$term == "typepaced:maia_c" & R$roi != "ieat_ACCsphere")
R$p_fdr7[ix] <- p.adjust(R$p[ix], "BH")
sh <- R |> dplyr::filter(term == "typepaced:maia_c", model %in% c("M0", "M1")) |>
  dplyr::select(roi, model, estimate) |> tidyr::pivot_wider(names_from = model, values_from = estimate) |>
  dplyr::transmute(roi, model = "M1 vs M0", term = "share removed (1 - M1/M0), typepaced:maia_c", estimate = 1 - M1 / M0)
R <- dplyr::bind_rows(R, sh)
readr::write_csv(R, file.path(rd, "EXPLORATORY_E23_models.csv"))
print(as.data.frame(R |> dplyr::filter(grepl("maia", term)) |>
                      dplyr::select(roi, model, term, estimate, ci_lo, ci_hi, p, p_fdr7, random_effects) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
