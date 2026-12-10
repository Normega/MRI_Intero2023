# intero2023_loc_t_boot.R -- EXPLORATORY LOC-T (c) and E24 (share removed), logged 2026-12-10 (df0c185) before
# any value was computed. Share of a contrast removed by depth + rate (1 - M1/M0) and the amount removed
# (M0 - M1), with participant-cluster bootstrap CIs.
#
#   Rscript Scripts/intero2023_loc_t_boot.R
#
# Input : $OUT/loc_c3/loct/input_{ours,2023,e21}.csv (intero2023_loc_t.py tables)
# Output: Analysis/results/EXPLORATORY_LOC_T_share_removed.csv, EXPLORATORY_E24_share_removed.csv
# M0: y ~ condition + (1 | subject) + (1 | run);  M1: M0 + c_logdepth + c_lograte (random effects fixed at
# LOC-G's fallback end point in the estimate and in every draw). Contrasts: localizer Intero - Extero,
# Match - Extero, Match - Intero; breathing runs paced - free. 2,000 draws, seed 20261210, percentile 95% CI.
# The share is flagged "not interpretable" when the M0 bootstrap CI includes 0.

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "parallel")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 200)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
rd <- file.path(dirname(here), "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
NB <- as.integer(Sys.getenv("LOCT_NB", "2000"))
NCORE <- as.integer(Sys.getenv("LOCT_NCORE", "20"))
CTRL <- lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)

LOC_ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm", "caren_PIns", "caren_COper", "caren_SM")
E21_ROIS <- c("caren_PIns", "caren_COper", "caren_SM", "cortex_gm", "caren_AInsL", "caren_AInsR", "caren_dACC",
              "ieat_ACCsphere")

contrasts_of <- function(b, ds) {
  if (ds == "e21") return(c("paced - free" = unname(b["conditionpaced"])))
  c("intero - extero" = unname(b["conditionintero"]), "match - extero" = unname(b["conditionmatch"]),
    "match - intero" = unname(b["conditionmatch"] - b["conditionintero"]))
}

fit_all <- function(d, ds, rois) {
  res <- list()
  for (roi in rois) {
    d$y <- d[[roi]]
    m0 <- suppressMessages(suppressWarnings(lme4::lmer(y ~ condition + (1 | pid) + (1 | run_id), data = d, control = CTRL)))
    m1 <- suppressMessages(suppressWarnings(lme4::lmer(y ~ condition + c_logdepth + c_lograte + (1 | pid) + (1 | run_id),
                                                       data = d, control = CTRL)))
    c0 <- contrasts_of(lme4::fixef(m0), ds); c1 <- contrasts_of(lme4::fixef(m1), ds)
    res[[roi]] <- tibble::tibble(roi = roi, contrast = names(c0), m0 = c0, m1 = c1)
  }
  dplyr::bind_rows(res)
}

run_ds <- function(ds) {
  rois <- if (ds == "e21") E21_ROIS else LOC_ROIS
  lev <- if (ds == "e21") c("free", "paced") else c("extero", "intero", "match")
  d <- readr::read_csv(file.path(out, "loc_c3", "loct", sprintf("input_%s.csv", ds))) |>
    dplyr::mutate(condition = factor(condition, levels = lev))
  est <- fit_all(d, ds, rois)
  ids <- unique(d$pid)
  by_pid <- split(d, d$pid)
  set.seed(20261210)
  draws <- lapply(seq_len(NB), function(k) sample(ids, length(ids), replace = TRUE))
  boot <- parallel::mclapply(seq_len(NB), function(k) {
    db <- dplyr::bind_rows(lapply(seq_along(draws[[k]]), function(i) {
      x <- by_pid[[draws[[k]][i]]]
      x$pid <- paste0(x$pid, "#", i); x$run_id <- paste0(x$run_id, "#", i); x }))
    fit_all(db, ds, rois) |> dplyr::mutate(draw = k)
  }, mc.cores = NCORE, mc.set.seed = FALSE)
  B <- dplyr::bind_rows(boot) |> dplyr::mutate(amount = m0 - m1, share = 1 - m1 / m0)
  summ <- B |> dplyr::group_by(roi, contrast) |>
    dplyr::summarise(m0_lo = quantile(m0, .025), m0_hi = quantile(m0, .975),
                     m1_lo = quantile(m1, .025), m1_hi = quantile(m1, .975),
                     amount_lo = quantile(amount, .025), amount_hi = quantile(amount, .975),
                     share_lo = quantile(share, .025), share_hi = quantile(share, .975),
                     share_median = median(share), n_draws = dplyr::n(), .groups = "drop")
  est |> dplyr::mutate(amount = m0 - m1, share = 1 - m1 / m0) |>
    dplyr::left_join(summ, by = c("roi", "contrast")) |>
    dplyr::mutate(share_interpretable = !(m0_lo < 0 & m0_hi > 0),
                  dataset = c(ours = "ours (LOC-G)", "2023" = "2023 (LOC-I)", e21 = "breathing runs (E21)")[[ds]],
                  n_participants = length(ids), n_blocks = nrow(d),
                  random_effects = "(1 | subject) + (1 | run), fixed") |>
    dplyr::relocate(dataset)
}

L <- dplyr::bind_rows(run_ds("ours"), run_ds("2023"))
readr::write_csv(L, file.path(rd, "EXPLORATORY_LOC_T_share_removed.csv"))
E <- run_ds("e21")
readr::write_csv(E, file.path(rd, "EXPLORATORY_E24_share_removed.csv"))
show <- dplyr::bind_rows(L, E) |>
  dplyr::select(dataset, roi, contrast, m0, m0_lo, m0_hi, m1, amount, amount_lo, amount_hi, share, share_lo, share_hi,
                share_interpretable)
print(as.data.frame(show |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
