# intero2023_loc_pq_mixed.R -- EXPLORATORY LOC-Q (Preregistration/localizer_deviations.md, 2026-12-01):
# pooled block breathing models (LOC-K / LOC-L framework, unchanged) in the reference set S0, the PMU-extended set S1
# and the breath-detection-free set S2 (all compliant blocks).
#
#   Rscript Scripts/intero2023_loc_pq_mixed.R   ->  Analysis/results/EXPLORATORY_LOC_Q_models.csv
# Random effects (1 | subject) + (1 | run); reference Extero; P1 = dataset + condition + dataset-specific depth / rate.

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
qd <- file.path(out, "loc_c3", "locq")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
lev <- c("extero", "intero", "match"); DELTA <- 0.05
IC <- c("caren_PIns", "caren_COper", "caren_SM"); CAREN <- c("caren_AInsL", "caren_AInsR", "caren_dACC")
ROIS <- c(CAREN, IC, "cortex_gm")
key <- c("subject", "run", "block_index")
fitm <- function(f, d) suppressMessages(suppressWarnings(
  lmerTest::lmer(as.formula(paste("y ~", f, "+ (1 | subject) + (1 | run_id)")), data = d, REML = TRUE, control = CTRL)))
cont <- function(m) {
  cf <- names(lme4::fixef(m)); L <- setNames(rep(0, length(cf)), cf); L["conditionintero"] <- 1
  ct <- lmerTest::contest1D(m, L, confint = TRUE, level = 0.95)
  tibble::tibble(estimate = ct$Estimate, se = ct$`Std. Error`, df = ct$df, p = ct$`Pr(>|t|)`, ci_lo = ct$lower,
                 ci_hi = ct$upper, ci90_hi = ct$Estimate + qt(.95, ct$df) * ct$`Std. Error`, singular = lme4::isSingular(m))
}

# 2023 (unchanged across sets)
I <- readr::read_csv(file.path(out, "farb2023", "block", "block_model_table.csv")) |>
  dplyr::filter(variant == "base", condition %in% lev, n_vol >= 12)
b3 <- readr::read_csv(file.path(out, "loc_c3", "locl", "betas_2023.csv")) |> dplyr::rename(subject = pid) |>
  dplyr::select(subject, ses, run, cond2023, rep, dplyr::all_of(IC))
f3 <- I |> dplyr::inner_join(b3, by = c("subject", "ses", "run", "cond2023", "rep")) |>
  dplyr::transmute(dataset = "2023", subject = paste0("f_", subject), run_id = paste0("f_", run_id), condition,
                   c_logdepth, c_lograte, dplyr::across(dplyr::all_of(ROIS)))
stopifnot(nrow(f3) == nrow(I))
# ours: betas for every compliant block of LOC-G runs (CAREN + GM from LOC-G, PIns/COper/SM from LOC-L) and PMU runs
bg <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_betas.csv")) |>
  dplyr::select(dplyr::all_of(key), condition, dplyr::all_of(c(CAREN, "cortex_gm")))
bl <- readr::read_csv(file.path(out, "loc_c3", "locl", "betas_ours.csv")) |> dplyr::select(dplyr::all_of(key), dplyr::all_of(IC))
bel <- bg |> dplyr::inner_join(bl, by = key)
bp <- readr::read_csv(file.path(qd, "pmu_block_betas.csv")) |> dplyr::select(dplyr::all_of(key), condition, dplyr::all_of(ROIS))
betas_o <- dplyr::bind_rows(bel, bp)
G <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv")) |>
  dplyr::select(dplyr::all_of(key), condition, c_logdepth, c_lograte)
P1q <- readr::read_csv(file.path(qd, "s1_pmu_physio.csv")) |> dplyr::select(dplyr::all_of(key), condition, c_logdepth, c_lograte)
S2q <- readr::read_csv(file.path(qd, "s2_physio.csv")) |> dplyr::filter(is.finite(c_logsd), is.finite(c_logcross)) |>
  dplyr::transmute(subject, run, block_index, condition, c_logdepth = c_logsd, c_lograte = c_logcross)
mk <- function(phys) {
  o <- phys |> dplyr::inner_join(betas_o |> dplyr::select(-condition), by = key)
  stopifnot(nrow(o) == nrow(phys))
  o <- o |> dplyr::transmute(dataset = "ours", subject = paste0("o_", subject), run_id = paste0("o_", subject, "_", run),
                             condition, c_logdepth, c_lograte, dplyr::across(dplyr::all_of(ROIS)))
  dplyr::bind_rows(o, f3) |> dplyr::mutate(dataset = factor(dataset, levels = c("ours", "2023")), subject = factor(subject),
                                           run_id = factor(run_id), condition = factor(condition, levels = lev))
}
SETS <- list(S0 = mk(G), S1 = mk(dplyr::bind_rows(G, P1q)), S2 = mk(S2q))
res <- list()
for (nm in names(SETS)) for (this_roi in ROIS) {
  roi <- this_roi; is_ic <- this_roi %in% IC
  d <- SETS[[nm]] |> dplyr::mutate(y = .data[[roi]])
  e0 <- cont(fitm("dataset + condition", d)); e1 <- cont(fitm("dataset + condition + dataset:c_logdepth + dataset:c_lograte", d))
  no <- d |> dplyr::filter(dataset == "ours")
  res[[length(res) + 1]] <- dplyr::bind_rows(e0 |> dplyr::mutate(model = "P0"), e1 |> dplyr::mutate(model = "P1")) |>
    dplyr::mutate(set = nm, roi = this_roi, share_removed = c(NA, 1 - e1$estimate / e0$estimate),
                  nonsup_holds = if (is_ic) c(NA, e1$ci90_hi < DELTA) else NA,
                  n_participants = dplyr::n_distinct(d$subject), n_participants_ours = dplyr::n_distinct(no$subject),
                  n_blocks_ours = nrow(no), n_extero_ours = sum(no$condition == "extero"), .before = 1)
}
R <- dplyr::bind_rows(res)
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_Q_models.csv"))
print(as.data.frame(R |> dplyr::select(set, roi, model, estimate, ci_lo, ci_hi, p, ci90_hi, share_removed, nonsup_holds,
                                       n_participants_ours, n_blocks_ours, n_extero_ours, singular) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
