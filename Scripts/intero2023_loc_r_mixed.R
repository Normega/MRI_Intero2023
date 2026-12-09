# intero2023_loc_r_mixed.R -- EXPLORATORY LOC-R Part 2 (Preregistration/localizer_deviations.md, 2026-12-09):
# block-level replication of hierarchy steps (c) breath (Intero, Match) - Extero and (d) Intero - Match,
# in ours (LOC-G blocks), 2023 (LOC-I base, active, n_vol >= 12) and pooled (LOC-K P0 / P1 structure).
#
#   Rscript Scripts/intero2023_loc_r_mixed.R  ->  Analysis/results/EXPLORATORY_LOC_R_blocks.csv
#
# Models: y ~ condition [+ c_logdepth + c_lograte] + (1 | subject) + (1 | run_id); reference Extero.
# Pooled: y ~ dataset + condition [+ dataset:(c_logdepth + c_lograte)], as LOC-K.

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
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
lev <- c("extero", "intero", "match")
ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm")
fitm <- function(f, d) suppressMessages(suppressWarnings(
  lmerTest::lmer(as.formula(paste("y ~", f, "+ (1 | subject) + (1 | run_id)")), data = d, REML = TRUE, control = CTRL)))
cont <- function(m, v, nm) {
  cf <- names(lme4::fixef(m)); L <- setNames(rep(0, length(cf)), cf); L[names(v)] <- v
  ct <- lmerTest::contest1D(m, L, confint = TRUE, level = 0.95)
  tibble::tibble(step = nm, estimate = ct$Estimate, se = ct$`Std. Error`, df = ct$df, t = ct$`t value`,
                 p = ct$`Pr(>|t|)`, ci_lo = ct$lower, ci_hi = ct$upper, singular = lme4::isSingular(m))
}
steps <- function(m) dplyr::bind_rows(
  cont(m, c(conditionintero = 0.5, conditionmatch = 0.5), "c: breath (intero, match) - extero"),
  cont(m, c(conditionintero = 1, conditionmatch = -1), "d: intero - match"))

G <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv"))
I <- readr::read_csv(file.path(out, "farb2023", "block", "block_model_table.csv")) |>
  dplyr::filter(variant == "base", condition %in% lev, n_vol >= 12)
po <- G |> dplyr::transmute(dataset = "ours", subject = paste0("o_", subject), run_id = paste0("o_", subject, "_", run),
                            condition, c_logdepth, c_lograte, dplyr::across(dplyr::all_of(ROIS)))
p3 <- I |> dplyr::transmute(dataset = "2023", subject = paste0("f_", subject), run_id = paste0("f_", run_id),
                            condition, c_logdepth, c_lograte, dplyr::across(dplyr::all_of(ROIS)))
P <- dplyr::bind_rows(po, p3) |> dplyr::mutate(dataset = factor(dataset, levels = c("ours", "2023")),
                                               subject = factor(subject), run_id = factor(run_id),
                                               condition = factor(condition, levels = lev))
res <- list()
for (roi in ROIS) {
  d <- P |> dplyr::mutate(y = .data[[roi]])
  for (ds in c("ours", "2023")) {
    dd <- d |> dplyr::filter(dataset == ds) |> droplevels()
    for (mm in list(c("M0", "condition"), c("M1", "condition + c_logdepth + c_lograte"))) {
      res[[length(res) + 1]] <- steps(fitm(mm[2], dd)) |>
        dplyr::mutate(dataset = ds, model = mm[1], roi = roi, n_participants = dplyr::n_distinct(dd$subject),
                      n_blocks = nrow(dd), .before = 1)
    }
  }
  for (mm in list(c("P0", "dataset + condition"), c("P1", "dataset + condition + dataset:c_logdepth + dataset:c_lograte"))) {
    res[[length(res) + 1]] <- steps(fitm(mm[2], d)) |>
      dplyr::mutate(dataset = "pooled", model = mm[1], roi = roi, n_participants = dplyr::n_distinct(d$subject),
                    n_blocks = nrow(d), .before = 1)
  }
}
R <- dplyr::bind_rows(res)
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_R_blocks.csv"))
print(as.data.frame(R |> dplyr::select(dataset, model, roi, step, estimate, ci_lo, ci_hi, p, singular) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
