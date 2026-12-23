# intero2023_loc_ai_mixed.R -- EXPLORATORY LOC-AI (Preregistration/localizer_deviations.md, 2026-12-23): LOC-Q's block
# models in our sample alone (primary here) and pooled with 2023 (as LOC-Q), in S0, S1, S2, S2c and two sensitivities.
#
#   Rscript Scripts/intero2023_loc_ai_mixed.R   ->  Analysis/results/EXPLORATORY_LOC_AI_models.csv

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
qd <- file.path(out, "loc_c3", "locq"); ad <- file.path(out, "loc_c3", "locai")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
lev <- c("extero", "intero", "match"); DELTA <- 0.05
IC <- c("caren_PIns", "caren_COper", "caren_SM"); CAREN <- c("caren_AInsL", "caren_AInsR", "caren_dACC")
ROIS <- c(CAREN, IC, "cortex_gm"); key <- c("subject", "run", "block_index")
fitm <- function(f, d) suppressMessages(suppressWarnings(
  lmerTest::lmer(as.formula(paste("y ~", f, "+ (1 | subject) + (1 | run_id)")), data = d, REML = TRUE, control = CTRL)))
cont <- function(m, w) {
  cf <- names(lme4::fixef(m)); L <- setNames(rep(0, length(cf)), cf); L[names(w)] <- w
  ct <- lmerTest::contest1D(m, L, confint = TRUE, level = 0.95); se <- ct$`Std. Error`
  tibble::tibble(estimate = ct$Estimate, se = se, df = ct$df, p = ct$`Pr(>|t|)`, ci_lo = ct$lower, ci_hi = ct$upper,
                 ci90_hi = ct$Estimate + qt(.95, ct$df) * se, p_nonsup = pt((ct$Estimate - DELTA) / se, ct$df),
                 singular = lme4::isSingular(m))
}
CON <- list(`Intero - Extero` = c(conditionintero = 1), `Match - Intero` = c(conditionmatch = 1, conditionintero = -1))

# Data ---------
I <- readr::read_csv(file.path(out, "farb2023", "block", "block_model_table.csv")) |>
  dplyr::filter(variant == "base", condition %in% lev, n_vol >= 12)
b3 <- readr::read_csv(file.path(out, "loc_c3", "locl", "betas_2023.csv")) |> dplyr::rename(subject = pid) |>
  dplyr::select(subject, ses, run, cond2023, rep, dplyr::all_of(IC))
f3 <- I |> dplyr::inner_join(b3, by = c("subject", "ses", "run", "cond2023", "rep")) |>
  dplyr::transmute(dataset = "2023", subject = paste0("f_", subject), run_id = paste0("f_", run_id), condition,
                   c_logdepth, c_lograte, dplyr::across(dplyr::all_of(ROIS)))
bg <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_betas.csv")) |>
  dplyr::select(dplyr::all_of(key), dplyr::all_of(c(CAREN, "cortex_gm"))) |>
  dplyr::inner_join(readr::read_csv(file.path(out, "loc_c3", "locl", "betas_ours.csv")) |>
                      dplyr::select(dplyr::all_of(key), dplyr::all_of(IC)), by = key)
B <- dplyr::bind_rows(bg, readr::read_csv(file.path(qd, "pmu_block_betas.csv")) |> dplyr::select(dplyr::all_of(c(key, ROIS))),
                      readr::read_csv(file.path(ad, "added_block_betas.csv")) |> dplyr::select(dplyr::all_of(c(key, ROIS))))
stopifnot(!anyDuplicated(B[key]))
sel <- c(key, "condition", "c_logdepth", "c_lograte")
G <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv")) |> dplyr::select(dplyr::all_of(sel))
Pq <- readr::read_csv(file.path(qd, "s1_pmu_physio.csv")) |> dplyr::select(dplyr::all_of(sel))
S2 <- readr::read_csv(file.path(qd, "s2_physio.csv")) |> dplyr::filter(is.finite(c_logsd), is.finite(c_logcross)) |>
  dplyr::transmute(subject, run, block_index, condition, c_logdepth = c_logsd, c_lograte = c_logcross)
S2c <- readr::read_csv(file.path(ad, "s2c_physio.csv")) |> dplyr::select(dplyr::all_of(sel))
S2n <- readr::read_csv(file.path(ad, "s2c_nofloor.csv")) |> dplyr::select(dplyr::all_of(sel))
G0 <- G |> dplyr::anti_join(readr::read_csv(file.path(ad, "floor.csv")) |> dplyr::filter(low), by = key) |>
  dplyr::group_by(subject, run) |> dplyr::mutate(c_logdepth = c_logdepth - mean(c_logdepth), c_lograte = c_lograte - mean(c_lograte)) |>
  dplyr::ungroup()
mk <- function(p) {
  o <- p |> dplyr::inner_join(B, by = key); stopifnot(nrow(o) == nrow(p))
  o |> dplyr::transmute(dataset = "ours", subject = paste0("o_", subject), run_id = paste0("o_", subject, "_", run),
                        condition, c_logdepth, c_lograte, dplyr::across(dplyr::all_of(ROIS)))
}
SETS <- list(S0 = G, `S0, signal floor` = G0, S1 = dplyr::bind_rows(G, Pq), S2 = S2, S2c = S2c, `S2c, no signal floor` = S2n)

# Models ---------
res <- list()
for (s in names(SETS)) for (smp in c("ours", "pooled")) {
  d0 <- mk(SETS[[s]]); if (smp == "pooled") d0 <- dplyr::bind_rows(d0, f3)
  d0 <- d0 |> dplyr::mutate(condition = factor(condition, levels = lev), dataset = factor(dataset, levels = c("ours", "2023")))
  f0 <- if (smp == "ours") "condition" else "dataset + condition"
  f1 <- if (smp == "ours") "condition + c_logdepth + c_lograte" else "dataset + condition + dataset:c_logdepth + dataset:c_lograte"
  for (this_roi in ROIS) {
    d <- d0; d$y <- d[[this_roi]]; m0 <- fitm(f0, d); m1 <- fitm(f1, d)
    for (k in names(CON)) res[[length(res) + 1]] <- dplyr::bind_rows(
      cont(m0, CON[[k]]) |> dplyr::mutate(model = "M0"), cont(m1, CON[[k]]) |> dplyr::mutate(model = "M1")) |>
      dplyr::mutate(sample = smp, set = s, roi = this_roi, contrast = k, n_participants = dplyr::n_distinct(d$subject),
                    n_blocks = nrow(d), n_extero = sum(d$condition == "extero"), .before = 1)
  }
}
R <- dplyr::bind_rows(res) |>
  dplyr::mutate(p_nonsup = ifelse(roi %in% IC & contrast == "Intero - Extero" & model == "M1", p_nonsup, NA_real_)) |>
  dplyr::group_by(sample, set) |> dplyr::mutate(p_nonsup_holm3 = p.adjust(p_nonsup, "holm")) |> dplyr::ungroup()
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_AI_models.csv"))
print(as.data.frame(R |> dplyr::filter(sample == "ours") |>
                      dplyr::select(set, contrast, roi, model, estimate, ci_lo, ci_hi, p, ci90_hi, p_nonsup_holm3, n_participants, n_blocks, n_extero) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3))) |> dplyr::arrange(contrast, roi, set)), row.names = FALSE)
q <- readr::read_csv(file.path(rd, "EXPLORATORY_LOC_Q_models.csv")) |> dplyr::mutate(model = sub("P", "M", model))
z <- R |> dplyr::filter(sample == "pooled", contrast == "Intero - Extero") |> dplyr::inner_join(q, by = c("set", "roi", "model"))
cat("LOC-Q rows reproduced:", nrow(z), " max |diff|:", max(abs(z$estimate.x - z$estimate.y)), "\n")
print(as.data.frame(R |> dplyr::filter(sample == "pooled", contrast == "Intero - Extero", model == "M1", set %in% c("S2", "S2c")) |>
                      dplyr::select(set, roi, estimate, ci_lo, ci_hi, p, ci90_hi, p_nonsup_holm3, n_participants) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
