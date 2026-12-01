# intero2023_loc_k_mixed.R -- EXPLORATORY LOC-K (Preregistration/localizer_deviations.md, 2026-12-01):
# (b) lateralisation of the block-level condition effects, both data sets;
# (c) pooled two-data-set bounds on the breathing-adjusted Intero - Extero.
#
#   Rscript Scripts/intero2023_loc_k_mixed.R
#
# Inputs : $OUT/loc_c3/lock/hemis_{ours,2023}.csv (intero2023_loc_k.py hemis); LOC-G, LOC-J and LOC-I block tables.
# Outputs: Analysis/results/EXPLORATORY_LOC_K_{laterality,pooled}.csv
# Random effects fixed at (1 | subject) + (1 | run) (LOC-G / LOC-I / LOC-J fits all ended there). Reference = Extero.
#
# (b) Outcomes per block: RH - LH cortex (primary); AInsR - AInsL (CAREN, secondary).
#     Models: ours M4 (LOC-J blocks), ours M1 (LOC-G blocks), 2023 M1 (LOC-I base, active, n_vol >= 12).
#     Primary: Match - Intero on RH - LH in ours M4 and 2023 M1, Holm x2.
# (c) Pooled LOC-G (ours) + LOC-I (2023 base active, n_vol >= 12) blocks; masks CAREN x3 + cortical GM.
#     P0: y ~ dataset + condition;  P1: + dataset:(c_logdepth + c_lograte)  [dataset-specific slopes, common condition]
#     P1h: P1 + dataset:condition (heterogeneity).  Primary: Intero - Extero in P1, CAREN masks:
#     TOST against +/- 0.5 x |P0 Intero - Extero| (Holm x3), 90% CI, and BF01 (normal approximation;
#     prior N(0, |P0|^2) on the effect; also prior SD 0.5 x |P0|).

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
key <- c("subject", "run", "block_index")
lev <- c("extero", "intero", "match")
fitm <- function(f, d) suppressMessages(suppressWarnings(
  lmerTest::lmer(as.formula(paste("y ~", f, "+ (1 | subject) + (1 | run_id)")), data = d, REML = TRUE, control = CTRL)))
cont <- function(m, v, nm) {
  cf <- names(lme4::fixef(m)); L <- setNames(rep(0, length(cf)), cf); L[names(v)] <- v
  ct <- lmerTest::contest1D(m, L, confint = TRUE, level = 0.95)
  tibble::tibble(contrast = nm, estimate = ct$Estimate, se = ct$`Std. Error`, df = ct$df, t = ct$`t value`,
                 p = ct$`Pr(>|t|)`, ci_lo = ct$lower, ci_hi = ct$upper, singular = lme4::isSingular(m))
}
three <- function(m) dplyr::bind_rows(
  cont(m, c(conditionintero = 1), "intero - extero"),
  cont(m, c(conditionmatch = 1, conditionintero = -1), "match - intero"),
  cont(m, c(conditionmatch = 1), "match - extero"))

# (b) lateralisation ---------
ho <- readr::read_csv(file.path(out, "loc_c3", "lock", "hemis_ours.csv")) |> dplyr::select(dplyr::all_of(key), lat_RHmLH)
h23 <- readr::read_csv(file.path(out, "loc_c3", "lock", "hemis_2023.csv")) |>
  dplyr::select(subject, ses, run, cond2023, rep, lat_RHmLH)
G <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv"))
J <- readr::read_csv(file.path(out, "loc_c3", "matchj", "matchj_block_table.csv"))
I <- readr::read_csv(file.path(out, "farb2023", "block", "block_model_table.csv")) |>
  dplyr::filter(variant == "base", condition %in% lev, n_vol >= 12)
og <- G |> dplyr::inner_join(ho, by = key); oj <- J |> dplyr::inner_join(ho, by = key)
i2 <- I |> dplyr::inner_join(h23, by = c("subject", "ses", "run", "cond2023", "rep"))
stopifnot(nrow(og) == nrow(G), nrow(oj) == nrow(J), nrow(i2) == nrow(I))
prep_o <- function(d) d |> dplyr::mutate(subject = factor(subject), run_id = factor(paste(subject, run)),
                                         condition = factor(condition, levels = lev))
prep_i <- function(d) d |> dplyr::mutate(subject = factor(subject), run_id = factor(run_id),
                                         condition = factor(condition, levels = lev))
sets <- list(
  "ours M4" = list(d = prep_o(oj), f = "condition + c_logdepth + c_lograte + c_loghr + c_logpcv + c_logacv"),
  "ours M1" = list(d = prep_o(og), f = "condition + c_logdepth + c_lograte"),
  "2023 M1" = list(d = prep_i(i2), f = "condition + c_logdepth + c_lograte"),
  "ours M0" = list(d = prep_o(og), f = "condition"),
  "2023 M0" = list(d = prep_i(i2), f = "condition"))
lat <- list()
for (nm in names(sets)) for (outc in c("lat_RHmLH", "AInsR_m_AInsL")) {
  d <- sets[[nm]]$d
  d$y <- if (outc == "lat_RHmLH") d$lat_RHmLH else d$caren_AInsR - d$caren_AInsL
  lat[[length(lat) + 1]] <- three(fitm(sets[[nm]]$f, d)) |>
    dplyr::mutate(model = nm, outcome = outc, n_participants = dplyr::n_distinct(d$subject), n_blocks = nrow(d), .before = 1)
}
LT <- dplyr::bind_rows(lat)
LT$p_holm2 <- NA_real_
ix <- which(LT$outcome == "lat_RHmLH" & LT$contrast == "match - intero" & LT$model %in% c("ours M4", "2023 M1"))
LT$p_holm2[ix] <- p.adjust(LT$p[ix], method = "holm")
readr::write_csv(LT, file.path(rd, "EXPLORATORY_LOC_K_laterality.csv"))
print(as.data.frame(LT |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)

# (c) pooled bounds ---------
ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm")
po <- G |> dplyr::transmute(dataset = "ours", subject = paste0("o_", subject), run_id = paste0("o_", subject, "_", run),
                            condition, c_logdepth, c_lograte, dplyr::across(dplyr::all_of(ROIS)))
p3 <- I |> dplyr::transmute(dataset = "2023", subject = paste0("f_", subject), run_id = paste0("f_", run_id),
                            condition, c_logdepth, c_lograte, dplyr::across(dplyr::all_of(ROIS)))
P <- dplyr::bind_rows(po, p3) |> dplyr::mutate(dataset = factor(dataset, levels = c("ours", "2023")),
                                               subject = factor(subject), run_id = factor(run_id),
                                               condition = factor(condition, levels = lev))
pool <- list()
for (roi in ROIS) {
  d <- P |> dplyr::mutate(y = .data[[roi]])
  m0 <- fitm("dataset + condition", d)
  m1 <- fitm("dataset + condition + dataset:c_logdepth + dataset:c_lograte", d)
  mh <- fitm("dataset * condition + dataset:c_logdepth + dataset:c_lograte", d)
  e0 <- cont(m0, c(conditionintero = 1), "intero - extero")
  e1 <- cont(m1, c(conditionintero = 1), "intero - extero")
  bound <- 0.5 * abs(e0$estimate)
  t_lo <- (e1$estimate + bound) / e1$se; t_hi <- (e1$estimate - bound) / e1$se
  p_tost <- max(pt(t_lo, e1$df, lower.tail = FALSE), pt(t_hi, e1$df))
  bf01 <- function(tau) dnorm(e1$estimate, 0, e1$se) / dnorm(e1$estimate, 0, sqrt(e1$se^2 + tau^2))
  het <- cont(mh, c(`dataset2023:conditionintero` = 1), "heterogeneity: (2023 - ours) x (intero - extero)")
  s1 <- summary(m1)$coefficients
  pool[[length(pool) + 1]] <- dplyr::bind_rows(
    e0 |> dplyr::mutate(model = "P0"),
    e1 |> dplyr::mutate(model = "P1", ci90_lo = e1$estimate - qt(.95, e1$df) * e1$se,
                        ci90_hi = e1$estimate + qt(.95, e1$df) * e1$se, tost_bound = bound, p_tost = p_tost,
                        bf01_priorP0 = bf01(abs(e0$estimate)), bf01_priorHalfP0 = bf01(0.5 * abs(e0$estimate)),
                        share_removed = 1 - e1$estimate / e0$estimate),
    cont(m1, c(conditionmatch = 1, conditionintero = -1), "match - intero") |> dplyr::mutate(model = "P1"),
    cont(m1, c(conditionmatch = 1), "match - extero") |> dplyr::mutate(model = "P1"),
    het |> dplyr::mutate(model = "P1h"),
    tibble::tibble(contrast = rownames(s1)[grepl("c_log", rownames(s1))], estimate = s1[grepl("c_log", rownames(s1)), "Estimate"],
                   se = s1[grepl("c_log", rownames(s1)), "Std. Error"], p = s1[grepl("c_log", rownames(s1)), "Pr(>|t|)"],
                   model = "P1")) |>
    dplyr::mutate(roi = roi, n_participants = dplyr::n_distinct(d$subject), n_blocks = nrow(d), .before = 1)
}
PL <- dplyr::bind_rows(pool)
PL$p_tost_holm3 <- NA_real_
ix <- which(!is.na(PL$p_tost) & PL$roi %in% c("caren_AInsL", "caren_AInsR", "caren_dACC"))
PL$p_tost_holm3[ix] <- p.adjust(PL$p_tost[ix], method = "holm")
readr::write_csv(PL, file.path(rd, "EXPLORATORY_LOC_K_pooled.csv"))
print(as.data.frame(PL |> dplyr::select(roi, model, contrast, estimate, ci_lo, ci_hi, p, ci90_lo, ci90_hi, tost_bound,
                                        p_tost, p_tost_holm3, bf01_priorP0, bf01_priorHalfP0, share_removed, singular) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
