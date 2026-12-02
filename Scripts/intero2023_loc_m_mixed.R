# intero2023_loc_m_mixed.R -- EXPLORATORY LOC-M (Preregistration/localizer_deviations.md, 2026-12-01):
# (a) block-level dynamics (variability, LZ complexity, eigenspectrum entropy, state change) by condition, ours and 2023;
# (b) block-level breath-tracking PLV against within-person deactivation, coupling and dynamics (ours, Intero blocks).
#
#   Rscript Scripts/intero2023_loc_m_mixed.R
#
# Inputs : $OUT/loc_c3/locm/{dyn_ours,dyn_2023,tracking_blocks}.csv; $OUT/loc_c3/locl/{betas_ours,fc_ours}.csv;
#          LOC-G and LOC-I block tables.
# Outputs: Analysis/results/EXPLORATORY_LOC_M_{dynamics,tracking}.csv
# Random effects fixed at (1 | subject) + (1 | run). Reference = Extero. lme4 REML, Satterthwaite df.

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
md <- file.path(out, "loc_c3", "locm"); ld <- file.path(out, "loc_c3", "locl")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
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

G <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv"))
I <- readr::read_csv(file.path(out, "farb2023", "block", "block_model_table.csv")) |>
  dplyr::filter(variant == "base", condition %in% lev, n_vol >= 12) |>
  dplyr::select(subject, ses, run, run_id, cond2023, rep, condition, c_logdepth, c_lograte)

# (a) dynamics ---------
PRIMARY <- c("mean_logsd", "lzc", "eig_entropy", "state_change")
fo <- readr::read_csv(file.path(md, "dyn_ours.csv")); f3 <- readr::read_csv(file.path(md, "dyn_2023.csv"))
MEAS <- c(PRIMARY, "participation_ratio", grep("^n12_", names(fo), value = TRUE))
D <- list(
  ours = G |> dplyr::select(subject, run, block_index, condition, c_logdepth, c_lograte) |>
    dplyr::inner_join(fo, by = c("subject", "run", "block_index")) |> dplyr::mutate(run_id = paste(subject, run)),
  `2023` = I |> dplyr::inner_join(f3, by = c("subject", "ses", "run", "cond2023", "rep")))
res <- list(); nb <- list()
for (ds in names(D)) for (an in c("background", "total")) {
  d0 <- D[[ds]] |> dplyr::filter(analysis == an) |>
    dplyr::mutate(subject = factor(subject), run_id = factor(run_id), condition = factor(condition, levels = lev)) |>
    dplyr::group_by(run_id) |> dplyr::mutate(c_fd = fd_mean - mean(fd_mean)) |> dplyr::ungroup()
  nb[[length(nb) + 1]] <- d0 |> dplyr::count(condition) |>
    dplyr::mutate(dataset = ds, analysis = an, n_participants = dplyr::n_distinct(d0$subject))
  for (ms in MEAS) {
    d <- d0 |> dplyr::mutate(y = .data[[ms]]) |> dplyr::filter(!is.na(y))
    res[[length(res) + 1]] <- dplyr::bind_rows(
      three(fitm("condition", d)) |> dplyr::mutate(model = "M0"),
      three(fitm("condition + c_logdepth + c_lograte", d)) |> dplyr::mutate(model = "M1"),
      three(fitm("condition + c_logdepth + c_lograte + c_fd", d)) |> dplyr::mutate(model = "M2")) |>
      dplyr::mutate(dataset = ds, analysis = an, measure = ms, n_participants = dplyr::n_distinct(d$subject),
                    n_blocks = nrow(d), sd_y = sd(d$y), .before = 1)
  }
}
RA <- dplyr::bind_rows(res) |> dplyr::mutate(primary = analysis == "background" & model == "M1" &
                                               contrast == "intero - extero" & measure %in% PRIMARY)
RA$p_holm4 <- NA_real_
for (ds in names(D)) { ix <- which(RA$primary & RA$dataset == ds); RA$p_holm4[ix] <- p.adjust(RA$p[ix], "holm") }
readr::write_csv(RA, file.path(rd, "EXPLORATORY_LOC_M_dynamics.csv"))
print(as.data.frame(dplyr::bind_rows(nb)), row.names = FALSE)
print(as.data.frame(RA |> dplyr::filter(analysis == "background", measure %in% c(PRIMARY, "participation_ratio")) |>
                      dplyr::select(dataset, measure, model, contrast, estimate, ci_lo, ci_hi, p, p_holm4, sd_y) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)

# (b) tracking ---------
TK <- readr::read_csv(file.path(md, "tracking_blocks.csv"))
bl <- readr::read_csv(file.path(ld, "betas_ours.csv")) |> dplyr::select(subject, run, block_index, caren_PIns, caren_COper, caren_SM)
fc <- readr::read_csv(file.path(ld, "fc_ours.csv")) |> dplyr::filter(analysis == "background") |>
  dplyr::select(subject, run, block_index, sal_dmn_z = `z_SAL-DMN`)
dy <- fo |> dplyr::filter(analysis == "background") |> dplyr::select(subject, run, block_index, dplyr::all_of(PRIMARY))
TB <- TK |> dplyr::inner_join(G |> dplyr::filter(condition == "intero"), by = c("subject", "run", "block_index")) |>
  dplyr::left_join(bl, by = c("subject", "run", "block_index")) |>
  dplyr::left_join(fc, by = c("subject", "run", "block_index")) |>
  dplyr::left_join(dy, by = c("subject", "run", "block_index")) |>
  dplyr::mutate(run_id = factor(paste(subject, run)), subject = factor(subject),
                plv_corr = press_plv - press_plv_chance)
stopifnot(nrow(TB) == nrow(TK))
PRED <- c(cortex_gm = "P1", sal_dmn_z = "P2", caren_PIns = "S", caren_COper = "S", caren_SM = "S", caren_AInsL = "S",
          caren_AInsR = "S", caren_dACC = "S", mean_logsd = "S", lzc = "S", eig_entropy = "S", state_change = "S")
rt <- list()
for (oc in c("press_plv", "plv_corr")) for (pr in names(PRED)) {
  d <- TB |> dplyr::filter(!is.na(.data[[pr]])) |> dplyr::mutate(y = .data[[oc]]) |>
    dplyr::group_by(subject) |> dplyr::mutate(x_w = .data[[pr]] - mean(.data[[pr]])) |> dplyr::ungroup()
  sdx <- sd(d$x_w); d$x_wz <- d$x_w / sdx
  m <- fitm("x_wz + c_logdepth + c_lograte", d)
  s <- summary(m)$coefficients; ci <- confint(m, method = "Wald", parm = "x_wz")
  rt[[length(rt) + 1]] <- tibble::tibble(outcome = oc, predictor = pr, role = PRED[[pr]],
                                         slope_per_sd_within = s["x_wz", "Estimate"], se = s["x_wz", "Std. Error"],
                                         df = s["x_wz", "df"], p = s["x_wz", "Pr(>|t|)"], ci_lo = ci[1, 1], ci_hi = ci[1, 2],
                                         sd_within_predictor = sdx, sd_outcome = sd(d$y), singular = lme4::isSingular(m),
                                         n_participants = dplyr::n_distinct(d$subject), n_blocks = nrow(d))
}
RT <- dplyr::bind_rows(rt) |> dplyr::group_by(outcome) |>
  dplyr::mutate(p_holm2 = { q <- rep(NA_real_, dplyr::n()); k <- role != "S"; q[k] <- p.adjust(p[k], "holm"); q },
                p_fdr_secondary = { q <- rep(NA_real_, dplyr::n()); k <- role == "S"; q[k] <- p.adjust(p[k], "BH"); q }) |>
  dplyr::ungroup()
readr::write_csv(RT, file.path(rd, "EXPLORATORY_LOC_M_tracking.csv"))
print(as.data.frame(RT |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
