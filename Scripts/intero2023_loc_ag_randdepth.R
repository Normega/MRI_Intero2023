# intero2023_loc_ag_randdepth.R -- EXPLORATORY LOC-AG (Preregistration/localizer_deviations.md, 2026-12-21),
# logged and committed (08b2108) before any value was computed.
# Condition contrasts with a participant-varying depth slope, ours and 2023 localizer (regions and LOC-L coupling).
#
#   Rscript Scripts/intero2023_loc_ag_randdepth.R
#
# Input : as intero2023_loc_ae_twostage.R (same block sets and coupling join)
# Output: Analysis/results/EXPLORATORY_LOC_AG_randdepth.csv (group-level rows only)
# M0: y ~ condition + (1 | pid) + (1 | run_id)
# MI: y ~ condition + c_logdepth + c_lograte + (1 | pid) + (1 | run_id)
# MS: MI with (1 + c_logdepth | pid); fallback (1 + c_logdepth || pid); else flagged not estimable
# LRT: ML, MS(||) vs MI, chi2(1), p halved (boundary).

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 220)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
rd <- file.path(dirname(here), "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
DELTA <- 0.05; TAU <- 0.10
IC <- c("caren_PIns", "caren_COper", "caren_SM")
LOC_ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm", IC)
E21_ROIS <- c(LOC_ROIS, "ieat_ACCsphere")
LEV <- list(ours = c("extero", "intero", "match"), "2023" = c("extero", "intero", "match"), e21 = c("free", "paced"))
CONTR <- list(ours = list("intero - extero" = c(intero = 1, extero = -1), "match - intero" = c(match = 1, intero = -1),
                          "match - extero" = c(match = 1, extero = -1)),
              e21 = list("paced - free" = c(paced = 1, free = -1)))
CONTR[["2023"]] <- CONTR$ours

# Data ---------
rd_in <- function(ds) readr::read_csv(file.path(out, "loc_c3", "loct", sprintf("input_%s.csv", ds))) |>
  dplyr::mutate(pid = as.character(pid), run_id = as.character(run_id))
SETS <- list()
for (ds in c("ours", "2023")) {
  d <- rd_in(ds); rois <- if (ds == "e21") E21_ROIS else LOC_ROIS
  for (roi in rois) SETS[[length(SETS) + 1]] <- list(dataset = ds, outcome = roi, family = "region",
                                                      d = d |> dplyr::mutate(y = .data[[roi]]))
}
G <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv")) |>
  dplyr::select(subject, run, block_index, condition, c_logdepth, c_lograte)
I <- readr::read_csv(file.path(out, "farb2023", "block", "block_model_table.csv")) |>
  dplyr::filter(variant == "base", condition %in% LEV$ours, n_vol >= 12) |>
  dplyr::select(subject, ses, run, run_id, cond2023, rep, condition, c_logdepth, c_lograte)
fo <- readr::read_csv(file.path(out, "loc_c3", "locl", "fc_ours.csv"))
f3 <- readr::read_csv(file.path(out, "loc_c3", "locl", "fc_2023.csv"))
FC <- list(ours = G |> dplyr::inner_join(fo, by = c("subject", "run", "block_index")) |>
             dplyr::mutate(run_id = paste(subject, run)),
           `2023` = I |> dplyr::inner_join(f3, by = c("subject", "ses", "run", "cond2023", "rep")))
for (ds in names(FC)) for (ms in c("z", "zgs")) for (pr in c("SAL-DMN", "ECN-DMN")) {
  d <- FC[[ds]] |> dplyr::filter(analysis == "background") |>
    dplyr::transmute(pid = as.character(subject), run_id = as.character(run_id), condition, c_logdepth, c_lograte,
                     y = .data[[paste0(ms, "_", pr)]])
  SETS[[length(SETS) + 1]] <- list(dataset = ds, outcome = paste(pr, ms), family = "coupling", d = d)
}


# Models ---------
bad_fit <- function(m) { msg <- m@optinfo$conv$lme4$messages; isSingular(m) || (!is.null(msg) && length(msg) > 0) }
fit <- function(f, d, reml = TRUE) suppressMessages(suppressWarnings(
  lmerTest::lmer(as.formula(f), data = d, REML = reml, control = CTRL)))
con <- function(m, w, lev) {
  cf <- names(lme4::fixef(m)); L <- setNames(rep(0, length(cf)), cf)
  for (k in names(w)) if (k != lev[1]) L[paste0("condition", k)] <- w[[k]]
  ct <- lmerTest::contest1D(m, L, confint = TRUE)
  c(est = ct$Estimate, se = ct$`Std. Error`, df = ct$df, p = ct$`Pr(>|t|)`, lo = ct$lower, hi = ct$upper)
}
FX <- "y ~ condition + c_logdepth + c_lograte"
RES <- list()
for (S in SETS) {
  ds <- S$dataset; lev <- LEV[[ds]]
  d <- S$d |> dplyr::filter(!is.na(y), !is.na(c_logdepth), !is.na(c_lograte)) |>
    dplyr::mutate(condition = factor(condition, levels = lev))
  m0 <- fit("y ~ condition + (1 | pid) + (1 | run_id)", d)
  mi <- fit(paste(FX, "+ (1 | pid) + (1 | run_id)"), d)
  ms <- fit(paste(FX, "+ (1 + c_logdepth | pid) + (1 | run_id)"), d); st <- "correlated"
  if (bad_fit(ms)) { ms <- fit(paste(FX, "+ (1 + c_logdepth || pid) + (1 | run_id)"), d); st <- "uncorrelated" }
  if (bad_fit(ms)) st <- "not estimable (singular)"
  vc <- as.data.frame(lme4::VarCorr(ms))
  slope_sd <- vc$sdcor[vc$grp %in% c("pid", "pid.1") & vc$var1 == "c_logdepth" & is.na(vc$var2)][1]
  mi_ml <- fit(paste(FX, "+ (1 | pid) + (1 | run_id)"), d, reml = FALSE)
  mu_ml <- fit(paste(FX, "+ (1 + c_logdepth || pid) + (1 | run_id)"), d, reml = FALSE)
  chi <- max(as.numeric(2 * (logLik(mu_ml) - logLik(mi_ml))), 0)
  p_lrt <- 0.5 * pchisq(chi, 1, lower.tail = FALSE)
  b <- function(m) { s <- summary(m)$coefficients; s["c_logdepth", c("Estimate", "Std. Error")] }
  bi <- b(mi); bs <- b(ms)
  ie0 <- con(m0, CONTR[[ds]][["intero - extero"]], lev)[["est"]]
  for (nm in names(CONTR[[ds]])) {
    w <- CONTR[[ds]][[nm]]; a <- con(ms, w, lev); r <- con(mi, w, lev)
    RES[[length(RES) + 1]] <- tibble::tibble(
      dataset = ds, family = S$family, outcome = S$outcome, contrast = nm,
      n_participants = dplyr::n_distinct(d$pid), n_blocks = nrow(d), ms_structure = st,
      slope_sd = slope_sd, lrt_chi2 = chi, lrt_p_halved = p_lrt, variance_detected = p_lrt < .05,
      depth_mi = bi[[1]], depth_mi_se = bi[[2]], depth_ms = bs[[1]], depth_ms_se = bs[[2]],
      est_ms = a[["est"]], se_ms = a[["se"]], df_ms = a[["df"]], p_ms = a[["p"]], ci_lo_ms = a[["lo"]], ci_hi_ms = a[["hi"]],
      est_mi = r[["est"]], se_mi = r[["se"]], p_mi = r[["p"]], ci_lo_mi = r[["lo"]], ci_hi_mi = r[["hi"]],
      se_ratio = a[["se"]] / r[["se"]],
      est_m0 = if (nm == "intero - extero") ie0 else NA_real_,
      removed_ms = if (nm == "intero - extero") 1 - a[["est"]] / ie0 else NA_real_,
      removed_mi = if (nm == "intero - extero") 1 - r[["est"]] / ie0 else NA_real_,
      robust = sign(a[["est"]]) == sign(r[["est"]]) & (a[["lo"]] > 0 | a[["hi"]] < 0))
  }
}
R <- dplyr::bind_rows(RES)
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_AG_randdepth.csv"))
show <- function(x) print(as.data.frame(x |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
show(R |> dplyr::distinct(dataset, outcome, ms_structure, slope_sd, lrt_p_halved, depth_mi, depth_ms, depth_ms_se))
show(R |> dplyr::select(dataset, outcome, contrast, est_mi, p_mi, est_ms, ci_lo_ms, ci_hi_ms, p_ms, se_ratio,
                        removed_mi, removed_ms, robust))
