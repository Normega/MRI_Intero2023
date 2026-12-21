# intero2023_loc_ae_twostage.R -- EXPLORATORY LOC-AE (Preregistration/localizer_deviations.md, 2026-12-21) and
# E31 (Preregistration/deviations.md, 2026-12-21), logged and committed (2e7443f) before any value was computed.
# Two-stage and random-condition-slope checks of the condition contrasts at equal breathing.
#
#   Rscript Scripts/intero2023_loc_ae_twostage.R
#
# Input : $OUT/loc_c3/loct/input_{ours,2023,e21}.csv (LOC-T block/epoch sets);
#         $OUT/loc_c3/block_physio/block_model_table.csv, $OUT/farb2023/block/block_model_table.csv and
#         $OUT/loc_c3/locl/fc_{ours,2023}.csv (LOC-L coupling, joined exactly as intero2023_loc_l_mixed.R)
# Output: Analysis/results/EXPLORATORY_LOC_AE_twostage.csv (group-level rows only)
# (1) per participant OLS: y ~ condition + run [U]; y ~ condition + run + c_logdepth + c_lograte [A];
#     stage 2 one-sample t over participants (unweighted). Pooled ours + 2023 for PIns, COper, SM: 90% upper
#     bound vs delta = +0.05 and BF0+ (half-normal prior SD 0.10, normal approximation), as LOC-L.
# (2) lmer y ~ condition [+ c_logdepth + c_lograte] + (1 + condition | pid) + (1 | run); fallback ||, then (1 | pid);
#     beside the intercept-only fit on the same data.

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
for (ds in names(LEV)) {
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

# (1) Two-stage ---------
stage1 <- function(d, lev, contr, adj) {
  rows <- list()
  for (p in unique(d$pid)) {
    dp <- d |> dplyr::filter(pid == p, !is.na(y)) |> dplyr::mutate(condition = factor(condition, levels = lev))
    present <- lev[lev %in% unique(as.character(dp$condition))]
    if (length(present) < 2) next
    dp <- droplevels(dp); dp$condition <- relevel(dp$condition, ref = present[1])
    f <- if (dplyr::n_distinct(dp$run_id) > 1) "y ~ condition + factor(run_id)" else "y ~ condition"
    if (adj) f <- paste(f, "+ c_logdepth + c_lograte")
    m <- lm(as.formula(f), data = dp)
    if (any(is.na(coef(m))) || m$df.residual < 1) next
    b <- coef(m); cn <- paste0("condition", levels(dp$condition))
    eff <- setNames(c(0, b[cn[-1]]), levels(dp$condition))   # condition effects relative to the reference
    for (nm in names(contr)) {
      w <- contr[[nm]]
      if (!all(names(w) %in% names(eff))) next
      rows[[length(rows) + 1]] <- tibble::tibble(pid = p, contrast = nm, est = sum(w * eff[names(w)]))
    }
  }
  dplyr::bind_rows(rows)
}
stage2 <- function(s) {
  s |> dplyr::group_by(contrast) |> dplyr::summarise(
    n = dplyr::n(), estimate = mean(est), sd = sd(est), se = sd / sqrt(n), t = estimate / se,
    df = n - 1, p = 2 * pt(-abs(t), df), ci_lo = estimate - qt(.975, df) * se, ci_hi = estimate + qt(.975, df) * se,
    ci90_hi = estimate + qt(.95, df) * se, dz = estimate / sd, .groups = "drop")
}
bfplus <- function(est, se, tau) {   # BF0+ : point null vs half-normal(0, tau) on the positive effect
  f1 <- function(d) dnorm(est, d, se) * 2 * dnorm(d, 0, tau)
  m1 <- integrate(f1, 0, Inf)$value
  dnorm(est, 0, se) / m1
}

TS <- list(); S1 <- list()
for (S in SETS) {
  ds <- S$dataset
  for (adj in c(FALSE, TRUE)) {
    s <- stage1(S$d, LEV[[ds]], CONTR[[ds]], adj)
    S1[[length(S1) + 1]] <- s |> dplyr::mutate(dataset = ds, outcome = S$outcome, family = S$family,
                                               model = if (adj) "A" else "U")
    TS[[length(TS) + 1]] <- stage2(s) |> dplyr::mutate(dataset = ds, outcome = S$outcome, family = S$family,
                                                       model = if (adj) "A equal breathing" else "U unadjusted",
                                                       method = "two-stage", .before = 1)
  }
}
S1 <- dplyr::bind_rows(S1)
# pooled ours + 2023, interoceptive cortex
PL <- S1 |> dplyr::filter(dataset %in% c("ours", "2023"), outcome %in% IC) |>
  dplyr::group_by(outcome, model) |> dplyr::group_modify(~ stage2(.x)) |> dplyr::ungroup() |>
  dplyr::mutate(dataset = "pooled", family = "region", method = "two-stage",
                model = ifelse(model == "A", "A equal breathing", "U unadjusted"))
PL$bf0plus <- ifelse(PL$contrast == "intero - extero", mapply(bfplus, PL$estimate, PL$se, TAU), NA_real_)
PL$below_delta <- ifelse(PL$contrast == "intero - extero", PL$ci90_hi < DELTA, NA)

# (2) Random condition slopes ---------
bad_fit <- function(m) { msg <- m@optinfo$conv$lme4$messages; isSingular(m) || (!is.null(msg) && length(msg) > 0) }
RS <- list()
for (S in SETS) {
  ds <- S$dataset; lev <- LEV[[ds]]
  d <- S$d |> dplyr::filter(!is.na(y)) |> dplyr::mutate(condition = factor(condition, levels = lev))
  for (adj in c(FALSE, TRUE)) {
    fx <- paste("y ~ condition", if (adj) "+ c_logdepth + c_lograte" else "")
    fits <- list()
    for (re in c("(1 + condition | pid)", "(1 + condition || pid)", "(1 | pid)")) {
      m <- suppressMessages(suppressWarnings(lmerTest::lmer(as.formula(paste(fx, "+", re, "+ (1 | run_id)")),
                                                            data = d, REML = TRUE, control = CTRL)))
      fits[[re]] <- m
      if (!bad_fit(m) || re == "(1 | pid)") { used <- re; break }
    }
    m0 <- if (used == "(1 | pid)") fits[[used]] else suppressMessages(suppressWarnings(
      lmerTest::lmer(as.formula(paste(fx, "+ (1 | pid) + (1 | run_id)")), data = d, REML = TRUE, control = CTRL)))
    for (nm in names(CONTR[[ds]])) {
      w <- CONTR[[ds]][[nm]]
      one <- function(m) {
        cf <- names(lme4::fixef(m)); L <- setNames(rep(0, length(cf)), cf)
        for (k in names(w)) if (k != lev[1]) L[paste0("condition", k)] <- w[[k]]
        ct <- lmerTest::contest1D(m, L, confint = TRUE)
        c(ct$Estimate, ct$`Std. Error`, ct$df, ct$`Pr(>|t|)`, ct$lower, ct$upper)
      }
      a <- one(fits[[used]]); b <- one(m0)
      RS[[length(RS) + 1]] <- tibble::tibble(
        dataset = ds, outcome = S$outcome, family = S$family,
        model = if (adj) "A equal breathing" else "U unadjusted", method = "random condition slopes",
        contrast = nm, structure = used, singular = lme4::isSingular(fits[[used]]),
        estimate = a[1], se = a[2], df = a[3], p = a[4], ci_lo = a[5], ci_hi = a[6],
        n = dplyr::n_distinct(d$pid), estimate_intercept_only = b[1], se_intercept_only = b[2],
        p_intercept_only = b[4], se_ratio = a[2] / b[2])
    }
  }
}

R <- dplyr::bind_rows(dplyr::bind_rows(TS), PL, dplyr::bind_rows(RS)) |>
  dplyr::relocate(dataset, family, outcome, method, model, contrast)
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_AE_twostage.csv"))
show <- function(x) print(as.data.frame(x |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
show(R |> dplyr::filter(method == "two-stage") |>
       dplyr::select(dataset, outcome, model, contrast, n, estimate, ci_lo, ci_hi, p, ci90_hi, bf0plus, below_delta))
show(R |> dplyr::filter(method != "two-stage") |>
       dplyr::select(dataset, outcome, model, contrast, structure, singular, estimate, p, estimate_intercept_only,
                     p_intercept_only, se_ratio))
