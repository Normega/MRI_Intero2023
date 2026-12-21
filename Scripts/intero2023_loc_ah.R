# intero2023_loc_ah.R -- EXPLORATORY LOC-AH / E33 (a, d) (Preregistration/localizer_deviations.md, 2026-12-21),
# logged and committed (eb1cfa1) before any value was computed.
#   Rscript Scripts/intero2023_loc_ah.R
# (a) LOC-X (b) with shared person IDs. (d) LOC-AE's person-specific two-stage check for the LOC-J models and
#     the block-level hierarchy steps (c) and (d).
# Output: Analysis/results/EXPLORATORY_LOC_AH_{pooled,twostage_personal}.csv (group level)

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
ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm", "caren_PIns", "caren_COper", "caren_SM")
bad <- function(m) { k <- m@optinfo$conv$lme4$messages; isSingular(m) || length(k) > 0 }
show <- function(x) print(as.data.frame(x |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)

# (a) shared person IDs ---------
P <- lapply(c("ours", "2023", "e21"), function(ds)
  readr::read_csv(file.path(out, "loc_c3", "loct", sprintf("input_%s.csv", ds))) |>
    dplyr::mutate(dataset = ds, z_depth = c_logdepth / sd(c_logdepth), z_rate = c_lograte / sd(c_lograte),
                  person = sub("^o_", "", pid), ds_person = paste(ds, pid), run_id = paste(ds, run_id))) |>
  dplyr::bind_rows() |> dplyr::mutate(cond_ds = factor(paste(dataset, condition)), dataset = factor(dataset))
cat("blocks", nrow(P), "persons", dplyr::n_distinct(P$person), "data set x person", dplyr::n_distinct(P$ds_person), "\n")
old <- readr::read_csv(file.path(rd, "EXPLORATORY_LOC_X_pooled.csv"))
A <- list()
for (roi in ROIS) {
  P$y <- P[[roi]]
  for (nm in c("correlated", "uncorrelated", "intercept only")) {
    re <- c(correlated = "(1 + z_depth | person)", uncorrelated = "(1 + z_depth || person)", "intercept only" = "(1 | person)")[[nm]]
    m <- suppressMessages(suppressWarnings(lmerTest::lmer(as.formula(paste(
      "y ~ cond_ds + dataset:z_rate + z_depth +", re, "+ (1 | ds_person) + (1 | run_id)")), data = P, control = CTRL)))
    if (!bad(m)) break
  }
  s <- summary(m)$coefficients["z_depth", ]; o <- old[old$roi == roi, ]
  A[[roi]] <- tibble::tibble(roi, structure = nm, singular = isSingular(m), n_persons = dplyr::n_distinct(P$person), slope = s[[1]], se = s[[2]],
                             p = s[[5]], ci_lo = s[[1]] - 1.96 * s[[2]], ci_hi = s[[1]] + 1.96 * s[[2]],
                             slope_separate_ids = o$slope, se_separate_ids = o$se, se_ratio = s[[2]] / o$se)
}
A <- dplyr::bind_rows(A); readr::write_csv(A, file.path(rd, "EXPLORATORY_LOC_AH_pooled.csv")); show(A)

# (d) person-specific slopes ---------
C3 <- list("intero - extero" = c(intero = 1, extero = -1), "match - intero" = c(match = 1, intero = -1), "match - extero" = c(match = 1, extero = -1))
HI <- list("c: breath - extero" = c(intero = .5, match = .5, extero = -1), "d: intero - match" = c(intero = 1, match = -1))
one_set <- function(d, rois, cov, contr, set, label) {
  dplyr::bind_rows(lapply(rois, function(roi) {
    d$y <- d[[roi]]; e <- list()
    for (p in unique(d$pid)) {
      x <- d[d$pid == p, ]; lv <- intersect(c("extero", "intero", "match"), x$condition); if (length(lv) < 2) next
      x$condition <- factor(x$condition, levels = lv)
      f <- paste(c("y ~ condition", if (dplyr::n_distinct(x$run_id) > 1) "factor(run_id)", cov), collapse = " + ")
      m <- lm(as.formula(f), x); if (anyNA(coef(m)) || m$df.residual < 1) next
      b <- setNames(c(0, coef(m)[paste0("condition", lv[-1])]), lv)
      for (k in names(contr)) if (all(names(contr[[k]]) %in% lv))
        e[[length(e) + 1]] <- tibble::tibble(contrast = k, est = sum(contr[[k]] * b[names(contr[[k]])]), dfr = m$df.residual)
    }
    dplyr::bind_rows(e) |> dplyr::group_by(contrast) |> dplyr::summarise(
      n = dplyr::n(), median_resid_df = median(dfr), estimate = mean(est), se = sd(est) / sqrt(n), p = 2 * pt(-abs(estimate / se), n - 1),
      ci_lo = estimate - qt(.975, n - 1) * se, ci_hi = estimate + qt(.975, n - 1) * se, .groups = "drop") |>
      dplyr::mutate(set = set, covariates = label, roi = roi, .before = 1)
  }))
}
J <- readr::read_csv(file.path(out, "loc_c3", "matchj", "matchj_block_table.csv")) |> dplyr::mutate(pid = subject, run_id = paste(subject, run))
b0 <- c("c_logdepth", "c_lograte"); b1 <- c(b0, "c_loghr", "c_logpcv", "c_logacv"); r4 <- ROIS[1:4]
R <- dplyr::bind_rows(one_set(J, r4, NULL, C3, "ours, LOC-J blocks", "none"), one_set(J, r4, b0, C3, "ours, LOC-J blocks", "depth + rate"),
                      one_set(J, r4, b1, C3, "ours, LOC-J blocks", "depth + rate + heart rate + variability"))
for (ds in c("ours", "2023")) {
  d <- readr::read_csv(file.path(out, "loc_c3", "loct", sprintf("input_%s.csv", ds)))
  R <- dplyr::bind_rows(R, one_set(d, r4, NULL, HI, ds, "none"), one_set(d, r4, b0, HI, ds, "depth + rate"))
}
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_AH_twostage_personal.csv")); show(R)
