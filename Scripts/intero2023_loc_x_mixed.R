# intero2023_loc_x_mixed.R -- EXPLORATORY LOC-X (a, b) (Preregistration/localizer_deviations.md, 2026-12-10), logged
# and committed (df0c185) before any value was computed. Random depth slopes per data set and pooled.
#
#   python Scripts/intero2023_loc_t.py tables && Rscript Scripts/intero2023_loc_x_mixed.R
#
# Input : $OUT/loc_c3/loct/input_{ours,2023,e21}.csv
# Output: Analysis/results/EXPLORATORY_LOC_X_{randslope,pooled}.csv
# z = run-centred value / its SD over the data set's blocks.
# (a) per data set: y ~ condition + z_depth + z_rate + (1 + z_depth | pid) + (1 | run); fallback ||, then (1 | pid).
#     Also the intercept-only fit; LRT of the slope variance (REML, refit = FALSE; mixture / halved p).
# (b) pooled: y ~ dataset:condition + dataset:z_rate + z_depth + (1 + z_depth | pid) + (1 | run), same fallback;
#     heterogeneity: + dataset:z_depth, ML LRT.

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest")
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
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm", "caren_PIns", "caren_COper", "caren_SM")
LEV <- list(ours = c("extero", "intero", "match"), "2023" = c("extero", "intero", "match"), e21 = c("free", "paced"))

rd_in <- function(ds) readr::read_csv(file.path(out, "loc_c3", "loct", sprintf("input_%s.csv", ds))) |>
  dplyr::mutate(dataset = ds, z_depth = c_logdepth / sd(c_logdepth), z_rate = c_lograte / sd(c_lograte),
                pid = paste(ds, pid), run_id = paste(ds, run_id))
D <- lapply(names(LEV), rd_in); names(D) <- names(LEV)

bad_fit <- function(m) {
  msg <- m@optinfo$conv$lme4$messages
  isSingular(m) || (!is.null(msg) && length(msg) > 0)
}
fit_fb <- function(fixed, data) {
  for (nm in c("correlated", "uncorrelated", "intercept only")) {
    re <- c(correlated = "(1 + z_depth | pid)", uncorrelated = "(1 + z_depth || pid)", "intercept only" = "(1 | pid)")[[nm]]
    m <- suppressMessages(suppressWarnings(lmerTest::lmer(as.formula(paste("y ~", fixed, "+", re, "+ (1 | run_id)")),
                                                          data = data, REML = TRUE, control = CTRL)))
    if (!bad_fit(m) || nm == "intercept only") return(list(m = m, re = nm, singular = isSingular(m)))
  }
}
slope_sd <- function(m) {
  vc <- as.data.frame(lme4::VarCorr(m))
  v <- vc$sdcor[vc$var1 %in% "z_depth" & is.na(vc$var2) & grepl("pid", vc$grp)]
  if (length(v)) v[1] else NA_real_
}
# tried structures, for the record: does the correlated or uncorrelated random slope converge non-singularly?
try_struct <- function(fixed, data, re) {
  m <- suppressMessages(suppressWarnings(lmerTest::lmer(as.formula(paste("y ~", fixed, "+", re, "+ (1 | run_id)")),
                                                        data = data, REML = TRUE, control = CTRL)))
  msg <- m@optinfo$conv$lme4$messages
  list(m = m, singular = isSingular(m), conv_warning = !is.null(msg) && length(msg) > 0)
}

rows <- list()
for (ds in names(D)) {
  d <- D[[ds]] |> dplyr::mutate(condition = factor(condition, levels = LEV[[ds]]))
  for (roi in ROIS) {
    d$y <- d[[roi]]
    fx <- "condition + z_depth + z_rate"
    m0 <- try_struct(fx, d, "(1 | pid)")
    for (re in c("(1 + z_depth | pid)", "(1 + z_depth || pid)")) {
      r <- try_struct(fx, d, re)
      s <- summary(r$m)$coefficients["z_depth", ]
      s0 <- summary(m0$m)$coefficients["z_depth", ]
      a <- suppressMessages(anova(m0$m, r$m, refit = FALSE))
      dfx <- a$Df[2]; chi <- max(0, a$Chisq[2])
      p_mix <- if (dfx == 2) 0.5 * pchisq(chi, 1, lower.tail = FALSE) + 0.5 * pchisq(chi, 2, lower.tail = FALSE) else
        0.5 * pchisq(chi, dfx, lower.tail = FALSE)
      rows[[length(rows) + 1]] <- tibble::tibble(
        dataset = ds, roi = roi, structure = re, singular = r$singular, conv_warning = r$conv_warning,
        usable = !r$singular && !r$conv_warning, slope = s[["Estimate"]], se = s[["Std. Error"]], df = s[["df"]],
        p = s[["Pr(>|t|)"]], slope_sd_random = slope_sd(r$m), lrt_chisq = chi, lrt_p_boundary = p_mix,
        slope_intercept_only = s0[["Estimate"]], se_intercept_only = s0[["Std. Error"]],
        p_intercept_only = s0[["Pr(>|t|)"]], se_ratio = s[["Std. Error"]] / s0[["Std. Error"]],
        n_participants = dplyr::n_distinct(d$pid), n_blocks = nrow(d))
    }
  }
}
RS <- dplyr::bind_rows(rows)
readr::write_csv(RS, file.path(rd, "EXPLORATORY_LOC_X_randslope.csv"))
print(as.data.frame(RS |> dplyr::select(dataset, roi, structure, usable, slope, se, p, slope_sd_random, lrt_p_boundary,
                                        slope_intercept_only, se_intercept_only, se_ratio) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)

# (b) pooled ---------
P <- dplyr::bind_rows(D) |> dplyr::mutate(cond_ds = factor(paste(dataset, condition)), dataset = factor(dataset))
prow <- list()
for (roi in ROIS) {
  P$y <- P[[roi]]
  fr <- fit_fb("cond_ds + dataset:z_rate + z_depth", P)
  s <- summary(fr$m)$coefficients["z_depth", ]
  f0 <- as.formula(paste("y ~ cond_ds + dataset:z_rate + z_depth + (1 | pid) + (1 | run_id)"))
  f1 <- as.formula(paste("y ~ cond_ds + dataset:z_rate + dataset:z_depth + (1 | pid) + (1 | run_id)"))
  m0 <- lme4::lmer(f0, data = P, REML = FALSE, control = CTRL); m1 <- lme4::lmer(f1, data = P, REML = FALSE, control = CTRL)
  a <- anova(m0, m1)
  prow[[roi]] <- tibble::tibble(roi = roi, structure = fr$re, singular = fr$singular, slope = s[["Estimate"]],
                                se = s[["Std. Error"]], df = s[["df"]], p = s[["Pr(>|t|)"]],
                                ci_lo = s[["Estimate"]] - 1.96 * s[["Std. Error"]], ci_hi = s[["Estimate"]] + 1.96 * s[["Std. Error"]],
                                slope_sd_random = slope_sd(fr$m), heterogeneity_chisq = a$Chisq[2],
                                heterogeneity_df = a$Df[2], heterogeneity_p = a$`Pr(>Chisq)`[2],
                                n_participants = dplyr::n_distinct(P$pid), n_blocks = nrow(P),
                                units = "PSC per within-data-set SD of run-centred log depth")
}
PO <- dplyr::bind_rows(prow)
readr::write_csv(PO, file.path(rd, "EXPLORATORY_LOC_X_pooled.csv"))
print(as.data.frame(PO |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
