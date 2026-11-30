# intero2023_loc_matchj_mixed.R -- EXPLORATORY LOC-J (Preregistration/localizer_deviations.md, 2026-11-30):
# mask-level block models adding heart rate, breathing regularity and pulse amplitude to LOC-G's M1.
#
#   Rscript Scripts/intero2023_loc_matchj_mixed.R
#
# Input : $OUT/loc_c3/matchj/matchj_block_table.csv (intero2023_loc_matchj.py table)
# Output: Analysis/results/EXPLORATORY_LOC_matchj_models.csv
# Same blocks in every model (LOC-G set with usable pulse and >= 3 breaths); reference = Extero.
#   M0  : condition
#   M1  : + c_logdepth + c_lograte                                   (LOC-G M1 on these blocks)
#   M3  : M1 + c_loghr
#   M4  : M1 + c_loghr + c_logpcv + c_logacv                         [primary]
#   M5  : M4 + c_logpamp                                             (secondary)
#   M6  : M4 + c_petco2, blocks with PetCO2 (M4 refitted on the same blocks)   (secondary)
# Primary: Match - Intero and Match - Extero in M4, CAREN masks, Holm x3 each.
# Random effects: LOC-G's fallback (random depth slope first). lme4 REML, Satterthwaite df.

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest", "emmeans")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}
emm_options(lmer.df = "satterthwaite")

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
rd <- file.path(dirname(here), "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
d0 <- readr::read_csv(file.path(out, "loc_c3", "matchj", "matchj_block_table.csv")) |>
  dplyr::mutate(subject = factor(subject), run_id = factor(paste(subject, run)),
                condition = factor(condition, levels = c("extero", "intero", "match")))

ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
bad_fit <- function(m) {
  msg <- m@optinfo$conv$lme4$messages
  isSingular(m) || (!is.null(msg) && length(msg) > 0)
}
re_terms <- function(slope) {
  c(full   = sprintf("(1 + condition + %s | subject)", slope),
    uncorr = sprintf("(1 + condition + %s || subject)", slope),
    noslope = "(1 + condition | subject)",
    nocond = "(1 | subject)")
}
fit_seq <- function(fixed, data, slope) {
  res <- NULL
  for (nm in names(re_terms(slope))) {
    if (is.na(slope) && nm %in% c("full", "uncorr")) next
    f <- as.formula(paste("y ~", fixed, "+", re_terms(slope)[[nm]], "+ (1 | run_id)"))
    m <- suppressMessages(suppressWarnings(lmerTest::lmer(f, data = data, REML = TRUE, control = CTRL)))
    res <- list(m = m, re = nm)
    if (!bad_fit(m)) return(res)
  }
  res$re <- paste0(res$re, " (still singular)")
  res
}
rows_of <- function(fr, roi, model, data) {
  m <- fr$m
  s <- summary(m)$coefficients
  ci <- confint(m, method = "Wald", parm = "beta_")
  em <- emmeans::emmeans(m, ~ condition)
  pr <- summary(emmeans::contrast(em, list("match - intero" = c(0, -1, 1))), infer = c(TRUE, TRUE))
  dplyr::bind_rows(
    tibble::tibble(roi = roi, model = model, term = rownames(s), estimate = s[, "Estimate"], se = s[, "Std. Error"],
                   df = s[, "df"], t = s[, "t value"], p = s[, "Pr(>|t|)"],
                   ci_lo = ci[rownames(s), 1], ci_hi = ci[rownames(s), 2]),
    tibble::tibble(roi = roi, model = model, term = "contrast: match - intero", estimate = pr$estimate, se = pr$SE,
                   df = pr$df, t = pr$t.ratio, p = pr$p.value, ci_lo = pr$lower.CL, ci_hi = pr$upper.CL)) |>
    dplyr::mutate(random_effects = fr$re, n_participants = dplyr::n_distinct(data$subject),
                  n_runs = dplyr::n_distinct(data$run_id), n_blocks = nrow(data))
}

base <- "condition + c_logdepth + c_lograte"
M <- list(M0 = c("condition", NA), M1 = c(base, "c_logdepth"),
          M3 = c(paste(base, "+ c_loghr"), "c_logdepth"),
          M4 = c(paste(base, "+ c_loghr + c_logpcv + c_logacv"), "c_logdepth"),
          M5 = c(paste(base, "+ c_loghr + c_logpcv + c_logacv + c_logpamp"), "c_logdepth"))
res <- list()
for (roi in ROIS) {
  d <- d0 |> dplyr::mutate(y = .data[[roi]])
  for (nm in names(M)) {
    res[[length(res) + 1]] <- rows_of(fit_seq(M[[nm]][1], d, M[[nm]][2]), roi, nm, d)
  }
  d2 <- d |> dplyr::filter(!is.na(c_petco2))
  res[[length(res) + 1]] <- rows_of(fit_seq(M$M4[1], d2, "c_logdepth"), roi, "M4 (PetCO2 blocks)", d2)
  res[[length(res) + 1]] <- rows_of(fit_seq(paste(M$M4[1], "+ c_petco2"), d2, "c_logdepth"), roi, "M6", d2)
}
R <- dplyr::bind_rows(res)
caren <- c("caren_AInsL", "caren_AInsR", "caren_dACC")
R$p_holm3 <- NA_real_
for (tm in c("contrast: match - intero", "conditionmatch")) {
  ix <- which(R$model == "M4" & R$term == tm & R$roi %in% caren)
  R$p_holm3[ix] <- p.adjust(R$p[ix], method = "holm")
}
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_matchj_models.csv"))
show <- R |> dplyr::filter(term %in% c("conditionintero", "conditionmatch", "contrast: match - intero",
                                       "c_logdepth", "c_lograte", "c_loghr", "c_logpcv", "c_logacv", "c_logpamp", "c_petco2")) |>
  dplyr::select(roi, model, term, estimate, ci_lo, ci_hi, p, p_holm3, random_effects, n_blocks)
print(as.data.frame(show |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
