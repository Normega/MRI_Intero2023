# intero2023_loc_u_mixed.R -- EXPLORATORY LOC-U (Preregistration/localizer_deviations.md, 2026-12-10), logged and
# committed (df0c185) before any value was computed. Does the block depth slope survive lagged PetCO2, the
# within-block PetCO2 change and heart rate?
#
#   python Scripts/intero2023_loc_u.py && Rscript Scripts/intero2023_loc_u_mixed.R
#
# Input : $OUT/loc_c3/locu/block_table.csv
# Output: Analysis/results/EXPLORATORY_LOC_U_models.csv
# (a) existing M2 vs M1 (PetCO2 blocks) depth slopes, from EXPLORATORY_LOC_block_models.csv (no new fit)
# (b) set U (lag 12 s): M1u = M1; M2L = M1 + lagged PetCO2 + dPetCO2; M3H = M1 + log HR;
#     M4U = M1 + lagged PetCO2 + dPetCO2 + log HR (primary). Sensitivity: M1 / M4U at lags 10 and 15 s.
# LOC-G's random-effects fallback (full, uncorrelated, no depth slope, (1 | subject)) + (1 | run).
# Change in the depth slope (M1u - M4U): participant-cluster bootstrap, 2,000, seed 20261210, random effects
# fixed at (1 | subject) + (1 | run).

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest", "parallel")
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
NB <- as.integer(Sys.getenv("LOCU_NB", "2000"))
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
ROIS <- c("caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm")
CAREN <- ROIS[1:3]

bad_fit <- function(m) {
  msg <- m@optinfo$conv$lme4$messages
  isSingular(m) || (!is.null(msg) && length(msg) > 0)
}
fit_seq <- function(fixed, data) {
  re <- c(full = "(1 + condition + c_logdepth | subject)", uncorr = "(1 + condition + c_logdepth || subject)",
          noslope = "(1 + condition | subject)", nocond = "(1 | subject)")
  res <- NULL
  for (nm in names(re)) {
    f <- as.formula(paste("y ~", fixed, "+", re[[nm]], "+ (1 | run_id)"))
    m <- suppressMessages(suppressWarnings(lmerTest::lmer(f, data = data, REML = TRUE, control = CTRL)))
    res <- list(m = m, re = nm)
    if (!bad_fit(m)) return(res)
  }
  res$re <- paste0(res$re, " (still singular)")
  res
}

d0 <- readr::read_csv(file.path(out, "loc_c3", "locu", "block_table.csv")) |>
  dplyr::mutate(subject = factor(subject), run_id = factor(paste(subject, run)),
                condition = factor(condition, levels = c("extero", "intero", "match")))

uset <- function(lag) {
  d0 |> dplyr::filter(!is.na(.data[[paste0("petco2_lag", lag)]]), !is.na(.data[[paste0("dpetco2_lag", lag)]]),
                      !is.na(loghr)) |>
    dplyr::mutate(petco2_lag = .data[[paste0("petco2_lag", lag)]], dpetco2 = .data[[paste0("dpetco2_lag", lag)]]) |>
    dplyr::group_by(subject, run_id) |>
    dplyr::mutate(dplyr::across(c(c_logdepth, c_lograte, petco2_lag, dpetco2, loghr), ~ .x - mean(.x), .names = "{.col}")) |>
    dplyr::ungroup() |>
    dplyr::rename(c_petco2_lag = petco2_lag, c_dpetco2 = dpetco2, c_loghr = loghr)
}

MODELS <- c(M1u = "condition + c_logdepth + c_lograte",
            M2L = "condition + c_logdepth + c_lograte + c_petco2_lag + c_dpetco2",
            M3H = "condition + c_logdepth + c_lograte + c_loghr",
            M4U = "condition + c_logdepth + c_lograte + c_petco2_lag + c_dpetco2 + c_loghr")

res <- list()
for (lag in c(12, 10, 15)) {
  U <- uset(lag)
  mods <- if (lag == 12) MODELS else MODELS[c("M1u", "M4U")]
  for (roi in ROIS) {
    U$y <- U[[roi]]
    for (mn in names(mods)) {
      fr <- fit_seq(mods[[mn]], U)
      s <- summary(fr$m)$coefficients
      res[[length(res) + 1]] <- tibble::tibble(
        roi = roi, lag_s = lag, model = mn, term = rownames(s), estimate = s[, "Estimate"], se = s[, "Std. Error"],
        df = s[, "df"], t = s[, "t value"], p = s[, "Pr(>|t|)"], random_effects = fr$re,
        n_participants = dplyr::n_distinct(U$subject), n_runs = dplyr::n_distinct(U$run_id), n_blocks = nrow(U))
    }
  }
}
R <- dplyr::bind_rows(res) |> dplyr::filter(term != "(Intercept)")
R$p_holm3 <- NA_real_
for (lg in c(12, 10, 15)) for (mn in names(MODELS)) {
  ix <- which(R$model == mn & R$lag_s == lg & R$term == "c_logdepth" & R$roi %in% CAREN)
  if (length(ix)) R$p_holm3[ix] <- p.adjust(R$p[ix], method = "holm")
}

# bootstrap of the depth-slope change M1u - M4U (lag 12), fixed random effects
U <- uset(12)
by_s <- split(U, U$subject); ids <- names(by_s)
set.seed(20261210)
draws <- lapply(seq_len(NB), function(k) sample(ids, length(ids), replace = TRUE))
fx <- function(f, d) lme4::fixef(suppressMessages(suppressWarnings(
  lme4::lmer(as.formula(paste("y ~", f, "+ (1 | subject) + (1 | run_id)")), data = d,
             control = lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)))))["c_logdepth"]
bt <- list()
for (roi in ROIS) {
  U$y <- U[[roi]]
  est <- c(fx(MODELS[["M1u"]], U), fx(MODELS[["M4U"]], U))
  bb <- parallel::mclapply(seq_len(NB), function(k) {
    db <- dplyr::bind_rows(lapply(seq_along(draws[[k]]), function(i) {
      x <- by_s[[draws[[k]][i]]]; x$subject <- paste0(x$subject, "#", i); x$run_id <- paste0(x$run_id, "#", i); x }))
    db$y <- db[[roi]]
    c(fx(MODELS[["M1u"]], db), fx(MODELS[["M4U"]], db))
  }, mc.cores = 20)
  bb <- do.call(rbind, bb)
  ch <- bb[, 1] - bb[, 2]; ratio <- bb[, 2] / bb[, 1]
  bt[[roi]] <- tibble::tibble(roi = roi, lag_s = 12, model = "M1u - M4U (fixed RE)", term = "c_logdepth change",
                              estimate = est[1] - est[2], ci_lo = quantile(ch, .025), ci_hi = quantile(ch, .975),
                              ratio_M4U_over_M1u = est[2] / est[1], ratio_lo = quantile(ratio, .025),
                              ratio_hi = quantile(ratio, .975), n_blocks = nrow(U))
}

# (a) existing M2 vs M1 on PetCO2 blocks (no new fit)
G <- readr::read_csv(file.path(rd, "EXPLORATORY_LOC_block_models.csv")) |>
  dplyr::filter(term %in% c("c_logdepth", "c_petco2"), model %in% c("M1 (PetCO2 blocks)", "M2")) |>
  dplyr::transmute(roi, lag_s = 0, model = paste0("LOC-G ", model, " (existing)"), term, estimate, se, df, t, p,
                   random_effects, n_blocks)
O <- dplyr::bind_rows(G, R, dplyr::bind_rows(bt))
readr::write_csv(O, file.path(rd, "EXPLORATORY_LOC_U_models.csv"))
show <- O |> dplyr::filter(term %in% c("c_logdepth", "c_petco2", "c_petco2_lag", "c_dpetco2", "c_loghr", "c_logdepth change",
                                       "conditionintero"))
print(as.data.frame(show |> dplyr::select(roi, lag_s, model, term, estimate, se, p, p_holm3, ci_lo, ci_hi,
                                          ratio_M4U_over_M1u, ratio_lo, ratio_hi, random_effects, n_blocks) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
