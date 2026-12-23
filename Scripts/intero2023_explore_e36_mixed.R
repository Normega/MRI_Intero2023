# intero2023_explore_e36_mixed.R -- EXPLORATORY E36 (Preregistration/deviations.md, 2026-12-23): E21's M0 / M1 in the
# larger samples T1 (belt, detection-free) and T2 (T1 + scanner respiration); T0 = E21 as logged; T0d = E21's epochs
# with the detection-free measures. Selection checks and measure sensitivities.
#
#   Rscript Scripts/intero2023_explore_e36_mixed.R   ->  Analysis/results/EXPLORATORY_E36_models.csv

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
H1 <- c("caren_PIns", "caren_COper", "caren_SM")
SEC <- c("cortex_gm", "caren_AInsL", "caren_AInsR", "caren_dACC", "ieat_ACCsphere")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# E21's fit sequence, unchanged ---------
bad_fit <- function(m) { msg <- m@optinfo$conv$lme4$messages; isSingular(m) || (!is.null(msg) && length(msg) > 0) }
fit_seq <- function(fixed, data, slope) {
  re <- c(full = "(1 + type + c_logdepth | subject)", uncorr = "(1 + type + c_logdepth || subject)",
          noslope = "(1 + type | subject)", nocond = "(1 | subject)")
  if (!slope) re <- re[c("noslope", "nocond")]
  for (nm in names(re)) {
    m <- suppressMessages(suppressWarnings(lmerTest::lmer(as.formula(paste("y ~", fixed, "+", re[[nm]], "+ (1 | run_id)")),
                                                          data = data, REML = TRUE, control = CTRL)))
    if (!bad_fit(m)) return(list(m = m, re = nm))
  }
  list(m = m, re = paste0(nm, " (still singular)"))
}
rows_of <- function(fr, d) {
  s <- summary(fr$m)$coefficients; ci <- confint(fr$m, method = "Wald", parm = "beta_")
  tibble::tibble(term = rownames(s), estimate = s[, "Estimate"], se = s[, "Std. Error"], df = s[, "df"], p = s[, "Pr(>|t|)"],
                 ci_lo = ci[rownames(s), 1], ci_hi = ci[rownames(s), 2], random_effects = fr$re,
                 n_participants = dplyr::n_distinct(d$subject), n_runs = dplyr::n_distinct(d$run_id), n_epochs = nrow(d))
}

# Data ---------
prep <- function(d) d |> dplyr::mutate(run_id = factor(paste(subject, bids_entity)), subject = factor(subject),
                                       type = factor(type, levels = c("free", "paced")))
bt <- readr::read_csv(file.path(out, "e36", "epoch_betas.csv")) |> dplyr::select(-dof)
rd_e <- function(f) {
  p <- readr::read_csv(file.path(out, "e36", f)); m <- dplyr::inner_join(p, bt, by = c("subject", "bids_entity", "type", "epoch_index"))
  stopifnot(nrow(m) == nrow(p)); m
}
E <- rd_e("epoch_physio.csv"); N <- rd_e("epoch_physio_nofloor.csv")
use <- function(d, dep, rate) prep(d |> dplyr::mutate(c_logdepth = .data[[dep]], c_lograte = .data[[rate]]) |>
                                     dplyr::filter(is.finite(c_logdepth), is.finite(c_lograte)))
key <- c("subject", "bids_entity", "type", "epoch_index")
o21 <- readr::read_csv(file.path(out, "e23", "epoch_model_table.csv"))
T1 <- E |> dplyr::filter(set == "T1")
recentre <- function(d) d |> dplyr::group_by(subject, bids_entity) |>
  dplyr::mutate(c_sd = c_sd - mean(c_sd), c_rate = c_rate - mean(c_rate)) |> dplyr::ungroup()
SETS <- list(T0 = prep(o21), T0d = use(recentre(T1 |> dplyr::semi_join(o21, by = key)), "c_sd", "c_rate"),
             T1 = use(T1, "c_sd", "c_rate"), T2 = use(E, "c_sd", "c_rate"),
             `T1, first 3 s skipped` = use(T1, "c_sd3", "c_rate3"), `T1, count-based rate` = use(T1, "c_sd", "c_rate_count"),
             `T1, percentile-range depth` = use(T1, "c_rng", "c_rate"),
             `T1, no signal floor` = use(dplyr::filter(N, set == "T1"), "c_sd", "c_rate"),
             `T2, no signal floor` = use(N, "c_sd", "c_rate"),
             `T2, first 3 s skipped` = use(E, "c_sd3", "c_rate3"), `T2, count-based rate` = use(E, "c_sd", "c_rate_count"),
             `T2, percentile-range depth` = use(E, "c_rng", "c_rate"))
base <- "type + c_logdepth + c_lograte"
res <- list()
for (s in names(SETS)) for (this_roi in c(H1, SEC)) {
  d <- SETS[[s]]; d$y <- d[[this_roi]]
  a <- rows_of(fit_seq("type", d, FALSE), d) |> dplyr::mutate(model = "M0")
  b <- rows_of(fit_seq(base, d, TRUE), d) |> dplyr::mutate(model = "M1")
  sh <- 1 - b$estimate[b$term == "typepaced"] / a$estimate[a$term == "typepaced"]
  x <- dplyr::bind_rows(a, b |> dplyr::mutate(share_removed = ifelse(term == "typepaced", sh, NA_real_)))
  if (s %in% c("T1", "T2")) {
    d$rec <- d$recovered; fr <- d |> dplyr::distinct(subject, free_rate)
    d$frate <- (d$free_rate - mean(fr$free_rate)) / sd(fr$free_rate)
    x <- dplyr::bind_rows(x, rows_of(fit_seq(paste(base, "+ type:rec + rec"), d, TRUE), d) |> dplyr::mutate(model = "M1 x recovered"),
                          rows_of(fit_seq(paste(base, "+ type:frate + frate"), d, TRUE), d) |> dplyr::mutate(model = "M1 x Free rate (SD)"))
  }
  res[[length(res) + 1]] <- x |> dplyr::mutate(set = s, roi = this_roi, .before = 1)
}
R <- dplyr::bind_rows(res) |> dplyr::relocate(model, .after = roi)
R <- R |> dplyr::group_by(set, model, term) |>
  dplyr::mutate(p_holm3 = ifelse(roi %in% H1 & model == "M1" & term %in% c("typepaced", "c_logdepth"),
                                 p.adjust(ifelse(roi %in% H1, p, NA), "holm"), NA_real_)) |> dplyr::ungroup()
readr::write_csv(R, file.path(rd, "EXPLORATORY_E36_models.csv"))
show <- function(x) print(as.data.frame(x |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
show(R |> dplyr::filter(term == "typepaced", model %in% c("M0", "M1"), set %in% c("T0", "T0d", "T1", "T2")) |>
       dplyr::select(set, roi, model, estimate, ci_lo, ci_hi, p, p_holm3, share_removed, random_effects, n_participants, n_epochs))
show(R |> dplyr::filter(term == "typepaced", model == "M1", grepl(",", set)) |> dplyr::select(set, roi, estimate, ci_lo, ci_hi, p, p_holm3, share_removed))
show(R |> dplyr::filter(model == "M1", term %in% c("c_logdepth", "c_lograte"), set %in% c("T0", "T0d", "T1", "T2")) |> dplyr::select(set, roi, term, estimate, ci_lo, ci_hi, p))
show(R |> dplyr::filter(grepl("typepaced:", term)) |> dplyr::select(set, roi, model, estimate, ci_lo, ci_hi, p))
