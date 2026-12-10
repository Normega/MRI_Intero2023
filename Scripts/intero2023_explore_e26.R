# intero2023_explore_e26.R -- EXPLORATORY E26 (Preregistration/deviations.md, 2026-12-10), logged and committed
# (df0c185) before any value was computed. Does the experimenter-assigned pacer change move breathing and BOLD?
#
#   Rscript Scripts/intero2023_explore_e26.R
#
# Inputs : $OUT/e23/epoch_model_table.csv (E21 epoch set, E21/E23 epoch betas), Data/breathing_trials.csv
# Output : Analysis/results/EXPLORATORY_E26_mediation.csv
# Paced epochs only. z_end = log(change_amount) (Faster < 0, No Change 0, Slower > 0); chg; sal (+/-1/2).
# Mediators: log depth and log rate re-centred within run over the paced epochs.
# First stage: mediator ~ z_end + chg + sal; total: beta ~ z_end + chg + sal; direct: + depth + rate.
# lmerTest, (1 | subject) + (1 | run). Indirect a x b via depth and via rate; participant-cluster bootstrap
# (2,000, seed 20261210), percentile 95% CIs. Cortical GM primary; BH-FDR over the 7 secondary regions (total).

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
repo <- dirname(here)
rd <- file.path(repo, "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
NB <- as.integer(Sys.getenv("E26_NB", "2000"))
ROIS <- c("cortex_gm", "caren_PIns", "caren_COper", "caren_SM", "caren_AInsL", "caren_AInsR", "caren_dACC",
          "ieat_ACCsphere")
CTRL <- lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)

key <- c("subject", "bids_entity", "trial_type", "epoch_index")
b <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", "")) |>
  dplyr::select(dplyr::all_of(key), change_direction, change_amount, salience)
E <- readr::read_csv(file.path(out, "e23", "epoch_model_table.csv")) |>
  dplyr::filter(type == "paced") |>
  dplyr::left_join(b, by = key) |>
  dplyr::mutate(z_end = log(change_amount), chg = as.integer(change_direction %in% c("Faster", "Slower")),
                sal = dplyr::case_when(salience == "high" ~ 0.5, salience == "low" ~ -0.5, TRUE ~ 0),
                run_id = paste(subject, bids_entity)) |>
  dplyr::group_by(run_id) |>
  dplyr::mutate(depth = log_amp - mean(log_amp), rate = log_rate - mean(log_rate)) |>
  dplyr::ungroup()
stopifnot(nrow(E) == 269, all(is.finite(E$z_end)))
cat("paced epochs", nrow(E), "participants", dplyr::n_distinct(E$subject), "\n")
print(table(E$change_direction))

fe <- function(f, d) {
  m <- suppressMessages(suppressWarnings(lmerTest::lmer(as.formula(paste(f, "+ (1 | subject) + (1 | run_id)")),
                                                        data = d, REML = TRUE, control = CTRL)))
  m
}
coefs <- function(d, roi) {
  d$y <- d[[roi]]
  a_d <- lme4::fixef(fe("depth ~ z_end + chg + sal", d))["z_end"]
  a_r <- lme4::fixef(fe("rate ~ z_end + chg + sal", d))["z_end"]
  tot <- lme4::fixef(fe("y ~ z_end + chg + sal", d))["z_end"]
  dir <- lme4::fixef(fe("y ~ z_end + chg + sal + depth + rate", d))
  c(a_depth = unname(a_d), a_rate = unname(a_r), total = unname(tot), direct = unname(dir["z_end"]),
    b_depth = unname(dir["depth"]), b_rate = unname(dir["rate"]),
    ind_depth = unname(a_d * dir["depth"]), ind_rate = unname(a_r * dir["rate"]))
}

rows <- list()
by_s <- split(E, E$subject); ids <- names(by_s)
set.seed(20261210)
draws <- lapply(seq_len(NB), function(k) sample(ids, length(ids), replace = TRUE))
for (roi in ROIS) {
  E$y <- E[[roi]]
  # model-based tests (Satterthwaite) for the paths
  mods <- list(first_depth = fe("depth ~ z_end + chg + sal", E), first_rate = fe("rate ~ z_end + chg + sal", E),
               total = fe("y ~ z_end + chg + sal", E), direct = fe("y ~ z_end + chg + sal + depth + rate", E))
  est <- coefs(E, roi)
  bb <- do.call(rbind, parallel::mclapply(seq_len(NB), function(k) {
    db <- dplyr::bind_rows(lapply(seq_along(draws[[k]]), function(i) {
      x <- by_s[[draws[[k]][i]]]; x$subject <- paste0(x$subject, "#", i); x$run_id <- paste0(x$run_id, "#", i); x }))
    coefs(db, roi)
  }, mc.cores = 20))
  for (nm in names(est)) {
    mp <- switch(nm, a_depth = list("first_depth", "z_end"), a_rate = list("first_rate", "z_end"),
                 total = list("total", "z_end"), direct = list("direct", "z_end"), b_depth = list("direct", "depth"),
                 b_rate = list("direct", "rate"), NULL)
    s <- if (!is.null(mp)) summary(mods[[mp[[1]]]])$coefficients[mp[[2]], ] else NULL
    rows[[length(rows) + 1]] <- tibble::tibble(
      roi = roi, path = nm, estimate = est[[nm]], boot_lo = quantile(bb[, nm], .025, na.rm = TRUE),
      boot_hi = quantile(bb[, nm], .975, na.rm = TRUE),
      se = if (is.null(s)) NA_real_ else s[["Std. Error"]], df = if (is.null(s)) NA_real_ else s[["df"]],
      p = if (is.null(s)) mean(sign(bb[, nm]) != sign(est[[nm]])) * 2 else s[["Pr(>|t|)"]],
      p_type = if (is.null(s)) "bootstrap two-sided" else "Satterthwaite")
  }
}
R <- dplyr::bind_rows(rows) |>
  dplyr::mutate(role = ifelse(roi == "cortex_gm", "primary", "secondary"),
                n_epochs = nrow(E), n_participants = dplyr::n_distinct(E$subject),
                units = "z_end: per log unit of the instructed period ratio; BOLD in PSC")
R$p_fdr_total <- NA_real_
ix <- which(R$path == "total" & R$role == "secondary")
R$p_fdr_total[ix] <- p.adjust(R$p[ix], method = "BH")
readr::write_csv(R, file.path(rd, "EXPLORATORY_E26_mediation.csv"))
print(as.data.frame(R |> dplyr::select(roi, path, estimate, boot_lo, boot_hi, p, p_fdr_total) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
