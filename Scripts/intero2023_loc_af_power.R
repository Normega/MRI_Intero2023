# intero2023_loc_af_power.R -- power simulation for LOC-AF / E32 Step 3 (no classifier score is read or computed).
#   Rscript Scripts/intero2023_loc_af_power.R
# Builds the Paced (E14) and Free (E22) report samples restricted to participants and epochs with T4 epoch betas,
# fits the logged base models, then simulates reports with a standard-normal within-run score s that scales the slope.
# Output: Analysis/results/EXPLORATORY_LOC_AF_power.csv; $OUT/loc_af/{paced,free}_reports.csv (outside the repo)
# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "ordinal", "lme4")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 160)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args_all <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args_all[grep("--file=", args_all)])))
repo <- dirname(here)
cache <- file.path(dirname(repo), "sourcedata", "physio", "cache")
rd <- file.path(repo, "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
od <- file.path(out, "e22"); dir.create(od, showWarnings = FALSE, recursive = TRUE)
STALE_CACHE <- "sub-070"
LV <- c("Faster", "No Change", "Slower")
fit_clmm <- function(f, d) ordinal::clmm(f, data = d, link = "probit", Hess = TRUE)

# Data (E14's construction) ---------
key <- c("subject", "bids_entity", "trial_type", "epoch_index")
b <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", ""))
r <- readr::read_csv(file.path(repo, "Data", "resp_epochs.csv"), na = c("NA", "n/a", ""))
m <- dplyr::inner_join(r |> dplyr::select(-response, -sdt_class),
                       b |> dplyr::select(dplyr::all_of(key), change_amount, confidence, response), by = key)
stopifnot(nrow(m) == nrow(r))
rows <- list()
for (s in setdiff(unique(m$subject), STALE_CACHE)) {
  f <- file.path(cache, paste0(s, "_resp.rds"))
  if (!file.exists(f)) next
  bx <- readRDS(f)$breaths
  ev <- m |> dplyr::filter(subject == s)
  for (k in seq_len(nrow(ev))) {
    bt <- bx[[ev$bids_entity[k]]]
    if (is.null(bt)) next
    w <- bt$t_start >= ev$onset[k] & bt$t_end <= ev$onset[k] + ev$duration[k] & bt$keep %in% TRUE
    bb <- bt[w, , drop = FALSE]
    rows[[length(rows) + 1]] <- tibble::tibble(
      subject = s, bids_entity = ev$bids_entity[k], trial_type = ev$trial_type[k], epoch_index = ev$epoch_index[k],
      n_cont = nrow(bb), log_med = if (nrow(bb)) log(median(bb$duration)) else NA_real_,
      log_last2 = if (nrow(bb) >= 2) mean(log(tail(bb$duration, 2))) else NA_real_)
  }
}
bc <- dplyr::bind_rows(rows)
pz <- m |> dplyr::filter(trial_type == "paced_breathing") |>
  dplyr::select(subject, bids_entity, epoch_index, p_measured = measured, cue = change_amount,
                p_direction = change_direction) |>
  dplyr::mutate(cue = log(cue))
fr <- m |> dplyr::filter(trial_type == "free_breathing", measured %in% TRUE, !is.na(response), subject != STALE_CACHE) |>
  dplyr::left_join(pz, by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::left_join(bc |> dplyr::filter(trial_type == "free_breathing") |>
                     dplyr::select(subject, bids_entity, epoch_index, f_n = n_cont, log_med),
                   by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::left_join(bc |> dplyr::filter(trial_type == "paced_breathing") |>
                     dplyr::select(subject, bids_entity, epoch_index, p_n = n_cont, log_last2),
                   by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::filter(p_measured %in% TRUE, f_n >= 2, p_n >= 2) |>
  dplyr::mutate(trans = log_med - log_last2, resp = factor(response, levels = LV, ordered = TRUE),
                sresp = c(Faster = -1, `No Change` = 0, Slower = 1)[response], subject = factor(subject))
stopifnot(nrow(fr) == 371, dplyr::n_distinct(fr$subject) == 36)
library(parallel)
od <- file.path(out, "loc_af"); dir.create(od, showWarnings = FALSE)
NSIM <- as.integer(Sys.getenv("NSIM", "300")); EFF <- c(0, .15, .30, .45, .60)
T4 <- readr::read_csv(file.path(rd, "EXPLORATORY_LOC_svmtransfer_epochs.csv")) |>
  dplyr::transmute(subject, bids_entity = entity, epoch_index, trial_type = ifelse(epoch_type == "free", "free_breathing", "paced_breathing"))
pr <- m |> dplyr::filter(trial_type == "paced_breathing", measured %in% TRUE, is.finite(actual_ratio), is.finite(instructed_ratio), !is.na(response)) |>
  dplyr::mutate(slope_x = log(instructed_ratio),
                cov = dplyr::case_when(change_direction == "No Change" ~ 0, salience == "high" ~ .5, salience == "low" ~ -.5)) |>
  dplyr::semi_join(T4, by = key) |>
  dplyr::transmute(subject, bids_entity, trial_type, epoch_index, x = slope_x, cov, resp = factor(response, levels = LV, ordered = TRUE))
fe <- fr |> dplyr::mutate(subject = as.character(subject)) |> dplyr::semi_join(T4 |> dplyr::filter(trial_type == "free_breathing"), by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::transmute(subject, bids_entity, trial_type = "free_breathing", epoch_index, x = trans, cov = cue, resp)
readr::write_csv(pr, file.path(od, "paced_reports.csv")); readr::write_csv(fe, file.path(od, "free_reports.csv"))
res <- list()
for (nm in c("3a Free reports", "3b Paced reports")) {
  d <- if (nm == "3a Free reports") fe else pr
  d$subject <- factor(d$subject)
  f0 <- fit_clmm(resp ~ x + cov + (1 + x | subject), d); b <- coef(f0); V <- as.matrix(ordinal::VarCorr(f0)$subject)
  cat(nm, nrow(d), "epochs", nlevels(d$subject), "participants; slope", round(b[["x"]], 3), "random slope SD", round(sqrt(V[2, 2]), 3), "\n")
  R <- chol(V + diag(1e-8, 2)); run <- paste(d$subject, d$bids_entity)
  for (e in EFF) {
    z <- unlist(mclapply(seq_len(NSIM), function(k) {
      set.seed(20261221 + k); u <- matrix(rnorm(2 * nlevels(d$subject)), ncol = 2) %*% R; i <- as.integer(d$subject)
      s <- rnorm(nrow(d)); s <- s - ave(s, run); s <- s / sd(s)
      eta <- u[i, 1] + (b[["x"]] + u[i, 2]) * d$x + e * b[["x"]] * d$x * s + b[["cov"]] * d$cov + rnorm(nrow(d))
      dd <- d; dd$s <- s; dd$resp <- factor(LV[1 + (eta > f0$Theta[1]) + (eta > f0$Theta[2])], levels = LV, ordered = TRUE)
      tryCatch(suppressWarnings({a <- fit_clmm(resp ~ x + s + cov + (1 + x | subject), dd); a1 <- fit_clmm(resp ~ x * s + cov + (1 + x | subject), dd)
        pchisq(2 * as.numeric(logLik(a1) - logLik(a)), 1, lower.tail = FALSE)}), error = function(e) NA_real_)
    }, mc.cores = 20))
    res[[length(res) + 1]] <- tibble::tibble(test = nm, n_epochs = nrow(d), n_participants = nlevels(d$subject), slope = b[["x"]],
      slope_change_per_sd = e, n_ok = sum(!is.na(z)), power_p05 = mean(z < .05, na.rm = TRUE), power_holm_p025 = mean(z < .025, na.rm = TRUE))
  }
}
R <- dplyr::bind_rows(res); readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_AF_power.csv")); print(as.data.frame(R), digits = 3)
