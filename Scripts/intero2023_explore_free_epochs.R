# intero2023_explore_free_epochs.R -- EXPLORATORY E15 helper (deviations.md, "After the update", 2026-11-28).
# Behaviour only. Rebuilds, per free epoch, the E14 transition ratio exactly as
# Scripts/intero2023_explore_report_evidence.R section 4 computes it, and writes it for
# Scripts/intero2023_explore_free_epochs.py (descriptive secondary). No model is fitted here.
#
#   Rscript Scripts/intero2023_explore_free_epochs.R
#
# trans = log median period of the contained breaths in the free epoch minus the mean log period of
# the last two contained breaths of the paced epoch just before it (same epoch index); both epochs
# `measured` TRUE and >= 2 contained breaths; sub-070 excluded (stale breath cache). Positive = the
# breath period lengthened from the end of the paced epoch to free breathing (slower).
# Output (outside the repo): <derivatives>/intero2023_glm/group/EXPLORATORY_E15/free_transition.csv

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 160)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE,
                                         verbose = FALSE))
}

args_all <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args_all[grep("--file=", args_all)])))
repo <- dirname(here)
cache <- file.path(dirname(repo), "sourcedata", "physio", "cache")
od <- file.path(dirname(repo), "derivatives", "intero2023_glm", "group", "EXPLORATORY_E15")
dir.create(od, showWarnings = FALSE, recursive = TRUE)
STALE_CACHE <- "sub-070"

key <- c("subject", "bids_entity", "trial_type", "epoch_index")
b <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", ""))
r <- readr::read_csv(file.path(repo, "Data", "resp_epochs.csv"), na = c("NA", "n/a", ""))
m <- dplyr::inner_join(
  r |> dplyr::select(-response, -sdt_class),
  b |> dplyr::select(dplyr::all_of(key), change_amount, confidence, response),
  by = key)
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
      subject = s, bids_entity = ev$bids_entity[k], trial_type = ev$trial_type[k],
      epoch_index = ev$epoch_index[k], n_cont = nrow(bb),
      log_med = if (nrow(bb)) log(median(bb$duration)) else NA_real_,
      log_last2 = if (nrow(bb) >= 2) mean(log(tail(bb$duration, 2))) else NA_real_)
  }
}
bc <- dplyr::bind_rows(rows)

pz <- m |> dplyr::filter(trial_type == "paced_breathing") |>
  dplyr::select(subject, bids_entity, epoch_index, p_measured = measured)
fr <- m |> dplyr::filter(trial_type == "free_breathing", measured %in% TRUE, !is.na(response),
                         subject != STALE_CACHE) |>
  dplyr::left_join(pz, by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::left_join(bc |> dplyr::filter(trial_type == "free_breathing") |>
                     dplyr::select(subject, bids_entity, epoch_index, f_n = n_cont, log_med),
                   by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::left_join(bc |> dplyr::filter(trial_type == "paced_breathing") |>
                     dplyr::select(subject, bids_entity, epoch_index, p_n = n_cont, log_last2),
                   by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::filter(p_measured %in% TRUE, f_n >= 2, p_n >= 2) |>
  dplyr::mutate(trans = log_med - log_last2)
stopifnot(nrow(fr) == 371, dplyr::n_distinct(fr$subject) == 36)   # the E14 F1 sample
readr::write_csv(fr |> dplyr::select(subject, bids_entity, epoch_index, trans),
                 file.path(od, "free_transition.csv"))
cat(sprintf("free transition: %d epochs, %d participants\n", nrow(fr), dplyr::n_distinct(fr$subject)))
