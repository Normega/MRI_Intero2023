# intero2023_explore_e20_breath.R -- EXPLORATORY E20 (Preregistration/deviations.md, 2026-11-29):
# per-epoch breathing depth and rate for the depth-adjusted brain models (E20a/b) and the
# arousal-hit-depth check (E20c). Breath measures exactly as E16a (intero2023_explore_arousal.R):
#   log_rate = log(60 / median breath period), log_amp = log(median breath amplitude), over kept
#   breaths fully inside the epoch; MIN_BREATHS 3; belt-measured epochs only (resp_epochs `measured`).
# No rating is read here.
#
#   Rscript Scripts/intero2023_explore_e20_breath.R
#
# Output (outside the repo; per-epoch): $OUT/e20/epoch_breath.csv

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args_all <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args_all[grep("--file=", args_all)])))
repo <- dirname(here)
cache <- file.path(dirname(repo), "sourcedata", "physio", "cache")
out <- file.path(Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm"), "e20")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
STALE_CACHE <- "sub-070"
MIN_BREATHS <- 3
key <- c("subject", "bids_entity", "trial_type", "epoch_index")

b <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", "")) |>
  dplyr::select(subject, bids_entity, trial_type, epoch_index, onset, duration)
r <- readr::read_csv(file.path(repo, "Data", "resp_epochs.csv"), na = c("NA", "n/a", "")) |>
  dplyr::select(dplyr::all_of(key), measured)
d <- b |> dplyr::left_join(r, by = key)

rows <- list()
for (s in setdiff(unique(d$subject), STALE_CACHE)) {
  f <- file.path(cache, paste0(s, "_resp.rds"))
  if (!file.exists(f)) next
  bx <- readRDS(f)$breaths
  ev <- d |> dplyr::filter(subject == s)
  for (k in seq_len(nrow(ev))) {
    bt <- bx[[ev$bids_entity[k]]]
    if (is.null(bt)) next
    w <- bt$t_start >= ev$onset[k] & bt$t_end <= ev$onset[k] + ev$duration[k] & bt$keep %in% TRUE
    bb <- bt[w, , drop = FALSE]
    bb <- bb[is.finite(bb$duration) & bb$duration > 0 & is.finite(bb$amplitude) & bb$amplitude > 0, ]
    n <- nrow(bb)
    rows[[length(rows) + 1]] <- tibble::tibble(
      subject = s, bids_entity = ev$bids_entity[k], trial_type = ev$trial_type[k],
      epoch_index = ev$epoch_index[k], n_cont = n,
      log_rate = if (n) log(60 / median(bb$duration)) else NA_real_,
      log_amp = if (n) log(median(bb$amplitude)) else NA_real_)
  }
}
bc <- dplyr::bind_rows(rows)
o <- d |> dplyr::left_join(bc, by = key) |>
  dplyr::mutate(usable = measured %in% TRUE & n_cont >= MIN_BREATHS & is.finite(log_rate) & is.finite(log_amp))
readr::write_csv(o, file.path(out, "epoch_breath.csv"))
cat("epochs", nrow(o), "usable", sum(o$usable), "participants with usable", dplyr::n_distinct(o$subject[o$usable]), "\n")
