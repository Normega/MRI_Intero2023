# intero2023_explore_e35_noise.R -- E35 (Preregistration/deviations.md, 2026-12-22): sampling variance of epoch log depth
# and log rate, computed as in E16a (intero2023_explore_arousal.R), for the E21 / E23 epoch set.
#   Rscript Scripts/intero2023_explore_e35_noise.R  ->  $OUT/e35/epoch_noise.csv (outside the repo)

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
args <- commandArgs(trailingOnly = FALSE)
repo <- dirname(dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)]))))
cache <- file.path(dirname(repo), "sourcedata", "physio", "cache")
d <- readr::read_csv(file.path(out, "e23", "epoch_model_table.csv"))
ex <- readr::read_csv(file.path(out, "e20", "epoch_breath.csv")) |>          # exact onsets (E29 note)
  dplyr::select(subject, bids_entity, trial_type, epoch_index, onset_x = onset, duration_x = duration)
d <- d |> dplyr::left_join(ex, by = c("subject", "bids_entity", "trial_type", "epoch_index"))
stopifnot(nrow(d) == 528, !"sub-070" %in% d$subject,   # sub-070: stale breath cache
          all(is.finite(d$onset_x)))
rows <- list()
for (s in unique(d$subject)) {
  bx <- readRDS(file.path(cache, paste0(s, "_resp.rds")))$breaths; ev <- d |> dplyr::filter(subject == s)
  for (k in seq_len(nrow(ev))) {
    bt <- bx[[ev$bids_entity[k]]]
    bb <- bt[bt$t_start >= ev$onset_x[k] & bt$t_end <= ev$onset_x[k] + ev$duration_x[k] & bt$keep %in% TRUE, , drop = FALSE]
    bb <- bb[is.finite(bb$duration) & bb$duration > 0 & is.finite(bb$amplitude) & bb$amplitude > 0, ]; n <- nrow(bb)
    rows[[length(rows) + 1]] <- tibble::tibble(subject = s, bids_entity = ev$bids_entity[k], type = ev$type[k],
      epoch_index = ev$epoch_index[k], n_breaths = n, chk_amp = log(median(bb$amplitude)) - ev$log_amp[k],
      chk_rate = log(60 / median(bb$duration)) - ev$log_rate[k],
      u2_amp = (pi / 2) * var(log(bb$amplitude)) / n, u2_rate = (pi / 2) * var(log(bb$duration)) / n)
  }
}
R <- dplyr::bind_rows(rows)
cat("max |diff| vs table: depth", max(abs(R$chk_amp)), "rate", max(abs(R$chk_rate)), "min breaths", min(R$n_breaths), "\n")
stopifnot(max(abs(R$chk_amp)) < 1e-6, all(is.finite(R$u2_amp)))
dir.create(file.path(out, "e35"), showWarnings = FALSE)
readr::write_csv(R |> dplyr::select(-chk_amp, -chk_rate), file.path(out, "e35", "epoch_noise.csv"))
