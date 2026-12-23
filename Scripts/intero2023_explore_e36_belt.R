# intero2023_explore_e36_belt.R -- EXPLORATORY E36 (Preregistration/deviations.md, 2026-12-23): cut the cached Biopac
# belt trace (100 Hz) of every belt-usable breathing run to the scan window. Physiology only; output outside the repo.
#
#   Rscript Scripts/intero2023_explore_e36_belt.R     ->  $OUT/e36/belt/<sub>_<entity>.txt
#
# $OUT/e36/physio_blocks.csv holds the trigger-block onsets (kept outside the repo: it has wall-clock times).

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
repo <- dirname(here); TR <- 2
cache <- file.path(dirname(repo), "sourcedata", "physio", "cache")
od <- file.path(Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm"), "e36")

runs <- readr::read_csv(file.path(dirname(od), "e21", "epochs_all.csv")) |>
  dplyr::distinct(subject, bids_entity, n_vol)
belt <- readr::read_csv(file.path(repo, "Data", "resp_runs.csv")) |>
  dplyr::filter(belt_grade %in% c("good", "degraded")) |> dplyr::select(subject, bids_entity, part, belt_grade)
blk <- readr::read_csv(file.path(od, "physio_blocks.csv")) |>
  dplyr::filter(kind == "bold", !(dup_slot %in% TRUE)) |> dplyr::select(subject, bids_entity, part, onset_s)
d <- runs |> dplyr::inner_join(belt, by = c("subject", "bids_entity")) |>
  dplyr::left_join(blk, by = c("subject", "bids_entity", "part"))
stopifnot(!anyNA(d$onset_s), !anyDuplicated(d[c("subject", "bids_entity")]))
for (i in seq_len(nrow(d))) {
  f <- file.path(cache, sprintf("%s_part-%s_physio.rds", d$subject[i], d$part[i]))
  stopifnot(file.exists(f))
  b <- readRDS(f)$belt; fs <- b$fs; stopifnot(fs == 100)
  s <- round(d$onset_s[i] * fs) + 1L
  x <- as.numeric(b$signal)[s:min(length(b$signal), s + d$n_vol[i] * TR * fs - 1L)]
  writeLines(format(x, digits = 8), file.path(od, "belt", sprintf("%s_%s.txt", d$subject[i], d$bids_entity[i])))
}
cat("belt runs written:", nrow(d), " participants:", dplyr::n_distinct(d$subject), "\n")
