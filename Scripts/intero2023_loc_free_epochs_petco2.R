# intero2023_loc_free_epochs_petco2.R -- EXPLORATORY LOC-F (localizer_deviations.md, 2026-11-29),
# helper for Scripts/intero2023_loc_free_epochs.py (step 1, breathing).
#
# Exports the per-breath end-tidal CO2 (absolute %CO2, the capnograph's calibrated scale) of every
# localizer and breathing run from the PetCO2 caches ../sourcedata/physio/cache/<sub>_petco2.rds
# (built by Scripts/intero2023_petco2.R; not in the repo). The per-volume Data/regressors/*_petco2.tsv
# column petco2_raw is demeaned within run, so it cannot compare levels between runs; the cache can.
# Only breaths flagged `ok` in runs with capnogram_valid TRUE are kept. sub-070's caches are stale
# (Data/STALE_TABLES.md) and are not used.
#
# Output (outside the repo): <derivatives>/intero2023_glm/loc_c3/free_epochs/petco2_breaths.csv
#   subject, bids_entity, t_s (s from the run's first volume), petco2 (%CO2)
# No wall-clock time is written.
#
#   Rscript Scripts/intero2023_loc_free_epochs_petco2.R

# Set Up ---------
## Load libraries ---------
packages <- c("dplyr", "readr", "purrr", "tibble")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE,
                                         verbose = FALSE))
}

args_all <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args_all[grep("--file=", args_all)])))
repo <- dirname(here)
cache <- file.path(dirname(repo), "sourcedata", "physio", "cache")
od <- file.path(dirname(repo), "derivatives", "intero2023_glm", "loc_c3", "free_epochs")
dir.create(od, showWarnings = FALSE, recursive = TRUE)
STALE <- "sub-070"

files <- list.files(cache, pattern = "^sub-[0-9]+_petco2[.]rds$", full.names = TRUE)
out <- purrr::map_dfr(files, function(f) {
  x <- readRDS(f)
  if (x$subject %in% STALE) return(tibble::tibble())
  ok_runs <- x$runs$bids_entity[x$runs$capnogram_valid %in% TRUE]
  purrr::map_dfr(intersect(names(x$series), ok_runs), function(ent) {
    pk <- x$series[[ent]]$breaths
    if (is.null(pk) || !nrow(pk) || !"ok" %in% names(pk)) return(tibble::tibble())
    pk <- pk |> dplyr::filter(ok %in% TRUE, is.finite(petco2))
    tibble::tibble(subject = x$subject, bids_entity = ent, t_s = pk$t_s, petco2 = pk$petco2)
  })
})
readr::write_csv(out, file.path(od, "petco2_breaths.csv"))
cat(sprintf("petco2: %d breaths, %d runs, %d participants\n", nrow(out),
            nrow(dplyr::distinct(out, subject, bids_entity)), dplyr::n_distinct(out$subject)))
