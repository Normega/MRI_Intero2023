# intero2023_explore_e23_twostage.R -- E23 post hoc robustness check (Preregistration/deviations.md, 2026-12-01):
# two-stage MAIA x paced - free in the IEAT sphere, with and without epoch depth / rate.
#   Rscript Scripts/intero2023_explore_e23_twostage.R  ->  Analysis/results/EXPLORATORY_E23_twostage.csv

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
repo <- dirname(here); rd <- file.path(repo, "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
maia <- readr::read_csv(file.path(repo, "Data", "maia_scores.csv")) |> dplyr::select(subject, maia_ieat_total)
d0 <- readr::read_csv(file.path(out, "e23", "epoch_model_table.csv")) |> dplyr::inner_join(maia, by = "subject") |>
  dplyr::mutate(type = factor(type, levels = c("free", "paced")))
set.seed(20261201)
res <- list()
for (spec in c("type", "type + c_logdepth + c_lograte")) {
  s1 <- d0 |> dplyr::group_by(subject) |>
    dplyr::summarise(b = {
      f <- if (dplyr::n_distinct(bids_entity) > 1) paste("ieat_ACCsphere ~", spec, "+ bids_entity") else paste("ieat_ACCsphere ~", spec)
      coef(lm(as.formula(f), data = dplyr::cur_data()))[["typepaced"]] },
      maia = dplyr::first(maia_ieat_total), .groups = "drop")
  s1$maia_c <- s1$maia - mean(s1$maia)
  m <- summary(lm(b ~ maia_c, data = s1))$coefficients
  rho <- cor(s1$b, s1$maia, method = "spearman")
  null <- replicate(10000, cor(s1$b, sample(s1$maia), method = "spearman"))
  res[[spec]] <- tibble::tibble(stage1 = spec, n = nrow(s1), slope = m["maia_c", 1], se = m["maia_c", 2],
                                t = m["maia_c", 3], p = m["maia_c", 4], rho = rho, p_perm = mean(abs(null) >= abs(rho)),
                                mean_paced_effect = mean(s1$b))
}
R <- dplyr::bind_rows(res)
readr::write_csv(R, file.path(rd, "EXPLORATORY_E23_twostage.csv"))
print(as.data.frame(R), digits = 3)
