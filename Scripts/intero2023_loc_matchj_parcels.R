# intero2023_loc_matchj_parcels.R -- EXPLORATORY LOC-J (Preregistration/localizer_deviations.md, 2026-11-30):
# Schaefer-400 parcel maps of the block-level condition effects, unadjusted and breathing-adjusted, in our
# localizer and in the Farb et al. (2023) localizer.
#
#   Rscript Scripts/intero2023_loc_matchj_parcels.R
#
# Inputs : $OUT/loc_c3/matchj/parcel_betas_{ours,2023}.csv; $OUT/loc_c3/block_physio/block_model_table.csv
#          (LOC-G covariates); $OUT/loc_c3/matchj/matchj_block_table.csv (LOC-J covariates)
# Output : Analysis/results/EXPLORATORY_LOC_matchj_parcels.csv (one row per parcel x model x contrast)
# Models (per parcel; random effects fixed at (1 | subject) + (1 | run), LOC-G's usual fallback end point):
#   ours M0 / M1 : LOC-G blocks; condition / + c_logdepth + c_lograte
#   ours M4      : LOC-J blocks; M1 + c_loghr + c_logpcv + c_logacv
#   2023 M0 / M1 : LOC-I base LSA, active set; condition / + c_logdepth + c_lograte
# Contrasts: intero - extero, match - intero, match - extero (lmerTest contest1D, Satterthwaite).
# BH-FDR over parcels within each model x contrast.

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
od <- file.path(out, "loc_c3", "matchj")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
key <- c("subject", "run", "block_index")

po <- readr::read_csv(file.path(od, "parcel_betas_ours.csv")) |> dplyr::select(-dplyr::any_of(c("condition", "dof")))
G <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv")) |>
  dplyr::select(subject, run, block_index, condition, c_logdepth, c_lograte)
J <- readr::read_csv(file.path(od, "matchj_block_table.csv")) |>
  dplyr::select(subject, run, block_index, condition, c_logdepth, c_lograte, c_loghr, c_logpcv, c_logacv)
ours_g <- G |> dplyr::inner_join(po, by = key)
ours_j <- J |> dplyr::inner_join(po, by = key)
stopifnot(nrow(ours_g) == nrow(G), nrow(ours_j) == nrow(J))
t23 <- readr::read_csv(file.path(od, "parcel_betas_2023.csv")) |>
  dplyr::filter(n_vol >= 12, condition %in% c("intero", "extero", "match"))
parcels <- grep("^p[0-9]{3}$", names(po), value = TRUE)
stopifnot(all(parcels %in% names(t23)))

prep <- function(d) d |> dplyr::mutate(subject = factor(subject), run_id = factor(paste(subject, run)),
                                       condition = factor(condition, levels = c("extero", "intero", "match")))
sets <- list(
  "ours M0" = list(d = prep(ours_g), f = "condition"),
  "ours M1" = list(d = prep(ours_g), f = "condition + c_logdepth + c_lograte"),
  "ours M4" = list(d = prep(ours_j), f = "condition + c_logdepth + c_lograte + c_loghr + c_logpcv + c_logacv"),
  "2023 M0" = list(d = prep(t23 |> dplyr::mutate(run = run_id)), f = "condition"),
  "2023 M1" = list(d = prep(t23 |> dplyr::mutate(run = run_id)), f = "condition + c_logdepth + c_lograte"))

res <- list()
for (nm in names(sets)) {
  d <- sets[[nm]]$d
  for (p in parcels) {
    d$y <- d[[p]]
    m <- suppressMessages(suppressWarnings(lmerTest::lmer(
      as.formula(paste("y ~", sets[[nm]]$f, "+ (1 | subject) + (1 | run_id)")), data = d, REML = TRUE, control = CTRL)))
    cf <- names(lme4::fixef(m))
    Lm <- function(v) { x <- setNames(rep(0, length(cf)), cf); x[names(v)] <- v; x }
    Ls <- list("intero - extero" = Lm(c(conditionintero = 1)),
               "match - intero" = Lm(c(conditionmatch = 1, conditionintero = -1)),
               "match - extero" = Lm(c(conditionmatch = 1)))
    for (cn in names(Ls)) {
      ct <- lmerTest::contest1D(m, Ls[[cn]])
      res[[length(res) + 1]] <- tibble::tibble(model = nm, parcel = p, contrast = cn, estimate = ct$Estimate,
                                               se = ct$`Std. Error`, df = ct$df, t = ct$`t value`, p = ct$`Pr(>|t|)`,
                                               singular = lme4::isSingular(m), n_participants = dplyr::n_distinct(d$subject),
                                               n_blocks = nrow(d))
    }
  }
  cat(nm, "done\n")
}
R <- dplyr::bind_rows(res) |> dplyr::group_by(model, contrast) |>
  dplyr::mutate(p_fdr = p.adjust(p, method = "BH")) |> dplyr::ungroup()
readr::write_csv(R, file.path(rd, "EXPLORATORY_LOC_matchj_parcels.csv"))
S <- R |> dplyr::group_by(model, contrast) |>
  dplyr::summarise(n_parcels = dplyr::n(), mean_est = mean(estimate), n_neg_fdr = sum(p_fdr < .05 & estimate < 0),
                   n_pos_fdr = sum(p_fdr < .05 & estimate > 0), .groups = "drop")
print(as.data.frame(S |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
