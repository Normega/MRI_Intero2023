# intero2023_loc_ac_mixed.R -- EXPLORATORY LOC-AC (Preregistration/localizer_deviations.md, 2026-12-10):
# do the remaining localizer results survive delayed breathing? (a) Intero - Extero and Match - Intero in cortical GM and
# CAREN AInsL / AInsR / dACC / PIns; (b) LOC-L block coupling (ours). Variants base / A2 (lagged rvt_z) / A2pl (placebo).
# Logged and committed (178b839) before any value was computed.
#
#   Rscript Scripts/intero2023_loc_ac_mixed.R
#
# Inputs : $OUT/loc_c3/locac/{block_betas,fc_variants}.csv (intero2023_loc_ac.py); LOC-G block table.
# Outputs: Analysis/results/EXPLORATORY_LOC_AC_{contrasts,coupling,boot}.csv
# Random effects (1 | subject) + (1 | run); reference Extero; lme4 REML, Satterthwaite df; participant-cluster
# bootstrap 2,000, seed 20261210, fixed random effects (as LOC-Y).

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 200)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args_all <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args_all[grep("--file=", args_all)])))
rd <- file.path(dirname(here), "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
od <- file.path(out, "loc_c3", "locac")
NB <- as.integer(Sys.getenv("LOCAC_NB", "2000"))
NCORE <- as.integer(Sys.getenv("LOCAC_CORES", "16"))
CTRL <- lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
lev <- c("extero", "intero", "match")
VARS <- c("base", "A2", "A2pl")
ROIS <- c("cortex_gm", "caren_AInsL", "caren_AInsR", "caren_dACC", "caren_PIns")
FORM <- c(M0 = "y ~ condition", M1 = "y ~ condition + c_logdepth + c_lograte")
CONTR <- list(`intero - extero` = c(conditionintero = 1), `match - intero` = c(conditionmatch = 1, conditionintero = -1),
              `match - extero` = c(conditionmatch = 1))

lmf <- function(f, d) suppressMessages(suppressWarnings(
  lmerTest::lmer(as.formula(paste(f, "+ (1 | subject) + (1 | run_id)")), data = d, REML = TRUE, control = CTRL)))
cont <- function(m, v, nm) {
  cf <- names(lme4::fixef(m)); L <- setNames(rep(0, length(cf)), cf); L[names(v)] <- v
  ct <- lmerTest::contest1D(m, L, confint = TRUE, level = 0.95)
  tibble::tibble(contrast = nm, estimate = ct$Estimate, se = ct$`Std. Error`, df = ct$df, t = ct$`t value`,
                 p = ct$`Pr(>|t|)`, ci_lo = ct$lower, ci_hi = ct$upper, singular = lme4::isSingular(m))
}
cvals <- function(fx) sapply(CONTR, function(v) sum(fx[names(v)] * v))
relabel <- function(by_s, ids) dplyr::bind_rows(lapply(seq_along(ids), function(i) {
  x <- by_s[[ids[i]]]; x$subject <- paste0(x$subject, "#", i); x$run_id <- paste0(x$run_id, "#", i); x }))
qci <- function(x, a = .05) unname(quantile(x, c(a / 2, 1 - a / 2), na.rm = TRUE))

# (a) contrasts ---------
B <- readr::read_csv(file.path(od, "block_betas.csv")) |>
  dplyr::mutate(run_id = paste(subject, run), condition = factor(condition, levels = lev))
stopifnot(nrow(B) == 338, dplyr::n_distinct(B$subject) == 35)
ra <- list()
for (v in VARS) for (roi in ROIS) for (mn in names(FORM)) {
  d <- B; d$y <- d[[paste0(v, "__", roi)]]; m <- lmf(FORM[[mn]], d)
  ra[[length(ra) + 1]] <- dplyr::bind_rows(lapply(names(CONTR), function(k) cont(m, CONTR[[k]], k))) |>
    dplyr::mutate(variant = v, roi = roi, model = mn, n_blocks = nrow(d), n_participants = dplyr::n_distinct(d$subject))
}
RA <- dplyr::bind_rows(ra) |> dplyr::relocate(variant, roi, model)

stat_a <- function(d) {
  r <- c()
  for (v in VARS) for (roi in ROIS) for (mn in names(FORM)) {
    d$y <- d[[paste0(v, "__", roi)]]; cv <- cvals(lme4::fixef(lmf(FORM[[mn]], d)))
    r[paste(v, roi, mn, names(cv), sep = "|")] <- cv
  }
  r
}
by_s <- split(B, B$subject); ids <- names(by_s)
set.seed(20261210); draws <- lapply(seq_len(NB), function(k) sample(ids, length(ids), replace = TRUE))
est_a <- stat_a(B)
BA <- do.call(rbind, parallel::mclapply(seq_len(NB), function(k) stat_a(relabel(by_s, draws[[k]])), mc.cores = NCORE))

# (b) coupling ---------
G <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv")) |>
  dplyr::select(subject, run, block_index, condition, c_logdepth, c_lograte)
F <- readr::read_csv(file.path(od, "fc_variants.csv"))
PAIRS <- sub("^z_", "", grep("^z_", names(F), value = TRUE))
F$z_mean10 <- rowMeans(F[, paste0("z_", PAIRS)]); F$zgs_mean10 <- rowMeans(F[, paste0("zgs_", PAIRS)])
F <- G |> dplyr::inner_join(F, by = c("subject", "run", "block_index")) |>
  dplyr::mutate(run_id = paste(subject, run), condition = factor(condition, levels = lev))
rb <- list()
for (v in VARS) for (an in c("background", "total")) for (ms in c("z", "zgs")) for (pr in c(PAIRS, "mean10")) for (mn in names(FORM)) {
  d <- F |> dplyr::filter(variant == v, analysis == an); d$y <- d[[paste0(ms, "_", pr)]]
  m <- lmf(FORM[[mn]], d)
  rb[[length(rb) + 1]] <- dplyr::bind_rows(lapply(names(CONTR), function(k) cont(m, CONTR[[k]], k))) |>
    dplyr::mutate(variant = v, analysis = an, measure = ms, pair = pr, model = mn, n_blocks = nrow(d),
                  n_participants = dplyr::n_distinct(d$subject))
}
RB <- dplyr::bind_rows(rb) |> dplyr::relocate(variant, analysis, measure, pair, model) |>
  dplyr::group_by(variant, analysis, measure, model, contrast) |>
  dplyr::mutate(p_fdr10 = ifelse(pair == "mean10", NA_real_, p.adjust(ifelse(pair == "mean10", NA, p), "BH"))) |>
  dplyr::ungroup()
KEYP <- c("SAL-DMN", "ECN-DMN")
stat_b <- function(d) {
  r <- c()
  for (v in VARS) for (ms in c("z", "zgs")) for (pr in KEYP) for (mn in names(FORM)) {
    dd <- d[d$variant == v & d$analysis == "background", ]; dd$y <- dd[[paste0(ms, "_", pr)]]
    r[paste(v, paste0(ms, "_", pr), mn, "intero - extero", sep = "|")] <- lme4::fixef(lmf(FORM[[mn]], dd))[["conditionintero"]]
  }
  r
}
by_f <- split(F, F$subject)
est_b <- stat_b(F)
BB <- do.call(rbind, parallel::mclapply(seq_len(NB), function(k) stat_b(relabel(by_f, draws[[k]][draws[[k]] %in% names(by_f)])),
                                        mc.cores = NCORE))

# ratios and decision rules ---------
ratio_rows <- function(est, BS, set) {
  ks <- names(est)[startsWith(names(est), "base|")]
  dplyr::bind_rows(lapply(ks, function(k) {
    rest <- sub("^base\\|", "", k); kA <- paste0("A2|", rest); kP <- paste0("A2pl|", rest)
    rA <- BS[, kA] / BS[, k]; rP <- BS[, kP] / BS[, k]; rem <- rP - rA
    pr <- strsplit(rest, "\\|")[[1]]
    a3 <- if (set == "contrasts" && pr[1] != "cortex_gm") 0.0125 else 0.05
    tibble::tibble(set = set, region_or_measure = pr[1], model = pr[2], contrast = pr[3],
                   base = est[[k]], A2 = est[[kA]], placebo = est[[kP]],
                   base_boot_lo = qci(BS[, k])[1], base_boot_hi = qci(BS[, k])[2],
                   ratio_A2 = est[[kA]] / est[[k]], ratio_A2_lo = qci(rA, a3)[1], ratio_A2_hi = qci(rA, a3)[2],
                   ratio_placebo = est[[kP]] / est[[k]], ratio_placebo_lo = qci(rP, a3)[1], ratio_placebo_hi = qci(rP, a3)[2],
                   removal_diff = est[[kP]] / est[[k]] - est[[kA]] / est[[k]], removal_lo = qci(rem, a3)[1],
                   removal_hi = qci(rem, a3)[2], ci_level = 1 - a3)
  }))
}
BO <- dplyr::bind_rows(ratio_rows(est_a, BA, "contrasts"), ratio_rows(est_b, BB, "coupling (background)"))

# rule (a): M0 per contrast x region, using the model CIs of base and A2
dec_a <- RA |> dplyr::filter(model %in% c("M0", "M1"), contrast %in% c("intero - extero", "match - intero")) |>
  dplyr::select(variant, roi, model, contrast, estimate, se, df, ci_lo, ci_hi, p) |>
  tidyr::pivot_wider(names_from = variant, values_from = c(estimate, se, df, ci_lo, ci_hi, p)) |>
  dplyr::left_join(BO |> dplyr::filter(set == "contrasts") |>
                     dplyr::select(roi = region_or_measure, model, contrast, ratio_A2, removal_lo, removal_hi, ci_level),
                   by = c("roi", "model", "contrast")) |>
  dplyr::mutate(
    lvl = ifelse(roi == "cortex_gm", .95, .9875),
    tq = qt(1 - (1 - lvl) / 2, df_base), base_lo = estimate_base - tq * se_base, base_hi = estimate_base + tq * se_base,
    tqa = qt(1 - (1 - lvl) / 2, df_A2), A2_lo = estimate_A2 - tqa * se_A2, A2_hi = estimate_A2 + tqa * se_A2,
    base_effect = (base_lo > 0) | (base_hi < 0),
    A2_same_dir = ifelse(estimate_base < 0, A2_hi < 0, A2_lo > 0),
    verdict = dplyr::case_when(!base_effect ~ "no base effect (estimates only)",
                               ratio_A2 >= .5 & A2_same_dir ~ "survives delayed breathing",
                               ratio_A2 < .5 & removal_lo > 0 ~ "accounted for by delayed breathing",
                               TRUE ~ "not separable")) |>
  dplyr::select(-tq, -tqa)

# rule (b): background M1, Intero - Extero, z_gs SAL-DMN and ECN-DMN
dec_b <- RB |> dplyr::filter(analysis == "background", contrast == "intero - extero", pair %in% KEYP) |>
  dplyr::select(variant, measure, pair, model, estimate, ci_lo, ci_hi, p) |>
  tidyr::pivot_wider(names_from = variant, values_from = c(estimate, ci_lo, ci_hi, p)) |>
  dplyr::mutate(ratio_A2 = estimate_A2 / estimate_base, ratio_placebo = estimate_A2pl / estimate_base,
                meets = ratio_A2 >= .5 & ci_lo_A2 > 0)
surv <- dec_b |> dplyr::filter(model == "M1", measure == "zgs")
cat("\nCoupling survives delayed breathing (logged rule):", all(surv$meets), "\n")

readr::write_csv(dplyr::bind_rows(RA |> dplyr::mutate(set = "contrasts"),
                                  RB |> dplyr::mutate(set = "coupling") |> dplyr::rename(roi = pair)) |>
                   dplyr::relocate(set), file.path(rd, "EXPLORATORY_LOC_AC_models.csv"))
readr::write_csv(dec_a, file.path(rd, "EXPLORATORY_LOC_AC_contrasts.csv"))
readr::write_csv(dec_b, file.path(rd, "EXPLORATORY_LOC_AC_coupling.csv"))
readr::write_csv(BO, file.path(rd, "EXPLORATORY_LOC_AC_boot.csv"))
print(dec_a |> dplyr::select(roi, model, contrast, estimate_base, base_lo, base_hi, estimate_A2, A2_lo, A2_hi, estimate_A2pl,
                             ratio_A2, removal_lo, removal_hi, verdict), n = 40)
print(dec_b, n = 20)
print(BO |> dplyr::filter(set != "contrasts") |> dplyr::select(region_or_measure, model, base, A2, placebo, ratio_A2, ratio_A2_lo,
                                                              ratio_A2_hi, ratio_placebo, removal_diff, removal_lo, removal_hi), n = 20)
