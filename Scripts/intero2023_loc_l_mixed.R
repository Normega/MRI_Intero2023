# intero2023_loc_l_mixed.R -- EXPLORATORY LOC-L (Preregistration/localizer_deviations.md, 2026-12-01):
# (1) pooled Intero - Extero in interoceptive cortex (CAREN PIns, COper, SM) at equal breathing;
# (2) block-level network coupling and (3) within-block network SD at equal breathing, ours and 2023.
#
#   Rscript Scripts/intero2023_loc_l_mixed.R
#
# Inputs : $OUT/loc_c3/locl/{betas,fc}_{ours,2023}.csv (intero2023_loc_l.py); LOC-G and LOC-I block tables.
# Outputs: Analysis/results/EXPLORATORY_LOC_L_{interocortex,coupling,fluctuation}.csv
# Random effects fixed at (1 | subject) + (1 | run). Reference = Extero. lme4 REML, Satterthwaite df.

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
ld <- file.path(out, "loc_c3", "locl")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
lev <- c("extero", "intero", "match")
DELTA <- 0.05      # non-superiority bound (% signal change), logged
TAU <- 0.10        # half-normal prior SD for BF0+, logged
fitm <- function(f, d) suppressMessages(suppressWarnings(
  lmerTest::lmer(as.formula(paste("y ~", f, "+ (1 | subject) + (1 | run_id)")), data = d, REML = TRUE, control = CTRL)))
cont <- function(m, v, nm) {
  cf <- names(lme4::fixef(m)); L <- setNames(rep(0, length(cf)), cf); L[names(v)] <- v
  ct <- lmerTest::contest1D(m, L, confint = TRUE, level = 0.95)
  tibble::tibble(contrast = nm, estimate = ct$Estimate, se = ct$`Std. Error`, df = ct$df, t = ct$`t value`,
                 p = ct$`Pr(>|t|)`, ci_lo = ct$lower, ci_hi = ct$upper, singular = lme4::isSingular(m))
}
three <- function(m) dplyr::bind_rows(
  cont(m, c(conditionintero = 1), "intero - extero"),
  cont(m, c(conditionmatch = 1, conditionintero = -1), "match - intero"),
  cont(m, c(conditionmatch = 1), "match - extero"))
coefrows <- function(m, pat) {
  s <- summary(m)$coefficients; k <- grepl(pat, rownames(s))
  tibble::tibble(contrast = rownames(s)[k], estimate = s[k, "Estimate"], se = s[k, "Std. Error"], df = s[k, "df"],
                 t = s[k, "t value"], p = s[k, "Pr(>|t|)"], singular = lme4::isSingular(m))
}

G <- readr::read_csv(file.path(out, "loc_c3", "block_physio", "block_model_table.csv")) |>
  dplyr::select(subject, run, block_index, condition, c_logdepth, c_lograte)
I <- readr::read_csv(file.path(out, "farb2023", "block", "block_model_table.csv")) |>
  dplyr::filter(variant == "base", condition %in% lev, n_vol >= 12) |>
  dplyr::select(subject, ses, run, run_id, cond2023, rep, condition, c_logdepth, c_lograte)

# (1) interoceptive cortex, pooled ---------
ROIS <- c("caren_PIns", "caren_COper", "caren_SM")
bo <- readr::read_csv(file.path(ld, "betas_ours.csv")) |> dplyr::select(subject, run, block_index, dplyr::all_of(ROIS))
b3 <- readr::read_csv(file.path(ld, "betas_2023.csv")) |> dplyr::rename(subject = pid) |>
  dplyr::select(subject, ses, run, cond2023, rep, dplyr::all_of(ROIS))
og <- G |> dplyr::inner_join(bo, by = c("subject", "run", "block_index"))
i3 <- I |> dplyr::inner_join(b3, by = c("subject", "ses", "run", "cond2023", "rep"))
stopifnot(nrow(og) == nrow(G), nrow(i3) == nrow(I))
P <- dplyr::bind_rows(
  og |> dplyr::transmute(dataset = "ours", subject = paste0("o_", subject), run_id = paste0("o_", subject, "_", run),
                         condition, c_logdepth, c_lograte, dplyr::across(dplyr::all_of(ROIS))),
  i3 |> dplyr::transmute(dataset = "2023", subject = paste0("f_", subject), run_id = paste0("f_", run_id),
                         condition, c_logdepth, c_lograte, dplyr::across(dplyr::all_of(ROIS)))) |>
  dplyr::mutate(dataset = factor(dataset, levels = c("ours", "2023")), subject = factor(subject),
                run_id = factor(run_id), condition = factor(condition, levels = lev))
bfplus <- function(est, se, tau) {
  v <- se^2 + tau^2; mu <- est * tau^2 / v; s <- sqrt(se^2 * tau^2 / v)
  dnorm(est, 0, se) / (2 * dnorm(est, 0, sqrt(v)) * pnorm(mu / s))
}
res1 <- list()
for (roi in ROIS) {
  d <- P |> dplyr::mutate(y = .data[[roi]])
  m0 <- fitm("dataset + condition", d)
  m1 <- fitm("dataset + condition + dataset:c_logdepth + dataset:c_lograte", d)
  mh <- fitm("dataset * condition + dataset:c_logdepth + dataset:c_lograte", d)
  e1 <- cont(m1, c(conditionintero = 1), "intero - extero")
  q90 <- qt(.95, e1$df)
  res1[[length(res1) + 1]] <- dplyr::bind_rows(
    three(m0) |> dplyr::mutate(model = "P0", dataset = "pooled"),
    e1 |> dplyr::mutate(model = "P1", dataset = "pooled", ci90_lo = estimate - q90 * se, ci90_hi = estimate + q90 * se,
                        delta = DELTA, p_nonsup = pt((estimate - DELTA) / se, df),
                        p_positive = pt(estimate / se, df, lower.tail = FALSE), bf0plus = bfplus(estimate, se, TAU)),
    three(m1)[-1, ] |> dplyr::mutate(model = "P1", dataset = "pooled"),
    cont(mh, c(`dataset2023:conditionintero` = 1), "heterogeneity: (2023 - ours) x (intero - extero)") |>
      dplyr::mutate(model = "P1h", dataset = "pooled"),
    coefrows(m1, "c_log") |> dplyr::mutate(model = "P1", dataset = "pooled"))
  for (ds in c("ours", "2023")) {
    dd <- d |> dplyr::filter(dataset == ds) |> droplevels()
    res1[[length(res1) + 1]] <- dplyr::bind_rows(
      three(fitm("condition", dd)) |> dplyr::mutate(model = "M0"),
      three(fitm("condition + c_logdepth + c_lograte", dd)) |> dplyr::mutate(model = "M1")) |>
      dplyr::mutate(dataset = ds)
  }
  res1 <- lapply(res1, function(x) if (!"roi" %in% names(x)) dplyr::mutate(x, roi = roi, .before = 1) else x)
}
R1 <- dplyr::bind_rows(res1) |>
  dplyr::left_join(P |> dplyr::group_by(dataset = as.character(dataset)) |>
                     dplyr::summarise(n_participants = dplyr::n_distinct(subject), n_blocks = dplyr::n()) |>
                     dplyr::bind_rows(tibble::tibble(dataset = "pooled", n_participants = dplyr::n_distinct(P$subject),
                                                     n_blocks = nrow(P))), by = "dataset")
ix <- which(!is.na(R1$p_nonsup))
R1$p_nonsup_holm3 <- NA_real_; R1$p_nonsup_holm3[ix] <- p.adjust(R1$p_nonsup[ix], method = "holm")
R1$p_positive_holm3 <- NA_real_; R1$p_positive_holm3[ix] <- p.adjust(R1$p_positive[ix], method = "holm")
readr::write_csv(R1, file.path(rd, "EXPLORATORY_LOC_L_interocortex.csv"))
print(as.data.frame(R1 |> dplyr::filter(grepl("extero|intero", contrast)) |>
                      dplyr::select(roi, dataset, model, contrast, estimate, ci_lo, ci_hi, p, ci90_hi, p_nonsup_holm3,
                                    p_positive_holm3, bf0plus, n_blocks) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)

# (2) coupling and (3) fluctuation ---------
fo <- readr::read_csv(file.path(ld, "fc_ours.csv"))
f3 <- readr::read_csv(file.path(ld, "fc_2023.csv"))
D <- list(
  ours = G |> dplyr::inner_join(fo, by = c("subject", "run", "block_index")) |>
    dplyr::mutate(run_id = paste(subject, run)),
  `2023` = I |> dplyr::inner_join(f3, by = c("subject", "ses", "run", "cond2023", "rep")))
PAIRS <- sub("^z_", "", grep("^z_", names(fo), value = TRUE))
NETS <- sub("^logsd_", "", grep("^logsd_", names(fo), value = TRUE))
res2 <- list(); res3 <- list(); nb <- list()
for (ds in names(D)) {
  dd <- D[[ds]] |> dplyr::mutate(subject = factor(subject), run_id = factor(run_id),
                                 condition = factor(condition, levels = lev))
  dd$`z_mean10` <- rowMeans(dd[, paste0("z_", PAIRS)]); dd$`zgs_mean10` <- rowMeans(dd[, paste0("zgs_", PAIRS)])
  for (an in c("background", "total")) {
    da <- dd |> dplyr::filter(analysis == an)
    nb[[length(nb) + 1]] <- da |> dplyr::count(condition) |> dplyr::mutate(dataset = ds, analysis = an,
                                                                         n_participants = dplyr::n_distinct(da$subject))
    for (ms in c("z", "zgs")) for (pr in c(PAIRS, "mean10")) {
      d <- da |> dplyr::mutate(y = .data[[paste0(ms, "_", pr)]])
      mx <- fitm("condition * c_logdepth + c_lograte", d)
      res2[[length(res2) + 1]] <- dplyr::bind_rows(
        three(fitm("condition", d)) |> dplyr::mutate(model = "M0"),
        three(fitm("condition + c_logdepth + c_lograte", d)) |> dplyr::mutate(model = "M1"),
        coefrows(mx, "c_logdepth") |>
          dplyr::mutate(contrast = dplyr::recode(contrast, c_logdepth = "depth slope within extero"), model = "MX")) |>
        dplyr::mutate(dataset = ds, analysis = an, measure = ms, pair = pr, n_participants = dplyr::n_distinct(d$subject),
                      n_blocks = nrow(d), .before = 1)
    }
    for (nn in NETS) {
      d <- da |> dplyr::mutate(y = .data[[paste0("logsd_", nn)]])
      res3[[length(res3) + 1]] <- dplyr::bind_rows(
        three(fitm("condition", d)) |> dplyr::mutate(model = "M0"),
        three(fitm("condition + c_logdepth + c_lograte", d)) |> dplyr::mutate(model = "M1")) |>
        dplyr::mutate(dataset = ds, analysis = an, network = nn, n_participants = dplyr::n_distinct(d$subject),
                      n_blocks = nrow(d), .before = 1)
    }
  }
}
R2 <- dplyr::bind_rows(res2) |>
  dplyr::group_by(dataset, analysis, measure, model, contrast) |>
  dplyr::mutate(p_fdr10 = { q <- rep(NA_real_, dplyr::n()); k <- pair != "mean10"; q[k] <- p.adjust(p[k], "BH"); q }) |>
  dplyr::ungroup() |>
  dplyr::mutate(primary = analysis == "background" & measure == "z" & pair == "SAL-DMN" & model == "M1" &
                  contrast == "intero - extero")
readr::write_csv(R2, file.path(rd, "EXPLORATORY_LOC_L_coupling.csv"))
R3 <- dplyr::bind_rows(res3) |>
  dplyr::group_by(dataset, analysis, model, contrast) |>
  dplyr::mutate(p_fdr5 = p.adjust(p, "BH")) |> dplyr::ungroup()
readr::write_csv(R3, file.path(rd, "EXPLORATORY_LOC_L_fluctuation.csv"))
print(as.data.frame(dplyr::bind_rows(nb)), row.names = FALSE)
print(as.data.frame(R2 |> dplyr::filter(analysis == "background", model %in% c("M0", "M1"), contrast == "intero - extero") |>
                      dplyr::select(dataset, measure, model, pair, estimate, ci_lo, ci_hi, p, p_fdr10, singular) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
print(as.data.frame(R2 |> dplyr::filter(analysis == "background", model == "MX", pair %in% c("SAL-DMN", "mean10")) |>
                      dplyr::select(dataset, measure, pair, contrast, estimate, p) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
print(as.data.frame(R3 |> dplyr::filter(model == "M1", contrast == "intero - extero") |>
                      dplyr::select(dataset, analysis, network, estimate, ci_lo, ci_hi, p, p_fdr5) |>
                      dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
