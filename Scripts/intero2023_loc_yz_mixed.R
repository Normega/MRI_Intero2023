# intero2023_loc_yz_mixed.R -- EXPLORATORY LOC-Y and LOC-Z (Preregistration/localizer_deviations.md, 2026-12-10),
# logged and committed (e702d06) before any value was computed.
#
#   python Scripts/intero2023_loc_yz.py tables && Rscript Scripts/intero2023_loc_yz_mixed.R
#
# Inputs : $OUT/loc_c3/locyz/block_table.csv, epoch_table.csv (intero2023_loc_yz.py tables)
# Outputs: Analysis/results/EXPLORATORY_LOC_Y_{models,boot,carryover,epochs}.csv, EXPLORATORY_LOC_Z_{models,b0}.csv
# LOC-G M0 / M1 per variant, random effects fixed at (1 | subject) + (1 | run) (LOC-G's fallback end point).
# Participant-cluster bootstrap (2,000, seed 20261210, fixed random effects, as LOC-U): depth-slope ratios to the base
# model (A1, A2, A2 placebo), ratio_placebo - ratio_A2, late - early; LOC-Z slopes and |core| - |ring|.
# Cortical GM primary; CAREN masks secondary (Holm x3 on p; 98.33% bootstrap CIs in the decision rule).

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "lme4", "lmerTest", "parallel")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 220)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
rd <- file.path(dirname(here), "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
od <- file.path(out, "loc_c3", "locyz")
NB <- as.integer(Sys.getenv("LOCYZ_NB", "2000"))
NCORE <- as.integer(Sys.getenv("LOCYZ_NCORE", "20"))
CTRL <- lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
GM <- "cortex_gm"
CAREN <- c("caren_AInsL", "caren_AInsR", "caren_dACC")
LROIS <- c(GM, CAREN)
VARS <- c("base", "A1", "A2", "A2pl", "early", "late")
TISSUE <- c("vent_core", "vent_ring", "gm_prob")
BCELLS <- c("B0out", "B0in", "B6out", "B6in", "S6in")
EROIS <- c("cortex_gm", "caren_PIns", "caren_COper", "caren_SM", "caren_AInsL", "caren_AInsR", "caren_dACC", "ieat_ACCsphere")
EVARS <- c("base", "A1", "A2", "A2pl")

d0 <- readr::read_csv(file.path(od, "block_table.csv")) |>
  dplyr::mutate(subject = as.character(subject), run_id = paste(subject, run),
                condition = factor(condition, levels = c("extero", "intero", "match"))) |>
  dplyr::group_by(run_id) |>
  dplyr::mutate(c_fd = fd - mean(fd)) |>
  dplyr::ungroup()
e0 <- readr::read_csv(file.path(od, "epoch_table.csv")) |>
  dplyr::mutate(subject = as.character(subject), run_id = paste(subject, bids_entity),
                type = factor(type, levels = c("free", "paced")))
stopifnot(nrow(d0) == 338, nrow(e0) == 528)

M0F <- "condition"
M1F <- "condition + c_logdepth + c_lograte"
lmf <- function(f, d) suppressMessages(suppressWarnings(
  lmerTest::lmer(as.formula(paste("y ~", f, "+ (1 | subject) + (1 | run_id)")), data = d, REML = TRUE, control = CTRL)))
fxd <- function(f, d, term = "c_logdepth") unname(lme4::fixef(suppressMessages(suppressWarnings(
  lme4::lmer(as.formula(paste("y ~", f, "+ (1 | subject) + (1 | run_id)")), data = d, control = CTRL))))[term])

coef_rows <- function(m, ...) {
  s <- summary(m)$coefficients
  ci <- confint(m, method = "Wald", parm = "beta_")
  tibble::tibble(term = rownames(s), estimate = s[, "Estimate"], se = s[, "Std. Error"], df = s[, "df"],
                 t = s[, "t value"], p = s[, "Pr(>|t|)"], ci_lo = ci[rownames(s), 1], ci_hi = ci[rownames(s), 2], ...) |>
    dplyr::filter(term != "(Intercept)")
}

relabel <- function(by_s, ids) {
  dplyr::bind_rows(lapply(seq_along(ids), function(i) {
    x <- by_s[[ids[i]]]; x$subject <- paste0(x$subject, "#", i); x$run_id <- paste0(x$run_id, "#", i); x }))
}
qci <- function(x, a = .05) unname(quantile(x, c(a / 2, 1 - a / 2), na.rm = TRUE))
bp <- function(x) 2 * min(mean(x <= 0, na.rm = TRUE), mean(x >= 0, na.rm = TRUE))

# ============================================================== LOC-Y: models per variant
rows <- list()
for (v in VARS) for (roi in LROIS) {
  d <- d0; d$y <- d[[paste0(v, "__", roi)]]
  for (mn in c("M0", "M1")) {
    rows[[length(rows) + 1]] <- coef_rows(lmf(if (mn == "M0") M0F else M1F, d), dataset = "localizer", variant = v,
                                          roi = roi, model = mn, n_blocks = nrow(d), n_participants = dplyr::n_distinct(d$subject))
  }
}
for (v in EVARS) for (roi in EROIS) {
  d <- e0; d$y <- d[[paste0(v, "__", roi)]]
  for (mn in c("M0", "M1")) {
    rows[[length(rows) + 1]] <- coef_rows(lmf(if (mn == "M0") "type" else "type + c_logdepth + c_lograte", d),
                                          dataset = "breathing runs", variant = v, roi = roi, model = mn,
                                          n_blocks = nrow(d), n_participants = dplyr::n_distinct(d$subject))
  }
}
Rm <- dplyr::bind_rows(rows) |> dplyr::relocate(dataset, variant, roi, model)
Rm$p_holm3 <- NA_real_
for (v in VARS) {
  ix <- which(Rm$dataset == "localizer" & Rm$variant == v & Rm$model == "M1" & Rm$term == "c_logdepth" & Rm$roi %in% CAREN)
  Rm$p_holm3[ix] <- p.adjust(Rm$p[ix], method = "holm")
}

# carry-over: M1 + previous block's depth (blocks with one), base and late betas
co <- list()
dc <- d0 |> dplyr::filter(!is.na(prev_logdepth)) |>
  dplyr::group_by(run_id) |> dplyr::mutate(c_prev = prev_logdepth - mean(prev_logdepth)) |> dplyr::ungroup()
for (v in c("base", "late", "early")) for (roi in LROIS) {
  dc$y <- dc[[paste0(v, "__", roi)]]
  co[[length(co) + 1]] <- coef_rows(lmf(M1F, dc), variant = v, roi = roi, model = "M1 (blocks with a previous block)")
  co[[length(co) + 1]] <- coef_rows(lmf(paste(M1F, "+ c_prev"), dc), variant = v, roi = roi, model = "M1 + previous depth")
}
CO <- dplyr::bind_rows(co) |> dplyr::filter(term %in% c("c_logdepth", "c_lograte", "c_prev", "conditionintero")) |>
  dplyr::mutate(n_blocks = nrow(dc), n_participants = dplyr::n_distinct(dc$subject))

# ============================================================== LOC-Y bootstrap
by_s <- split(d0, d0$subject); ids <- names(by_s)
by_e <- split(e0, e0$subject); eids <- names(by_e)
set.seed(20261210)
draws <- lapply(seq_len(NB), function(k) sample(ids, length(ids), replace = TRUE))
edraws <- lapply(seq_len(NB), function(k) sample(eids, length(eids), replace = TRUE))

slopes_loc <- function(d) {
  r <- c()
  for (v in VARS) for (roi in LROIS) { d$y <- d[[paste0(v, "__", roi)]]; r[paste0(v, "__", roi)] <- fxd(M1F, d) }
  for (cell in BCELLS) for (roi in TISSUE) {
    d$y <- d[[paste0(cell, "__", roi)]]
    r[paste0(cell, "__", roi)] <- fxd(paste(M1F, "+ c_fd"), d)
  }
  for (roi in c("fp_csf", "fp_white_matter", "fp_global_signal")) {
    d$y <- d[[roi]]; r[paste0("B0M1__", roi)] <- fxd(M1F, d); r[paste0("B0M1fd__", roi)] <- fxd(paste(M1F, "+ c_fd"), d)
  }
  r
}
slopes_ep <- function(d) {
  r <- c()
  for (v in EVARS) for (roi in EROIS) { d$y <- d[[paste0(v, "__", roi)]]; r[paste0(v, "__", roi)] <- fxd("type + c_logdepth + c_lograte", d) }
  r
}
est_l <- slopes_loc(d0); est_e <- slopes_ep(e0)
BL <- do.call(rbind, parallel::mclapply(seq_len(NB), function(k) slopes_loc(relabel(by_s, draws[[k]])), mc.cores = NCORE))
BE <- do.call(rbind, parallel::mclapply(seq_len(NB), function(k) slopes_ep(relabel(by_e, edraws[[k]])), mc.cores = NCORE))
saveRDS(list(BL = BL, BE = BE, est_l = est_l, est_e = est_e), file.path(od, "boot_draws.rds"))

boot_rows <- list()
add <- function(dataset, roi, quantity, est, draws) {
  a3 <- .05 / 3
  boot_rows[[length(boot_rows) + 1]] <<- tibble::tibble(
    dataset = dataset, roi = roi, quantity = quantity, estimate = est, ci_lo = qci(draws)[1], ci_hi = qci(draws)[2],
    ci983_lo = qci(draws, a3)[1], ci983_hi = qci(draws, a3)[2], p_boot = bp(draws), n_draws = sum(is.finite(draws)))
}
for (roi in LROIS) {
  b <- function(v) BL[, paste0(v, "__", roi)]; e <- function(v) est_l[[paste0(v, "__", roi)]]
  add("localizer", roi, "depth slope, base", e("base"), b("base"))
  for (v in c("A1", "A2", "A2pl")) {
    add("localizer", roi, paste0("depth slope, ", v), e(v), b(v))
    add("localizer", roi, paste0("ratio ", v, " / base"), e(v) / e("base"), b(v) / b("base"))
  }
  add("localizer", roi, "ratio A2pl / base - ratio A2 / base (removal A2 - removal placebo)",
      e("A2pl") / e("base") - e("A2") / e("base"), b("A2pl") / b("base") - b("A2") / b("base"))
  add("localizer", roi, "depth slope, early (3-15 s)", e("early"), b("early"))
  add("localizer", roi, "depth slope, late (15 s-end)", e("late"), b("late"))
  add("localizer", roi, "late - early depth slope", e("late") - e("early"), b("late") - b("early"))
}
for (roi in EROIS) {
  b <- function(v) BE[, paste0(v, "__", roi)]; e <- function(v) est_e[[paste0(v, "__", roi)]]
  add("breathing runs", roi, "depth slope, base", e("base"), b("base"))
  for (v in c("A1", "A2", "A2pl")) {
    add("breathing runs", roi, paste0("depth slope, ", v), e(v), b(v))
    add("breathing runs", roi, paste0("ratio ", v, " / base"), e(v) / e("base"), b(v) / b("base"))
  }
  add("breathing runs", roi, "ratio A2pl / base - ratio A2 / base (removal A2 - removal placebo)",
      e("A2pl") / e("base") - e("A2") / e("base"), b("A2pl") / b("base") - b("A2") / b("base"))
}
BY <- dplyr::bind_rows(boot_rows)
BY$p_holm3_late_early <- NA_real_
ix <- which(BY$dataset == "localizer" & BY$quantity == "late - early depth slope" & BY$roi %in% CAREN)
BY$p_holm3_late_early[ix] <- p.adjust(BY$p_boot[ix], method = "holm")

# ============================================================== LOC-Z
boot_rows <- list()
zr <- list()
for (cell in BCELLS) for (roi in c(TISSUE, if (cell != "S6in") c(GM, CAREN))) {
  d <- d0; d$y <- d[[paste0(cell, "__", roi)]]
  zr[[length(zr) + 1]] <- coef_rows(lmf(paste(M1F, "+ c_fd"), d), cell = cell, roi = roi, model = "M1 + FD")
  zr[[length(zr) + 1]] <- coef_rows(lmf(M1F, d), cell = cell, roi = roi, model = "M1")
}
for (roi in c("fp_csf", "fp_white_matter", "fp_global_signal")) {
  d <- d0; d$y <- d[[roi]]
  zr[[length(zr) + 1]] <- coef_rows(lmf(M1F, d), cell = "B0 (fMRIPrep series)", roi = roi, model = "M1")
  zr[[length(zr) + 1]] <- coef_rows(lmf(paste(M1F, "+ c_fd"), d), cell = "B0 (fMRIPrep series)", roi = roi, model = "M1 + FD")
  zr[[length(zr) + 1]] <- coef_rows(lmf(M0F, d), cell = "B0 (fMRIPrep series)", roi = roi, model = "M0")
}
RZ <- dplyr::bind_rows(zr) |> dplyr::relocate(cell, roi, model) |> dplyr::mutate(n_blocks = nrow(d0))
for (cell in BCELLS) {
  for (roi in TISSUE) add("localizer", roi, paste0(cell, ": depth slope (M1 + FD)"), est_l[[paste0(cell, "__", roi)]],
                          BL[, paste0(cell, "__", roi)])
  co <- est_l[[paste0(cell, "__vent_core")]]; ri <- est_l[[paste0(cell, "__vent_ring")]]
  add("localizer", "vent_core vs vent_ring", paste0(cell, ": |core| - |ring| depth slope"), abs(co) - abs(ri),
      abs(BL[, paste0(cell, "__vent_core")]) - abs(BL[, paste0(cell, "__vent_ring")]))
}
for (roi in c("fp_csf", "fp_white_matter", "fp_global_signal")) {
  add("localizer", roi, "B0: depth slope (M1)", est_l[[paste0("B0M1__", roi)]], BL[, paste0("B0M1__", roi)])
  add("localizer", roi, "B0: depth slope (M1 + FD)", est_l[[paste0("B0M1fd__", roi)]], BL[, paste0("B0M1fd__", roi)])
}
BZ <- dplyr::bind_rows(boot_rows)

# ============================================================== write
readr::write_csv(Rm |> dplyr::filter(dataset == "localizer"), file.path(rd, "EXPLORATORY_LOC_Y_models.csv"))
readr::write_csv(BY |> dplyr::filter(dataset == "localizer"), file.path(rd, "EXPLORATORY_LOC_Y_boot.csv"))
readr::write_csv(CO, file.path(rd, "EXPLORATORY_LOC_Y_carryover.csv"))
readr::write_csv(dplyr::bind_rows(Rm |> dplyr::filter(dataset == "breathing runs") |> dplyr::mutate(table = "models"),
                                  BY |> dplyr::filter(dataset == "breathing runs") |> dplyr::mutate(table = "bootstrap")),
                 file.path(rd, "EXPLORATORY_LOC_Y_epochs.csv"))
readr::write_csv(RZ |> dplyr::filter(cell != "B0 (fMRIPrep series)"), file.path(rd, "EXPLORATORY_LOC_Z_models.csv"))
readr::write_csv(dplyr::bind_rows(RZ |> dplyr::filter(cell == "B0 (fMRIPrep series)") |> dplyr::mutate(table = "models"),
                                  BZ |> dplyr::mutate(table = "bootstrap")), file.path(rd, "EXPLORATORY_LOC_Z_b0.csv"))

sig <- function(x) dplyr::mutate(x, dplyr::across(where(is.numeric), ~ signif(.x, 3)))
cat("\n== LOC-Y models: depth slope (M1) and Intero - Extero ==\n")
print(as.data.frame(sig(Rm |> dplyr::filter(term %in% c("c_logdepth", "conditionintero", "typepaced"), model == "M1") |>
                          dplyr::select(dataset, variant, roi, term, estimate, ci_lo, ci_hi, p, p_holm3))), row.names = FALSE)
cat("\n== LOC-Y bootstrap ==\n"); print(as.data.frame(sig(BY |> dplyr::select(-n_draws))), row.names = FALSE)
cat("\n== carry-over ==\n"); print(as.data.frame(sig(CO |> dplyr::select(variant, roi, model, term, estimate, ci_lo, ci_hi, p))), row.names = FALSE)
cat("\n== LOC-Z ==\n")
print(as.data.frame(sig(RZ |> dplyr::filter(term %in% c("c_logdepth", "c_fd")) |>
                          dplyr::select(cell, roi, model, term, estimate, ci_lo, ci_hi, p))), row.names = FALSE)
print(as.data.frame(sig(BZ |> dplyr::select(-n_draws))), row.names = FALSE)
