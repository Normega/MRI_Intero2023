# intero2023_explore_e22.R -- EXPLORATORY E22 (Preregistration/deviations.md, 2026-12-01). Behaviour only.
# Individual free-epoch breath-change sensitivity: do participants differ in how closely the free-epoch report
# follows the measured paced -> free transition (E14 F1), and is the participant slope a usable index?
#
#   Rscript Scripts/intero2023_explore_e22.R
#
# Inputs : as E14 (Data/breathing_trials.csv, Data/resp_epochs.csv, ../sourcedata/physio/cache/<sub>_resp.rds);
#          Analysis/results/EXPLORATORY_LOC_response_summary_participants.csv (adhere_r).
# Outputs: Analysis/results/EXPLORATORY_E22_models.csv; per-participant index (if the gate passes) in
#          $OUT/e22/participants.csv (outside the repo).
# The free-epoch sample is E14's, rebuilt with E14's code (asserted: 371 epochs, 36 participants).

# Set Up ---------
## Load libraries ---------
packages <- c("tidyverse", "ordinal", "lme4")
new_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(new_packages)) install.packages(new_packages)
options(readr.show_col_types = FALSE, width = 160)
for (thispack in packages) {
  suppressPackageStartupMessages(library(thispack, character.only = TRUE, quietly = TRUE, verbose = FALSE))
}

args_all <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args_all[grep("--file=", args_all)])))
repo <- dirname(here)
cache <- file.path(dirname(repo), "sourcedata", "physio", "cache")
rd <- file.path(repo, "Analysis", "results")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
od <- file.path(out, "e22"); dir.create(od, showWarnings = FALSE, recursive = TRUE)
STALE_CACHE <- "sub-070"
LV <- c("Faster", "No Change", "Slower")
fit_clmm <- function(f, d) ordinal::clmm(f, data = d, link = "probit", Hess = TRUE)

# Data (E14's construction) ---------
key <- c("subject", "bids_entity", "trial_type", "epoch_index")
b <- readr::read_csv(file.path(repo, "Data", "breathing_trials.csv"), na = c("NA", "n/a", ""))
r <- readr::read_csv(file.path(repo, "Data", "resp_epochs.csv"), na = c("NA", "n/a", ""))
m <- dplyr::inner_join(r |> dplyr::select(-response, -sdt_class),
                       b |> dplyr::select(dplyr::all_of(key), change_amount, confidence, response), by = key)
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
      subject = s, bids_entity = ev$bids_entity[k], trial_type = ev$trial_type[k], epoch_index = ev$epoch_index[k],
      n_cont = nrow(bb), log_med = if (nrow(bb)) log(median(bb$duration)) else NA_real_,
      log_last2 = if (nrow(bb) >= 2) mean(log(tail(bb$duration, 2))) else NA_real_)
  }
}
bc <- dplyr::bind_rows(rows)
pz <- m |> dplyr::filter(trial_type == "paced_breathing") |>
  dplyr::select(subject, bids_entity, epoch_index, p_measured = measured, cue = change_amount,
                p_direction = change_direction) |>
  dplyr::mutate(cue = log(cue))
fr <- m |> dplyr::filter(trial_type == "free_breathing", measured %in% TRUE, !is.na(response), subject != STALE_CACHE) |>
  dplyr::left_join(pz, by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::left_join(bc |> dplyr::filter(trial_type == "free_breathing") |>
                     dplyr::select(subject, bids_entity, epoch_index, f_n = n_cont, log_med),
                   by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::left_join(bc |> dplyr::filter(trial_type == "paced_breathing") |>
                     dplyr::select(subject, bids_entity, epoch_index, p_n = n_cont, log_last2),
                   by = c("subject", "bids_entity", "epoch_index")) |>
  dplyr::filter(p_measured %in% TRUE, f_n >= 2, p_n >= 2) |>
  dplyr::mutate(trans = log_med - log_last2, resp = factor(response, levels = LV, ordered = TRUE),
                sresp = c(Faster = -1, `No Change` = 0, Slower = 1)[response], subject = factor(subject))
stopifnot(nrow(fr) == 371, dplyr::n_distinct(fr$subject) == 36)

# Models ---------
res <- list()
r0 <- fit_clmm(resp ~ trans + cue + (1 | subject), fr)
r1 <- tryCatch(fit_clmm(resp ~ trans + cue + (1 + trans | subject), fr), error = function(e) NULL)
r1_form <- "correlated"
if (is.null(r1)) {
  r1 <- fit_clmm(resp ~ trans + cue + (1 | subject) + (0 + trans | subject), fr); r1_form <- "uncorrelated"
}
lr <- 2 * (as.numeric(logLik(r1)) - as.numeric(logLik(r0)))
dfl <- if (r1_form == "correlated") 2 else 1
p_lr <- pchisq(lr, dfl, lower.tail = FALSE) / 2
vc <- ordinal::VarCorr(r1)
sd_slope <- if (r1_form == "correlated") sqrt(vc$subject["trans", "trans"]) else sqrt(vc[[2]][1, 1])
cs <- coef(summary(r1))
res[[1]] <- tibble::tibble(part = "R1", term = c("trans", "cue"), estimate = cs[c("trans", "cue"), 1],
                           se = cs[c("trans", "cue"), 2], p = cs[c("trans", "cue"), 4], n_epochs = nrow(fr),
                           n_participants = dplyr::n_distinct(fr$subject), random_form = r1_form)
res[[2]] <- tibble::tibble(part = "gate", term = "random trans slope", estimate = sd_slope, lr_chisq = lr, df = dfl,
                           p = p_lr, gate_pass = p_lr < .05, random_form = r1_form)
cs0 <- coef(summary(r0))
res[[3]] <- tibble::tibble(part = "R0", term = c("trans", "cue"), estimate = cs0[c("trans", "cue"), 1],
                           se = cs0[c("trans", "cue"), 2], p = cs0[c("trans", "cue"), 4])

# Index and reliability ---------
re <- ordinal::ranef(r1)$subject
slope_col <- if ("trans" %in% names(re)) "trans" else names(re)[ncol(re)]
idx <- tibble::tibble(subject = rownames(re), e22_index = cs["trans", 1] + re[[slope_col]])
half <- fr |> dplyr::arrange(subject, bids_entity, epoch_index) |> dplyr::group_by(subject) |>
  dplyr::mutate(tres = resid(lm(trans ~ cue)), h = ifelse(dplyr::row_number() %% 2 == 1, "odd", "even")) |>
  dplyr::group_by(subject, h) |>
  dplyr::summarise(rho = if (dplyr::n() >= 3 && sd(sresp) > 0 && sd(tres) > 0)
                     suppressWarnings(cor(sresp, tres, method = "spearman")) else NA_real_, .groups = "drop") |>
  tidyr::pivot_wider(names_from = h, values_from = rho) |> dplyr::filter(!is.na(odd), !is.na(even))
rh <- cor(half$odd, half$even)
res[[4]] <- tibble::tibble(part = "reliability", term = "odd/even split, Spearman-Brown", estimate = 2 * rh / (1 + rh),
                           r_half = rh, n_participants = nrow(half))

# Secondary ---------
fd <- fr |> dplyr::filter(response != "No Change") |> dplyr::mutate(y = as.integer(response == "Slower"),
                                                                     subject = droplevels(subject))
g1 <- suppressWarnings(lme4::glmer(y ~ trans + cue + (1 + trans | subject), data = fd, family = binomial("probit"),
                                   control = lme4::glmerControl(optimizer = "bobyqa")))
g0 <- suppressWarnings(lme4::glmer(y ~ trans + cue + (1 | subject), data = fd, family = binomial("probit"),
                                   control = lme4::glmerControl(optimizer = "bobyqa")))
lg <- 2 * (as.numeric(logLik(g1)) - as.numeric(logLik(g0)))
cg <- summary(g1)$coefficients
res[[5]] <- tibble::tibble(part = "secondary: directional reports (glmer probit)", term = c("trans", "cue", "random trans slope SD"),
                           estimate = c(cg["trans", 1], cg["cue", 1], attr(lme4::VarCorr(g1)$subject, "stddev")[["trans"]]),
                           se = c(cg["trans", 2], cg["cue", 2], NA), p = c(cg["trans", 4], cg["cue", 4],
                                                                        pchisq(lg, 2, lower.tail = FALSE) / 2),
                           n_epochs = nrow(fd), n_participants = dplyr::n_distinct(fd$subject),
                           singular = lme4::isSingular(g1))
fn <- fr |> dplyr::filter(p_direction == "No Change") |> dplyr::mutate(subject = droplevels(subject))
rn <- tryCatch(fit_clmm(resp ~ trans + cue + (1 + trans | subject), fn), error = function(e) NULL)
if (!is.null(rn)) {
  cn <- coef(summary(rn))
  res[[6]] <- tibble::tibble(part = "secondary: after No Change paced epochs (R1)", term = "trans",
                             estimate = cn["trans", 1], se = cn["trans", 2], p = cn["trans", 4],
                             n_epochs = nrow(fn), n_participants = dplyr::n_distinct(fn$subject))
} else {
  res[[6]] <- tibble::tibble(part = "secondary: after No Change paced epochs (R1)", term = "did not converge",
                             n_epochs = nrow(fn))
}

# Relations ---------
conf <- b |> dplyr::filter(trial_type == "paced_breathing", !is.na(confidence)) |>
  dplyr::group_by(subject) |> dplyr::summarise(mean_paced_confidence = mean(confidence))
S <- readr::read_csv(file.path(rd, "EXPLORATORY_LOC_response_summary_participants.csv")) |>
  dplyr::select(subject, breathingrun_adhere_r)
ix <- idx |> dplyr::left_join(conf, by = "subject") |> dplyr::left_join(S, by = "subject")
for (v in c("mean_paced_confidence", "breathingrun_adhere_r")) {
  d <- ix |> dplyr::filter(!is.na(.data[[v]]))
  ct <- suppressWarnings(cor.test(d$e22_index, d[[v]], method = "spearman"))
  res[[length(res) + 1]] <- tibble::tibble(part = "relation (Spearman)", term = paste("E22 index x", v),
                                           estimate = unname(ct$estimate), p = ct$p.value, n_participants = nrow(d))
}
R <- dplyr::bind_rows(res)
readr::write_csv(R, file.path(rd, "EXPLORATORY_E22_models.csv"))
print(as.data.frame(R), digits = 3)
if (p_lr < .05) {
  readr::write_csv(idx, file.path(od, "participants.csv"))
  cat("gate passed: index written\n")
} else {
  if (file.exists(file.path(od, "participants.csv"))) file.remove(file.path(od, "participants.csv"))
  cat("gate failed: no participant index; cross-task test not run\n")
}
