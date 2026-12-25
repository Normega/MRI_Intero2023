# intero2023_explore_e37.R -- EXPLORATORY E37 (Preregistration/deviations.md, 2026-12-25): (a) breathing-BOLD link with
# rated arousal added; (b) arousal by pacer direction x noticing (behavior); (c) PetCO2 beyond depth and rate.
#
#   Rscript Scripts/intero2023_explore_e37.R   ->  Analysis/results/EXPLORATORY_E37_{arousal_bold,arousal_noticing,co2}.csv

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
rd <- file.path(dirname(here), "Analysis", "results"); dat <- file.path(dirname(here), "Data")
out <- Sys.getenv("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm")
ROIS <- c("cortex_gm", "caren_PIns", "caren_COper", "caren_SM", "caren_AInsL", "caren_AInsR", "caren_dACC", "ieat_ACCsphere")
CTRL <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5), calc.derivs = FALSE)
SEED <- 20261225; NB <- 2000
quiet <- function(x) suppressMessages(suppressWarnings(x))
coefs <- function(m) {
  s <- summary(m)$coefficients; q <- qt(.975, s[, "df"])
  tibble::tibble(term = rownames(s), estimate = s[, 1], se = s[, 2], df = s[, "df"], p = s[, 5],
                 ci_lo = s[, 1] - q * s[, 2], ci_hi = s[, 1] + q * s[, 2])
}
cen <- function(x, g) x - ave(x, g)
show <- function(x) print(as.data.frame(x |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
key <- c("subject", "bids_entity", "type", "epoch_index")
B <- readr::read_csv(file.path(dat, "breathing_trials.csv")) |>
  dplyr::mutate(type = ifelse(trial_type == "paced_breathing", "paced", "free"))
stopifnot(!anyDuplicated(B[key]))

# (a) Arousal and BOLD ---------
bt <- readr::read_csv(file.path(out, "e36", "epoch_betas.csv")) |> dplyr::select(-dof)
E <- readr::read_csv(file.path(out, "e36", "epoch_physio.csv")) |> dplyr::inner_join(bt, by = key) |>
  dplyr::filter(is.finite(c_sd), is.finite(c_rate)) |> dplyr::mutate(c_logdepth = c_sd, c_lograte = c_rate)
o21 <- readr::read_csv(file.path(out, "e23", "epoch_model_table.csv"))
sel <- c(key, "c_logdepth", "c_lograte", ROIS)
SETS <- list(T1 = dplyr::filter(E, set == "T1"), T2 = E, T0 = o21)
FORM <- list(M0 = "type", M0a = "type + arousal_c", M1 = "type + c_logdepth + c_lograte",
             M1a = "type + c_logdepth + c_lograte + arousal_c")
res <- list()
for (s in names(SETS)) {
  d0 <- SETS[[s]] |> dplyr::select(dplyr::all_of(sel)) |>
    dplyr::left_join(B |> dplyr::select(dplyr::all_of(key), arousal), by = key)
  cat(s, "epochs", nrow(d0), " without arousal", sum(is.na(d0$arousal)), "\n")
  d0 <- d0 |> dplyr::filter(!is.na(arousal)) |>
    dplyr::mutate(run_id = paste(subject, bids_entity), type = factor(type, levels = c("free", "paced")), arousal_c = cen(arousal, run_id))
  for (r in ROIS) {
    d <- d0; d$y <- d[[r]]
    for (m in names(FORM)) {
      fit <- quiet(lmerTest::lmer(as.formula(paste("y ~", FORM[[m]], "+ (1 | subject) + (1 | run_id)")), d, control = CTRL))
      res[[length(res) + 1]] <- coefs(fit) |> dplyr::mutate(set = s, roi = r, model = m, n_participants = dplyr::n_distinct(d$subject),
                                                            n_epochs = nrow(d), .before = 1)
    }
    if (s == "T1") {                                   # bootstrap of the change M1a - M1
      set.seed(SEED); ids <- unique(d$subject); L <- split(d, d$subject)
      bs <- replicate(NB, {
        z <- sample(ids, replace = TRUE)
        q <- dplyr::bind_rows(lapply(seq_along(z), function(i) { x <- L[[z[i]]]; x$subject <- paste0("b", i); x$run_id <- paste0("b", i, x$run_id); x }))
        f <- function(k) lme4::fixef(quiet(lme4::lmer(as.formula(paste("y ~", FORM[[k]], "+ (1 | subject) + (1 | run_id)")), q, control = CTRL)))
        (f("M1a")[c("c_logdepth", "c_lograte", "typepaced")] - f("M1")[c("c_logdepth", "c_lograte", "typepaced")])
      })
      ch <- dplyr::bind_rows(res) |> dplyr::filter(set == s, roi == r, term %in% rownames(bs)) |>
        dplyr::select(term, model, estimate) |> dplyr::filter(model %in% c("M1", "M1a")) |> tidyr::pivot_wider(names_from = model, values_from = estimate)
      ch <- ch[match(rownames(bs), ch$term), ]
      res[[length(res) + 1]] <- tibble::tibble(set = s, roi = r, model = "M1a - M1", n_participants = length(ids), n_epochs = nrow(d),
        term = ch$term, estimate = ch$M1a - ch$M1, ci_lo = apply(bs, 1, quantile, .025), ci_hi = apply(bs, 1, quantile, .975))
    }
  }
}
A <- dplyr::bind_rows(res)
readr::write_csv(A, file.path(rd, "EXPLORATORY_E37_arousal_bold.csv"))
show(A |> dplyr::filter(term != "(Intercept)", model %in% c("M1", "M1a", "M1a - M1"), set == "T1") |> dplyr::select(roi, term, model, estimate, ci_lo, ci_hi, p) |> dplyr::arrange(term, roi))
show(A |> dplyr::filter(term != "(Intercept)", model %in% c("M1", "M1a"), set != "T1", roi == "cortex_gm") |> dplyr::select(set, term, model, estimate, ci_lo, ci_hi, p, n_participants, n_epochs))

# (b) Arousal by direction x noticing ---------
P <- B |> dplyr::filter(type == "paced", !is.na(arousal)) |>
  dplyr::mutate(run_id = paste(subject, bids_entity), conf_c = cen(confidence, subject), arousal_n = arousal)
C <- P |> dplyr::filter(change_direction %in% c("Faster", "Slower")) |>
  dplyr::mutate(slower = ifelse(change_direction == "Slower", .5, -.5), step = ifelse(salience == "high", .5, -.5), logchange = log(change_amount))
nt <- function(d) dplyr::mutate(d, noticed = ifelse(sdt_class == "hit", .5, -.5))
HM <- nt(dplyr::filter(C, sdt_class %in% c("hit", "miss"))); ALL <- nt(C)
P <- P |> dplyr::mutate(changed = ifelse(change_direction == "No Change", -.5, .5), reported = ifelse(response == "No Change", -.5, .5))
RE <- "+ (1 | subject) + (1 | run_id)"
mods <- list(`primary: direction x noticed` = list(HM, "arousal ~ slower * noticed + step"),
             `wrong direction as not noticed` = list(ALL, "arousal ~ slower * noticed + step"),
             `signed log change` = list(HM, "arousal ~ logchange * noticed + step"),
             `confidence added` = list(HM, "arousal ~ slower * noticed + step + conf_c"),
             `changed x reported, all Paced` = list(P, "arousal ~ changed * reported"))
N <- dplyr::bind_rows(lapply(names(mods), function(k) {
  d <- mods[[k]][[1]]; m <- quiet(lmerTest::lmer(as.formula(paste(mods[[k]][[2]], RE)), d, control = CTRL))
  coefs(m) |> dplyr::mutate(model = k, n_participants = dplyr::n_distinct(d$subject), n_epochs = nrow(d), .before = 1)
}))
cells <- HM |> dplyr::mutate(a = arousal - ave(arousal, subject)) |> dplyr::group_by(change_direction, sdt_class) |>
  dplyr::summarise(estimate = mean(a), n_epochs = dplyr::n(), n_participants = dplyr::n_distinct(subject), .groups = "drop") |>
  dplyr::transmute(model = "cell mean (participant-centered)", n_participants, n_epochs, term = paste(change_direction, sdt_class), estimate)
N <- dplyr::bind_rows(N, cells)
readr::write_csv(N, file.path(rd, "EXPLORATORY_E37_arousal_noticing.csv"))
show(N |> dplyr::filter(term != "(Intercept)"))

# (c) PetCO2 beyond depth and rate ---------
G <- readr::read_csv(file.path(out, "loc_c3", "locu", "block_table.csv")) |>
  dplyr::left_join(readr::read_csv(file.path(out, "loc_c3", "locl", "betas_ours.csv")) |>
                     dplyr::select(subject, run, block_index, caren_PIns, caren_COper, caren_SM), by = c("subject", "run", "block_index")) |>
  dplyr::transmute(task = "localizer", subject, run_id = paste(subject, run), condition, depth = c_logdepth, rate = c_lograte,
                   co2 = petco2, co2_lag = petco2_lag12, dplyr::across(dplyr::any_of(ROIS)))
K <- o21 |> dplyr::transmute(task = "breathing runs", subject, run_id = paste(subject, bids_entity), condition = type,
                             depth = c_logdepth, rate = c_lograte, co2, dplyr::across(dplyr::all_of(ROIS)))
r2 <- function(y, X) { if (is.null(X)) return(0); f <- .lm.fit(X, y); 1 - sum(f$residuals^2) / sum(y^2) }
prepc <- function(d) {                                 # everything centered within run
  g <- d$run_id; k <- setdiff(sort(unique(d$condition)), sort(unique(d$condition))[1])
  list(C = sapply(k, function(z) cen(as.numeric(d$condition == z), g)), D = cbind(cen(d$depth, g), cen(d$rate, g)), O = cbind(cen(d$x, g)), g = g)
}
two <- function(d, y) { p <- prepc(d); y <- cen(y, p$g); f <- r2(y, cbind(p$C, p$D, p$O)); c(f - r2(y, cbind(p$C, p$D)), f - r2(y, cbind(p$C, p$O))) }
cres <- list()
for (cfg in list(list(G, "co2", "localizer, lag 0"), list(G, "co2_lag", "localizer, lag 12 s"), list(K, "co2", "breathing runs, lag 0"))) {
  d <- cfg[[1]]; d$x <- d[[cfg[[2]]]]; full <- d
  d <- d |> dplyr::filter(is.finite(x)) |> dplyr::group_by(run_id) |> dplyr::filter(dplyr::n() >= 3) |> dplyr::ungroup()
  ids <- unique(d$subject); L <- split(seq_len(nrow(d)), d$subject)
  cc <- function(z) { V <- sapply(list(depth = z$depth, rate = z$rate, RVT = z$depth + z$rate, CO2 = z$x), cen, g = z$run_id); m <- cor(V); m[upper.tri(m)] }
  lab <- c("depth-rate", "depth-RVT", "rate-RVT", "depth-CO2", "rate-CO2", "RVT-CO2")
  rs <- function() { z <- sample(ids, replace = TRUE); q <- d[unlist(L[z]), ]; q$run_id <- paste(rep(seq_along(z), lengths(L[z])), q$run_id); q }
  set.seed(SEED); bb <- replicate(NB, cc(rs()))
  cres[[length(cres) + 1]] <- tibble::tibble(set = cfg[[3]], kind = "correlation", roi = NA, term = lab, estimate = cc(d),
    ci_lo = apply(bb, 1, quantile, .025), ci_hi = apply(bb, 1, quantile, .975), perm_mean = NA, n_participants = length(ids), n = nrow(d))
  for (r in intersect(ROIS, names(d))) {
    set.seed(SEED); e <- two(d, d[[r]]); b <- replicate(NB, { q <- rs(); two(q, q[[r]]) })
    pm <- replicate(1000, { i <- ave(seq_len(nrow(d)), d$run_id, FUN = function(v) v[sample.int(length(v))])
      a <- d; a$x <- d$x[i]; e1 <- two(a, a[[r]])[1]; a <- d; a$depth <- d$depth[i]; a$rate <- d$rate[i]; c(e1, two(a, a[[r]])[2]) })
    cres[[length(cres) + 1]] <- tibble::tibble(set = cfg[[3]], kind = "added R2", roi = r,
      term = c("CO2 beyond condition, depth, rate", "depth and rate beyond condition, CO2"), estimate = e,
      ci_lo = apply(b, 1, quantile, .025), ci_hi = apply(b, 1, quantile, .975), perm_mean = rowMeans(pm),
      perm_p = (1 + rowSums(pm >= e)) / 1001, n_participants = length(ids), n = nrow(d))
  }
}
R <- dplyr::bind_rows(cres)
readr::write_csv(R, file.path(rd, "EXPLORATORY_E37_co2.csv"))
show(R)
