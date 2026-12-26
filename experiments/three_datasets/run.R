# ==============================================================================
# experiments/three_datasets/run.R -- EXPERIMENTAL. M4 (the fast version of `combined`) against M3 (production) in each dataset of the
# paper, with the rubric of `candidates` (README.md).
#   Rscript experiments/three_datasets/run.R                 the datasets of config.R that are in data/
#   Rscript experiments/three_datasets/run.R exercise prcp   only these
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/fast/lib.R"); source("experiments/candidates/measure.R"); source("experiments/candidates/rubric.R")
out <- "experiments/three_datasets/_out"; ensure_dir(out); options(width = 200)
MODELS <- c("production", "M4"); PARAMETERS <- c(5, 7)
RESAMPLES <- 2000

asked    <- commandArgs(trailingOnly = TRUE); if (!length(asked)) asked <- cfg$datasets
present  <- vapply(asked, function(d) length(list.files(cfg$paths[[d]], cfg$io$file_pattern)) > 0, logical(1))
datasets <- asked[present]
if (any(!present)) cat("Not in data/, skipped:", paste(asked[!present], collapse = ", "), "\n")

#' Both models for one RR series, with the seconds of each one.
fit_both <- function(rr) {
  m3 <- system.time({ series <- prepare_series(rr); map <- fit_map(series); production <- fit_from_z(map$z, map$cov$laplace, map$P) })
  m4 <- system.time(M4 <- fit_fast(rr))
  structure(list(production = production, M4 = M4), seconds = c(production = m3[["elapsed"]], M4 = m4[["elapsed"]]))
}

# ---- Runs ------------------------------------------------------------------------------------------------------------------------
# Simulated: the confirmation recordings of `variants`. They have known states, and are the same for the three datasets.
jobs <- CJ(i = 61:100, case = CASES, sorted = FALSE)
run_jobs(nrow(jobs), function(k) score_simulated(jobs$case[k], jobs$i[k], fit_both), file.path(out, "simulated.rds"))

# Exercise: only the recordings that were not used to develop M4. PRCP and Fantasia: all of them, never used for M4.
INTERVALS <- FALSE
for (dataset in datasets) {
  rr <- load_dataset(dataset, cfg)$rr
  if (dataset == "exercise") rr <- rr[setdiff(names(rr), with_seed(cfg$seed, sample(names(rr), 120)))]
  run_jobs(length(rr), function(k) score_real(names(rr)[k], rr[[k]], dataset, fit_both), file.path(out, paste0(dataset, ".rds")))
}

# ---- The rubric, dataset by dataset --------------------------------------------------------------------------------------------------
SIM <- readRDS(file.path(out, "simulated.rds")); S <- prepare_sim(SIM$scores); simulated <- measure_sim(S)
REAL_ITEMS <- setdiff(names(measure_real(readRDS(file.path(out, paste0(datasets[1], ".rds")))$scores)), "model")

#' Points of both models. An item that a dataset cannot give (exercise, outside the exercise dataset) has no weight.
score_dataset <- function(R, seconds) {
  value  <- as.matrix(cbind(simulated, measure_real(R)[, -"model"], parameters = PARAMETERS, time = log(seconds))[, RUBRIC$item, with = FALSE])
  points <- to_points(value); weight <- RUBRIC$weight * is.finite(points[2, ]); points[!is.finite(points)] <- 0
  part   <- function(keep) total(points, weight * keep)[["M4"]]
  real   <- RUBRIC$item %in% REAL_ITEMS
  list(value = value, points = points, total = part(TRUE), real = part(real), simulated = part(!real))
}

results <- lapply(setNames(datasets, datasets), function(dataset) {
  x <- readRDS(file.path(out, paste0(dataset, ".rds"))); R <- x$scores; seconds <- colMeans(x$seconds[, MODELS, with = FALSE]); setkey(R, id)
  resampled <- with_seed(cfg$seed, replicate(RESAMPLES, unlist(score_dataset(R[J(sample(unique(id), replace = TRUE)), allow.cartesian = TRUE], seconds)[c("total", "real")])))
  limits    <- apply(resampled, 1, quantile, c(0.025, 0.975), na.rm = TRUE)
  wide      <- dcast(R, id ~ model, value.var = c("unseen_last", "unseen_first", "sd_p", "sd_s", "tau_p_full", "tau_s_full"))
  gain      <- wide[, (unseen_last_M4 + unseen_first_M4 - unseen_last_production - unseen_first_production) / 2]
  scored    <- score_dataset(R, seconds)
  list(scored = scored, summary = data.table(
    dataset, recordings = uniqueN(R$id), M4_total = scored$total, total_low = limits[1, "total"], total_high = limits[2, "total"],
    M4_real = scored$real, real_low = limits[1, "real"], real_high = limits[2, "real"], M4_simulated = scored$simulated,
    predicts_better = mean(gain > 0), gain_nats = median(gain), oscillator = mean(R[model == "M4", opened]),
    ratio_sd_p = wide[, median(sd_p_M4 / sd_p_production)], ratio_sd_s = wide[, median(sd_s_M4 / sd_s_production)],
    ratio_tau_p = wide[, exp(median(tau_p_full_M4 - tau_p_full_production))], ratio_tau_s = wide[, exp(median(tau_s_full_M4 - tau_s_full_production))],
    ms_production = 1000 * seconds[["production"]], ms_M4 = 1000 * seconds[["M4"]]))
})

items <- function(what, model) sapply(results, function(r) r$scored[[what]][match(model, MODELS), ])
cat("\nMeasured values, M3\n"); print(round(items("value", "production"), 3))
cat("\nMeasured values, M4\n"); print(round(items("value", "M4"), 3))
cat("\nPoints of M4 (M3 has 5 in every item)\n"); print(round(items("points", "M4"), 2))
summary <- rbindlist(lapply(results, `[[`, "summary"))
cat("\nSummary: points of M4 out of 100, M3 has 50\n"); print(t(summary[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)]))
fwrite(summary, file.path(out, "summary.csv"))
