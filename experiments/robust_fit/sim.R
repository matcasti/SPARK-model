# ==============================================================================
# experiments/robust_fit/sim.R -- EXPERIMENTAL. The estimators on simulated recordings with known time constants (README.md).
#   Rscript experiments/robust_fit/sim.R dev|conf       100 / 200 recordings per situation, 2-3 min on 3 cores
#   Rscript experiments/robust_fit/sim.R wide           true tau_p far beyond the prior: does an estimator learn, or only shrink?
# ==============================================================================
phase <- c(commandArgs(TRUE), "dev")[1]
source("analysis/00_setup.R"); source("experiments/robust_fit/lib.R")
out <- "experiments/robust_fit/_out"; ensure_dir(out)
n_per_scenario <- if (phase == "dev") 100L else 200L
if (phase == "wide") SCENARIOS <- c("right wide", "breathing wide")

run_one <- function(scenario, i) {
  x <- simulate_scenario(scenario, id_seed(paste("robust_fit", phase, scenario, i), cfg$seed))
  series <- prepare_series(x$data$rr); fits <- fit_all(series, bagging = phase == "dev")
  if (phase == "dev") for (s in c(2, 8)) fits[[sprintf("blocks %g s", s)]] <- fit_blocks(series, s)

  tau <- tau_table(fits, series$priors)[, truth := x$ln_tau[tau]]
  rmse <- rbindlist(lapply(names(fits), function(name) {
    s <- states_at(series, fits[[name]]$z)
    data.table(estimator = name, x_p = sqrt(mean((s$X_p - x$data$x_p)^2)), x_s = sqrt(mean((s$X_s - x$data$x_s)^2)))
  }))
  list(tau = tau[, `:=`(scenario = scenario, i = i, w = fits$tempered$w)], rmse = rmse[, `:=`(scenario = scenario, i = i)])
}

file <- file.path(out, sprintf("sim_%s.rds", phase))
if (!file.exists(file)) {
  jobs <- CJ(scenario = SCENARIOS, i = seq_len(n_per_scenario))
  runs <- parallel::mcmapply(run_one, jobs$scenario, jobs$i, SIMPLIFY = FALSE, mc.cores = cfg$cores)
  failed <- vapply(runs, inherits, logical(1), "try-error"); if (any(failed)) print(runs[[which(failed)[1]]])
  runs <- runs[!failed]; log_msg("%d of %d recordings done", length(runs), nrow(jobs))
  saveRDS(list(tau = rbindlist(lapply(runs, `[[`, "tau")), rmse = rbindlist(lapply(runs, `[[`, "rmse"))), file)
}
S <- readRDS(file); options(width = 200)

# ---- 1. Point estimates ------------------------------------------------------------------------------------------
point <- unique(S$tau[, .(scenario, i, estimator, tau, error = abs(estimate - truth), bias = estimate - truth)])
cat(sprintf("\n[%s] Mean |ln error| (tau_p / tau_s)\n", phase))
print(dcast(point[, .(e = mean(error)), by = .(scenario, estimator, tau)][, .(v = sprintf("%.2f / %.2f", e[tau == "tau_p"], e[tau == "tau_s"])), by = .(scenario, estimator)],
            estimator ~ factor(scenario, SCENARIOS), value.var = "v"))
cat("\nChange of the mean error against production, all situations together (%, bootstrap 95% interval over recordings)\n")
record <- dcast(point[, .(error = mean(error)), by = .(scenario, i, estimator)], scenario + i ~ estimator, value.var = "error")
change <- function(d, name) 100 * (mean(d[[name]]) / mean(d$production) - 1)
others <- setdiff(names(record), c("scenario", "i", "production")); set.seed(cfg$seed)
draws <- replicate(1000, { d <- record[sample(.N, replace = TRUE)]; vapply(others, change, numeric(1), d = d) })
print(data.table(estimator = others, change = round(vapply(others, change, numeric(1), d = record), 1),
                 lower = round(apply(draws, 1, quantile, 0.025), 1), upper = round(apply(draws, 1, quantile, 0.975), 1),
                 worst_situation = round(vapply(others, function(e) max(record[, change(.SD, e), by = scenario]$V1), numeric(1)), 1)))
cat("\nMean bias of ln tau (tau_p / tau_s)\n")
print(dcast(point[, .(b = mean(bias)), by = .(scenario, estimator, tau)][, .(v = sprintf("%+.2f / %+.2f", b[tau == "tau_p"], b[tau == "tau_s"])), by = .(scenario, estimator)],
            estimator ~ factor(scenario, SCENARIOS), value.var = "v"))
cat("\nCorrelation of the estimate with the truth (tau_p / tau_s)\n")
known <- unique(S$tau[estimator != "prior", .(scenario, i, estimator, tau, estimate, truth)])
print(dcast(known[, .(r = cor(estimate, truth)), by = .(scenario, estimator, tau)][, .(v = sprintf("%.2f / %.2f", r[tau == "tau_p"], r[tau == "tau_s"])), by = .(scenario, estimator)],
            estimator ~ factor(scenario, SCENARIOS), value.var = "v"))

# ---- 2. States ----------------------------------------------------------------------------------------------------
cat("\nState RMSE relative to production (geometric mean, %; x_p / x_s)\n")
R <- merge(S$rmse, S$rmse[estimator == "production", .(scenario, i, p0 = x_p, s0 = x_s)], by = c("scenario", "i"))
gm <- function(a, b) 100 * (exp(mean(log(a / b))) - 1)
print(dcast(R[, .(v = sprintf("%+.1f / %+.1f", gm(x_p, p0), gm(x_s, s0))), by = .(scenario, estimator)], estimator ~ factor(scenario, SCENARIOS), value.var = "v"))

# ---- 3. Intervals ------------------------------------------------------------------------------------------------
cat("\nCoverage of the 95% intervals (tau_p / tau_s), and mean interval score (width + 40 x miss; lower is better)\n")
S$tau[, `:=`(covered = truth >= lower & truth <= upper, score = upper - lower + 40 * (pmax(lower - truth, 0) + pmax(truth - upper, 0)), width = upper - lower)]
C <- S$tau[, .(cover = mean(covered), score = mean(score), width = mean(width)), by = .(scenario, estimator, interval, tau)]
print(dcast(C[, .(v = sprintf("%.2f / %.2f", cover[tau == "tau_p"], cover[tau == "tau_s"])), by = .(scenario, estimator, interval)],
            estimator + interval ~ factor(scenario, SCENARIOS), value.var = "v"))
print(C[, .(miscalibration = round(mean(abs(cover - 0.95)), 3), score = round(mean(score), 2), width_p = round(mean(width[tau == "tau_p"]), 2),
            width_s = round(mean(width[tau == "tau_s"]), 2)), by = .(estimator, interval)][order(score)])
cat("\nTempering weight w, median by situation:\n"); print(unique(S$tau[, .(scenario, i, w)])[, .(w = round(median(w), 2)), by = scenario])
