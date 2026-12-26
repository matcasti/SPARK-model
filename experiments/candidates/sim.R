# ==============================================================================
# experiments/candidates/sim.R -- EXPERIMENTAL. Production and the ten candidates on simulated recordings with known states (README.md).
#   Rscript experiments/candidates/sim.R [recordings per case, default 100]
# Stationary cases last 1200 s and are analysed as two halves of 600 s, so that they also give a test-retest comparison.
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/candidates/lib.R")
out <- "experiments/candidates/_out"; ensure_dir(out)
n_per_case <- as.integer(c(commandArgs(TRUE), 100L)[1])

score_window <- function(data, ln_tau) {
  fits <- fit_models(data$rr); seconds <- attr(fits, "seconds")
  centred_rmse <- function(estimate, truth) { e <- estimate - truth; sqrt(mean((e - mean(e))^2)) }
  inside <- function(estimate, variance, truth) mean(abs(estimate - truth) <= 1.96 * sqrt(variance))
  scores <- rbindlist(lapply(fits, function(fit) {
    p <- predict_beats(fit); used <- p$gate < fit$series$control$lik_gate_max
    data.table(rmse_p = centred_rmse(p$x_p, data$x_p), rmse_s = centred_rmse(p$x_s, data$x_s),
               inside_p = inside(p$x_p, p$v_p, data$x_p), inside_s = inside(p$x_s, p$v_s, data$x_s), logdens = mean(p$logdens[used]),
               tau_p = fit$ln_tau[1], tau_s = fit$ln_tau[2], lower_p = fit$lower[1], upper_p = fit$upper[1], lower_s = fit$lower[2], upper_s = fit$upper[2],
               opened = isTRUE(fit$open) || isTRUE(fit$regimes_open) || isTRUE(fit$switched))
  }), idcol = "model")
  scores[, `:=`(sd_p = sd(data$x_p), sd_s = sd(data$x_s), true_p = ln_tau[["tau_p"]], true_s = ln_tau[["tau_s"]])]
  list(scores = scores, seconds = as.data.table(as.list(seconds)))
}

run_one <- function(case, i) {
  stationary <- case %in% STATIONARY
  x <- simulate_case(case, id_seed(paste("candidates", case, i), cfg$seed), if (stationary) 1200 else 600)
  windows <- if (stationary) split(x$data, ifelse(cumsum(x$data$rr) <= 600, 1L, 2L)) else list(`1` = x$data)
  runs <- lapply(windows, score_window, ln_tau = x$ln_tau)
  collect <- function(part) rbindlist(lapply(runs, `[[`, part), idcol = "window", fill = TRUE)[, `:=`(case = case, i = i)]
  list(scores = collect("scores"), seconds = collect("seconds"))
}

file <- file.path(out, sprintf("sim_%d.rds", n_per_case))
if (!file.exists(file)) {
  jobs <- CJ(i = seq_len(n_per_case), case = CASES, sorted = FALSE)
  runs <- parallel::mcmapply(run_one, jobs$case, jobs$i, SIMPLIFY = FALSE, mc.cores = cfg$cores, mc.preschedule = FALSE)
  failed <- vapply(runs, inherits, logical(1), "try-error"); if (any(failed)) print(runs[[which(failed)[1]]])
  log_msg("%d of %d recordings done", sum(!failed), length(runs))
  saveRDS(lapply(c(scores = "scores", seconds = "seconds"), function(part) rbindlist(lapply(runs[!failed], `[[`, part), fill = TRUE)), file)
}
