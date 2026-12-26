# ==============================================================================
# experiments/robust_fit/real.R -- EXPERIMENTAL. The estimators on real recordings, where no true value exists (README.md).
#   Rscript experiments/robust_fit/real.R exercise     prediction of unseen beats, sensitivity to artifacts and to the data used
#   Rscript experiments/robust_fit/real.R fantasia     the same, and test-retest between two 10-min windows (needs data/fantasia)
# ==============================================================================
dataset <- c(commandArgs(TRUE), "exercise")[1]
source("analysis/00_setup.R"); source("experiments/robust_fit/lib.R")
out <- "experiments/robust_fit/_out"; ensure_dir(out); options(width = 200)
D <- load_dataset(dataset, cfg)
WINDOWS <- list(first = 600, second = 1200)                          # start (s) of the two Fantasia windows

estimates <- function(rr) { series <- prepare_series(rr); list(series = series, fits = fit_all(series, bagging = FALSE)) }
ln_tau <- function(e) unique(tau_table(e$fits, e$series$priors)[, .(estimator, tau, estimate)])

run_one <- function(id) {
  rr <- as.numeric(na.omit(D$rr[[id]])); n <- length(rr); set.seed(id_seed(id, cfg$seed))
  head_fit <- estimates(rr[seq_len(floor(0.7 * n))])
  whole <- modifyList(head_fit$series, list(dy = rr))                 # priors and anchor from the first 70% only
  heldout <- rbindlist(lapply(names(head_fit$fits), function(e) as.list(c(estimator = e, heldout_scores(whole, head_fit$fits[[e]]$z)))))
  heldout[, `:=`(next_beat = as.numeric(next_beat), next_block = as.numeric(next_block))]

  full <- ln_tau(estimates(rr))
  versions <- list(artifacts = add_artifacts(data.table(rr = rr))$rr, `first 80%` = rr[seq_len(floor(0.8 * n))], `last 80%` = rr[ceiling(0.2 * n):n])
  if (dataset == "fantasia") {
    window <- function(start) window_rec(D$rec_full[[id]], start_s = start, duration_s = 600)$rr
    versions <- c(versions, lapply(WINDOWS, function(start) as.numeric(na.omit(window(start)))))
  }
  list(heldout = heldout[, id := id], tau = rbindlist(c(list(full = full), lapply(versions, function(v) ln_tau(estimates(v)))), idcol = "version")[, id := id])
}

file <- file.path(out, sprintf("real_%s.rds", dataset))
if (!file.exists(file)) {
  runs <- parallel::mclapply(names(D$rr), run_one, mc.cores = cfg$cores)
  failed <- vapply(runs, inherits, logical(1), "try-error"); if (any(failed)) print(runs[[which(failed)[1]]])
  runs <- runs[!failed]; log_msg("%d of %d recordings done", length(runs), length(D$rr))
  saveRDS(list(heldout = rbindlist(lapply(runs, `[[`, "heldout")), tau = rbindlist(lapply(runs, `[[`, "tau"))), file)
}
X <- readRDS(file)

# ---- Prediction of the last 30% -----------------------------------------------------------------------------------
cat(sprintf("\n[%s] Held-out gain over production (nats per prediction, mean and 95%% bootstrap interval)\n", dataset))
H <- merge(X$heldout, X$heldout[estimator == "production", .(id, b0 = next_beat, k0 = next_block)], by = "id")[estimator != "production"]
set.seed(1)
show_ci <- function(x) do.call(sprintf, c("%+.4f [%+.4f, %+.4f]", as.list(c(mean(x), quantile(replicate(2000, mean(sample(x, replace = TRUE))), c(0.025, 0.975))))))
print(H[, .(next_beat = show_ci(next_beat - b0), next_block = show_ci(next_block - k0)), by = estimator])

# ---- Stability ------------------------------------------------------------------------------------------------------
W <- dcast(X$tau, id + estimator + tau ~ version, value.var = "estimate")
cat("\nMedian absolute change of ln tau: with added artifacts, and between the first and the last 80% of the recording\n")
print(W[, .(median_tau = round(exp(median(full)), 1), spread = round(sd(full), 2), artifacts = round(median(abs(artifacts - full)), 3),
            overlap = round(median(abs(`first 80%` - `last 80%`)), 3), relative_overlap = round(median(abs(`first 80%` - `last 80%`)) / sd(full), 2)), by = .(tau, estimator)][order(tau)])
if (dataset == "fantasia") {
  icc <- function(a, b) { m <- (a + b) / 2; between <- 2 * var(m); within <- mean((a - b)^2) / 2; (between - within) / (between + within) }
  cat("\nTest-retest ICC of ln tau between two 10-min windows\n"); print(dcast(W[, .(icc = round(icc(first, second), 2)), by = .(tau, estimator)], estimator ~ tau, value.var = "icc"))
}
