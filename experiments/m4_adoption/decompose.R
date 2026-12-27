# ==============================================================================
# experiments/m4_adoption/decompose.R -- EXPERIMENTAL. Post hoc. M4 is M3 + an oscillator + a correction of its predictions (adaptive noise and
# recalibration): what does each piece give in real recordings? The recordings and scores of three_datasets, for the four combinations.
#   Rscript experiments/m4_adoption/decompose.R           about 1 min on 7 cores
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/fast/lib.R"); source("experiments/candidates/measure.R"); INTERVALS <- FALSE
out <- "experiments/m4_adoption/_out"; ensure_dir(out); MODELS <- c("M3", "M3 + correction", "M3 + oscillator", "M4")

#' Fits of one series without and with the gated oscillator. The correction changes no parameter.
fit_pair <- function(rr) { series <- fast_series(rr); full <- fit_fast(rr, series); closed <- if (full$open) fit_closed(prepare_fast(series), series$control)$theta else unname(full$theta[1, ])
  list(series = series, closed = closed, open = unname(full$theta[1, ]), omega = full$shape$omega) }
predict_one <- function(f, model, rr) {
  oscillator <- model %in% MODELS[3:4]; theta <- if (oscillator) f$open else f$closed; omega <- if (oscillator) f$omega; control <- f$series$control; b <- beats(rr, control)
  if (model %in% MODELS[c(2, 4)]) return(data.table(as.data.table(run_predictor(theta, omega, f$series$priors$energy_ratio, b, control)[c("logdens", "pit")]), gate = b$gate))
  sh <- shape(omega); r <- run_filter(setNames(theta, theta_names(sh)), sh, f$series, rr, b$gate, full = TRUE); data.table(logdens = r$logdens, pit = r$pit, gate = b$gate)
}
score_one <- function(id, rr) {
  rr <- as.numeric(na.omit(rr)); n <- length(rr); m <- floor(0.7 * n); parts <- list(seq_len(m), (n - m + 1):n)
  fits <- lapply(parts, function(k) fit_pair(rr[k])); whole <- fit_pair(rr)
  rbindlist(lapply(MODELS, function(model) { unseen <- vapply(1:2, function(j) { p <- predict_one(fits[[j]], model, rr)[-parts[[j]]]; mean(p$logdens[p$gate < whole$series$control$lik_gate_max]) }, 0)
    data.table(id = id, model = model, unseen = mean(unseen), as.data.table(diagnostics(predict_one(whole, model, rr), whole$series$control))) }))
}
R <- rbindlist(lapply(cfg$datasets, function(d) { rr <- load_dataset(d, cfg)$rr; if (d == "exercise") rr <- rr[setdiff(names(rr), with_seed(cfg$seed, sample(names(rr), 120)))]
  cbind(dataset = d, rbindlist(drop_failed(map_recordings(names(rr), function(id) score_one(id, rr[[id]]), cfg$cores)))) }))
saveRDS(R, file.path(out, "decompose.rds")); R[, model := factor(model, MODELS)]
G <- merge(R, R[model == "M3", .(dataset, id, base = unseen)], by = c("dataset", "id"))
lower <- function(x) with_seed(cfg$seed, quantile(replicate(2000, median(sample(x, replace = TRUE))), 0.025)[[1]])
options(width = 200); cat("\nGain over M3 on unseen beats (nats per beat), and calibration\n")
print(G[, .(n = .N, median_gain = round(median(unseen - base), 4), low = round(lower(unseen - base), 4), mean_gain = round(mean(unseen - base), 4), better = round(mean(unseen > base), 3), ks_pass = round(mean(ks_pass), 2), pacf_out = round(mean(pacf_out), 1)), keyby = .(dataset, model)])
W <- dcast(R, dataset + id ~ model, value.var = "unseen"); cat("\nWhat the oscillator adds once the correction is there (M4 against M3 + correction)\n")
print(W[, { g <- M4 - `M3 + correction`; .(median = round(median(g), 4), low = round(lower(g), 4), mean = round(mean(g), 4), better = round(mean(g > 0), 3)) }, by = dataset])
