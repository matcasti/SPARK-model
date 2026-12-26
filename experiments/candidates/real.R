# ==============================================================================
# experiments/candidates/real.R -- EXPERIMENTAL. Production and the ten candidates on real recordings, where no true state is known (README.md).
#   Rscript experiments/candidates/real.R [dataset, default exercise] [number of recordings, default all]
# Four fits per recording: the first 70% (scored on the rest), the last 70% (idem), the whole recording, and the whole with added artifacts.
# ==============================================================================
arguments <- commandArgs(TRUE)
source("analysis/00_setup.R"); source("experiments/candidates/lib.R")
dataset <- c(arguments, "exercise")[1]; n_max <- as.integer(c(arguments[-1], 1e6)[1])
out <- "experiments/candidates/_out"; ensure_dir(out); INTERVALS <- FALSE
D <- load_dataset(dataset, cfg)

#' Calibration of the one-beat predictions: Kolmogorov-Smirnov at 5%, and partial autocorrelations outside their limits.
diagnostics <- function(p, control) {
  z <- qnorm(pmin(pmax(p$pit[p$gate < control$diag_gate_max], 1e-12), 1 - 1e-12)); n <- length(z)
  list(ks_pass = unname(ks.test(pnorm(z), "punif")$statistic) < 1.36 / sqrt(n),
       pacf_out = sum(abs(pacf(z, lag.max = min(control$pacf_lag_max, n - 5), plot = FALSE)$acf) > 1.96 / sqrt(n)))
}

#' Change of the two states from rest to the end of the exercise, and how long each takes to get half-way.
exercise_response <- function(p, rr) {
  none <- list(change_p = NA_real_, change_s = NA_real_, half_p = NA_real_, half_s = NA_real_)
  if (dataset != "exercise") return(none)
  time <- cumsum(rr); event <- events_from_rr(rr, "exercise", cfg$segmentation)
  if (is.null(event)) return(none)
  rest <- time >= cfg$exercise$rest_skip_s & time < event$t0[1] - 5
  end  <- time >= event$t1[1] - cfg$exercise$end_window_s & time <= event$t1[1]
  if (sum(rest) < 20 || sum(end) < 5) return(none)
  response <- function(x) {
    levels <- c(mean(x[rest]), mean(x[end])); smooth <- frollmean(x, 5, align = "center", fill = 0)
    k <- which(time >= event$t0[1] & sign(diff(levels)) * (smooth - mean(levels)) >= 0)[1]
    c(diff(levels), time[k] - event$t0[1])
  }
  vagal <- response(p$x_p); sympathetic <- response(p$x_s)
  list(change_p = vagal[1], change_s = sympathetic[1], half_p = vagal[2], half_s = sympathetic[2])
}

run_one <- function(id) {
  rr <- as.numeric(na.omit(D$rr[[id]])); n <- length(rr); set.seed(id_seed(id, cfg$seed))
  dirty <- add_artifacts(data.table(rr = rr, beat = seq_len(n)))
  parts <- list(first = seq_len(floor(0.7 * n)), last = (n - floor(0.7 * n) + 1):n)
  fits <- c(lapply(parts, function(k) fit_models(rr[k])), list(full = fit_models(rr), artifacts = fit_models(dirty$rr)))

  scores <- rbindlist(lapply(MODELS, function(model) {
    f <- lapply(fits, `[[`, model); control <- f$full$series$control
    full <- predict_beats(f$full); with_artifacts <- predict_beats(f$artifacts)
    unseen <- vapply(names(parts), function(part) {
      p <- predict_beats(f[[part]], rr)[-parts[[part]]]
      mean(p$logdens[p$gate < control$lik_gate_max])
    }, 0)
    shift <- function(state) { e <- with_artifacts[[state]] - full[[state]][dirty$beat]; sqrt(mean((e - mean(e))^2)) / sd(full[[state]]) }
    as.data.table(c(list(model = model, unseen_last = unseen[["first"]], unseen_first = unseen[["last"]], seen = mean(full$logdens[full$gate < control$lik_gate_max]),
                         artifact_p = shift("x_p"), artifact_s = shift("x_s"), opened = isTRUE(f$full$open) || isTRUE(f$full$regimes_open) || isTRUE(f$full$switched),
                         sd_p = sd(full$x_p), sd_s = sd(full$x_s)),
                    diagnostics(full, control), exercise_response(full, rr),
                    setNames(lapply(f, function(x) x$ln_tau[1]), paste0("tau_p_", names(f))), setNames(lapply(f, function(x) x$ln_tau[2]), paste0("tau_s_", names(f)))))
  }))
  list(scores = scores[, `:=`(id = id, n = n)], seconds = as.data.table(as.list(attr(fits$full, "seconds")))[, id := id])
}

ids <- names(D$rr); ids <- with_seed(cfg$seed, sample(ids, min(n_max, length(ids))))
file <- file.path(out, sprintf("real_%s_%d.rds", dataset, length(ids)))
if (!file.exists(file)) {
  runs <- parallel::mclapply(ids, run_one, mc.cores = cfg$cores, mc.preschedule = FALSE)
  failed <- vapply(runs, inherits, logical(1), "try-error"); if (any(failed)) print(runs[[which(failed)[1]]])
  log_msg("%d of %d recordings done", sum(!failed), length(runs))
  saveRDS(lapply(c(scores = "scores", seconds = "seconds"), function(part) rbindlist(lapply(runs[!failed], `[[`, part), fill = TRUE)), file)
}
