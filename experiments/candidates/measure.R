# ==============================================================================
# experiments/candidates/measure.R -- EXPERIMENTAL. What is measured on each recording, for any set of models.
#   score_simulated()   a simulated recording with known states
#   score_real()        a real recording, where no true state is known
#   run_jobs()          runs either over many recordings in parallel and saves the result
# `fit_all` fits every model to an RR series: a named list of fits, with the seconds of each step as an attribute.
# ==============================================================================

#' Scores of every model on one window with known states.
score_window <- function(data, ln_tau, fit_all) {
  fits <- fit_all(data$rr); seconds <- attr(fits, "seconds")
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

#' One simulated recording: list(scores, seconds). Stationary cases last 1200 s and are analysed as two halves of 600 s,
#' so that they also give a test-retest comparison.
score_simulated <- function(case, i, fit_all = fit_models) {
  stationary <- case %in% STATIONARY
  x <- simulate_case(case, id_seed(paste("candidates", case, i), cfg$seed), if (stationary) 1200 else 600)
  windows <- if (stationary) split(x$data, ifelse(cumsum(x$data$rr) <= 600, 1L, 2L)) else list(`1` = x$data)
  runs <- lapply(windows, score_window, ln_tau = x$ln_tau, fit_all = fit_all)
  collect <- function(part) rbindlist(lapply(runs, `[[`, part), idcol = "window", fill = TRUE)[, `:=`(case = case, i = i)]
  list(scores = collect("scores"), seconds = collect("seconds"))
}


#' Calibration of the one-beat predictions: Kolmogorov-Smirnov at 5%, and partial autocorrelations outside their limits.
diagnostics <- function(p, control) {
  z <- qnorm(pmin(pmax(p$pit[p$gate < control$diag_gate_max], 1e-12), 1 - 1e-12)); n <- length(z)
  list(ks_pass = unname(ks.test(pnorm(z), "punif")$statistic) < 1.36 / sqrt(n),
       pacf_out = sum(abs(pacf(z, lag.max = min(control$pacf_lag_max, n - 5), plot = FALSE)$acf) > 1.96 / sqrt(n)))
}

#' Change of the two states from rest to the end of the exercise, and how long each takes to get half-way.
exercise_response <- function(p, rr, dataset) {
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

#' One real recording: list(scores, seconds). Four fits: the first 70% (scored on the rest), the last 70% (idem), the whole recording,
#' and the whole with added artifacts.
score_real <- function(id, rr, dataset, fit_all = fit_models) {
  rr <- as.numeric(na.omit(rr)); n <- length(rr); set.seed(id_seed(id, cfg$seed))
  dirty <- add_artifacts(data.table(rr = rr, beat = seq_len(n)))
  parts <- list(first = seq_len(floor(0.7 * n)), last = (n - floor(0.7 * n) + 1):n)
  fits <- c(lapply(parts, function(k) fit_all(rr[k])), list(full = fit_all(rr), artifacts = fit_all(dirty$rr)))

  scores <- rbindlist(lapply(names(fits$full), function(model) {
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
                    diagnostics(full, control), exercise_response(full, rr, dataset),
                    setNames(lapply(f, function(x) x$ln_tau[1]), paste0("tau_p_", names(f))), setNames(lapply(f, function(x) x$ln_tau[2]), paste0("tau_s_", names(f)))))
  }))
  list(scores = scores[, `:=`(id = id, n = n)], seconds = as.data.table(as.list(attr(fits$full, "seconds")))[, id := id])
}

#' Run `job(k)` for k = 1..n in parallel, bind the results by part and save them in `file`, unless it exists.
run_jobs <- function(n, job, file) {
  if (file.exists(file)) return(invisible())
  runs <- parallel::mclapply(seq_len(n), job, mc.cores = cfg$cores, mc.preschedule = FALSE)
  failed <- vapply(runs, inherits, logical(1), "try-error"); if (any(failed)) print(runs[[which(failed)[1]]])
  log_msg("%d of %d recordings done", sum(!failed), length(runs))
  saveRDS(lapply(c(scores = "scores", seconds = "seconds"), function(part) rbindlist(lapply(runs[!failed], `[[`, part), fill = TRUE)), file)
}
