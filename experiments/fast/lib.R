# ==============================================================================
# experiments/fast/lib.R -- EXPERIMENTAL (not part of the pipeline or the manuscript).
#
#   fit_fast()        `combined` of experiments/variants: the same objective and the same steps, with far less computing
#   predict_fast()    its states and predictions, as `predict_beats`
#   start_live(), add_beats()   the same model while a recording grows: each new beat costs the same, however long the recording is
#
# `combined` reads the whole recording about 360 times. Here one pass (fast_filter.cpp) evaluates several parameter points at once,
# and the search uses slopes and curvatures from that same pass instead of trial steps.
# Source after analysis/00_setup.R.
# ==============================================================================
source("experiments/variants/lib.R")
Rcpp::sourceCpp("experiments/fast/fast_filter.cpp", cacheDir = "experiments/fast/_out/cache")
Rcpp::sourceCpp("experiments/fast/anchor.cpp",      cacheDir = "experiments/fast/_out/cache")

STEP    <- 1e-6                                                       # of the numerical slopes
INNER   <- 4:5                                                        # positions of ln_sig2 and nu0, which never enter the filter
SPACING <- 3                                                          # the frequencies are screened 3 by 3, and then around the best 2


# ---- The recording ----------------------------------------------------------------------------------------------------------
#' extract_spectral_priors() of the engine (only V_p/V_s, which is what the fit uses), computing only the wavelet scales that it needs.
fast_anchor <- function(rr, q) {
  time <- cumsum(rr); h <- 1 / q$cwt_fs
  rate <- splinefun(time, 1 / rr, method = "monoH.FC")(seq(time[1], time[length(time)], by = h))
  rate <- rate - mean(rate)

  scale     <- 2 * h * 2^((0:round(12 * log2(0.17 * length(rate)))) / 12)
  frequency <- (6 + sqrt(38)) / (4 * pi * scale)
  use       <- rev(which(frequency >= q$lf_lower_hz & frequency <= q$hf_upper_hz)); frequency <- frequency[use]
  power     <- wavelet_power(rate, h, scale[use])

  vagal <- q$lower_lf_vagal_fraction + (1 - q$lower_lf_vagal_fraction) * plogis(q$spectral_slope * (frequency - q$crossover_hz))
  area  <- function(y) sum(diff(frequency) * (y[-1] + y[-length(y)])) / 2
  area(vagal * power) / area((1 - vagal) * power)
}

fast_series <- function(rr, priors = spark_priors(), control = spark_control()) {
  rr <- as.numeric(rr[!is.na(rr)]); priors$energy_ratio <- fast_anchor(rr, priors)
  list(dy = rr, priors = priors, control = control)
}

#' What every pass needs, computed once: the distinct RR intervals and the artifact gate.
beats <- function(rr, control, gate = gate_multiplier(rr, control)) { distinct <- unique(rr); list(rr = rr, distinct = distinct, which = match(rr, distinct), gate = gate) }

prepare_fast <- function(series) {
  b <- beats(series$dy, series$control); limit <- series$control$lik_gate_max
  c(b, list(limit = limit, n = sum(b$gate < limit), ln_median = log(median(series$dy)), priors = series$priors))
}


# ---- The objective of `combined`, from the sums of one pass ----------------------------------------------------------------
# theta: ln_tau_p, ln_tau_s, ln_lR, ln_sig2, nu0 and, with the oscillator, ln_damping, ln_power (as in `candidates`, without names).

#' Parameter points (rows: theta without ln_sig2 and nu0) as the filter wants them.
points_of <- function(outer, lp, omega) {
  open <- ncol(outer) == 5
  cbind(exp(-outer[, 1]), exp(-outer[, 2]), lp, exp(outer[, 3]), if (open) exp(outer[, 4]) else 0, omega, if (open) exp(outer[, 5]) else 0)
}

filter_points <- function(outer, omega, R, nu0 = 1, sig2 = 1, step = 0, state = numeric(0)) {
  fast_filter(R$rr, R$which, R$distinct, R$gate, R$limit, points_of(outer, R$priors$energy_ratio, omega), nu0, sig2, step, state)
}

#' Minus the log-likelihood for each row of `sums`.
minus_loglik <- function(sums, n, ln_sig2, nu0) {
  (n * (log(2 * pi) + ln_sig2) + sums[, 1] + (sums[, 2] - 2 * nu0 * sums[, 3] + nu0^2 * sums[, 4]) * exp(-ln_sig2)) / 2
}

#' Minus the log-prior (as in `objective`), with its exact gradient and second derivatives.
minus_log_prior <- function(theta, R) {
  q <- R$priors; k <- length(theta); value <- 0; g <- numeric(k); H <- matrix(0, k, k)
  add_square <- function(e, slope) { value <<- value + e^2 / 2; g <<- g + e * slope; H <<- H + tcrossprod(slope) }
  along <- function(i, x) { slope <- numeric(k); slope[i] <- x; slope }

  add_square((theta[1] - q$log_tau_p_mu) / q$sigma_log_tau_p, along(1, 1 / q$sigma_log_tau_p))
  add_square((theta[2] - q$log_tau_s_mu) / q$sigma_log_tau_s, along(2, 1 / q$sigma_log_tau_s))
  ln_jitter <- (theta[4] + theta[3] + R$ln_median) / 2 - log(theta[5])
  add_square((ln_jitter - q$log_jit_mu) / q$sigma_log_jit, along(3:5, c(0.5, 0.5, -1 / theta[5]) / q$sigma_log_jit))
  if (k == 7) {
    add_square((theta[6] - log(0.2)) / 0.6, along(6, 1 / 0.6))
    add_square((theta[7] - log(0.3)) / 1.5, along(7, 1 / 1.5))
  }

  r <- exp(theta[1] - theta[2]); a <- q$alpha_minus_1; b <- q$beta_minus_1; along_r <- along(1:2, c(1, -1))      # topology
  list(value    = value - a * log((1 - r) / (1 + r)) - b * log(2 * r / (1 + r)),
       gradient = g + along_r * (2 * a * r / (1 - r^2) - b / (1 + r)),
       hessian  = H + tcrossprod(along_r) * (2 * a * r * (1 + r^2) / (1 - r^2)^2 + b * r / (1 + r)^2))
}

outside <- function(theta) {
  !all(is.finite(theta)) || theta[2] <= theta[1] || theta[5] <= 0.2 || max(abs(theta)) > 40 ||
    (length(theta) == 7 && (theta[6] > log(5) || theta[6] < log(1e-3)))
}

#' theta without the inner parameters, and one small step in each of its elements.
stepped <- function(theta) { outer <- theta[-INNER]; m <- length(outer); rbind(outer, matrix(outer, m, m, byrow = TRUE) + diag(STEP, m), deparse.level = 0) }

#' Value, gradient and expected curvature of the objective at theta, from the sums at `stepped(theta)`.
assemble <- function(theta, pass, R) {
  k <- length(theta); outer <- seq_len(k)[-INNER]; sums <- pass$sums; precision <- exp(-theta[4]); nu0 <- theta[5]
  value <- minus_loglik(sums, R$n, theta[4], nu0); prior <- minus_log_prior(theta, R)
  g <- numeric(k); g[outer] <- (value[-1] - value[1]) / STEP
  g[INNER] <- c((R$n - (sums[1, 2] - 2 * nu0 * sums[1, 3] + nu0^2 * sums[1, 4]) * precision) / 2, (nu0 * sums[1, 4] - sums[1, 3]) * precision)
  H <- matrix(0, k, k); H[c(outer, INNER), c(outer, INNER)] <- pass$fisher
  list(value = value[1] + prior$value, gradient = g + prior$gradient, hessian = H + prior$hessian)
}

expand <- function(theta, omega, R) {
  if (outside(theta)) return(list(value = 1e12))
  assemble(theta, filter_points(stepped(theta), omega, R, theta[5], exp(theta[4]), STEP), R)
}


# ---- The fit -------------------------------------------------------------------------------------------------------------------
minimize_fast <- function(theta, omega, R) {
  last <- list(theta = NULL)
  at <- function(x) { if (!identical(x, last$theta)) last <<- c(list(theta = x), expand(x, omega, R)); last }
  o <- nlminb(theta, function(x) at(x)$value, function(x) at(x)$gradient, function(x) at(x)$hessian, control = list(iter.max = 200, rel.tol = 1e-7))
  list(theta = o$par, value = o$objective)
}

#' M3 without oscillator, from the three starts of production; nu0 and sigma^2 start where the likelihood is highest.
fit_closed <- function(R, control) {
  outer  <- t(vapply(.m3_starts(R$priors, control), function(p) c(-log(p[["kp"]]), -log(p[["ks"]]), log(p[["lR"]])), numeric(3)))
  sums   <- filter_points(outer, 0, R)$sums; nu0 <- sums[, 3] / sums[, 4]
  starts <- cbind(outer, log((sums[, 2] - nu0 * sums[, 3]) / R$n), nu0)
  fits   <- lapply(1:3, function(i) minimize_fast(unname(starts[i, ]), 0, R))
  fits[[which.min(vapply(fits, `[[`, 0, "value"))]]
}

#' The frequency and power that `screen_frequency` finds on the whole grid, evaluating about half of it.
screen_fast <- function(theta, R) {
  powers <- log(c(0.01, 0.1, 1)); m <- length(FINE_FREQUENCIES); value <- matrix(Inf, 3, m)
  evaluate <- function(j) {
    ln_power <- rep(powers, length(j)); outer <- cbind(theta[1], theta[2], theta[3], log(DAMPING), ln_power, deparse.level = 0)
    sums <- filter_points(outer, 2 * pi * rep(FINE_FREQUENCIES[j], each = 3), R)$sums
    value[, j] <<- minus_loglik(sums, R$n, theta[4], theta[5]) + ((ln_power - log(0.3)) / 1.5)^2 / 2
  }
  coarse <- seq(1, m, SPACING); evaluate(coarse)
  best   <- coarse[order(apply(value[, coarse], 2, min))[1:2]]
  evaluate(setdiff(intersect(c(best - 1, best + 1), seq_len(m)), coarse))
  k <- arrayInd(which.min(value), dim(value))
  list(omega = 2 * pi * FINE_FREQUENCIES[k[2]], theta = c(theta, log(DAMPING), powers[k[1]]))
}

#' The matrix of `curvature`, whose points are here evaluated together.
fast_curvature <- function(theta, omega, R) {
  step <- replace(rep(0.02, length(theta)), 5, 0.002); points <- list()
  curvature(function(x) { points[[length(points) + 1]] <<- x; 0 }, theta, step)
  points <- do.call(rbind, points); outer <- points[, -INNER]; key <- do.call(paste, as.data.frame(outer)); first <- !duplicated(key)
  sums   <- filter_points(outer[first, ], omega, R)$sums[match(key, key[first]), ]
  value  <- minus_loglik(sums, R$n, points[, 4], points[, 5]) + apply(points, 1, function(x) minus_log_prior(x, R)$value)
  k <- 0; curvature(function(x) value[k <<- k + 1], theta, step)
}

fit_fast <- function(rr, series = fast_series(rr)) {
  R <- prepare_fast(series)
  closed   <- fit_closed(R, series$control)
  screened <- screen_fast(closed$theta, R)
  open     <- minimize_fast(screened$theta, screened$omega, R)
  is_open  <- 2 * (closed$value - open$value) >= LR_MIN
  best     <- if (is_open) open else closed; omega <- if (is_open) screened$omega

  se <- if (INTERVALS) sqrt(diag(safe_inverse(fast_curvature(best$theta, if (is_open) omega else 0, R)))[1:2]) else c(NA, NA)
  sh <- modifyList(shape(omega, adaptive = TRUE), list(plain = c("fit", "states"))); ln_tau <- best$theta[1:2]
  as_fit(sh, series, t(setNames(best$theta, theta_names(sh))), ln_tau, ln_tau - 1.96 * se, ln_tau + 1.96 * se, value = best$value,
         open = is_open, recalibrated = TRUE, fast = TRUE)
}


# ---- States and predictions -----------------------------------------------------------------------------------------------------
run_predictor <- function(theta, omega, energy_ratio, b, control, state = numeric(0)) {
  point <- points_of(matrix(theta[-INNER], 1), energy_ratio, if (is.null(omega)) 0 else omega)
  fast_predict(b$rr, b$which, b$distinct, b$gate, control$diag_gate_max, control$lik_gate_max, point, theta[5], exp(theta[4]), HALF_LIFE, PRIOR_BEATS, state)
}

predict_fast <- function(fit, rr = fit$series$dy) {
  b <- beats(rr, fit$series$control); p <- run_predictor(unname(fit$theta[1, ]), fit$shape$omega, fit$series$priors$energy_ratio, b, fit$series$control)
  setDT(c(p[c("logdens", "pit", "x_p", "x_s", "v_p", "v_s")], list(gate = b$gate)))[]
}

predict_any   <- predict_beats
predict_beats <- function(fit, rr = fit$series$dy) if (isTRUE(fit$fast)) predict_fast(fit, rr) else predict_any(fit, rr)


# ---- While a recording grows -------------------------------------------------------------------------------------------------------
#' The states and predictions advance beat by beat, always at the same cost, and so do nu0 and sigma^2, which have a closed form.
#' The other parameters are fitted again each time the recording grows by `grow`: those fits get longer but rarer, so their cost per beat does not grow either.
start_live <- function(rr, grow = 1.1) {
  live <- new.env(); live$rr <- rr; live$grow <- grow
  refit(live); live
}

refit <- function(live) {
  n <- length(live$rr); live$fit <- fit_fast(live$rr); live$theta <- unname(live$fit$theta[1, ]); live$refit_at <- ceiling(n * live$grow)
  b <- beats(live$rr, live$fit$series$control)
  keep_state(live, advance(live, beats(live$rr[-n], live$fit$series$control, b$gate[-n])))        # the last beat waits: its gate also depends on the next one
}

advance <- function(live, b, state = numeric(0)) {
  fit <- live$fit; run_predictor(live$theta, fit$shape$omega, fit$series$priors$energy_ratio, b, fit$series$control, state)
}

keep_state <- function(live, p) {
  live$state <- p$state; s <- p$sums; nu0 <- s[3] / s[4]
  live$theta[INNER] <- c(log((s[2] - nu0 * s[3]) / s[1]), nu0)
}

#' Add one beat. Returns its prediction and the states after it, as one row of `predict_beats`.
add_beat <- function(live, rr) {
  n <- length(live$rr) + 1; live$rr[n] <- rr
  control <- live$fit$series$control; last <- live$rr[(n - 2):n]; gate <- gate_multiplier(last, control)
  keep_state(live, advance(live, beats(last[2], control, gate[2]), live$state))
  now <- advance(live, beats(rr, control, gate[3]), live$state)
  if (n >= live$refit_at) refit(live)
  c(unlist(now[c("logdens", "pit", "x_p", "x_s", "v_p", "v_s")]), gate = gate[3])
}
