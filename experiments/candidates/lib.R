# ==============================================================================
# experiments/candidates/lib.R -- EXPERIMENTAL (not part of the pipeline or the manuscript).
#
#   MODELS              production and the ten candidates, in the order of the README
#   fit_models()        fits them to one recording; each fit has the same form (see `as_fit`)
#   predict_beats()     the common output of any fit: density of each RR interval, PIT, and the two states with their variances
#   simulate_case()     simulated recordings with known states: those of robust_fit, tilts and a physiological generator
#
# Every model keeps the priors, the spectral anchor and the artifact gate of M3, and all are run by one filter (modes_filter.cpp).
# Source after analysis/00_setup.R.
# ==============================================================================
source("experiments/robust_fit/lib.R")
source("experiments/regimes/lib.R")                                   # cp_search(): where a change of regime would start and end
Rcpp::sourceCpp("experiments/candidates/modes_filter.cpp", cacheDir = "experiments/candidates/_out/cache")

MODELS <- c("production", "two-stage", "hybrid", "averaged", "adaptive", "oscillator", "oscillator?", "oscillator? + adaptive",
            "amplitude", "amplitude + oscillator", "regimes? + oscillator?")

FREQUENCIES <- c(0.15, 0.20, 0.25, 0.30, 0.35, 0.40)                  # Hz, centre of the oscillator (as in m3plus)
HALF_LIFE   <- 25                                                     # beats, memory of the adaptive noise scale (as in m3plus)
AMPLITUDE_U <- seq(-3, 3, length.out = 13)                            # grid of the slow amplitude, in SD
LR_MIN      <- 11.3                                                   # evidence needed to open the oscillator (as in m4/e)
GAIN_MIN    <- 9                                                      # evidence needed to open the regimes (as in m4)
N_DRAWS     <- 300L                                                   # posterior draws per optimum of "averaged"
INTERVALS   <- TRUE                                                   # FALSE skips the intervals (real recordings have no true value to cover)


# ---- One model = a shape and a parameter vector ----------------------------------------------------------------------
# shape: omega (rad/s, or NULL), amplitude, regimes, adaptive (logical). theta: named vector, see `theta_names`.
shape <- function(omega = NULL, amplitude = FALSE, regimes = FALSE, adaptive = FALSE) {
  list(omega = omega, amplitude = amplitude, regimes = regimes, adaptive = adaptive)
}

theta_names <- function(sh) {
  c("ln_tau_p", "ln_tau_s", "ln_lR", "ln_sig2", "nu0",
    if (!is.null(sh$omega)) c("ln_damping", "ln_power"),
    if (sh$amplitude) c("ln_tau_amp", "ln_sd_amp"),
    if (sh$regimes) c("target_p", "target_s", "stay_0", "stay_1"))
}

#' Transition matrices of the slow amplitude (an OU process on a grid) over 0.01, 0.02, ... s: exp(generator * h).
amplitude_chain <- function(tau, steps, u = AMPLITUDE_U) {
  G <- length(u); d <- u[2] - u[1]
  up   <- pmax(1 / d^2 - u / (2 * d), 0) / tau; up[G] <- 0
  down <- pmax(1 / d^2 + u / (2 * d), 0) / tau; down[1] <- 0
  stationary <- cumprod(c(1, up[-G] / down[-1])); stationary <- stationary / sum(stationary)

  root <- sqrt(stationary)
  symmetric <- diag(-(up + down))
  symmetric[cbind(1:(G - 1), 2:G)] <- symmetric[cbind(2:G, 1:(G - 1))] <- up[-G] * root[-G] / root[-1]
  e <- eigen(symmetric, symmetric = TRUE)
  over <- function(h) {
    P <- pmax((e$vectors %*% (exp(e$values * h) * t(e$vectors))) * outer(1 / root, root), 0)
    P / rowSums(P)
  }
  list(transition = vapply(steps, over, matrix(0, G, G)), initial = stationary)
}

#' The modes of a model: factors on the fast noise, targets of the drives, transitions between modes.
modes_of <- function(theta, sh, rr) {
  if (sh$amplitude) {
    beat <- pmax(round(rr, 2), 0.01); steps <- unique(beat)
    chain <- amplitude_chain(exp(theta[["ln_tau_amp"]]), steps)
    sd <- exp(theta[["ln_sd_amp"]])
    c(chain, list(amp = exp(sd * AMPLITUDE_U - sd^2 / 2), target = matrix(0, length(AMPLITUDE_U), 2), which = match(beat, steps)))
  } else if (sh$regimes) {
    stay <- plogis(theta[c("stay_0", "stay_1")])
    list(amp = c(1, 1), target = rbind(c(0, 0), theta[c("target_p", "target_s")]), initial = c(1, 0),
         transition = rbind(c(stay[1], 1 - stay[1]), c(1 - stay[2], stay[2])), which = rep(1L, length(rr)))
  } else list(amp = 1, target = matrix(0, 1, 2), initial = 1, transition = 1, which = rep(1L, length(rr)))
}

#' Noise factor of each beat, for the vagal and the sympathetic drive.
noise_scale <- function(z, gate, sh, control) {
  scale <- adaptive_scale(z, gate, HALF_LIFE, control$diag_gate_max)
  cbind(scale, scale)
}

run_filter <- function(theta, sh, series, rr = series$dy, gate = gate_multiplier(rr, series$control), full = FALSE) {
  lp <- if (is.null(sh$lp)) series$priors$energy_ratio else sh$lp
  oscillator <- if (is.null(sh$omega)) c(0, 0, 0) else c(exp(theta[["ln_damping"]]), sh$omega, exp(theta[["ln_power"]]))
  par <- c(exp(-theta[["ln_tau_p"]]), exp(-theta[["ln_tau_s"]]), lp, exp(theta[["ln_lR"]]), exp(theta[["ln_sig2"]]), theta[["nu0"]], oscillator)
  modes <- modes_of(theta, sh, rr)
  pass <- function(scale, full) modes_filter(rr, gate, scale, par, modes$amp, modes$target, modes$transition, modes$which, modes$initial,
                                             series$control$lik_gate_max, full)
  scale <- matrix(1, length(rr), 2)
  if (sh$adaptive) {                                                  # noise scale of each beat from the errors of the previous beats
    z <- qnorm(pmin(pmax(pass(scale, TRUE)$pit, 1e-12), 1 - 1e-12))
    scale <- noise_scale(z, gate, sh, series$control)
  }
  pass(scale, full)
}

normal_term <- function(x, mean, sd) -0.5 * ((x - mean) / sd)^2

#' Minus the log posterior. The priors of M3, plus those that each extension had in its own experiment.
objective <- function(theta, sh, series, gate) {
  t <- as.list(theta)
  if (!all(is.finite(theta)) || t$ln_tau_s <= t$ln_tau_p || t$nu0 <= 0.2 || max(abs(theta)) > 40) return(1e12)
  value <- 0
  if (!is.null(sh$omega)) {
    if (t$ln_damping > log(5) || t$ln_damping < log(1e-3)) return(1e12)
    value <- value + normal_term(t$ln_damping, log(0.2), 0.6) + normal_term(t$ln_power, log(0.3), 1.5)
  }
  if (sh$amplitude) {
    if (t$ln_tau_amp < t$ln_tau_p + log(3) || t$ln_tau_amp > log(5000) || t$ln_sd_amp > log(4)) return(1e12)
    value <- value + normal_term(t$ln_tau_amp, log(60), 0.7) + normal_term(exp(t$ln_sd_amp), 0, 1) + t$ln_sd_amp
  }
  if (sh$regimes) {
    if (max(abs(c(t$target_p, t$target_s))) > 6) return(1e12)
    value <- value + sum(normal_term(c(t$target_p, t$target_s), 0, 0.8)) + sum(normal_term(c(t$stay_0, t$stay_1), 7, 0.7)) -
      20 * max(t$target_p * t$target_s, 0)                            # the two drives move in opposite directions
  }
  filter <- run_filter(theta, sh, series, gate = gate)
  prior  <- .log_prior_terms(c(ks = exp(-t$ln_tau_s), kp = exp(-t$ln_tau_p), lR = exp(t$ln_lR)),
                             list(sig2 = exp(t$ln_sig2), nu0 = t$nu0), series$dy, series$priors)
  value <- -(value + filter$LL + sum(unlist(prior)))
  if (is.finite(value)) value else 1e12
}


# ---- Fits -----------------------------------------------------------------------------------------------------------------
#' The common form of a fit: weighted parameter vectors of one shape (one vector, except for "averaged"), ln tau and its 95% interval.
as_fit <- function(sh, series, theta, ln_tau, lower, upper, weight = 1, value = NA, n_par = ncol(theta), ...) {
  list(shape = sh, series = series, theta = theta, weight = weight, ln_tau = ln_tau, lower = lower, upper = upper, value = value, n_par = n_par, ...)
}

#' Matrix of second derivatives of f at x, by central differences of size `step`.
curvature <- function(f, x, step) {
  n <- length(x); at <- function(i, j, sign) { d <- numeric(n); d[i] <- step[i]; d[j] <- step[j] ; f(x + sign * d) }
  centre <- f(x)
  alone <- vapply(seq_len(n), function(i) at(i, i, 1) + at(i, i, -1) - 2 * centre, 0)
  H <- diag(alone, n)
  for (i in seq_len(n - 1)) for (j in (i + 1):n) H[i, j] <- H[j, i] <- (at(i, j, 1) + at(i, j, -1) - 2 * centre - alone[i] - alone[j]) / 2
  H / outer(step, step)
}

#' Maximum a posteriori of a shape from several starts, with intervals from the curvature.
fit_shape <- function(sh, series, starts) {
  gate <- gate_multiplier(series$dy, series$control)
  f <- function(theta) objective(theta, sh, series, gate)
  size <- c(nu0 = 0.1, target_p = 0.1, target_s = 0.1)
  names <- theta_names(sh); scale <- setNames(rep(1, length(names)), names); scale[intersect(names, names(size))] <- 1 / size[intersect(names, names(size))]

  best <- best_of(starts, function(start) {
    o <- nlminb(start[names], f, scale = scale, control = list(iter.max = 200, eval.max = 400, rel.tol = 1e-7))
    list(par = o$par, value = o$objective)
  })
  if (is.null(best)) return(NULL)
  se <- if (INTERVALS) sqrt(diag(safe_inverse(curvature(f, best$par, 0.02 / scale)))[1:2]) else c(NA, NA)
  ln_tau <- unname(best$par[1:2])
  as_fit(sh, series, t(best$par), ln_tau, ln_tau - 1.96 * se, ln_tau + 1.96 * se, value = best$value)
}

#' A point z of the production coordinates as a parameter vector; nu0 and sig2 are profiled, as in production.
theta_from_z <- function(z, P) {
  dy <- P$series$dy; par <- physical(z, P$priors)
  gate <- gate_multiplier(dy, P$series$control)
  fl <- loglik_cpp(dy, gate, as.numeric(gate < P$series$control$lik_gate_max), 1L, par$kp, par$ks, P$priors$energy_ratio, par$lR)
  c(ln_tau_p = par$ln_tau[["p"]], ln_tau_s = par$ln_tau[["s"]], ln_lR = z[[3]], ln_sig2 = log(fl$sig2), nu0 = fl$nu0)
}

fit_from_z <- function(z, cov, P, ...) {
  theta <- theta_from_z(z, P); J <- physical(z, P$priors)$d_ln_tau
  se <- sqrt(pmax(diag(J %*% cov %*% t(J)), 0)); ln_tau <- unname(theta[1:2])
  as_fit(shape(), P$series, t(theta), ln_tau, unname(ln_tau - 1.96 * se), unname(ln_tau + 1.96 * se), ...)
}

#' Production, unless the block likelihood gives a tau_p that differs from it by more than chance (Hausman's test, 5%).
choose_hybrid <- function(production, two_stage, map, blocks) {
  difference <- blocks$z[1] - map$z[1]
  variance   <- blocks$cov$laplace[1, 1] - map$cov$laplace[1, 1]
  if (difference^2 > 3.84 * max(variance, 0.1 * blocks$cov$laplace[1, 1])) c(two_stage, switched = TRUE) else c(production, switched = FALSE)
}

#' Average over the posterior of the parameters instead of its mode: importance sampling from t distributions at every optimum.
#' A draw better than every known optimum shows one that the optimizer missed: it becomes a new start (at most three times).
fit_averaged <- function(map, starts = c(map$P$starts, list(map$z)), rounds = 3L) {
  P <- map$P
  optima <- Filter(Negate(is.null), lapply(starts, function(z) tryCatch(bfgs(P$f, P$g)(z), error = function(e) NULL)))
  value <- vapply(optima, `[[`, 0, "value")
  distinct <- !duplicated(vapply(optima, function(o) paste(round(o$par[1:2], 1), collapse = " "), ""))
  peaks <- lapply(optima[distinct & value < min(value) + 10], function(o) list(z = o$par, root = chol(safe_inverse(hessian_from_gradient(P$g, o$par), floor = 0.05))))

  normal <- with_seed(1L, matrix(rnorm(3 * N_DRAWS), ncol = 3) / sqrt(rchisq(N_DRAWS, 5) / 5))
  draws <- do.call(rbind, lapply(peaks, function(p) sweep(normal %*% p$root, 2, p$z, "+")))
  cost <- apply(draws, 1, P$f)
  if (min(cost) < min(value) - 0.1 && rounds > 0) return(fit_averaged(map, c(starts, list(draws[which.min(cost), ])), rounds - 1L))

  proposal <- Reduce(`+`, lapply(peaks, function(p) {
    d <- backsolve(p$root, t(sweep(draws, 2, p$z)), transpose = TRUE)
    (1 + colSums(d^2) / 5)^(-4) / prod(diag(p$root))
  }))
  log_weight <- -cost - log(proposal)
  weight <- exp(log_weight - max(log_weight)); keep <- weight >= sort(weight, decreasing = TRUE)[10] & weight > 0 | weight > 1e-3
  weight <- weight[keep] / sum(weight[keep])
  theta <- t(apply(draws[keep, , drop = FALSE], 1, theta_from_z, P = P))

  quantiles <- function(x) { o <- order(x); approx(cumsum(weight[o]) - weight[o] / 2, x[o], c(0.025, 0.975), rule = 2, ties = "ordered")$y }
  q <- apply(theta[, 1:2], 2, quantiles)
  as_fit(shape(), P$series, theta, unname(colSums(weight * theta[, 1:2])), q[1, ], q[2, ], weight = weight, n_par = 5L)
}

add_oscillator_start <- function(theta) lapply(c(0.1, 0.4), function(damping) c(theta, ln_damping = log(damping), ln_power = log(0.3)))

#' The oscillator at each frequency of the grid; the best one is kept.
fit_oscillator <- function(series, theta, omegas = 2 * pi * FREQUENCIES, adaptive = FALSE) {
  fits <- lapply(omegas, function(omega) fit_shape(shape(omega, adaptive = adaptive), series, add_oscillator_start(theta)))
  fits <- Filter(Negate(is.null), fits)
  if (length(fits)) fits[[which.min(vapply(fits, `[[`, 0, "value"))]]
}

#' Keep an extension only if its evidence is enough.
gated <- function(extended, simple) {
  open <- !is.null(extended) && 2 * (simple$value - extended$value) >= LR_MIN
  c(if (open) extended else simple, open = open)
}

#' Two regimes (rest and another) with their own targets, if one change of regime improves the likelihood enough.
fit_regimes <- function(series, simple, base) {
  t <- as.list(base$theta[1, ])
  m3 <- list(p = list(kp = exp(-t$ln_tau_p), ks = exp(-t$ln_tau_s), lR = exp(t$ln_lR)))
  change <- tryCatch(cp_search(series, m3, min_gain = GAIN_MIN), error = function(e) NULL)
  if (is.null(change)) return(c(simple, regimes_open = FALSE))
  target <- c(change$mu_p, change$mu_s)
  if (prod(target) > 0) target <- c(-0.1, 0.1) * sign(target[2] - target[1] + 1e-9)
  start <- replace(simple$theta[1, ], c("ln_sig2", "nu0"), c(log(change$sig2), change$nu0))
  typical <- replace(start, "ln_tau_p", log(5))                       # tau_p absorbs the change of regime in the simple model
  extra <- c(target_p = pmax(pmin(target[1], 3), -3), target_s = pmax(pmin(target[2], 3), -3), stay_0 = 7, stay_1 = 7)
  fit <- fit_shape(modifyList(simple$shape, list(regimes = TRUE)), series, list(c(start, extra), c(typical, extra)))
  if (is.null(fit)) c(simple, regimes_open = FALSE) else c(fit, regimes_open = TRUE)
}

#' Production and the ten candidates for one RR series. `seconds` is the time of each step.
fit_models <- function(rr) {
  series <- prepare_series(rr); fits <- list(); clock <- list()
  timed <- function(name, expr) { clock[[name]] <<- system.time(value <- expr)[["elapsed"]]; value }

  map       <- timed("map", fit_map(series))
  blocks    <- timed("blocks", fit_blocks(series))
  two_stage <- fit_two_stage(series, blocks)
  fits[["production"]] <- fit_from_z(map$z, map$cov$laplace, map$P)
  fits[["two-stage"]]  <- fit_from_z(two_stage$z, two_stage$cov$laplace, map$P)
  fits[["hybrid"]]     <- choose_hybrid(fits[["production"]], fits[["two-stage"]], map, blocks)
  fits[["averaged"]]   <- timed("averaged", fit_averaged(map))

  start <- fits[["production"]]$theta[1, ]
  dispersed <- lapply(map$P$starts, theta_from_z, P = map$P)
  if (start[["ln_lR"]] > 5) start <- dispersed[[1]]                   # production took the whole signal for jitter: no place to start from
  m3 <- timed("m3", fit_shape(shape(), series, list(start)))          # M3 on the joint objective, the reference of the gates
  fits[["adaptive"]]    <- timed("adaptive", fit_shape(shape(adaptive = TRUE), series, c(list(start), dispersed)))
  fits[["oscillator"]]  <- timed("oscillator", fit_oscillator(series, start))
  fits[["oscillator?"]] <- gated(fits[["oscillator"]], m3)
  both <- timed("oscillator + adaptive", fit_oscillator(series, fits[["adaptive"]]$theta[1, ], fits[["oscillator"]]$shape$omega, adaptive = TRUE))
  fits[["oscillator? + adaptive"]] <- gated(both, fits[["adaptive"]])

  modulation <- c(ln_tau_amp = log(60), ln_sd_amp = log(0.5))
  amplitude_starts <- function(theta) lapply(c(min(theta[["ln_tau_p"]], log(15)), log(4)),   # the amplitude must be slower than the fast drive
                                             function(ln_tau_p) c(replace(theta, "ln_tau_p", ln_tau_p), modulation))
  fits[["amplitude"]] <- timed("amplitude", fit_shape(shape(amplitude = TRUE), series, amplitude_starts(start)))
  o <- fits[["oscillator"]]
  fits[["amplitude + oscillator"]] <- timed("amplitude + oscillator",
    fit_shape(shape(o$shape$omega, amplitude = TRUE), series, amplitude_starts(o$theta[1, ])))
  fits[["regimes? + oscillator?"]] <- timed("regimes", fit_regimes(series, fits[["oscillator?"]], m3))
  structure(fits[MODELS], seconds = unlist(clock))
}

#' What a fit says about every beat of `rr` (by default its own series), with its parameters fixed.
predict_beats <- function(fit, rr = fit$series$dy) {
  gate <- gate_multiplier(rr, fit$series$control)
  runs <- lapply(seq_len(nrow(fit$theta)), function(i) as.data.table(run_filter(fit$theta[i, ], fit$shape, fit$series, rr, gate, full = TRUE)[-1]))
  if (length(runs) == 1) return(runs[[1]][, gate := gate])

  average <- function(column) as.numeric(vapply(runs, `[[`, numeric(length(rr)), column) %*% fit$weight)
  variance <- function(x, v) { M <- vapply(runs, `[[`, numeric(length(rr)), x); average(v) + as.numeric(M^2 %*% fit$weight) - average(x)^2 }
  L <- vapply(runs, `[[`, numeric(length(rr)), "logdens"); top <- do.call(pmax, as.data.frame(L))
  data.table(logdens = top + log(as.numeric(exp(L - top) %*% fit$weight)), pit = average("pit"),
             x_p = average("x_p"), x_s = average("x_s"), v_p = variance("x_p", "v_p"), v_s = variance("x_s", "v_s"), gate = gate)
}


# ---- Simulated recordings ------------------------------------------------------------------------------------------------
# The physiological generator (of saipai and asym) shares nothing with M3: tones with coloured noise, a respiratory modulation proportional to
# the vagal tone, low-pass effectors with delays, and integrate-and-fire beats. It has true states, but no true tau_p or tau_s.
STATIONARY <- c("right", "breathing", "amplitude", "breathing + amplitude", "physiological rest")
CASES <- c("right", "breathing", "amplitude", "breathing + amplitude", "drift", "exercise", "artifacts", "outside",
           "physiological rest", "physiological tilt", "physiological vagal")

simulate_physiology <- function(seed, vagal_step, sympathetic_step, duration_s = 600, change_at = 300, h = 0.05) {
  set.seed(seed)
  time <- seq(-300, duration_s, by = h); n <- length(time)            # 300 s of settling
  low_pass <- function(x, corner) { a <- exp(-2 * pi * corner * h); as.numeric(stats::filter((1 - a) * x, a, method = "recursive", init = x[1])) }
  delay    <- function(x, seconds) { k <- round(seconds / h); c(rep(x[1], k), x[seq_len(n - k)]) }
  noise    <- function(corner, cv) { x <- low_pass(low_pass(rnorm(n), corner), corner); cv * (x - mean(x)) / sd(x) }
  wave     <- function(f) sin(2 * pi * f * time + runif(1, 0, 2 * pi))
  ramp     <- plogis((time - change_at) / (20 / 4.4))

  vagal       <- 1 + vagal_step * ramp + noise(0.03, 0.10)
  sympathetic <- 1 + sympathetic_step * ramp + noise(0.01, 0.10) + 0.08 * wave(runif(1, 0.08, 0.12))
  breath      <- 1 + runif(1, 0.1, 0.3) * wave(runif(1, 0.20, 0.33))
  corner_v    <- runif(1, 0.15, 0.40); corner_s <- runif(1, 0.015, 0.03)
  vagal_rate       <- runif(1, 25, 40) / 60 * delay(low_pass(vagal * breath, corner_v), 0.3)
  sympathetic_rate <- runif(1, 5, 15) / 60 * delay(low_pass(low_pass(sympathetic, corner_s), corner_s), 2)
  rate <- runif(1, 95, 110) / 60 - vagal_rate + sympathetic_rate

  keep <- time >= 0; time <- time[keep]; phase <- cumsum(rate[keep] * h)
  thresholds <- cumsum(1 + rnorm(ceiling(max(phase)), 0, 0.01)); thresholds <- thresholds[thresholds < max(phase)]
  beats <- approx(phase, time, xout = thresholds)$y; beats <- beats[is.finite(beats)]
  at_beats <- function(x) approx(time, x[keep], xout = beats[-1])$y
  data.table(rr = diff(beats), x_p = at_beats(vagal_rate), x_s = at_beats(sympathetic_rate))
}

#' One recording of `case`: list(data = (rr, x_p, x_s at the beats), ln_tau). Cases in STATIONARY can be made longer and cut into two halves.
simulate_case <- function(case, seed, duration_s = 600) {
  physiology <- function(...) list(data = simulate_physiology(seed, ..., duration_s = duration_s), ln_tau = c(tau_p = NA, tau_s = NA))
  switch(case,
    "physiological rest"  = physiology(0, 0),
    "physiological tilt"  = physiology(-0.4, 0.6),
    "physiological vagal" = physiology(-0.4, 0),
    "breathing + amplitude" = {
      set.seed(seed)
      tau_p <- log_uniform(3, 6); tau_s <- log_uniform(100, 300)
      lp <- log_uniform(1, 4); sig2 <- log_uniform(2.5e-4, 1.4e-3); lR <- log_uniform(0.005, 0.05); nu0 <- runif(1, 1.0, 1.3)
      breath <- list(alpha = 0.18, f_hz = runif(1, 0.18, 0.32), lo = lp * runif(1, 0.5, 1.5))
      fast <- function(time) ou_path(time, tau_p, sqrt(lp * sig2)) * exp(ou_path(time, 60, 0.5) - 0.25)
      x <- simulate_rr_osc(duration_s, 1 / tau_p, 1 / tau_s, 1e-8, sig2, lR, nu0 = nu0, seed = sample.int(1e8, 1), osc = breath, m_p_fun = fast)
      list(data = x[, .(rr, x_p = x_p + z1, x_s)], ln_tau = c(tau_p = log(tau_p), tau_s = log(tau_s)))
    },
    simulate_scenario(case, seed, duration_s))
}
