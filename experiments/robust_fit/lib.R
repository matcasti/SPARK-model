# ==============================================================================
# experiments/robust_fit/lib.R -- EXPERIMENTAL (not part of the pipeline or the manuscript).
#
#   fit_map(), fit_blocks(), fit_two_stage(), fit_tempered(), fit_bagged()   the estimators: z and its covariance(s)
#   simulate_scenario()                                       seven situations, one where the model is right
#   heldout_scores(), add_artifacts()                         checks that need no truth (real recordings)
#
# Every estimator uses the priors, the spectral anchor and the filter of M3. They differ only in how the
# likelihood is used. z are the production coordinates (experiments/optimizers/lib.R).
# ==============================================================================
source("experiments/optimizers/lib.R")

BLOCK_S <- 4                        # block length (s) of the block likelihood: about one breath
BATCH_S <- 30                       # batch length (s) for the variance of the score and for the bootstrap
N_BAG   <- 40L                      # bootstrap refits


# ---- Pieces shared by the estimators ----------------------------------------------------------------------------
minimize <- function(P, starts = P$starts) best_of(starts, bfgs(P$f, P$g))

block_beats <- function(dy, seconds = BLOCK_S) max(1L, as.integer(round(seconds / median(dy))))

batches <- function(dy, seconds = BATCH_S) as.integer((cumsum(dy) - dy[1]) %/% seconds) + 1L

#' Inverse of a symmetric matrix whose eigenvalues are floored, so that a flat direction gives a wide interval, not a failure.
safe_inverse <- function(M, floor = 1e-3) {
  e <- eigen((M + t(M)) / 2, symmetric = TRUE)
  e$vectors %*% (t(e$vectors) / pmax(e$values, floor))
}

#' Curvature of the log-likelihood (H), variance of its score over batches (J), and curvature of the whole objective.
information <- function(P, z) {
  by_batch <- rowsum(P$scores(z), batches(P$series$dy))
  list(H = -hessian_from_gradient(P$loglik_gradient, z), J = crossprod(by_batch), total = hessian_from_gradient(P$g, z))
}

#' Three covariance matrices of z:
#'   laplace   inverse curvature of the objective (production)
#'   sandwich  sampling variance of the estimate when the model may be wrong
#'   adjusted  posterior variance with the likelihood curvature replaced by H J^-1 H, the prior curvature unchanged
covariances <- function(info) {
  laplace <- safe_inverse(info$total)
  robust_curvature <- info$H %*% safe_inverse(info$J) %*% info$H
  list(laplace = laplace,
       sandwich = laplace %*% info$J %*% laplace,
       adjusted = safe_inverse(robust_curvature + info$total - info$H))
}


# ---- Estimators ---------------------------------------------------------------------------------------------------
#' Production: maximum a posteriori, beat by beat, with the optimizer of the pipeline. (From the same starts, `minimize`, which uses exact
#' gradients, sometimes stops at a worse optimum when respiration is marked.)
fit_map <- function(series) {
  P <- make_problem(series); spec <- model_spec("M3")
  par <- unpack_theta(optimize_spec(series, spec)$par, spec, series$priors$energy_ratio)
  z <- unname(.whitened_map(series$priors)$from(c(ks = par$ks, kp = par$kp, lR = par$lR)))
  info <- information(P, z)
  list(z = z, P = P, info = info, cov = covariances(info))
}

#' Block likelihood: only the times of every m-th beat are predicted, averaged over the m possible starting beats.
#' It is the exact likelihood of the thinned series, and it hardly sees what happens within one breath.
fit_blocks <- function(series, seconds = BLOCK_S) {
  P <- make_problem(series, m = block_beats(series$dy, seconds)); best <- minimize(P)
  list(z = best$par, cov = covariances(information(P, best$par)))
}

#' Two stages (added after the development run): the time constants from the block likelihood; then, with those fixed, the
#' beat-to-beat noise lambda_R from the production objective, which is the one that sees single beats.
fit_two_stage <- function(series, blocks) {
  P <- make_problem(series)
  noise <- optimize(function(ln_lR) P$f(c(blocks$z[1:2], ln_lR)), log(c(1e-7, 30)))$minimum
  list(z = c(blocks$z[1:2], noise), cov = blocks$cov["laplace"])
}

#' Tempered likelihood: LL^w with w = trace(H) / trace(J), at most 1. When the model is right H = J and w = 1.
fit_tempered <- function(series, map) {
  scale <- c(1, 1, 2 * series$priors$sigma_log_jit)^2                # z3 in units of its prior SD, like z1 and z2
  w <- sum(diag(map$info$H) * scale) / sum(diag(map$info$J) * scale)
  w <- min(1, max(0.05, w))
  P <- make_problem(series, temper = w); best <- minimize(P, c(list(map = map$z), P$starts))
  list(z = best$par, cov = list(laplace = safe_inverse(hessian_from_gradient(P$g, best$par))), w = w)
}

#' Bagged posterior: refits with random exponential weights on 30-s batches; the mean, and the within + between variance.
fit_bagged <- function(series, map, n = N_BAG) {
  batch <- batches(series$dy)
  refit <- function(i) {
    w <- rexp(max(batch)); w <- w / mean(w)
    P <- make_problem(series, weight = w[batch])
    minimize(P, list(map$z))$par
  }
  Z <- do.call(rbind, lapply(seq_len(n), refit))
  list(z = colMeans(Z), cov = list(bagged = cov(Z) + map$cov$laplace, bootstrap = cov(Z)))
}

#' No data at all: the mode of the time-constant priors. An estimator that cannot beat it adds nothing.
fit_prior <- function(series, map) list(z = c(0, 0, map$z[3]), cov = list(prior = diag(c(1, 1, map$cov$laplace[3, 3]))))

#' All estimators. `bagging = FALSE` leaves out the slowest one, which the development run ruled out.
fit_all <- function(series, bagging = TRUE) {
  map <- fit_map(series); blocks <- fit_blocks(series)
  fits <- list(production = map, blocks = blocks, `two-stage` = fit_two_stage(series, blocks),
               tempered = fit_tempered(series, map), prior = fit_prior(series, map))
  if (bagging) fits$bagged <- fit_bagged(series, map)
  fits
}

#' One row per estimator and covariance: ln tau and its 95% interval.
tau_table <- function(fits, priors) {
  rbindlist(lapply(names(fits), function(name) {
    fit <- fits[[name]]; par <- physical(fit$z, priors)
    rbindlist(lapply(names(fit$cov), function(interval) {
      se <- sqrt(pmax(diag(par$d_ln_tau %*% fit$cov[[interval]] %*% t(par$d_ln_tau)), 0))
      data.table(estimator = name, interval = interval, tau = c("tau_p", "tau_s"), estimate = unname(par$ln_tau),
                 lower = unname(par$ln_tau - 1.96 * se), upper = unname(par$ln_tau + 1.96 * se))
    }))
  }))
}

#' Filtered states at z, with the production filter.
states_at <- function(series, z) {
  par <- physical(z, series$priors)
  filter_eval(series$dy, par$kp, par$ks, series$priors$energy_ratio, par$lR, series$control, full = TRUE)
}


# ---- Simulated situations -------------------------------------------------------------------------------------------
SCENARIOS <- c("right", "breathing", "amplitude", "drift", "exercise", "artifacts", "outside")

log_uniform <- function(from, to) exp(runif(1, log(from), log(to)))

ou_path <- function(time, tau, sd) {
  a <- exp(-(time[2] - time[1]) / tau)
  as.numeric(stats::filter(rnorm(length(time), 0, sd * sqrt(1 - a^2)), a, method = "recursive", init = rnorm(1, 0, sd)))
}

#' Premature beats followed by a pause (share `ectopic`), then missed detections (share `missed`, two intervals merged).
add_artifacts <- function(x, ectopic = 0.01, missed = 0.005) {
  x <- copy(x); n <- nrow(x)
  early <- sample(5:(n - 5), max(1, round(ectopic * n)))
  shift <- runif(length(early), 0.25, 0.40) * x$rr[early]
  x[early, rr := rr - shift]; x[early + 1L, rr := rr + shift]
  lost <- sort(sample(setdiff(5:(n - 5), c(early, early + 1L)), max(1, round(missed * n))))
  merged <- x$rr; merged[lost + 1L] <- merged[lost + 1L] + merged[lost]
  x[, rr := merged]
  x[-lost]
}

#' One recording: `data` (rr, x_p, x_s at the beats) and the true ln tau.
simulate_scenario <- function(scenario, seed, duration_s = 600) {
  set.seed(seed)
  outside <- scenario == "outside"; wide <- grepl(" wide$", scenario)   # "wide": true tau_p from half to twice the prior interval
  tau_p <- if (outside) log_uniform(8, 15) else if (wide) log_uniform(1.5, 12) else log_uniform(3, 6)
  tau_s <- if (outside) log_uniform(30, 70) else log_uniform(100, 300)
  lp <- log_uniform(1, 4); sig2 <- log_uniform(2.5e-4, 1.4e-3); lR <- log_uniform(0.005, 0.05); nu0 <- runif(1, 1.0, 1.3)
  noise_seed <- sample.int(1e8, 1)
  core <- function(...) simulate_rr(duration_s, nu0 = nu0, kp = 1 / tau_p, ks = 1 / tau_s, sig2 = sig2, lR = lR, seed = noise_seed, ...)

  data <- switch(sub(" wide$", "", scenario),
    right = , outside = core(lp = lp),
    artifacts = add_artifacts(core(lp = lp)[, .(rr, x_p, x_s)]),
    breathing = {                                                     # respiratory oscillation in the vagal drive
      breath <- list(alpha = 0.18, f_hz = runif(1, 0.18, 0.32), lo = lp * runif(1, 0.5, 1.5))
      simulate_rr_osc(duration_s, 1 / tau_p, 1 / tau_s, lp, sig2, lR, nu0 = nu0, seed = noise_seed, osc = breath)[, x_p := x_p + z1]
    },
    amplitude = {                                                     # amplitude of the fast drive varies slowly (log-SD 0.5, 60 s)
      fast <- function(time) ou_path(time, tau_p, sqrt(lp * sig2)) * exp(ou_path(time, 60, 0.5) - 0.25)
      core(lp = 1e-8, m_p = fast)
    },
    drift = { slope <- sample(c(-1, 1), 1) * runif(1, 0.1, 0.2) / duration_s; core(lp = lp, m_s = function(t) slope * t) },
    exercise = sim_exercise(seed, kp = 1 / tau_p, ks = 1 / tau_s, noise_seed = noise_seed, nu0 = nu0, sig2 = sig2, lp = lp, lR = lR))
  list(data = data[, .(rr, x_p, x_s)], ln_tau = c(tau_p = log(tau_p), tau_s = log(tau_s)))
}


# ---- Checks without a truth ------------------------------------------------------------------------------------------
#' Fit on the first 70%, predict the rest: mean log predictive density per prediction (nats), for the next beat and for the
#' end of the next block. nu0 and sig2 come from the first 70%.
heldout_scores <- function(series, z, share = 0.7) {
  dy <- series$dy; priors <- series$priors
  par <- physical(z, priors); gate <- gate_multiplier(dy, series$control)
  usable <- as.numeric(gate < series$control$lik_gate_max)
  first <- seq_len(floor(share * length(dy)))
  fl <- loglik_cpp(dy[first], gate[first], usable[first], 1L, par$kp, par$ks, priors$energy_ratio, par$lR)
  score <- function(m) mean(unlist(lapply(seq_len(m) - 1L, function(offset) {
    r <- innovations_cpp(dy, gate, usable, m, offset, par$kp, par$ks, priors$energy_ratio, par$lR)
    keep <- r$last >= length(first) + m & r$weight > 0
    dnorm(r$v0 - fl$nu0 * r$vv, 0, sqrt(r$S * fl$sig2), log = TRUE)[keep] + log(fl$nu0)
  })))
  c(next_beat = score(1L), next_block = score(block_beats(dy)))
}
