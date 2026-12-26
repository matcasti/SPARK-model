# ==============================================================================
# experiments/optimizers/lib.R -- EXPERIMENTAL (not part of the pipeline or the manuscript).
#
#   make_problem()      one recording: the M3 objective and its exact gradient in prior-whitened coordinates
#   STRATEGIES          the optimizers compared; all minimize the same function from the same starts
#   lattice_reference() independent search for the global optimum (dense lattice + polish)
#
# Coordinates z are the production ones (engine: .whitened_map): z1 ~ ln tau_p, z2 ~ ln ln(tau_s / tau_p), z3 = ln lambda_R.
# ==============================================================================
Rcpp::sourceCpp("experiments/optimizers/filter_ad.cpp")


# ---- The objective ------------------------------------------------------------------------------------------
#' Artifact multiplier of each beat (as in the engine).
gate_multiplier <- function(dy, control) {
  n <- length(dy)
  jump <- abs(diff(dy)) / pmax(dy[-n], 1e-6)
  largest <- pmax(c(0, jump), c(jump, 0))
  pmin(1 + (largest / control$jump_threshold)^control$jump_power, 1e10)
}

#' Parameters at z, and their derivatives with respect to z (rows kp, ks, lR).
physical <- function(z, priors) {
  sd_p <- priors$sigma_log_tau_p
  d0   <- priors$log_tau_s_mu - priors$log_tau_p_mu
  sd_d <- sqrt(sd_p^2 + priors$sigma_log_tau_s^2) / d0

  ln_tau_p <- priors$log_tau_p_mu + sd_p * z[1]
  d        <- d0 * exp(sd_d * z[2])                                 # ln(tau_s / tau_p)
  ln_tau_s <- ln_tau_p + d

  d_ln_tau <- rbind(p = c(sd_p, 0, 0), s = c(sd_p, sd_d * d, 0))
  kp <- exp(-ln_tau_p); ks <- exp(-ln_tau_s); lR <- exp(z[3])
  list(kp = kp, ks = ks, lR = lR, ln_tau = c(p = ln_tau_p, s = ln_tau_s), d_ln_tau = d_ln_tau,
       seeds = rbind(-kp * d_ln_tau["p", ], -ks * d_ln_tau["s", ], c(0, 0, lR)))
}

#' Log-prior of M3 (engine: .log_prior_terms) and its gradient in z. `fl` is the output of the likelihood.
log_prior <- function(par, fl, dy_median, priors, gradient = FALSE) {
  e_p <- (par$ln_tau[["p"]] - priors$log_tau_p_mu) / priors$sigma_log_tau_p
  e_s <- (par$ln_tau[["s"]] - priors$log_tau_s_mu) / priors$sigma_log_tau_s

  ln_jitter <- 0.5 * log(fl$sig2 * par$lR * dy_median) - log(fl$nu0)
  e_j <- (ln_jitter - priors$log_jit_mu) / priors$sigma_log_jit

  ratio <- par$ks / par$kp                                          # U = (1 - ratio) / (1 + ratio)
  value <- -0.5 * (e_p^2 + e_s^2 + e_j^2) +
    priors$alpha_minus_1 * log((1 - ratio) / (1 + ratio)) + priors$beta_minus_1 * log(2 * ratio / (1 + ratio))
  if (!gradient) return(value)

  d_ln_ratio  <- par$d_ln_tau["p", ] - par$d_ln_tau["s", ]
  d_ln_jitter <- 0.5 * (fl$d_sig2 / fl$sig2 + c(0, 0, 1)) - fl$d_nu0 / fl$nu0
  d_topology  <- (-priors$alpha_minus_1 * 2 * ratio / (1 - ratio^2) + priors$beta_minus_1 / (1 + ratio)) * d_ln_ratio
  grad <- -e_p / priors$sigma_log_tau_p * par$d_ln_tau["p", ] - e_s / priors$sigma_log_tau_s * par$d_ln_tau["s", ] -
    e_j / priors$sigma_log_jit * d_ln_jitter + d_topology
  list(value = value, grad = grad)
}

#' One recording as an optimization problem: value f(z), gradient g(z), counters of both.
#' @param m     beats per block (1 = production)
#' @param temper  power of the likelihood (1 = production)
#' @param weight  optional weights of the beats (default: 1, and 0 for gated artifacts, as in production)
make_problem <- function(series, m = 1L, temper = 1, weight = NULL) {
  dy <- series$dy; priors <- series$priors; lp <- priors$energy_ratio
  gate <- gate_multiplier(dy, series$control)
  usable <- as.numeric(gate < series$control$lik_gate_max)
  if (sum(usable) < 2) usable[] <- 1
  weight <- if (is.null(weight)) usable else weight * usable
  dy_median <- median(dy)
  count <- new.env(); count$f <- 0L; count$g <- 0L

  f <- function(z) {
    count$f <- count$f + 1L
    par <- physical(z, priors)
    if (!all(is.finite(unlist(par[c("kp", "ks", "lR")]))) || par$ks <= 0 || par$kp <= par$ks || par$lR <= 0) return(1e12)
    fl <- loglik_cpp(dy, gate, weight, m, par$kp, par$ks, lp, par$lR)
    if (!is.finite(fl$LL_star) || !is.finite(fl$nu0) || fl$nu0 <= 0) return(1e12)
    value <- -(temper * fl$LL_star + log_prior(par, fl, dy_median, priors))
    if (is.finite(value)) value else 1e12
  }
  g <- function(z) {
    count$g <- count$g + 1L
    par <- physical(z, priors)
    fl <- loglik_grad_cpp(dy, gate, weight, m, par$kp, par$ks, lp, par$lR, par$seeds)
    grad <- -(temper * fl$d_LL + log_prior(par, fl, dy_median, priors, gradient = TRUE)$grad)
    ifelse(is.finite(grad), grad, 0)
  }
  scores <- function(z) {
    par <- physical(z, priors)
    loglik_grad_cpp(dy, gate, weight, m, par$kp, par$ks, lp, par$lR, par$seeds, by_beat = TRUE)$scores
  }
  loglik_gradient <- function(z) {
    par <- physical(z, priors)
    loglik_grad_cpp(dy, gate, weight, m, par$kp, par$ks, lp, par$lR, par$seeds)$d_LL
  }
  starts <- lapply(.m3_starts(priors, series$control), .whitened_map(priors)$from)
  list(f = f, g = g, scores = scores, loglik_gradient = loglik_gradient, starts = starts, count = count, priors = priors, series = series)
}

#' Hessian from central differences of an exact gradient.
hessian_from_gradient <- function(gradient, z, step = 1e-4) {
  H <- vapply(1:3, function(i) { e <- replace(numeric(3), i, step); (gradient(z + e) - gradient(z - e)) / (2 * step) }, numeric(3))
  (H + t(H)) / 2
}


# ---- Optimizers -------------------------------------------------------------------------------------------------
#' Run `optimizer(start)` from several starts; keep the lowest value (earliest start within 0.01, as in production).
best_of <- function(starts, optimizer) {
  runs <- lapply(starts, function(z) tryCatch(optimizer(z), error = function(e) NULL))
  values <- vapply(runs, function(r) if (is.null(r) || !is.finite(r$value) || r$value >= 1e11) Inf else r$value, numeric(1))
  if (!any(is.finite(values))) return(NULL)
  runs[[which(values <= min(values) + 0.01)[1]]]
}

bfgs <- function(f, g = NULL) function(z) optim(z, f, g, method = "BFGS", control = list(maxit = 1000))[c("par", "value")]

port <- function(f, g, h = NULL) function(z) {
  o <- nlminb(z, f, g, h, control = list(iter.max = 500, eval.max = 1000))
  list(par = o$par, value = o$objective)
}

#' Differential evolution (rand/1/bin) in a wide box around the priors; the best member is polished with PORT.
differential_evolution <- function(P, size = 30L, generations = 40L, lower = c(-12, -8, -16), upper = c(16, 5, 4)) {
  pop <- matrix(runif(3 * size, lower, upper), nrow = 3)
  value <- apply(pop, 2, P$f)
  for (generation in seq_len(generations)) for (i in seq_len(size)) {
    pick <- sample.int(size, 3)
    trial <- pop[, pick[1]] + 0.7 * (pop[, pick[2]] - pop[, pick[3]])
    keep <- runif(3) > 0.9; keep[sample.int(3, 1)] <- FALSE
    trial[keep] <- pop[keep, i]
    trial <- pmin(pmax(trial, lower), upper)
    v <- P$f(trial)
    if (v <= value[i]) { pop[, i] <- trial; value[i] <- v }
  }
  port(P$f, P$g)(pop[, which.min(value)])
}

#' The production objective through the production filter, in z.
engine_objective <- function(P) function(z) {
  p <- .whitened_map(P$priors)$to(z)
  variant_objective(.par_to_theta(p), P$series$dy, model_spec("M3"), P$priors, P$series$control)
}

STRATEGIES <- list(
  "production"            = function(P) best_of(P$starts, bfgs(engine_objective(P))),
  "2-state filter"        = function(P) best_of(P$starts, bfgs(P$f)),
  "BFGS + exact gradient" = function(P) best_of(P$starts, bfgs(P$f, P$g)),
  "PORT + exact gradient" = function(P) best_of(P$starts, port(P$f, P$g)),
  "PORT + Hessian"        = function(P) best_of(P$starts, port(P$f, P$g, function(z) hessian_from_gradient(P$g, z))),
  "PORT, one start"       = function(P) best_of(P$starts[1], port(P$f, P$g)),
  "evolution + PORT"      = function(P) differential_evolution(P)
)


# ---- Independent reference ----------------------------------------------------------------------------------------
#' Dense lattice over a box far wider than the priors; every local minimum of the lattice (at most `polish`, best first) is polished.
#' It uses none of the designed starts, so it can contradict them.
lattice_reference <- function(P, tau_p = c(0.05, 60), tau_s = c(3, 5000), lR = c(1e-7, 30), n = c(24L, 20L, 18L), polish = 12L) {
  axis <- function(range, k) seq(log(range[1]), log(range[2]), length.out = k)
  a <- axis(tau_p, n[1]); b <- axis(tau_s, n[2]); c <- axis(lR, n[3])
  nodes <- as.matrix(expand.grid(p = a, s = b, r = c))
  from <- .whitened_map(P$priors)$from
  node_z <- function(x) from(c(kp = exp(-x[[1]]), ks = exp(-x[[2]]), lR = exp(x[[3]])))
  value <- array(apply(nodes, 1, function(x) if (x[[2]] > x[[1]] + 0.05) P$f(node_z(x)) else 1e12), n)

  is_minimum <- array(value < 1e11, n)
  for (axis_id in 1:3) for (shift in c(-1L, 1L)) {
    index <- lapply(n, seq_len)
    moved <- index[[axis_id]] + shift
    inside <- moved >= 1L & moved <= n[axis_id]
    here <- there <- index
    here[[axis_id]] <- index[[axis_id]][inside]; there[[axis_id]] <- moved[inside]
    ok <- array(TRUE, n)
    ok[here[[1]], here[[2]], here[[3]]] <- value[here[[1]], here[[2]], here[[3]]] <= value[there[[1]], there[[2]], there[[3]]]
    is_minimum <- is_minimum & ok
  }
  candidates <- which(is_minimum); candidates <- head(candidates[order(value[candidates])], polish)
  runs <- lapply(candidates, function(i) tryCatch(port(P$f, P$g)(node_z(nodes[i, ])), error = function(e) NULL))
  runs <- Filter(Negate(is.null), runs)
  best <- runs[[which.min(vapply(runs, `[[`, numeric(1), "value"))]]
  c(best, list(basins = length(candidates)))
}
