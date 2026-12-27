# ==============================================================================
# experiments/reparam/lib.R -- EXPERIMENTAL (README.md). Point estimates of M3 in other coordinates, and the importance-sampled posterior mean.
# Source after analysis/00_setup.R and experiments/cir/lib.R (cir_run: the M3 filter with fixed nu0 / sigma^2 for held-out scoring).
#   f0()          production negative log-posterior in physical parameters
#   fit_coord()   mode with an added log-Jacobian (C0, C2, C3, C5) using the production optimizer
#   fit_pmean()   C4: posterior mean of (ln tau_s, ln tau_p, ln lR) by importance sampling around the C0 mode
# ==============================================================================
f0 <- function(series, ks, kp, lR) {
  if (!all(is.finite(c(ks, kp, lR))) || ks <= 0 || kp <= ks || lR <= 0) return(1e12)
  fl <- filter_eval(series$dy, kp, ks, series$priors$energy_ratio, lR, series$control); if (!is.finite(fl$LL_star)) return(1e12)
  pen <- .log_prior_terms(c(ks = ks, kp = kp, lR = lR), fl, series$dy, series$priors)
  v <- -(fl$LL_star + pen$tau_s + pen$tau_p + pen$topology + pen$lR); if (is.finite(v)) v else 1e12
}
LOGJAC <- list(C0 = function(ks, kp, lR) 0,
               C2 = function(ks, kp, lR) log(ks) + log(kp) - log(lR),
               C3 = function(ks, kp, lR) -log(ks) - log(kp),
               C5 = function(ks, kp, lR) { U <- (kp - ks) / (kp + ks); log(2 * U / (1 + U)) })
fit_coord <- function(series, name) { lj <- LOGJAC[[name]]
  o <- .optimize_m3(function(ks, kp, lR) { v <- f0(series, ks, kp, lR); if (v >= 1e11) v else v - lj(ks, kp, lR) }, series$priors, series$control)
  if (is.null(o)) NULL else list(method = name, ks = o$par[["ks"]], kp = o$par[["kp"]], lR = o$par[["lR"]]) }

#' omega = (ln tau_s, ln tau_p, ln lR) <-> physical
om_to <- function(w) c(ks = exp(-w[1]), kp = exp(-w[2]), lR = exp(w[3]))
fit_pmean <- function(series, mode, n = 400, df = 5, seed = 1) {
  g <- function(w) { p <- om_to(w); f0(series, p[["ks"]], p[["kp"]], p[["lR"]]) }
  w0 <- c(-log(mode$ks), -log(mode$kp), log(mode$lR)); v0 <- g(w0)
  H <- tryCatch(numDeriv::hessian(g, w0), error = function(e) NULL); if (is.null(H) || any(!is.finite(H))) return(NULL)
  e <- eigen((H + t(H)) / 2, symmetric = TRUE); S <- e$vectors %*% diag(1 / pmax(e$values, 1e-3)) %*% t(e$vectors)
  L <- t(chol(S)); W <- with_seed(seed, { z <- matrix(rnorm(3 * n), n); u <- rchisq(n, df) / df; sweep(z %*% t(L) / sqrt(u), 2, w0, "+") })
  ldq <- apply(W, 1, function(w) { d <- w - w0; -0.5 * (df + 3) * log1p(drop(t(d) %*% solve(S, d)) / df) })
  lw <- -vapply(seq_len(n), function(i) g(W[i, ]), numeric(1)) + v0 - ldq; lw[!is.finite(lw)] <- -Inf
  wt <- exp(lw - max(lw)); wt <- wt / sum(wt); ess <- 1 / sum(wt^2)
  m <- colSums(W * wt); q <- function(j, a) { o <- order(W[, j]); W[o, j][which(cumsum(wt[o]) >= a)[1]] }
  p <- om_to(m); laplace_sd <- sqrt(diag(S))
  list(method = "C4", ks = p[["ks"]], kp = p[["kp"]], lR = p[["lR"]], ess = ess,
       ci_ln_tau_s = c(q(1, .025), q(1, .975)), ci_ln_tau_p = c(q(2, .025), q(2, .975)),
       laplace_ln_tau_s = w0[1] + c(-1.96, 1.96) * laplace_sd[1], laplace_ln_tau_p = w0[2] + c(-1.96, 1.96) * laplace_sd[2])
}

#' All methods on one prepared series: list of parameter sets (NULL when a method fails).
fit_all <- function(series) { m <- lapply(setNames(names(LOGJAC), names(LOGJAC)), function(nm) tryCatch(fit_coord(series, nm), error = function(e) NULL))
  m$C4 <- if (is.null(m$C0)) NULL else tryCatch(fit_pmean(series, m$C0), error = function(e) NULL); m }
run_params <- function(series, p, full = TRUE, nu0_fixed = -1, sig2_fixed = -1) cir_run(series$dy, series$control, p$kp, p$ks, series$priors$energy_ratio, p$lR, 0, full, nu0_fixed, sig2_fixed)
