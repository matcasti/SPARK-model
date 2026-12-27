# ==============================================================================
# experiments/conditioning/lib.R -- EXPERIMENTAL (README.md). Analytic information of M3.
#
# The rate series y_k = 1 / RR_k is treated as the beat-averaged pacing rate nu0 - x_p + x_s sampled at the
# mean interval Delta = 1 / nu0, plus the threshold jitter (white, variance sig2 * lR / Delta per beat).
# Parameters on the log scale: th = c(lkp, lks, llp, llR, lsig2).
#
#   acov_rate()      autocovariance c(0..nlag) of the rate series (closed form)
#   spec_rate()      its discrete-time spectrum (cycles per beat), closed form
#   fisher_exact()   exact Gaussian Fisher information of N beats: 1/2 tr(S^-1 dS_i S^-1 dS_j)
#   fisher_whittle() asymptotic (Whittle) Fisher information of N beats
#   crb()            Cramer-Rao SDs of chosen parameters; `fixed` removes parameters (e.g. llp, fixed by the anchor)
#   prior_info()     curvature of the M3 log-priors in the same coordinates (tau, separation, jitter)
# ==============================================================================
TH_NAMES <- c("lkp", "lks", "llp", "llR", "lsig2")
th_make <- function(kp, ks, lp, lR, sig2) setNames(log(c(kp, ks, lp, lR, sig2)), TH_NAMES)

#' Autocovariance of an OU (rate k, variance 1) averaged over windows of length Delta, lags 0..nlag.
ou_bar_acov <- function(k, Delta, nlag) {
  x <- k * Delta; r <- exp(-x)
  c0 <- if (x < 1e-6) 1 else 2 * (x - 1 + r) / x^2
  a  <- if (x < 1e-6) 1 else (1 - r)^2 / x^2
  c(c0, a * r^(seq_len(nlag) - 1))
}
acov_rate <- function(th, nu0, nlag) {
  p <- exp(th); Delta <- 1 / nu0
  out <- p[[5]] * (p[[3]] * ou_bar_acov(p[[1]], Delta, nlag) + ou_bar_acov(p[[2]], Delta, nlag))
  out[1] <- out[1] + p[[5]] * p[[4]] / Delta
  out
}

#' Discrete-time spectrum at f (cycles per beat, |f| <= 1/2), so that var = integral over (-1/2, 1/2).
spec_rate <- function(th, nu0, f) {
  p <- exp(th); Delta <- 1 / nu0; w <- 2 * pi * f
  one <- function(k) { x <- k * Delta; r <- exp(-x); c0 <- 2 * (x - 1 + r) / x^2; a <- (1 - r)^2 / x^2
    z <- exp(1i * w); c0 + 2 * a * Re(z / (1 - r * z)) }
  p[[5]] * (p[[3]] * one(p[[1]]) + one(p[[2]]) + p[[4]] / Delta)
}

fisher_exact <- function(th, nu0, N) {
  cv <- function(t) acov_rate(t, nu0, N - 1)
  S <- toeplitz(cv(th)); Si <- chol2inv(chol(S))
  D <- numDeriv::jacobian(cv, th)                                 # N x 5: d c(h) / d th_j
  A <- lapply(seq_along(th), function(j) Si %*% toeplitz(D[, j]))
  F <- matrix(0, length(th), length(th), dimnames = list(names(th), names(th)))
  for (i in seq_along(th)) for (j in i:length(th)) F[i, j] <- F[j, i] <- 0.5 * sum(A[[i]] * t(A[[j]]))
  F
}

fisher_whittle <- function(th, nu0, N, nf = 4000) {
  f <- (seq_len(nf) - 0.5) / (2 * nf)                             # (0, 1/2), symmetric spectrum
  G <- numDeriv::jacobian(function(t) log(spec_rate(t, nu0, f)), th)
  F <- N * crossprod(G) / (2 * nf)                                # N/2 * integral over (-1/2, 1/2) = N * integral over (0, 1/2)
  dimnames(F) <- list(names(th), names(th)); F
}

#' Cramer-Rao SDs: invert the information of the free parameters (Schur complement over the nuisances).
crb <- function(F, of = c("lkp", "lks", "llp"), fixed = character(), prior = NULL) {
  free <- setdiff(rownames(F), fixed); I <- F[free, free, drop = FALSE]
  if (!is.null(prior)) I <- I + prior[free, free, drop = FALSE]
  V <- tryCatch(solve(I), error = function(e) MASS::ginv(I)); dimnames(V) <- dimnames(I)
  ev <- eigen(F[free, free], symmetric = TRUE, only.values = TRUE)$values
  c(setNames(sqrt(pmax(diag(V)[intersect(of, free)], 0)), paste0("sd_", intersect(of, free))), cond = max(ev) / max(min(ev), 1e-300))
}

#' Negative Hessian of the M3 log-priors in th (tau priors on ln tau, Beta separation on U, jitter prior on ln s_rr).
prior_info <- function(th, nu0, priors) {
  lp <- function(t) { p <- exp(t); ks <- p[["lks"]]; kp <- p[["lkp"]]
    U <- (kp - ks) / (kp + ks); One_U <- 2 * ks / (kp + ks)
    s_rr <- sqrt(p[["lsig2"]] * p[["llR"]] / nu0) / nu0
    -0.5 * ((-t[["lks"]] - priors$log_tau_s_mu) / priors$sigma_log_tau_s)^2 - 0.5 * ((-t[["lkp"]] - priors$log_tau_p_mu) / priors$sigma_log_tau_p)^2 +
      priors$alpha_minus_1 * log(U) + priors$beta_minus_1 * log(One_U) - 0.5 * ((log(s_rr) - priors$log_jit_mu) / priors$sigma_log_jit)^2 }
  H <- -numDeriv::hessian(lp, th); dimnames(H) <- list(names(th), names(th)); H
}

#' Spectral parts (drives and jitter) at f (cycles per beat) and the non-causal Wiener bound on the correlation of each drive with its estimate.
spec_parts <- function(th, nu0, f) {
  p <- exp(th); Delta <- 1 / nu0; z <- exp(1i * 2 * pi * f)
  one <- function(k) { x <- k * Delta; r <- exp(-x); 2 * (x - 1 + r) / x^2 + 2 * (1 - r)^2 / x^2 * Re(z / (1 - r * z)) }
  list(p = p[[5]] * p[[3]] * one(p[[1]]), s = p[[5]] * one(p[[2]]), e = rep(p[[5]] * p[[4]] / Delta, length(f)))
}
wiener_cor <- function(th, nu0, nf = 20000) {
  f <- (seq_len(nf) - 0.5) / (2 * nf); S <- spec_parts(th, nu0, f); y <- S$p + S$s + S$e
  mse <- function(a) mean(a * (y - a) / y)                                # integral over (-1/2, 1/2) = mean over the (0, 1/2) grid (symmetric spectra)
  c(cor_p = sqrt(1 - mse(S$p) / mean(S$p)), cor_s = sqrt(1 - mse(S$s) / mean(S$s)))
}

#' Information for N beats: exact when N <= n_exact, Whittle otherwise (agree within 5% at 720 beats, Stage 0).
fisher_auto <- function(th, nu0, N, n_exact = 1500) if (N <= n_exact) fisher_exact(th, nu0, N) else fisher_whittle(th, nu0, N)
