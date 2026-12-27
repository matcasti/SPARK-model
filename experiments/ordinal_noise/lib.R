# ==============================================================================
# experiments/ordinal_noise/lib.R -- EXPERIMENTAL (README.md). Source after analysis/00_setup.R, experiments/features/lib.R, experiments/ordinal/lib.R.
#   sim_irr()        RR with a time-irreversible vagal drive (compound-Poisson negative jumps on top of the OU), optional respiratory oscillator
#   inv_fit()        penalized least squares with a within-group invariance penalty; inv_predict()
#   o_matrix()       O features (+ squares) of a feature table
# ==============================================================================
STABLE <- c(paste0("O_pe3_d", 1:2), paste0("O_pe4_d", 1:2))

#' x_p: OU (rate kp, stationary variance lp sig2) whose innovation variance is split into a Gaussian part (1 - w) and negative jumps (w): jumps at
#' `rj` per second, sizes Exp(mean b), compensated drift so that the mean stays zero. rate = nu0 - x_p + x_s - z1 (z1: respiratory oscillator, as simulate_rr_osc).
sim_irr <- function(p, seed, w, duration_s = 420, h = 0.02, rj = 0.3, nu_min = 0.3) { set.seed(seed)
  kp <- 1 / p$tau_p; ks <- 1 / p$tau_s; n <- ceiling(duration_s / h); Vp <- p$lambda_p * p$sig2
  a_p <- exp(-kp * h); sd_g <- sqrt((1 - w) * Vp * (1 - a_p^2)); b <- sqrt(kp * Vp * w / rj); a_s <- exp(-ks * h); sd_s <- sqrt(p$sig2 * (1 - a_s^2))
  osc <- isTRUE(p$osc); if (osc) { o <- p$o; Vo <- o$lo * p$sig2; ea <- exp(-o$alpha * h); om <- 2 * pi * o$f_hz; cc <- cos(om * h); ss <- sin(om * h); sd_o <- sqrt(Vo * (1 - ea^2)) }
  xp <- xs <- z1 <- z2 <- numeric(n + 1); xp[1] <- rnorm(1, 0, sqrt(Vp)); xs[1] <- rnorm(1, 0, sqrt(p$sig2)); if (osc) { z1[1] <- rnorm(1, 0, sqrt(Vo)); z2[1] <- rnorm(1, 0, sqrt(Vo)) }
  jump <- (runif(n) < rj * h) * rexp(n, 1 / max(b, 1e-12)); eg <- rnorm(n); es <- rnorm(n); e3 <- rnorm(n); e4 <- rnorm(n)
  for (i in 1:n) { xp[i + 1] <- a_p * xp[i] + sd_g * eg[i] - jump[i] + rj * b * h; xs[i + 1] <- a_s * xs[i] + sd_s * es[i]
    if (osc) { z1[i + 1] <- ea * (cc * z1[i] - ss * z2[i]) + sd_o * e3[i]; z2[i + 1] <- ea * (ss * z1[i] + cc * z2[i]) + sd_o * e4[i] } }
  rate <- pmax(p$nu0 - xp + xs - z1, nu_min); inc <- rate * h + sqrt(p$sig2 * p$lR * h) * rnorm(n + 1); ph <- cumsum(inc); time <- (0:n) * h
  beats <- numeric(); idx <- 1L; last <- 0; look <- ceiling(6 / h)
  repeat { we <- min(idx + look, n + 1L); if (idx >= we) break; ww <- (idx + 1L):we; fc <- which(ph[ww] - last >= 1)[1]; if (is.na(fc)) break
    i <- ww[fc]; fr <- min(max((1 - (ph[i - 1L] - last)) / inc[i], 0), 1); beats <- c(beats, time[i - 1L] + fr * h); last <- ph[i - 1L] + fr * inc[i]; idx <- i }
  list(rr = diff(beats), lambda_eff = p$lambda_p + (if (osc) p$o$lo else 0))
}

o_matrix <- function(Fe, cols) { X <- as.matrix(Fe[, ..cols]); X[!is.finite(X)] <- NA; X <- cbind(X, X^2); colnames(X) <- c(cols, paste0(cols, "_sq")); X }

#' Fit: columns standardized on training data (NA -> training median), then (X'X + lambda I + gamma D'D) beta = X'y on centered y, D = within-group deviations.
inv_fit <- function(X, y, g, lambda, gamma) {
  med <- apply(X, 2, median, na.rm = TRUE); for (j in seq_len(ncol(X))) X[is.na(X[, j]), j] <- med[j]
  mu <- colMeans(X); s <- apply(X, 2, sd); s[!is.finite(s) | s == 0] <- 1; Z <- scale(X, mu, s); ym <- mean(y)
  Dm <- Z - apply(Z, 2, function(z) ave(z, g)); A <- crossprod(Z) + lambda * diag(ncol(Z)) + gamma * crossprod(Dm)
  list(beta = solve(A, crossprod(Z, y - ym)), ym = ym, mu = mu, s = s, med = med)
}
inv_predict <- function(m, X) { for (j in seq_len(ncol(X))) X[is.na(X[, j]), j] <- m$med[j]; as.numeric(m$ym + scale(X, m$mu, m$s) %*% m$beta) }

#' lambda by group-wise K-fold CV at gamma = 0 (grid), returns the best lambda.
cv_lambda <- function(X, y, g, grid = 10^seq(-1, 4, by = 0.5), K = 5, seed = 1) {
  ug <- unique(g); fold <- with_seed(seed, setNames(sample(rep(1:K, length.out = length(ug))), ug))[as.character(g)]
  err <- vapply(grid, function(l) { e <- numeric(0); for (k in 1:K) { tr <- fold != k; m <- inv_fit(X[tr, , drop = FALSE], y[tr], g[tr], l, 0); e <- c(e, inv_predict(m, X[!tr, , drop = FALSE]) - y[!tr]) }; median(abs(e)) }, numeric(1))
  grid[which.min(err)]
}
