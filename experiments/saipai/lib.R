# ==============================================================================
# experiments/saipai/lib.R -- EXPERIMENTAL (README.md). SAI / PAI (Valenza, Citi, Saul, Barbieri 2018) re-implemented from the paper, and scoring helpers.
# Source after analysis/00_setup.R.
#   lag_basis()      discrete-time orthonormal Laguerre functions phi_j(n), n = 0..L-1
#   lag_filter()     l_j(k) = sum_i phi_j(i) x(k-i-1)   (supplement eq. 7)
#   sp_index()       beat-by-beat SAI and PAI from an RR series (local inverse-Gaussian likelihood, W = 90 s); form "F1" (RR levels) or "F2" (RR differences)
#   hrv_track()      ln HF and ln LF power on a causal 60-s window (reference comparator)
#   bin_mean()       means in fixed time bins
# ==============================================================================
SP <- list(alpha = 0.2, J = 8, P_symp = 1, W = 90, L = 80,
           psi_S = c(39.2343, 10.1963, -5.9242),
           psi_P = c(28.4875, -17.3627, 5.8798, 12.0628, 5.6408, -7.0664, -5.6779, -3.9474))

lag_basis <- function(alpha = SP$alpha, J = SP$J, L = SP$L) {
  n <- 0:(L - 1)
  sapply(0:J, function(j) alpha^((n - j) / 2) * sqrt(1 - alpha) * vapply(n, function(nn) { i <- 0:j; sum((-1)^i * choose(nn, i) * choose(j, i) * alpha^(j - i) * (1 - alpha)^i) }, 0))
}
#' Filter outputs for every beat k (row) and order j (column); rows with less than L past samples are NA.
lag_filter <- function(x, Phi = lag_basis()) {
  L <- nrow(Phi); n <- length(x); out <- matrix(NA_real_, n, ncol(Phi))
  for (j in seq_len(ncol(Phi))) { f <- stats::filter(x, Phi[, j], sides = 1); out[(L + 1):n, j] <- f[L:(n - 1)] }   # f[k] = sum_i phi(i) x(k - i)  ->  l(k) uses x(k-1-i)
  out
}

#' Beat-by-beat SAI and PAI. rr in seconds. Returns data.table(t, rr, PAI, SAI, g0, theta) with NA before the first complete window.
sp_index <- function(rr, form = c("F1", "F2"), W = SP$W, n_irls = 2L) {
  form <- match.arg(form); n <- length(rr); tt <- cumsum(rr); Phi <- lag_basis()
  x <- if (form == "F1") rr else c(0, diff(rr)); Lm <- lag_filter(x, Phi); off <- if (form == "F1") rep(0, n) else c(NA, rr[-n])
  X <- cbind(1, Lm); y <- rr; ok_row <- stats::complete.cases(X) & is.finite(off)
  B <- matrix(NA_real_, n, ncol(X)); th <- rep(NA_real_, n); b <- NULL
  fit_once <- function(idx, b0, iters) { Xi <- X[idx, , drop = FALSE]; yi <- y[idx]; oi <- off[idx]; bb <- b0
    if (is.null(bb)) bb <- qr.coef(qr(Xi), yi - oi)
    for (it in seq_len(iters)) { mu <- pmax(oi + drop(Xi %*% bb), 0.05); w <- 1 / (mu^2 * yi); A <- crossprod(Xi, Xi * w); A <- A + diag(1e-10 * mean(diag(A)), ncol(A))
      bb <- tryCatch(solve(A, crossprod(Xi, w * (yi - oi))), error = function(e) bb) }
    mu <- pmax(oi + drop(Xi %*% bb), 0.05); list(b = drop(bb), theta = length(yi) / sum((yi - mu)^2 / (mu^2 * yi))) }
  for (k in seq_len(n)) {
    if (!ok_row[k] || tt[k] < W) next
    idx <- which(ok_row & tt > tt[k] - W & tt <= tt[k]); if (length(idx) < 2 * ncol(X)) next
    f <- fit_once(idx, b, if (is.null(b)) 6L else n_irls); b <- f$b; B[k, ] <- b; th[k] <- f$theta }
  g1 <- B[, -1, drop = FALSE]                                     # g1(0..8) in columns 1..9
  SAI <- SP$psi_S[1] + drop(g1[, 1:2] %*% SP$psi_S[-1])
  PAI <- SP$psi_P[1] + drop(g1[, 3:9] %*% SP$psi_P[-1])
  data.table(t = tt, rr = rr, PAI = PAI, SAI = SAI, g0 = B[, 1], theta = th)
}

#' Causal 60-s sliding-window spectral powers (ln, s^2) evaluated every `step` s; RR resampled at 4 Hz, linear detrend, Hann window.
hrv_track <- function(rr, win = 60, step = 2, fs = 4) {
  tt <- cumsum(rr); g <- seq(tt[1], tt[length(tt)], by = 1 / fs); x <- approx(tt, rr, xout = g)$y
  centres <- seq(tt[1] + win, tt[length(tt)], by = step); nw <- win * fs; hw <- 0.5 - 0.5 * cos(2 * pi * (0:(nw - 1)) / (nw - 1))
  fr <- (0:(nw - 1)) * fs / nw
  pw <- t(vapply(centres, function(cc) { k <- which(g > cc - win & g <= cc); if (length(k) < nw) return(c(NA_real_, NA_real_)); k <- tail(k, nw)
    z <- stats::residuals(stats::lm(x[k] ~ seq_along(k))) * hw; P <- Mod(stats::fft(z))^2 / (fs * sum(hw^2))
    c(sum(P[fr >= 0.04 & fr < 0.15]), sum(P[fr >= 0.15 & fr < 0.40])) * fs / nw * 2 }, numeric(2)))
  data.table(t = centres, lnLF = log(pw[, 1]), lnHF = log(pw[, 2]))
}

#' Value of a time course at beat times (linear interpolation; constant extrapolation).
at_beats <- function(t_src, v, t_beats) { ok <- is.finite(v); if (sum(ok) < 2) return(rep(NA_real_, length(t_beats))); approx(t_src[ok], v[ok], xout = t_beats, rule = 2)$y }
bin_mean <- function(t, x, from, to, width = 10) { br <- seq(from, to, by = width); k <- findInterval(t, br, rightmost.closed = TRUE); ok <- k >= 1 & k < length(br) & is.finite(x)
  out <- rep(NA_real_, length(br) - 1); m <- tapply(x[ok], k[ok], mean); out[as.integer(names(m))] <- m; out }
#' Carry the first available value backward (pipeline readout functions need complete series; every baseline starts after the burn-in).
backfill <- function(x) { k <- which(is.finite(x)); if (!length(k)) return(x); x[seq_len(k[1] - 1)] <- x[k[1]]; x }

#' Every comparator's within-record readouts at the beats of `rr` (M3 states supplied by the caller): list(method = data.table(t, vagal, symp)).
readouts <- function(rr, m3_xp, m3_xs) {
  tt <- cumsum(rr); f1 <- sp_index(rr, "F1"); f2 <- sp_index(rr, "F2"); h <- hrv_track(rr)
  list(M3 = data.table(t = tt, vagal = m3_xp, symp = m3_xs), `SP-F1` = data.table(t = tt, vagal = f1$PAI, symp = f1$SAI),
       `SP-F2` = data.table(t = tt, vagal = f2$PAI, symp = f2$SAI), HRV = data.table(t = tt, vagal = at_beats(h$t, h$lnHF, tt), symp = at_beats(h$t, h$lnLF, tt)))
}
boot_ci <- function(x, B = 2000, seed = 11L, f = median) { x <- x[is.finite(x)]; if (length(x) < 3) return(c(NA, NA, NA)); b <- with_seed(seed, replicate(B, f(sample(x, replace = TRUE)))); c(f(x), quantile(b, c(.025, .975))) }
