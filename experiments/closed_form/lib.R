# ==============================================================================
# experiments/closed_form/lib.R -- EXPERIMENTAL (README.md). Closed-form split of heart rate into vagal and sympathetic effects:
#   H = IHR - V + S below the respiratory band, envelope E = a V, gain k = 1/a from the covariation of H and E in a band B where the sympathetic branch is silent.
# Source after analysis/00_setup.R and experiments/regimes/lib.R; reuses experiments/xs_level/lib.R (generator, scoring).
# ==============================================================================
source("experiments/xs_level/lib.R")
CF_VARIANTS <- list(CF = list(est = "ols", B = c(0.05, 0.12)), CFr = list(est = "rma", B = c(0.05, 0.12)), CFl = list(est = "ols", B = c(0.03, 0.08)))

#' Zero-phase FFT filter with mirror padding and cosine edges (width tw Hz). lo = 0 keeps the mean.
fft_filter <- function(x, fs, lo = 0, hi = Inf, tw = 0.01) {
  n <- length(x); m <- min(n - 1, ceiling(n / 2)); xe <- c(rev(x[2:(m + 1)]), x, rev(x[(n - m):(n - 1)])); N <- length(xe)
  f <- (0:(N - 1)) * fs / N; f <- pmin(f, fs - f)
  edge <- function(f, c, up) { z <- pmin(pmax((f - (c - tw / 2)) / tw, 0), 1); g <- 0.5 - 0.5 * cos(pi * z); if (up) g else 1 - g }
  g <- (if (lo > 0) edge(f, lo, TRUE) else 1) * (if (is.finite(hi)) edge(f, hi, FALSE) else 1)
  Re(stats::fft(stats::fft(xe) * g, inverse = TRUE) / N)[(m + 1):(m + n)]
}
envelope <- function(x) { N <- length(x); X <- stats::fft(x); h <- numeric(N); h[1] <- 1; if (N %% 2 == 0) { h[N / 2 + 1] <- 1; h[2:(N / 2)] <- 2 } else h[2:((N + 1) / 2)] <- 2
  Mod(stats::fft(X * h, inverse = TRUE) / N) }

#' Closed-form decomposition. rr in s, tb = beat times (end of each interval). Returns V, S at the beats (Hz; V positive = more vagal), k, cor_B, valid.
#' k_fallback: gain used when the record is invalid (Cor_B >= 0); NA returns k = NA.
cf_decompose <- function(rr, tb = cumsum(rr), est = "ols", B = c(0.05, 0.12), fs = 4, k_fallback = NA_real_, trim = 30) {
  g <- seq(tb[1], tb[length(tb)], by = 1 / fs); r <- approx(tb, 1 / rr, xout = g, rule = 2)$y
  H <- fft_filter(r, fs, 0, 0.12); E <- fft_filter(envelope(fft_filter(r - mean(r), fs, 0.15, 0.40)), fs, 0, 0.12)
  keep <- g >= g[1] + trim & g <= g[length(g)] - trim; if (sum(keep) < 60 * fs) keep <- rep(TRUE, length(g))
  HB <- fft_filter(H, fs, B[1], B[2])[keep]; EB <- fft_filter(E, fs, B[1], B[2])[keep]; cb <- suppressWarnings(cor(HB, EB))
  valid <- is.finite(cb) && cb < 0
  k <- if (!valid) k_fallback else if (est == "ols") -stats::cov(HB, EB) / stats::var(EB) else stats::sd(HB) / stats::sd(EB)
  if (!is.finite(k)) return(list(vagal = rep(NA_real_, length(tb)), symp = rep(NA_real_, length(tb)), k = k, cor_B = cb, valid = valid, E = approx(g, E, xout = tb, rule = 2)$y, H = approx(g, H, xout = tb, rule = 2)$y))
  Vg <- k * E; Sg <- H + Vg
  V <- approx(g, Vg, xout = tb, rule = 2)$y; S <- approx(g, Sg, xout = tb, rule = 2)$y
  list(vagal = V, symp = S - mean(S, na.rm = TRUE), k = k, cor_B = cb, valid = valid, E = approx(g, E, xout = tb, rule = 2)$y, H = approx(g, H, xout = tb, rule = 2)$y)
}
#' Two passes over a battery: per-record gains, then the battery's median valid gain as the fallback for invalid records.
cf_battery <- function(items, getter, variant, n_cores = 7) {
  sp <- CF_VARIANTS[[variant]]
  first <- parallel::mclapply(items, function(it) { d <- getter(it); if (is.null(d)) return(NULL); z <- cf_decompose(d$rr, d$tb, sp$est, sp$B); list(k = z$k, valid = z$valid) }, mc.cores = n_cores)
  kk <- vapply(first, function(z) if (!is.null(z) && isTRUE(z$valid)) z$k else NA_real_, 0); kf <- stats::median(kk, na.rm = TRUE)
  list(k_fallback = kf, valid_share = mean(vapply(first, function(z) isTRUE(z$valid), TRUE)), sp = sp)
}
