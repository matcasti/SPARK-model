# ==============================================================================
# experiments/resp_input/lib.R -- EXPERIMENTAL (README.md). M3 with measured respiration as a known input (GLS-profiled lagged regressors in the
# IPFM observation, via experiments/m3plus ext_filter.cpp); respiratory gain; held-out score; within-record gain-rate coupling.
# Source after analysis/00_setup.R, with the system compiler first on the PATH.
# ==============================================================================
source("experiments/m3plus/lib.R")
LAGS <- list(M3R = seq(-2, 4, by = 0.5), M3Rc = seq(0, 4, by = 0.5)); FS_U <- 10

fft_filter <- function(x, fs, lo = 0, hi = Inf, tw = 0.02) {
  n <- length(x); m <- min(n - 1, ceiling(n / 2)); xe <- c(rev(x[2:(m + 1)]), x, rev(x[(n - m):(n - 1)])); N <- length(xe)
  f <- (0:(N - 1)) * fs / N; f <- pmin(f, fs - f)
  edge <- function(f, c, up) { z <- pmin(pmax((f - (c - tw / 2)) / tw, 0), 1); g <- 0.5 - 0.5 * cos(pi * z); if (up) g else 1 - g }
  g <- (if (lo > 0) edge(f, lo, TRUE) else 1) * (if (is.finite(hi)) edge(f, hi, FALSE) else 1)
  Re(stats::fft(stats::fft(xe) * g, inverse = TRUE) / N)[(m + 1):(m + n)]
}
#' Fantasia respiration channel (format 16, 2 interleaved channels, 250 Hz) reduced to 10 Hz: data.table(t, u).
read_fantasia_resp <- function(id) {
  hl <- readLines(file.path("data-raw/fantasia", paste0(id, ".hea"))); h <- strsplit(hl[1], " ")[[1]]; ns <- as.integer(h[2]); fs <- as.numeric(h[3]); n <- as.integer(h[4])
  sig <- strsplit(hl[1 + seq_len(ns)], " "); fmt <- sig[[1]][2]; ch <- which(vapply(sig, function(s) tail(s, 1) == "RESP", TRUE))
  path <- file.path("data-raw/fantasia", paste0(id, ".dat")); nb <- file.size(path)
  if (fmt == "16") { con <- file(path, "rb"); v <- readBin(con, "integer", n = ns * n, size = 2, signed = TRUE, endian = "little"); close(con) }
  else if (fmt == "212") { b <- as.integer(readBin(path, "raw", n = nb)); b <- b[seq_len(3 * floor(length(b) / 3))]; m <- matrix(b, nrow = 3)
    s1 <- m[1, ] + bitwShiftL(bitwAnd(m[2, ], 15L), 8L); s2 <- m[3, ] + bitwShiftL(bitwAnd(m[2, ], 240L), 4L); v <- as.vector(rbind(s1, s2)); v[v > 2047] <- v[v > 2047] - 4096L }
  else stop("format ", fmt)
  v <- v[seq_len(ns * floor(length(v) / ns))]; x <- matrix(v, ncol = ns, byrow = TRUE)[, ch]; k <- floor((seq_along(x) - 1) / (fs / FS_U)); mm <- tapply(as.numeric(x), k, mean)
  data.table(t = (as.numeric(names(mm)) + 0.5) / FS_U, u = as.numeric(mm)) }
read_lancaster_co2 <- function(subject, day) { d <- fread(sprintf("experiments/resp_input/_out/co2/co2_Subject%d_day%d.csv", subject, day)); data.table(t = d$t, u = d$co2) }

#' Standardised respiratory signal on [t0, t1] (band 0.05-1 Hz), optional circular shift (placebo). Returns data.table(t, u) and the respiratory peak (Hz).
resp_window <- function(R, t0, t1, shift = FALSE) {
  w <- R[t >= t0 - 10 & t <= t1 + 10]; u <- fft_filter(w$u - mean(w$u), FS_U, 0.05, 1); if (shift) u <- c(tail(u, floor(length(u) / 2)), head(u, length(u) - floor(length(u) / 2)))
  u <- u / sd(u); sp <- spec.pgram(u, plot = FALSE, taper = 0.1, detrend = TRUE); fr <- sp$freq * FS_U; k <- fr >= 0.1 & fr <= 0.6
  list(d = data.table(t = w$t, u = u), f_r = fr[k][which.max(sp$spec[k])]) }
#' Per-beat integrals of the lagged respiratory signal: N x length(lags). Beat k spans [tb_k - rr_k, tb_k].
resp_design <- function(rr, tb, rw, lags) {
  U <- c(0, cumsum((head(rw$d$u, -1) + tail(rw$d$u, -1)) / 2) / FS_U); tu <- rw$d$t; cumU <- function(t) approx(tu, U, xout = t, rule = 2)$y
  X <- sapply(lags, function(tau) cumU(tb - tau) - cumU(tb - rr - tau)); colnames(X) <- paste0("lag", lags); X }

#' MAP fit of M3 (+ regressors X, + anchor override lp). Production priors and three starts.
fit_resp <- function(rr, X = NULL, lp = NULL) {
  series <- prepare_series(rr); pri <- series$priors; ctl <- series$control; dy <- series$dy; if (is.null(lp)) lp <- pri$energy_ratio; gm0 <- gate_mult(dy, ctl)
  decode <- function(th) { ks <- exp(th[1]); list(ks = ks, kp = ks + exp(th[2]), lR = exp(th[3])) }
  run <- function(p, full = FALSE, smooth = FALSE, Xr = X, dyr = dy, gm = gm0, ...) ext_run(dyr, ctl, p$kp, p$ks, lp, p$lR, Xextra = Xr, gm = gm, full = full, smooth = smooth, ...)
  cost <- function(th) { p <- decode(th); r <- run(p); if (!is.finite(r$LL_star)) return(1e12); pen <- .log_prior_terms(c(ks = p$ks, kp = p$kp, lR = p$lR), r, dy, pri)
    v <- -(r$LL_star + pen$tau_s + pen$tau_p + pen$topology + pen$lR); if (is.finite(v)) v else 1e12 }
  runs <- lapply(.m3_starts(pri, ctl), function(st) tryCatch(optim(unname(.par_to_theta(st)), cost, method = "BFGS", control = list(maxit = ctl$maxit)), error = function(e) NULL))
  vals <- vapply(runs, function(o) if (is.null(o) || !is.finite(o$value)) Inf else o$value, 0); if (!any(is.finite(vals))) return(NULL)
  th <- runs[[which(vals <= min(vals) + 0.01)[1]]]$par; p <- decode(th); r <- run(p, full = TRUE)
  list(p = p, lp = lp, ctl = ctl, dy = dy, gm = gm0, X = X, r = r, beta = r$beta, cost = min(vals), tau_p = 1 / p$kp, tau_s = 1 / p$ks, run = run)
}
#' Held-out: fit on the first frac of beats, filter the whole series with all coefficients, nu0 and sigma^2 fixed; mean log density of the tail (gated beats out).
heldout_resp <- function(rr, X = NULL, frac = 0.7, lp_fun = NULL) {
  n <- length(rr); nh <- floor(frac * n); fh <- fit_resp(rr[seq_len(nh)], if (is.null(X)) NULL else X[seq_len(nh), , drop = FALSE], lp = if (is.null(lp_fun)) NULL else lp_fun(seq_len(nh)))
  if (is.null(fh)) return(NA_real_); gm <- gate_mult(rr, fh$ctl)
  res <- ext_run(rr, fh$ctl, fh$p$kp, fh$p$ks, fh$lp, fh$p$lR, Xextra = X, gm = gm, full = TRUE, beta_fixed = fh$beta, sig2_fixed = fh$r$sig2)
  if (!is.finite(res$LL_star)) return(NA_real_); idx <- (nh + 1):n; idx <- idx[gm[idx] < fh$ctl$lik_gate_max]; mean(res$logdens[idx]) }
#' Anchor recomputed on the RR with the fitted respiratory component removed.
clean_anchor <- function(rr, f) { if (is.null(f$X)) return(NA_real_); cc <- as.numeric(f$X %*% f$beta[-1]) / rr; rate <- 1 / rr - cc; rate[rate <= 0.2] <- NA
  rc <- 1 / rate; rc[!is.finite(rc)] <- rr[!is.finite(rc)]; prepare_series(rc)$priors$energy_ratio }
resp_gain <- function(beta, lags, f_r) Mod(sum(beta * exp(-1i * 2 * pi * f_r * lags)))
diag_resp <- function(f) { r <- f$r; keep <- which(is.finite(r$innovations_diagnostic) & r$gate_multiplier < f$ctl$diag_gate_max); z <- r$innovations_diagnostic[keep]; n <- length(z)
  c(LL = r$LL_star, ks_ok = unname(ks.test(pnorm(z), "punif")$statistic) < 1.36 / sqrt(n),
    pacf_viol = sum(abs(as.numeric(pacf(z, lag.max = min(f$ctl$pacf_lag_max, max(1, n - 5)), plot = FALSE)$acf)) > qnorm(0.975) / sqrt(n))) }
#' Stage 2: within-record coupling. Local respiratory gain (OLS of the band-passed 4-Hz rate on the lagged respiration, 60-s windows, step 15 s) and the local raw
#' respiratory-band amplitude of rate, against the local mean rate. Spearman correlations.
coupling <- function(rr, tb, rw, lags = LAGS$M3R, win = 60, step = 15, fs = 4) {
  g <- seq(max(tb[1], min(rw$d$t) + 5), min(tail(tb, 1), max(rw$d$t) - 5), by = 1 / fs); if (length(g) < 4 * win * fs) return(c(cor_G = NA, cor_A = NA, n = 0))
  r <- approx(tb, 1 / rr, xout = g, rule = 2)$y; rb <- fft_filter(r - mean(r), fs, 0.05, 0.6); ui <- approx(rw$d$t, rw$d$u, xout = g, rule = 2)$y
  L <- sapply(lags, function(tau) approx(g, ui, xout = g - tau, rule = 2)$y)
  st <- seq(g[1], tail(g, 1) - win, by = step)
  res <- t(sapply(st, function(s) { k <- g >= s & g < s + win; b <- tryCatch(qr.solve(cbind(1, L[k, ]), rb[k]), error = function(e) rep(NA, ncol(L) + 1))
    sp <- spec.pgram(ui[k], plot = FALSE, taper = 0.1); fr <- sp$freq * fs; kk <- fr >= 0.1 & fr <= 0.6; f_r <- fr[kk][which.max(sp$spec[kk])]
    c(G = resp_gain(b[-1], lags, f_r), A = sd(fft_filter(r[k] - mean(r[k]), fs, 0.15, 0.4)), rate = mean(r[k])) }))
  c(cor_G = suppressWarnings(cor(log(res[, "G"]), res[, "rate"], method = "spearman", use = "complete.obs")),
    cor_A = suppressWarnings(cor(log(res[, "A"]), res[, "rate"], method = "spearman", use = "complete.obs")), n = nrow(res)) }
