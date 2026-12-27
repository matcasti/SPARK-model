# ==============================================================================
# experiments/resp_mod/lib.R -- EXPERIMENTAL (README.md). M3, M3R (measured respiration), M3VR (+ modulation of x_p's noise), M3GR (+ modulation of
# the respiratory gain) in one IMM filter (resp_filter.cpp): specification, priors, MAP fits, readouts, held-out score, generators.
# Source after analysis/00_setup.R, with PATH=/usr/bin first and CPLUS_INCLUDE_PATH set.
# ==============================================================================
source("experiments/asym/lib.R")   # xs_level helpers (fit_var, gate_mult, PR, CTL, lp1, delay, bin_mean, boot_ci, score_s, S1_SCEN), U_GRID, diag_pit, cc
dir.create("experiments/resp_mod/_out/cache", showWarnings = FALSE, recursive = TRUE)
suppressMessages(Rcpp::sourceCpp("experiments/resp_mod/resp_filter.cpp", cacheDir = "experiments/resp_mod/_out/cache"))

RM_MODELS <- c("M3", "M3R", "M3VR", "M3GR"); LAGS7 <- -2:4; FS_U <- 10; SB2 <- 1; GAIN_BURN <- 60   # s at the start of a record while beta is learned (M3GR's mean gain)
has_resp <- function(m) m != "M3"; has_modp <- function(m) m %in% c("M3VR", "M3GR")
rm_pars <- function(m) c("b", "lks", "lkp", "lsig", "llR", if (has_modp(m)) c("ltP", "lsP"))

# ---- Respiration (copied from experiments/resp_input/lib.R; its lib loads m3plus, whose names clash with asym/xs_level) ----------------------
fft_filter <- function(x, fs, lo = 0, hi = Inf, tw = 0.02) {
  n <- length(x); m <- min(n - 1, ceiling(n / 2)); xe <- c(rev(x[2:(m + 1)]), x, rev(x[(n - m):(n - 1)])); N <- length(xe)
  f <- (0:(N - 1)) * fs / N; f <- pmin(f, fs - f)
  edge <- function(f, c, up) { z <- pmin(pmax((f - (c - tw / 2)) / tw, 0), 1); g <- 0.5 - 0.5 * cos(pi * z); if (up) g else 1 - g }
  g <- (if (lo > 0) edge(f, lo, TRUE) else 1) * (if (is.finite(hi)) edge(f, hi, FALSE) else 1)
  Re(stats::fft(stats::fft(xe) * g, inverse = TRUE) / N)[(m + 1):(m + n)] }
read_fantasia_resp10 <- function(id) { f <- file.path("experiments/resp_mod/_out/resp", paste0(id, ".rds")); if (file.exists(f)) return(readRDS(f))
  hl <- readLines(file.path("data-raw/fantasia", paste0(id, ".hea"))); h <- strsplit(hl[1], " ")[[1]]; ns <- as.integer(h[2]); fs <- as.numeric(h[3]); n <- as.integer(h[4])
  sig <- strsplit(hl[1 + seq_len(ns)], " "); fmt <- sig[[1]][2]; ch <- which(vapply(sig, function(s) tail(s, 1) == "RESP", TRUE))
  path <- file.path("data-raw/fantasia", paste0(id, ".dat")); nb <- file.size(path)
  if (fmt == "16") { con <- file(path, "rb"); v <- readBin(con, "integer", n = ns * n, size = 2, signed = TRUE, endian = "little"); close(con) }
  else if (fmt == "212") { b <- as.integer(readBin(path, "raw", n = nb)); b <- b[seq_len(3 * floor(length(b) / 3))]; m <- matrix(b, nrow = 3)
    s1 <- m[1, ] + bitwShiftL(bitwAnd(m[2, ], 15L), 8L); s2 <- m[3, ] + bitwShiftL(bitwAnd(m[2, ], 240L), 4L); v <- as.vector(rbind(s1, s2)); v[v > 2047] <- v[v > 2047] - 4096L }
  else stop("format ", fmt)
  v <- v[seq_len(ns * floor(length(v) / ns))]; x <- matrix(v, ncol = ns, byrow = TRUE)[, ch]; k <- floor((seq_along(x) - 1) / (fs / FS_U)); mm <- tapply(as.numeric(x), k, mean)
  R <- data.table(t = (as.numeric(names(mm)) + 0.5) / FS_U, u = as.numeric(mm)); dir.create(dirname(f), showWarnings = FALSE); saveRDS(R, f); R }
read_lancaster_co2 <- function(subject, day) { d <- fread(sprintf("experiments/resp_input/_out/co2/co2_Subject%d_day%d.csv", subject, day)); data.table(t = d$t, u = d$co2) }
resp_window <- function(R, t0, t1) { w <- R[t >= t0 - 10 & t <= t1 + 10]; u <- fft_filter(w$u - mean(w$u), FS_U, 0.05, 1); u <- u / sd(u)
  sp <- spec.pgram(u, plot = FALSE, taper = 0.1, detrend = TRUE); fr <- sp$freq * FS_U; k <- fr >= 0.1 & fr <= 0.6
  list(d = data.table(t = w$t, u = u), f_r = fr[k][which.max(sp$spec[k])]) }
resp_design <- function(rr, tb, rw, lags = LAGS7) {
  U <- c(0, cumsum((head(rw$d$u, -1) + tail(rw$d$u, -1)) / 2) / FS_U); tu <- rw$d$t; cumU <- function(t) approx(tu, U, xout = t, rule = 2)$y
  X <- sapply(lags, function(tau) cumU(tb - tau) - cumU(tb - rr - tau)); colnames(X) <- paste0("lag", lags); X }
resp_gain <- function(beta, lags, f_r) Mod(sum(beta * exp(-1i * 2 * pi * f_r * lags)))
#' Design for a record: RR, beat times and a 10-Hz respiration table. Returns list(X, f_r).
make_design <- function(rr, tb, R) { rw <- resp_window(R, min(tb) - 10, max(tb) + 5); list(X = resp_design(rr, tb, rw), f_r = rw$f_r) }

# ---- Model --------------------------------------------------------------------------------------------------------------------------------
rm_prep <- function(rr, m, lam, des) list(rr = rr, gm = gate_mult(rr), lam = lam, med = median(rr), X = if (has_resp(m)) des$X else matrix(0, length(rr), 0), f_r = des$f_r)
rm_run <- function(m, th, pr, full = FALSE, smooth = FALSE) { e <- as.list(th); s2 <- exp(e$lsig)
  Pv <- if (has_modp(m)) { sP <- exp(e$lsP); sP * U_GRID - sP^2 / 2 } else 0
  resp_filter(1 - e$b * pr$rr, pr$rr, pr$gm, pr$X, exp(e$lks), exp(e$lkp), s2, pr$lam * s2, exp(e$llR) * s2, SB2, Pv, if (has_modp(m)) exp(e$ltP) else 60,
              m == "M3VR", m == "M3GR", e$b, CTL$lik_gate_max, full, smooth) }
rm_logdens <- function(fl) fl$logdens + log(pmax(fl$rate, 0.05))
nl <- function(x, m, sd) -0.5 * ((x - m) / sd)^2
rm_prior <- function(m, th, pr) { e <- as.list(th); ks <- exp(e$lks); kp <- exp(e$lkp); if (!(kp > ks)) return(-Inf); U <- (kp - ks) / (kp + ks)
  jit <- sqrt(exp(e$lsig) * exp(e$llR) * pr$med) / e$b
  lp <- nl(-log(ks), PR$log_tau_s_mu, PR$sigma_log_tau_s) + nl(-log(kp), PR$log_tau_p_mu, PR$sigma_log_tau_p) + PR$alpha_minus_1 * log(U) + PR$beta_minus_1 * log(1 - U) + nl(log(jit), PR$log_jit_mu, PR$sigma_log_jit)
  if (has_modp(m)) { if (exp(e$ltP) < 3 / kp) return(-Inf); lp <- lp + nl(e$ltP, log(60), 0.7) - exp(2 * e$lsP) / 2 + e$lsP }
  lp }
rm_bounds <- function(m, th) { e <- as.list(th); if (!all(is.finite(th))) return(FALSE)
  ok <- e$b > 0.2 && e$lks > -log(5000) && e$lkp < log(5) && abs(e$lsig) < 30 && e$llR > log(1e-6) && e$llR < log(200)
  if (has_modp(m)) ok <- ok && e$ltP > log(1) && e$ltP < log(5000) && e$lsP > log(1e-3) && e$lsP < log(4)
  ok }
rm_obj <- function(th, m, pr) { if (!rm_bounds(m, th)) return(1e12); lp <- rm_prior(m, th, pr); if (!is.finite(lp)) return(1e12)
  fl <- tryCatch(rm_run(m, th, pr), error = function(e) NULL); if (is.null(fl) || !is.finite(fl$LL)) return(1e12); v <- -(fl$LL + lp); if (is.finite(v)) v else 1e12 }
m3_theta0 <- function(f3) c(b = f3$nu0, lks = log(f3$p$ks), lkp = log(f3$p$kp), lsig = log(f3$sig2), llR = log(f3$p$lR))
#' MAP fit from the production M3 fit f3 (two starts for the modulation). des: list(X, f_r) from make_design (ignored by M3).
rm_fit <- function(m, rr, f3, des) { pr <- rm_prep(rr, m, f3$lam, des); base <- m3_theta0(f3)
  starts <- if (has_modp(m)) lapply(c(0.05, 0.5), function(s) c(base, ltP = max(log(60), log(4 / f3$p$kp)), lsP = log(s))) else list(base)
  best <- NULL
  for (s0 in starts) { s0 <- s0[rm_pars(m)]
    o <- tryCatch(optim(s0, rm_obj, m = m, pr = pr, method = "Nelder-Mead", control = list(maxit = if (has_modp(m)) 1000 else 500, reltol = 1e-8)), error = function(e) NULL); if (is.null(o)) next
    o2 <- tryCatch(optim(o$par, rm_obj, m = m, pr = pr, method = "BFGS", control = list(maxit = 30)), error = function(e) NULL); if (!is.null(o2) && o2$value < o$value) o <- o2
    if (is.null(best) || o$value < best$value) best <- o }
  if (is.null(best) || best$value >= 1e11) return(NULL)
  list(model = m, th = best$par, pr = pr, obj = best$value) }
#' Readouts: filtered x_s and x_p, RR log density, PIT, respiratory gain G, modulation readout A(t) (M3VR: ln SD of x_p's fast term + P/2; M3GR: ln G + P/2).
rm_readouts <- function(f) { m <- f$model; fl <- rm_run(m, f$th, f$pr, full = TRUE, smooth = has_modp(m)); e <- as.list(f$th)
  G <- if (has_resp(m)) resp_gain(fl$beta, LAGS7, f$pr$f_r) else NA_real_
  A <- if (m == "M3VR") { sP <- exp(e$lsP); 0.5 * log(f$pr$lam * exp(e$lsig)) + as.numeric(fl$gamma %*% (sP * U_GRID - sP^2 / 2)) / 2 } else NULL
  # M3GR: beta and e^{P/2} share an arbitrary scale and mode mixing lets beta move, so P alone is not the gain; use the filtered E[e^{P/2} beta].
  if (m == "M3GR") { A <- apply(fl$Beff, 1, function(b) log(resp_gain(b, LAGS7, f$pr$f_r))); tt <- cumsum(f$pr$rr); G <- exp(mean(A[tt > GAIN_BURN])) }
  list(vagal = fl$X[, 2], symp = fl$X[, 1], ld = rm_logdens(fl), pit = fl$pit, gm = f$pr$gm, G = G, A = A, sP = if (has_modp(m)) exp(e$lsP) else 0, tauP = if (has_modp(m)) exp(e$ltP) else NA_real_) }
#' Held-out: parameters from the first frac (M3: the production head fit); the filter runs over the whole record (beta keeps learning online); mean RR log density of the tail.
rm_heldout <- function(m, rr, des, f3h, frac = 0.7) { n <- length(rr); nh <- floor(frac * n); if (is.null(f3h)) return(NA_real_)
  dh <- list(X = des$X[seq_len(nh), , drop = FALSE], f_r = des$f_r)
  th <- if (m == "M3") m3_theta0(f3h) else { fh <- tryCatch(rm_fit(m, rr[seq_len(nh)], f3h, dh), error = function(e) NULL); if (is.null(fh)) return(NA_real_); fh$th }
  pr <- rm_prep(rr, m, f3h$lam, des); fl <- tryCatch(rm_run(m, th, pr), error = function(e) NULL); if (is.null(fl)) return(NA_real_)
  ld <- rm_logdens(fl); idx <- (nh + 1):n; idx <- idx[pr$gm[idx] < CTL$lik_gate_max]; mean(ld[idx]) }

# ---- Generators ---------------------------------------------------------------------------------------------------------------------------
SCEN6 <- c(S1_SCEN, list(resp_depth = c(v = 0, s = 0)))
#' Irregular breathing: phase 2 pi f_r t plus a random walk (0.3 rad / sqrt(s)).
breath <- function(t, h, f_r) sin(2 * pi * f_r * t + cumsum(rnorm(length(t), 0, 0.3 * sqrt(h))) + runif(1, 0, 2 * pi))
#' Measured respiration at 10 Hz on [-10, dur + 10]: the true waveform times depth plus 20% white noise.
measured <- function(t, w, h) { k <- seq(1, length(t), by = round(0.1 / h)); x <- w[k]; data.table(t = t[k], u = x + rnorm(length(x), 0, 0.2 * sd(x)))[t >= -10] }
#' S1: the neutral generator (xs_level, saipai) with irregular breathing and its measurement. RSA = vagal tone x (1 + depth x breathing).
gen_resp <- function(scen, seed, dur = 600, t_c = 300, h = 0.02) {
  set.seed(seed); burn <- 300; n <- round((dur + burn) / h); t <- (0:(n - 1)) * h - burn
  noise <- function(fc, cv) { w <- rnorm(n); z <- lp1(lp1(w, fc, h), fc, h); z <- z - mean(z); cv * z / sd(z) }
  st <- SCEN6[[scen]]; ramp <- 1 / (1 + exp(-(t - t_c) / (20 / 4.4)))
  step_v <- if (scen == "exercise") st[["v"]] * pmax(0, 1 - exp(-(t - t_c) / 10)) else st[["v"]] * ramp
  step_s <- if (scen == "exercise") st[["s"]] * pmax(0, 1 - exp(-(t - t_c) / 60)) else st[["s"]] * ramp
  v <- 1 + step_v + noise(0.03, 0.10); s <- 1 + step_s + noise(0.01, 0.10) + 0.08 * sin(2 * pi * runif(1, 0.08, 0.12) * t + runif(1, 0, 2 * pi))
  f_r <- runif(1, 0.2, 0.33); a_r <- runif(1, 0.1, 0.3); f_v <- runif(1, 0.15, 0.40); f_s <- runif(1, 0.015, 0.03)
  Gv <- runif(1, 25, 40); Gs <- runif(1, 5, 15); HRi <- runif(1, 95, 110)
  depth <- a_r * (if (scen == "resp_depth") 1 - 0.5 * ramp else 1); wv <- depth * breath(t, h, f_r)
  Tv <- function(u) delay(lp1(u, f_v, h), 0.3, h); Ts <- function(u) delay(lp1(lp1(u, f_s, h), f_s, h), 2, h)
  cv <- Gv * Tv(v * (1 + wv)); cs <- Gs * Ts(s); hr <- HRi - cv + cs
  phase <- cumsum(hr / 60 * h); thr <- cumsum(1 + rnorm(ceiling(max(phase)) + 5, 0, 0.01)); thr <- thr[thr < max(phase)]
  beats <- approx(phase, t, xout = thr)$y; beats <- beats[is.finite(beats) & beats >= 0]; tb <- beats[-1]; at <- function(x) approx(t, x, xout = tb)$y
  list(rr = diff(beats), tb = tb, vagal = at(Gv * Tv(v)), symp = at(cs), tone = at(v), R = measured(t, wv, h)) }
#' S2: M3R's own generator: M3 (simulate_rr's parameters) plus a constant-gain respiratory term at a 0.5-s lag, integrate-and-fire.
gen_m3r <- function(seed, dur = 600, h = 0.01, nu0 = 1.15, kp = 1 / 4, ks = 1 / 150, sig2 = 9e-4, lp = 2.5, lR = 0.02, g = 0.06) {
  set.seed(seed); burn <- 300; n <- round((dur + burn) / h); t <- (0:(n - 1)) * h - burn
  ou <- function(k, v) { a <- exp(-k * h); as.numeric(stats::filter(rnorm(n, 0, sqrt(v * (1 - a^2))), a, method = "recursive", init = rnorm(1, 0, sqrt(v)))) }
  xs <- ou(ks, sig2); xp <- ou(kp, lp * sig2); w <- breath(t, h, runif(1, 0.2, 0.33)); wl <- delay(w, 0.5, h)
  rate <- pmax(nu0 - xp + xs + g * wl, 0.3); phase <- cumsum(rate * h); thr <- cumsum(1 + rnorm(ceiling(max(phase)) + 5, 0, sqrt(lR * sig2 / nu0))); thr <- thr[thr < max(phase)]
  beats <- approx(phase, t, xout = thr)$y; beats <- beats[is.finite(beats) & beats >= 0]; tb <- beats[-1]; at <- function(x) approx(t, x, xout = tb)$y
  list(rr = diff(beats), tb = tb, vagal = at(xp), symp = at(xs), tone = NULL, R = measured(t, w, h)) }
