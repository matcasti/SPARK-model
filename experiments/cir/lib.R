# ==============================================================================
# experiments/cir/lib.R -- EXPERIMENTAL helpers for the CIR experiment (README.md). Load after analysis/00_setup.R.
#   cir_run()       one pass of the CIR filter (theta = 0: M3)      fit_m3() / fit_cir()   M3 (production) and model C fits
#   fit_both()      M3 and C on one series, with summaries           heldout_both()         head fit, score of the tail
#   sim_cir()       simulator with a CIR vagal brake                 innov_diag()           KS pass and PACF violations
# ==============================================================================
suppressMessages(Rcpp::sourceCpp("experiments/cir/cir_filter.cpp", cacheDir = "experiments/cir/_out/cache"))
THETA_PRIOR <- c(mu = log(0.5), sd = 1); FELLER_SD <- 0.1; RMIN <- 0.02; THETA_STARTS <- c(0.3, 0.8, 2)

cir_run <- function(dy, ctl, kp, ks, lp, lR, theta = 0, full = FALSE, nu0_fixed = -1, sig2_fixed = -1)
  cir_filter_cpp(dy, kp, ks, lp, lR, theta, ctl$jump_threshold, ctl$jump_power, ctl$lik_gate_max, full, 4L, RMIN, nu0_fixed, sig2_fixed)

fit_m3 <- function(series) { f <- fit_variant(series, model_spec("M3"), full = FALSE); if (!isTRUE(f$ok)) return(NULL)
  list(model = "M3", ks = f$par$ks, kp = f$par$kp, lR = f$par$lR, lp = series$priors$energy_ratio, theta = 0, cost = f$objective, th = f$theta) }

cir_cost <- function(th, series) {
  ks <- exp(th[1]); kp <- ks + exp(th[2]); lR <- exp(th[3]); theta <- exp(th[4]); lp <- series$priors$energy_ratio
  f <- cir_run(series$dy, series$control, kp, ks, lp, lR, theta); if (!is.finite(f$LL_star)) return(1e12)
  pen <- .log_prior_terms(c(ks = ks, kp = kp, lR = lR), f, series$dy, series$priors)
  sdp <- sqrt(lp * f$sig2); feller <- if (theta < sdp) -0.5 * (log(theta / sdp) / FELLER_SD)^2 else 0
  v <- -(f$LL_star + pen$tau_s + pen$tau_p + pen$topology + pen$lR - 0.5 * ((th[4] - THETA_PRIOR[["mu"]]) / THETA_PRIOR[["sd"]])^2 + feller)
  if (is.finite(v)) v else 1e12
}

fit_cir <- function(series, m3) {
  best <- NULL
  for (t0 in THETA_STARTS) { o <- tryCatch(optim(c(m3$th, log(t0)), cir_cost, series = series, method = "BFGS", control = list(maxit = 300)), error = function(e) NULL)
    if (!is.null(o) && is.finite(o$value) && o$value < 1e11 && (is.null(best) || o$value < best$value)) best <- o }
  if (is.null(best)) return(NULL); th <- best$par; ks <- exp(th[1])
  list(model = "C", ks = ks, kp = ks + exp(th[2]), lR = exp(th[3]), lp = series$priors$energy_ratio, theta = exp(th[4]), cost = best$value, th = th)
}

#' Summary of one fit on `series`: states, diagnostics and parameters.
fit_summary <- function(p, series) {
  r <- cir_run(series$dy, series$control, p$kp, p$ks, p$lp, p$lR, p$theta, full = TRUE)
  dg <- innov_diag(r$innovations_diagnostic, r$gate_multiplier, series$control)
  list(run = r, row = data.table(model = p$model, LL = r$LL_star, cost = p$cost, tau_p = 1 / p$kp, tau_s = 1 / p$ks, theta = if (p$theta > 0) p$theta else NA_real_,
       nu0 = r$nu0, nu_int = if (p$theta > 0) r$nu0 + p$theta else NA_real_, SD_p = sqrt(p$lp * r$sig2), SD_s = sqrt(r$sig2), lambda_P = p$lp,
       feller = if (p$theta > 0) p$theta >= sqrt(p$lp * r$sig2) else NA, r_min = if (p$theta > 0) min(r$r) else NA_real_, ks_ok = dg[["ks"]], pacf = dg[["pacf"]]))
}

innov_diag <- function(z, gm, ctl) { k <- which(is.finite(z) & gm < ctl$diag_gate_max); z <- z[k]; n <- length(z)
  c(ks = unname(ks.test(pnorm(z), "punif")$statistic) < 1.36 / sqrt(n), pacf = sum(abs(as.numeric(pacf(z, lag.max = min(ctl$pacf_lag_max, max(1, n - 5)), plot = FALSE)$acf)) > qnorm(.975) / sqrt(n))) }

#' M3 and C fitted to a prepared series. NULL if M3 fails; C may be NULL.
fit_both <- function(series) { m3 <- fit_m3(series); if (is.null(m3)) return(NULL); cc <- fit_cir(series, m3)
  list(M3 = c(m3, fit_summary(m3, series)), C = if (is.null(cc)) NULL else c(cc, fit_summary(cc, series))) }

#' Held-out score: both models fitted to the first `frac` of the beats, the full series filtered with those parameters (nu0, sigma^2 fixed), mean log
#' predictive density of the tail beats inside the likelihood gate.
heldout_both <- function(dy, ctl, frac = 0.7) {
  n <- length(dy); nh <- floor(frac * n); head <- prepare_series(dy[seq_len(nh)]); fb <- fit_both(head); if (is.null(fb)) return(NULL)
  sc <- function(m) { if (is.null(m)) return(NA_real_); r <- cir_run(dy, ctl, m$kp, m$ks, m$lp, m$lR, m$theta, full = TRUE, nu0_fixed = m$run$nu0, sig2_fixed = m$run$sig2)
    idx <- (nh + 1):n; idx <- idx[r$gate_multiplier[idx] < ctl$lik_gate_max]; mean(r$logdens[idx]) }
  c(M3 = sc(fb$M3), C = sc(fb$C))
}

# ---- Simulator with a CIR vagal brake --------------------------------------------------------------------------------------------------------------------
#' rate = nu_int - B + x_s + m_s, dB = kp (theta(t) - B) dt + s_c sqrt(B) dW, theta(t) = theta0 - m(t) (vagal withdrawal as a fall of the brake's mean);
#' the stationary variance of B at theta0 is lp * sig2 (as the OU of M3). Profiles as sim_regime: "rest", "regime", "exercise", plus "rest_strong" (theta0 = 1.2-3 stationary SDs). Truth: x_p = B - theta0.
sim_cir <- function(scenario, seed, dur = 420, sig2 = 9e-4, lR = 0.02, nu_rest = 1.2, h = 0.02, nu_min = 0.3) {
  ex <- if (scenario == "exercise") draw_exercise_pars(seed, dur) else NULL
  set.seed(seed + 7L); tau_p <- runif(1, 3.5, 6); tau_s <- runif(1, 120, 250); lp <- exp(runif(1, log(1.5), log(4))); kp <- 1 / tau_p; ks <- 1 / tau_s
  mp <- function(t) 0 * t; ms <- function(t) 0 * t
  if (scenario == "regime") { t_on <- runif(1, 0.18, 0.28) * dur; t_off <- t_on + runif(1, 100, 140); a_p <- runif(1, 0.15, 0.30); a_s <- runif(1, 0.20, 0.40)
    mp <- prof_exercise(t_on, t_off, a_p, tau_p, tau_p); ms <- prof_exercise(t_on, t_off, a_s, tau_s, tau_s) }
  if (scenario == "exercise") { a_p <- ex$amp_p; mp <- prof_exercise(ex$t_on, ex$t_off, ex$amp_p, ex$ton_p, ex$toff_p); ms <- prof_exercise(ex$t_on, ex$t_off, ex$amp_s, ex$ton_s, ex$toff_s) }
  a_max <- if (scenario %in% c("rest", "rest_strong")) 0 else a_p; theta0 <- max(runif(1, 0.45, 0.9), a_max + 0.12); VB <- lp * sig2
  if (scenario == "rest_strong") theta0 <- sqrt(VB) * runif(1, 1.2, 3)          # post hoc (dev): a low brake, strong level dependence of the noise
  n <- ceiling(dur / h); time <- (0:n) * h; sc <- sqrt(2 * kp * VB / theta0)
  a_s <- exp(-ks * h); sd_s <- sqrt(sig2 * (1 - a_s^2)); th_t <- theta0 - mp(time); m_s <- ms(time)
  e1 <- rnorm(n); e2 <- rnorm(n); eph <- rnorm(n + 1)
  B <- xs <- rate <- numeric(n + 1); B[1] <- max(rgamma(1, shape = theta0^2 / VB, rate = theta0 / VB), 0); xs[1] <- rnorm(1, 0, sqrt(sig2)); nu_int <- nu_rest + theta0
  rate[1] <- max(nu_int - B[1] + xs[1], nu_min)
  for (i in 1:n) { b <- max(B[i], 0); B[i + 1] <- max(b + kp * (th_t[i] - b) * h + sc * sqrt(b * h) * e1[i], 0); xs[i + 1] <- a_s * xs[i] + sd_s * e2[i]
    rate[i + 1] <- max(nu_int - B[i + 1] + xs[i + 1] + m_s[i + 1], nu_min) }
  increment <- rate * h + sqrt(sig2 * lR * h) * eph; phase <- cumsum(increment)
  beats <- numeric(); index <- 1L; phase_last <- 0; look <- ceiling(6 / h)
  repeat { we <- min(index + look, n + 1L); if (index >= we) break; w <- (index + 1L):we; fc <- which(phase[w] - phase_last >= 1)[1]; if (is.na(fc)) break
    i <- w[fc]; fr <- min(max((1 - (phase[i - 1L] - phase_last)) / increment[i], 0), 1); beats <- c(beats, time[i - 1L] + fr * h); phase_last <- phase[i - 1L] + fr * increment[i]; index <- i }
  at <- function(x) approx(time, x, xout = beats, rule = 2)$y
  s <- data.table(t = beats, rr = diff(c(0, beats)), x_p = at(B - theta0), x_s = at(xs + m_s))[-1]
  list(s = s, tau_p = tau_p, tau_s = tau_s, lp = lp, theta0 = theta0, nu_int = nu_int, scenario = scenario)
}
