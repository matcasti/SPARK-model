# ==============================================================================
# experiments/asym/lib.R -- EXPERIMENTAL (README.md). Asymmetric state-space models (chronotropic state S, modulation state P) with several
# observation models, against M3; IMM filter over a grid of P (asym_filter.cpp); MAP fits; readouts; held-out score on a common RR density scale;
# the AS generator (S0) and the neutral generator extended with the vagal tone and a breathing-depth scenario (S1).
# Source after analysis/00_setup.R, with the system compiler first on the PATH.
# ==============================================================================
source("experiments/xs_level/lib.R")   # fit_var("M3"), gate_mult, peak_omega, PR, CTL, lp1, delay, bin_mean, boot_ci
dir.create("experiments/asym/_out/cache", showWarnings = FALSE, recursive = TRUE)
suppressMessages(Rcpp::sourceCpp("experiments/asym/asym_filter.cpp", cacheDir = "experiments/asym/_out/cache"))

G_GRID <- 17L; U_GRID <- seq(-3, 3, length.out = G_GRID)
MP <- list(
  "M3"       = list(obs = "ipfm", kernel = "ou",   mod = "none", prior = "m3", env = FALSE),
  "M3V"      = list(obs = "ipfm", kernel = "ou",   mod = "z",    prior = "m3", env = FALSE),
  "AS-ou"    = list(obs = "ipfm", kernel = "ou",   mod = "z",    prior = "as", env = FALSE),
  "AS-osc"   = list(obs = "ipfm", kernel = "osc",  mod = "z",    prior = "as", env = FALSE),
  "AS-rr"    = list(obs = "rr",   kernel = "ou",   mod = "z",    prior = "as", env = FALSE),
  "AS-log"   = list(obs = "log",  kernel = "ou",   mod = "z",    prior = "as", env = FALSE),
  "AS-phase" = list(obs = "ipfm", kernel = "none", mod = "jit",  prior = "as", env = FALSE),
  "AS-env"   = list(obs = "ipfm", kernel = "ou",   mod = "z",    prior = "as", env = TRUE),
  "AS0-ou"   = list(obs = "ipfm", kernel = "ou",   mod = "none", prior = "as", env = FALSE))
AS_MODELS <- setdiff(names(MP), "M3")
has_mod <- function(model) MP[[model]]$mod != "none"

as_pars <- function(model) { M <- MP[[model]]
  base <- if (M$prior == "m3") c("b", "lks", "lkp", "lsig", "llR") else c("b", "lts", "lvs", switch(M$kernel, ou = c("ltz", "lvz"), osc = c("lal", "lvz"), none = character(0)), "lJ")
  c(base, if (has_mod(model)) c("ltP", "lsP"), if (M$env) c("ec", "les")) }

# ---- Series preparation ------------------------------------------------------------------------------------------------------------------
#' Per-record inputs: RR, gate, anchor lambda, oscillator frequency, empirical log variance in the model's units, envelope channel.
prep <- function(rr, model, lam = NULL, omega = NULL, env_n = length(rr)) { M <- MP[[model]]
  pri <- prepare_series(rr)$priors
  obsv <- switch(M$obs, ipfm = 1 / rr, rr = rr, log = log(rr))
  env <- if (M$env) { e <- rsa_logamp(rr, rate = TRUE); if (env_n < length(rr)) e[(env_n + 1):length(rr)] <- NA; e } else numeric(0)
  list(rr = rr, gm = gate_mult(rr), lam = if (is.null(lam)) pri$energy_ratio else lam, omega = if (is.null(omega)) peak_omega(rr, pri) else omega,
       lv0 = log(var(obsv)), env = env, med = median(rr), mrr = mean(rr)) }

# ---- Model specification -----------------------------------------------------------------------------------------------------------------
spec <- function(model, th, pr) { M <- MP[[model]]; e <- as.list(th); sg <- if (M$obs == "ipfm") -1 else 1
  if (M$prior == "m3") { ks <- exp(e$lks); kp <- exp(e$lkp); s2 <- exp(e$lsig); vz <- pr$lam * s2
    A <- diag(c(-ks, -kp)); Wa <- diag(c(2 * ks * s2, 0)); Wb <- diag(c(0, 2 * kp * vz)); cc <- c(1, -1); P0a <- diag(c(s2, 0)); P0b <- diag(c(0, vz)); R0 <- exp(e$llR) * s2; fast <- 1 / kp }
  else { tS <- exp(e$lts); vS <- exp(e$lvs); R0 <- exp(e$lJ)
    if (M$kernel == "ou") { tz <- exp(e$ltz); vz <- exp(e$lvz); A <- diag(c(-1 / tS, -1 / tz)); Wa <- diag(c(2 * vS / tS, 0)); Wb <- diag(c(0, 2 * vz / tz)); cc <- c(1, sg)
      P0a <- diag(c(vS, 0)); P0b <- diag(c(0, vz)); fast <- tz }
    else if (M$kernel == "osc") { al <- exp(e$lal); vz <- exp(e$lvz); om <- pr$omega; A <- matrix(0, 3, 3); A[1, 1] <- -1 / tS; A[2:3, 2:3] <- matrix(c(-al, om, -om, -al), 2)
      Wa <- diag(c(2 * vS / tS, 0, 0)); Wb <- diag(c(0, 2 * al * vz, 2 * al * vz)); cc <- c(1, sg, 0); P0a <- diag(c(vS, 0, 0)); P0b <- diag(c(0, vz, vz)); fast <- 1 / al }
    else { vz <- NA; A <- matrix(-1 / tS); Wa <- matrix(2 * vS / tS); Wb <- matrix(0); cc <- 1; P0a <- matrix(vS); P0b <- matrix(0); fast <- 1 } }
  if (has_mod(model)) { sP <- exp(e$lsP); Pv <- sP * U_GRID - sP^2 / 2; tauP <- exp(e$ltP) } else { sP <- 0; Pv <- 0; tauP <- 60 }
  list(A = A, Wa = Wa, Wb = Wb, c = cc, P0a = P0a, P0b = P0b, R0 = R0, Pv = Pv, tauP = tauP, sP = sP, vz = vz, fast = fast,
       qmod = M$mod == "z", rmod = M$mod == "jit", ec = if (M$env) e$ec else 0, esd = if (M$env) exp(e$les) else 1) }

run_model <- function(model, th, pr, full = FALSE, smooth = FALSE) { M <- MP[[model]]; s <- spec(model, th, pr); b <- th[["b"]]
  y <- switch(M$obs, ipfm = 1 - b * pr$rr, rr = pr$rr - b, log = log(pr$rr) - b)
  asym_filter(y, pr$rr, pr$gm, s$A, s$Wa, s$Wb, s$c, s$P0a, s$P0b, M$obs == "ipfm", s$R0, s$qmod, s$rmod, s$Pv, s$tauP,
              if (M$env) pr$env else numeric(0), s$ec, s$esd, if (M$obs == "ipfm") b else 0, CTL$lik_gate_max, full, smooth) }
#' Per-beat log density of RR (seconds) on the common scale.
rr_logdens <- function(model, fl, pr) switch(MP[[model]]$obs, ipfm = fl$logdens + log(pmax(fl$rate, 0.05)), rr = fl$logdens, log = fl$logdens - log(pr$rr))

# ---- Priors ----------------------------------------------------------------------------------------------------------------------------
#' RR-domain SD (s) of the observation noise per beat.
jit_sd <- function(model, th, pr) { M <- MP[[model]]; e <- as.list(th)
  if (M$prior == "m3") return(sqrt(exp(e$lsig) * exp(e$llR) * pr$med) / th[["b"]])
  switch(M$obs, ipfm = sqrt(exp(e$lJ) * pr$med) / th[["b"]], rr = sqrt(exp(e$lJ)), log = sqrt(exp(e$lJ)) * pr$mrr) }
log_prior_as <- function(model, th, pr) { M <- MP[[model]]; e <- as.list(th); s <- spec(model, th, pr); nl <- function(x, m, sd) -0.5 * ((x - m) / sd)^2
  if (M$prior == "m3") { ks <- exp(e$lks); kp <- exp(e$lkp); if (!(kp > ks)) return(-Inf); U <- (kp - ks) / (kp + ks)
    lp <- nl(-log(ks), PR$log_tau_s_mu, PR$sigma_log_tau_s) + nl(-log(kp), PR$log_tau_p_mu, PR$sigma_log_tau_p) + PR$alpha_minus_1 * log(U) + PR$beta_minus_1 * log(1 - U) +
      nl(log(jit_sd(model, th, pr)), PR$log_jit_mu, PR$sigma_log_jit) }
  else { tS <- exp(e$lts); if (M$kernel != "none" && !(s$fast < tS)) return(-Inf)
    lp <- nl(e$lts, log(60), 1.5) + nl(e$lvs, pr$lv0, 2) +
      switch(M$kernel, ou = nl(e$ltz, log(3), 1) + nl(e$lvz, pr$lv0, 2), osc = nl(e$lal, log(0.2), 0.6) + nl(e$lvz, pr$lv0, 2), none = 0) +
      nl(log(jit_sd(model, th, pr)), PR$log_jit_mu, if (M$kernel == "none") 3 else PR$sigma_log_jit) }
  if (has_mod(model)) { if (s$tauP < 3 * s$fast) return(-Inf); lp <- lp + nl(e$ltP, log(60), 0.7) - exp(2 * e$lsP) / 2 + e$lsP }
  if (M$env) lp <- lp + nl(e$les, log(0.3), 1)
  lp }
in_bounds <- function(model, th) { e <- as.list(th); ok <- all(is.finite(th))
  for (nm in intersect(names(e), c("lts", "ltz", "ltP"))) ok <- ok && e[[nm]] > log(0.2) && e[[nm]] < log(5000)
  if (!is.null(e$lsP)) ok <- ok && e$lsP < log(4) && e$lsP > log(1e-3)
  if (!is.null(e$lal)) ok <- ok && e$lal > log(1e-3) && e$lal < log(5)
  if (!is.null(e$lks)) ok <- ok && e$lks > -log(5000) && e$lkp < log(5)
  ok }
as_objective <- function(th, model, pr) { if (!in_bounds(model, th)) return(1e12)
  lp <- log_prior_as(model, th, pr); if (!is.finite(lp)) return(1e12)
  fl <- tryCatch(run_model(model, th, pr), error = function(e) NULL); if (is.null(fl) || !is.finite(fl$LL)) return(1e12)
  v <- -(fl$LL + lp); if (is.finite(v)) v else 1e12 }

# ---- Starting values (from the M3 fit of the same series) --------------------------------------------------------------------------------
m3_theta <- function(f3) c(b = f3$nu0, lks = log(f3$p$ks), lkp = log(f3$p$kp), lsig = log(f3$sig2), llR = log(f3$p$lR))
starts_for <- function(model, f3, pr) { M <- MP[[model]]; nu0 <- f3$nu0; s2 <- f3$sig2; lam <- f3$lam; kp <- f3$p$kp; ks <- f3$p$ks; lR <- f3$p$lR
  modp <- if (has_mod(model)) c(ltP = log(60), lsP = log(0.5)) else NULL; envp <- if (M$env) c(ec = 0, les = log(0.3)) else NULL
  if (M$prior == "m3") return(list(c(m3_theta(f3), modp)))
  sc <- switch(M$obs, ipfm = 1, rr = 1 / nu0^4, log = 1 / nu0^2); srr <- sqrt(s2 * lR * pr$med) / nu0
  b <- switch(M$obs, ipfm = nu0, rr = pr$mrr, log = mean(log(pr$rr))); lJ <- switch(M$obs, ipfm = log(lR * s2), rr = log(srr^2), log = log((srr / pr$mrr)^2))
  fastp <- function(vz) switch(M$kernel, ou = c(ltz = -log(kp), lvz = log(vz)), osc = c(lal = log(0.2), lvz = log(vz)), none = NULL)
  if (M$kernel == "none") { lJp <- log(lR * s2 + 2 * lam * s2 / kp)
    return(list(c(b = b, lts = log(20), lvs = log(s2), lJ = lJp, modp), c(b = b, lts = log(5), lvs = log(s2 * (1 + lam)), lJ = lJp, modp))) }
  tot <- s2 * (1 + lam) * sc
  list(c(b = b, lts = -log(ks), lvs = log(s2 * sc), fastp(lam * s2 * sc), lJ = lJ, modp, envp),
       c(b = b, lts = log(20), lvs = log(tot / 2), fastp(tot / 2), lJ = lJ, modp, envp)) }

#' MAP fit of an AS model (or M3V) to an RR series. f3: the M3 fit of the same series (fit_var("M3")).
fit_as <- function(model, rr, f3 = NULL, lam = NULL, omega = NULL, env_n = length(rr)) {
  if (is.null(f3)) f3 <- fit_var("M3", rr); if (is.null(f3)) return(NULL)
  pr <- prep(rr, model, lam = if (is.null(lam)) f3$lam else lam, omega = omega, env_n = env_n)
  if (model == "M3") return(list(model = model, th = m3_theta(f3), pr = pr, obj = NA_real_))
  best <- NULL
  for (s0 in starts_for(model, f3, pr)) { s0 <- s0[as_pars(model)]
    o <- tryCatch(optim(s0, as_objective, model = model, pr = pr, method = "Nelder-Mead", control = list(maxit = 1000, reltol = 1e-8)), error = function(e) NULL); if (is.null(o)) next
    o2 <- tryCatch(optim(o$par, as_objective, model = model, pr = pr, method = "BFGS", control = list(maxit = 30)), error = function(e) NULL); if (!is.null(o2) && o2$value < o$value) o <- o2
    if (is.null(best) || o$value < best$value) best <- o }
  if (is.null(best) || best$value >= 1e11) return(NULL)
  list(model = model, th = best$par, pr = pr, obj = best$value) }

# ---- Readouts ----------------------------------------------------------------------------------------------------------------------------
#' Per-beat readouts of a fit: chronotropic rate, modulation amplitude A (smoothed mean and 95% band), M3-style fast state, RR log density, PIT.
readouts <- function(f) { model <- f$model; M <- MP[[model]]; s <- spec(model, f$th, f$pr); b <- f$th[["b"]]
  fl <- run_model(model, f$th, f$pr, full = TRUE, smooth = has_mod(model))
  S <- fl$X[, 1]; chrono <- switch(M$obs, ipfm = if (M$prior == "m3") b - fl$X[, 2] + S else b + S, rr = 1 / (b + S), log = exp(-(b + S)))
  base <- if (M$kernel == "none") 0.5 * log(s$R0) else 0.5 * log(s$vz)
  if (has_mod(model)) { g <- fl$gamma; EP <- as.numeric(g %*% s$Pv); cg <- t(apply(g, 1, cumsum))
    q <- function(p) apply(cg, 1, function(z) { k <- which(z >= p)[1]; if (k == 1) s$Pv[1] else approx(z[(k - 1):k], s$Pv[(k - 1):k], p, ties = "ordered")$y })
    A <- base + EP / 2; A_lo <- base + q(0.025) / 2; A_hi <- base + q(0.975) / 2 }
  else { A <- rep(base, length(S)); A_lo <- A_hi <- A }
  list(chrono = chrono, A = A, A_lo = A_lo, A_hi = A_hi, xfast = if (ncol(fl$X) >= 2) fl$X[, 2] else rep(0, length(S)),
       ld = rr_logdens(model, fl, f$pr), pit = fl$pit, gm = f$pr$gm) }
#' ln SD of a per-beat series over a centred window (s).
roll_lsd <- function(x, tb, width = 30) { lo <- findInterval(tb - width / 2, tb) + 1; hi <- findInterval(tb + width / 2, tb)
  vapply(seq_along(x), function(i) log(sd(x[lo[i]:hi[i]])), 0) }
#' RSA-env comparator: ln Hilbert envelope of the 0.15-0.40 Hz band of instantaneous rate, centred 10-s mean, at every beat.
rsa_env <- function(rr, fs = 4, band = c(0.15, 0.40), width = 10) {
  tt <- cumsum(rr); g <- seq(tt[1], tt[length(tt)], by = 1 / fs); x <- approx(tt, 1 / rr, xout = g)$y; x <- x - mean(x); n <- length(x)
  X <- stats::fft(x); i <- 0:(n - 1); f <- i * fs / n; pos <- i > 0 & i < n / 2; X[!(pos & f >= band[1] & f <= band[2])] <- 0; X[pos] <- 2 * X[pos]
  le <- log(pmax(Mod(stats::fft(X, inverse = TRUE) / n), 1e-6)); w <- width * fs; le <- as.numeric(stats::filter(le, rep(1 / w, w), sides = 2)); approx(g, le, xout = tt, rule = 2)$y }
#' Residual diagnostics from the PIT: KS pass and PACF violations (gated beats out).
diag_pit <- function(pit, gm) { z <- qnorm(pmin(pmax(pit[gm < CTL$diag_gate_max], 1e-10), 1 - 1e-10)); nz <- length(z)
  c(ks_ok = unname(ks.test(z, "pnorm")$statistic) < 1.36 / sqrt(nz),
    pacf_viol = sum(abs(as.numeric(pacf(z, lag.max = min(CTL$pacf_lag_max, nz - 5), plot = FALSE)$acf)) > qnorm(0.975) / sqrt(nz))) }

# ---- Held-out forward score on the common RR scale -----------------------------------------------------------------------------------------
#' Mean RR log density of the last (1 - frac) beats for each model, with every parameter fitted on the first frac of beats.
heldout_all <- function(rr, models, frac = 0.7) { n <- length(rr); nh <- floor(frac * n); hd <- rr[seq_len(nh)]
  f3 <- fit_var("M3", hd); if (is.null(f3)) return(setNames(rep(NA_real_, length(models)), models)); om <- peak_omega(hd, prepare_series(hd)$priors)
  vapply(models, function(m) { fh <- tryCatch(fit_as(m, hd, f3, omega = om), error = function(e) NULL); if (is.null(fh)) return(NA_real_)
    pr <- prep(rr, m, lam = f3$lam, omega = om, env_n = nh); fl <- tryCatch(run_model(m, fh$th, pr), error = function(e) NULL); if (is.null(fl)) return(NA_real_)
    ld <- rr_logdens(m, fl, pr); idx <- (nh + 1):n; idx <- idx[pr$gm[idx] < CTL$lik_gate_max]; mean(ld[idx]) }, 0) }

# ---- Generators --------------------------------------------------------------------------------------------------------------------------
S0_SETS <- list(slow = c(tauP = 60, sP = 0.6), fast = c(tauP = 20, sP = 0.4))
#' AS-ou generator: rate nu0 + S - z, z's noise scaled by e^P, integrate-and-fire with threshold noise. Truths at the beats.
gen_as <- function(set, seed, dur = 600, h = 0.02, nu0 = 1.1, tS = 60, vS = 0.05^2, tz = 3, vz = 0.04^2, s_rr = 0.003) {
  set.seed(seed); pp <- S0_SETS[[set]]; burn <- 300; n <- round((dur + burn) / h); t <- (0:(n - 1)) * h - burn
  ou <- function(tau, v) { a <- exp(-h / tau); as.numeric(stats::filter(rnorm(n, 0, sqrt(v * (1 - a^2))), a, method = "recursive", init = rnorm(1, 0, sqrt(v)))) }
  u <- ou(pp[["tauP"]], 1); P <- pp[["sP"]] * u - pp[["sP"]]^2 / 2; S <- ou(tS, vS)
  a <- exp(-h / tz); z <- as.numeric(stats::filter(rnorm(n) * sqrt(vz * exp(P) * (1 - a^2)), a, method = "recursive", init = rnorm(1, 0, sqrt(vz))))
  rate <- pmax(nu0 + S - z, 0.3); keep <- t >= 0; t <- t[keep]; rate <- rate[keep]; P <- P[keep]; S <- S[keep]
  phase <- cumsum(rate * h); thr <- cumsum(1 + rnorm(ceiling(max(phase)) + 5, 0, s_rr * nu0)); thr <- thr[thr < max(phase)]
  tb <- approx(phase, t, xout = thr)$y; tb <- tb[is.finite(tb)]; at <- function(x) approx(t, x, xout = tb[-1])$y
  list(rr = diff(tb), tb = tb[-1], A_true = 0.5 * log(vz) + at(P) / 2, chrono = nu0 + at(S), sP = pp[["sP"]], tauP = pp[["tauP"]]) }

S1_SCEN6 <- c(S1_SCEN, list(resp_depth = c(v = 0, s = 0)))
#' Neutral generator of experiments/saipai and xs_level, extended: returns the vagal tone v(t) and the chronotropic truth; scenario resp_depth
#' halves the respiratory depth at t_c with no autonomic change. Identical to xs_level's gen_neutral for the other scenarios (same draws).
gen_neutral2 <- function(scen, seed, dur = 600, t_c = 300, h = 0.05) {
  set.seed(seed); burn <- 300; n <- round((dur + burn) / h); t <- (0:(n - 1)) * h - burn
  noise <- function(fc, cv) { w <- rnorm(n); z <- lp1(lp1(w, fc, h), fc, h); z <- z - mean(z); cv * z / sd(z) }
  st <- S1_SCEN6[[scen]]
  ramp <- if (scen == "exercise") NULL else 1 / (1 + exp(-(t - t_c) / (20 / 4.4)))
  step_v <- if (scen == "exercise") st[["v"]] * pmax(0, 1 - exp(-(t - t_c) / 10)) else st[["v"]] * ramp
  step_s <- if (scen == "exercise") st[["s"]] * pmax(0, 1 - exp(-(t - t_c) / 60)) else st[["s"]] * ramp
  v <- 1 + step_v + noise(0.03, 0.10); s <- 1 + step_s + noise(0.01, 0.10) + 0.08 * sin(2 * pi * runif(1, 0.08, 0.12) * t + runif(1, 0, 2 * pi))
  f_r <- runif(1, 0.2, 0.33); a_r <- runif(1, 0.1, 0.3); f_v <- runif(1, 0.15, 0.40); f_s <- runif(1, 0.015, 0.03)
  Gv <- runif(1, 25, 40); Gs <- runif(1, 5, 15); HRi <- runif(1, 95, 110)
  depth <- a_r * (if (scen == "resp_depth") 1 - 0.5 * ramp else 1)
  Tv <- function(u) delay(lp1(u, f_v, h), 0.3, h); Ts <- function(u) delay(lp1(lp1(u, f_s, h), f_s, h), 2, h)
  hr <- HRi - Gv * Tv(v * (1 + depth * sin(2 * pi * f_r * t + runif(1, 0, 2 * pi)))) + Gs * Ts(s)
  cv <- Gv * Tv(v); cs <- Gs * Ts(s)
  keep <- t >= 0; t <- t[keep]; hr <- hr[keep]; cv <- cv[keep]; cs <- cs[keep]; v <- v[keep]
  phase <- cumsum(hr / 60 * h); thr <- cumsum(1 + rnorm(ceiling(max(phase)) + 5, 0, 0.01)); thr <- thr[thr < max(phase)]
  tb <- approx(phase, t, xout = thr)$y; tb <- tb[is.finite(tb)]; at <- function(x) approx(t, x, xout = tb[-1])$y
  list(rr = diff(tb), tb = tb[-1], lv = log(at(v)), chrono = (HRi - at(cv) + at(cs)) / 60) }

# ---- Scoring -----------------------------------------------------------------------------------------------------------------------------
cc <- function(a, b) suppressWarnings(cor(a, b, use = "complete.obs"))
step_z <- function(x, tb, from, to, t_c) { xb <- bin_mean(tb, x, from, to); mid <- head(seq(from, to, by = 10), -1) + 5; pre <- mid < t_c; post <- mid >= t_c + 60
  (mean(xb[post], na.rm = TRUE) - mean(xb[pre], na.rm = TRUE)) / sd(xb[pre], na.rm = TRUE) }
