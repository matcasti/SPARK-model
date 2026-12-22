# ==============================================================================
# experiments/physobs/lib.R -- EXPERIMENTAL (README.md). M3 with physiologically motivated observation models (TH, PRC, KIN, MUL, BARO, SHOT):
# specification, priors, MAP fits, readouts, held-out score on the common RR scale, mechanism generators (gen_phys), PPC simulation and statistics.
# Source after analysis/00_setup.R, with the system compiler first on the PATH and CPLUS_INCLUDE_PATH set.
# ==============================================================================
source("experiments/asym/lib.R")   # xs_level helpers (fit_var, gate_mult, PR, CTL, lp1, delay, bin_mean, boot_ci, score_s, lyap), cc, diag_pit
dir.create("experiments/physobs/_out/cache", showWarnings = FALSE, recursive = TRUE)
suppressMessages(Rcpp::sourceCpp("experiments/physobs/phys_filter.cpp", cacheDir = "experiments/physobs/_out/cache"))

PH_MODELS <- c("M3", "TH", "PRC", "KIN", "MUL", "MUL0", "BARO", "SHOT")
MECHS <- c("TH", "PRC", "KIN", "MUL", "BARO", "SHOT")
EXTRA <- list(M3 = character(0), TH = "lw", PRC = c("z1", "z2"), KIN = c("ltvu", "ltvd", "ltsu", "ltsd"), MUL = "cb", MUL0 = character(0),
              BARO = c("ltbp", "lsbp", "lGv", "lGs", "ltd"), SHOT = c("ltT", "lsT", "lV0"))
ph_pars <- function(model) c("b", "lks", "lkp", "lsig", "llR", EXTRA[[model]])
is_log <- function(model) model %in% c("MUL", "MUL0")
N_SUB <- 8L; VL_STEP <- 4e-3

#' Per-record inputs (rbar: the mean RR the baroreflex input is centred on; from the fitted data for held-out scoring).
ph_prep <- function(rr, model, lam, rbar = mean(rr)) {
  list(rr = rr, gm = gate_mult(rr), lam = lam, med = median(rr), rbar = rbar, u = c(0, head(rr, -1) - rbar)) }

# ---- Specification ------------------------------------------------------------------------------------------------------------------------
ph_spec <- function(model, th, pr) { e <- as.list(th); ks <- exp(e$lks); kp <- exp(e$lkp); s2 <- exp(e$lsig); vz <- pr$lam * s2; b <- e$b
  o <- list(Zw = 1, hend = c(0, 0), cvag = c(0, 0), c_bil = 0, bis = 0L, bip = 1L, dir_v = c(-1L, -1L), dir_s = c(-1L, -1L), Bin = c(0, 0), Pv = 0, Mv = 0,
            tauP = 60, qmod = FALSE, rdt = !is_log(model), R0 = exp(e$llR) * s2, vl = VL_STEP, iv = 2L, is = 1L, b = b)
  A <- diag(c(-ks, -kp)); Wa <- diag(c(2 * ks * s2, 0)); Wb <- diag(c(0, 2 * kp * vz)); cint <- c(1, -1); P0a <- diag(c(s2, 0)); P0b <- diag(c(0, vz))
  if (model == "TH") { w <- plogis(e$lw); cint <- c(1, -(1 - w)); o$hend <- c(0, -w / b); o$omega <- w }
  if (model == "PRC") { ph <- (seq_len(N_SUB) - 0.5) / N_SUB; o$Zw <- 1 + e$z1 * cos(2 * pi * ph) + e$z2 * sin(2 * pi * ph); o$cvag <- c(0, -1); o$crate <- c(1, -(1 + e$z1)) }
  if (model %in% c("MUL", "MUL0")) { o$c_bil <- if (model == "MUL") e$cb else 0 }
  if (model == "KIN") { tv <- exp(c(e$ltvd, e$ltvu)); ts <- exp(c(e$ltsd, e$ltsu))         # index 1 = falling, 2 = rising
    mk <- function(iv, is) { A <- matrix(0, 4, 4); A[1, 1] <- -ks; A[2, 2] <- -kp; A[3, 1] <- 1 / ts[is]; A[3, 3] <- -1 / ts[is]; A[4, 2] <- 1 / tv[iv]; A[4, 4] <- -1 / tv[iv]; A }
    o$Alist <- list(mk(1, 1), mk(1, 2), mk(2, 1), mk(2, 2)); A <- o$Alist[[4]]
    Wa <- diag(c(2 * ks * s2, 0, 0, 0)); Wb <- diag(c(0, 2 * kp * vz, 0, 0)); cint <- c(0, 0, 1, -1); o$hend <- rep(0, 4); o$cvag <- rep(0, 4); o$Bin <- rep(0, 4)
    Am <- mk(1, 1); Am[3, c(1, 3)] <- c(1, -1) * 2 / sum(ts); Am[4, c(2, 4)] <- c(1, -1) * 2 / sum(tv)
    P0a <- lyap(Am, Wa); P0b <- lyap(Am, Wb); o$dir_v <- c(1L, 3L); o$dir_s <- c(0L, 2L); o$iv <- 4L; o$is <- 3L }
  if (model == "BARO") { tbp <- exp(e$ltbp); sbp <- exp(e$lsbp); Gv <- exp(e$lGv); Gs <- exp(e$lGs); td <- exp(e$ltd)
    A <- matrix(0, 5, 5); A[1, 1] <- -ks; A[1, 5] <- -Gs; A[2, 2] <- -kp; A[2, 3] <- Gv; A[3, 3] <- -1 / tbp; A[4, 3] <- 2 / td; A[4, 4] <- -2 / td; A[5, 4] <- 2 / td; A[5, 5] <- -2 / td
    Wa <- diag(c(2 * ks * s2, 0, 2 * sbp^2 / tbp, 0, 0)); Wb <- diag(c(0, 2 * kp * vz, 0, 0, 0)); cint <- c(1, -1, 0, 0, 0); o$hend <- rep(0, 5); o$cvag <- rep(0, 5)
    o$Bin <- c(0, 0, -1, 0, 0); P0a <- lyap(A, Wa); P0b <- lyap(A, Wb) }
  if (model == "SHOT") { sT <- exp(e$lsT); V0 <- exp(e$lV0); o$Pv <- sT * U_GRID - sT^2 / 2; o$Mv <- -V0 * (exp(o$Pv) - 1); o$tauP <- exp(e$ltT); o$qmod <- TRUE; o$sT <- sT; o$V0 <- V0 }
  if (is.null(o$Alist)) o$Alist <- list(A)
  c(o, list(Wa = Wa, Wb = Wb, cint = cint, crate = if (is.null(o$crate)) cint else o$crate, P0a = P0a, P0b = P0b, ks = ks, kp = kp, s2 = s2, vz = vz)) }

ph_run <- function(model, th, pr, full = FALSE) { s <- ph_spec(model, th, pr); rr <- pr$rr
  y <- if (is_log(model)) -log(rr) - th[["b"]] else 1 - th[["b"]] * rr
  phys_filter(y, rr, pr$gm, s$Alist, s$Wa, s$Wb, s$cint, s$cvag, s$Zw, s$hend, if (is_log(model)) 1 / rr else rep(1, length(rr)),
              s$c_bil, s$bis, s$bip, s$dir_v, s$dir_s, s$Bin, pr$u, s$P0a, s$P0b, s$R0, s$rdt, s$qmod, s$Pv, s$Mv, TRUE, s$tauP,
              s$crate, th[["b"]], CTL$lik_gate_max, s$vl, full, FALSE) }
ph_logdens <- function(model, fl, pr) if (is_log(model)) fl$logdens - log(pr$rr) else fl$logdens + log(pmax(fl$rate, 0.05))

# ---- Priors and objective ---------------------------------------------------------------------------------------------------------------
ph_jit <- function(model, th, pr) { s2 <- exp(th[["lsig"]]); lR <- exp(th[["llR"]]); if (is_log(model)) sqrt(s2 * lR) * pr$med else sqrt(s2 * lR * pr$med) / th[["b"]] }
nl <- function(x, m, sd) -0.5 * ((x - m) / sd)^2
ph_prior <- function(model, th, pr) { e <- as.list(th); ks <- exp(e$lks); kp <- exp(e$lkp); if (!(kp > ks)) return(-Inf); U <- (kp - ks) / (kp + ks)
  lp <- nl(-log(ks), PR$log_tau_s_mu, PR$sigma_log_tau_s) + nl(-log(kp), PR$log_tau_p_mu, PR$sigma_log_tau_p) + PR$alpha_minus_1 * log(U) + PR$beta_minus_1 * log(1 - U) +
    nl(log(ph_jit(model, th, pr)), PR$log_jit_mu, PR$sigma_log_jit)
  lp + switch(model,
    TH = { w <- plogis(e$lw); log(w) + log(1 - w) },
    PRC = if (e$z1^2 + e$z2^2 >= 0.95) -Inf else nl(e$z1, 0, 0.3) + nl(e$z2, 0, 0.3),
    KIN = nl(e$ltvu, log(0.5), 0.7) + nl(e$ltvd, log(0.5), 0.7) + nl(e$ltsu, log(5), 0.7) + nl(e$ltsd, log(5), 0.7),
    MUL = nl(e$cb, 0, 3),
    BARO = nl(e$ltbp, log(2), 0.5) + nl(e$lsbp, log(0.02), 1) + nl(e$lGv, log(0.2), 1.5) + nl(e$lGs, log(0.01), 1.5) + nl(e$ltd, log(2.5), 0.3),
    SHOT = if (exp(e$ltT) < 3 / kp) -Inf else nl(e$ltT, log(60), 0.7) - exp(2 * e$lsT) / (2 * 0.25) + e$lsT + nl(e$lV0, log(0.6), 0.5),
    0) }
ph_bounds <- function(model, th) { e <- as.list(th); if (!all(is.finite(th))) return(FALSE)
  ok <- e$lks > -log(5000) && e$lkp < log(5) && abs(e$lsig) < 30 && e$llR > log(1e-6) && e$llR < log(10) && (is_log(model) || e$b > 0.2)
  for (nm in intersect(names(e), c("ltvu", "ltvd", "ltsu", "ltsd", "ltbp", "ltd"))) ok <- ok && e[[nm]] > log(0.02) && e[[nm]] < log(120)
  if (!is.null(e$ltT)) ok <- ok && e$ltT > log(1) && e$ltT < log(5000)
  if (!is.null(e$lsT)) ok <- ok && e$lsT > log(1e-3) && e$lsT < log(3)
  if (!is.null(e$lGv)) ok <- ok && e$lGv > log(1e-5) && e$lGv < log(20) && e$lGs > log(1e-6) && e$lGs < log(5) && e$lsbp > log(1e-4) && e$lsbp < log(1)
  if (!is.null(e$lw)) ok <- ok && abs(e$lw) < 12
  if (!is.null(e$cb)) ok <- ok && abs(e$cb) < 50
  if (!is.null(e$lV0)) ok <- ok && e$lV0 > log(0.01) && e$lV0 < log(5)
  ok }
ph_obj <- function(th, model, pr) { if (!ph_bounds(model, th)) return(1e12); lp <- ph_prior(model, th, pr); if (!is.finite(lp)) return(1e12)
  fl <- tryCatch(ph_run(model, th, pr), error = function(e) NULL); if (is.null(fl) || !is.finite(fl$LL)) return(1e12)
  v <- -(fl$LL + lp); if (is.finite(v)) v else 1e12 }

# ---- Fitting ----------------------------------------------------------------------------------------------------------------------------
m3_base <- function(f3, model) { th <- c(b = f3$nu0, lks = log(f3$p$ks), lkp = log(f3$p$kp), lsig = log(f3$sig2), llR = log(f3$p$lR))
  if (is_log(model)) { th[["b"]] <- log(f3$nu0); th[["lsig"]] <- log(f3$sig2 / f3$nu0^2) }; th }
ph_starts <- function(model) switch(model, M3 = list(NULL), MUL0 = list(NULL),
  TH = list(c(lw = qlogis(0.05)), c(lw = qlogis(0.7))), PRC = list(c(z1 = 0, z2 = 0), c(z1 = 0.3, z2 = 0)),
  KIN = list(log(c(ltvu = 0.5, ltvd = 0.5, ltsu = 5, ltsd = 5)), log(c(ltvu = 1, ltvd = 0.2, ltsu = 5, ltsd = 20))), MUL = list(c(cb = 0), c(cb = 2)),
  BARO = list(log(c(ltbp = 2, lsbp = 0.02, lGv = 0.02, lGs = 0.002, ltd = 2.5)), log(c(ltbp = 2, lsbp = 0.02, lGv = 0.3, lGs = 0.02, ltd = 2.5))),
  SHOT = list(log(c(ltT = 60, lsT = 0.05, lV0 = 0.6)), log(c(ltT = 60, lsT = 0.4, lV0 = 0.6))))
#' MAP fit of a model to RR, started from the production M3 fit f3. M3 itself is refined in the same framework (its objective is ΔLP's baseline).
ph_fit <- function(model, rr, f3, rbar = mean(rr)) { pr <- ph_prep(rr, model, f3$lam, rbar); best <- NULL
  for (ex in ph_starts(model)) { s0 <- c(m3_base(f3, model), ex)[ph_pars(model)]; if (model == "SHOT") s0[["ltT"]] <- max(s0[["ltT"]], log(4 / f3$p$kp))
    o <- tryCatch(optim(s0, ph_obj, model = model, pr = pr, method = "Nelder-Mead", control = list(maxit = if (model %in% c("M3", "MUL0")) 400 else 1000, reltol = 1e-8)), error = function(e) NULL); if (is.null(o)) next
    o2 <- tryCatch(optim(o$par, ph_obj, model = model, pr = pr, method = "BFGS", control = list(maxit = 30)), error = function(e) NULL); if (!is.null(o2) && o2$value < o$value) o <- o2
    if (is.null(best) || o$value < best$value) best <- o }
  if (is.null(best) || best$value >= 1e11) return(NULL)
  list(model = model, th = best$par, pr = pr, obj = best$value) }

#' Readouts: filtered vagal and sympathetic effects (Hz; positive vagal = slowing), RR log density, PIT, latent pressure (BARO).
ph_readouts <- function(f) { m <- f$model; s <- ph_spec(m, f$th, f$pr); fl <- ph_run(m, f$th, f$pr, full = TRUE); X <- fl$X
  if (is_log(m)) { nu <- exp(f$th[["b"]] + X[, 1] - X[, 2] - s$c_bil * X[, 1] * X[, 2]); vag <- nu * X[, 2] * (1 + s$c_bil * X[, 1]); sym <- nu * X[, 1] }
  else { vag <- X[, s$iv]; sym <- X[, s$is]; if (m == "SHOT") vag <- vag - fl$off }
  list(vagal = vag, symp = sym, ld = ph_logdens(m, fl, f$pr), pit = fl$pit, gm = f$pr$gm, p = if (m == "BARO") X[, 3] else NULL) }
#' Mechanism parameters reported per fit.
ph_mech <- function(f) { e <- as.list(f$th); switch(f$model,
  TH = list(omega = plogis(e$lw)), PRC = list(z1 = e$z1, z2 = e$z2), KIN = list(rv = e$ltvu - e$ltvd, rs = e$ltsd - e$ltsu, tvu = exp(e$ltvu), tvd = exp(e$ltvd), tsu = exp(e$ltsu), tsd = exp(e$ltsd)),
  MUL = list(c = e$cb), BARO = list(Gv = exp(e$lGv), Gs = exp(e$lGs), tbp = exp(e$ltbp), td = exp(e$ltd)), SHOT = list(sT = exp(e$lsT), tauT = exp(e$ltT), V0 = exp(e$lV0)), list()) }
#' Signed-mechanism check: TRUE when the fit has the generator's sign (NA for unsigned mechanisms).
ph_sign_ok <- function(model, mech) switch(model, TH = mech$omega > 0.5, PRC = mech$z1 > 0, KIN = mech$rv > 0 && mech$rs > 0, MUL = mech$c > 0, NA)

# ---- One record: every model's fit, readouts, ΔLP, held-out --------------------------------------------------------------------------------
#' Held-out log density of the last (1 - frac) beats, parameters from the first frac (M3: the production fit of the head, run in this filter).
ph_heldout <- function(model, rr, frac = 0.7, f3h = NULL) { n <- length(rr); nh <- floor(frac * n); hd <- rr[seq_len(nh)]
  if (is.null(f3h)) f3h <- fit_var("M3", hd); if (is.null(f3h)) return(NA_real_)
  th <- if (model == "M3") m3_base(f3h, "M3") else { fh <- tryCatch(ph_fit(model, hd, f3h), error = function(e) NULL); if (is.null(fh)) return(NA_real_); fh$th }
  pr <- ph_prep(rr, model, f3h$lam, rbar = mean(hd)); fl <- tryCatch(ph_run(model, th, pr), error = function(e) NULL); if (is.null(fl)) return(NA_real_)
  ld <- ph_logdens(model, fl, pr); idx <- (nh + 1):n; idx <- idx[pr$gm[idx] < CTL$lik_gate_max]; mean(ld[idx]) }

# ---- Simulation from a fit (PPC) ----------------------------------------------------------------------------------------------------------
ph_simulate <- function(f, dur, seed, h = 0.005, burn = 60) { m <- f$model; s <- ph_spec(m, f$th, f$pr); th <- f$th
  W <- diag(s$Wa) + diag(s$Wb); z <- if (m == "PRC") c(th[["z1"]], th[["z2"]]) else c(0, 0)
  phys_sim(dur, h, burn, s$Alist, W, s$cint, s$cvag, z[1], z[2], s$hend, th[["b"]], is_log(m), s$c_bil, s$bis, s$bip, s$dir_v, s$dir_s, s$Bin, f$pr$rbar,
           s$R0, s$rdt, s$tauP, if (m == "SHOT") s$sT else 0, if (m == "SHOT") s$V0 else 0, 1L, as.integer(seed)) }
#' PPC statistics of an RR series: Porta's index (% negative ΔRR), Guzik's index (% of squared positive ΔRR), amplitude-level
#' Spearman correlation across 30-s windows (mean RR vs SD of ΔRR).
ppc_stats <- function(rr, tb = cumsum(rr), win = 30) { d <- diff(rr); nz <- d[d != 0]
  k <- floor((tb[-1] - tb[2]) / win); w <- data.table(k = k, d = d, r = rr[-1])[, .(m = mean(r), s = sd(d), n = .N), by = k][n >= 10 & s > 0]
  lvl <- if (nrow(w) >= 5) suppressWarnings(cor(w$m, w$s, method = "spearman")) else NA_real_
  c(porta = 100 * mean(nz < 0), guzik = 100 * sum(d[d > 0]^2) / sum(d^2), lvl = lvl) }

# ---- Mechanism generators (S1 with mech = "none", S3) ---------------------------------------------------------------------------------------
SCEN6 <- c(S1_SCEN, list(resp_depth = c(v = 0, s = 0)))
asym_lag <- function(x, tu, td, h) { y <- x; au <- 1 - exp(-h / tu); ad <- 1 - exp(-h / td); for (i in 2:length(x)) y[i] <- y[i - 1] + (x[i] - y[i - 1]) * (if (x[i] > y[i - 1]) au else ad); y }
#' The neutral generator (experiments/saipai, xs_level) with one mechanism switched on. Returns RR, beat times and the true vagal and
#' sympathetic chronotropic effects (bpm; vagal positive = slowing) at the beats.
gen_phys <- function(mech, scen, seed, dur = 600, t_c = 300, h = 0.02) {
  set.seed(seed); burn <- 300; n <- round((dur + burn) / h); t <- (0:(n - 1)) * h - burn
  noise <- function(fc, cv) { w <- rnorm(n); z <- lp1(lp1(w, fc, h), fc, h); z <- z - mean(z); cv * z / sd(z) }
  st <- SCEN6[[scen]]; ramp <- 1 / (1 + exp(-(t - t_c) / (20 / 4.4)))
  step_v <- if (scen == "exercise") st[["v"]] * pmax(0, 1 - exp(-(t - t_c) / 10)) else st[["v"]] * ramp
  step_s <- if (scen == "exercise") st[["s"]] * pmax(0, 1 - exp(-(t - t_c) / 60)) else st[["s"]] * ramp
  v <- 1 + step_v + noise(0.03, 0.10); s <- 1 + step_s + noise(0.01, 0.10) + 0.08 * sin(2 * pi * runif(1, 0.08, 0.12) * t + runif(1, 0, 2 * pi))
  f_r <- runif(1, 0.2, 0.33); a_r <- runif(1, 0.1, 0.3); f_v <- runif(1, 0.15, 0.40); f_s <- runif(1, 0.015, 0.03)
  Gv <- runif(1, 25, 40); Gs <- runif(1, 5, 15); HRi <- runif(1, 95, 110); phr <- runif(1, 0, 2 * pi)
  depth <- a_r * (if (scen == "resp_depth") 1 - 0.5 * ramp else 1); resp <- 1 + depth * sin(2 * pi * f_r * t + phr)
  vin <- v * resp; if (mech == "SHOT") vin <- vin + 0.15 * sqrt(pmax(v, 0.05)) * noise(0.15, 1)
  Tv <- function(u) delay(lp1(u, f_v, h), 0.3, h); Ts <- function(u) delay(lp1(lp1(u, f_s, h), f_s, h), 2, h)
  thr_sd <- 0.01; beats <- NULL
  if (mech == "BARO") { b <- baro_loop(vin, s, h, t, Gv, Gs, HRi, f_v, f_s, thr_sd); cv <- b$cv; cs <- b$cs; beats <- b$tb }
  else { cv <- Gv * Tv(vin); cs <- Gs * Ts(s) }
  if (mech == "KIN") { cv <- asym_lag(cv, 1.5, 0.2, h); cs <- asym_lag(cs, 5, 30, h) }
  tv <- cv
  if (mech == "MUL") { tv <- cv * (1 + (cs - mean(cs)) / HRi); hr <- HRi * exp(cs / HRi - tv / HRi) }   # bilinear term c = +1 in model units
  else hr <- HRi - cv + cs
  if (is.null(beats)) beats <- switch(mech,
    TH = { r <- (HRi + cs) / 60; th <- 1 + cv / (HRi + mean(cs) - mean(cv)); Phi <- cumsum(r * h); i0 <- 1L; out <- numeric(0)
      repeat { w <- (i0 + 1L):min(n, i0 + round(4 / h)); k <- which(Phi[w] - Phi[i0] >= th[w] + rnorm(1, 0, thr_sd))[1]; if (is.na(k) || w[k] >= n) break; i0 <- w[k]; out <- c(out, t[i0]) }; out },
    PRC = { ph <- 0; thr <- 1 + rnorm(1, 0, thr_sd); out <- numeric(0)
      for (i in seq_len(n)) { ph <- ph + max(HRi + cs[i] - (1 + 0.6 * cos(2 * pi * min(ph, 1))) * cv[i], 20) / 60 * h; if (ph >= thr) { out <- c(out, t[i]); ph <- 0; thr <- 1 + rnorm(1, 0, thr_sd) } }; out },
    { phase <- cumsum(hr / 60 * h); thr <- cumsum(1 + rnorm(ceiling(max(phase)) + 5, 0, thr_sd)); thr <- thr[thr < max(phase)]; approx(phase, t, xout = thr)$y })
  beats <- beats[is.finite(beats) & beats >= 0]; tb <- beats[-1]; at <- function(x) approx(t, x, xout = tb)$y
  list(rr = diff(beats), tb = tb, vagal = at(tv), symp = at(cs)) }
#' Closed baroreflex loop for gen_phys: a beat-driven pressure deviation p (decay 2 s, jump -(RR - RR0)) raises vagal input (loop gain 0.4) and,
#' after 2.5 s, lowers sympathetic input (loop gain 0.3); transfer functions as in the neutral generator, run sequentially.
baro_loop <- function(vin, s, h, t, Gv, Gs, HRi, f_v, f_s, thr_sd) { n <- length(t); RR0 <- 60 / (HRi - Gv + Gs); acc <- 1 / (1 - exp(-RR0 / 2))
  kv <- 0.4 * 60 / (RR0^2 * Gv * acc); ks <- 0.3 * 60 / (RR0^2 * Gs * acc)
  av <- exp(-2 * pi * f_v * h); as_ <- exp(-2 * pi * f_s * h); dv <- round(0.3 / h); ds <- round(2 / h); db <- round(2.5 / h); dp <- exp(-h / 2)
  lv <- vin[1]; l1 <- s[1]; l2 <- s[1]; LV <- numeric(n); LS <- numeric(n); P <- numeric(n); p <- 0; ph <- 0; thr <- 1 + rnorm(1, 0, thr_sd); last <- t[1]; out <- numeric(0)
  cv <- numeric(n); cs <- numeric(n)
  for (i in seq_len(n)) {
    P[i] <- p; pb <- if (i > db) P[i - db] else 0
    lv <- av * lv + (1 - av) * (vin[i] + kv * p); LV[i] <- lv
    l1 <- as_ * l1 + (1 - as_) * (s[i] - ks * pb); l2 <- as_ * l2 + (1 - as_) * l1; LS[i] <- l2
    cv[i] <- Gv * (if (i > dv) LV[i - dv] else LV[1]); cs[i] <- Gs * (if (i > ds) LS[i - ds] else LS[1])
    ph <- ph + max(HRi - cv[i] + cs[i], 20) / 60 * h; p <- p * dp
    if (ph >= thr) { out <- c(out, t[i]); rr <- t[i] - last; last <- t[i]; p <- p - (rr - RR0); ph <- 0; thr <- 1 + rnorm(1, 0, thr_sd) } }
  list(cv = cv, cs = cs, tb = out) }
