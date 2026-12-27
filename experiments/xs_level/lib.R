# ==============================================================================
# experiments/xs_level/lib.R -- EXPERIMENTAL (README.md). Variants M3, V2, E2, VSP, V2E2, VSPE2 on a generic linear IPFM filter; MAP fits; readouts; neutral generator.
# Source after analysis/00_setup.R, with the system compiler first on the PATH.
# ==============================================================================
dir.create("experiments/xs_level/_out/cache", showWarnings = FALSE, recursive = TRUE)
suppressMessages(Rcpp::sourceCpp("experiments/xs_level/gen_filter.cpp", cacheDir = "experiments/xs_level/_out/cache"))
PR <- spark_priors(); CTL <- spark_control()
VARIANTS <- c("M3", "V2", "E2", "VSP", "V2E2", "VSPE2")
XP <- list(tau_v = c(log(30), 0.5), rho = c(8.5, 1.5), lq = c(log(1 / 300), 1.5))     # priors of the new parameters
has <- function(v, what) switch(what, V2 = grepl("^V2", v), E2 = grepl("E2$", v), VSP = grepl("^VSP", v), A = grepl("^V2A", v))
# Post hoc: V2r50 / V2r95 = V2 with rho fixed at 0.50 / 0.95 (trade-off sweep); V2A = V2 + RSA log-amplitude channel loading on the slow vagal state.
RHO_FIXED <- c(V2r50 = 0.50, V2r95 = 0.95)
XP$lb <- c(log(3), 1); XP$lRa <- c(log(50), 3)
# Post hoc after the full dev run: V2AR = V2A with the amplitude taken on instantaneous heart rate (RR amplitude also falls when rate rises sympathetically);
# V2AF = V2AR with beta pinned (logN(ln 3, 0.3), centre unchanged, not tuned to the generator) and a weak rho prior Beta(2, 2), so the channel, not the prior, sets the split.
A_RATE <- c("V2AR", "V2AF", "V2AT"); XP_AF <- list(lb = c(log(3), 0.3), rho = c(1, 1)); AF <- c("V2AF", "V2AT")
# Post hoc 3 (mixed changes): V2AT = V2AF with the channel loading on the total vagal level, i.e. x_ps plus a 5-s low-pass m of the fast vagal state
# (in V2AF the fast state, unconstrained by the channel, carried the sustained residual of mixed changes in the filter). T_LOW = 5 s.
T_LOW <- 5
# Post hoc 4: V2ATO = V2AT plus the damped respiratory oscillator of experiments/m3plus (M3O): z = z1 + i z2, dz = (-alpha + i omega) z dt + noise, Var(z1) = lo * sig2,
# entering the rate through the vagal pathway; omega fixed at the wavelet peak in 0.12-0.45 Hz; ln alpha ~ N(ln 0.2, 0.6) as in M3O.
# The anchor fixes the TOTAL fast-band variance lam * sig2: the oscillator takes a fraction phi ~ Beta(1.5, 1.5), the fast OU the rest (p$lo holds phi).
# A first try with M3O's separate oscillator variance (lo * sig2 on top of lam * sig2) let the oscillator shrink sig2 3-6x, so x_s (variance (1-rho) sig2)
# could not follow sympathetic steps (sympathetic-only share 0.10-0.24; the fast vagal state held the level).
# The 5-s low-pass m loaded by the amplitude channel is driven by x_pf only. A first try drove it by x_pf + z1: with a near-undamped oscillator (alpha -> 0.01,
# large lo) the oscillating residual in m weakened the channel and the sympathetic-only share fell to 0.10-0.24. A narrow-band oscillator cannot hold a level anyway.
A_RATE <- c(A_RATE, "V2ATO"); AF <- c(AF, "V2ATO"); .OM <- new.env(); .OM$w <- 2 * pi * 0.25
has_osc <- function(v) v == "V2ATO"
peak_omega <- function(rr, priors, lo = 0.12, hi = 0.45) {
  tt <- cumsum(rr); g <- seq(min(tt), max(tt), by = 1 / priors$cwt_fs); hr <- splinefun(tt, 1 / rr, method = "monoH.FC")(g)
  invisible(capture.output(w <- biwavelet::wt(cbind(g, hr - mean(hr)), do.sig = FALSE))); pm <- w$power; for (i in seq_len(ncol(pm))) pm[w$period > w$coi[i], i] <- NA
  pw <- rowMeans(pm, na.rm = TRUE); f <- 1 / w$period; k <- is.finite(pw) & pw > 0 & f >= lo & f <= hi; if (!any(k)) return(2 * pi * 0.25); 2 * pi * f[k][which.max(pw[k])] }

gate_mult <- function(dy) { n <- length(dy); jb <- c(0, abs(diff(dy)) / pmax(dy[-n], 1e-6)); jf <- c(abs(diff(dy)) / pmax(dy[-n], 1e-6), 0)
  pmin(1 + (pmax(jb, jf) / CTL$jump_threshold)^CTL$jump_power, 1e10) }
lyap <- function(A, W) { n <- nrow(A); I <- diag(n); matrix(-solve(kronecker(I, A) + kronecker(A, I), as.vector(W)), n, n) }

#' Linear system of a variant. p: list(kp, ks, kv, rho, q); lam: anchor. Returns A, W, c, P0 and the indices of the readouts.
build <- function(v, p, lam) {
  blocks <- list()
  if (has(v, "VSP")) blocks$vp <- list(A = matrix(c(-p$kp, 0, p$kp, 0), 2), W = diag(c(2 * p$kp * lam, p$q)), c = c(-1, 0), rw = TRUE, role = c("vagal", "setpoint"))
  else if (has_osc(v)) { al <- p$al; om <- .OM$w; Tl <- 1 / T_LOW
    blocks$vp <- list(A = matrix(c(-p$kp, 0, 0, Tl, 0, -al, om, 0, 0, -om, -al, 0, 0, 0, 0, -Tl), 4), W = diag(c(2 * p$kp * lam * (1 - p$lo), 2 * al * p$lo * lam, 2 * al * p$lo * lam, 0)),
                      c = c(-1, -1, 0, 0), role = c("vagal", "osc1", "osc2", "vlow")) }
  else if (v == "V2AT") blocks$vp <- list(A = matrix(c(-p$kp, 1 / T_LOW, 0, -1 / T_LOW), 2), W = diag(c(2 * p$kp * lam, 0)), c = c(-1, 0), role = c("vagal", "vlow"))
  else blocks$vp <- list(A = matrix(-p$kp), W = matrix(2 * p$kp * lam), c = -1, role = "vagal")
  vs <- 1
  if (has(v, "V2")) { blocks$vs <- list(A = matrix(-p$kv), W = matrix(2 * p$kv * p$rho), c = -1, role = "vagal"); vs <- 1 - p$rho }
  if (has(v, "E2")) { a <- 2 * p$ks; blocks$s <- list(A = matrix(c(-a, a, 0, -a), 2), W = diag(c(4 * a * vs, 0)), c = c(0, 1), role = c("stage", "symp")) }
  else blocks$s <- list(A = matrix(-p$ks), W = matrix(2 * p$ks * vs), c = 1, role = "symp")
  dims <- vapply(blocks, function(b) nrow(b$A), 0); n <- sum(dims); A <- W <- P0 <- matrix(0, n, n); cc <- numeric(0); role <- character(0); off <- 0
  for (b in blocks) { k <- off + seq_len(nrow(b$A)); A[k, k] <- b$A; W[k, k] <- b$W; cc <- c(cc, b$c); role <- c(role, b$role)
    P0[k, k] <- if (isTRUE(b$rw)) matrix(c(lam + 1, 1, 1, 1), 2) else lyap(b$A, b$W); off <- off + length(k) }
  h2 <- numeric(0); if (has(v, "A")) { h2 <- numeric(n); h2[off - sum(dims) + sum(dims[seq_len(match("vs", names(blocks)))])] <- p$b; if (v %in% c("V2AT", "V2ATO")) h2[which(role == "vlow")] <- p$b }
  list(A = A, W = W, c = cc, P0 = P0, vag = which(role == "vagal"), sym = which(role == "symp"), h2 = h2)
}

#' Unconstrained parameters <-> list.
par_names <- function(v) c("lkp", "lks", "llR", if (has(v, "V2")) c("lkv", if (!v %in% names(RHO_FIXED)) "lgr"), if (has(v, "VSP")) "lq", if (has(v, "A")) c("lb", "lRa"), if (has_osc(v)) c("lal", "lph"))
unpack <- function(th, v = "") { e <- as.list(th); list(kp = exp(e$lkp), ks = exp(e$lks), lR = exp(e$llR), kv = if (!is.null(e$lkv)) exp(e$lkv) else NA,
  rho = if (!is.null(e$lgr)) plogis(e$lgr) else if (v %in% names(RHO_FIXED)) RHO_FIXED[[v]] else NA, q = if (!is.null(e$lq)) exp(e$lq) else NA,
  b = if (!is.null(e$lb)) exp(e$lb) else NA, Ra = if (!is.null(e$lRa)) exp(e$lRa) else NA,
  al = if (!is.null(e$lal)) exp(e$lal) else NA, lo = if (!is.null(e$lph)) plogis(e$lph) else NA) }
log_prior <- function(v, p, fl, dy) {
  if (!(p$kp > p$ks) || (has(v, "V2") && !(p$kp > p$kv))) return(-Inf)
  U <- (p$kp - p$ks) / (p$kp + p$ks); s_rr <- sqrt(fl$sig2 * p$lR * median(dy)) / fl$nu0
  lp <- -0.5 * ((-log(p$ks) - PR$log_tau_s_mu) / PR$sigma_log_tau_s)^2 - 0.5 * ((-log(p$kp) - PR$log_tau_p_mu) / PR$sigma_log_tau_p)^2 +
    PR$alpha_minus_1 * log(U) + PR$beta_minus_1 * log(1 - U) - 0.5 * ((log(s_rr) - PR$log_jit_mu) / PR$sigma_log_jit)^2
  if (has(v, "V2")) lp <- lp - 0.5 * ((-log(p$kv) - XP$tau_v[1]) / XP$tau_v[2])^2 + if (v %in% names(RHO_FIXED)) 0 else { rp <- if (v %in% AF) XP_AF$rho else XP$rho; rp[1] * log(p$rho) + rp[2] * log(1 - p$rho) }
  if (has(v, "A")) { lb <- if (v %in% AF) XP_AF$lb else XP$lb; lp <- lp - 0.5 * ((log(p$b) - lb[1]) / lb[2])^2 - 0.5 * ((log(p$Ra) - XP$lRa[1]) / XP$lRa[2])^2 }
  if (has(v, "VSP")) lp <- lp - 0.5 * ((log(p$q) - XP$lq[1]) / XP$lq[2])^2
  if (has_osc(v)) lp <- lp - 0.5 * ((log(p$al) - log(0.2)) / 0.6)^2 + 0.5 * log(p$lo) + 0.5 * log(1 - p$lo)
  lp }
run <- function(v, th, dy, lam, gm = gate_mult(dy), full = FALSE, beta_fixed = -1, sig2_fixed = -1, a2 = NULL) { p <- unpack(th, v); s <- build(v, p, lam)
  if (has(v, "A")) gen_filter(dy, gm, s$A, s$W, s$c, s$P0, p$lR, CTL$lik_gate_max, full, beta_fixed, sig2_fixed, a2, s$h2, p$Ra)
  else gen_filter(dy, gm, s$A, s$W, s$c, s$P0, p$lR, CTL$lik_gate_max, full, beta_fixed, sig2_fixed, numeric(0), numeric(0), 1) }
#' Respiratory-band log amplitude of RR (Hilbert envelope of the 0.15-0.40 Hz band, 10-s means), demeaned, given at one beat every 10 s (NA elsewhere): the V2A channel.
rsa_logamp <- function(rr, fs = 4, band = c(0.15, 0.40), every = 10, rate = FALSE) {
  tt <- cumsum(rr); g <- seq(tt[1], tt[length(tt)], by = 1 / fs); x <- approx(tt, if (rate) 1 / rr else rr, xout = g)$y; x <- x - mean(x); n <- length(x)
  X <- stats::fft(x); i <- 0:(n - 1); f <- i * fs / n; pos <- i > 0 & i < n / 2; X[!(pos & f >= band[1] & f <= band[2])] <- 0; X[pos] <- 2 * X[pos]
  env <- Mod(stats::fft(X, inverse = TRUE) / n); le <- log(pmax(env, 1e-6)); w <- every * fs; le <- as.numeric(stats::filter(le, rep(1 / w, w), sides = 2))
  a <- approx(g, le, xout = tt)$y; a <- a - mean(a, na.rm = TRUE); keep <- !duplicated(floor(tt / every)); out <- rep(NA_real_, length(rr)); out[keep] <- a[keep]; out }
objective <- function(th, v, dy, lam, gm, a2 = NULL) { p <- unpack(th, v); if (any(!is.finite(unlist(p[c("kp", "ks", "lR")])))) return(1e12)
  if (!(p$kp > p$ks) || (has(v, "V2") && !(p$kp > p$kv)) || p$lR > 50 || p$lR < 1e-6) return(1e12)
  if (has_osc(v) && (p$al > 5 || p$al < 1e-3 || p$lo > 0.98)) return(1e12)
  fl <- tryCatch(run(v, th, dy, lam, gm, a2 = a2), error = function(e) NULL); if (is.null(fl) || !is.finite(fl$LL_star)) return(1e12)
  val <- -(fl$LL_star + log_prior(v, p, fl, dy)); if (is.finite(val)) val else 1e12 }

#' MAP fit of a variant to an RR series (seconds). Three starts (production centre, fast/short, slow/long); Nelder-Mead then BFGS.
fit_var <- function(v, rr, lam = NULL) {
  dy <- rr; ser <- prepare_series(rr); if (is.null(lam)) lam <- ser$priors$energy_ratio; gm <- gate_mult(dy); a2 <- if (has(v, "A")) rsa_logamp(rr, rate = v %in% A_RATE) else NULL
  ex <- c(if (has(v, "V2")) c(lkv = -log(30), lgr = qlogis(0.85)), if (has(v, "VSP")) c(lq = log(1 / 300)), if (has(v, "A")) c(lb = log(3), lRa = log(50)))
  if (v %in% AF) ex[["lgr"]] <- 0
  if (has_osc(v)) { ex <- c(ex, lal = log(0.2), lph = qlogis(0.3)); .OM$w <- peak_omega(rr, ser$priors) }
  starts <- list(c(lkp = -PR$log_tau_p_mu, lks = -PR$log_tau_s_mu, llR = log(0.02), ex), c(lkp = -log(2.5), lks = -log(80), llR = log(0.05), ex), c(lkp = -log(8), lks = -log(300), llR = log(0.005), ex))
  best <- NULL
  for (s0 in starts) { s0 <- s0[par_names(v)]; if (has(v, "V2") && s0[["lkv"]] >= s0[["lkp"]]) s0[["lkv"]] <- s0[["lkp"]] - 1
    o <- tryCatch(optim(s0, objective, v = v, dy = dy, lam = lam, gm = gm, a2 = a2, method = "Nelder-Mead", control = list(maxit = 1500, reltol = 1e-9)), error = function(e) NULL); if (is.null(o)) next
    o2 <- tryCatch(optim(o$par, objective, v = v, dy = dy, lam = lam, gm = gm, a2 = a2, method = "BFGS", control = list(maxit = 100)), error = function(e) NULL); if (!is.null(o2) && o2$value < o$value) o <- o2
    if (is.null(best) || o$value < best$value) best <- o }
  if (is.null(best) || best$value >= 1e11) return(NULL)
  fl <- run(v, best$par, dy, lam, gm, full = TRUE, a2 = a2); s <- build(v, unpack(best$par, v), lam)
  list(variant = v, th = best$par, p = unpack(best$par, v), lam = lam, obj = best$value, LL = fl$LL_star, nu0 = fl$nu0, sig2 = fl$sig2,
       vagal = rowSums(fl$X[, s$vag, drop = FALSE]), symp = fl$X[, s$sym], std_innov = fl$std_innov, gm = gm)
}
#' Held-out forward score: parameters, nu0 and sig2 from the first `frac` of beats; mean log predictive density of the remaining beats (gated beats excluded).
heldout <- function(v, rr, frac = 0.7) { n <- length(rr); nh <- floor(frac * n); f <- fit_var(v, rr[seq_len(nh)]); if (is.null(f)) return(NA_real_)
  fl <- run(v, f$th, rr, f$lam, gate_mult(rr), beta_fixed = f$nu0, sig2_fixed = f$sig2, a2 = if (has(v, "A")) rsa_logamp(rr, rate = v %in% A_RATE) else NULL); idx <- (nh + 1):n; idx <- idx[gate_mult(rr)[idx] < CTL$lik_gate_max]; mean(fl$logdens[idx]) }

# ---- Neutral generator (identical to experiments/saipai/sim.R) and scoring ------------------------------------------------------------------------------------
lp1 <- function(u, fc, h) { a <- exp(-2 * pi * fc * h); as.numeric(stats::filter((1 - a) * u, a, method = "recursive", init = u[1])) }
delay <- function(x, s, h) { k <- round(s / h); c(rep(x[1], k), head(x, length(x) - k)) }
S1_SCEN <- list(rest = c(v = 0, s = 0), tilt = c(v = -0.4, s = 0.6), vagal_only = c(v = -0.4, s = 0), symp_only = c(v = 0, s = 0.6), exercise = c(v = -0.6, s = 1.0))
gen_neutral <- function(scen, seed, dur = 600, t_c = 300, h = 0.05) {
  set.seed(seed); burn <- 300; n <- round((dur + burn) / h); t <- (0:(n - 1)) * h - burn
  noise <- function(fc, cv) { w <- rnorm(n); z <- lp1(lp1(w, fc, h), fc, h); z <- z - mean(z); cv * z / sd(z) }
  st <- S1_SCEN[[scen]]
  ramp <- if (scen == "exercise") NULL else 1 / (1 + exp(-(t - t_c) / (20 / 4.4)))
  step_v <- if (scen == "exercise") st[["v"]] * pmax(0, 1 - exp(-(t - t_c) / 10)) else st[["v"]] * ramp
  step_s <- if (scen == "exercise") st[["s"]] * pmax(0, 1 - exp(-(t - t_c) / 60)) else st[["s"]] * ramp
  v <- 1 + step_v + noise(0.03, 0.10); s <- 1 + step_s + noise(0.01, 0.10) + 0.08 * sin(2 * pi * runif(1, 0.08, 0.12) * t + runif(1, 0, 2 * pi))
  f_r <- runif(1, 0.2, 0.33); a_r <- runif(1, 0.1, 0.3); f_v <- runif(1, 0.15, 0.40); f_s <- runif(1, 0.015, 0.03)
  Gv <- runif(1, 25, 40); Gs <- runif(1, 5, 15); HRi <- runif(1, 95, 110)
  Tv <- function(u) delay(lp1(u, f_v, h), 0.3, h); Ts <- function(u) delay(lp1(lp1(u, f_s, h), f_s, h), 2, h)
  hr <- HRi - Gv * Tv(v * (1 + a_r * sin(2 * pi * f_r * t + runif(1, 0, 2 * pi)))) + Gs * Ts(s)
  cv <- Gv * Tv(v); cs <- Gs * Ts(s)
  keep <- t >= 0; t <- t[keep]; hr <- hr[keep]; cv <- cv[keep]; cs <- cs[keep]
  phase <- cumsum(hr / 60 * h); thr <- cumsum(1 + rnorm(ceiling(max(phase)) + 5, 0, 0.01)); thr <- thr[thr < max(phase)]
  tb <- approx(phase, t, xout = thr)$y; tb <- tb[is.finite(tb)]
  list(rr = diff(tb), tb = tb[-1], vagal = approx(t, cv, xout = tb[-1])$y, symp = approx(t, cs, xout = tb[-1])$y)
}
bin_mean <- function(t, x, from, to, width = 10) { br <- seq(from, to, by = width); k <- findInterval(t, br, rightmost.closed = TRUE); ok <- k >= 1 & k < length(br) & is.finite(x)
  out <- rep(NA_real_, length(br) - 1); m <- tapply(x[ok], k[ok], mean); out[as.integer(names(m))] <- m; out }
score_s <- function(f, tb, tru_v, tru_s, from, to, t_c = NULL) {
  vb <- bin_mean(tb, f$vagal, from, to); sb <- bin_mean(tb, f$symp, from, to); tv <- bin_mean(tb, tru_v, from, to); ts <- bin_mean(tb, tru_s, from, to)
  cc <- function(a, b) suppressWarnings(cor(a, b, use = "complete.obs"))
  row <- data.table(r_vag = cc(vb, tv), r_sym = cc(sb, ts), leak_sym_on_vag = cc(sb, tv), leak_vag_on_sym = cc(vb, ts))
  if (!is.null(t_c)) { mid <- head(seq(from, to, by = 10), -1) + 5; pre <- mid < t_c; post <- mid >= t_c + 60
    z <- function(x) (mean(x[post], na.rm = TRUE) - mean(x[pre], na.rm = TRUE)) / sd(x[pre], na.rm = TRUE); dd <- function(x) mean(x[post], na.rm = TRUE) - mean(x[pre], na.rm = TRUE)
    row[, `:=`(z_vag = z(vb), z_sym = z(sb), d_vag = dd(vb), d_sym = dd(sb), d_tv = dd(tv), d_ts = dd(ts))] }
  row }
boot_ci <- function(x, B = 2000, seed = 11L, f = mean) { x <- x[is.finite(x)]; if (length(x) < 3) return(c(NA, NA, NA)); b <- with_seed(seed, replicate(B, f(sample(x, replace = TRUE)))); c(f(x), quantile(b, c(.025, .975))) }
