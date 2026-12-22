# ==============================================================================
# experiments/asym/check.R -- EXPERIMENTAL. Implementation checks (README.md, "Files").
#   PATH=/usr/bin:$PATH Rscript experiments/asym/check.R [fit]
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/asym/lib.R"); options(width = 200)
args <- commandArgs(TRUE)
f <- readRDS("results/fit_fantasia.rds"); ids <- head(unique(f$states$SubjectID), 3)

# 1. With s_P = 0 the IMM filter is M3's Kalman filter: full log likelihood = profiled LL* - n_eff / 2 (log 2 pi + 1) at the profiled nu0, sig2
for (id in ids) { rr <- f$states[SubjectID == id, RR_Interval]; f3 <- fit_var("M3", rr)
  g <- run("M3", f3$th, rr, f3$lam); pr <- prep(rr, "M3", lam = f3$lam); n_eff <- sum(pr$gm < CTL$lik_gate_max)
  a <- run_model("M3", m3_theta(f3), pr)$LL; cat(sprintf("1. %s: IMM %.6f, production-equivalent %.6f, diff %.2e\n", id, a, g$LL_star - n_eff / 2 * (log(2 * pi) + 1), a - (g$LL_star - n_eff / 2 * (log(2 * pi) + 1)))) }

# 1b. Moments used by the filter against exact Van Loan: closed form (diagonal drives) and 2-ms interpolation (oscillator)
Ad <- diag(c(-1 / 60, -1 / 3)); Wd <- diag(c(2 * 0.002 / 60, 0)); Wz <- diag(c(0, 2 * 0.001 / 3)); Ao <- matrix(0, 3, 3); Ao[1, 1] <- -1 / 60; Ao[2:3, 2:3] <- matrix(c(-0.2, 1.5, -1.5, -0.2), 2)
for (hh in c(0.4123, 0.8317, 1.3051)) { a <- asym_moments(Ad, Wd, Wz, c(1, -1), hh); b <- asym_moments(Ad, Wd, Wz, c(1, -1), hh, vanloan = TRUE)
  ao <- asym_moments(Ao, diag(c(2 * 0.002 / 60, 0, 0)), diag(c(0, 0.4 * 0.001, 0.4 * 0.001)), c(1, -1, 0), hh); bo <- asym_moments(Ao, diag(c(2 * 0.002 / 60, 0, 0)), diag(c(0, 0.4 * 0.001, 0.4 * 0.001)), c(1, -1, 0), hh, vanloan = TRUE)
  rel <- function(x, y) max(abs(x - y)) / max(abs(y))
  cat(sprintf("1b. h = %.4f: closed vs Van Loan rel. error F %.1e Qa %.1e Qb %.1e | oscillator interpolated F %.1e Qa %.1e Qb %.1e\n", hh, rel(a$F, b$F), rel(a$Qa, b$Qa), rel(a$Qb, b$Qb), rel(ao$F, bo$F), rel(ao$Qa, bo$Qa), rel(ao$Qb, bo$Qb))) }

# 2. Grid chain: stationary distribution against N(0,1) and one-step regression slope against exp(-h / tauP)
for (h in c(0.8, 10, 60)) { ch <- asym_chain(G_GRID, 60, h); pn <- dnorm(ch$u); pn <- pn / sum(pn); Eu <- as.numeric(ch$T %*% ch$u)
  sl <- sum(ch$pi * ch$u * Eu) / sum(ch$pi * ch$u^2); vn <- sum(ch$pi * as.numeric(ch$T %*% ch$u^2)) - sum(ch$pi * Eu^2)
  cat(sprintf("2. h = %4.1f s: max |pi - N(0,1)| %.4f; var(pi) %.3f; slope %.4f vs exp(-h/60) %.4f; mean conditional var %.4f vs %.4f\n",
              h, max(abs(ch$pi - pn)), sum(ch$pi * ch$u^2), sl, exp(-h / 60), vn, 1 - exp(-2 * h / 60))) }

# 3. The IPFM predictive density of RR (phase density x predicted rate) integrates to ~1 over RR, at a few states
rr <- f$states[SubjectID == ids[1], RR_Interval]; f3 <- fit_var("M3", rr); pr <- prep(rr, "M3", lam = f3$lam); s <- spec("M3", m3_theta(f3), pr); nu0 <- f3$nu0
for (x0 in list(c(0, 0), c(0.05, 0.03), c(-0.05, -0.05))) { m <- c(x0, 0); P <- matrix(0, 3, 3); P[1:2, 1:2] <- s$P0a + s$P0b
  Tg <- seq(0.2, 2.5, by = 1e-4)
  dens <- vapply(Tg, function(T) { mo <- asym_moments(s$A, s$Wa, s$Wb, s$c, T); mp <- mo$F %*% m; Pp <- mo$F %*% (P * 0.05) %*% t(mo$F) + mo$Qa + mo$Qb
    dnorm(1 - nu0 * T - mp[3], 0, sqrt(Pp[3, 3] + s$R0 * T)) * (nu0 + sum(s$c * mp[1:2])) }, 0)
  cat(sprintf("3. state (%.2f, %.2f): integral of the RR density %.4f\n", x0[1], x0[2], sum(dens) * 1e-4)) }

# 4. Fits of every model on one record: time, objective, key parameters
if (length(args) && args[1] == "fit") for (id in ids[1:2]) { rr <- f$states[SubjectID == id, RR_Interval]; f3 <- fit_var("M3", rr)
  for (m in AS_MODELS) { t0 <- system.time(fm <- fit_as(m, rr, f3))[["elapsed"]]; if (is.null(fm)) { cat(sprintf("4. %s %-8s failed\n", id, m)); next }
    s <- spec(m, fm$th, fm$pr); ro <- readouts(fm); dg <- diag_pit(ro$pit, ro$gm)
    cat(sprintf("4. %s %-8s %5.1f s obj %9.2f | fast %.2f s, tauP %.0f s, sP %.2f | sd(A) %.3f | mean RR logdens %.3f | KS %s PACF %d\n", id, m, t0, fm$obj, s$fast, s$tauP, s$sP,
                sd(ro$A), mean(ro$ld[ro$gm < CTL$lik_gate_max]), as.logical(dg[["ks_ok"]]), as.integer(dg[["pacf_viol"]]))) }
  fm <- fit_as("M3", rr, f3); ro <- readouts(fm); cat(sprintf("4. %s M3       mean RR logdens %.3f\n", id, mean(ro$ld[ro$gm < CTL$lik_gate_max]))) }
