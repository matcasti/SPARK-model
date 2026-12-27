# ==============================================================================
# experiments/xs_level/check.R -- EXPERIMENTAL. Checks of the generic filter (README.md, "Files").
#   PATH=/usr/bin:$PATH Rscript experiments/xs_level/check.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/xs_level/lib.R"); options(width = 200)
# 1. Van Loan against closed forms for one OU drive (x, integral): e^{-k h}, (1 - e^{-k h}) / k, Var x
k <- 0.2; V <- 1.7; h <- 0.9; m <- gen_moments(matrix(-k), matrix(2 * k * V), 1, h)
cat(sprintf("1. OU: F_xx %.10f vs %.10f; F_Ix %.10f vs %.10f; Q_xx %.10f vs %.10f\n", m$F[1, 1], exp(-k * h), m$F[2, 1], (1 - exp(-k * h)) / k, m$Q[1, 1], V * (1 - exp(-2 * k * h))))
# 2. Erlang block: stationary variance of the output = vs
b <- build("E2", list(kp = 0.25, ks = 1 / 150, lR = 0.02), 2); cat("2. E2 stationary variance of x_s:", round(b$P0[b$sym, b$sym], 6), "(target 1)\n")
# 3. M3 in the generic filter vs the production filter, on real recordings and random parameters
f <- readRDS("results/fit_fantasia.rds"); ids <- head(unique(f$states$SubjectID), 4)
for (id in ids) { rr <- f$states[SubjectID == id, RR_Interval]; ser <- prepare_series(rr); lam <- ser$priors$energy_ratio
  for (j in 1:2) { kp <- runif(1, 0.1, 0.5); ks <- runif(1, 1 / 300, 1 / 60); lR <- exp(runif(1, log(0.005), log(0.1)))
    a <- filter_eval(ser$dy, kp, ks, lam, lR, ser$control)$LL_star; g <- run("M3", c(lkp = log(kp), lks = log(ks), llR = log(lR)), ser$dy, lam)$LL_star
    cat(sprintf("3. %s: production LL %.6f, generic %.6f, diff %.2e\n", id, a, g, a - g)) } }
# 4. Fits of every variant on one recording: time, parameters, readout SDs
rr <- f$states[SubjectID == ids[1], RR_Interval]
for (v in VARIANTS) { t0 <- system.time(fv <- fit_var(v, rr))[["elapsed"]]
  cat(sprintf("4. %-6s %.1f s  obj %.2f  tau_p %.1f tau_s %.0f %s  sd vagal %.4f sd symp %.4f\n", v, t0, fv$obj, 1 / fv$p$kp, 1 / fv$p$ks,
              paste(c(if (is.finite(fv$p$kv)) sprintf("tau_v %.0f rho %.2f", 1 / fv$p$kv, fv$p$rho), if (is.finite(fv$p$q)) sprintf("q %.2e", fv$p$q)), collapse = " "), sd(fv$vagal), sd(fv$symp))) }
# 5. M3 refit vs the stored production fit
pp <- f$params[[ids[1]]]; fm <- fit_var("M3", rr); cat(sprintf("5. stored production tau_p %.2f tau_s %.1f; refit %.2f %.1f\n", 1 / pp$kp, 1 / pp$ks, 1 / fm$p$kp, 1 / fm$p$ks))
# 6. Second channel: absent channel = M3 likelihood unchanged; V2A fit runs
rr <- f$states[SubjectID == ids[2], RR_Interval]; ser <- prepare_series(rr); lam <- ser$priors$energy_ratio
a0 <- run("M3", c(lkp = log(0.25), lks = log(1 / 150), llR = log(0.02)), ser$dy, lam)$LL_star; cat(sprintf("6. M3 LL after the channel change: %.6f (production %.6f)\n", a0, filter_eval(ser$dy, 0.25, 1 / 150, lam, 0.02, ser$control)$LL_star))
a2 <- rsa_logamp(rr); cat(sprintf("   RSA channel: %d values, SD %.2f\n", sum(is.finite(a2)), sd(a2, na.rm = TRUE)))
for (v in c("V2A", "V2r50", "V2r95")) { t0 <- system.time(fv <- fit_var(v, rr))[["elapsed"]]
  cat(sprintf("   %-6s %.1f s tau_v %.0f rho %.2f beta %s Ra %s sd vagal %.4f sd symp %.4f\n", v, t0, 1 / fv$p$kv, fv$p$rho, signif(fv$p$b, 3), signif(fv$p$Ra, 3), sd(fv$vagal), sd(fv$symp))) }
