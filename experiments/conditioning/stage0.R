# ==============================================================================
# experiments/conditioning/stage0.R -- EXPERIMENTAL. Feasibility check of the analytic covariance (README.md, Stage 0).
#   Rscript experiments/conditioning/stage0.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/conditioning/lib.R")
out <- "experiments/conditioning/_out"; dir.create(out, showWarnings = FALSE)

# (a) Autocovariance of 1/RR in long simulations vs the closed form, at three parameter sets
sets <- list(production = list(kp = 1 / 4, ks = 1 / 150, lp = 2.5, lR = 0.02, sig2 = 9e-4, nu0 = 1.2),
             fantasia   = list(kp = 1 / 4, ks = 1 / 166, lp = 0.9, lR = 0.022, sig2 = 9e-4, nu0 = 1.02),
             noisy      = list(kp = 1 / 4, ks = 1 / 150, lp = 2.5, lR = 0.5, sig2 = 9e-4, nu0 = 1.2))
lags <- c(0, 1, 2, 5, 10, 20, 50, 100)
A <- rbindlist(lapply(names(sets), function(nm) { s <- sets[[nm]]
  emp <- rowMeans(sapply(1:20, function(r) { z <- simulate_rr(6000, s$nu0, s$kp, s$ks, s$sig2, s$lp, s$lR, seed = id_seed(paste("cond0", nm, r), cfg$seed))
    y <- 1 / z$rr; acf(y, lag.max = max(lags), type = "covariance", plot = FALSE, demean = TRUE)$acf[lags + 1] }))
  th <- th_make(s$kp, s$ks, s$lp, s$lR, s$sig2)
  data.table(set = nm, lag = lags, empirical = emp, analytic = acov_rate(th, s$nu0, max(lags))[lags + 1]) }))
A[, ratio := round(empirical / analytic, 3)]
cat("\n== Autocovariance of 1/RR: 20 x 6000 s simulations vs closed form ==\n"); print(A[, .(set, lag, empirical = signif(empirical, 3), analytic = signif(analytic, 3), ratio)], row.names = FALSE)

# (b) Exact vs Whittle information and run time, production set, 600 s
s <- sets$production; th <- th_make(s$kp, s$ks, s$lp, s$lR, s$sig2); N <- round(600 * s$nu0)
t_exact <- system.time(Fe <- fisher_exact(th, s$nu0, N))[["elapsed"]]; Fw <- fisher_whittle(th, s$nu0, N)
cat(sprintf("\n== Information at the production set, 600 s (%d beats); exact took %.1f s ==\n", N, t_exact))
print(rbind(exact = crb(Fe), whittle = crb(Fw), exact_anchor = c(crb(Fe, fixed = "llp"), sd_llp = NA)[c("sd_lkp", "sd_lks", "sd_llp", "cond")]))
saveRDS(list(acov = A, Fe = Fe, Fw = Fw), file.path(out, "stage0.rds"))
