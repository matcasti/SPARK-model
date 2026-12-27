# ==============================================================================
# experiments/conditioning/q2.R -- EXPERIMENTAL. Q2: analytic information vs the observed information of the production filter (README.md).
#   Rscript experiments/conditioning/q2.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/conditioning/lib.R")
out <- "experiments/conditioning/_out"; dir.create(out, showWarnings = FALSE); options(width = 200)
n_cores <- max(1L, min(7L, cfg$cores)); ctrl <- spark_control()
cells <- data.table(cell = c("P", "P300", "P1800", "R4", "L20"), tau_s = c(150, 150, 150, 16, 150), lambda = c(2.5, 2.5, 2.5, 2.5, 20), T = c(600, 300, 1800, 600, 600))
base <- list(tau_p = 4, lR = 0.02, sig2 = 9e-4, nu0 = 1.2)
jobs <- unlist(lapply(seq_len(nrow(cells)), function(i) lapply(1:100, function(j) c(as.list(cells[i]), list(i = j)))), recursive = FALSE)
nll <- function(t, dy) { kp <- exp(t[1]); ks <- exp(t[2]); if (!(kp > ks)) return(1e12); v <- -filter_eval(dy, kp, ks, exp(t[3]), exp(t[4]), ctrl)$LL_star; if (is.finite(v)) v else 1e12 }
one <- function(j) {
  z <- simulate_rr(j$T, base$nu0, 1 / base$tau_p, 1 / j$tau_s, base$sig2, j$lambda, base$lR, h = cfg$simulation$h, seed = id_seed(paste("conditioning q2", j$cell, j$i), cfg$seed))
  t0 <- log(c(1 / base$tau_p, 1 / j$tau_s, j$lambda, base$lR)); H <- numDeriv::hessian(nll, t0, dy = z$rr)
  o <- optim(t0, nll, dy = z$rr, method = "BFGS", control = list(maxit = 500))
  data.table(cell = j$cell, i = j$i, N = length(z$rr), H = list(H), est_lkp = o$par[1], est_lks = o$par[2], est_llp = o$par[3], conv = o$convergence)
}
log_msg("Q2: %d simulations", length(jobs)); R <- rbindlist(drop_failed(map_recordings(jobs, one, n_cores), "simulation")); saveRDS(R, file.path(out, "q2.rds"))

res <- rbindlist(lapply(cells$cell, function(cl) { d <- R[cell == cl]; c0 <- cells[cell == cl]
  Hm <- Reduce(`+`, d$H) / nrow(d); obs <- sqrt(pmax(diag(solve(Hm)), 0))[1:3]
  per <- t(sapply(d$H, function(h) { v <- tryCatch(diag(solve(h)), error = function(e) rep(NA, 4)); sqrt(ifelse(v > 0, v, NA))[1:3] }))
  an <- crb(fisher_exact(th_make(1 / base$tau_p, 1 / c0$tau_s, c0$lambda, base$lR, base$sig2), base$nu0, round(median(d$N))))[c("sd_lkp", "sd_lks", "sd_llp")]
  truth <- log(c(1 / base$tau_p, 1 / c0$tau_s, c0$lambda)); e <- as.matrix(d[, .(est_lkp, est_lks, est_llp)]) - matrix(truth, nrow(d), 3, byrow = TRUE)
  data.table(cell = cl, par = c("ln tau_p", "ln tau_s", "ln lambda"), analytic = an, observed = obs, observed_median = apply(per, 2, median, na.rm = TRUE),
             ml_sd = apply(e, 2, sd), ml_mad = apply(e, 2, mad), ml_bias = apply(e, 2, median) * c(-1, -1, 1), n_neg_def = sum(sapply(d$H, function(h) any(eigen(h, only.values = TRUE)$values <= 0)))) }))
res[, `:=`(ratio_obs = observed / analytic, ratio_ml = ml_mad / analytic)]
saveRDS(res, file.path(out, "q2_summary.rds"))
cat("\n== Q2: SDs from the analytic information vs the observed information of the filter (mean over 100) and the spread of local ML estimates ==\n")
print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], row.names = FALSE)
pass <- res[, .(ok = all(ratio_obs >= 0.8 & ratio_obs <= 1.25)), by = cell]
cat(sprintf("\nCells with all three ratios (observed / analytic) in [0.8, 1.25]: %d of 5 (%s). Criterion: >= 4.\n", sum(pass$ok), paste(pass[ok == TRUE, cell], collapse = ", ")))
