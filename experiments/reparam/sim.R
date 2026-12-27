# ==============================================================================
# experiments/reparam/sim.R -- EXPERIMENTAL. Simulation scores of README.md.   Rscript experiments/reparam/sim.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/features/lib.R"); source("experiments/regimes/lib.R"); source("experiments/cir/lib.R"); source("experiments/reparam/lib.R")
n_cores <- max(1L, min(7L, cfg$cores)); out <- "experiments/reparam/_out"; dir.create(out, showWarnings = FALSE)
jobs <- c(lapply(1:300, function(i) list(gen = if (i > 150) "features_osc" else "features_model", i = i)), lapply(1:150, function(i) list(gen = c("rest", "regime", "exercise")[(i - 1) %/% 50 + 1], i = 300 + i)))
one <- function(j) { seed <- id_seed(paste("reparam", j$i), cfg$seed)
  if (grepl("^features", j$gen)) { p <- draw_truth(seed, j$gen == "features_osc"); s <- simulate_one(p, seed); rr <- s$rr; tp <- s$x_p; ts <- s$x_s; tau <- c(p = p$tau_p, s = p$tau_s) }
  else { z <- sim_regime(j$gen, seed); rr <- z$s$rr; tp <- z$s$x_p; ts <- z$s$x_s; tau <- c(p = z$tau_p, s = z$tau_s) }
  series <- prepare_series(rr); A <- fit_all(series)
  rbindlist(lapply(names(A), function(nm) { p <- A[[nm]]; if (is.null(p)) return(data.table(gen = j$gen, i = j$i, method = nm, ok = FALSE))
    r <- run_params(series, p); row <- data.table(gen = j$gen, i = j$i, method = nm, ok = is.finite(r$LL_star), tau_p_true = tau[["p"]], tau_s_true = tau[["s"]],
      err_tau_p = log(1 / p$kp / tau[["p"]]), err_tau_s = log(1 / p$ks / tau[["s"]]),
      rmse_p = sqrt(mean((r$X_p - tp)^2)) / sd(tp), rmse_s = sqrt(mean((r$X_s - ts)^2)) / sd(ts),
      cov_p = mean(abs(r$X_p - tp) <= 1.96 * sqrt(r$X_p_var)), cov_s = mean(abs(r$X_s - ts) <= 1.96 * sqrt(r$X_s_var)))
    if (nm == "C4") row[, `:=`(ess = p$ess, in_ci_p = log(tau[["p"]]) >= p$ci_ln_tau_p[1] & log(tau[["p"]]) <= p$ci_ln_tau_p[2], in_ci_s = log(tau[["s"]]) >= p$ci_ln_tau_s[1] & log(tau[["s"]]) <= p$ci_ln_tau_s[2],
                               in_lap_p = log(tau[["p"]]) >= p$laplace_ln_tau_p[1] & log(tau[["p"]]) <= p$laplace_ln_tau_p[2], in_lap_s = log(tau[["s"]]) >= p$laplace_ln_tau_s[1] & log(tau[["s"]]) <= p$laplace_ln_tau_s[2])]
    row }), fill = TRUE) }
log_msg("Reparam sim: %d recordings", length(jobs)); R <- rbindlist(drop_failed(map_recordings(jobs, one, n_cores), "simulation"), fill = TRUE); saveRDS(R, file.path(out, "sim.rds"))
R[, group := ifelse(grepl("^features", gen), "stationary (features)", "regime simulator")]
summ <- function(d) d[ok == TRUE, .(n = .N, tau_p = median(abs(err_tau_p)), tau_s = median(abs(err_tau_s)), bias_tau_p = median(err_tau_p), bias_tau_s = median(err_tau_s),
                                    rmse_p = median(rmse_p), rmse_s = median(rmse_s), cov_p = mean(cov_p), cov_s = mean(cov_s)), by = method][order(method)]
rnd <- function(d) d[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]
cat("\n== All simulations ==\n"); print(rnd(summ(R)), row.names = FALSE)
for (g in unique(R$group)) { cat("\n--", g, "--\n"); print(rnd(summ(R[group == g])), row.names = FALSE) }
cat("\n-- features generator, true tau_p < 3 s / > 6 s (outside the prior) --\n"); print(rnd(R[grepl("^features", gen) & ok == TRUE, .(n = .N, tau_p_lo = median(abs(err_tau_p[tau_p_true < 3])), tau_p_hi = median(abs(err_tau_p[tau_p_true > 6])), tau_s_out = median(abs(err_tau_s[tau_s_true < 100 | tau_s_true > 300]))), by = method][order(method)]), row.names = FALSE)
cat("\nFailures:", paste(R[, .(f = sum(!ok)), by = method][, paste(method, f)], collapse = " | "), "\n")
cat("\n== 95% interval coverage of ln tau (C4 importance-sampled vs C0 Laplace) and ESS ==\n")
print(R[method == "C4" & ok == TRUE, .(n = .N, ci_p = round(mean(in_ci_p), 2), ci_s = round(mean(in_ci_s), 2), laplace_p = round(mean(in_lap_p), 2), laplace_s = round(mean(in_lap_s), 2), ess_median = round(median(ess))), by = group], row.names = FALSE)
