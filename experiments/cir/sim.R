# ==============================================================================
# experiments/cir/sim.R -- EXPERIMENTAL. M3 vs model C on simulations with an OU truth (sim_regime) and a CIR truth (sim_cir) (README.md).
#   Rscript experiments/cir/sim.R dev|conf
# ==============================================================================
phase <- commandArgs(TRUE)[1]; stopifnot(phase %in% c("dev", "conf"))
source("analysis/00_setup.R"); source("experiments/regimes/lib.R"); source("experiments/cir/lib.R"); n_cores <- max(1L, min(7L, cfg$cores))
N <- if (phase == "dev") 30L else 60L
jobs <- rbind(CJ(truth = "OU", scenario = c("rest", "regime", "exercise"), i = seq_len(N)), CJ(truth = "CIR", scenario = c("rest", "rest_strong", "regime", "exercise"), i = seq_len(N)))
run <- function(j) { jb <- jobs[j]; seed <- id_seed(sprintf("cir-%s %s %s %d", phase, jb$truth, jb$scenario, jb$i), cfg$seed)
  z <- if (jb$truth == "OU") sim_regime(jb$scenario, seed) else sim_cir(jb$scenario, seed)
  s <- z$s; series <- prepare_series(s$rr); fb <- fit_both(series); if (is.null(fb)) return(NULL)
  rbindlist(lapply(Filter(Negate(is.null), fb), function(m) { r <- m$run; tp <- s$x_p; ts <- s$x_s
    cbind(jb, m$row, data.table(rmse_p = sqrt(mean((r$X_p - tp)^2)) / sd(tp), rmse_s = sqrt(mean((r$X_s - ts)^2)) / sd(ts),
          cov_p = mean(abs(r$X_p - tp) <= 1.96 * sqrt(r$X_p_var)), err_tau_p = abs(log(m$row$tau_p / z$tau_p)), err_tau_s = abs(log(m$row$tau_s / z$tau_s)),
          theta0 = if (is.null(z$theta0)) NA_real_ else z$theta0, nu_int0 = if (is.null(z$nu_int)) NA_real_ else z$nu_int)) }), fill = TRUE) }
log_msg("CIR sim (%s): %d simulations", phase, nrow(jobs)); R <- rbindlist(drop_failed(map_recordings(seq_len(nrow(jobs)), run, n_cores), "simulation"), fill = TRUE)
saveRDS(R, sprintf("experiments/cir/_out/sim_%s.rds", phase)); log_msg("saved sim_%s.rds (%d rows)", phase, nrow(R))
