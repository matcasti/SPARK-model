# ==============================================================================
# experiments/cir/analyze.R -- EXPERIMENTAL. Summaries of sim_<phase>.rds and real_<phase>.rds (README.md).   Rscript experiments/cir/analyze.R dev|conf
# ==============================================================================
phase <- commandArgs(TRUE)[1]; suppressMessages(library(data.table)); o <- "experiments/cir/_out"
S <- readRDS(file.path(o, sprintf("sim_%s.rds", phase)))
W <- dcast(S, truth + scenario + i ~ model, value.var = c("rmse_p", "rmse_s", "err_tau_p", "err_tau_s", "cov_p", "LL"))
cat("\n== Simulation: medians; ratio = median of per-simulation C/M3 ==\n")
print(W[, .(n = .N, rmse_p_M3 = round(median(rmse_p_M3), 3), ratio_p = round(median(rmse_p_C / rmse_p_M3), 3), C_better_p = round(mean(rmse_p_C < rmse_p_M3), 2),
            rmse_s_M3 = round(median(rmse_s_M3), 3), ratio_s = round(median(rmse_s_C / rmse_s_M3), 3), C_better_s = round(mean(rmse_s_C < rmse_s_M3), 2),
            tau_p_M3 = round(median(err_tau_p_M3), 2), tau_p_C = round(median(err_tau_p_C), 2), tau_s_M3 = round(median(err_tau_s_M3), 2), tau_s_C = round(median(err_tau_s_C), 2),
            cov_p_M3 = round(median(cov_p_M3), 2), cov_p_C = round(median(cov_p_C), 2), LR = round(median(2 * (LL_C - LL_M3)), 2)), by = .(truth, scenario)], row.names = FALSE)
cat("\n== theta and intrinsic rate (model C) ==\n")
print(S[model == "C", .(theta_hat = round(median(theta), 2), theta0 = round(median(theta0), 2), err_ln_theta = round(median(abs(log(theta / theta0))), 2),
                         nu_int_err_bpm = round(median(abs(60 * (nu_int - nu_int0))), 1), feller = round(mean(feller), 2)), by = .(truth, scenario)], row.names = FALSE)
f <- file.path(o, sprintf("real_%s.rds", phase)); if (file.exists(f)) { R <- readRDS(f)
  H <- R$held; H[, d := C - M3]
  bt <- function(x, B = 2000) { x <- x[is.finite(x)]; set.seed(1); b <- replicate(B, mean(sample(x, replace = TRUE))); c(mean = mean(x), lo = quantile(b, .025), hi = quantile(b, .975)) }
  cat("\n== Real data: held-out score of the tail (nats/beat), C - M3 ==\n")
  print(H[, { b <- bt(d); .(n = sum(is.finite(d)), M3 = round(mean(M3, na.rm = TRUE), 4), C_minus_M3 = round(b[1], 4), lo = round(b[2], 4), hi = round(b[3], 4), C_better = round(mean(d > 0, na.rm = TRUE), 2)) }, by = ds], row.names = FALSE)
  b <- bt(H$d); cat(sprintf("pooled: %.4f [%.4f, %.4f]\n", b[1], b[2], b[3]))
  F <- R$fits; Wf <- dcast(F, ds + id + part ~ model, value.var = c("LL", "ks_ok", "pacf", "tau_p", "tau_s", "theta", "nu_int", "feller"))
  cat("\n== Real data: full fits ==\n")
  print(Wf[, .(n = .N, KS_M3 = round(mean(ks_ok_M3), 2), KS_C = round(mean(ks_ok_C, na.rm = TRUE), 2), PACF_M3 = round(mean(pacf_M3), 1), PACF_C = round(mean(pacf_C, na.rm = TRUE), 1),
               LR_median = round(median(2 * (LL_C - LL_M3), na.rm = TRUE), 2), LR_gt_3.84 = round(mean(2 * (LL_C - LL_M3) > 3.84, na.rm = TRUE), 2),
               theta_median = round(median(theta_C, na.rm = TRUE), 2), theta_IQR = paste(round(quantile(theta_C, c(.25, .75), na.rm = TRUE), 2), collapse = "-"),
               nu_int_bpm = round(60 * median(nu_int_C, na.rm = TRUE)), feller = round(mean(feller_C, na.rm = TRUE), 2),
               tau_p_M3 = round(median(tau_p_M3), 1), tau_p_C = round(median(tau_p_C, na.rm = TRUE), 1)), by = ds], row.names = FALSE)
  fw <- Wf[grepl("^Fantasia", ds)]; if (nrow(fw)) { wsd <- function(v, id) { x <- data.table(v = log(v), id = id)[is.finite(v), .(s = sd(v), n = .N), by = id][n == 2]; sqrt(mean(x$s^2)) }
    cat(sprintf("\nFantasia within-subject SD of ln tau_p (two windows): M3 %.3f, C %.3f\n", wsd(fw$tau_p_M3, fw$id), wsd(fw$tau_p_C, fw$id))) } }
