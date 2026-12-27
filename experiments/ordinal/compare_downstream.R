# ==============================================================================
# experiments/ordinal/compare_downstream.R -- EXPERIMENTAL. Production results (wavelet anchor) vs experiments/ordinal/_out/alt_results (ordinal anchor).
#   Rscript experiments/ordinal/compare_downstream.R
# ==============================================================================
suppressMessages(library(data.table)); dirs <- c(wavelet = "results", ordinal = "experiments/ordinal/_out/alt_results")
rd <- function(d, n) readRDS(file.path(d, paste0(n, ".rds"))); r2 <- function(x) round(x, 2)
cat("\n== Fits ==\n")
print(rbindlist(lapply(names(dirs), function(a) rbindlist(lapply(c("prcp", "fantasia", "exercise"), function(ds) { f <- rd(dirs[[a]], paste0("fit_", ds)); s <- f$summary
  data.table(anchor = a, dataset = ds, n = nrow(s), converged = sum(s$Converged), lambda_median = r2(median(f$spectral$lambda_P)), lambda_IQR = paste(r2(quantile(f$spectral$lambda_P, c(.25, .75))), collapse = "-"),
             KS_pass = r2(mean(s$KS_Stat < 1.36 / sqrt(s$NumValidBeats))), PACF = r2(mean(s$PACF_Violations)), LL_median = round(median(s$LL_star)), tau_p = r2(median(s$Tau_P)), tau_s = round(median(s$Tau_S))) })))), row.names = FALSE)
cat("\n== PRCP (tilt) ==\n")
print(rbindlist(lapply(names(dirs), function(a) { s <- rd(dirs[[a]], "prcp")$summary
  data.table(anchor = a, both_expected = sprintf("%d/%d", round(s$frac_both_expected * s$n_detected), s$n_detected), events_both = r2(s$frac_events_both_expected),
             vagal_down = r2(s$frac_expected_p), symp_up = r2(s$frac_expected_s), z_dxp = r2(s$z_d_x_p[["med"]]), z_dxs = r2(s$z_d_x_s[["med"]]), lag_s_minus_p = r2(s$lag_s_minus_p[["med"]])) })), row.names = FALSE)
cat("\n== Fantasia: older vs young (Cliff's delta) and test-retest (ICC of logs) ==\n")
v <- c("lambda_P", "sd_x_p", "sd_x_s", "share_p", "Tau_P", "Tau_S", "Sigma_sys2")
fa <- lapply(dirs, function(d) rd(d, "fantasia"))
print(rbindlist(lapply(names(fa), function(a) { ct <- as.data.table(fa[[a]]$contrasts)[variable %in% v, .(variable, cliff = r2(cliff_delta), p_BH = signif(p_BH, 2))]; ct[, anchor := a] }))[, dcast(.SD, variable ~ anchor, value.var = c("cliff", "p_BH"))], row.names = FALSE)
cat("median leave-one-out R2 of latent summaries from HRV:", paste(names(fa), vapply(fa, function(f) r2(median(f$incremental$r2_latent_from_hrv, na.rm = TRUE)), numeric(1)), collapse = " | "), "\n")
st <- rbindlist(lapply(names(fa), function(a) { s <- rbind(fa[[a]]$stability[, .(variable, icc_log)], attr(fa[[a]]$stability, "comparable")[, .(variable, icc_log)]); s[, anchor := a] }))
print(dcast(st[, .(variable, anchor, icc = r2(icc_log))], variable ~ anchor, value.var = "icc"), row.names = FALSE)
cat("\n== Exercise: recovery times (Kaplan-Meier median, s) ==\n")
print(rbindlist(lapply(names(dirs), function(a) { k <- rd(dirs[[a]], "exercise")$km; k[, .(anchor = a, state, n, censored = r2(frac_censored), median = round(median), lo = round(lo), hi = round(hi))] })), row.names = FALSE)
