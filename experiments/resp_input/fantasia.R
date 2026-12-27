# ==============================================================================
# experiments/resp_input/fantasia.R -- EXPERIMENTAL (README.md). Fantasia windows A/B: M3, M3R, M3Rc, M3Rl (anchor without respiration), M3P (placebo), M3O.
#   PATH=/usr/bin:$PATH Rscript experiments/resp_input/fantasia.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/resp_input/lib.R"); options(width = 220); r2 <- function(x) round(x, 2)
out <- "experiments/resp_input/_out"; d <- load_dataset("fantasia", cfg); w <- cfg$windows$fantasia; grp <- d$index[, .(id = SubjectID, older = Group == "older")]
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }
auc <- function(x, g) { x1 <- x[g]; x0 <- x[!g]; mean(outer(x1, x0, ">") + 0.5 * outer(x1, x0, "==")) }
boot_ci <- function(x, B = 2000) { x <- x[is.finite(x)]; set.seed(11); b <- replicate(B, mean(sample(x, replace = TRUE))); c(mean(x), quantile(b, c(.025, .975))) }

one <- function(job) {
  wr <- window_rec(d$rec_full[[job$id]], start_s = w[[paste0("stability_", job$win)]][1], duration_s = 600); ok <- is.finite(wr$rr); rr <- wr$rr[ok]; tb <- wr$time[ok]
  R <- read_fantasia_resp(job$id); rw <- resp_window(R, min(tb) - 10, max(tb) + 5); rp <- resp_window(R, min(tb) - 10, max(tb) + 5, shift = TRUE)
  XR <- resp_design(rr, tb, rw, LAGS$M3R); XC <- resp_design(rr, tb, rw, LAGS$M3Rc); XP <- resp_design(rr, tb, rp, LAGS$M3R)
  n <- length(rr); nh <- floor(0.7 * n); rows <- list()
  add <- function(v, f, X, lags, ho, lp_used) { if (is.null(f)) return(NULL); dg <- diag_resp(f); r <- f$r
    rows[[v]] <<- data.table(id = job$id, win = job$win, variant = v, n = n, LL = dg[["LL"]], ks_ok = dg[["ks_ok"]], pacf_viol = dg[["pacf_viol"]], tau_p = f$tau_p, tau_s = f$tau_s, lp = lp_used,
      sd_p = log(sd(r$X_p)), sd_s = log(sd(r$X_s)), G = if (!is.null(X)) resp_gain(f$beta[-1], lags, rw$f_r) else NA_real_, f_r = rw$f_r,
      r2_input = if (!is.null(X)) var(as.numeric(X %*% f$beta[-1]) / rr) / var(1 / rr) else NA_real_, ho = ho) }
  f0 <- fit_resp(rr); add("M3", f0, NULL, NULL, heldout_resp(rr), f0$lp)
  f1 <- fit_resp(rr, XR); add("M3R", f1, XR, LAGS$M3R, heldout_resp(rr, XR), f1$lp)
  f2 <- fit_resp(rr, XC); add("M3Rc", f2, XC, LAGS$M3Rc, heldout_resp(rr, XC), f2$lp)
  lpc <- clean_anchor(rr, f1); f3 <- fit_resp(rr, XR, lp = lpc)
  ho3 <- { fh <- fit_resp(rr[seq_len(nh)], XR[seq_len(nh), ]); lph <- clean_anchor(rr[seq_len(nh)], fh); heldout_resp(rr, XR, lp_fun = function(i) lph) }
  add("M3Rl", f3, XR, LAGS$M3R, ho3, lpc)
  f4 <- fit_resp(rr, XP); add("M3P", f4, XP, LAGS$M3R, heldout_resp(rr, XP), f4$lp)
  # M3O (m3plus latent oscillator): in-sample and held-out
  so <- prepare_series(rr); fo <- tryCatch(fit_ext(so, list(osc = TRUE)), error = function(e) list(ok = FALSE))
  if (isTRUE(fo$ok)) { ro <- fo$run(full = TRUE); keep <- which(is.finite(ro$innovations_diagnostic) & ro$gate_multiplier < fo$ctl$diag_gate_max); z <- ro$innovations_diagnostic[keep]; nz <- length(z)
    fho <- tryCatch(fit_ext(prepare_series(rr[seq_len(nh)]), list(osc = TRUE)), error = function(e) list(ok = FALSE)); hoo <- NA_real_
    if (isTRUE(fho$ok)) { h <- fho$run(); gm <- gate_mult(rr, fho$ctl); res <- ext_run(rr, fho$ctl, fho$p$kp, fho$p$ks, fho$lp, fho$p$lR, osc = fho$p$osc, gm = gm, full = TRUE, beta_fixed = h$nu0, sig2_fixed = h$sig2)
      if (is.finite(res$LL_star)) { idx <- (nh + 1):n; idx <- idx[gm[idx] < fho$ctl$lik_gate_max]; hoo <- mean(res$logdens[idx]) } }
    se <- state_estimates(fo)
    rows$M3O <- data.table(id = job$id, win = job$win, variant = "M3O", n = n, LL = ro$LL_star, ks_ok = unname(ks.test(pnorm(z), "punif")$statistic) < 1.36 / sqrt(nz),
      pacf_viol = sum(abs(as.numeric(pacf(z, lag.max = min(fo$ctl$pacf_lag_max, max(1, nz - 5)), plot = FALSE)$acf)) > qnorm(0.975) / sqrt(nz)), tau_p = fo$tau_p, tau_s = fo$tau_s, lp = fo$lp,
      sd_p = log(sd(se$xp)), sd_s = log(sd(se$xs)), G = NA_real_, f_r = rw$f_r, r2_input = NA_real_, ho = hoo) }
  cp <- coupling(rr, tb, rw)
  list(fits = rbindlist(rows, fill = TRUE), coup = data.table(id = job$id, win = job$win, cor_G = cp[["cor_G"]], cor_A = cp[["cor_A"]], n_win = cp[["n"]]))
}
f_res <- file.path(out, "fantasia.rds")
if (!file.exists(f_res)) { jobs <- unlist(lapply(names(d$rr), function(id) lapply(c("A", "B"), function(wn) list(id = id, win = wn))), recursive = FALSE)
  log_msg("Fantasia: %d windows", length(jobs)); res <- parallel::mclapply(jobs, function(j) tryCatch(one(j), error = function(e) { message(j$id, j$win, ": ", conditionMessage(e)); NULL }), mc.cores = 7)
  saveRDS(list(fits = rbindlist(lapply(res, `[[`, "fits"), fill = TRUE), coup = rbindlist(lapply(res, `[[`, "coup"), fill = TRUE)), f_res) }
Z <- readRDS(f_res); F <- merge(Z$fits, grp, by = "id"); lev <- c("M3", "M3R", "M3Rc", "M3Rl", "M3P", "M3O"); F[, variant := factor(variant, lev)]
b <- F[variant == "M3", .(id, win, LL0 = LL, ho0 = ho)]; F <- merge(F, b, by = c("id", "win"))
cat("\n==== Fantasia (40 subjects x windows A/B): in-sample, held-out (window A and B; head 70% / tail 30%) ====\n")
print(F[, { hb <- boot_ci(ho - ho0); .(n = .N, dLL_med = round(median(LL - LL0), 1), ks_pass = r2(mean(ks_ok)), pacf_viol = round(mean(pacf_viol), 1), tau_p_med = r2(median(tau_p)),
  tau_p_in_prior = r2(mean(tau_p >= 3 & tau_p <= 6)), tau_s_med = round(median(tau_s)), lp_med = r2(median(lp)), r2_input = r2(median(r2_input)), ho_gain = round(hb[1], 3), ho_lo = round(hb[2], 3), ho_hi = round(hb[3], 3)) }, by = variant][order(variant)], row.names = FALSE)
cat("\nReliability (ICC A/B) and young vs older AUC (higher in young), window A:\n")
W <- dcast(F, id + older + variant ~ win, value.var = c("sd_p", "sd_s", "tau_p", "G"))
print(W[, .(icc_sd_p = r2(icc(sd_p_A, sd_p_B)), icc_sd_s = r2(icc(sd_s_A, sd_s_B)), icc_tau_p = r2(icc(tau_p_A, tau_p_B)), icc_lnG = r2(icc(log(G_A), log(G_B))),
  auc_sd_p = r2(auc(sd_p_A, !older)), auc_sd_s = r2(auc(sd_s_A, !older)), auc_lnG = r2(auc(log(G_A), !older))), by = variant][order(variant)], row.names = FALSE)
cat("\nStage 2, within-window coupling with local mean rate (Spearman): local respiratory gain G vs raw respiratory amplitude A\n")
print(Z$coup[, .(n = .N, cor_G_med = r2(median(cor_G, na.rm = TRUE)), G_neg = r2(mean(cor_G < 0, na.rm = TRUE)), cor_A_med = r2(median(cor_A, na.rm = TRUE)), A_neg = r2(mean(cor_A < 0, na.rm = TRUE)))], row.names = FALSE)
S <- F[, { hb <- boot_ci(ho - ho0); .(ho_lo = hb[2], in_prior = mean(tau_p >= 3 & tau_p <= 6)) }, by = variant]; IC <- W[, .(icc_p = icc(sd_p_A, sd_p_B), icc_s = icc(sd_s_A, sd_s_B), icc_G = icc(log(G_A), log(G_B)), auc_G = auc(log(G_A), !older)), by = variant]
m3 <- merge(S, IC, by = "variant")[variant == "M3"]; C <- merge(S, IC, by = "variant")
cat("\nCriteria (Fantasia part):\n"); print(C[variant %in% c("M3R", "M3Rc", "M3Rl"), .(variant, V1 = ho_lo > 0, V3 = in_prior > m3$in_prior, V4 = icc_p >= m3$icc_p - 0.05 & icc_s >= m3$icc_s - 0.05 & icc_G >= 0.75, V5_auc = auc_G >= 0.7)], row.names = FALSE)
cat(sprintf("V2 (placebo M3P held-out lower bound <= 0): %s (%.3f)\n", C[variant == "M3P", ho_lo <= 0], C[variant == "M3P", ho_lo]))
cat(sprintf("V6 Fantasia (median cor_G < 0 and >= 60%% negative): %s\n", with(Z$coup, median(cor_G, na.rm = TRUE) < 0 & mean(cor_G < 0, na.rm = TRUE) >= 0.6)))
