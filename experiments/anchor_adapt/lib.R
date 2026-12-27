# ==============================================================================
# experiments/anchor_adapt/lib.R -- EXPERIMENTAL. Production and respiration-adaptive wavelet anchors from one wavelet transform (README.md).
#   anchor_variants()   list(W, AW, f_r): W equals extract_spectral_priors()$energy_ratio
#   pool_eb()           per-subject mean of ln lambda over K windows, and its empirical-Bayes shrinkage
# ==============================================================================
anchor_variants <- function(dy, priors = spark_priors(), f_lo = 0.06, bw_min = 0.03, bw_rel = 0.3) {
  tt <- cumsum(dy); fs <- priors$cwt_fs; tg <- seq(min(tt), max(tt), by = 1 / fs)
  hr <- splinefun(tt, 1 / dy, method = "monoH.FC")(tg); hr <- hr - mean(hr)
  invisible(capture.output(wt <- biwavelet::wt(cbind(tg, hr), do.sig = FALSE)))
  pw <- wt$power; for (i in seq_len(ncol(pw))) pw[wt$period > wt$coi[i], i] <- NA
  gp <- rowMeans(pw, na.rm = TRUE); fr <- 1 / wt$period; o <- order(fr); f <- fr[o]; p <- gp[o]
  L <- 1 / (1 + exp(-priors$spectral_slope * (f - priors$crossover_hz)))
  wv <- priors$lower_lf_vagal_fraction + (1 - priors$lower_lf_vagal_fraction) * L; ws <- 1 - wv
  v <- which(f >= priors$lf_lower_hz & f <= priors$hf_upper_hz); trapz <- function(x, y) sum(diff(x) * (y[-1] + y[-length(y)]) / 2)
  W <- trapz(f[v], (wv * p)[v]) / trapz(f[v], (ws * p)[v])
  ok <- which(f >= f_lo & f <= priors$hf_upper_hz & is.finite(p) & p > 0)
  res <- resid(lm(log(p[ok]) ~ log(f[ok]))); f_r <- f[ok][which.max(res)]
  g <- exp(-0.5 * ((f - f_r) / max(bw_min, bw_rel * f_r))^2); wv2 <- pmax(wv, g)
  AW <- trapz(f[v], (wv2 * p)[v]) / trapz(f[v], ((1 - wv2) * p)[v])
  list(W = W, AW = AW, f_r = f_r)
}

#' X: data.table with subject, win, anchor, ln_l; windows used = `wins`. Returns per subject x anchor: mean (raw) and EB-shrunk ln lambda.
pool_eb <- function(X, wins) {
  P <- X[win %in% wins, .(m = mean(ln_l), n = .N), by = .(subject, anchor)][n == length(wins)]
  sw <- X[win %in% wins, .(v = var(ln_l)), by = .(subject, anchor)][, .(sw2 = mean(v, na.rm = TRUE)), by = anchor]
  P <- merge(P, sw, by = "anchor")
  P[, `:=`(mu = mean(m), tau2 = max(var(m) - sw2[1] / length(wins), 0)), by = anchor]
  P[, eb := mu + tau2 / (tau2 + sw2 / length(wins)) * (m - mu)][, .(subject, anchor, m, eb)]
}
