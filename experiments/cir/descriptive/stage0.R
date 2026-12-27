# ==============================================================================
# experiments/cir/descriptive/stage0.R -- EXPERIMENTAL. Stage 0 of the CIR experiment (README.md): does the short-term variance of the heart rate (Hz) fall as the
# rate rises, as a vagal brake with CIR noise predicts? Development data only (PRCP, Fantasia windows A/B, the M4e exercise dev sample).
#   Rscript experiments/cir/descriptive/stage0.R
# In 30-s windows: v = variance of the successive differences of the instantaneous rate (Hz^2) and r = mean rate (Hz). If all rate changes were vagal,
# v = c (nu_int - r): the rate at which the fitted line reaches v = 0 is the intrinsic rate nu_int (compare: Jose & Collison, 118.1 - 0.57 age bpm).
# ==============================================================================
source("analysis/00_setup.R")
win_stats <- function(rr, w = 30) { tt <- cumsum(rr); f <- 1 / rr; g <- floor(tt / w)
  d <- data.table(g = g[-1], df = diff(f), f = f[-1])[, .(v = var(df) / 2, r = mean(f), n = .N), by = g][n >= 15]
  d[is.finite(v) & v > 0] }
rec_fit <- function(rr) { d <- win_stats(rr); if (nrow(d) < 8) return(NULL)
  b <- coef(lm(v ~ r, d)); lb <- coef(lm(log(v) ~ r, d))
  data.table(n_win = nrow(d), rho = suppressWarnings(cor(d$v, d$r, method = "spearman")), slope_log = lb[[2]],
             nu_int_bpm = if (b[[2]] < 0) 60 * (-b[[1]] / b[[2]]) else NA_real_, rate_bpm = 60 * mean(d$r), range_bpm = 60 * diff(range(d$r))) }
res <- list()
d <- load_dataset("prcp", cfg); for (id in names(d$rr)) { x <- rec_fit(d$rr[[id]]); if (!is.null(x)) res[[length(res) + 1]] <- x[, `:=`(ds = "PRCP (tilts)", id = id)] }
d <- load_dataset("fantasia", cfg)
for (id in names(d$rr)) for (w in list(c(600, 1200), c(1200, 1800))) { x <- rec_fit(window_rec(d$rec_full[[id]], start_s = w[1], duration_s = 600)$rr)
  if (!is.null(x)) res[[length(res) + 1]] <- x[, `:=`(ds = paste("Fantasia", if (substr(id, 3, 3) == "y") "young" else "older"), id = id)] }
d <- load_dataset("exercise", cfg); set.seed(21); dev <- sort(sample(names(d$rr), 60))
for (id in dev) { x <- rec_fit(d$rr[[id]]); if (!is.null(x)) res[[length(res) + 1]] <- x[, `:=`(ds = "Exercise (dev, >= 60 y)", id = id)] }
R <- rbindlist(res)
print(R[, .(n = .N, rate_bpm = round(median(rate_bpm)), range_bpm = round(median(range_bpm)), rho_median = round(median(rho, na.rm = TRUE), 2),
            share_rho_neg = round(mean(rho < 0, na.rm = TRUE), 2), slope_log_median = round(median(slope_log), 2),
            nu_int_bpm_median = round(median(nu_int_bpm, na.rm = TRUE)), nu_int_IQR = paste(round(quantile(nu_int_bpm, c(.25, .75), na.rm = TRUE)), collapse = "-"),
            share_slope_neg = round(mean(!is.na(nu_int_bpm)), 2)), by = ds], row.names = FALSE)
dir.create("experiments/cir/_out", showWarnings = FALSE); saveRDS(R, "experiments/cir/_out/stage0.rds")
