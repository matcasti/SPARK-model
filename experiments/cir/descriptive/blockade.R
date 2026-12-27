# ==============================================================================
# experiments/cir/descriptive/blockade.R -- EXPERIMENTAL. Model C on the Lancaster blockade segments (README.md; descriptive, run once).
#   Rscript experiments/cir/descriptive/blockade.R
# Prediction of the intrinsic rate: nu_int = nu0 + theta of C fitted to each saline segment of day 1, against the mean rate under double blockade (day 1).
# References: a leave-one-subject-out constant and the Jose & Collison formula at the cohort's mean age (118.1 - 0.57 x 29.4 = 101.3 bpm).
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/cir/lib.R"); n_cores <- max(1L, min(7L, cfg$cores))
protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); st <- cfg$blockade
seg_rr <- function(g) { tk <- blockade_peaks(cfg, g$subject, g$day); k <- tk >= g$t0 + st$trim_s & tk <= g$t1; rr <- diff(tk[k])
  if (length(rr) < st$min_beats || mean(rr > 0.25 & rr < 2.5) < 0.97) NULL else rr[rr > 0.25 & rr < 2.5] }
run <- function(j) { g <- protocol[j]; rr <- seg_rr(g); if (is.null(rr)) return(NULL); fb <- fit_both(prepare_series(rr)); if (is.null(fb)) return(NULL)
  rbindlist(lapply(Filter(Negate(is.null), fb), function(m) cbind(g[, .(subject, day, cond, breathing)], hr = 60 / mean(rr), m$row)), fill = TRUE) }
B <- rbindlist(drop_failed(map_recordings(seq_len(nrow(protocol)), run, n_cores), "segment"), fill = TRUE)
saveRDS(B, "experiments/cir/_out/blockade.rds")
C <- B[model == "C" & breathing %in% c("spontaneous", "paced_0.25")]
cat("\n== Model C by condition: theta (Hz), LR vs M3, Feller ==\n")
L <- merge(C[, .(subject, day, cond, breathing, theta, LL_C = LL, nu_int)], B[model == "M3", .(subject, day, cond, breathing, LL_M3 = LL)], by = c("subject", "day", "cond", "breathing"))
print(L[, .(n = .N, theta_median = round(median(theta), 2), theta_IQR = paste(round(quantile(theta, c(.25, .75)), 2), collapse = "-"), LR_median = round(median(2 * (LL_C - LL_M3)), 2),
            LR_gt_3.84 = sum(2 * (LL_C - LL_M3) > 3.84)), by = .(cond, breathing)][order(cond, breathing)], row.names = FALSE)
obs <- B[model == "M3" & cond == "double" & day == 1, .(hr_double = mean(hr)), by = subject]
pred <- C[cond == "saline" & day == 1, .(nu_int_C = 60 * mean(nu_int), hr_saline = mean(hr)), by = subject]
X <- merge(pred, obs, by = "subject"); X[, loso := vapply(seq_len(.N), function(i) mean(hr_double[-i]), numeric(1))]
cat("\n== Intrinsic rate (bpm): C prediction from saline vs heart rate under double blockade, day 1 ==\n"); print(X[, lapply(.SD, round, 1)], row.names = FALSE)
cat(sprintf("\nMean absolute error (bpm): C %.1f | LOSO constant %.1f | Jose & Collison 101.3: %.1f | saline heart rate itself %.1f; Spearman C vs observed %.2f\n",
            X[, mean(abs(nu_int_C - hr_double))], X[, mean(abs(loso - hr_double))], X[, mean(abs(101.3 - hr_double))], X[, mean(abs(hr_saline - hr_double))],
            X[, cor(nu_int_C, hr_double, method = "spearman")]))
