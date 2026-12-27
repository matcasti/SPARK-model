# ==============================================================================
# experiments/ordinal_noise/real.R -- EXPERIMENTAL. The B models on the real segments saved by diag.R (tilt, Fantasia drift, blockade).   Rscript experiments/ordinal_noise/real.R
# ==============================================================================
suppressMessages(library(data.table)); source("experiments/ordinal/lib.R"); source("experiments/ordinal_noise/lib.R"); out <- "experiments/ordinal_noise/_out"
M <- readRDS(file.path(out, "models.rds")); KEEP <- c("B1 gamma=3", "B1 gamma=10", "B2 stable gamma=0", "B3 irr gamma=0", "B3 irr gamma=10", "B3 irr stable gamma=10")
add_mono <- function(F) { for (d in DELAYS) F[[paste0("O_mono_d", d)]] <- F[[paste0("O_m3_0_d", d)]] + F[[paste0("O_m3_7_d", d)]]; F }
pred_all <- function(F) { F <- add_mono(copy(F)); for (nm in KEEP) F[[nm]] <- inv_predict(M[[nm]]$m, o_matrix(F, M[[nm]]$cols)); setnames(F, c("lnW", "lnO"), c("W", "O_base")); F }
A1 <- pred_all(readRDS(file.path(out, "tilt_segments.rds"))); A2 <- pred_all(readRDS(file.path(out, "fantasia_segments.rds"))); BK <- pred_all(readRDS(file.path(out, "blockade_segments.rds")))
AN <- c("W", "O_base", KEEP)
vario <- function(col, L) { x <- A2[, .(d = { v <- get(col); m <- match(seg + L, seg); v[m] - v }), by = id]$d; sqrt(mean(x^2, na.rm = TRUE) / 2) }
A2[, `:=`(dhr = hr - mean(hr), dasym = O_asym_d1 - mean(O_asym_d1)), by = id]
pc <- function(y, x, z) cor(resid(lm(y ~ z)), resid(lm(x ~ z)))
res <- rbindlist(lapply(AN, function(a) {
  w <- dcast(A1, id + event + kind ~ phase, value.var = a); d2 <- A2[, .(dv = get(a) - mean(get(a)), dhr, dasym), by = id]
  bk <- BK[breathing %in% c("spontaneous", "paced_0.25"), .(v = mean(get(a))), by = .(subject, day, cond)]; sal <- bk[cond == "saline", .(subject, day, v0 = v)]; bk <- merge(bk[cond != "saline"], sal, by = c("subject", "day"))
  data.table(anchor = a, tilt_falls = mean(w$tilt < w$base, na.rm = TRUE), tilt_median_d = median(w$tilt - w$base, na.rm = TRUE),
             drift_5min = vario(a, 1), drift_80min = vario(a, 16), r_hr_given_asym = pc(d2$dv, d2$dhr, d2$dasym), r_asym_given_hr = pc(d2$dv, d2$dasym, d2$dhr),
             atropine_ratio = exp(median(bk[cond == "atropine_high", v - v0])), double_ratio = exp(median(bk[cond == "double", v - v0])), propranolol_ratio = exp(median(bk[cond == "propranolol", v - v0])),
             fantasia_median_lambda = exp(median(A2[[a]]))) }))
cat("\n== Real data: tilt (share of maneuvers with lambda falling; median change of ln lambda), Fantasia drift (variogram at 5 and 80 min; partial r with heart rate and irreversibility), blockade (lambda ratio to saline, median) ==\n")
print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)], row.names = FALSE)
saveRDS(res, file.path(out, "real_summary.rds"))
