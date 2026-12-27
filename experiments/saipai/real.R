# ==============================================================================
# experiments/saipai/real.R -- EXPERIMENTAL. Batteries B (independent blockade), M (MSNA), T (PRCP tilt), E (exercise), F (Fantasia) (README.md).
#   Rscript experiments/saipai/real.R
# Every method gets the same RR and the same readout function; only times after the SAI/PAI burn-in (100 s) enter any baseline.
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/saipai/lib.R")
out <- "experiments/saipai/_out"; dir.create(out, showWarnings = FALSE); n_cores <- max(1L, min(7L, cfg$cores)); options(width = 220)
METHODS <- c("M3", "SP-F1", "SP-F2", "HRV"); BURN <- 100; r2 <- function(x) round(x, 2)
cached <- function(name, expr) { f <- file.path(out, paste0(name, ".rds")); if (file.exists(f)) return(readRDS(f)); v <- expr; saveRDS(v, f); v }
method_states <- function(st) { R <- readouts(st$RR_Interval, st$X_p, st$X_s)
  lapply(R, function(d) { s <- copy(st); s[, `:=`(X_p = backfill(d$vagal), X_s = backfill(d$symp))]; s }) }
m3_fit <- function(rr) { ser <- prepare_series(rr); fit <- tryCatch(fit_variant(ser, model_spec("M3")), error = function(e) NULL); if (is.null(fit) || !isTRUE(fit$ok)) return(NULL); fit$lp <- ser$priors$energy_ratio; fit }
gm_auc <- function(x, y) { x <- x[is.finite(x)]; y <- y[is.finite(y)]; mean(outer(x, y, ">") + 0.5 * outer(x, y, "==")) }
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }

# ---- B: independent blockade (Lancaster) --------------------------------------------------------------------------------------------------------------------
protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); st <- cfg$blockade
SEG <- cached("blockade_segments", rbindlist(parallel::mclapply(seq_len(nrow(protocol)), function(j) { g <- protocol[j]
  tk <- blockade_peaks(cfg, g$subject, g$day); k <- tk >= g$t0 + st$trim_s & tk <= g$t1; rr <- diff(tk[k])
  if (length(rr) < st$min_beats || mean(rr > 0.25 & rr < 2.5) < 0.97) return(NULL); rr <- rr[rr > 0.25 & rr < 2.5]; tt <- cumsum(rr)
  f1 <- sp_index(rr, "F1"); f2 <- sp_index(rr, "F2"); h <- hrv_track(rr); ok <- tt >= 90
  data.table(subject = g$subject, day = g$day, cond = g$cond, breathing = g$breathing, n = length(rr),
             method = c("SP-F1", "SP-F2", "HRV"), vagal = c(median(f1$PAI[ok], na.rm = TRUE), median(f2$PAI[ok], na.rm = TRUE), median(h$lnHF, na.rm = TRUE)),
             symp = c(median(f1$SAI[ok], na.rm = TRUE), median(f2$SAI[ok], na.rm = TRUE), median(h$lnLF, na.rm = TRUE))) }, mc.cores = n_cores)))
m3b <- read_result("blockade", cfg)$fits[, .(subject, day, cond, breathing, n, method = "M3", vagal = log(SD_p), symp = log(SD_s))]
BL <- rbind(m3b, SEG)
blk_effects <- function(D) { D <- D[breathing %in% c("spontaneous", "paced_0.25")]
  noise <- dcast(D[cond == "saline"], subject + method + breathing ~ day, value.var = c("vagal", "symp"))[, .(sdn_v = sd(vagal_2 - vagal_1, na.rm = TRUE), sdn_s = sd(symp_2 - symp_1, na.rm = TRUE)), by = .(method, breathing)]
  rbindlist(lapply(c("atropine_high", "double", "propranolol"), function(cn) { bd <- if (cn == "propranolol") 2L else 1L
    x <- merge(D[cond == cn], D[cond == "saline" & day == bd, .(subject, method, breathing, v0 = vagal, s0 = symp)], by = c("subject", "method", "breathing"))
    x <- merge(x[, .(subject, method, breathing, dv = vagal - v0, ds = symp - s0)], noise, by = c("method", "breathing"))
    x[, .(cond = cn, n = .N, d_v = mean(dv) / sdn_v[1], d_s = mean(ds) / sdn_s[1], neg_v = mean(dv < 0), neg_s = mean(ds < 0)), by = .(method, breathing)] })) }
EB <- blk_effects(BL)
EB[, `:=`(dec_v = d_v <= -1 & neg_v >= 0.8, dec_s = d_s <= -1 & neg_s >= 0.8)]
checks <- rbindlist(lapply(split(EB, by = c("method", "breathing")), function(x) { a <- x[cond == "atropine_high"]; d <- x[cond == "double"]; p <- x[cond == "propranolol"]
  data.table(method = x$method[1], breathing = x$breathing[1], atr_vagal_down = a$dec_v, atr_specific = abs(a$d_s) < abs(a$d_v), dbl_vagal_down = d$dec_v, dbl_symp_down = d$dec_s,
             pro_vagal_kept = p$d_v > -1, pro_symp_down = p$dec_s) }))
checks[, n_met := rowSums(.SD), .SDcols = 3:8]
cat("\n== B. Independent blockade: standardized effect d = mean change / day-to-day SD of saline (share of subjects with a fall) ==\n")
print(EB[, .(method, breathing, cond, n, d_vagal = sprintf("%5.2f (%.0f%%)", d_v, 100 * neg_v), d_symp = sprintf("%5.2f (%.0f%%)", d_s, 100 * neg_s))][order(breathing, cond, match(method, METHODS))], row.names = FALSE)
cat("\n== B. Expected-pattern checks (6 per breathing mode) ==\n"); print(checks[order(breathing, match(method, METHODS))], row.names = FALSE)
print(checks[, .(checks_met_of_12 = sum(n_met)), by = method][order(match(method, METHODS))], row.names = FALSE)

# ---- M: MSNA during hyperventilation and breath-hold (saline period) ------------------------------------------------------------------------------------------
man <- fread(file.path(cfg$paths$blockade, "maneuvers.csv"))
MS <- cached("msna", rbindlist(parallel::mclapply(seq_len(nrow(man)), function(i) { m <- man[i]
  base <- protocol[subject == m$subject & day == m$day & cond == "saline" & breathing == "spontaneous"][1]
  if (!nrow(base) || anyNA(c(m$hv0, m$bh0, m$bh1, m$drug0))) return(NULL)
  tk <- blockade_peaks(cfg, m$subject, m$day); k <- tk >= base$t0 & tk < m$drug0; tb <- tk[k][-1]; rr <- diff(tk[k]); ok <- rr > 0.25 & rr < 2.5; tb <- tb[ok]; rr <- rr[ok]
  fit <- m3_fit(rr); if (is.null(fit)) return(NULL); R <- readouts(rr, fit$X_p, fit$X_s)
  nerve <- fread(file.path(cfg$paths$blockade, "msna", sprintf("msna_Subject%d_day%d.csv", m$subject, m$day))); grid <- seq(ceiling(min(tb)), floor(max(tb)))
  msna <- as.numeric(stats::filter(approx(nerve$t, nerve$mean, xout = grid)$y, rep(1 / 10, 10), sides = 2)); in_base <- grid >= base$t0 + BURN & grid <= base$t1
  z <- function(x) (x - mean(x[in_base], na.rm = TRUE)) / sd(x[in_base], na.rm = TRUE); zm <- z(msna)
  win <- list(hyperventilation = c(m$hv0, m$bh0), breath_hold_late = c(m$bh0 + (m$bh1 - m$bh0) / 2, m$bh1)); lags <- seq(-40, 40, by = 5)
  rbindlist(lapply(names(R), function(mm) { zs <- z(approx(tb, R[[mm]]$symp, xout = grid)$y); use <- grid >= base$t0 + BURN
    lr <- vapply(lags, function(L) { j <- which(use); jj <- j + L; v <- jj >= 1 & jj <= length(grid); suppressWarnings(cor(zs[j[v]], zm[jj[v]], use = "complete.obs")) }, 0)
    ch <- vapply(win, function(w) { a <- grid >= w[1] & grid <= w[2]; c(mean(zs[a], na.rm = TRUE), mean(zm[a], na.rm = TRUE)) }, numeric(2))
    data.table(subject = m$subject, day = m$day, method = mm, r_peak = max(lr, na.rm = TRUE), lag_peak = lags[which.max(lr)], r_lag0 = lr[lags == 0],
               hv_symp = ch[1, 1], hv_msna = ch[2, 1], bh_symp = ch[1, 2], bh_msna = ch[2, 2]) })) }, mc.cores = n_cores), fill = TRUE))
cat("\n== M. Sympathetic readout vs MSNA (saline period; z against the spontaneous baseline) ==\n")
print(MS[, .(sessions = .N, r_peak = r2(median(r_peak)), lag_peak = median(lag_peak), r_lag0 = r2(median(r_lag0, na.rm = TRUE)),
             sign_agree_hv = r2(mean(sign(hv_symp) == sign(hv_msna), na.rm = TRUE)), sign_agree_bh = r2(mean(sign(bh_symp) == sign(bh_msna), na.rm = TRUE)),
             msna_hv = r2(median(hv_msna)), msna_bh = r2(median(bh_msna)), symp_hv = r2(median(hv_symp)), symp_bh = r2(median(bh_symp))), by = method][order(match(method, METHODS))], row.names = FALSE)

# ---- T: PRCP tilt ---------------------------------------------------------------------------------------------------------------------------------------------
fp <- read_result("fit_prcp", cfg); pev <- read_prcp_events(cfg)
TT <- cached("prcp", rbindlist(lapply(unique(fp$index$SubjectID), function(id) { MSt <- method_states(fp$states[SubjectID == id])
  rbindlist(parallel::mclapply(names(MSt), function(mm) { r <- tryCatch(prcp_analyse_recording(id, MSt[[mm]], cfg, pev), error = function(e) NULL); if (is.null(r$response)) return(NULL)
    w <- r$series$ev$windows[, .(event, t_base_from)]; x <- merge(r$response[, .(SubjectID, event, kind, z_d_x_p, z_d_x_s, expected_p, expected_s)], w, by = "event")
    pl <- r$placebo[, .(event, pz_p = z_d_x_p, pz_s = z_d_x_s)]; merge(x, pl, by = "event", all.x = TRUE)[, method := mm] }, mc.cores = 4L), fill = TRUE) }), fill = TRUE))
cat(sprintf("\n== T. PRCP tilts (stand-ups excluded; events whose baseline starts before %d s excluded for every method: %d of %d) ==\n", BURN, TT[method == "M3" & kind != "stand-up" & t_base_from < BURN, .N], TT[method == "M3" & kind != "stand-up", .N]))
tl <- TT[kind != "stand-up" & t_base_from >= BURN]
rec <- tl[, .(both = mean(expected_p & expected_s), vag = mean(expected_p), sym = mean(expected_s), z_p = median(z_d_x_p), z_s = median(z_d_x_s),
              pl_p = median(abs(pz_p), na.rm = TRUE), pl_s = median(abs(pz_s), na.rm = TRUE)), by = .(method, SubjectID)]
print(rec[, .(recordings = .N, tilts = tl[method == .BY$method, .N], both_signs = r2(mean(both)), vagal_down = r2(mean(vag)), symp_up = r2(mean(sym)), z_vagal = r2(median(z_p)), z_symp = r2(median(z_s)),
              placebo_abs_z_vagal = r2(median(pl_p)), placebo_abs_z_symp = r2(median(pl_s))), by = method][order(match(method, METHODS))], row.names = FALSE)

# ---- E: exercise ------------------------------------------------------------------------------------------------------------------------------------------------
fe <- read_result("fit_exercise", cfg); cfg_e <- cfg; cfg_e$exercise$rest_skip_s <- max(cfg$exercise$rest_skip_s, BURN)
end_method <- exercise_settings(cfg, read_result("recovery_choice", cfg, required = FALSE))$end_method
t50 <- function(x, t, t_on, rest_mean, end_mean) { x <- as.numeric(stats::filter(x, rep(1 / 5, 5), sides = 2)); x[is.na(x)] <- 0; half <- (rest_mean + end_mean) / 2
  k <- which(t >= t_on & sign(end_mean - rest_mean) * (x - half) >= 0)[1]; if (is.na(k)) NA_real_ else t[k] - t_on }
EX <- cached("exercise", rbindlist(parallel::mclapply(unique(fe$index$SubjectID), function(id) { st0 <- fe$states[SubjectID == id]
  ev <- exercise_define_events(st0, id, fe$params[[id]], end_method, cfg_e); if (!is.finite(ev$t_on) || !is.finite(ev$t_end) || ev$t_on - cfg_e$exercise$rest_skip_s < 30) return(NULL)
  MSt <- method_states(st0)
  rbindlist(lapply(names(MSt), function(mm) { s <- MSt[[mm]]; r <- exercise_rest_response(s, id, ev$t_on, ev$t_end, cfg_e)
    rest <- s$Time >= cfg_e$exercise$rest_skip_s & s$Time < ev$t_on - 5; endw <- s$Time >= ev$t_end - cfg_e$exercise$end_window_s & s$Time <= ev$t_end
    data.table(SubjectID = id, method = mm, z_p = r$z_d_x_p, z_s = r$z_d_x_s, d_p = r$d_x_p, d_s = r$d_x_s,
               t50_v = t50(s$X_p, s$Time, ev$t_on, mean(s$X_p[rest]), mean(s$X_p[endw])), t50_s = t50(s$X_s, s$Time, ev$t_on, mean(s$X_s[rest]), mean(s$X_s[endw]))) })) }, mc.cores = n_cores), fill = TRUE))
cat("\n== E. Exercise (rest from", cfg_e$exercise$rest_skip_s, "s -> end of exercise) ==\n")
print(EX[, .(n = .N, both_signs = r2(mean(d_p < 0 & d_s > 0)), vagal_down = r2(mean(d_p < 0)), symp_up = r2(mean(d_s > 0)), z_vagal = r2(median(z_p)), z_symp = r2(median(z_s)),
             vagal_first = r2(mean(t50_v < t50_s, na.rm = TRUE)), t50_vagal = round(median(t50_v, na.rm = TRUE)), t50_symp = round(median(t50_s, na.rm = TRUE))), by = method][order(match(method, METHODS))], row.names = FALSE)

# ---- F: Fantasia ----------------------------------------------------------------------------------------------------------------------------------------------
d <- load_dataset("fantasia", cfg); ids <- names(d$rr); wcfg <- cfg$windows$fantasia
FA <- cached("fantasia", rbindlist(parallel::mclapply(ids, function(id) rbindlist(lapply(c(A = "stability_A", B = "stability_B"), function(wn) { w <- wcfg[[wn]]
  rr <- window_rec(d$rec_full[[id]], start_s = w[1], duration_s = w[2] - w[1])$rr; rr <- rr[is.finite(rr)]; tt <- cumsum(rr); fit <- m3_fit(rr); if (is.null(fit)) return(NULL)
  f1 <- sp_index(rr, "F1"); f2 <- sp_index(rr, "F2"); h <- hrv_track(rr); ok <- tt >= BURN
  data.table(id = id, win = substr(wn, 11, 11), method = METHODS, vagal = c(log(sqrt(fit$lp * fit$sig2)), median(f1$PAI[ok], na.rm = TRUE), median(f2$PAI[ok], na.rm = TRUE), median(h$lnHF, na.rm = TRUE)),
             symp = c(log(sqrt(fit$sig2)), median(f1$SAI[ok], na.rm = TRUE), median(f2$SAI[ok], na.rm = TRUE), median(h$lnLF, na.rm = TRUE))) })), mc.cores = n_cores)))
FA[, group := ifelse(grepl(cfg$fantasia$young_regex, id), "young", "older")]
cat("\n== F. Fantasia: AUC (window A) and test-retest ICC (A vs B) ==\n")
a1 <- FA[win == "A", .(n = .N, AUC_vagal_young_higher = r2(gm_auc(vagal[group == "young"], vagal[group == "older"])), AUC_symp_older_higher = r2(gm_auc(symp[group == "older"], symp[group == "young"]))), by = method]
a2 <- dcast(FA, id + method ~ win, value.var = c("vagal", "symp"))[, .(ICC_vagal = r2(icc(vagal_A, vagal_B)), ICC_symp = r2(icc(symp_A, symp_B))), by = method]
print(merge(a1, a2, by = "method")[order(match(method, METHODS))], row.names = FALSE)

# ---- Secondary endpoints: paired differences M3 - SAI/PAI (bootstrap 95% CI over the units; positive = M3 better) ---------------------------------------------------
pdiff <- function(W, col_m3, col_sp, unit_f = mean) { d <- W[[col_m3]] - W[[col_sp]]; ci <- boot_ci(d, f = unit_f); sprintf("%+.2f [%+.2f, %+.2f]", ci[1], ci[2], ci[3]) }
cat("\n== Secondary endpoints, M3 - SAI/PAI (mean paired difference [bootstrap 95% CI]) ==\n")
sec <- rbindlist(lapply(c("SP-F1", "SP-F2"), function(sp) {
  m <- dcast(MS, subject + day ~ method, value.var = "r_peak"); mb <- dcast(MS[, .(subject, day, method, ok = as.numeric(sign(bh_symp) == sign(bh_msna)))], subject + day ~ method, value.var = "ok")
  t <- dcast(rec, SubjectID ~ method, value.var = "both"); e <- dcast(EX[, .(SubjectID, method, ok = as.numeric(d_p < 0 & d_s > 0))], SubjectID ~ method, value.var = "ok")
  aucb <- function(col, hi, lo) { b <- with_seed(5L, replicate(2000, { ii <- sample(unique(FA$id), replace = TRUE); x <- FA[win == "A"][data.table(id = ii), on = "id", allow.cartesian = TRUE]
    x[, .(a = gm_auc(get(col)[group == hi], get(col)[group == lo])), by = method][, setNames(a, method)] }, simplify = TRUE))
    d0 <- FA[win == "A", .(a = gm_auc(get(col)[group == hi], get(col)[group == lo])), by = method][, setNames(a, method)]; dd <- b["M3", ] - b[sp, ]
    sprintf("%+.2f [%+.2f, %+.2f]", d0[["M3"]] - d0[[sp]], quantile(dd, .025, na.rm = TRUE), quantile(dd, .975, na.rm = TRUE)) }
  data.table(vs = sp, MSNA_r_peak = pdiff(m, "M3", sp), MSNA_breathhold_sign = pdiff(mb, "M3", sp), tilt_both_signs = pdiff(t, "M3", sp), exercise_both_signs = pdiff(e, "M3", sp),
             AUC_vagal = aucb("vagal", "young", "older"), AUC_symp = aucb("symp", "older", "young")) }))
print(sec, row.names = FALSE)
