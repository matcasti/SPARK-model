# ==============================================================================
# experiments/m4_adoption/compare.R -- EXPERIMENTAL. The criteria of README.md, for the published results and for the shadow runs.
#   Rscript experiments/m4_adoption/compare.R             after shadow.R M3 and shadow.R M4
# ==============================================================================
source("analysis/00_setup.R"); options(width = 200)
DIRS <- c(published = cfg$paths$results, M3 = "experiments/m4_adoption/_out/M3", M4 = "experiments/m4_adoption/_out/M4")
read <- function(dir, name) readRDS(file.path(dir, paste0(name, ".rds")))
interval <- function(x, lo, hi) sprintf("%.2f [%.2f, %.2f]", x, lo, hi)
both <- function(d) c(both = mean(d$z_d_x_p < 0 & d$z_d_x_s > 0, na.rm = TRUE), z_p = median(d$z_d_x_p, na.rm = TRUE), z_s = median(d$z_d_x_s, na.rm = TRUE))

findings <- function(dir) {
  prcp <- read(dir, "prcp"); fantasia <- read(dir, "fantasia"); exercise <- read(dir, "exercise"); hrv <- read(dir, "hrv"); blockade <- read(dir, "blockade")
  fits <- rbindlist(lapply(cfg$datasets, function(d) read(dir, paste0("fit_", d))$summary), fill = TRUE)
  contrast <- function(v) fantasia$contrasts[variable == v]; icc <- function(v) fantasia$stability[variable == v, icc_log]
  ratio <- function(cond_, mode, v) { r <- blockade$summary[cond == cond_ & breathing == mode]; c(r[[v]], r[[paste0(v, "_lo")]], r[[paste0(v, "_hi")]]) }
  tilt <- both(prcp$response_events); effort <- both(exercise$rest_response); nerve <- blockade$change[, .(m = median(change)), by = .(window, signal)]
  blocked <- lapply(c(p_spont = "spontaneous", p_paced = "paced_0.25"), function(b) list(atr = ratio("atropine_high", b, "SD_p"), dbl = ratio("double", b, "SD_p"), pro = ratio("propranolol", b, "SD_p"), atr_s = ratio("atropine_high", b, "SD_s")))
  show <- function(x) interval(x[1], x[2], x[3]); median_of <- function(x) sprintf("%.2f", median(x, na.rm = TRUE)); delta <- function(v) sprintf("%.2f (p %.2g)", contrast(v)$cliff_delta, contrast(v)$p_BH)
  km <- exercise$km

  rows <- c(
    "T1 recordings fitted" = nrow(fits), "C1 tilts with both signs" = sprintf("%.3f", tilt[["both"]]), "   tilts: median z of x_p / x_s" = sprintf("%.1f / %.1f", tilt[["z_p"]], tilt[["z_s"]]),
    "C2 exercise with both signs" = sprintf("%.3f", effort[["both"]]), "   exercise: median z of x_p / x_s" = sprintf("%.1f / %.1f", effort[["z_p"]], effort[["z_s"]]),
    "C3 age, SD of x_p: delta" = delta("sd_x_p"), "C3 age, SD of x_s: delta" = delta("sd_x_s"), "C4 ICC, SD of x_p" = sprintf("%.2f", icc("sd_x_p")), "C4 ICC, SD of x_s" = sprintf("%.2f", icc("sd_x_s")),
    "C5 atropine, SD_p, spontaneous" = show(blocked$p_spont$atr), "C5 atropine, SD_p, paced" = show(blocked$p_paced$atr), "   both drugs, SD_p, spontaneous" = show(blocked$p_spont$dbl), "   both drugs, SD_p, paced" = show(blocked$p_paced$dbl),
    "C6 propranolol, SD_p, spontaneous" = show(blocked$p_spont$pro), "C6 propranolol, SD_p, paced" = show(blocked$p_paced$pro),
    "report: atropine, SD_s, spontaneous" = show(blocked$p_spont$atr_s), "report: atropine, SD_s, paced" = show(blocked$p_paced$atr_s),
    "report: tau_p, PRCP" = median_of(fits[Dataset == "prcp", Tau_P]), "report: tau_p, Fantasia" = median_of(fits[Dataset == "fantasia", Tau_P]), "report: tau_p, exercise" = median_of(fits[Dataset == "exercise", Tau_P]),
    "report: tau_s, all" = median_of(fits$Tau_S), "report: ICC tau_p" = sprintf("%.2f", icc("Tau_P")), "report: ICC tau_s" = sprintf("%.2f", icc("Tau_S")), "report: ICC lambda_P" = sprintf("%.2f", icc("lambda_P")),
    "report: age, tau_p: delta" = delta("Tau_P"), "report: age, lambda_P: delta" = delta("lambda_P"), "report: AUC of age, latent / HRV" = sprintf("%.2f / %.2f", fantasia$incremental$auc_latent, fantasia$incremental$auc_hrv),
    "report: KS pass" = sprintf("%.2f", mean(fits$KS_p_value > 0.05)), "report: PACF out of limits (of 40)" = sprintf("%.1f", mean(fits$PACF_Violations)),
    "report: R2 of latent from HRV" = median_of(hrv$loo_r2$loo_r2),
    "report: hyperventilation, z of nerve / x_s" = sprintf("%.1f / %.1f", nerve[window == "hyperventilation" & signal == "MSNA", m], nerve[window == "hyperventilation" & signal == "x_s", m]),
    "report: breath-hold, z of nerve / x_s" = sprintf("%.1f / %.1f", nerve[window == "breath_hold_late" & signal == "MSNA", m], nerve[window == "breath_hold_late" & signal == "x_s", m]))
  for (i in seq_len(nrow(km))) rows[[paste("report: recovery,", km$state[i], "(s)")]] <- sprintf("%.0f", km$median[i])
  rows
}
tables <- lapply(DIRS, findings); print(noquote(do.call(cbind, tables)))

# The criteria, on M4
m <- DIRS[["M4"]]; f <- read(m, "fantasia"); b <- read(m, "blockade")$summary; p <- read(DIRS[["published"]], "fantasia")$stability
anchors <- rbindlist(lapply(cfg$datasets, function(d) rbindlist(lapply(read(m, paste0("fit_", d))$params, function(x) data.table(dataset = d, anchor = x$anchor, fast = x$anchor_fast, open = x$open)))))
at <- function(cond_) b[cond == cond_]
drop <- function(v) p[variable == v, icc_log] - f$stability[variable == v, icc_log]; age <- f$contrasts[variable %in% c("sd_x_p", "sd_x_s")]
verdict <- c(T1 = nrow(anchors) == 313, T2 = max(abs(anchors$fast / anchors$anchor - 1)) <= 0.01,
             C1 = both(read(m, "prcp")$response_events)[["both"]] >= 0.9, C2 = both(read(m, "exercise")$rest_response)[["both"]] >= 0.9,
             C3 = all(age$cliff_delta < 0 & age$p_BH < 0.05), C4 = drop("sd_x_p") <= 0.1 && drop("sd_x_s") <= 0.1,
             C5 = all(at("atropine_high")$SD_p <= 0.3 & at("atropine_high")$SD_p_hi < 0.5), C6 = all(at("propranolol")$SD_p_hi >= 0.8))
cat("\nLargest difference of the fast anchor: ", signif(max(abs(anchors$fast / anchors$anchor - 1)), 2), "\nOscillator open: "); print(anchors[, .(open = round(mean(open), 2)), by = dataset])
plain <- rbindlist(lapply(cfg$datasets, function(d) { x <- read(m, paste0("fit_", d)); q <- as.data.table(do.call(rbind, lapply(x$params, `[[`, "plain"))); m3 <- read(DIRS[["published"]], paste0("fit_", d))$summary
  data.table(dataset = d, ks_M3 = mean(m3$KS_p_value > 0.05), ks_M4_plain = mean(q$ks_p > 0.05), ks_M4 = mean(x$summary$KS_p_value > 0.05), D_M3 = median(m3$KS_Stat), D_M4_plain = median(q$ks_stat), D_M4 = median(x$summary$KS_Stat),
             pacf_M3 = mean(m3$PACF_Violations), pacf_M4_plain = mean(q$pacf), pacf_M4 = mean(x$summary$PACF_Violations), n = nrow(q)) }))
cat("\nCalibration with and without M4's correction of the predictions\n"); print(plain[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]); print(plain[, lapply(.SD, function(x) round(weighted.mean(x, n), 3)), .SDcols = patterns("ks_")])
cat("\nCriteria\n"); print(verdict)
