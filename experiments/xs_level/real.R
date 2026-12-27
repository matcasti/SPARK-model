# ==============================================================================
# experiments/xs_level/real.R -- EXPERIMENTAL. L (Lancaster continuous sessions) and the real-data guards (README.md).
#   PATH=/usr/bin:$PATH Rscript experiments/xs_level/real.R dev|conf [variants, comma-separated; default all]
# dev: L, PRCP, Fantasia A/B, exercise seed-21 sample, held-out (exercise sample + Fantasia A). conf: exercise outside the seed-21/22/23 samples (signs, vagal-first, held-out).
# ==============================================================================
args <- commandArgs(TRUE); phase <- if (length(args)) args[1] else "dev"
source("analysis/00_setup.R"); source("experiments/xs_level/lib.R")
vars <- if (length(args) > 1) strsplit(args[2], ",")[[1]] else VARIANTS
out <- "experiments/xs_level/_out"; n_cores <- max(1L, min(7L, cfg$cores)); options(width = 220); r2 <- function(x) round(x, 2)
cached <- function(name, expr) { f <- file.path(out, paste0(name, ".rds")); if (file.exists(f)) return(readRDS(f)); v <- expr; saveRDS(v, f); v }
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }
t50 <- function(x, t, t_on, rest_mean, end_mean) { x <- as.numeric(stats::filter(x, rep(1 / 5, 5), sides = 2)); x[is.na(x)] <- 0; half <- (rest_mean + end_mean) / 2
  k <- which(t >= t_on & sign(end_mean - rest_mean) * (x - half) >= 0)[1]; if (is.na(k)) NA_real_ else t[k] - t_on }
d_ex <- load_dataset("exercise", cfg); ex_ids <- names(d_ex$rr); set.seed(21); a21 <- sort(sample(ex_ids, 60)); set.seed(22); a22 <- sort(sample(setdiff(ex_ids, a21), 60))
set.seed(23); a23 <- sort(sample(setdiff(ex_ids, c(a21, a22)), 60)); EX_IDS <- if (phase == "dev") a21 else sort(setdiff(ex_ids, c(a21, a22, a23)))
fe <- read_result("fit_exercise", cfg); end_method <- exercise_settings(cfg, read_result("recovery_choice", cfg, required = FALSE))$end_method

per_variant <- function(v) {
  res <- list()
  if (phase == "dev") {
    # ---- L: Lancaster sessions fitted as one record ----
    protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); sess <- unique(protocol[, .(subject, day)])
    res$L <- cached(sprintf("L_%s", v), rbindlist(parallel::mclapply(seq_len(nrow(sess)), function(i) { s <- sess[i]; pr <- protocol[subject == s$subject & day == s$day]
      tk <- blockade_peaks(cfg, s$subject, s$day); tk <- tk[tk >= min(pr$t0) & tk <= max(pr$t1)]; tb <- tk[-1]; rr <- diff(tk); ok <- rr > 0.25 & rr < 2.5; tb <- tb[ok]; rr <- rr[ok]
      fv <- tryCatch(fit_var(v, rr), error = function(e) NULL); if (is.null(fv)) return(NULL)
      pr[, .(subject, day, cond, breathing, vagal = mean(fv$vagal[tb >= t0 + 20 & tb <= t1]), symp = mean(fv$symp[tb >= t0 + 20 & tb <= t1]), hr = 60 / mean(rr[tb >= t0 + 20 & tb <= t1])), by = seq_len(nrow(pr))][, seq_len := NULL][, `:=`(variant = v, n_beats = length(rr), tau_s = 1 / fv$p$ks)] }, mc.cores = n_cores), fill = TRUE))
    # ---- PRCP tilts ----
    fp <- read_result("fit_prcp", cfg); pev <- read_prcp_events(cfg)
    res$T <- cached(sprintf("T_%s", v), rbindlist(parallel::mclapply(unique(fp$index$SubjectID), function(id) { st <- copy(fp$states[SubjectID == id]); fv <- tryCatch(fit_var(v, st$RR_Interval), error = function(e) NULL); if (is.null(fv)) return(NULL)
      st[, `:=`(X_p = fv$vagal, X_s = fv$symp)]; r <- tryCatch(prcp_analyse_recording(id, st, cfg, pev), error = function(e) NULL); if (is.null(r$response)) return(NULL)
      r$response[kind != "stand-up", .(SubjectID, event, z_d_x_p, z_d_x_s, expected_p, expected_s)][, variant := v] }, mc.cores = n_cores), fill = TRUE))
    # ---- Fantasia A/B ----
    d <- load_dataset("fantasia", cfg); w <- cfg$windows$fantasia
    res$F <- cached(sprintf("F_%s", v), rbindlist(parallel::mclapply(names(d$rr), function(id) rbindlist(lapply(c("A", "B"), function(wn) { ww <- w[[paste0("stability_", wn)]]
      rr <- window_rec(d$rec_full[[id]], start_s = ww[1], duration_s = ww[2] - ww[1])$rr; rr <- rr[is.finite(rr)]; fv <- tryCatch(fit_var(v, rr), error = function(e) NULL); if (is.null(fv)) return(NULL)
      data.table(id = id, win = wn, variant = v, sd_v = log(sd(fv$vagal)), sd_s = log(sd(fv$symp)), ho = if (wn == "A") tryCatch(heldout(v, rr), error = function(e) NA_real_) else NA_real_) })), mc.cores = n_cores), fill = TRUE))
  }
  # ---- Exercise (dev: seed-21 sample; conf: outside the seed-21/22/23 samples) ----
  res$E <- cached(sprintf("E_%s_%s", phase, v), rbindlist(parallel::mclapply(EX_IDS, function(id) { st <- copy(fe$states[SubjectID == id]); rr <- st$RR_Interval
    fv <- tryCatch(fit_var(v, rr), error = function(e) NULL); if (is.null(fv)) return(NULL); st[, `:=`(X_p = fv$vagal, X_s = fv$symp)]
    ev <- exercise_define_events(st, id, fe$params[[id]], end_method, cfg); if (!is.finite(ev$t_on) || !is.finite(ev$t_end) || ev$t_on - cfg$exercise$rest_skip_s < 30) return(NULL)
    rest <- st$Time >= cfg$exercise$rest_skip_s & st$Time < ev$t_on - 5; endw <- st$Time >= ev$t_end - cfg$exercise$end_window_s & st$Time <= ev$t_end
    dp <- mean(st$X_p[endw]) - mean(st$X_p[rest]); ds <- mean(st$X_s[endw]) - mean(st$X_s[rest])
    data.table(id = id, variant = v, d_p = dp, d_s = ds, z_p = dp / sd(st$X_p[rest]), z_s = ds / sd(st$X_s[rest]),
               t50_v = t50(st$X_p, st$Time, ev$t_on, mean(st$X_p[rest]), mean(st$X_p[endw])), t50_s = t50(st$X_s, st$Time, ev$t_on, mean(st$X_s[rest]), mean(st$X_s[endw])),
               ho = tryCatch(heldout(v, rr), error = function(e) NA_real_)) }, mc.cores = n_cores), fill = TRUE))
  res }
R <- lapply(setNames(vars, vars), function(v) { log_msg("%s %s", phase, v); per_variant(v) })
allv <- unique(c(VARIANTS, sub(sprintf("^E_%s_(.*)\\.rds$", phase), "\\1", list.files(out, sprintf("^E_%s_.*\\.rds$", phase)))))
load_all <- function(pfx) rbindlist(lapply(allv, function(v) { f <- file.path(out, sprintf("%s_%s.rds", pfx, v)); if (file.exists(f)) readRDS(f) }), fill = TRUE)
ordv <- function(x) x[order(match(variant, allv))]

if (phase == "dev") {
  L <- load_all("L"); L <- L[breathing %in% c("spontaneous", "paced_0.25")]
  con <- function(a, b, day_b, lab) { x <- merge(L[cond == a], L[cond == b & day == day_b, .(subject, breathing, variant, v0 = vagal, s0 = symp)], by = c("subject", "breathing", "variant"))
    x[, .(subject, breathing, variant, contrast = lab, d_v = vagal - v0, d_s = symp - s0, d_net = (-(vagal - v0)) + (symp - s0))] }
  D <- rbind(con("atropine_high", "saline", 1, "atropine - saline"), con("propranolol", "saline", 2, "propranolol - saline"), con("double", "atropine_high", 1, "double - atropine"))
  D[, share := d_s / d_net]
  cat("\n== L. Lancaster sessions fitted as one record: sympathetic share of the net rate change and sign of the sympathetic change ==\n")
  Ls <- D[, .(n = .N, share_med = r2(median(share)), d_s_neg = sum(d_s < 0), d_net_med_bpm = round(60 * median(d_net), 1)), by = .(breathing, contrast, variant)]
  print(dcast(Ls, variant ~ breathing + contrast, value.var = c("share_med", "d_s_neg"))[ordv(data.table(variant = allv)), on = "variant"], row.names = FALSE)
  sp <- D[breathing == "spontaneous"]
  C3 <- sp[, .(atr_share = median(share[contrast == "atropine - saline"]), pro_neg = sum(d_s[contrast == "propranolol - saline"] < 0), pro_n = sum(contrast == "propranolol - saline"),
               dbl_neg = sum(d_s[contrast == "double - atropine"] < 0), dbl_n = sum(contrast == "double - atropine")), by = variant][, C3 := atr_share <= 0.25 & pro_neg >= 5 & dbl_neg >= ceiling(0.7 * dbl_n)]
  cat("\nC3 (spontaneous):\n"); print(ordv(C3)[, lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)
  TT <- load_all("T"); rec <- TT[, .(both = mean(expected_p & expected_s)), by = .(variant, SubjectID)]
  Tg <- rec[, .(prcp_both = mean(both)), by = variant]
  FA <- load_all("F"); Fg <- dcast(FA, id + variant ~ win, value.var = c("sd_v", "sd_s"))[, .(icc_v = icc(sd_v_A, sd_v_B), icc_s = icc(sd_s_A, sd_s_B)), by = variant]
  Fh <- merge(FA[win == "A", .(id, variant, ho)], FA[win == "A" & variant == "M3", .(id, ho0 = ho)], by = "id")
}
E <- load_all(sprintf("E_%s", phase)); Eg <- E[, .(n = .N, both = mean(d_p < 0 & d_s > 0), vagal_first = mean(t50_v < t50_s, na.rm = TRUE), z_p = median(z_p), z_s = median(z_s), share_s = median(d_s / (-d_p + d_s))), by = variant]
Eh <- merge(E[, .(id, variant, ho)], E[variant == "M3", .(id, ho0 = ho)], by = "id")
H <- if (phase == "dev") rbind(Eh, Fh) else Eh
Hg <- H[, { b <- boot_ci(ho - ho0); .(ho_gain = b[1], ho_lo = b[2]) }, by = variant]
G <- Reduce(function(a, b) merge(a, b, by = "variant", all = TRUE), Filter(Negate(is.null), list(Eg, Hg, if (phase == "dev") Tg, if (phase == "dev") Fg)))
cat(sprintf("\n== Guards (%s): exercise both signs / vagal first / sympathetic share of the net change; held-out gain vs M3 (nats/beat, bootstrap lower bound)%s ==\n", phase, if (phase == "dev") "; PRCP both signs; Fantasia ICC" else ""))
print(ordv(G)[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], row.names = FALSE)
m3 <- G[variant == "M3"]
G[, C4_real := both >= 0.95 & vagal_first >= 0.95 & ho_lo > -0.002 & (if (phase == "dev") prcp_both >= m3$prcp_both - 0.1 & icc_v >= m3$icc_v - 0.05 & icc_s >= m3$icc_s - 0.05 else TRUE)]
cat("\nC4 (real-data guards):\n"); print(ordv(G)[, .(variant, C4_real)], row.names = FALSE)
saveRDS(list(G = G, C3 = if (phase == "dev") C3, D = if (phase == "dev") D), file.path(out, sprintf("real_%s_summary.rds", phase)))
