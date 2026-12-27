# ==============================================================================
# experiments/closed_form/real.R -- EXPERIMENTAL. Real-data batteries for the closed-form split (README.md): Lancaster sessions, PRCP, exercise (dev and conf samples),
# Fantasia A/B, diagnostics. M3 and V2AT on the identical records come from experiments/xs_level/_out.
#   PATH=/usr/bin:$PATH Rscript experiments/closed_form/real.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/regimes/lib.R"); source("experiments/closed_form/lib.R")
out <- "experiments/closed_form/_out"; xo <- "experiments/xs_level/_out"; dir.create(out, showWarnings = FALSE); options(width = 220); r2 <- function(x) round(x, 2)
cached <- function(name, expr) { f <- file.path(out, paste0(name, ".rds")); if (file.exists(f)) return(readRDS(f)); v <- expr; saveRDS(v, f); v }
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }
auc <- function(x, g) { x1 <- x[g]; x0 <- x[!g]; mean(outer(x1, x0, ">") + 0.5 * outer(x1, x0, "==")) }
t50 <- function(x, t, t_on, rest_mean, end_mean) { x <- as.numeric(stats::filter(x, rep(1 / 5, 5), sides = 2)); x[is.na(x)] <- 0; half <- (rest_mean + end_mean) / 2
  k <- which(t >= t_on & sign(end_mean - rest_mean) * (x - half) >= 0)[1]; if (is.na(k)) NA_real_ else t[k] - t_on }
VV <- names(CF_VARIANTS); REF <- c("M3", "V2AT"); lev <- c(REF, VV)
ref_load <- function(pfx) rbindlist(lapply(REF, function(v) { f <- file.path(xo, sprintf("%s_%s.rds", pfx, v)); if (file.exists(f)) readRDS(f) }), fill = TRUE)
battery <- function(name, items, getter, body) cached(name, rbindlist(lapply(VV, function(v) { cal <- cf_battery(items, getter, v)
  rbindlist(parallel::mclapply(items, function(it) { d <- getter(it); if (is.null(d)) return(NULL); z <- cf_decompose(d$rr, d$tb, cal$sp$est, cal$sp$B, k_fallback = cal$k_fallback)
    r <- tryCatch(body(it, d, z), error = function(e) NULL); if (is.null(r)) return(NULL); r[, `:=`(variant = v, k = z$k, cor_B = z$cor_B, valid = z$valid)] }, mc.cores = 7), fill = TRUE) }), fill = TRUE))

# ---- L: Lancaster sessions as one record ----
log_msg("Lancaster"); protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); sess <- unique(protocol[, .(subject, day)])
getL <- function(i) { s <- sess[i]; pr <- protocol[subject == s$subject & day == s$day]; tk <- blockade_peaks(cfg, s$subject, s$day); tk <- tk[tk >= min(pr$t0) & tk <= max(pr$t1)]
  tb <- tk[-1]; rr <- diff(tk); ok <- rr > 0.25 & rr < 2.5; list(rr = rr[ok], tb = tb[ok], pr = pr) }
L <- battery("L", seq_len(nrow(sess)), getL, function(i, d, z) d$pr[, .(subject, day, cond, breathing, vagal = mean(z$vagal[d$tb >= t0 + 20 & d$tb <= t1]), symp = mean(z$symp[d$tb >= t0 + 20 & d$tb <= t1]),
  E = mean(z$E[d$tb >= t0 + 20 & d$tb <= t1]), hr = 60 / mean(d$rr[d$tb >= t0 + 20 & d$tb <= t1])), by = seq_len(nrow(d$pr))][, seq_len := NULL])
LA <- rbind(L, ref_load("L"), fill = TRUE)[breathing %in% c("spontaneous", "paced_0.25")]
con <- function(a, b, day_b, lab) { x <- merge(LA[cond == a], LA[cond == b & day == day_b, .(subject, breathing, variant, v0 = vagal, s0 = symp, E0 = E)], by = c("subject", "breathing", "variant"))
  x[, .(subject, breathing, variant, contrast = lab, d_v = vagal - v0, d_s = symp - s0, d_net = -(vagal - v0) + (symp - s0), E_ratio = E / E0)] }
D <- rbind(con("atropine_high", "saline", 1, "atropine - saline"), con("propranolol", "saline", 2, "propranolol - saline"), con("double", "atropine_high", 1, "double - atropine"))[, share := d_s / d_net]
D[, variant := factor(variant, lev)]
cat("\n==== L. Lancaster sessions as one record: median sympathetic share of the rate change; subjects with dS < 0 ====\n")
print(dcast(D[, .(v = sprintf("%.2f (%d/%d)", median(share), sum(d_s < 0), .N)), by = .(breathing, contrast, variant)], variant ~ breathing + contrast, value.var = "v"), row.names = FALSE)
cat("Envelope E relative to the reference condition (CF; median ratio): should collapse under atropine and stay under propranolol\n")
print(D[variant == "CF", .(E_ratio = r2(median(E_ratio))), by = .(breathing, contrast)], row.names = FALSE)
D2 <- D[breathing == "spontaneous", .(atr = median(share[contrast == "atropine - saline"]), pro = sum(d_s[contrast == "propranolol - saline"] < 0), pro_n = sum(contrast == "propranolol - saline"),
  dbl = sum(d_s[contrast == "double - atropine"] < 0), dbl_n = sum(contrast == "double - atropine")), by = variant][, D2 := atr <= 0.25 & pro >= 5 & dbl >= 5]
cat("D2 (spontaneous):\n"); print(D2[order(variant), lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)

# ---- T: PRCP tilts ----
log_msg("PRCP"); fp <- read_result("fit_prcp", cfg); pev <- read_prcp_events(cfg); pids <- unique(fp$index$SubjectID)
getT <- function(id) { st <- fp$states[SubjectID == id]; list(rr = st$RR_Interval, tb = st$Time) }
TT <- battery("T", pids, getT, function(id, d, z) { st <- copy(fp$states[SubjectID == id]); st[, `:=`(X_p = z$vagal, X_s = z$symp)]; r <- prcp_analyse_recording(id, st, cfg, pev)
  if (is.null(r$response)) NULL else r$response[kind != "stand-up", .(SubjectID, event, z_d_x_p, z_d_x_s, expected_p, expected_s)] })
TA <- rbind(TT, ref_load("T"), fill = TRUE); Tg <- TA[, .(both = mean(expected_p & expected_s)), by = .(variant, SubjectID)][, .(prcp_both = mean(both)), by = variant]

# ---- E: exercise, dev (seed 21) and conf (outside 21/22/23) samples ----
log_msg("exercise"); d_ex <- load_dataset("exercise", cfg); ex_ids <- names(d_ex$rr); set.seed(21); a21 <- sort(sample(ex_ids, 60)); set.seed(22); a22 <- sort(sample(setdiff(ex_ids, a21), 60))
set.seed(23); a23 <- sort(sample(setdiff(ex_ids, c(a21, a22)), 60)); fe <- read_result("fit_exercise", cfg); end_method <- exercise_settings(cfg, read_result("recovery_choice", cfg, required = FALSE))$end_method
getE <- function(id) { st <- fe$states[SubjectID == id]; list(rr = st$RR_Interval, tb = st$Time) }
bodyE <- function(id, d, z) { st <- copy(fe$states[SubjectID == id]); st[, `:=`(X_p = z$vagal, X_s = z$symp)]
  ev <- exercise_define_events(st, id, fe$params[[id]], end_method, cfg); if (!is.finite(ev$t_on) || !is.finite(ev$t_end) || ev$t_on - cfg$exercise$rest_skip_s < 30) return(NULL)
  rest <- st$Time >= cfg$exercise$rest_skip_s & st$Time < ev$t_on - 5; endw <- st$Time >= ev$t_end - cfg$exercise$end_window_s & st$Time <= ev$t_end
  dp <- mean(st$X_p[endw]) - mean(st$X_p[rest]); ds <- mean(st$X_s[endw]) - mean(st$X_s[rest])
  data.table(id = id, d_p = dp, d_s = ds, t50_v = t50(st$X_p, st$Time, ev$t_on, mean(st$X_p[rest]), mean(st$X_p[endw])), t50_s = t50(st$X_s, st$Time, ev$t_on, mean(st$X_s[rest]), mean(st$X_s[endw]))) }
Eg <- rbindlist(lapply(c("dev", "conf"), function(ph) { ids <- if (ph == "dev") a21 else sort(setdiff(ex_ids, c(a21, a22, a23)))
  EE <- rbind(battery(paste0("E_", ph), ids, getE, bodyE), ref_load(paste0("E_", ph)), fill = TRUE)
  EE[, .(sample = ph, n = .N, both = mean(d_p < 0 & d_s > 0), vagal_first = mean(t50_v < t50_s, na.rm = TRUE), share_s = median(d_s / (-d_p + d_s))), by = variant] }))

# ---- F: Fantasia A/B ----
log_msg("Fantasia"); d <- load_dataset("fantasia", cfg); w <- cfg$windows$fantasia; grp <- d$index[, .(id = SubjectID, older = Group == "older")]
items <- unlist(lapply(names(d$rr), function(id) lapply(c("A", "B"), function(wn) list(id = id, win = wn))), recursive = FALSE)
getF <- function(it) { ww <- w[[paste0("stability_", it$win)]]; rr <- window_rec(d$rec_full[[it$id]], start_s = ww[1], duration_s = ww[2] - ww[1])$rr; rr <- rr[is.finite(rr)]; list(rr = rr, tb = cumsum(rr)) }
FF <- battery("F", items, getF, function(it, dd, z) data.table(id = it$id, win = it$win, sd_v = log(sd(z$vagal)), sd_s = log(sd(z$symp))))
FA <- merge(rbind(FF, ref_load("F"), fill = TRUE), grp, by = "id")
Fg <- dcast(FA, id + variant + older ~ win, value.var = c("sd_v", "sd_s"))[, .(icc_v = icc(sd_v_A, sd_v_B), icc_s = icc(sd_s_A, sd_s_B), auc_v_young = auc(-sd_v_A, older == FALSE), auc_s_young = auc(-sd_s_A, older == FALSE)), by = variant]

cat("\n==== Guards: PRCP both signs; exercise (dev / conf) both signs, vagal first, sympathetic share; Fantasia ICC and AUC (higher SD in young) ====\n")
G <- Reduce(function(a, b) merge(a, b, by = "variant", all = TRUE), list(Tg, dcast(Eg, variant ~ sample, value.var = c("both", "vagal_first", "share_s")), Fg))
G[, variant := factor(variant, lev)]; print(G[order(variant), lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)], row.names = FALSE)
m3p <- G[variant == "M3", prcp_both]
G[, D3 := prcp_both >= m3p - 0.1 & pmin(both_dev, both_conf, vagal_first_dev, vagal_first_conf) >= 0.9 & icc_v >= 0.75]

cat("\n==== Diagnostics: share of valid records (Cor_B < 0), median Cor_B, median k ====\n")
DG <- rbind(L[, .(set = "Lancaster", variant, k, cor_B, valid)], TT[, .(set = "PRCP", variant, k, cor_B, valid)], FF[, .(set = "Fantasia", variant, k, cor_B, valid)],
  readRDS(file.path(out, "E_dev.rds"))[, .(set = "exercise dev", variant, k, cor_B, valid)], readRDS(file.path(out, "E_conf.rds"))[, .(set = "exercise conf", variant, k, cor_B, valid)])
DG <- unique(DG); print(dcast(DG[, .(v = sprintf("%.0f%% / %.2f / %.1f", 100 * mean(valid), median(cor_B), median(k))), by = .(set, variant)], set ~ variant, value.var = "v"), row.names = FALSE)
D4 <- DG[, .(valid = mean(valid)), by = .(set, variant)][, .(D4 = all(valid >= 0.8), worst = r2(min(valid))), by = variant]

cat("\n==== Criteria D2-D4 (D1 in sim.R) ====\n")
S <- Reduce(function(a, b) merge(a, b, by = "variant", all = TRUE), list(D2[, .(variant, D2)], G[, .(variant, D3)], D4)); print(S[variant %in% VV], row.names = FALSE)
saveRDS(list(D = D, D2 = D2, G = G, DG = DG, S = S), file.path(out, "real_summary.rds"))
