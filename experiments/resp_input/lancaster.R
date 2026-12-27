# ==============================================================================
# experiments/resp_input/lancaster.R -- EXPERIMENTAL (README.md). Lancaster blockade, each 300-s protocol segment: M3, M3R, M3Rl, M3P with expired CO2 as input.
# Respiratory gain and SD ratios to the same-breathing saline segment; held-out; within-segment coupling in saline.
#   PATH=/usr/bin:$PATH Rscript experiments/resp_input/lancaster.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/resp_input/lib.R"); options(width = 220); r2 <- function(x) round(x, 2)
out <- "experiments/resp_input/_out"; protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv"))
boot_ci <- function(x, B = 2000) { x <- x[is.finite(x)]; set.seed(11); b <- replicate(B, mean(sample(x, replace = TRUE))); c(mean(x), quantile(b, c(.025, .975))) }
one <- function(i) {
  p <- protocol[i]; tk <- blockade_peaks(cfg, p$subject, p$day); tk <- tk[tk >= p$t0 & tk <= p$t1]; tb <- tk[-1]; rr <- diff(tk); ok <- rr > 0.25 & rr < 2.5; rr <- rr[ok]; tb <- tb[ok]
  if (length(rr) < 150) return(NULL); R <- read_lancaster_co2(p$subject, p$day)
  rw <- resp_window(R, min(tb) - 10, max(tb) + 5); rp <- resp_window(R, min(tb) - 10, max(tb) + 5, shift = TRUE)
  XR <- resp_design(rr, tb, rw, LAGS$M3R); XP <- resp_design(rr, tb, rp, LAGS$M3R); n <- length(rr); nh <- floor(0.7 * n); rows <- list()
  add <- function(v, f, X, ho) { if (is.null(f)) return(NULL)
    rows[[v]] <<- data.table(subject = p$subject, day = p$day, cond = p$cond, breathing = p$breathing, variant = v, n = n, LL = f$r$LL_star, tau_p = f$tau_p, tau_s = f$tau_s, lp = f$lp,
      sd_p = sd(f$r$X_p), sd_s = sd(f$r$X_s), G = if (!is.null(X)) resp_gain(f$beta[-1], LAGS$M3R, rw$f_r) else NA_real_, f_r = rw$f_r, hr = 60 / mean(rr),
      r2_input = if (!is.null(X)) var(as.numeric(X %*% f$beta[-1]) / rr) / var(1 / rr) else NA_real_, ho = ho) }
  f0 <- fit_resp(rr); add("M3", f0, NULL, heldout_resp(rr))
  f1 <- fit_resp(rr, XR); add("M3R", f1, XR, heldout_resp(rr, XR))
  lpc <- clean_anchor(rr, f1); f3 <- fit_resp(rr, XR, lp = lpc)
  fh <- fit_resp(rr[seq_len(nh)], XR[seq_len(nh), ]); lph <- if (is.null(fh)) NA else clean_anchor(rr[seq_len(nh)], fh); add("M3Rl", f3, XR, if (is.finite(lph)) heldout_resp(rr, XR, lp_fun = function(i) lph) else NA_real_)
  f4 <- fit_resp(rr, XP); add("M3P", f4, XP, heldout_resp(rr, XP))
  cp <- if (p$cond == "saline") coupling(rr, tb, rw) else c(cor_G = NA, cor_A = NA, n = 0)
  list(fits = rbindlist(rows, fill = TRUE), coup = data.table(subject = p$subject, day = p$day, cond = p$cond, breathing = p$breathing, cor_G = cp[["cor_G"]], cor_A = cp[["cor_A"]], n_win = cp[["n"]]))
}
f_res <- file.path(out, "lancaster.rds")
if (!file.exists(f_res)) { log_msg("Lancaster: %d segments", nrow(protocol)); res <- parallel::mclapply(seq_len(nrow(protocol)), function(i) tryCatch(one(i), error = function(e) { message(i, ": ", conditionMessage(e)); NULL }), mc.cores = 7)
  saveRDS(list(fits = rbindlist(lapply(res, `[[`, "fits"), fill = TRUE), coup = rbindlist(lapply(res, `[[`, "coup"), fill = TRUE)), f_res) }
Z <- readRDS(f_res); F <- Z$fits[breathing %in% c("spontaneous", "paced_0.25")]; lev <- c("M3", "M3R", "M3Rl", "M3P"); F[, variant := factor(variant, lev)]
ref <- function(cond_b, day_b) F[cond == cond_b & day == day_b, .(subject, breathing, variant, G0 = G, sp0 = sd_p, ss0 = sd_s)]
RT <- rbind(merge(F[cond %in% c("atropine_low", "atropine_high", "double") & day == 1], ref("saline", 1), by = c("subject", "breathing", "variant")),
            merge(F[cond == "propranolol" & day == 2], ref("saline", 2), by = c("subject", "breathing", "variant")))
cat("\n==== Lancaster: median ratio to the same-breathing saline segment (respiratory gain G, SD_p, SD_s) ====\n")
print(dcast(RT[, .(v = sprintf("G %s | p %.2f | s %.2f", ifelse(all(is.na(G)), "  - ", sprintf("%.2f", median(G / G0, na.rm = TRUE))), median(sd_p / sp0), median(sd_s / ss0))), by = .(variant, cond, breathing)],
  variant + breathing ~ cond, value.var = "v"), row.names = FALSE)
cat("(M3 SD ratios for reference: experiments/blockade, atropine SD_p 0.16, SD_s 0.26)\n")
b <- F[variant == "M3", .(subject, day, cond, breathing, ho0 = ho, LL0 = LL)]; FF <- merge(F, b, by = c("subject", "day", "cond", "breathing"))
cat("\nIn-sample and held-out (segments of 300 s; head 70% / tail 30%):\n")
print(FF[, { hb <- boot_ci(ho - ho0); .(n = .N, dLL_med = round(median(LL - LL0), 1), tau_p_med = r2(median(tau_p)), r2_input = r2(median(r2_input)), ho_gain = round(hb[1], 3), ho_lo = round(hb[2], 3)) }, by = variant][order(variant)], row.names = FALSE)
cat("\nBy condition, M3R share of rate variance explained by the CO2 input (median):\n"); print(F[variant == "M3R", .(r2_input = r2(median(r2_input))), by = .(cond, breathing)], row.names = FALSE)
cat("\nStage 2, saline segments: within-segment Spearman of local G and of raw amplitude A with local rate\n")
print(Z$coup[cond == "saline", .(n = .N, cor_G_med = r2(median(cor_G, na.rm = TRUE)), G_neg = r2(mean(cor_G < 0, na.rm = TRUE)), cor_A_med = r2(median(cor_A, na.rm = TRUE)), A_neg = r2(mean(cor_A < 0, na.rm = TRUE))), by = breathing], row.names = FALSE)
g <- RT[variant == "M3R" & breathing == "spontaneous", .(r = median(G / G0, na.rm = TRUE)), by = cond]
cat(sprintf("\nV5 Lancaster (M3R, spontaneous): atropine G ratio %.2f (<= 0.3), propranolol %.2f (0.7-1.4) -> %s\n", g[cond == "atropine_high", r], g[cond == "propranolol", r],
  g[cond == "atropine_high", r] <= 0.3 & g[cond == "propranolol", r] >= 0.7 & g[cond == "propranolol", r] <= 1.4))
cs <- Z$coup[cond == "saline"]; cat(sprintf("V6 Lancaster saline (median cor_G < 0 and >= 60%% negative): %s\n", median(cs$cor_G, na.rm = TRUE) < 0 & mean(cs$cor_G < 0, na.rm = TRUE) >= 0.6))
