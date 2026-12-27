# ==============================================================================
# experiments/ordinal_noise/diag.R -- EXPERIMENTAL. A1-A3 of README.md; saves the O features of every real segment for real.R.
#   Rscript experiments/ordinal_noise/diag.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/features/lib.R"); source("experiments/ordinal/lib.R"); source("experiments/anchor_adapt/lib.R")
n_cores <- max(1L, min(7L, cfg$cores)); out <- "experiments/ordinal_noise/_out"; dir.create(out, showWarnings = FALSE); mO <- readRDS("experiments/ordinal/_out/models.rds")$O
seg_row <- function(rr) { if (length(rr) < 100) return(NULL); f <- as.data.table(t(ordinal_features(rr))); cbind(data.table(hr = 60 / mean(rr), lnW = log(anchor_variants(rr)$W), lnO = mO(f)), f) }

# ---- A1: tilt windows (PRCP) ---------------------------------------------------------------------------------------------------------------------------
st <- readRDS("results/fit_prcp.rds")$states; tl <- readRDS("results/prcp.rds")$tilts[analysed == TRUE]
a1 <- function(j) { e <- tl[j]; s <- st[SubjectID == e$SubjectID]; win <- function(a, b) s[Time >= a & Time <= b, RR_Interval]
  w <- list(base = win(e$t_base_from, e$t_onset), tilt = win(e$t_onset + 30, e$t_tilt_end), rec = win(e$t_tilt_end + 30, e$t_rec_to))
  rbindlist(lapply(names(w), function(k) { r <- seg_row(w[[k]]); if (is.null(r)) NULL else cbind(data.table(id = e$SubjectID, event = e$event, kind = e$kind, phase = k), r) })) }
A1 <- rbindlist(drop_failed(map_recordings(seq_len(nrow(tl)), a1, n_cores), "tilt"), fill = TRUE); saveRDS(A1, file.path(out, "tilt_segments.rds"))

# ---- A2/A3: consecutive 5-min segments of the Fantasia recordings ------------------------------------------------------------------------------------------
d <- load_dataset("fantasia", cfg)
a2 <- function(id) { rf <- d$rec_full[[id]]; T <- max(rf$time); rbindlist(lapply(seq(0, T - 300, by = 300), function(t0) { r <- seg_row(window_rec(rf, start_s = t0, duration_s = 300)$rr)
  if (is.null(r)) NULL else cbind(data.table(id = id, seg = t0 / 300), r) })) }
A2 <- rbindlist(drop_failed(map_recordings(names(d$rr), a2, n_cores), "recording"), fill = TRUE); saveRDS(A2, file.path(out, "fantasia_segments.rds"))

# ---- blockade segments (features only; for real.R) ----------------------------------------------------------------------------------------------------------
protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); bs <- cfg$blockade
bk <- function(j) { g <- protocol[j]; tk <- blockade_peaks(cfg, g$subject, g$day); k <- tk >= g$t0 + bs$trim_s & tk <= g$t1; rr <- diff(tk[k]); rr <- rr[rr > 0.25 & rr < 2.5]
  r <- seg_row(rr); if (is.null(r)) NULL else cbind(g[, .(subject, day, cond, breathing)], r) }
BK <- rbindlist(drop_failed(map_recordings(seq_len(nrow(protocol)), bk, n_cores), "segment"), fill = TRUE); saveRDS(BK, file.path(out, "blockade_segments.rds"))

# ---- reports --------------------------------------------------------------------------------------------------------------------------------------------------
tilt_score <- function(A, col) { w <- dcast(A, id + event + kind ~ phase, value.var = col)
  w[, .(n = .N, falls_in_tilt = round(mean(tilt < base, na.rm = TRUE), 2), median_d_tilt = round(median(tilt - base, na.rm = TRUE), 2),
        comes_back = round(mean(rec > tilt, na.rm = TRUE), 2), hr_up = NA)] }
cat("\n== A1: tilt (PRCP maneuvers) ==\n"); print(rbind(cbind(anchor = "W", tilt_score(A1, "lnW")), cbind(anchor = "O", tilt_score(A1, "lnO")),
  cbind(anchor = "heart rate (for reference: up = rises)", tilt_score(A1[, lnHR := -hr], "lnHR"))), row.names = FALSE)
cat("by kind (O):\n"); print(dcast(A1, id + event + kind ~ phase, value.var = "lnO")[, .(n = .N, falls = round(mean(tilt < base, na.rm = TRUE), 2)), by = kind], row.names = FALSE)
vario <- function(A, col, lags = c(1, 2, 4, 8, 16)) vapply(lags, function(L) { x <- A[, .(d = { v <- get(col); s <- seg; m <- match(s + L, s); v[m] - v }), by = id]$d; sqrt(mean(x^2, na.rm = TRUE) / 2) }, numeric(1))
cat("\n== A2: variogram of ln lambda (RMS within-subject difference / sqrt 2) at lags of 5, 10, 20, 40, 80 min ==\n")
print(rbindlist(lapply(c(W = "lnW", O = "lnO"), function(c) as.list(setNames(round(vario(A2, c), 2), paste0(c(5, 10, 20, 40, 80), "min")))), idcol = "anchor"), row.names = FALSE)
A2c <- copy(A2)[, `:=`(dO = lnO - mean(lnO), dW = lnW - mean(lnW), dhr = hr - mean(hr), dasym = O_asym_d1 - mean(O_asym_d1), dirr = O_irr_d1 - mean(O_irr_d1)), by = id]
pc <- function(y, x, z) { ry <- resid(lm(y ~ z)); rx <- resid(lm(x ~ z)); cor(ry, rx) }
cat("\n== A3: within-subject correlates of the drift (5-min segments) ==\n")
print(rbindlist(lapply(c(O = "dO", W = "dW"), function(c) { y <- A2c[[c]]; data.table(r_hr = round(cor(y, A2c$dhr), 2), r_asym = round(cor(y, A2c$dasym), 2), r_irr = round(cor(y, A2c$dirr), 2),
  partial_hr_given_asym = round(pc(y, A2c$dhr, A2c$dasym), 2), partial_asym_given_hr = round(pc(y, A2c$dasym, A2c$dhr), 2)) }), idcol = "anchor"), row.names = FALSE)
cat("segments:", nrow(A2), "| per subject median:", median(A2[, .N, by = id]$N), "\n")
