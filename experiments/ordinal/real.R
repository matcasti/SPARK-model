# ==============================================================================
# experiments/ordinal/real.R -- EXPERIMENTAL. R1 (blockade), R2 (test-retest, Fantasia A/B) and R3 (ordinal irreversibility) of README.md.
#   Rscript experiments/ordinal/real.R     (from the repository root, after sim.R: needs _out/models.rds and _out/sim_features.rds)
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/features/lib.R"); source("experiments/ordinal/lib.R")
n_cores <- max(1L, min(7L, cfg$cores)); out <- "experiments/ordinal/_out"; models <- readRDS(file.path(out, "models.rds"))
feat_row <- function(rr) { ser <- prepare_series(rr); f <- add_scale_free(as.data.table(t(all_features(rr, ser$priors)))); list(F = cbind(f, as.data.table(t(ordinal_features(rr)))), ser = ser) }
ANCH <- c("wavelet", "EGfF", "O", "OEGfF")
anchors_of <- function(F) c(wavelet = exp(F$S_anchor), vapply(models[c("EGfF", "O", "OEGfF")], function(f) exp(f(F)), numeric(1)))

# ---- R1: blockade ------------------------------------------------------------------------------------------------------------------------------------------
protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); st <- cfg$blockade
seg_job <- function(j) { g <- protocol[j]; tk <- blockade_peaks(cfg, g$subject, g$day); k <- tk >= g$t0 + st$trim_s & tk <= g$t1; rr <- diff(tk[k])
  if (length(rr) < st$min_beats || mean(rr > 0.25 & rr < 2.5) < 0.97) return(NULL); rr <- rr[rr > 0.25 & rr < 2.5]; fr <- feat_row(rr); a <- anchors_of(fr$F)
  rbindlist(lapply(names(a), function(nm) { fit <- fit_with_anchor(fr$ser, a[[nm]]); if (!isTRUE(fit$ok)) return(NULL); lp <- fit$par$lp
    data.table(anchor = nm, subject = g$subject, day = g$day, cond = g$cond, breathing = g$breathing, n = length(rr), hr = 60 / mean(rr), sd_rr_ms = 1000 * sd(rr),
               tau_p = fit$tau_p, tau_s = fit$tau_s, lambda_P = lp, SD_p = sqrt(lp * fit$sig2), SD_s = sqrt(fit$sig2)) })) }
log_msg("R1: blockade, %d segments x %d anchors", nrow(protocol), length(ANCH))
B <- rbindlist(drop_failed(map_recordings(seq_len(nrow(protocol)), seg_job, n_cores), "segment")); saveRDS(B, file.path(out, "real_blockade.rds"))
cat("\n== R1: anchor lambda_P by condition (median, spontaneous breathing) ==\n")
print(dcast(B[breathing == "spontaneous", .(l = round(median(lambda_P), 2)), by = .(anchor, cond)], cond ~ anchor, value.var = "l"), row.names = FALSE)
cat("\n== R1: ratio to saline (geometric mean [95% CI]); criterion: atropine SD_p < 0.3, SD_s towards 1, propranolol SD_p not raised ==\n")
for (a in ANCH) { s <- blockade_ratio_summary(blockade_ratios(B[anchor == a]), st); cat("\n--", a, "--\n")
  print(s[, .(breathing, cond, n, SD_p = sprintf("%.2f [%.2f, %.2f]", SD_p, SD_p_lo, SD_p_hi), SD_s = sprintf("%.2f [%.2f, %.2f]", SD_s, SD_s_lo, SD_s_hi))], row.names = FALSE) }

# ---- R2: test-retest of ln lambda between Fantasia windows A and B -----------------------------------------------------------------------------------------
d <- load_dataset("fantasia", cfg)
fj <- function(id) rbindlist(lapply(list(A = c(600, 1200), B = c(1200, 1800)), function(w) { rr <- window_rec(d$rec_full[[id]], start_s = w[1], duration_s = 600)$rr
  a <- anchors_of(feat_row(rr)$F); data.table(id = id, win = w[1], anchor = names(a), ln_l = log(a)) }))
R2 <- rbindlist(drop_failed(map_recordings(names(d$rr), fj, n_cores), "window")); saveRDS(R2, file.path(out, "real_retest.rds"))
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }
W <- dcast(R2, id + anchor ~ win, value.var = "ln_l"); setnames(W, c("600", "1200"), c("A", "B"))
cat("\n== R2: Fantasia, ln lambda in windows A and B ==\n")
print(W[, .(n = .N, ICC = round(icc(A, B), 2), median_lambda = round(exp(median(c(A, B))), 2), within_sd = round(sqrt(mean((A - B)^2) / 2), 2)), by = anchor], row.names = FALSE)

# ---- R3: ordinal irreversibility of the analysis windows against the 1000 model simulations ---------------------------------------------------------------
D <- readRDS(file.path(out, "sim_features.rds")); irr <- c("O_irr_d1", "O_irr_d2", "O_asym_d1", "O_asym_d2")
lim <- lapply(irr, function(c) quantile(D[[c]], c(0.025, 0.975), na.rm = TRUE)); names(lim) <- irr
rec <- rbindlist(lapply(c("fantasia", "prcp", "exercise"), function(ds) { st2 <- readRDS(sprintf("results/fit_%s.rds", ds))$states
  rbindlist(lapply(unique(st2$SubjectID), function(id) data.table(dataset = ds, id = id, t(ordinal_features(st2[SubjectID == id, RR_Interval])[irr])))) }))
saveRDS(rec, file.path(out, "real_irreversibility.rds"))
cat("\n== R3: share of real windows outside the 95% range of the model simulations ==\n")
print(rec[, c(list(n = .N), lapply(setNames(irr, irr), function(c) round(mean(get(c) < lim[[c]][1] | get(c) > lim[[c]][2], na.rm = TRUE), 2)),
             list(median_asym_d1 = round(median(O_asym_d1), 3))), by = dataset], row.names = FALSE)
cat("Simulation 95% ranges:\n"); print(sapply(lim, round, 3))
