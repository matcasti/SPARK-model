# ==============================================================================
# experiments/anchor_adapt/real.R -- EXPERIMENTAL. R1 (test-retest, fresh Fantasia windows) and R2 (blockade) of README.md.
#   Rscript experiments/anchor_adapt/real.R   (from the repository root, after sim.R)
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/features/lib.R"); source("experiments/ordinal/lib.R"); source("experiments/anchor_adapt/lib.R")
n_cores <- max(1L, min(7L, cfg$cores)); out <- "experiments/anchor_adapt/_out"; t1 <- readRDS(file.path(out, "sim_t1.rds")); cfC <- t1$cfC; cfCA <- t1$cfCA
mO <- readRDS("experiments/ordinal/_out/models.rds")$O
anchors_all <- function(rr) { a <- anchor_variants(rr); o <- mO(as.data.table(t(ordinal_features(rr))))
  c(W = log(a$W), AW = log(a$AW), O = o, C = sum(cfC * c(1, log(a$W), o)), C_AW = sum(cfCA * c(1, log(a$AW), o)), f_r = a$f_r) }
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }

# ---- R1: fresh Fantasia windows J (0-600), G (1800-2400), H (2400-3000), I (3000-3600) -------------------------------------------------------------------
d <- load_dataset("fantasia", cfg); WINS <- list(J = 0, G = 1800, H = 2400, I = 3000)
fj <- function(id) rbindlist(lapply(names(WINS), function(w) { rr <- window_rec(d$rec_full[[id]], start_s = WINS[[w]], duration_s = 600)$rr; a <- anchors_all(rr)
  data.table(subject = id, win = w, anchor = names(a)[1:5], ln_l = a[1:5], f_r = a[["f_r"]]) }))
X <- rbindlist(drop_failed(map_recordings(names(d$rr), fj, n_cores), "window")); saveRDS(X, file.path(out, "real_retest.rds"))
single <- dcast(X[win %in% c("G", "H")], subject + anchor ~ win, value.var = "ln_l")
pooled <- dcast(X[, .(m = mean(ln_l)), by = .(subject, anchor, pair = ifelse(win %in% c("J", "G"), "P1", "P2"))], subject + anchor ~ pair, value.var = "m")
cat("\n== R1: test-retest of ln lambda, Fantasia (40 subjects; fresh windows) ==\n")
print(merge(single[, .(ICC_single = round(icc(G, H), 2), wsd_single = round(sqrt(mean((G - H)^2) / 2), 2), median_lambda = round(exp(median(c(G, H))), 2)), by = anchor],
            pooled[, .(ICC_pooled = round(icc(P1, P2), 2), wsd_pooled = round(sqrt(mean((P1 - P2)^2) / 2), 2)), by = anchor], by = "anchor"), row.names = FALSE)
cat("f_r (Hz), median [IQR]:", round(median(X$f_r), 3), "[", round(quantile(X$f_r, .25), 3), "-", round(quantile(X$f_r, .75), 3), "]; share below 0.15 Hz:", round(mean(X$f_r < 0.15), 2), "\n")

# ---- R2: blockade -------------------------------------------------------------------------------------------------------------------------------------------
protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); st <- cfg$blockade; AN <- c("W", "AW", "O", "C", "C_AW")
seg <- function(j) { g <- protocol[j]; tk <- blockade_peaks(cfg, g$subject, g$day); k <- tk >= g$t0 + st$trim_s & tk <= g$t1; rr <- diff(tk[k])
  if (length(rr) < st$min_beats || mean(rr > 0.25 & rr < 2.5) < 0.97) return(NULL); rr <- rr[rr > 0.25 & rr < 2.5]; ser <- prepare_series(rr); a <- anchors_all(rr)
  rbindlist(lapply(AN, function(nm) { fit <- fit_with_anchor(ser, exp(a[[nm]])); if (!isTRUE(fit$ok)) return(NULL); lp <- fit$par$lp
    data.table(anchor = nm, subject = g$subject, day = g$day, cond = g$cond, breathing = g$breathing, f_r = a[["f_r"]], n = length(rr), hr = 60 / mean(rr), sd_rr_ms = 1000 * sd(rr),
               tau_p = fit$tau_p, tau_s = fit$tau_s, lambda_P = lp, SD_p = sqrt(lp * fit$sig2), SD_s = sqrt(fit$sig2)) })) }
B <- rbindlist(drop_failed(map_recordings(seq_len(nrow(protocol)), seg, n_cores), "segment")); saveRDS(B, file.path(out, "real_blockade.rds"))
cat("\n== R2: lambda by condition (median; spontaneous) ==\n"); print(dcast(B[breathing == "spontaneous", .(l = round(median(lambda_P), 2)), by = .(anchor, cond)], cond ~ anchor, value.var = "l"), row.names = FALSE)
cat("\nPaced 0.1 Hz session (lambda by anchor; f_r):\n"); print(dcast(B[breathing == "paced_0.1", .(cond, anchor, l = round(lambda_P, 2), f_r = round(f_r, 3))], cond + f_r ~ anchor, value.var = "l"), row.names = FALSE)
cat("f_r in paced 0.25 Hz segments: median", round(median(B[breathing == "paced_0.25" & anchor == "W", f_r]), 3), "\n")
for (a in AN) { s <- blockade_ratio_summary(blockade_ratios(B[anchor == a]), st); cat("\n--", a, "--\n")
  print(s[cond != "double", .(breathing, cond, n, SD_p = sprintf("%.2f [%.2f, %.2f]", SD_p, SD_p_lo, SD_p_hi), SD_s = sprintf("%.2f [%.2f, %.2f]", SD_s, SD_s_lo, SD_s_hi))], row.names = FALSE) }
