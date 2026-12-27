# ==============================================================================
# experiments/saipai/sim.R -- EXPERIMENTAL. Batteries S1 (neutral generator, not M3) and S2 (M3's own kinetics + oscillator) (README.md).
#   Rscript experiments/saipai/sim.R [N per scenario = 40]
# ==============================================================================
args <- commandArgs(TRUE); N <- if (length(args)) as.integer(args[1]) else 40L
source("analysis/00_setup.R"); source("experiments/regimes/lib.R"); source("experiments/saipai/lib.R")
out <- "experiments/saipai/_out"; dir.create(out, showWarnings = FALSE); n_cores <- max(1L, min(7L, cfg$cores)); options(width = 200)

# ---- S1: neutral generator ---------------------------------------------------------------------------------------------------------------------------------
lp1 <- function(u, fc, h) { a <- exp(-2 * pi * fc * h); as.numeric(stats::filter((1 - a) * u, a, method = "recursive", init = u[1])) }
delay <- function(x, s, h) { k <- round(s / h); c(rep(x[1], k), head(x, length(x) - k)) }
S1_SCEN <- list(rest = c(v = 0, s = 0), tilt = c(v = -0.4, s = 0.6), vagal_only = c(v = -0.4, s = 0), symp_only = c(v = 0, s = 0.6), exercise = c(v = -0.6, s = 1.0))
gen_neutral <- function(scen, seed, dur = 600, t_c = 300, h = 0.05) {
  set.seed(seed); burn <- 300; n <- round((dur + burn) / h); t <- (0:(n - 1)) * h - burn
  noise <- function(fc, cv) { w <- rnorm(n); z <- lp1(lp1(w, fc, h), fc, h); z <- z - mean(z); cv * z / sd(z) }
  st <- S1_SCEN[[scen]]
  ramp <- if (scen == "exercise") NULL else 1 / (1 + exp(-(t - t_c) / (20 / 4.4)))
  step_v <- if (scen == "exercise") st[["v"]] * pmax(0, 1 - exp(-(t - t_c) / 10)) else st[["v"]] * ramp
  step_s <- if (scen == "exercise") st[["s"]] * pmax(0, 1 - exp(-(t - t_c) / 60)) else st[["s"]] * ramp
  v <- 1 + step_v + noise(0.03, 0.10); s <- 1 + step_s + noise(0.01, 0.10) + 0.08 * sin(2 * pi * runif(1, 0.08, 0.12) * t + runif(1, 0, 2 * pi))
  f_r <- runif(1, 0.2, 0.33); a_r <- runif(1, 0.1, 0.3); f_v <- runif(1, 0.15, 0.40); f_s <- runif(1, 0.015, 0.03)
  Gv <- runif(1, 25, 40); Gs <- runif(1, 5, 15); HRi <- runif(1, 95, 110)
  Tv <- function(u) delay(lp1(u, f_v, h), 0.3, h); Ts <- function(u) delay(lp1(lp1(u, f_s, h), f_s, h), 2, h)
  hr <- HRi - Gv * Tv(v * (1 + a_r * sin(2 * pi * f_r * t + runif(1, 0, 2 * pi)))) + Gs * Ts(s)
  cv <- Gv * Tv(v); cs <- Gs * Ts(s)
  keep <- t >= 0; t <- t[keep]; hr <- hr[keep]; cv <- cv[keep]; cs <- cs[keep]
  phase <- cumsum(hr / 60 * h); thr <- cumsum(1 + rnorm(ceiling(max(phase)) + 5, 0, 0.01)); thr <- thr[thr < max(phase)]
  tb <- approx(phase, t, xout = thr)$y; tb <- tb[is.finite(tb)]
  list(rr = diff(tb), tb = tb[-1], vagal = approx(t, cv, xout = tb[-1])$y, symp = approx(t, cs, xout = tb[-1])$y, hr_range = range(hr))
}

# ---- Scoring -------------------------------------------------------------------------------------------------------------------------------------------------
score_record <- function(R, tb_abs, tru_v, tru_s, from, to, t_c = NULL) {
  rbindlist(lapply(names(R), function(m) { d <- R[[m]]; ta <- tb_abs
    vb <- bin_mean(ta, d$vagal, from, to); sb <- bin_mean(ta, d$symp, from, to); tv <- bin_mean(ta, tru_v, from, to); ts <- bin_mean(ta, tru_s, from, to)
    cc <- function(a, b) suppressWarnings(cor(a, b, use = "complete.obs"))
    row <- data.table(method = m, r_vag = cc(vb, tv), r_sym = cc(sb, ts), leak_sym_on_vag = cc(sb, tv), leak_vag_on_sym = cc(vb, ts))
    if (!is.null(t_c)) { mid <- head(seq(from, to, by = 10), -1) + 5; pre <- mid < t_c; post <- mid >= t_c + 60
      z <- function(x) (mean(x[post], na.rm = TRUE) - mean(x[pre], na.rm = TRUE)) / sd(x[pre], na.rm = TRUE)
      row[, `:=`(z_vag = z(vb), z_sym = z(sb))] }
    row }), fill = TRUE)
}
m3_states <- function(rr) { ser <- prepare_series(rr); fit <- tryCatch(fit_variant(ser, model_spec("M3")), error = function(e) NULL)
  if (is.null(fit) || !isTRUE(fit$ok) || length(fit$X_p) != length(ser$dy)) return(NULL); list(rr = ser$dy, xp = fit$X_p, xs = fit$X_s) }

job_s1 <- function(j) { g <- gen_neutral(j$scen, j$seed); m <- m3_states(g$rr); if (is.null(m) || length(m$rr) != length(g$rr)) return(NULL)
  R <- readouts(m$rr, m$xp, m$xs); score_record(R, g$tb, g$vagal, g$symp, 100, 600, t_c = 300)[, `:=`(battery = "S1", scen = j$scen, sim = j$sim)] }
job_s2 <- function(j) { osc <- if (j$scen == "rest") NULL else list(alpha = 0.2, f_hz = 0.25, lo = 0.3); gen <- if (j$scen == "rsa") "rest" else j$scen
  z <- sim_regime(gen, j$seed, dur = 600, osc = osc); s <- z$s; m <- m3_states(s$rr); if (is.null(m) || length(m$rr) != length(s$rr)) return(NULL)
  tb <- cumsum(m$rr); R <- readouts(m$rr, m$xp, m$xs); score_record(R, tb, s$x_p + s$z1, s$x_s, 100, floor(max(tb) / 10) * 10)[, `:=`(battery = "S2", scen = j$scen, sim = j$sim)] }

f <- file.path(out, "sim.rds")
if (!file.exists(f)) {
  J1 <- unlist(lapply(names(S1_SCEN), function(sc) lapply(seq_len(N), function(i) list(scen = sc, sim = i, seed = id_seed(paste("saipai S1", sc, i), cfg$seed)))), recursive = FALSE)
  J2 <- unlist(lapply(c("rest", "rsa", "regime", "exercise", "two"), function(sc) lapply(seq_len(N), function(i) list(scen = sc, sim = i, seed = id_seed(paste("saipai S2", sc, i), cfg$seed)))), recursive = FALSE)
  log_msg("S1: %d records, S2: %d records", length(J1), length(J2))
  r1 <- parallel::mclapply(J1, function(j) tryCatch(job_s1(j), error = function(e) NULL), mc.cores = n_cores)
  r2 <- parallel::mclapply(J2, function(j) tryCatch(job_s2(j), error = function(e) NULL), mc.cores = n_cores)
  log_msg("Failed: S1 %d, S2 %d", sum(vapply(r1, is.null, TRUE)), sum(vapply(r2, is.null, TRUE)))
  S <- rbindlist(c(r1, r2), fill = TRUE); saveRDS(S, f) } else S <- readRDS(f)

r2 <- function(x) round(x, 2)
cat("\n== S1 neutral generator: median per scenario (r = Pearson with the truth, 10-s bins; z = step / pre-change SD) ==\n")
print(S[battery == "S1", .(n = .N, r_vag = r2(median(r_vag, na.rm = TRUE)), r_sym = r2(median(r_sym, na.rm = TRUE)), leak_sym_on_vag = r2(median(leak_sym_on_vag, na.rm = TRUE)),
                           leak_vag_on_sym = r2(median(leak_vag_on_sym, na.rm = TRUE)), z_vag = r2(median(z_vag, na.rm = TRUE)), z_sym = r2(median(z_sym, na.rm = TRUE))), by = .(scen, method)][order(scen, method)], row.names = FALSE)
cat("\n== S1 step detection: share with expected sign and |z| >= 1; false change |z| >= 1 in the unchanged branch ==\n")
X <- S[battery == "S1"]; X[, `:=`(ok_v = z_vag <= -1, ok_s = z_sym >= 1, fc_v = abs(z_vag) >= 1, fc_s = abs(z_sym) >= 1)]
print(rbind(X[scen %in% c("tilt", "exercise"), .(what = "vagal down, symp up", share = r2(mean(ok_v & ok_s, na.rm = TRUE))), by = .(scen, method)],
            X[scen == "vagal_only", .(what = "vagal down / false symp", share = sprintf("%.2f / %.2f", mean(ok_v, na.rm = TRUE), mean(fc_s, na.rm = TRUE))), by = .(scen, method)],
            X[scen == "symp_only", .(what = "symp up / false vagal", share = sprintf("%.2f / %.2f", mean(ok_s, na.rm = TRUE), mean(fc_v, na.rm = TRUE))), by = .(scen, method)],
            X[scen == "rest", .(what = "false change vagal / symp", share = sprintf("%.2f / %.2f", mean(fc_v, na.rm = TRUE), mean(fc_s, na.rm = TRUE))), by = .(scen, method)], fill = TRUE)[order(scen, method)], row.names = FALSE)

# ---- Primary endpoints P1 / P2: paired differences M3 - SAI/PAI (best formulation per endpoint) -----------------------------------------------------------------
paired <- function(D, col, scen_set, better_high = TRUE) { W <- dcast(D[scen %in% scen_set], scen + sim ~ method, value.var = col)
  res <- lapply(c("SP-F1", "SP-F2"), function(sp) { d <- W$M3 - W[[sp]]; if (!better_high) d <- -d; ci <- boot_ci(d); data.table(vs = sp, median_diff = ci[1], lo = ci[2], hi = ci[3], M3 = median(W$M3, na.rm = TRUE), SP = median(W[[sp]], na.rm = TRUE)) })
  rbindlist(res) }
s1 <- S[battery == "S1"]
cat("\n== P1 tracking (difference M3 - SAI/PAI, positive = M3 better; median and bootstrap 95% CI over records) ==\n")
print(rbind(paired(s1, "r_vag", c("tilt", "vagal_only", "exercise"))[, endpoint := "vagal r"], paired(s1, "r_sym", c("tilt", "symp_only", "exercise"))[, endpoint := "sympathetic r"])[, lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)
cat("\n== P2 leakage (|r| of the other branch's readout; difference SAI/PAI - M3 in |r|, positive = M3 better) ==\n")
s1[, `:=`(a_sv = abs(leak_sym_on_vag), a_vs = abs(leak_vag_on_sym))]
print(rbind(paired(s1, "a_sv", "vagal_only", better_high = FALSE)[, endpoint := "|r(symp readout, vagal truth)| in vagal-only"], paired(s1, "a_vs", "symp_only", better_high = FALSE)[, endpoint := "|r(vagal readout, symp truth)| in symp-only"])[, lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)

cat("\n== S2 home generator (M3 kinetics + oscillator): median r ==\n")
print(S[battery == "S2", .(n = .N, r_vag = r2(median(r_vag, na.rm = TRUE)), r_sym = r2(median(r_sym, na.rm = TRUE))), by = .(scen, method)][order(scen, method)], row.names = FALSE)
