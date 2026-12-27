# ==============================================================================
# experiments/xs_level/sim.R -- EXPERIMENTAL. S1 (neutral generator) and S2 (home generator) for every variant (README.md).
#   PATH=/usr/bin:$PATH Rscript experiments/xs_level/sim.R dev|conf [variants, comma-separated; default all]
# Results are cached per phase and variant, so post-hoc variants can be added without refitting the others.
# ==============================================================================
args <- commandArgs(TRUE); phase <- if (length(args)) args[1] else "dev"
source("analysis/00_setup.R"); source("experiments/regimes/lib.R"); source("experiments/xs_level/lib.R")
vars <- if (length(args) > 1) strsplit(args[2], ",")[[1]] else VARIANTS
out <- "experiments/xs_level/_out"; n_cores <- max(1L, min(7L, cfg$cores)); options(width = 220); r2 <- function(x) round(x, 2)
N1 <- if (phase == "dev") 30L else 40L; N2 <- if (phase == "dev") 20L else 0L

recs <- function() {
  J1 <- unlist(lapply(names(S1_SCEN), function(sc) lapply(seq_len(N1), function(i) list(b = "S1", scen = sc, sim = i, seed = id_seed(paste("xslev", phase, sc, i), cfg$seed)))), recursive = FALSE)
  J2 <- if (N2 > 0) unlist(lapply(c("rest", "rsa", "regime", "exercise", "two"), function(sc) lapply(seq_len(N2), function(i) list(b = "S2", scen = sc, sim = i, seed = id_seed(paste("xslev S2", phase, sc, i), cfg$seed)))), recursive = FALSE) else list()
  c(J1, J2) }
make_data <- function(j) {
  if (j$b == "S1") { g <- gen_neutral(j$scen, j$seed); return(list(rr = g$rr, tb = g$tb, tv = g$vagal, ts = g$symp, to = 600, tc = 300)) }
  osc <- if (j$scen == "rest") NULL else list(alpha = 0.2, f_hz = 0.25, lo = 0.3); z <- sim_regime(if (j$scen == "rsa") "rest" else j$scen, j$seed, dur = 600, osc = osc); s <- z$s
  tb <- cumsum(s$rr); list(rr = s$rr, tb = tb, tv = s$x_p + s$z1, ts = s$x_s, to = floor(max(tb) / 10) * 10, tc = NULL) }
J <- recs()
for (v in vars) { f <- file.path(out, sprintf("sim_%s_%s.rds", phase, v)); if (file.exists(f)) next
  log_msg("%s %s: %d records", phase, v, length(J))
  R <- rbindlist(parallel::mclapply(J, function(j) { d <- make_data(j); fv <- tryCatch(fit_var(v, d$rr), error = function(e) NULL); if (is.null(fv)) return(NULL)
    score_s(fv, d$tb, d$tv, d$ts, 100, d$to, d$tc)[, `:=`(b = j$b, scen = j$scen, sim = j$sim, variant = v, tau_p = 1 / fv$p$kp, tau_s = 1 / fv$p$ks, rho = fv$p$rho, tau_v = 1 / fv$p$kv, q = fv$p$q)] }, mc.cores = n_cores), fill = TRUE)
  saveRDS(R, f) }
S <- rbindlist(lapply(list.files(out, sprintf("^sim_%s_.*\\.rds$", phase), full.names = TRUE), readRDS), fill = TRUE)
lev <- unique(c(VARIANTS, sort(setdiff(unique(S$variant), VARIANTS)))); S[, variant := factor(variant, lev)]

cat(sprintf("\n== S1 (%s): median per scenario ==\n", phase))
print(dcast(S[b == "S1", .(v = sprintf("%.2f/%.2f", median(r_vag, na.rm = TRUE), median(r_sym, na.rm = TRUE))), by = .(scen, variant)], variant ~ scen, value.var = "v"), row.names = FALSE)
cat("(cells: median r vagal / r sympathetic)\n")
X <- S[b == "S1"]
crit <- X[, .(
  n = .N,
  vo_false_symp = mean(abs(z_sym[scen == "vagal_only"]) >= 1, na.rm = TRUE), vo_leak = median(abs(leak_sym_on_vag[scen == "vagal_only"]), na.rm = TRUE),
  vo_vag_detect = mean(z_vag[scen == "vagal_only"] <= -1, na.rm = TRUE),
  so_symp_detect = mean(z_sym[scen == "symp_only"] >= 1, na.rm = TRUE), so_false_vag = mean(abs(z_vag[scen == "symp_only"]) >= 1, na.rm = TRUE),
  so_leak = median(abs(leak_vag_on_sym[scen == "symp_only"]), na.rm = TRUE),
  tilt_rv = median(r_vag[scen == "tilt"], na.rm = TRUE), tilt_rs = median(r_sym[scen == "tilt"], na.rm = TRUE), ex_rv = median(r_vag[scen == "exercise"], na.rm = TRUE), ex_rs = median(r_sym[scen == "exercise"], na.rm = TRUE),
  rest_false_s = mean(abs(z_sym[scen == "rest"]) >= 1, na.rm = TRUE), both_tilt = mean((z_vag <= -1 & z_sym >= 1)[scen == "tilt"], na.rm = TRUE), both_ex = mean((z_vag <= -1 & z_sym >= 1)[scen == "exercise"], na.rm = TRUE)), by = variant]
cat(sprintf("\n== S1 (%s): criteria inputs ==\n", phase)); print(crit[order(variant), lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)
m3 <- crit[variant == "M3"]
crit[, `:=`(C1 = vo_false_symp <= 0.5 & vo_leak <= 0.5, C2 = so_symp_detect >= 0.9 & so_false_vag <= m3$so_false_vag + 0.10 & pmin(tilt_rv - m3$tilt_rv, tilt_rs - m3$tilt_rs, ex_rv - m3$ex_rv, ex_rs - m3$ex_rs) >= -0.05)]
cat("\nC1 (leak) and C2 (no reverse leak, tracking kept):\n"); print(crit[order(variant), .(variant, C1, C2)], row.names = FALSE)
cat("\nParameters (median): \n"); print(X[, .(tau_p = r2(median(tau_p)), tau_s = round(median(tau_s)), rho = r2(median(rho)), tau_v = round(median(tau_v)), q = signif(median(q), 2)), by = variant][order(variant)], row.names = FALSE)
if (N2 > 0) { cat(sprintf("\n== S2 (%s): median r vagal / sympathetic ==\n", phase))
  print(dcast(S[b == "S2", .(v = sprintf("%.2f/%.2f", median(r_vag, na.rm = TRUE), median(r_sym, na.rm = TRUE))), by = .(scen, variant)], variant ~ scen, value.var = "v"), row.names = FALSE)
  g <- S[b == "S2", .(rv = median(r_vag, na.rm = TRUE), rs = median(r_sym, na.rm = TRUE)), by = .(scen, variant)]; g <- merge(g, g[variant == "M3", .(scen, rv0 = rv, rs0 = rs)], by = "scen")
  cat("C4a (S2 tracking >= M3 - 0.05 in every scenario):\n"); print(g[, .(C4a = all(rv >= rv0 - 0.05 & rs >= rs0 - 0.05), worst = r2(min(rv - rv0, rs - rs0))), by = variant][order(variant)], row.names = FALSE) }
X[, `:=`(share = d_sym / (-d_vag + d_sym), share_true = d_ts / (-d_tv + d_ts))]
cat("\n== Post hoc: share of the sustained change attributed to x_s, median (true share in brackets) ==\n")
print(dcast(X[scen != "rest", .(v = sprintf("%.2f [%.2f]", median(share, na.rm = TRUE), median(share_true, na.rm = TRUE))), by = .(scen, variant)], variant ~ scen, value.var = "v"), row.names = FALSE)
cat("Median |share error| (estimated - true):\n")
print(dcast(X[scen != "rest", .(e = round(median(abs(share - share_true), na.rm = TRUE), 2)), by = .(scen, variant)], variant ~ scen, value.var = "e"), row.names = FALSE)
saveRDS(crit, file.path(out, sprintf("sim_%s_criteria.rds", phase)))
