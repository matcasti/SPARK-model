# ==============================================================================
# experiments/closed_form/sim.R -- EXPERIMENTAL. S1 (neutral generator; xs_level conf and dev seeds) and S2 (M3 generator + additive oscillator; dev seeds).
#   PATH=/usr/bin:$PATH Rscript experiments/closed_form/sim.R
# M3 and V2AT on the identical records come from experiments/xs_level/_out.
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/regimes/lib.R"); source("experiments/closed_form/lib.R")
out <- "experiments/closed_form/_out"; xo <- "experiments/xs_level/_out"; dir.create(out, showWarnings = FALSE); options(width = 220); r2 <- function(x) round(x, 2)
recs <- function(phase) { N1 <- if (phase == "conf") 40L else 30L
  J <- unlist(lapply(names(S1_SCEN), function(sc) lapply(seq_len(N1), function(i) list(b = "S1", scen = sc, sim = i, seed = id_seed(paste("xslev", phase, sc, i), cfg$seed)))), recursive = FALSE)
  if (phase == "dev") J <- c(J, unlist(lapply(c("rest", "rsa", "regime", "exercise", "two"), function(sc) lapply(1:20, function(i) list(b = "S2", scen = sc, sim = i, seed = id_seed(paste("xslev S2", phase, sc, i), cfg$seed)))), recursive = FALSE))
  J }
make_data <- function(j) {
  if (j$b == "S1") { g <- gen_neutral(j$scen, j$seed); return(list(rr = g$rr, tb = g$tb, tv = g$vagal, ts = g$symp, to = 600, tc = 300)) }
  osc <- if (j$scen == "rest") NULL else list(alpha = 0.2, f_hz = 0.25, lo = 0.3); z <- sim_regime(if (j$scen == "rsa") "rest" else j$scen, j$seed, dur = 600, osc = osc); s <- z$s
  tb <- cumsum(s$rr); list(rr = s$rr, tb = tb, tv = s$x_p + s$z1, ts = s$x_s, to = floor(max(tb) / 10) * 10, tc = NULL) }

run_phase <- function(phase) { f <- file.path(out, sprintf("sim_%s.rds", phase)); if (file.exists(f)) return(readRDS(f)); J <- recs(phase)
  R <- rbindlist(lapply(names(CF_VARIANTS), function(v) rbindlist(lapply(unique(vapply(J, `[[`, "", "b")), function(bb) { Jb <- Filter(function(j) j$b == bb, J)
    cal <- cf_battery(Jb, make_data, v)
    rbindlist(parallel::mclapply(Jb, function(j) { d <- make_data(j); z <- cf_decompose(d$rr, d$tb, cal$sp$est, cal$sp$B, k_fallback = cal$k_fallback)
      score_s(z, d$tb, d$tv, d$ts, 100, d$to, d$tc)[, `:=`(b = j$b, scen = j$scen, sim = j$sim, variant = v, k = z$k, cor_B = z$cor_B, valid = z$valid)] }, mc.cores = 7), fill = TRUE) }), fill = TRUE)), fill = TRUE)
  saveRDS(R, f); R }
ref <- function(phase) rbindlist(lapply(c("M3", "V2AT"), function(v) { x <- readRDS(file.path(xo, sprintf("sim_%s_%s.rds", phase, v))); x[, variant := v]; x }), fill = TRUE)

for (phase in c("conf", "dev")) {
  log_msg("phase %s", phase); X <- rbind(run_phase(phase), ref(phase), fill = TRUE); X[, variant := factor(variant, c("M3", "V2AT", names(CF_VARIANTS)))]
  S1 <- X[b == "S1"][, `:=`(share = d_sym / (-d_vag + d_sym), share_true = d_ts / (-d_tv + d_ts))]
  cat(sprintf("\n==== %s: S1 neutral generator (%d per scenario) ====\nShare of the sustained change given to S, median [true]:\n", phase, if (phase == "conf") 40 else 30))
  print(dcast(S1[scen != "rest", .(v = sprintf("%.2f [%.2f]", median(share, na.rm = TRUE), median(share_true, na.rm = TRUE))), by = .(scen, variant)], variant ~ scen, value.var = "v"), row.names = FALSE)
  E1 <- S1[scen != "rest", .(e = median(abs(share - share_true), na.rm = TRUE)), by = .(scen, variant)]
  cat("Median |share error|:\n"); print(dcast(E1[, .(scen, variant, e = r2(e))], variant ~ scen, value.var = "e"), row.names = FALSE)
  cat("Tracking r vagal / sympathetic (median):\n"); print(dcast(S1[, .(v = sprintf("%.2f/%.2f", median(r_vag, na.rm = TRUE), median(r_sym, na.rm = TRUE))), by = .(scen, variant)], variant ~ scen, value.var = "v"), row.names = FALSE)
  cat("Vagal-only: median |r(S, vagal truth)| and false sympathetic change (|z| >= 1):\n")
  print(S1[scen == "vagal_only", .(leak = r2(median(abs(leak_sym_on_vag), na.rm = TRUE)), false_symp = r2(mean(abs(z_sym) >= 1, na.rm = TRUE))), by = variant][order(variant)], row.names = FALSE)
  if ("k" %in% names(S1)) { cat("CF diagnostics (valid share, median Cor_B, median k):\n"); print(S1[!is.na(k) | variant %in% names(CF_VARIANTS), .(valid = r2(mean(valid, na.rm = TRUE)), cor_B = r2(median(cor_B, na.rm = TRUE)), k = r2(median(k, na.rm = TRUE))), by = .(variant, scen)][variant %in% names(CF_VARIANTS)], row.names = FALSE) }
  m3 <- E1[variant == "M3", .(scen, e0 = e)]; D1 <- merge(E1, m3, by = "scen")[, .(better = sum(e < e0)), by = variant]
  vo <- S1[scen == "vagal_only", .(vo_share = median(share, na.rm = TRUE)), by = variant]; D1 <- merge(D1, vo, by = "variant")[, D1 := better >= 3 & vo_share <= 0.2]
  cat("D1 (|error| below M3 in >= 3 of 4 scenarios and vagal-only share <= 0.2):\n"); print(D1[order(variant), .(variant, better, vo_share = r2(vo_share), D1)], row.names = FALSE)
  saveRDS(D1, file.path(out, sprintf("D1_%s.rds", phase)))
  if (phase == "dev") { cat("\n==== dev: S2 (M3 generator + additive oscillator; RSA does not follow the vagal level) ====\nTracking r vagal / sympathetic (median):\n")
    print(dcast(X[b == "S2", .(v = sprintf("%.2f/%.2f", median(r_vag, na.rm = TRUE), median(r_sym, na.rm = TRUE))), by = .(scen, variant)], variant ~ scen, value.var = "v"), row.names = FALSE)
    if ("k" %in% names(X)) { cat("CF valid share in S2:\n"); print(X[b == "S2" & variant %in% names(CF_VARIANTS), .(valid = r2(mean(valid))), by = .(variant, scen)], row.names = FALSE) } }
}
