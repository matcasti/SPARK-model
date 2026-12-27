# ==============================================================================
# experiments/resp_mod/check.R -- EXPERIMENTAL. Implementation checks (README.md):
#   1 without respiration and modulation the filter reproduces M3's likelihood (asym's filter);
#   2 with s_P -> 0, M3VR and M3GR reproduce M3R;
#   3 M3R's held-out gain over M3 against resp_input's (13 GLS-profiled lags) on Fantasia window A;
#   4 generators and one fit per model, with timing.
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/resp_mod/lib.R"); options(width = 200)
d <- load_dataset("fantasia", cfg); ids <- names(d$rr)
rec <- function(id, start = 600) { wr <- window_rec(d$rec_full[[id]], start_s = start, duration_s = 600); ok <- is.finite(wr$rr); list(rr = wr$rr[ok], tb = wr$time[ok]) }
x <- rec(ids[1]); f3 <- fit_var("M3", x$rr); des <- make_design(x$rr, x$tb, read_fantasia_resp10(ids[1])); th <- m3_theta0(f3)

cat("\n== 1. M3 against asym's filter ==\n")
a <- run_model("M3", th, prep(x$rr, "M3", lam = f3$lam))$LL; b <- rm_run("M3", th, rm_prep(x$rr, "M3", f3$lam, des))$LL; cat(sprintf("asym %.6f | resp_mod %.6f | diff %.2e\n", a, b, b - a))

cat("\n== 2. Modulation at s_P -> 0 ==\n")
L3R <- rm_run("M3R", th, rm_prep(x$rr, "M3R", f3$lam, des))$LL
for (m in c("M3VR", "M3GR")) cat(sprintf("%s LL diff from M3R %.2e\n", m, rm_run(m, c(th, ltP = log(60), lsP = log(1e-3)), rm_prep(x$rr, m, f3$lam, des))$LL - L3R))

cat("\n== 3. M3R held-out gain over M3, Fantasia A: this framework (7 lags, beta as states) vs resp_input (13 lags, GLS) ==\n")
ri <- readRDS("experiments/resp_input/_out/fantasia.rds")$fits[win == "A" & variant %in% c("M3", "M3R"), .(id, variant, ho)]
ri <- dcast(ri, id ~ variant, value.var = "ho")[, .(id, g_ri = M3R - M3)]
sel <- ids[seq(1, length(ids), by = 5)]
G <- rbindlist(parallel::mclapply(sel, function(id) { x <- rec(id); f3h <- fit_var("M3", x$rr[seq_len(floor(0.7 * length(x$rr)))]); des <- make_design(x$rr, x$tb, read_fantasia_resp10(id))
  data.table(id = id, g_rm = rm_heldout("M3R", x$rr, des, f3h) - rm_heldout("M3", x$rr, des, f3h)) }, mc.cores = 5))
G <- merge(G, ri, by = "id"); print(G[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)], row.names = FALSE)
cat(sprintf("median: this %.3f, resp_input %.3f; r = %.2f\n", median(G$g_rm), median(G$g_ri), cor(G$g_rm, G$g_ri)))

cat("\n== 4. Generators and one fit per model ==\n")
for (sc in c("rest", "vagal_only", "resp_depth")) { g <- gen_resp(sc, 7); cat(sprintf("S1 %-10s n %d mean RR %.3f SD %.4f | resp samples %d\n", sc, length(g$rr), mean(g$rr), sd(g$rr), nrow(g$R))) }
g <- gen_m3r(7); cat(sprintf("S2 n %d mean RR %.3f SD %.4f\n", length(g$rr), mean(g$rr), sd(g$rr)))
for (src in c("S1 vagal_only", "Fantasia")) {
  z <- if (src == "Fantasia") c(x, list(R = read_fantasia_resp10(ids[1]))) else gen_resp("vagal_only", 7); f3z <- fit_var("M3", z$rr); dz <- make_design(z$rr, z$tb, z$R)
  base <- NULL
  for (m in RM_MODELS) { t0 <- Sys.time(); f <- rm_fit(m, z$rr, f3z, dz); el <- as.numeric(difftime(Sys.time(), t0, units = "secs")); ro <- rm_readouts(f); if (m == "M3R") base <- f$obj
    cat(sprintf("  %-12s %-5s obj %.1f dLP %.2f | %.1f s | G %.4f sP %.3f tauP %.0f\n", src, m, f$obj, if (is.null(base)) NA else base - f$obj, el, ro$G, ro$sP, ro$tauP)) } }
