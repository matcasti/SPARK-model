# ==============================================================================
# experiments/asym/sim.R -- EXPERIMENTAL. S0 (AS generator), S1 (neutral generator + resp_depth), S2 (M3 generator) (README.md).
#   PATH=/usr/bin:$PATH Rscript experiments/asym/sim.R dev|conf [models, comma-separated; default all AS models in dev]
# Per-record M3 fits and comparators are cached once per phase; each model is cached separately, so models can be added later.
# ==============================================================================
args <- commandArgs(TRUE); phase <- if (length(args)) args[1] else "dev"
source("analysis/00_setup.R"); source("experiments/asym/lib.R")
models <- if (length(args) > 1) strsplit(args[2], ",")[[1]] else AS_MODELS
out <- "experiments/asym/_out"; n_cores <- max(1L, min(7L, cfg$cores)); options(width = 230); r2 <- function(x) round(x, 2)
N0 <- if (phase == "dev") 20L else 30L; N1 <- N0; N2 <- N0
FROM <- 100; TO <- 600; TC <- 300

jobs <- c(unlist(lapply(names(S0_SETS), function(s) lapply(seq_len(N0), function(i) list(b = "S0", scen = s, sim = i, seed = id_seed(paste("asym", phase, "S0", s, i), cfg$seed)))), recursive = FALSE),
          unlist(lapply(names(S1_SCEN6), function(s) lapply(seq_len(N1), function(i) list(b = "S1", scen = s, sim = i, seed = id_seed(paste("asym", phase, "S1", s, i), cfg$seed)))), recursive = FALSE),
          lapply(seq_len(N2), function(i) list(b = "S2", scen = "m3", sim = i, seed = id_seed(paste("asym", phase, "S2", i), cfg$seed))))
make_data <- function(j) {
  if (j$b == "S0") return(gen_as(j$scen, j$seed))
  if (j$b == "S1") return(gen_neutral2(j$scen, j$seed))
  s <- simulate_rr(600, nu0 = 1.15, kp = 1 / 4, ks = 1 / 150, sig2 = 9e-4, lp = 2.5, lR = 0.02, seed = j$seed); tb <- cumsum(s$rr)
  list(rr = s$rr, tb = tb, chrono = 1.15 - s$x_p + s$x_s) }
key <- function(j) paste(j$b, j$scen, j$sim)

#' Scores of one readout set against the truths of record d.
score <- function(ro_chrono, A, d, j, A_lo = NULL, A_hi = NULL) { tb <- d$tb; b <- function(x) bin_mean(tb, x, FROM, TO)
  row <- data.table(r_chrono = if (!is.null(ro_chrono)) cc(b(ro_chrono), b(d$chrono)) else NA_real_)
  if (j$b == "S1" && !is.null(A)) row[, `:=`(r_mod = cc(b(A), b(d$lv)), z_mod = step_z(A, tb, FROM, TO, TC))]
  if (j$b == "S0" && !is.null(A)) { k <- tb >= FROM; row[, `:=`(r_A = cc(b(A), b(d$A_true)), cover = if (!is.null(A_lo)) mean(d$A_true[k] >= A_lo[k] & d$A_true[k] <= A_hi[k]) else NA_real_)] }
  row }

# ---- Base: M3 fit, M3 readouts and the comparators (cached) ----
fb <- file.path(out, sprintf("sim_%s_base.rds", phase))
if (!file.exists(fb)) { log_msg("%s base: %d records", phase, length(jobs))
  B <- parallel::mclapply(jobs, function(j) { d <- make_data(j); f3 <- tryCatch(fit_var("M3", d$rr), error = function(e) NULL); if (is.null(f3)) return(NULL)
    ro <- readouts(fit_as("M3", d$rr, f3)); m3sd <- roll_lsd(ro$xfast, d$tb, 30); env <- rsa_env(d$rr)
    sc <- rbind(score(ro$chrono, if (j$b == "S2") NULL else m3sd, d, j)[, model := "M3"], score(NULL, if (j$b == "S2") NULL else env, d, j)[, model := "RSA-env"], fill = TRUE)
    ho <- if (j$b == "S2") heldout_all(d$rr, "M3")[["M3"]] else NA_real_
    list(key = key(j), f3 = f3, scores = sc[, `:=`(b = j$b, scen = j$scen, sim = j$sim, ho = c(ho, NA))]) }, mc.cores = n_cores)
  saveRDS(Filter(Negate(is.null), B), fb) }
B <- readRDS(fb); F3 <- setNames(lapply(B, `[[`, "f3"), vapply(B, `[[`, "", "key"))

# ---- Models ----
for (m in models) { f <- file.path(out, sprintf("sim_%s_%s.rds", phase, m)); if (file.exists(f)) next
  log_msg("%s %s: %d records", phase, m, length(jobs)); t0 <- Sys.time()
  R <- rbindlist(parallel::mclapply(jobs, function(j) { f3 <- F3[[key(j)]]; if (is.null(f3)) return(NULL); d <- make_data(j)
    fm <- tryCatch(fit_as(m, d$rr, f3), error = function(e) NULL); if (is.null(fm)) return(NULL); ro <- readouts(fm); s <- spec(m, fm$th, fm$pr)
    row <- score(ro$chrono, if (j$b == "S2") NULL else ro$A, d, j, ro$A_lo, ro$A_hi)
    if (j$b == "S0" && has_mod(m)) row[, `:=`(sP_err = abs(log(s$sP / d$sP)), tauP_err = abs(log(s$tauP / d$tauP)))]
    if (j$b == "S2") row[, ho := heldout_all(d$rr, m)[[m]]]
    row[, `:=`(b = j$b, scen = j$scen, sim = j$sim, model = m, tau_S = if ("lts" %in% names(fm$th)) exp(fm$th[["lts"]]) else exp(-fm$th[["lks"]]), fast = s$fast, tauP = s$tauP, sP = s$sP)] }, mc.cores = n_cores), fill = TRUE)
  saveRDS(R, f); log_msg("%s %s done in %.1f min", phase, m, as.numeric(difftime(Sys.time(), t0, units = "mins"))) }

# ---- Summary ----
S <- rbind(rbindlist(lapply(B, `[[`, "scores"), fill = TRUE), rbindlist(lapply(list.files(out, sprintf("^sim_%s_(M3V|AS).*\\.rds$", phase), full.names = TRUE), readRDS), fill = TRUE), fill = TRUE)
lev <- c("M3", "RSA-env", AS_MODELS); S[, model := factor(model, intersect(lev, unique(model)))]
med <- function(x) median(x, na.rm = TRUE)
cat(sprintf("\n== S1 (%s): median r_chrono / r_mod ==\n", phase))
print(dcast(S[b == "S1", .(v = sprintf("%.2f / %s", med(r_chrono), if (all(is.na(r_mod))) "-" else sprintf("%.2f", med(r_mod)))), by = .(scen, model)], model ~ scen, value.var = "v"), row.names = FALSE)
cat("(M3's r_mod is M3-sd: ln SD of M3's x_p over 30 s; RSA-env has no chronotropic readout)\n")
Z <- S[b == "S1" & !is.na(z_mod), .(vo_detect = mean(z_mod[scen == "vagal_only"] <= -1, na.rm = TRUE), so_false = mean(abs(z_mod[scen == "symp_only"]) >= 1, na.rm = TRUE),
  rd_false = mean(abs(z_mod[scen == "resp_depth"]) >= 1, na.rm = TRUE), rest_false = mean(abs(z_mod[scen == "rest"]) >= 1, na.rm = TRUE)), by = model]
cat("\nModulation steps: vagal-only fall detected (z <= -1); false change |z| >= 1 in sympathetic-only, resp_depth, rest:\n"); print(Z[order(model), lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)
X1 <- S[b == "S1"]; ref <- X1[model %in% c("M3", "RSA-env"), .(best = max(tapply(r_mod, as.character(model), med), na.rm = TRUE)), by = scen]; m3c <- X1[model == "M3", .(c0 = med(r_chrono)), by = scen]
G1 <- merge(merge(X1[, .(rm = med(r_mod), rc = med(r_chrono)), by = .(model, scen)], ref, by = "scen"), m3c, by = "scen")
B3 <- G1[scen %in% c("vagal_only", "tilt", "exercise"), .(B3_rmod = all(rm >= best + 0.05)), by = model][Z, on = "model"][, B3 := B3_rmod & vo_detect >= 0.8 & so_false <= 0.2]
B4 <- G1[, .(B4 = all(rc >= c0 - 0.02), worst_chrono = r2(min(rc - c0))), by = model]
cat(sprintf("\n== S0 (%s): recovery of the AS generator's modulation ==\n", phase))
S0 <- S[b == "S0" & !model %in% c("M3", "RSA-env"), .(r_A = med(r_A), cover = med(cover), sP_err = med(sP_err), tauP_err = med(tauP_err), sP = med(sP), tauP = med(tauP)), by = .(model, scen)]
print(S0[order(model, scen), lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)
B2 <- S0[, .(B2 = all(r_A >= 0.7) & (MP[[as.character(model[1])]]$obs != "ipfm" || all(cover >= 0.85 & cover <= 0.99 & sP_err <= 0.5))), by = model]
cat(sprintf("\n== S2 (%s): M3's own generator: held-out gain over M3 (nats/beat) and r_chrono ==\n", phase))
S2 <- merge(S[b == "S2" & model != "M3", .(sim, model, ho, r_chrono)], S[b == "S2" & model == "M3", .(sim, ho0 = ho, rc0 = r_chrono)], by = "sim")
print(S2[, { bb <- boot_ci(ho - ho0); .(ho_gain = round(bb[1], 4), lo = round(bb[2], 4), r_chrono = r2(med(r_chrono)), m3_chrono = r2(med(rc0))) }, by = model][order(model)], row.names = FALSE)
cat("\nParameters (median, S1):\n"); print(S[b == "S1" & !model %in% c("M3", "RSA-env"), .(tau_S = round(med(tau_S)), fast = r2(med(fast)), tauP = round(med(tauP)), sP = r2(med(sP))), by = model][order(model)], row.names = FALSE)
CR <- Reduce(function(a, b) merge(a, b, by = "model", all = TRUE), list(B2, B3[, .(model, B3_rmod, B3)], B4))
cat("\nCriteria from simulation (B2, B3, B4):\n"); print(CR[order(model)], row.names = FALSE)
saveRDS(list(S = S, CR = CR), file.path(out, sprintf("sim_%s_summary.rds", phase)))
