# ==============================================================================
# experiments/physobs/check.R -- EXPERIMENTAL. Implementation checks (README.md):
#   1 nulls: each mechanism at its null reproduces M3's likelihood (and phys_filter's M3 = asym_filter's M3);
#   2 Van Loan grid interpolation (KIN, BARO) against exact moments;
#   3 mechanism generators: sane RR and timing;   4 (arg "fit") one fit per model on two Fantasia records, timing, PPC simulation sanity.
# ==============================================================================
args <- commandArgs(TRUE); source("analysis/00_setup.R"); source("experiments/physobs/lib.R"); options(width = 200)
d <- load_dataset("fantasia", cfg); ids <- names(d$rr)[c(1, 25)]
rec <- function(id) { wr <- window_rec(d$rec_full[[id]], start_s = 600, duration_s = 600); wr$rr[is.finite(wr$rr)] }
rr <- rec(ids[1]); f3 <- fit_var("M3", rr); th0 <- m3_base(f3, "M3"); pr <- ph_prep(rr, "M3", f3$lam)

cat("\n== 1. Nulls (LL difference from M3) ==\n")
LL3 <- ph_run("M3", th0, pr)$LL; LLa <- run_model("M3", th0, prep(rr, "M3", lam = f3$lam))$LL
cat(sprintf("phys M3 %.6f | asym M3 %.6f | diff %.2e\n", LL3, LLa, LL3 - LLa))
nulls <- list(TH = c(lw = -12), PRC = c(z1 = 0, z2 = 0), KIN = log(c(ltvu = 0.02, ltvd = 0.02, ltsu = 0.02, ltsd = 0.02)),
              BARO = log(c(ltbp = 2, lsbp = 0.02, lGv = 1e-5, lGs = 1e-6, ltd = 2.5)), SHOT = log(c(ltT = 60, lsT = 1e-3, lV0 = 0.6)))
for (m in names(nulls)) cat(sprintf("%-5s LL diff %.2e\n", m, ph_run(m, c(th0, nulls[[m]]), pr)$LL - LL3))

cat("\n== 2. Van Loan grid (4 ms, interpolated) vs exact ==\n")
for (m in c("KIN", "BARO")) { th <- c(th0, if (m == "KIN") log(c(ltvu = 1, ltvd = 0.2, ltsu = 5, ltsd = 20)) else log(c(ltbp = 2, lsbp = 0.02, lGv = 0.3, lGs = 0.02, ltd = 2.5)))
  s <- ph_spec(m, th, pr); A <- s$Alist[[length(s$Alist)]]; err <- 0
  for (h in c(0.613, 0.871, 1.137)) { a <- phys_moments(A, s$Wa, s$Wb, s$cint, h, FALSE, VL_STEP); b <- phys_moments(A, s$Wa, s$Wb, s$cint, h, TRUE)
    err <- max(err, max(abs(a$Qa + a$Qb - b$Qa - b$Qb)) / max(abs(b$Qa + b$Qb)), max(abs(a$F - b$F))) }
  cat(sprintf("%-5s max rel error %.2e\n", m, err)) }

cat("\n== 3. Mechanism generators ==\n")
for (m in c("none", MECHS)) { t0 <- Sys.time(); g <- gen_phys(m, "rest", 7); el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("%-5s n %4d mean RR %.3f SD %.4f RMSSD %.4f | r(vag, RR) %.2f r(sym, RR) %.2f | %.2f s\n", m, length(g$rr), mean(g$rr), sd(g$rr), sqrt(mean(diff(g$rr)^2)),
              cor(g$vagal, g$rr), cor(g$symp, g$rr), el)) }

if (length(args) && args[1] == "fit") {
  cat("\n== 4. Fits on two Fantasia records ==\n")
  for (id in ids) { rr <- rec(id); f3 <- fit_var("M3", rr); base <- ph_fit("M3", rr, f3)$obj; real <- ppc_stats(rr)
    cat(sprintf("%s: %d beats; real porta %.1f guzik %.1f slope %.2f\n", id, length(rr), real[1], real[2], real[3]))
    for (m in setdiff(PH_MODELS, "M3")) { t0 <- Sys.time(); f <- ph_fit(m, rr, f3); el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      if (is.null(f)) { cat(sprintf("  %-5s FAILED\n", m)); next }
      ro <- ph_readouts(f); sm <- ph_simulate(f, sum(rr), 1); ps <- ppc_stats(sm); mech <- unlist(ph_mech(f))
      cat(sprintf("  %-5s dLP %6.2f | %5.1f s | sim n %d meanRR %.3f sd %.4f porta %.1f guzik %.1f | sd vag %.3f sym %.3f | %s\n", m, base - f$obj, el, length(sm), mean(sm), sd(sm),
                  ps[1], ps[2], sd(ro$vagal), sd(ro$symp), paste(sprintf("%s=%.3g", names(mech), mech), collapse = " "))) } } }

if (length(args) && args[1] == "recover") {
  # 5. Self-consistency (diagnostic, not a criterion): simulate 8 series of 600 s from each signed model with a known mechanism, on the M3 core of a
  #    Fantasia record, refit, and report the recovered mechanism. Separates "not identifiable" from "implementation error".
  cat("\n== 5. Recovery from each model's own simulator ==\n"); truth <- list(TH = c(lw = qlogis(0.95)), PRC = c(z1 = 0.6, z2 = 0), KIN = log(c(ltvu = 1.5, ltvd = 0.2, ltsu = 5, ltsd = 30)), MUL = c(cb = 3))
  for (m in names(truth)) { th <- c(m3_base(f3, m), truth[[m]]); f <- list(model = m, th = th, pr = ph_prep(rr, m, f3$lam))
    R <- rbindlist(parallel::mclapply(1:8, function(i) { s <- ph_simulate(f, 600, 100 + i); g <- tryCatch(fit_var("M3", s), error = function(e) NULL); if (is.null(g)) return(NULL)
      fm <- ph_fit(m, s, g); if (is.null(fm)) return(NULL); b0 <- ph_fit("M3", s, g)$obj; as.data.table(c(ph_mech(fm), dLP = b0 - fm$obj)) }, mc.cores = 7), fill = TRUE)
    cat(sprintf("%-4s truth %s | recovered median: %s\n", m, paste(names(truth[[m]]), signif(truth[[m]], 3), collapse = " "), paste(sprintf("%s %.3g", names(R), sapply(R, median)), collapse = ", "))) } }
