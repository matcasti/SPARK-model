# ==============================================================================
# experiments/saipai/check.R -- EXPERIMENTAL. Implementation checks of the SAI / PAI re-implementation (README.md, "Files").
#   Rscript experiments/saipai/check.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/saipai/lib.R"); options(width = 200)
Phi <- lag_basis()
cat("1. Orthonormality: max |Phi'Phi - I| =", signif(max(abs(crossprod(Phi) - diag(ncol(Phi)))), 3), "\n")

x <- with_seed(1L, rnorm(400)); Lc <- lag_filter(x, Phi); a <- SP$alpha; Lr <- matrix(0, length(x), ncol(Phi))
for (k in 2:length(x)) { Lr[k, 1] <- sqrt(a) * Lr[k - 1, 1] + sqrt(1 - a) * x[k - 1]
  for (j in 2:ncol(Phi)) Lr[k, j] <- sqrt(a) * Lr[k - 1, j] + sqrt(a) * Lr[k, j - 1] - Lr[k - 1, j - 1] }
k <- 200:400; cat("2. Recursion (supplement eqs. 8-10, standard sign) vs convolution: max diff =", signif(max(abs(Lc[k, ] - Lr[k, ])), 3), "\n")

#' Inverse-Gaussian ARL series with known constant coefficients, then the local fit.
sim_arl <- function(n, g0, g1, theta, form, seed) { set.seed(seed); rr <- rep(0.9, n); d <- rep(0, n)
  for (k in (SP$L + 2):n) { x <- if (form == "F1") rr else d; l <- vapply(seq_len(ncol(Phi)), function(j) sum(Phi[, j] * x[(k - 1):(k - SP$L)]), 0)
    mu <- (if (form == "F2") rr[k - 1] else 0) + g0 + sum(g1 * l); rr[k] <- statmod::rinvgauss(1, mean = mu, shape = theta); d[k] <- rr[k] - rr[k - 1] }
  rr[-(1:(SP$L + 1))] }
g1 <- c(0.25, -0.10, 0.08, 0.05, -0.04, 0.03, 0.02, -0.02, 0.01)
for (form in c("F1", "F2")) {
  gam <- drop(Phi %*% g1); g0 <- if (form == "F1") 0.9 * (1 - sum(gam)) else 0
  rr <- sim_arl(3000, g0, if (form == "F1") g1 else g1 * 0.5, 0.9^3 / 0.03^2, form, 7L); s <- sp_index(rr, form)
  B <- as.matrix(s[is.finite(SAI)]); est <- c(SAI = median(s$SAI, na.rm = TRUE), PAI = median(s$PAI, na.rm = TRUE))
  tru_g <- if (form == "F1") g1 else g1 * 0.5; tru <- c(SAI = SP$psi_S[1] + sum(tru_g[1:2] * SP$psi_S[-1]), PAI = SP$psi_P[1] + sum(tru_g[3:9] * SP$psi_P[-1]))
  cat(sprintf("3. %s: %d beats, mean RR %.3f; SAI median %.2f (true %.2f), PAI median %.2f (true %.2f); IQR SAI %.2f, PAI %.2f\n", form, length(rr), mean(rr), est[1], tru[1], est[2], tru[2],
              IQR(s$SAI, na.rm = TRUE), IQR(s$PAI, na.rm = TRUE)))
}

cat("\n4. Value range on real data (published: SAI about 30-39, PAI about 30-38 a.u. at rest / under stress)\n")
for (ds in c("fantasia", "prcp")) { f <- readRDS(sprintf("results/fit_%s.rds", ds)); ids <- head(unique(f$states$SubjectID), 6)
  for (id in ids) { rr <- f$states[SubjectID == id, RR_Interval]; rr <- head(rr, 900)
    t0 <- system.time(a <- sp_index(rr, "F1"))[["elapsed"]]; b <- sp_index(rr, "F2")
    cat(sprintf("  %-8s %-6s n=%4d (%.1f s)  F1: SAI %5.1f PAI %5.1f  |  F2: SAI %5.1f PAI %5.1f\n", ds, id, length(rr), t0, median(a$SAI, na.rm = TRUE), median(a$PAI, na.rm = TRUE), median(b$SAI, na.rm = TRUE), median(b$PAI, na.rm = TRUE))) } }
