# ==============================================================================
# experiments/ordinal/lib.R -- EXPERIMENTAL. Ordinal features of an RR series (README.md, set O). Source after analysis/00_setup.R and
# experiments/features/lib.R (simulator, other feature sets and the elastic-net learner).
#   ord_codes()          pattern code of each window (pairwise comparisons; ties count as "not greater")
#   ordinal_features()   order-3 motif frequencies, PE (orders 3, 4), AAPE (orders 3, 4), ordinal irreversibility
# ==============================================================================
DELAYS <- c(1, 2, 4, 8)
SETS_O <- list(O = "^O_", Ope = "^O_pe")

#' Integer code of the ordinal pattern of each embedded window (order m, delay d): bit k set when the k-th pair (i < j) has x_i > x_j.
ord_codes <- function(x, m, d) {
  n <- length(x) - (m - 1) * d; if (n < 10) return(integer(0))
  M <- vapply(0:(m - 1), function(j) x[seq_len(n) + j * d], numeric(n)); code <- integer(n); k <- 0L
  for (i in 1:(m - 1)) for (j in (i + 1):m) { code <- code + (M[, i] > M[, j]) * 2L^k; k <- k + 1L }
  code
}
#' Code of the time-reversed pattern (window read backwards), order 3. Bits: a = x1 > x2 (1), c = x1 > x3 (2), b = x2 > x3 (4); reversal maps
#' (a, b, c) to (!b, !a, !c).
reverse3 <- function(code) { a <- code %% 2; c <- (code %/% 2) %% 2; b <- (code %/% 4) %% 2; (1 - b) + 2 * (1 - c) + 4 * (1 - a) }
VALID3 <- c(0L, 1L, 3L, 4L, 6L, 7L)   # the 6 realizable order-3 codes: 123 = 0, 213 = 1, 312 = 3, 132 = 4, 231 = 6, 321 = 7

pe_norm <- function(p, m) { p <- p[p > 0]; -sum(p * log(p)) / log(factorial(m)) }

#' Amplitude-aware PE (Azami & Escudero 2016), A = 0.5: each window weighted by its mean absolute value and mean absolute increment.
aape <- function(x, m, d, A = 0.5) {
  code <- ord_codes(x, m, d); n <- length(code); if (!n) return(NA_real_)
  M <- vapply(0:(m - 1), function(j) x[seq_len(n) + j * d], numeric(n))
  w <- A / m * rowSums(abs(M)) + (1 - A) / (m - 1) * rowSums(abs(M[, -1, drop = FALSE] - M[, -m, drop = FALSE]))
  pe_norm(tapply(w, code, sum) / sum(w), m)
}

ordinal_features <- function(rr) {
  out <- c()
  for (d in DELAYS) {
    c3 <- ord_codes(rr, 3, d); p3 <- tabulate(match(c3, VALID3), 6) / length(c3); names(p3) <- paste0("O_m3_", VALID3, "_d", d)
    pr <- p3[match(reverse3(VALID3), VALID3)]
    c4 <- ord_codes(rr, 4, d); p4 <- as.numeric(table(c4)) / length(c4)
    out <- c(out, p3, setNames(pe_norm(p3, 3), paste0("O_pe3_d", d)), setNames(pe_norm(p4, 4), paste0("O_pe4_d", d)),
             setNames(p3[1] - p3[6], paste0("O_asym_d", d)), setNames(sum(abs(p3 - pr)) / 2, paste0("O_irr_d", d)))
  }
  c(out, O_aape3_d1 = aape(rr, 3, 1), O_aape3_d2 = aape(rr, 3, 2), O_aape4_d1 = aape(rr, 4, 1), O_aape4_d2 = aape(rr, 4, 2))
}
