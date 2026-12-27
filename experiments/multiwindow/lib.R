# ==============================================================================
# experiments/multiwindow/lib.R -- EXPERIMENTAL (README.md). Shared kinetics across windows of one person, and a hierarchical model across people.
# Source after analysis/00_setup.R.
#   win_grid()     window profile l_w on the (ln tau_p, ln tau_s[, ln lambda]) grid: max over ln lR of LL_star + jitter prior
#   fit_p1()       production M3 on one window (the reference)
#   joint_fit()    J / Jw / Jl: shared kinetics over k windows (grid maximum, refined by Nelder-Mead)
#   hier_fit()     H / Hl: population N(mu, Sigma) by leave-one-out marginal likelihood on the grid; person posterior mean and 95% interval
#   methods_k()    every method for a set of people at k windows
# ==============================================================================
PR <- spark_priors()
GRID <- list(u = seq(log(0.5), log(60), length.out = 35), v = seq(log(10), log(2000), length.out = 35), l = seq(log(0.05), log(50), length.out = 13))

jitter_term <- function(fl, lR, dy) { s_rr <- sqrt(fl$sig2 * lR * median(dy)) / fl$nu0; -0.5 * ((log(s_rr) - PR$log_jit_mu) / PR$sigma_log_jit)^2 }
#' Window profile at (kp, ks, lp): maximum over ln lR of LL_star (+ the production jitter prior).
win_prof <- function(s, kp, ks, lp, with_prior = TRUE) {
  if (!(kp > ks)) return(-Inf)
  f <- function(llR) { lR <- exp(llR); fl <- filter_eval(s$dy, kp, ks, lp, lR, s$control); if (!is.finite(fl$LL_star)) return(-1e12)
    fl$LL_star + if (with_prior) jitter_term(fl, lR, s$dy) else 0 }
  v <- optimize(f, c(log(1e-5), log(50)), maximum = TRUE, tol = 0.05)$objective; if (v <= -1e11) -Inf else v
}
win_grid <- function(s) {
  u <- GRID$u; v <- GRID$v; l <- GRID$l
  A <- matrix(-Inf, length(u), length(v)); L <- array(-Inf, c(length(u), length(v), length(l)))
  for (i in seq_along(u)) for (j in seq_along(v)) { if (u[i] >= v[j]) next; kp <- exp(-u[i]); ks <- exp(-v[j])
    A[i, j] <- win_prof(s, kp, ks, s$priors$energy_ratio)
    for (m in seq_along(l)) L[i, j, m] <- win_prof(s, kp, ks, exp(l[m])) }
  list(A = A, L = L, anchor = s$priors$energy_ratio, n = length(s$dy))
}

#' Production M3 (prior-whitened three-start optimizer, production objective) on one window.
f0 <- function(s, ks, kp, lR) {
  if (!all(is.finite(c(ks, kp, lR))) || ks <= 0 || kp <= ks || lR <= 0) return(1e12)
  fl <- filter_eval(s$dy, kp, ks, s$priors$energy_ratio, lR, s$control); if (!is.finite(fl$LL_star)) return(1e12)
  pen <- .log_prior_terms(c(ks = ks, kp = kp, lR = lR), fl, s$dy, s$priors); v <- -(fl$LL_star + pen$tau_s + pen$tau_p + pen$topology + pen$lR); if (is.finite(v)) v else 1e12
}
fit_p1 <- function(s) { o <- .optimize_m3(function(ks, kp, lR) f0(s, ks, kp, lR), s$priors, s$control)
  if (is.null(o)) return(c(u = NA, v = NA, l = log(s$priors$energy_ratio)))
  c(u = -log(o$par[["kp"]]), v = -log(o$par[["ks"]]), l = log(s$priors$energy_ratio)) }

lp_prod <- function(u, v) { kp <- exp(-u); ks <- exp(-v); if (!(kp > ks)) return(-Inf); U <- (kp - ks) / (kp + ks)
  -0.5 * ((v - PR$log_tau_s_mu) / PR$sigma_log_tau_s)^2 - 0.5 * ((u - PR$log_tau_p_mu) / PR$sigma_log_tau_p)^2 + PR$alpha_minus_1 * log(U) + PR$beta_minus_1 * log(1 - U) }
in_box <- function(x) x[1] >= min(GRID$u) && x[1] <= max(GRID$u) && x[2] >= min(GRID$v) && x[2] <= max(GRID$v) && x[1] < x[2] && (length(x) < 3 || (x[3] >= min(GRID$l) && x[3] <= max(GRID$l)))

#' Shared kinetics over the windows in `ss` (prepared series) with their grids `gg`. type: "J" (production prior), "Jw" (flat), "Jl" (flat, lambda shared and free).
joint_fit <- function(ss, gg, type) {
  if (type == "Jl") { T <- Reduce(`+`, lapply(gg, `[[`, "L")); idx <- arrayInd(which.max(T), dim(T)); x0 <- c(GRID$u[idx[1]], GRID$v[idx[2]], GRID$l[idx[3]])
    obj <- function(x) { if (!in_box(x)) return(1e12); -sum(vapply(ss, function(s) win_prof(s, exp(-x[1]), exp(-x[2]), exp(x[3])), 0)) }
  } else { T <- Reduce(`+`, lapply(gg, `[[`, "A")); if (type == "J") T <- T + outer(GRID$u, GRID$v, Vectorize(lp_prod))
    idx <- arrayInd(which.max(T), dim(T)); x0 <- c(GRID$u[idx[1]], GRID$v[idx[2]])
    obj <- function(x) { if (!in_box(x)) return(1e12); -(sum(vapply(ss, function(s) win_prof(s, exp(-x[1]), exp(-x[2]), s$priors$energy_ratio), 0)) + if (type == "J") lp_prod(x[1], x[2]) else 0) } }
  o <- optim(x0, obj, method = "Nelder-Mead", control = list(reltol = 1e-8, maxit = 400)); x <- if (o$value <= obj(x0)) o$par else x0
  c(u = x[1], v = x[2], l = if (type == "Jl") x[3] else mean(log(vapply(gg, `[[`, 0, "anchor")))) }

# ---- Hierarchy ---------------------------------------------------------------------------------------------------------------
lse <- function(M) { m <- apply(M, 1, max); m + log(rowSums(exp(M - m))) }
grid_points <- function(d) { if (d == 2) { G <- as.matrix(expand.grid(u = GRID$u, v = GRID$v)) } else { G <- as.matrix(expand.grid(u = GRID$u, v = GRID$v, l = GRID$l)) }; G }
#' LL: persons x grid points (log likelihood summed over the person's windows, grid order of expand.grid). Population N(mu, LL'), lower-triangular L with log diagonal.
pop_fit <- function(LL, G) { d <- ncol(G); ok <- apply(is.finite(LL), 2, all); G <- G[ok, , drop = FALSE]; LL <- LL[, ok, drop = FALSE]
  unpack <- function(p) { mu <- p[1:d]; L <- matrix(0, d, d); L[lower.tri(L, diag = TRUE)] <- p[-(1:d)]; diag(L) <- exp(pmin(pmax(diag(L), log(0.03)), log(5))); list(mu = mu, S = L %*% t(L) + diag(1e-6, d)) }
  nml <- function(p) { q <- unpack(p); lphi <- tryCatch(-0.5 * mahalanobis(G, q$mu, q$S), error = function(e) NULL); if (is.null(lphi)) return(1e12)
    lphi <- lphi - lse(matrix(lphi, 1)); v <- -sum(lse(sweep(LL, 2, lphi, `+`))); if (is.finite(v)) v else 1e12 }
  am <- G[apply(LL, 1, which.max), , drop = FALSE]; sd0 <- pmax(apply(am, 2, sd), 0.1); L0 <- diag(log(sd0), d)
  p0 <- c(colMeans(am), L0[lower.tri(L0, diag = TRUE)])
  o <- optim(p0, nml, method = "BFGS", control = list(maxit = 300)); o <- optim(o$par, nml, method = "Nelder-Mead", control = list(maxit = 2000)); unpack(o$par) }
person_post <- function(ll, G, pop) { lphi <- -0.5 * mahalanobis(G, pop$mu, pop$S); w <- ll + lphi; ok <- is.finite(w); w <- exp(w[ok] - max(w[ok])); w <- w / sum(w); Gk <- G[ok, , drop = FALSE]
  q <- function(j, a) { o <- order(Gk[, j]); Gk[o, j][which(cumsum(w[o]) >= a)[1]] }
  c(colSums(Gk * w), setNames(unlist(lapply(seq_len(ncol(G)), function(j) c(q(j, .025), q(j, .975)))), paste0(rep(colnames(G), each = 2), c("_lo", "_hi")))) }
#' Leave-one-person-out hierarchical fit for every person. `gl`: list over persons of their window grids (already restricted to the k windows).
hier_fit <- function(gl, type, n_cores = 1) { d <- if (type == "Hl") 3 else 2; G <- grid_points(d)
  LL <- t(vapply(gl, function(gg) as.vector(Reduce(`+`, lapply(gg, `[[`, if (d == 3) "L" else "A"))), numeric(nrow(G))))
  res <- parallel::mclapply(seq_len(nrow(LL)), function(i) { pop <- pop_fit(LL[-i, , drop = FALSE], G); pp <- person_post(LL[i, ], G, pop)
    out <- c(u = pp[["u"]], v = pp[["v"]], l = if (d == 3) pp[["l"]] else mean(log(vapply(gl[[i]], `[[`, 0, "anchor"))), pp[grep("_lo|_hi", names(pp))])
    c(out, pop_u = unname(pop$mu[1]), pop_v = unname(pop$mu[2]), pop_sd_u = sqrt(pop$S[1, 1]), pop_sd_v = sqrt(pop$S[2, 2])) }, mc.cores = n_cores)
  do.call(rbind, res) }

#' Every method at k windows. W: list over persons of list(s = series list, g = grid list, p1 = matrix of P1 fits (windows x u,v,l)); `win`: window indices (or a list of them per person); the first k are used.
methods_k <- function(W, win, k, n_cores = 1) { pick <- function(id) { x <- if (is.list(win)) win[[id]] else win; x[seq_len(min(k, length(x)))] }
  base <- rbindlist(parallel::mclapply(names(W), function(id) { w <- W[[id]]; use <- pick(id); ss <- w$s[use]; gg <- w$g[use]; p1 <- w$p1[use, , drop = FALSE]
    rows <- list(P1 = p1[1, ], Avg = colMeans(p1, na.rm = TRUE), J = joint_fit(ss, gg, "J"), Jw = joint_fit(ss, gg, "Jw"), Jl = joint_fit(ss, gg, "Jl"))
    rbindlist(lapply(names(rows), function(m) data.table(id = id, method = m, u = rows[[m]][["u"]], v = rows[[m]][["v"]], l = rows[[m]][["l"]]))) }, mc.cores = n_cores))
  gl <- setNames(lapply(names(W), function(id) W[[id]]$g[pick(id)]), names(W))
  H <- lapply(c("H", "Hl"), function(t) { h <- hier_fit(gl, t, n_cores); data.table(id = names(W), method = t, h) })
  out <- rbindlist(c(list(base), H), fill = TRUE); out[, k := k]; out }

#' Kinetic held-out score: mean LL_star per beat on test windows (lR re-profiled, no jitter prior; lambda = test anchor unless `l_free`).
heldout <- function(ss_test, u, v, l = NA, l_free = FALSE) { sum(vapply(ss_test, function(s) win_prof(s, exp(-u), exp(-v), if (l_free) exp(l) else s$priors$energy_ratio, with_prior = FALSE), 0)) /
  sum(vapply(ss_test, function(s) length(s$dy), 0)) }
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }
