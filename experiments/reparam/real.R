# ==============================================================================
# experiments/reparam/real.R -- EXPERIMENTAL. Held-out score (313 recordings) and Fantasia test-retest (README.md).   Rscript experiments/reparam/real.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/cir/lib.R"); source("experiments/reparam/lib.R")
n_cores <- max(1L, min(7L, cfg$cores)); out <- "experiments/reparam/_out"; dir.create(out, showWarnings = FALSE); jobs <- list()
for (ds in cfg$datasets) { d <- load_dataset(ds, cfg); for (id in names(d$rr)) jobs[[length(jobs) + 1]] <- list(ds = ds, id = id, rr = d$rr[[id]]) }
held <- function(j) { dy <- prepare_series(j$rr)$dy; n <- length(dy); nh <- floor(0.7 * n); head <- prepare_series(dy[seq_len(nh)]); full <- prepare_series(dy); A <- fit_all(head)
  rbindlist(lapply(names(A), function(nm) { p <- A[[nm]]; if (is.null(p)) return(NULL); rh <- run_params(head, p, full = FALSE)
    r <- cir_run(dy, full$control, p$kp, p$ks, head$priors$energy_ratio, p$lR, 0, TRUE, rh$nu0, rh$sig2); idx <- (nh + 1):n; idx <- idx[r$gate_multiplier[idx] < full$control$lik_gate_max]
    data.table(ds = j$ds, id = j$id, method = nm, score = mean(r$logdens[idx])) })) }
log_msg("Held-out: %d recordings", length(jobs)); H <- rbindlist(drop_failed(map_recordings(jobs, held, n_cores), "recording")); saveRDS(H, file.path(out, "real_heldout.rds"))
d <- load_dataset("fantasia", cfg)
rt <- function(id) rbindlist(lapply(list(A = c(600, 1200), B = c(1200, 1800)), function(w) { s <- prepare_series(window_rec(d$rec_full[[id]], start_s = w[1], duration_s = 600)$rr); A <- fit_all(s)
  rbindlist(lapply(names(A), function(nm) { p <- A[[nm]]; if (is.null(p)) return(NULL); r <- run_params(s, p, full = FALSE)
    data.table(id = id, win = w[1], method = nm, tau_p = 1 / p$kp, tau_s = 1 / p$ks, SD_p = sqrt(s$priors$energy_ratio * r$sig2), SD_s = sqrt(r$sig2)) })) }))
log_msg("Test-retest: Fantasia A/B"); T <- rbindlist(drop_failed(map_recordings(names(d$rr), rt, n_cores), "recording")); saveRDS(T, file.path(out, "real_retest.rds"))

bt <- function(x, B = 2000) { x <- x[is.finite(x)]; b <- with_seed(1, replicate(B, mean(sample(x, replace = TRUE)))); c(mean(x), quantile(b, c(.025, .975))) }
W <- dcast(H, ds + id ~ method, value.var = "score")
cat("\n== Held-out score of the tail: method - C0 (nats/beat), mean [bootstrap 95% CI] ==\n")
print(rbindlist(lapply(setdiff(unique(H$method), "C0"), function(m) rbindlist(lapply(c(split(W, W$ds), list(pooled = W)), function(w) { b <- bt(w[[m]] - w$C0)
  data.table(method = m, n = sum(is.finite(w[[m]] - w$C0)), diff = sprintf("%.4f [%.4f, %.4f]", b[1], b[2], b[3]), better = round(mean(w[[m]] > w$C0, na.rm = TRUE), 2)) }), idcol = "data"))), row.names = FALSE)
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }
cat("\n== Fantasia test-retest, ICC of logs (windows A vs B) ==\n")
print(rbindlist(lapply(unique(T$method), function(m) { w <- dcast(T[method == m], id ~ win, value.var = c("tau_p", "tau_s", "SD_p", "SD_s"))
  data.table(method = m, tau_p = icc(log(w$tau_p_600), log(w$tau_p_1200)), tau_s = icc(log(w$tau_s_600), log(w$tau_s_1200)), SD_p = icc(log(w$SD_p_600), log(w$SD_p_1200)), SD_s = icc(log(w$SD_s_600), log(w$SD_s_1200))) }))[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], row.names = FALSE)
