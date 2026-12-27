# ==============================================================================
# experiments/multiwindow/sim.R -- EXPERIMENTAL. Simulation with known truth (README.md).   Rscript experiments/multiwindow/sim.R A|B
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/multiwindow/lib.R")
scen <- commandArgs(TRUE)[1]; stopifnot(scen %in% c("A", "B")); out <- "experiments/multiwindow/_out"; dir.create(out, showWarnings = FALSE); options(width = 200)
n_cores <- max(1L, min(7L, cfg$cores)); n_person <- 40L; n_win <- 10L; f_grid <- file.path(out, sprintf("sim_%s_grids.rds", scen))
truth <- rbindlist(lapply(seq_len(n_person), function(p) with_seed(id_seed(paste("multiwindow", scen, "person", p), cfg$seed),
  data.table(id = sprintf("s%02d", p), tau_p = exp(rnorm(1, log(4), 0.35)), tau_s = exp(rnorm(1, log(80), 0.5)), lambda = exp(rnorm(1, log(1.5), 0.8)),
             nu0 = runif(1, 0.9, 1.3), sig2 = exp(rnorm(1, log(9e-4), 0.5)), f_osc = runif(1, 0.2, 0.33)))))
truth[tau_s <= 1.5 * tau_p, tau_s := 1.5 * tau_p]
if (!file.exists(f_grid)) {
  jobs <- unlist(lapply(seq_len(n_person), function(p) lapply(seq_len(n_win), function(w) list(p = p, w = w))), recursive = FALSE)
  one <- function(j) { t <- truth[j$p]; seed <- id_seed(paste("multiwindow", scen, j$p, j$w), cfg$seed)
    ww <- with_seed(seed + 1L, list(sig2 = t$sig2 * exp(rnorm(1, 0, 0.25)), lR = exp(rnorm(1, log(0.05), 0.7))))
    rr <- if (scen == "A") simulate_rr(600, t$nu0, 1 / t$tau_p, 1 / t$tau_s, ww$sig2, t$lambda, ww$lR, h = cfg$simulation$h, seed = seed)$rr
          else simulate_rr_osc(600, 1 / t$tau_p, 1 / t$tau_s, t$lambda, ww$sig2, ww$lR, nu0 = t$nu0, seed = seed, osc = list(lo = 1, alpha = 0.18, f_hz = t$f_osc))$rr
    s <- prepare_series(rr); list(p = j$p, w = j$w, s = s, g = win_grid(s), p1 = fit_p1(s)) }
  log_msg("Scenario %s: %d windows", scen, length(jobs)); R <- parallel::mclapply(jobs, one, mc.cores = n_cores); saveRDS(R, f_grid)
} else R <- readRDS(f_grid)
W <- lapply(seq_len(n_person), function(p) { r <- R[vapply(R, function(x) x$p == p, TRUE)]; r <- r[order(vapply(r, `[[`, 0L, "w"))]
  list(s = lapply(r, `[[`, "s"), g = lapply(r, `[[`, "g"), p1 = do.call(rbind, lapply(r, `[[`, "p1"))) }); names(W) <- truth$id
M <- rbindlist(lapply(c(1, 2, 3, 5), function(k) { log_msg("k = %d", k); methods_k(W, seq_len(n_win), k, n_cores) }), fill = TRUE)
M <- merge(M, truth, by = "id"); M[, `:=`(e_p = u - log(tau_p), e_s = v - log(tau_s), e_l = l - log(lambda))]
saveRDS(M, file.path(out, sprintf("sim_%s_methods.rds", scen)))
r3 <- function(x) round(x, 3)
cat(sprintf("\n== Scenario %s: median |ln error| (bias = median error) ==\n", scen))
S <- M[, .(tau_p = r3(median(abs(e_p))), tau_s = r3(median(abs(e_s))), lambda = r3(median(abs(e_l))), bias_p = r3(median(e_p)), bias_s = r3(median(e_s)), bias_l = r3(median(e_l))), by = .(k, method)]
print(dcast(melt(S, id.vars = c("k", "method")), method + variable ~ k, value.var = "value"), row.names = FALSE)
cat("\n-- 95% interval coverage (hierarchical) --\n")
print(M[method %in% c("H", "Hl"), .(cov_p = r3(mean(log(tau_p) >= u_lo & log(tau_p) <= u_hi)), cov_s = r3(mean(log(tau_s) >= v_lo & log(tau_s) <= v_hi)),
                                    cov_l = r3(mean(log(lambda) >= l_lo & log(lambda) <= l_hi, na.rm = TRUE)), pop_tau_s = r3(exp(median(pop_v)))), by = .(method, k)], row.names = FALSE)
g <- function(m, kk, col) S[S$method == m & S$k == kk][[col]]
cat(sprintf("\nC1 (sim): Jw_5 tau_s error / P1 = %.2f (<= 0.6)\n", g("Jw", 5, "tau_s") / g("P1", 1, "tau_s")))
cat(sprintf("C2 (sim): H_1 tau_s error / P1 = %.2f (<= 0.8); tau_p ratio %.2f (<= 1.05); H_1 coverage of ln tau_s %.2f (>= 0.85)\n", g("H", 1, "tau_s") / g("P1", 1, "tau_s"), g("H", 1, "tau_p") / g("P1", 1, "tau_p"),
            M[M$method == "H" & M$k == 1, mean(log(tau_s) >= v_lo & log(tau_s) <= v_hi)]))
cat(sprintf("C3 (sim): Jl_5 lambda error / single-window anchor = %.2f (<= 0.5)\n", g("Jl", 5, "lambda") / g("P1", 1, "lambda")))
