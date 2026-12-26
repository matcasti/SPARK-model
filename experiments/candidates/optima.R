# ==============================================================================
# experiments/candidates/optima.R -- EXPERIMENTAL. Does production miss the best optimum when respiration is marked (README.md)?
#   Rscript experiments/candidates/optima.R
# The windows of sim.R, searched again from nine more starts: tau_p of 2, 4 and 8 s, with little, medium and much beat-to-beat noise.
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/candidates/lib.R")
SITUATIONS <- c("physiological rest", "breathing", "breathing + amplitude", "right")

more_starts <- function(P) {
  z_p <- (log(c(2, 4, 8)) - P$priors$log_tau_p_mu) / P$priors$sigma_log_tau_p
  apply(expand.grid(z_p, 0, log(c(0.01, 1, 20))), 1, function(z) unname(z), simplify = FALSE)
}

search_again <- function(case, i, window) {
  x <- simulate_case(case, id_seed(paste("candidates", case, i), cfg$seed), 1200)$data
  rr <- x$rr[(cumsum(x$rr) > 600) == (window == 2)]
  map  <- fit_map(prepare_series(rr)); P <- map$P
  best <- best_of(c(list(map$z), more_starts(P)), bfgs(P$f, P$g))
  tau_p <- function(z) exp(physical(z, P$priors)$ln_tau[["p"]])
  data.table(case, i, window, missed = P$f(map$z) - best$value, tau_p = tau_p(map$z), tau_p_best = tau_p(best$par), noise = map$z[3], noise_best = best$par[3])
}

jobs <- CJ(case = SITUATIONS, i = 1:60, window = 1:2)
found <- rbindlist(parallel::mcmapply(search_again, jobs$case, jobs$i, jobs$window, SIMPLIFY = FALSE, mc.cores = cfg$cores))
cat("\nWindows where production misses the best optimum by more than 1 nat, and where each optimum takes the whole signal for noise\n")
print(found[, .(windows = .N, missed = sum(missed > 1), largest = round(max(missed), 1), all_noise = sum(noise > 5), all_noise_best = sum(noise_best > 5)), by = case])
print(found[missed > 1], digits = 3)
saveRDS(found, "experiments/candidates/_out/optima.rds")
