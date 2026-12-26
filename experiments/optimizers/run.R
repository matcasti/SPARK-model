# ==============================================================================
# experiments/optimizers/run.R -- EXPERIMENTAL. The optimizers against an independent search for the global optimum (README.md).
#   Rscript experiments/optimizers/run.R        about 5 min on 3 cores; results in _out/, summary printed
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/robust_fit/lib.R")
out <- "experiments/optimizers/_out"; ensure_dir(out)

# ---- Recordings: the exercise cohort, and simulations of seven situations --------------------------------------
exercise <- load_dataset("exercise", cfg)$rr
simulated <- CJ(scenario = SCENARIOS, i = 1:20)
jobs <- c(lapply(names(exercise), function(id) list(set = "exercise", id = id)),
          lapply(seq_len(nrow(simulated)), function(k) list(set = "simulated", id = paste(simulated$scenario[k], simulated$i[k]), scenario = simulated$scenario[k])))
read_rr <- function(job) if (job$set == "exercise") exercise[[job$id]] else simulate_scenario(job$scenario, id_seed(paste("optimizers", job$id), cfg$seed))$data$rr

# ---- One recording: every strategy, then the reference ----------------------------------------------------------
run_one <- function(job) {
  P <- make_problem(prepare_series(read_rr(job)))
  set.seed(id_seed(job$id, cfg$seed))
  rows <- rbindlist(lapply(names(STRATEGIES), function(name) {
    seconds <- system.time(o <- STRATEGIES[[name]](P))[["elapsed"]]
    data.table(strategy = name, value = if (is.null(o)) Inf else P$f(o$par), seconds, tau_p = if (is.null(o)) NA else 1 / physical(o$par, P$priors)$kp)
  }))
  reference <- lattice_reference(P)
  rows[, `:=`(set = job$set, id = job$id, reference = reference$value, basins = reference$basins, tau_p_reference = 1 / physical(reference$par, P$priors)$kp)]
}
file <- file.path(out, "runs.rds")
if (!file.exists(file)) {
  results <- parallel::mclapply(jobs, run_one, mc.cores = cfg$cores)
  failed <- vapply(results, inherits, logical(1), "try-error"); if (any(failed)) print(results[[which(failed)[1]]])
  saveRDS(rbindlist(results[!failed]), file)
}
R <- readRDS(file)

# ---- Summary ------------------------------------------------------------------------------------------------------
R[, best := pmin(reference, min(value)), by = .(set, id)]
R[, gap := value - best]
cat(sprintf("\nRecordings: %s\n", paste(R[, uniqueN(id), by = set][, paste(V1, set)], collapse = ", ")))
cat("\nThe reference search (lattice + polish) against the best of every run:\n")
print(unique(R[, .(set, id, gap = reference - best, basins)])[, .(reached = mean(gap <= 0.01), worst_gap = max(gap), several_basins = mean(basins > 1)), by = set])
cat("\nEach strategy: share within 0.01 of the best value, worst gap (nats), time per fit:\n")
print(R[, .(reached = mean(gap <= 0.01), missed = sum(gap > 0.01), worst_gap = signif(max(gap), 3), ms = round(1000 * median(seconds))), by = .(set, strategy)])
cat("\nRecordings that production misses:\n"); print(R[strategy == "production" & gap > 0.01, .(set, id, gap, tau_p, tau_p_reference)])
