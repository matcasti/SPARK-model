# ==============================================================================
# experiments/m4_adoption/multistart.R -- EXPERIMENTAL. Criterion C7 of README.md: does M4 reach the same solution from dispersed starts?
#   Rscript experiments/m4_adoption/multistart.R          the recordings, starts and metrics of pipeline step 03; 1-2 min on 7 cores
# From each start: M3 without oscillator, the frequency screen, the fit with oscillator and the gate, as fit_fast() does from its best of three.
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/fast/lib.R")
settings <- cfg$identifiability; out <- "experiments/m4_adoption/_out"; ensure_dir(out)

fit_from <- function(outer, R) {                                       # outer: ln tau_p, ln tau_s, ln lR
  sums <- filter_points(matrix(outer, 1), 0, R)$sums; nu0 <- sums[, 3] / sums[, 4]
  closed <- minimize_fast(unname(c(outer, log((sums[, 2] - nu0 * sums[, 3]) / R$n), nu0)), 0, R); screened <- screen_fast(closed$theta, R)
  open <- minimize_fast(screened$theta, screened$omega, R); is_open <- 2 * (closed$value - open$value) >= LR_MIN
  c(if (is_open) open else closed, omega = if (is_open) screened$omega, open = is_open)
}

analyse <- function(job) {
  series <- prepare_series(job$rr); R <- prepare_fast(series); starts <- draw_start_params(settings$n_starts, id_seed(job$id, cfg$seed)); trajectories <- vector("list", nrow(starts))
  rows <- rbindlist(lapply(seq_len(nrow(starts)), function(i) {
    p <- .par_to_theta(.m3_starts(series$priors, series$control)$default); s <- starts[i]
    outer <- if (is.na(s$tau_s)) { d <- .theta_to_par(p); c(-log(d[["kp"]]), -log(d[["ks"]]), log(d[["lR"]])) } else log(c(s$tau_p, s$tau_s, s$lR))
    f <- tryCatch(fit_from(outer, R), error = function(e) NULL); if (is.null(f) || f$value >= 1e11) return(data.table(start = i, ok = FALSE))
    x <- run_predictor(f$theta, f$omega, series$priors$energy_ratio, R, series$control); trajectories[[i]] <<- cbind(x_p = x$x_p, x_s = x$x_s); t <- f$theta
    data.table(start = i, ok = TRUE, conv = 0, objective = f$value, LL_star = -f$value, tau_p = exp(t[1]), tau_s = exp(t[2]), lR = exp(t[3]), lp = series$priors$energy_ratio, nu0 = t[5], sig2 = exp(t[4]),
               jitter_ms = 1000 * sqrt(exp(t[4] + t[3]) * median(series$dy)) / t[5], rmse_ms = NA_real_, share_p = var(x$x_p) / (var(x$x_p) + var(x$x_s)), open = f$open)
  }), fill = TRUE)
  best <- rows[ok == TRUE, min(objective)]; three <- fit_fast(series$dy, series)$value
  cbind(data.table(Dataset = job$ds, SubjectID = job$id, spec = "M4"), ident_metrics(list(table = rows, traj = trajectories), series$priors, cfg),
        missed = three - best, starts_at_best = rows[ok == TRUE, mean(objective < best + 0.1)], open_agree = rows[ok == TRUE, max(mean(open), 1 - mean(open))])
}
INTERVALS <- FALSE
jobs <- unlist(lapply(cfg$datasets, function(ds) { data <- load_dataset(ds, cfg); lapply(pick_subset(data$index, settings$max_recordings, cfg$seed), function(id) list(ds = ds, id = id, rr = data$rr[[id]])) }), recursive = FALSE)
M4 <- rbindlist(drop_failed(map_recordings(jobs, analyse, cfg$cores)), fill = TRUE); saveRDS(M4, file.path(out, "multistart.rds"))

M3 <- read_result("identifiability", cfg)$metrics[spec == "M3"]; stopifnot(setequal(M3$SubjectID, M4$SubjectID))
show <- function(m) m[, .(recordings = .N, starts_ok = sum(n_ok) / sum(n_starts), solutions = median(n_solutions), one_solution = round(mean(n_solutions == 1), 2), solutions_max = max(n_solutions),
                          equivalent_solutions = median(n_solutions_equiv), collapse = round(mean(collapse_frac), 3)), by = .(spec, Dataset)]
options(width = 200); print(rbind(show(M3), show(M4))); print(rbind(show(copy(M3)[, Dataset := "all"]), show(copy(M4)[, Dataset := "all"])))
cat("\nM4: starts that reach the best optimum (0.1), agreement of the gate, and what the three starts of fit_fast() miss (nats)\n")
print(M4[, .(at_best = round(mean(starts_at_best), 3), gate_agrees = round(mean(open_agree), 3), missed_over_0.1 = sum(missed > 0.1), missed_max = signif(max(missed), 3)), by = Dataset])
