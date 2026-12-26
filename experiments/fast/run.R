# ==============================================================================
# experiments/fast/run.R -- EXPERIMENTAL. The fast version on the confirmation recordings of `variants`, with the same rubric (README.md).
#   Rscript experiments/variants/run.R confirmation sim|real   (first, both)
#   Rscript experiments/fast/run.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/fast/lib.R"); source("experiments/candidates/measure.R"); source("experiments/candidates/rubric.R")
out <- "experiments/fast/_out"; ensure_dir(out); options(width = 200)
saved <- function(folder, data) readRDS(file.path("experiments", folder, "_out", paste0(data, "_confirmation.rds")))
fit   <- function(rr) { t <- system.time(f <- fit_fast(rr))[["elapsed"]]; structure(list(fast = f), seconds = c(fast = t)) }

jobs <- CJ(i = 61:100, case = CASES, sorted = FALSE)
run_jobs(nrow(jobs), function(k) score_simulated(jobs$case[k], jobs$i[k], fit), file.path(out, "sim_confirmation.rds"))
INTERVALS <- FALSE
D <- load_dataset("exercise", cfg); ids <- setdiff(names(D$rr), with_seed(cfg$seed, sample(names(D$rr), 120)))
run_jobs(length(ids), function(k) score_real(ids[k], D$rr[[ids[k]]], "exercise", fit), file.path(out, "real_confirmation.rds"))


# ---- The rubric of `candidates` --------------------------------------------------------------------------------------------------
MODELS <- c("production", "winner", "combined", "fast")
both   <- function(data) {
  x <- saved("variants", data); y <- saved("fast", data)
  list(scores = rbind(x$scores, y$scores)[model %in% MODELS], seconds = c(colMeans(x$seconds[, MODELS[1:3], with = FALSE]), colMeans(y$seconds[, .(fast)])))
}
SIM <- both("sim"); REAL <- both("real"); S <- prepare_sim(SIM$scores); R <- REAL$scores
value  <- measure(S, R, c(5, 7, 7, 7), SIM$seconds); points <- to_points(value); rownames(value) <- rownames(points) <- MODELS
cat("\nMeasured values\n"); print(round(t(value), 4)); cat("\nPoints\n"); print(round(t(points), 2)); cat("\nTotal\n"); print(round(total(points), 2))

# ---- Recording by recording ----------------------------------------------------------------------------------------------------------
cat("\nDifference with `combined`, recording by recording: median, 95%, 99% and maximum of its absolute value\n")
compare <- function(d, by, columns) {
  a <- d[model == "combined"]; b <- d[model == "fast"][a, on = by]
  t(vapply(columns, function(x) quantile(abs(b[[x]] - a[[x]]), c(0.5, 0.95, 0.99, 1), na.rm = TRUE), numeric(4)))
}
print(signif(compare(S, c("case", "i", "window"), c("tau_p", "tau_s", "lower_p", "upper_p", "log_p", "log_s", "logdens", "opened")), 2))
print(signif(compare(R, "id", c("tau_p_full", "tau_s_full", "seen", "unseen_last", "opened")), 2))
