# ==============================================================================
# experiments/variants/run.R -- EXPERIMENTAL. The variants on simulated and real recordings (README.md).
#   Rscript experiments/variants/run.R development|confirmation sim|real
# Development: recordings that `candidates` had already used, where the best variant is chosen. Confirmation: recordings that it never saw.
# ==============================================================================
arguments <- commandArgs(TRUE)
source("analysis/00_setup.R"); source("experiments/variants/lib.R"); source("experiments/candidates/measure.R")
stage <- match.arg(arguments[1], c("development", "confirmation")); data <- match.arg(arguments[2], c("sim", "real"))
out <- "experiments/variants/_out"; ensure_dir(out)
fit  <- function(rr) fit_variants(rr, if (stage == "development") VARIANTS else CONFIRMED)
file <- file.path(out, sprintf("%s_%s.rds", data, stage))

if (data == "sim") {
  jobs <- CJ(i = if (stage == "development") 1:20 else 61:100, case = CASES, sorted = FALSE)
  run_jobs(nrow(jobs), function(k) score_simulated(jobs$case[k], jobs$i[k], fit), file)
} else {
  INTERVALS <- FALSE
  D <- load_dataset("exercise", cfg)
  used <- with_seed(cfg$seed, sample(names(D$rr), 120))               # by `candidates`
  ids  <- if (stage == "development") used[1:60] else setdiff(names(D$rr), used)
  run_jobs(length(ids), function(k) score_real(ids[k], D$rr[[ids[k]]], "exercise", fit), file)
}
