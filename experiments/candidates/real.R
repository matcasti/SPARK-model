# ==============================================================================
# experiments/candidates/real.R -- EXPERIMENTAL. Production and the ten candidates on real recordings (README.md).
#   Rscript experiments/candidates/real.R [dataset, default exercise] [number of recordings, default all]
# ==============================================================================
arguments <- commandArgs(TRUE)
source("analysis/00_setup.R"); source("experiments/candidates/lib.R"); source("experiments/candidates/measure.R")
dataset <- c(arguments, "exercise")[1]; n_max <- as.integer(c(arguments[-1], 1e6)[1])
out <- "experiments/candidates/_out"; ensure_dir(out); INTERVALS <- FALSE

D <- load_dataset(dataset, cfg)
ids <- names(D$rr); ids <- with_seed(cfg$seed, sample(ids, min(n_max, length(ids))))
run_jobs(length(ids), function(k) score_real(ids[k], D$rr[[ids[k]]], dataset), file.path(out, sprintf("real_%s_%d.rds", dataset, length(ids))))
