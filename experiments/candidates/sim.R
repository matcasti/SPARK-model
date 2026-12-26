# ==============================================================================
# experiments/candidates/sim.R -- EXPERIMENTAL. Production and the ten candidates on simulated recordings with known states (README.md).
#   Rscript experiments/candidates/sim.R [recordings per case, default 100]
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/candidates/lib.R"); source("experiments/candidates/measure.R")
out <- "experiments/candidates/_out"; ensure_dir(out)
n_per_case <- as.integer(c(commandArgs(TRUE), 100L)[1])

jobs <- CJ(i = seq_len(n_per_case), case = CASES, sorted = FALSE)
run_jobs(nrow(jobs), function(k) score_simulated(jobs$case[k], jobs$i[k]), file.path(out, sprintf("sim_%d.rds", n_per_case)))
