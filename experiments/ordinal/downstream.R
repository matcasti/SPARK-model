# ==============================================================================
# experiments/ordinal/downstream.R -- EXPERIMENTAL. The paper's pipeline (01 fit, 05 PRCP, 06 Fantasia incl. test-retest, 09 exercise) re-run with the
# ordinal anchor in place of the wavelet anchor; nothing else changes. Results go to experiments/ordinal/_out/alt_results (the production results/
# folder is only read). Compare with compare_downstream() at the end.
#   Rscript experiments/ordinal/downstream.R     (from the repository root, after sim.R: needs _out/models.rds)
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/features/lib.R"); source("experiments/ordinal/lib.R")
mO <- readRDS("experiments/ordinal/_out/models.rds")$O
alt <- "experiments/ordinal/_out/alt_results"; dir.create(alt, recursive = TRUE, showWarnings = FALSE)
for (f in list.files(cfg$paths$results, pattern = "\\.rds$", full.names = TRUE)) file.copy(f, alt, overwrite = TRUE)   # inputs the scripts may read
cfg$paths$results <- alt

# ---- the ordinal anchor replaces energy_ratio wherever the pipeline computes the spectral priors ---------------------------------------------------------
.extract_wavelet <- extract_spectral_priors
extract_spectral_priors <- function(dy, priors = spark_priors(), verbose = TRUE) {
  p <- .extract_wavelet(dy, priors, verbose); p$energy_ratio_wavelet <- p$energy_ratio
  p$energy_ratio <- exp(mO(as.data.table(t(ordinal_features(as.numeric(dy[!is.na(dy)]))))))
  p
}

# ---- 01: fit every dataset -----------------------------------------------------------------------------------------------------------------------------
for (dataset in cfg$datasets) {
  data <- load_dataset(dataset, cfg); fits <- fit_dataset(data$rec, dataset, cfg)
  fits$index <- data$index[SubjectID %in% fits$summary$SubjectID]; write_result(fits, paste0("fit_", dataset), cfg)
  log_msg("%s (ordinal anchor): %d/%d converged", dataset, sum(fits$summary$Converged), nrow(fits$summary))
}

# ---- 05, 06, 09: the dataset analyses, unchanged (their first line, the setup, is skipped so that the override and the results path stay) --------------
for (s in c("analysis/datasets/05_prcp.R", "analysis/datasets/06_fantasia.R", "analysis/datasets/09_exercise.R")) {
  code <- readLines(s); code <- code[!grepl('^source\\("analysis/00_setup.R"\\)', code)]
  log_msg("Running %s with the ordinal anchor", s); eval(parse(text = code), envir = globalenv())
}
log_msg("done")
