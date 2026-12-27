# ==============================================================================
# experiments/cir/real.R -- EXPERIMENTAL. M3 vs model C on real recordings (README.md, data split).
#   Rscript experiments/cir/real.R dev|conf
# dev: PRCP, Fantasia windows A/B, the M4e exercise dev sample (seed 21). conf: Fantasia windows E/F, 60 never-used exercise recordings (seed 23).
# Per recording and window: full fits (diagnostics, parameters, LR) and the held-out score of the last 30% from a fit to the first 70%.
# ==============================================================================
phase <- commandArgs(TRUE)[1]; stopifnot(phase %in% c("dev", "conf"))
source("analysis/00_setup.R"); source("experiments/cir/lib.R"); n_cores <- max(1L, min(7L, cfg$cores)); jobs <- list()
add <- function(ds, id, part, rr) jobs[[length(jobs) + 1]] <<- list(ds = ds, id = id, part = part, rr = rr)
if (phase == "dev") { d <- load_dataset("prcp", cfg); for (id in names(d$rr)) add("PRCP", id, "full", d$rr[[id]]) }
d <- load_dataset("fantasia", cfg); wins <- if (phase == "dev") list(A = c(600, 1200), B = c(1200, 1800)) else list(E = c(4800, 5400), F = c(5400, 6000))
for (id in names(d$rr)) for (w in names(wins)) add(paste("Fantasia", if (substr(id, 3, 3) == "y") "young" else "older"), id, w,
                                                    window_rec(d$rec_full[[id]], start_s = wins[[w]][1], duration_s = diff(wins[[w]]))$rr)
d <- load_dataset("exercise", cfg); ids <- names(d$rr); set.seed(21); dev_ids <- sort(sample(ids, 60)); set.seed(22); m4e_conf <- sort(sample(setdiff(ids, dev_ids), 60))
ex <- if (phase == "dev") dev_ids else { set.seed(23); sort(sample(setdiff(ids, c(dev_ids, m4e_conf)), 60)) }
for (id in ex) add("Exercise", id, "full", d$rr[[id]])
run <- function(job) { dy <- prepare_series(job$rr)$dy; series <- prepare_series(dy); fb <- fit_both(series); if (is.null(fb)) return(NULL)
  fits <- rbindlist(lapply(Filter(Negate(is.null), fb), function(m) cbind(data.table(ds = job$ds, id = job$id, part = job$part, n = length(dy)), m$row)), fill = TRUE)
  h <- tryCatch(heldout_both(dy, series$control), error = function(e) NULL)
  list(fits = fits, held = if (is.null(h)) NULL else data.table(ds = job$ds, id = job$id, part = job$part, M3 = h[["M3"]], C = h[["C"]])) }
log_msg("CIR real (%s): %d jobs", phase, length(jobs)); res <- drop_failed(map_recordings(jobs, run, n_cores), "job")
R <- list(fits = rbindlist(lapply(res, `[[`, "fits"), fill = TRUE), held = rbindlist(lapply(res, `[[`, "held")))
saveRDS(R, sprintf("experiments/cir/_out/real_%s.rds", phase)); log_msg("saved real_%s.rds (%d fits)", phase, nrow(R$fits))
