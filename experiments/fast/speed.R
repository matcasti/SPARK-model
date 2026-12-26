# ==============================================================================
# experiments/fast/speed.R -- EXPERIMENTAL. How long `combined` and its fast version take, how that grows with the recording, and the live version (README.md).
#   Rscript experiments/fast/speed.R fit|length|live
# One process, on new recordings of the exercise cohort, except `live` (its accuracy uses several).
# ==============================================================================
part <- match.arg(commandArgs(TRUE)[1], c("fit", "length", "live"))
source("analysis/00_setup.R"); source("experiments/fast/lib.R"); INTERVALS <- FALSE; options(width = 160)
D   <- load_dataset("exercise", cfg)
new <- setdiff(names(D$rr), with_seed(cfg$seed, sample(names(D$rr), 120)))
recording <- function(id) as.numeric(na.omit(D$rr[[id]]))
ms <- function(expr) 1000 * system.time(expr)[["elapsed"]]
invisible(predict_beats(fit_fast(recording(new[2]))))                  # warm up

#' `combined` alone, with the steps of fit_variants().
fit_combined <- function(series) {
  map      <- fit_map(series); start <- fit_from_z(map$z, map$cov$laplace, map$P)$theta[1, ]
  if (start[["ln_lR"]] > 5) start <- theta_from_z(map$P$starts[[1]], P = map$P)
  closed   <- fit_shape(shape(), series, list(start))
  screened <- screen_frequency(series, start)
  open     <- fit_shape(shape(screened$omega), series, list(screened$start))
  c(layer(gated(open, closed), plain = c("fit", "states")), recalibrated = TRUE)
}

if (part == "fit") {
  steps <- function(version, prepare, fit, predict, rr) {
    data.table(version, beats = length(rr), prepare = ms(series <- prepare(rr)), fit = ms(found <- fit(series)), predict = ms(predict(found)))
  }
  times <- rbindlist(lapply(new[seq(1, 143, 6)], function(id) {
    rr <- recording(id)
    rbind(steps("combined", prepare_series, fit_combined, predict_beats, rr), steps("fast", fast_series, function(series) fit_fast(series = series), predict_beats, rr))
  }))
  cat("\nMilliseconds per recording\n")
  print(times[, .(recordings = .N, beats = mean(beats), prepare = mean(prepare), fit = mean(fit), predict = mean(predict), total = mean(prepare + fit + predict)), by = version], digits = 3)
}

if (part == "length") {
  source("experiments/candidates/measure.R")
  rr <- round(simulate_case("breathing", 1, 40000)$data$rr, 3)
  cat("\nMilliseconds by length (simulated, resolution of 1 ms)\n")
  print(rbindlist(lapply(c(500, 1000, 2000, 4000, 8000, 16000, 32000), function(n) {
    prepare <- ms(series <- fast_series(rr[1:n])); fit <- ms(fast <- fit_fast(series = series)); predict <- ms(predict_beats(fast))
    data.table(beats = n, distinct = uniqueN(rr[1:n]), prepare, fit, predict, microseconds_per_beat = 1000 * (prepare + fit + predict) / n)
  })), digits = 3)
}

if (part == "live") {                                                  # from beat 121 on, each beat is predicted with what was known before it
  follow <- function(rr, grow) {
    time <- ms({ live <- start_live(rr[1:120], grow); p <- t(vapply(rr[-(1:120)], function(x) add_beat(live, x), numeric(7))) })
    list(p = as.data.table(p), microseconds = 1000 * time / nrow(p))
  }
  runs <- rbindlist(parallel::mclapply(new[seq(1, 143, 24)], function(id) {
    rr <- recording(id); always <- follow(rr, 1); limit <- spark_control()$diag_gate_max
    rbindlist(lapply(c(1, 1.05, 1.1, 1.25, 2), function(grow) {
      x <- if (grow == 1) always else follow(rr, grow); ok <- x$p$gate < limit; error <- function(state) sqrt(mean((x$p[[state]] - always$p[[state]])[ok]^2)) / sd(always$p[[state]][ok])
      data.table(refit_when_longer_by = grow - 1, microseconds_per_beat = x$microseconds, logdens = mean(x$p$logdens[ok]), error_p = error("x_p"), error_s = error("x_s"))
    }))
  }, mc.cores = cfg$cores, mc.preschedule = FALSE))
  cat("\nLive: cost per beat, prediction of the next beat, and difference in the states with refitting after every beat (in SD of the state)\n")
  print(runs[, c(list(recordings = .N), lapply(.SD, mean)), by = refit_when_longer_by], digits = 3)
}
