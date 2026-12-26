# ==============================================================================
# experiments/variants/lib.R -- EXPERIMENTAL (not part of the pipeline or the manuscript).
#
#   fit_variants()    production, the winner of `candidates` and its variants, fitted to one recording
#   predict_beats()   as in `candidates`, also for a mixture of fits, and with predictions that learn the shape of their errors
#
# A variant is the winner (M3 + gated respiratory oscillator + adaptive noise scale) with one piece changed. New fields of its shape:
#   memory    half-life of the adaptive scale, in beats
#   drives    which drives it scales: "both" or "vagal"
#   plain     what ignores the adaptive scale: "fit", "states", or both; the predictions always use it
#   damping   fixed damping of the oscillator (1/s); NULL: estimated
#   tails     degrees of freedom of the Student-t predictions; NULL: normal
# Source after analysis/00_setup.R.
# ==============================================================================
source("experiments/candidates/lib.R")

TAILS   <- 7                                                          # degrees of freedom: kurtosis of 5, that of the winner's errors
DAMPING <- 0.2                                                        # 1/s, centre of the prior of the damping
FINE_FREQUENCIES <- seq(0.12, 0.45, by = 0.01)                        # Hz
BINS         <- 10                                                    # of the histogram of past PIT values ("recalibrated")
PRIOR_BEATS  <- 20                                                    # beats that each bin starts with

VARIANTS <- c("production", "winner", "memory 10", "vagal scale", "fine frequency", "fixed damping", "no gate", "averaged choices",
              "plain states", "plain fit and states", "heavy tails", "recalibrated", "combined", "combined, 6 parameters")
CONFIRMED <- setdiff(VARIANTS, c("memory 10", "vagal scale", "fixed damping"))   # slow, and no better than the winner in development


# ---- The filter of `candidates`, with the new fields -----------------------------------------------------------------
candidate_names     <- theta_names
candidate_filter    <- run_filter
candidate_objective <- objective
candidate_predict   <- predict_beats

noise_scale <- function(z, gate, sh, control) {
  memory <- if (is.null(sh$memory)) HALF_LIFE else sh$memory
  scale  <- adaptive_scale(z, gate, memory, control$diag_gate_max)
  cbind(scale, if (identical(sh$drives, "vagal")) 1 else scale)
}

theta_names <- function(sh) setdiff(candidate_names(sh), if (!is.null(sh$damping)) "ln_damping")
complete    <- function(theta, sh) if (is.null(sh$damping)) theta else c(theta[names(theta) != "ln_damping"], ln_damping = log(sh$damping))
objective   <- function(theta, sh, series, gate) candidate_objective(complete(theta, sh), sh, series, gate)

#' Student-t predictions with the same variance as the normal ones.
heavy_tails <- function(p, df) {
  stretch <- sqrt(df / (df - 2)); z <- qnorm(pmin(pmax(p$pit, 1e-12), 1 - 1e-12))
  p$logdens <- p$logdens + dt(p$error * stretch, df, log = TRUE) + log(stretch) - dnorm(p$error, log = TRUE)
  p$pit     <- pt(z * stretch, df)
  p
}

run_filter <- function(theta, sh, series, rr = series$dy, gate = gate_multiplier(rr, series$control), full = FALSE) {
  theta <- complete(theta, sh)
  run <- function(adaptive) candidate_filter(theta, modifyList(sh, list(adaptive = adaptive)), series, rr, gate, full)
  if (!full) return(run(sh$adaptive && !"fit" %in% sh$plain))

  p <- run(sh$adaptive)
  states <- c("x_p", "x_s", "v_p", "v_s")
  if (sh$adaptive && "states" %in% sh$plain) p[states] <- run(FALSE)[states]
  if (is.null(sh$tails)) p else heavy_tails(p, sh$tails)
}

#' Correct each prediction with the histogram of the PIT values of the previous beats, which is flat when predictions are calibrated.
recalibrate <- function(p, limit) {
  n <- nrow(p); bin <- pmin(floor(p$pit * BINS) + 1, BINS); here <- cbind(seq_len(n), bin)
  hits  <- outer(bin, seq_len(BINS), `==`) * (p$gate < limit)
  share <- rbind(0, apply(hits, 2, cumsum)[-n, ]) + PRIOR_BEATS
  share <- share / rowSums(share)
  below <- cbind(0, t(apply(share, 1, cumsum)))
  p[, `:=`(logdens = logdens + log(share[here] * BINS), pit = below[here] + share[here] * (pit * BINS - bin + 1))][]
}

#' A mixture of fits predicts with the mixture of their predictions.
predict_mixture <- function(fit, rr) {
  runs <- lapply(fit$parts, candidate_predict, rr = rr)
  column   <- function(name) vapply(runs, `[[`, numeric(length(rr)), name)
  average  <- function(name) as.numeric(column(name) %*% fit$weight)
  variance <- function(x, v) average(v) + as.numeric(column(x)^2 %*% fit$weight) - average(x)^2
  data.table(logdens = log(pmax(as.numeric(exp(column("logdens")) %*% fit$weight), 1e-300)), pit = average("pit"),
             x_p = average("x_p"), x_s = average("x_s"), v_p = variance("x_p", "v_p"), v_s = variance("x_s", "v_s"), gate = runs[[1]]$gate)
}

predict_beats <- function(fit, rr = fit$series$dy) {
  p <- if (is.null(fit$parts)) candidate_predict(fit, rr) else predict_mixture(fit, rr)
  if (isTRUE(fit$recalibrated)) recalibrate(p, fit$series$control$diag_gate_max) else p
}


# ---- Fits ----------------------------------------------------------------------------------------------------------------
#' The same estimates, with another use of the adaptive scale or of the predictions.
layer <- function(fit, ...) { fit$shape <- modifyList(fit$shape, list(adaptive = TRUE, ...)); fit }

#' The best frequency and power on a fine grid with everything else fixed: one evaluation each, instead of one fit each. Gives the start of the fit.
screen_frequency <- function(series, theta) {
  gate  <- gate_multiplier(series$dy, series$control)
  grid  <- CJ(omega = 2 * pi * FINE_FREQUENCIES, ln_power = log(c(0.01, 0.1, 1)))
  start <- function(k) c(theta, ln_damping = log(DAMPING), ln_power = grid$ln_power[k])
  value <- vapply(seq_len(nrow(grid)), function(k) objective(start(k), shape(grid$omega[k]), series, gate), 0)
  best  <- which.min(value)
  list(omega = grid$omega[best], start = start(best))
}

#' Instead of choosing the frequency and whether the oscillator opens, average over those choices by their posterior weight.
#' The closed model has the prior weight that makes it as likely as the open one at the threshold of the gate.
average_choices <- function(fits, simple) {
  value  <- c(simple$value - LR_MIN / 2, vapply(fits, `[[`, 0, "value"))
  weight <- exp(min(value) - value); keep <- weight > 1e-3 * sum(weight); weight <- weight[keep] / sum(weight[keep])
  parts  <- c(list(simple), fits)[keep]
  ln_tau <- vapply(parts, `[[`, numeric(2), "ln_tau")
  se     <- vapply(parts, function(part) (part$upper - part$ln_tau) / 1.96, numeric(2))
  mean   <- as.numeric(ln_tau %*% weight); spread <- sqrt(as.numeric((se^2 + ln_tau^2) %*% weight) - mean^2)
  list(parts = parts, weight = weight, series = simple$series, ln_tau = mean, lower = mean - 1.96 * spread, upper = mean + 1.96 * spread, open = weight[1] < 0.5)
}

#' Production, the winner and its variants (those in `models`) for one RR series, with the seconds that each needs on its own.
fit_variants <- function(rr, models = VARIANTS) {
  clock <- c()
  timed <- function(name, expr) { clock[[name]] <<- system.time(value <- expr)[["elapsed"]]; value }
  series <- prepare_series(rr); fits <- list()

  map   <- timed("map", fit_map(series))
  fits$production <- fit_from_z(map$z, map$cov$laplace, map$P)
  start <- fits$production$theta[1, ]; dispersed <- lapply(map$P$starts, theta_from_z, P = map$P)
  if (start[["ln_lR"]] > 5) start <- dispersed[[1]]
  m3    <- timed("m3", fit_shape(shape(), series, list(start)))

  # The winner, as in `candidates`: the frequency from the oscillator without the scale, then both together
  scaled <- function(name, ...) {
    sh <- modifyList(shape(adaptive = TRUE), list(...))
    simple <- timed(paste(name, "simple"), fit_shape(sh, series, c(list(start), dispersed)))
    both   <- timed(name, fit_shape(modifyList(sh, list(omega = grid$shape$omega)), series, add_oscillator_start(simple$theta[1, ])))
    list(both = both, simple = simple)
  }
  oscillators <- timed("grid", Filter(Negate(is.null), lapply(2 * pi * FREQUENCIES, function(omega) fit_shape(shape(omega), series, add_oscillator_start(start)))))
  grid   <- oscillators[[which.min(vapply(oscillators, `[[`, 0, "value"))]]
  winner <- scaled("winner")
  fits$winner       <- gated(winner$both, winner$simple)
  fits[["no gate"]] <- winner$both

  # Changes in the scale
  rescaled <- function(name, ...) { fit <- scaled(name, ...); gated(fit$both, fit$simple) }
  if ("memory 10"   %in% models) fits[["memory 10"]]   <- rescaled("memory 10", memory = 10)
  if ("vagal scale" %in% models) fits[["vagal scale"]] <- rescaled("vagal scale", drives = "vagal")

  # Changes in the oscillator
  if ("fixed damping" %in% models) {
    fixed <- timed("fixed damping", fit_shape(modifyList(winner$both$shape, list(damping = DAMPING)), series, add_oscillator_start(winner$simple$theta[1, ])[1]))
    fits[["fixed damping"]] <- gated(fixed, winner$simple)
  }
  screened <- timed("screen", screen_frequency(series, start))
  fine <- timed("fine frequency", fit_shape(shape(screened$omega, adaptive = TRUE), series, list(replace(screened$start, names(start), winner$simple$theta[1, names(start)]))))
  fits[["fine frequency"]] <- gated(fine, winner$simple)

  # Changes in what the scale and the predictions do
  plain <- gated(grid, m3)
  fits[["plain states"]]         <- layer(fits$winner, plain = "states")
  fits[["plain fit and states"]] <- layer(plain, plain = c("fit", "states"))
  fits[["heavy tails"]]          <- layer(fits$winner, tails = TAILS)
  fits[["recalibrated"]]         <- c(fits$winner, recalibrated = TRUE)
  averaged <- average_choices(oscillators, m3)
  averaged$parts <- lapply(averaged$parts, layer, plain = c("fit", "states"))
  fits[["averaged choices"]]     <- averaged

  # The changes that looked best in the exploration, together: fine frequency, scale only in the predictions, and recalibrated
  combine <- function(name, sh, start) {
    fit <- gated(timed(name, fit_shape(sh, series, list(start))), m3)
    c(layer(fit, plain = c("fit", "states")), recalibrated = TRUE)
  }
  fits[["combined"]]               <- combine("combined", shape(screened$omega), screened$start)
  fits[["combined, 6 parameters"]] <- combine("combined, 6 parameters", modifyList(shape(screened$omega), list(damping = DAMPING)),
                                              screened$start[names(screened$start) != "ln_damping"])

  t <- as.list(clock); base <- t$map + t$m3 + t$grid
  whole <- function(name) t$map + t$grid + t[[name]] + t[[paste(name, "simple")]]
  seconds <- c(production = t$map, winner = whole("winner"), "memory 10" = whole("memory 10"), "vagal scale" = whole("vagal scale"),
               "fine frequency" = t$map + t$screen + t[["winner simple"]] + t[["fine frequency"]], "fixed damping" = t$map + t$grid + t[["winner simple"]] + t[["fixed damping"]],
               "no gate" = whole("winner"), "averaged choices" = base, "plain states" = whole("winner"), "plain fit and states" = base,
               "heavy tails" = whole("winner"), "recalibrated" = whole("winner"),
               "combined" = t$map + t$m3 + t$screen + t$combined, "combined, 6 parameters" = t$map + t$m3 + t$screen + t[["combined, 6 parameters"]])
  structure(fits[models], seconds = seconds[models])
}
