# ==============================================================================
# experiments/m4_adoption/shadow.R -- EXPERIMENTAL. The paper's own analysis scripts, unchanged, with M4 in place of M3 (README.md).
#   Rscript experiments/m4_adoption/shadow.R M4           steps 01, 05, 06, 09, 10 and 15; results in _out/M4/
#   Rscript experiments/m4_adoption/shadow.R M3           the same without replacing anything: it must reproduce results/ (check of this script)
#   Rscript experiments/m4_adoption/shadow.R M4 06 15     only these steps
# Production is only read: results/recovery_choice.rds (the recovery definition, chosen on simulations) and data/.
# ==============================================================================
source("analysis/00_setup.R")
args <- commandArgs(trailingOnly = TRUE); model <- match.arg(args[1], c("M3", "M4"))
STEPS <- c("01", "05", "06", "09", "10", "15"); steps <- if (length(args) > 1) args[-1] else STEPS
production <- cfg$paths$results; out <- file.path("experiments/m4_adoption/_out", model); ensure_dir(out)
invisible(file.copy(file.path(production, "recovery_choice.rds"), out, overwrite = TRUE))
cfg$paths$results <- out

if (model == "M4") {
  source("experiments/fast/lib.R"); INTERVALS <- FALSE

  #' M4 of a prepared series (with production's anchor), in the terms that the analysis scripts read.
  #' The vagal-like state includes the oscillator, and so does lambda_P = Var(x_p) / Var(x_s).
  m4_of <- function(series) {
    rr <- series$dy; fit <- fit_fast(rr, series); p <- predict_fast(fit); theta <- as.list(fit$theta[1, ])
    sig2 <- exp(theta$ln_sig2); lp <- series$priors$energy_ratio; oscillator <- if (fit$open) exp(theta$ln_power) else 0
    z <- qnorm(pmin(pmax(p$pit, 1e-12), 1 - 1e-12))
    list(rr = rr, value = fit$value, open = fit$open, f_hz = if (fit$open) fit$shape$omega / (2 * pi) else NA_real_,
         ks = exp(-theta$ln_tau_s), kp = exp(-theta$ln_tau_p), lR = exp(theta$ln_lR), nu0 = theta$nu0, sig2 = sig2, anchor = lp, lp = lp + oscillator, ln_damping = theta$ln_damping,
         jitter = 1000 * sqrt(sig2 * exp(theta$ln_lR) * median(rr)) / theta$nu0, x_p = p$x_p, x_s = p$x_s, v_p = p$v_p, v_s = p$v_s, z = z, gate = p$gate)
  }

  #' Share of M4's calibration that comes from the model itself: the same fit, with neither the adaptive noise nor the recalibration.
  plain_diagnostics <- function(m, series) {
    theta <- c(ln_tau_p = -log(m$kp), ln_tau_s = -log(m$ks), ln_lR = log(m$lR), ln_sig2 = log(m$sig2), nu0 = m$nu0, if (m$open) c(ln_damping = m$ln_damping, ln_power = log(m$lp - m$anchor)))
    pit <- run_filter(theta, shape(if (m$open) 2 * pi * m$f_hz), series, full = TRUE)$pit; z <- qnorm(pmin(pmax(pit, 1e-12), 1 - 1e-12))
    d <- .innovation_diagnostics(structure(list(control = series$control, innovations_diagnostic = z, gate_multiplier = m$gate), class = "spark_fit"))
    c(ks_p = d$ks$p.value, ks_stat = unname(d$ks$statistic), pacf = d$pacf_violations)
  }

  fit_model_fast <- function(dy, priors = spark_priors(), control = spark_control(), verbose = FALSE) {
    dy <- as.numeric(dy[!is.na(dy)]); priors <- extract_spectral_priors(dy, priors, verbose = FALSE)
    series <- list(dy = dy, priors = priors, control = control); m <- m4_of(series); none <- rep(NA_real_, length(dy)); priors$energy_ratio <- m$lp
    structure(list(
      dy = dy, time = cumsum(dy), model_type = "M4", priors = priors, control = control,
      params = list(ks = m$ks, kp = m$kp, lR = m$lR, lp = m$lp, nu0 = m$nu0, sig2 = m$sig2, sig_p = sqrt(2 * m$kp * m$anchor * m$sig2), sig_s = sqrt(2 * m$ks * m$sig2),
                    rr_jitter_ms = m$jitter, anchor = m$anchor, anchor_fast = fast_anchor(dy, priors), open = m$open, f_hz = m$f_hz, plain = plain_diagnostics(m, series)),
      LL_star = -m$value, states = cbind(X_p = m$x_p, X_s = m$x_s, Phase_p = none, Phase_s = none, X_p_var = m$v_p, X_s_var = m$v_s, rr_var = none),
      implied_rr = none, innovations = m$z, innovations_diagnostic = m$z, time_residuals = none, gate_multiplier = m$gate,      # M4's filter returns no phases yet
      opt_raw = list(convergence = NA_integer_, counts = NA_integer_, runs = c(M4 = m$value), chosen = "M4")), class = "spark_fit")            # nor does it report convergence
  }

  fit_variant_m3 <- fit_variant
  fit_variant <- function(series, spec, theta0 = NULL, full = TRUE) {
    if (!identical(spec$name, "M3") || !is.null(theta0)) return(fit_variant_m3(series, spec, theta0, full))
    m <- tryCatch(m4_of(series), error = function(e) NULL); if (is.null(m)) return(list(ok = FALSE, spec = "M4"))
    list(ok = TRUE, spec = "M4", par = m[c("ks", "kp", "lR", "lp")], tau_p = 1 / m$kp, tau_s = 1 / m$ks, objective = m$value, nu0 = m$nu0, sig2 = m$sig2, lp = m$lp,
         rr_jitter_ms = m$jitter, X_p = m$x_p, X_s = m$x_s, X_p_var = m$v_p, X_s_var = m$v_s)
  }

  # This step takes lambda_P from the anchor instead of the fit: read it from the fit, where M4 adds the oscillator
  code <- deparse(blockade_segment_fit, width.cutoff = 500L); from <- "lp <- series$priors$energy_ratio"; stopifnot(sum(grepl(from, code, fixed = TRUE)) == 1)
  blockade_segment_fit <- eval(parse(text = sub(from, "lp <- fit$lp", code, fixed = TRUE)))
}

for (id in steps) {
  code <- readLines(pipeline_step_file <- list.files("analysis", sprintf("^%s_.*\\.R$", id), recursive = TRUE, full.names = TRUE))
  setup <- code == 'source("analysis/00_setup.R")'; stopifnot(sum(setup) == 1)
  log_msg("%s: step %s (%s)", model, id, pipeline_step_file); set.seed(cfg$seed)
  eval(parse(text = code[!setup]), new.env(parent = globalenv()))
}
