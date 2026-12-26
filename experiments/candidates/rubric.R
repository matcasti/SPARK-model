# ==============================================================================
# experiments/candidates/rubric.R -- EXPERIMENTAL. The rubric: every item that matters gets a score, and the scores a total of 100 (README.md).
#   measure()     the value of every item for every model in MODELS (the first one must be production)
#   to_points()   0 to 10 points per item; production has 5 by construction, so its total is 50
#   total()       the weighted total
# Written after the runs of `candidates` (post hoc).
# ==============================================================================

# One row per item: its group, its weight, and the change from production that is worth one point.
RUBRIC <- fread("
item;                     group;          weight; one_point; meaning
unseen_beats;             fit;            15;     0.02;      nats per beat on the 30% not used in the fit (real)
calibration;              fit;            5;      0.10;      share of recordings that pass Kolmogorov-Smirnov (real)
correlation;              fit;            5;      1;         partial autocorrelations out of their limits, of 40 (real)
vagal_state;              states;         10;     0.05;      log error of x_p (simulated)
sympathetic_state;        states;         10;     0.05;      log error of x_s (simulated)
state_intervals;          states;         5;      0.05;      distance of the coverage of the states from 95% (simulated)
tau_p;                    time constants; 6;      0.10;      log of the mean error of ln tau_p (simulated)
tau_s;                    time constants; 4;      0.10;      log of the mean error of ln tau_s (simulated)
tau_intervals;            time constants; 5;      0.05;      distance of the coverage of both tau from 95% (simulated)
worst_situation;          robustness;     5;      0.10;      log error of the states in the situation where it is worst (simulated)
failures;                 robustness;     5;      0.05;      recordings with an error over 1.5 times that of production, minus the opposite (simulated)
artifacts;                robustness;     5;      0.10;      log change of the states when artifacts are added (real)
repeat_real;              repeatability;  5;      0.05;      ICC of ln tau between the first and the last 70% (real)
repeat_simulated;         repeatability;  5;      0.05;      ICC of ln tau between two halves of a stationary recording (simulated)
exercise;                 physiology;     5;      0.10;      recordings where vagal tone falls, sympathetic rises, and vagal goes first (real)
parameters;               simplicity;     3;      1;         number of parameters
time;                     simplicity;     2;      1.10;      log of the computing time (3 times = 1 point)
", sep = ";")
RUBRIC[, c("item", "group", "meaning") := lapply(.SD, trimws), .SDcols = c("item", "group", "meaning")]
HIGHER_IS_BETTER <- c("unseen_beats", "calibration", "repeat_real", "repeat_simulated", "exercise")
VAGAL_SHARE_MIN <- 0.1                                                # a vagal response below 10% of the total is counted as absent


icc <- function(a, b) { m <- (a + b) / 2; between <- 2 * var(m); within <- mean((a - b)^2) / 2; (between - within) / (between + within) }
by_model <- function(d) setNames(d$V1, d$model)[MODELS]


# ---- The value of every item for every model ----------------------------------------------------------------------
prepare_sim <- function(S) {
  S <- copy(S)[, key := paste(case, i, window)]
  base <- S[model == "production", .(key, base_p = rmse_p, base_s = rmse_s)]
  S <- base[S, on = "key"]
  S[, `:=`(log_p = log(rmse_p / base_p), log_s = log(rmse_s / base_s), error_p = abs(tau_p - true_p), error_s = abs(tau_s - true_s),
           hit_p = true_p >= lower_p & true_p <= upper_p, hit_s = true_s >= lower_s & true_s <= upper_s)]
}

measure_sim <- function(S) {
  situations <- S[, lapply(.SD, mean), by = .(model, case), .SDcols = c("log_p", "log_s", "inside_p", "inside_s", "error_p", "error_s", "hit_p", "hit_s")]
  halves <- dcast(S[case %in% S[window == "2", unique(case)] & model %in% MODELS], model + case + i ~ window, value.var = c("tau_p", "tau_s"))
  repeats <- halves[, .(p = icc(tau_p_1, tau_p_2), s = icc(tau_s_1, tau_s_2)), by = .(model, case)]
  known <- situations[!grepl("physiological", case)]
  data.table(model = MODELS,
    vagal_state       = by_model(situations[, mean(log_p), by = model]),
    sympathetic_state = by_model(situations[, mean(log_s), by = model]),
    state_intervals   = by_model(known[, mean(abs(c(inside_p, inside_s) - 0.95)), by = model]),
    tau_p             = by_model(known[, log(mean(error_p)), by = model]),
    tau_s             = by_model(known[, log(mean(error_s)), by = model]),
    tau_intervals     = by_model(known[, mean(abs(c(hit_p, hit_s) - 0.95)), by = model]),
    worst_situation   = by_model(situations[, max((log_p + log_s) / 2), by = model]),
    failures          = by_model(S[, mean(pmax(log_p, log_s) > log(1.5)) - mean(pmin(log_p, log_s) < -log(1.5)), by = model]),
    repeat_simulated  = by_model(repeats[, mean(c(p, s)), by = model]))
}

measure_real <- function(R) {
  plausible <- function(change_p, change_s, half_p, half_s) {
    share <- -change_p / (change_s - change_p)
    change_p < 0 & change_s > 0 & share >= VAGAL_SHARE_MIN & !is.na(half_p) & (is.na(half_s) | half_p < half_s)
  }
  data.table(model = MODELS,
    unseen_beats = by_model(R[, mean((unseen_last + unseen_first) / 2), by = model]),
    calibration  = by_model(R[, mean(ks_pass), by = model]),
    correlation  = by_model(R[, mean(pacf_out), by = model]),
    artifacts    = by_model(R[, mean(log(c(median(artifact_p), median(artifact_s)))), by = model]),
    repeat_real  = by_model(R[, mean(c(icc(tau_p_first, tau_p_last), icc(tau_s_first, tau_s_last))), by = model]),
    exercise     = by_model(R[!is.na(change_p), mean(plausible(change_p, change_s, half_p, half_s)), by = model]))
}

#' Matrix models x items. `parameters` and `seconds` have one value per model.
measure <- function(S, R, parameters, seconds) {
  value <- cbind(measure_sim(S), measure_real(R)[, -"model"], parameters = parameters, time = log(seconds))
  as.matrix(value[, RUBRIC$item, with = FALSE])
}

#' 0 to 10 points per item: 5 is production, and each `one_point` of improvement adds one.
to_points <- function(value) {
  sign <- ifelse(RUBRIC$item %in% HIGHER_IS_BETTER, 1, -1)
  gain <- sweep(sweep(value, 2, value[1, ]), 2, sign / RUBRIC$one_point, "*")
  pmin(pmax(5 + gain, 0), 10)
}
total <- function(points, weight = RUBRIC$weight) setNames(as.numeric(points %*% weight) * 10 / sum(weight), MODELS)
