# ==============================================================================
# experiments/candidates/score.R -- EXPERIMENTAL. The rubric: every item that matters gets a score, and the scores a total of 100 (README.md).
#   Rscript experiments/candidates/score.R
# Everything here was written after the runs (post hoc). Production scores 5 of 10 in every item by construction, so its total is 50.
# ==============================================================================
source("analysis/00_setup.R")
MODELS <- c("production", "two-stage", "hybrid", "averaged", "adaptive", "oscillator", "oscillator?", "oscillator? + adaptive",
            "amplitude", "amplitude + oscillator", "regimes? + oscillator?")
out <- "experiments/candidates/_out"; options(width = 230)
newest <- function(pattern) { f <- list.files(out, pattern, full.names = TRUE); readRDS(f[which.max(file.mtime(f))]) }
SIM <- newest("^sim_"); REAL <- newest("^real_exercise_")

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
PARAMETERS <- c(5, 5, 5, 5, 5, 7, 7, 7, 7, 9, 11)                    # with the anchor known; the gated models count what they may use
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

#' Time of each model: the steps of fit_models() that it needs.
computing_time <- function(seconds) {
  t <- as.list(colMeans(seconds[, .(map, blocks, averaged, m3, adaptive, oscillator, both = `oscillator + adaptive`, amplitude, amp_osc = `amplitude + oscillator`, regimes)]))
  with(t, c(map, blocks, map + blocks, map + averaged, map + adaptive, map + oscillator, map + m3 + oscillator, map + m3 + adaptive + oscillator + both,
            map + amplitude, map + oscillator + amp_osc, map + m3 + oscillator + regimes))
}

measure <- function(S, R) {
  value <- cbind(measure_sim(S), measure_real(R)[, -"model"], parameters = PARAMETERS, time = log(computing_time(SIM$seconds)))
  as.matrix(value[, RUBRIC$item, with = FALSE])
}

#' 0 to 10 points per item: 5 is production, and each `one_point` of improvement adds one.
to_points <- function(value) {
  sign <- ifelse(RUBRIC$item %in% HIGHER_IS_BETTER, 1, -1)
  gain <- sweep(sweep(value, 2, value[1, ]), 2, sign / RUBRIC$one_point, "*")
  pmin(pmax(5 + gain, 0), 10)
}
total <- function(points, weight = RUBRIC$weight) setNames(as.numeric(points %*% weight) * 10 / sum(weight), MODELS)


# ---- Result ---------------------------------------------------------------------------------------------------------
S <- prepare_sim(SIM$scores); R <- REAL$scores
cat(sprintf("\n%d simulated windows of %d situations, %d real recordings\n", S[, uniqueN(key)], uniqueN(S$case), uniqueN(R$id)))
value <- measure(S, R); points <- to_points(value); rownames(value) <- rownames(points) <- MODELS
show <- function(M, digits) print(noquote(t(apply(M, 2, function(x) formatC(x, digits = digits, format = "f")))) |> `colnames<-`(abbreviate(MODELS, 14)))
cat("\nMeasured values\n");      show(value, 3)
cat("\nPoints (0 to 10; production = 5)\n"); show(points, 1)
group_total <- t(rowsum(t(sweep(points, 2, RUBRIC$weight / 10, "*")), RUBRIC$group, reorder = FALSE))
cat("\nTotal, of 100\n"); print(round(cbind(group_total, total = rowSums(group_total))[order(-rowSums(group_total)), ], 1))

# ---- Does the winner depend on the choices? ----------------------------------------------------------------------------
draw_weights <- function() { w <- rexp(nrow(RUBRIC)); w / sum(w) }
resample <- function() {
  recordings <- unique(S[, .(case, i)]); draw <- recordings[, .(i = sample(i, .N, replace = TRUE)), by = case][, copy := seq_len(.N)]
  s <- S[draw, on = .(case, i), allow.cartesian = TRUE][, i := copy]
  ids <- sample(unique(R$id), replace = TRUE)
  total(to_points(measure(s, R[data.table(id = ids, copy = seq_along(ids)), on = "id", allow.cartesian = TRUE])))
}
set.seed(cfg$seed)
weights <- replicate(5000, total(points, draw_weights()))
samples <- replicate(500, resample())
ranks   <- apply(value * rep(ifelse(RUBRIC$item %in% HIGHER_IS_BETTER, 1, -1), each = nrow(value)), 2, rank)
first   <- function(M) table(factor(MODELS[apply(M, 2, which.max)], MODELS)) / ncol(M)
versions <- data.table(model = MODELS, total = total(points), low = apply(samples, 1, quantile, 0.025), high = apply(samples, 1, quantile, 0.975),
  first_resampled = as.numeric(first(samples)), first_any_weights = as.numeric(first(weights)), above_production = rowMeans(weights > 50 + 1e-9),
  equal_weights = total(points, rep(1, nrow(RUBRIC))), mean_rank = as.numeric(ranks %*% RUBRIC$weight) / 100,
  only_simulated = total(points, RUBRIC$weight * !grepl("real", RUBRIC$meaning)), only_real = total(points, RUBRIC$weight * grepl("real", RUBRIC$meaning)))
cat("\nHow firm is the order? (low/high: 95% bootstrap over recordings; first_*: share of draws in which the model is first)\n")
print(versions[order(-total)][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
cat("\nTotal if a point costs half, twice or three times as much, and if every weight moves at random by up to 50%\n")
at_scale <- function(k) total(to_points(value[1, col(value)] + (value - value[1, col(value)]) / k))
nearby   <- replicate(5000, total(points, RUBRIC$weight * runif(nrow(RUBRIC), 0.5, 1.5)))
print(round(cbind(half = at_scale(0.5), twice = at_scale(2), three_times = at_scale(3), first_nearby_weights = first(nearby)), 2))
cat("\nTotal without each group\n")
print(round(sapply(unique(RUBRIC$group), function(g) total(points, RUBRIC$weight * (RUBRIC$group != g))), 1))

# ---- Where each model gains and loses --------------------------------------------------------------------------------------
cell <- function(d, a, b) dcast(d[, .(v = sprintf("%+.0f / %+.0f", 100 * (exp(mean(get(a))) - 1), 100 * (exp(mean(get(b))) - 1))), by = .(case, model)], case ~ factor(model, MODELS), value.var = "v")
cat("\nError of the states against production, % (x_p / x_s)\n"); print(cell(S, "log_p", "log_s"))
known <- S[!grepl("physiological", case)]
cat("\nMean error of ln tau (tau_p / tau_s)\n"); print(dcast(known[, .(v = sprintf("%.2f / %.2f", mean(error_p), mean(error_s))), by = .(case, model)], case ~ factor(model, MODELS), value.var = "v"))
cat("\nShare of recordings where the extension opened\n"); print(dcast(S[model %in% MODELS[c(3, 7, 8, 11)], mean(opened), by = .(case, model)], case ~ model, value.var = "V1"), digits = 2)
gain <- merge(R, R[model == "production", .(id, b1 = unseen_last, b2 = unseen_first)], by = "id")[, g := (unseen_last + unseen_first - b1 - b2) / 2]
cat("\nReal recordings\n")
print(gain[, .(gain = round(mean(g), 3), se = round(sd(g) / sqrt(.N), 3), better = round(mean(g > 0), 2), ks = round(mean(ks_pass), 2), pacf = round(mean(pacf_out), 1), opened = round(mean(opened), 2),
               tau_p = round(exp(median(tau_p_full)), 1), tau_s = round(exp(median(tau_s_full))), vagal = round(median(change_p, na.rm = TRUE), 2), sympathetic = round(median(change_s, na.rm = TRUE), 2),
               half_vagal = round(median(half_p, na.rm = TRUE)), half_sympathetic = round(median(half_s, na.rm = TRUE)),
               vagal_absent = round(mean(-change_p / (change_s - change_p) < VAGAL_SHARE_MIN, na.rm = TRUE), 2)), by = .(model = factor(model, MODELS))][order(model)])
