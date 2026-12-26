# ==============================================================================
# experiments/candidates/score.R -- EXPERIMENTAL. The rubric applied to production and the ten candidates (README.md).
#   Rscript experiments/candidates/score.R
# Everything here was written after the runs (post hoc).
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/candidates/rubric.R")
MODELS <- c("production", "two-stage", "hybrid", "averaged", "adaptive", "oscillator", "oscillator?", "oscillator? + adaptive",
            "amplitude", "amplitude + oscillator", "regimes? + oscillator?")
out <- "experiments/candidates/_out"; options(width = 230)
newest <- function(pattern) { f <- list.files(out, pattern, full.names = TRUE); readRDS(f[which.max(file.mtime(f))]) }
SIM <- newest("^sim_"); REAL <- newest("^real_exercise_")

PARAMETERS <- c(5, 5, 5, 5, 5, 7, 7, 7, 7, 9, 11)                    # with the anchor known; the gated models count what they may use

#' Time of each model: the steps of fit_models() that it needs.
computing_time <- function(seconds) {
  t <- as.list(colMeans(seconds[, .(map, blocks, averaged, m3, adaptive, oscillator, both = `oscillator + adaptive`, amplitude, amp_osc = `amplitude + oscillator`, regimes)]))
  with(t, c(map, blocks, map + blocks, map + averaged, map + adaptive, map + oscillator, map + m3 + oscillator, map + m3 + adaptive + oscillator + both,
            map + amplitude, map + oscillator + amp_osc, map + m3 + oscillator + regimes))
}


# ---- Result ---------------------------------------------------------------------------------------------------------
S <- prepare_sim(SIM$scores); R <- REAL$scores
cat(sprintf("\n%d simulated windows of %d situations, %d real recordings\n", S[, uniqueN(key)], uniqueN(S$case), uniqueN(R$id)))
seconds <- computing_time(SIM$seconds)
value <- measure(S, R, PARAMETERS, seconds); points <- to_points(value); rownames(value) <- rownames(points) <- MODELS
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
  total(to_points(measure(s, R[data.table(id = ids, copy = seq_along(ids)), on = "id", allow.cartesian = TRUE], PARAMETERS, seconds)))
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
