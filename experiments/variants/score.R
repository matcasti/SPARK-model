# ==============================================================================
# experiments/variants/score.R -- EXPERIMENTAL. The rubric of `candidates`, unchanged, applied to the variants (README.md).
#   Rscript experiments/variants/score.R development|confirmation
# ==============================================================================
stage <- commandArgs(TRUE)[1]
source("analysis/00_setup.R"); source("experiments/variants/lib.R"); source("experiments/candidates/rubric.R")
MODELS <- if (stage == "development") VARIANTS else CONFIRMED; out <- "experiments/variants/_out"; options(width = 230)
SIM  <- readRDS(file.path(out, sprintf("sim_%s.rds", stage)))
REAL <- readRDS(file.path(out, sprintf("real_%s.rds", stage)))

parameters <- ifelse(MODELS == "production", 5, ifelse(MODELS %in% c("fixed damping", "combined, 6 parameters"), 6, 7))
seconds    <- colMeans(SIM$seconds[, ..MODELS])
S <- prepare_sim(SIM$scores); R <- REAL$scores
measure_all <- function(S, R) measure(S, R, parameters, seconds)

value <- measure_all(S, R); points <- to_points(value); rownames(value) <- rownames(points) <- MODELS
cat(sprintf("\n%s: %d simulated windows of %d situations, %d real recordings\n", stage, S[, uniqueN(key)], uniqueN(S$case), uniqueN(R$id)))
show <- function(M, digits) print(noquote(t(apply(M, 2, function(x) formatC(x, digits = digits, format = "f")))) |> `colnames<-`(abbreviate(MODELS, 12)))
cat("\nMeasured values\n"); show(value, 3)
cat("\nPoints (0 to 10; production = 5)\n"); show(points, 1)

# ---- Totals, and their difference with the winner over resampled recordings ----------------------------------------------
resample <- function() {
  draw <- unique(S[, .(case, i)])[, .(i = sample(i, .N, replace = TRUE)), by = case][, copy := seq_len(.N)]
  s    <- S[draw, on = .(case, i), allow.cartesian = TRUE][, i := copy]
  ids  <- sample(unique(R$id), replace = TRUE)
  total(to_points(measure_all(s, R[data.table(id = ids, copy = seq_along(ids)), on = "id", allow.cartesian = TRUE])))
}
RNGkind("L'Ecuyer-CMRG"); set.seed(cfg$seed)                        # reproducible in parallel
samples <- do.call(cbind, parallel::mclapply(1:500, function(k) resample(), mc.cores = cfg$cores))
gain    <- samples - rep(samples["winner", ], each = nrow(samples))
nearby  <- replicate(5000, total(points, RUBRIC$weight * runif(nrow(RUBRIC), 0.5, 1.5)))
first   <- function(M) as.numeric(table(factor(MODELS[apply(M, 2, which.max)], MODELS)) / ncol(M))
no_calibration <- RUBRIC$weight * !RUBRIC$item %in% c("calibration", "correlation")
result  <- data.table(model = MODELS, total = total(points), low = apply(samples, 1, quantile, 0.025), high = apply(samples, 1, quantile, 0.975),
  over_winner = total(points) - total(points)[["winner"]], gain_low = apply(gain, 1, quantile, 0.025), gain_high = apply(gain, 1, quantile, 0.975),
  first_resampled = first(samples), first_nearby_weights = first(nearby), without_calibration = total(points, no_calibration), seconds)
cat("\nTotal, of 100 (low/high: 95% bootstrap over recordings; over_winner: difference with the winner of `candidates`)\n")
print(result[order(-total)][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])

# ---- Error of the states against production, % (x_p / x_s) ----------------------------------------------------------------
percent <- function(x) 100 * (exp(mean(x)) - 1)
cat("\nError of the states against production, % (x_p / x_s)\n")
print(dcast(S[, .(v = sprintf("%+.0f / %+.0f", percent(log_p), percent(log_s))), by = .(case, model)], case ~ factor(model, MODELS), value.var = "v"))
