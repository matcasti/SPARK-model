# ==============================================================================
# experiments/ordinal/sim.R -- EXPERIMENTAL. Q1-Q4 of README.md.   Rscript experiments/ordinal/sim.R   (from the repository root)
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/features/lib.R"); source("experiments/regimes/lib.R"); source("experiments/ordinal/lib.R")
n_cores <- max(1L, min(7L, cfg$cores)); out <- "experiments/ordinal/_out"; dir.create(out, showWarnings = FALSE)
rnd <- function(d) d[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]
ALLSETS <- c(SETS, SETS_O)
feat_row <- function(rr) { ser <- prepare_series(rr); f <- add_scale_free(as.data.table(t(all_features(rr, ser$priors)))); cbind(f, as.data.table(t(ordinal_features(rr)))) }

# ---- the 1000 simulations of experiments/features (same seeds), ordinal features added ------------------------------------------------------------------
D0 <- readRDS("experiments/features/_out/sim_features.rds"); N <- nrow(D0)
jobs <- lapply(seq_len(N), function(i) list(i = i, osc = i > N / 2, seed = id_seed(paste("features", i), cfg$seed)))
one <- function(job) { p <- draw_truth(job$seed, job$osc); s <- simulate_one(p, job$seed); data.table(i = job$i, t(ordinal_features(s$rr))) }
log_msg("Ordinal features of %d simulations", N)
DO <- rbindlist(drop_failed(map_recordings(jobs, one, n_cores), "simulation")); D <- merge(D0, DO, by = "i"); setkey(D, i)
saveRDS(D, file.path(out, "sim_features.rds")); y <- log(D$lambda_eff)

# ---- Q1: out-of-fold error (same folds as experiments/features) ---------------------------------------------------------------------------------------
folds <- with_seed(cfg$seed, { f <- integer(nrow(D)); for (g in c(FALSE, TRUE)) { k <- which(D$osc == g); f[k] <- sample(rep(1:5, length.out = length(k))) }; f })
COMBOS <- list(Sf = "Sf", EGfF = c("E", "Gf", "F"), SfEGfF = c("Sf", "E", "Gf", "F"), Ope = "Ope", O = "O", OSf = c("O", "Sf"), OEGfF = c("O", "E", "Gf", "F"),
               OSfEGfF = c("O", "Sf", "E", "Gf", "F"))
pred <- list(const = vapply(seq_along(y), function(j) median(y[folds != folds[j]]), numeric(1)), wavelet = D$S_anchor)
for (nm in names(COMBOS)) pred[[nm]] <- with_seed(cfg$seed, cv_predict(D, y, unlist(ALLSETS[COMBOS[[nm]]]), folds))
score <- function(p, k) c(med_abs_ln_err = median(abs(p[k] - y[k])), R2 = 1 - sum((p[k] - y[k])^2) / sum((y[k] - mean(y[k]))^2))
q1 <- rbindlist(lapply(names(pred), function(nm) rbindlist(lapply(list(all = TRUE, model = !D$osc, oscillator = D$osc), function(k) as.list(score(pred[[nm]], k))), idcol = "generator")[, set := nm]))
q1 <- dcast(q1, set ~ generator, value.var = c("med_abs_ln_err", "R2"))[order(med_abs_ln_err_all)]
cat("\n== Q1: out-of-fold median |ln error| of lambda_eff (and R2) ==\n"); print(rnd(q1), row.names = FALSE)
X <- design(D, SETS_O$O, rep(TRUE, nrow(D))); m <- with_seed(cfg$seed, cv.glmnet(scale(X), y, alpha = 0.5)); cf <- as.matrix(coef(m, s = "lambda.1se"))[-1, 1]
cat("\nLargest standardized coefficients, set O:\n"); print(round(head(cf[order(-abs(cf))], 10), 3))
saveRDS(list(pred = pred, folds = folds, q1 = q1), file.path(out, "sim_q1.rds"))

# ---- anchors trained on all 1000 clean simulations (for Q2, Q3 and real data) -----------------------------------------------------------------------
TRAIN <- list(Sf = "Sf", EGfF = c("E", "Gf", "F"), Ope = "Ope", O = "O", OEGfF = c("O", "E", "Gf", "F"))
models <- with_seed(cfg$seed, lapply(TRAIN, function(s) train_full(D, y, unlist(ALLSETS[s]))))
saveRDS(models, file.path(out, "models.rds"))
apply_anchors <- function(F) c(wavelet = F$S_anchor, vapply(models, function(f) f(F), numeric(1)))

# ---- Q2: artifacts --------------------------------------------------------------------------------------------------------------------------------------
corrupt <- function(rr, share, seed) { if (share == 0) return(rr); with_seed(seed, { k <- sample(length(rr), round(share * length(rr))); rr[k] <- rr[k] * ifelse(runif(length(k)) > 0.5, 1.7, 0.45); rr }) }
q2job <- function(j) { seed <- id_seed(paste("ordinal-art", j), cfg$seed); p <- draw_truth(seed, j > 150); s <- simulate_one(p, seed)
  rbindlist(lapply(c(0, 0.01, 0.03), function(a) { F <- feat_row(corrupt(s$rr, a, seed + 1L)); e <- apply_anchors(F)
    data.table(j = j, artifacts = a, anchor = names(e), err = e - log(s$lambda_eff)) })) }
log_msg("Q2: 300 simulations x 3 artifact levels"); Q2 <- rbindlist(drop_failed(map_recordings(1:300, q2job, n_cores), "q2"))
saveRDS(Q2, file.path(out, "sim_q2.rds"))
cat("\n== Q2: median |ln error| by artifact share (anchors trained on clean simulations) ==\n")
print(rnd(dcast(Q2[, .(e = median(abs(err))), by = .(anchor, artifacts)], anchor ~ artifacts, value.var = "e")), row.names = FALSE)

# ---- Q3: non-stationary recordings (sim_regime, lambda_P = lp) -------------------------------------------------------------------------------------------
q3job <- function(k) { sc <- c("rest", "regime", "exercise")[(k - 1) %/% 100 + 1]; z <- sim_regime(sc, id_seed(paste("ordinal-ood", k), cfg$seed))
  F <- feat_row(z$s$rr); e <- apply_anchors(F); data.table(k = k, scenario = sc, anchor = names(e), err = e - log(z$lp)) }
log_msg("Q3: 300 non-stationary simulations"); Q3 <- rbindlist(drop_failed(map_recordings(1:300, q3job, n_cores), "q3"))
saveRDS(Q3, file.path(out, "sim_q3.rds"))
cat("\n== Q3: median |ln error| and median signed error (bias) by scenario ==\n")
print(rnd(dcast(Q3[, .(e = median(abs(err)), bias = median(err)), by = .(anchor, scenario)], anchor ~ scenario, value.var = c("e", "bias"))), row.names = FALSE)

# ---- Q4: M3 refitted with the out-of-fold anchors ---------------------------------------------------------------------------------------------------------
ANCH <- c("wavelet", "O", "OSfEGfF", "SfEGfF", "oracle")
q4job <- function(job) { p <- draw_truth(job$seed, job$osc); s <- simulate_one(p, job$seed); ser <- prepare_series(s$rr); j <- match(job$i, D$i)
  share <- var(s$x_p) / (var(s$x_p) + var(s$x_s))
  rbindlist(lapply(ANCH, function(a) { lp <- if (a == "oracle") D$lambda_eff[j] else exp(pred[[a]][j]); fit <- fit_with_anchor(ser, lp); if (!isTRUE(fit$ok)) return(NULL)
    recovery_row(fit, list(tau_p = p$tau_p, tau_s = p$tau_s, lambda_p = s$lambda_eff), s, share)[, anchor := a] }))[, `:=`(i = job$i, osc = job$osc)] }
log_msg("Q4: refitting M3 with %d anchors", length(ANCH)); Q4 <- rbindlist(drop_failed(map_recordings(jobs, q4job, n_cores), "q4")); Q4[, anchor := factor(anchor, ANCH)]
saveRDS(Q4, file.path(out, "sim_q4.rds"))
cat("\n== Q4: M3 with each anchor (medians; coverage = mean) ==\n")
print(rnd(Q4[ok == TRUE, .(n = .N, abs_ln_lp = median(abs(ln_err_lp)), cor_xs = median(cor_x_s), rmse_xs = median(rmse_x_s), cover_xs = mean(cover_x_s),
                            rmse_xp = median(rmse_x_p), abs_share = median(abs(share_err))), by = anchor][order(anchor)]), row.names = FALSE)
