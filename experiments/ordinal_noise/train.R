# ==============================================================================
# experiments/ordinal_noise/train.R -- EXPERIMENTAL. B1-B3 of README.md on simulated groups of 3 windows.   Rscript experiments/ordinal_noise/train.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/features/lib.R"); source("experiments/ordinal/lib.R"); source("experiments/ordinal_noise/lib.R")
n_cores <- max(1L, min(7L, cfg$cores)); out <- "experiments/ordinal_noise/_out"; mO <- readRDS("experiments/ordinal/_out/models.rds")$O
add_mono <- function(F) { for (d in DELAYS) F[[paste0("O_mono_d", d)]] <- F[[paste0("O_m3_0_d", d)]] + F[[paste0("O_m3_7_d", d)]]; F }
gen <- function(tag, n_groups, irr) rbindlist(drop_failed(map_recordings(seq_len(n_groups), function(gi) { seed <- id_seed(paste(tag, gi), cfg$seed); p <- draw_truth(seed, gi %% 2 == 0)
  w <- if (irr) with_seed(seed + 5L, runif(1, 0, 0.8)) else 0
  rbindlist(lapply(1:3, function(k) { s <- if (irr) sim_irr(p, seed + 101L * k, w) else simulate_one(p, seed + 101L * k)
    cbind(data.table(group = gi, win = k, y = log(s$lambda_eff), w = w), as.data.table(t(ordinal_features(s$rr)))) })) }, n_cores), tag), fill = TRUE)
log_msg("Simulating training and test groups"); S <- list(tr_rev = gen("onoise-train", 500, FALSE), te_rev = gen("onoise-test", 200, FALSE),
                                                      tr_irr = gen("onoise-irr-train", 500, TRUE), te_irr = gen("onoise-irr-test", 200, TRUE))
S <- lapply(S, add_mono); saveRDS(S, file.path(out, "sim_groups.rds"))
OCOLS <- grep("^O_(m3|pe|asym|irr|aape)", names(S$tr_rev), value = TRUE); SCOLS <- c(STABLE, paste0("O_mono_d", DELAYS))

score <- function(pred, D) { D <- copy(D)[, p := pred]; c(err = median(abs(D$p - D$y)), wsd = sqrt(mean(D[, .(v = var(p)), by = group]$v)), asym_slope = unname(coef(lm(I(p - y) ~ O_asym_d1, D))[2])) }
fit_eval <- function(train, cols, gamma) { X <- o_matrix(train, cols); lam <- cv_lambda(X, train$y, train$group); m <- inv_fit(X, train$y, train$group, lam, gamma)
  list(m = m, cols = cols, lambda = lam, rev = score(inv_predict(m, o_matrix(S$te_rev, cols)), S$te_rev), irr = score(inv_predict(m, o_matrix(S$te_irr, cols)), S$te_irr)) }

R <- list(); M <- list()
R[["O_base"]] <- c(rev = score(mO(S$te_rev), S$te_rev), irr = score(mO(S$te_irr), S$te_irr))
for (gm in c(0, 1, 3, 10, 30, 100)) { f <- fit_eval(S$tr_rev, OCOLS, gm); nm <- sprintf("B1 gamma=%g", gm); R[[nm]] <- c(rev = f$rev, irr = f$irr); M[[nm]] <- f }
for (gm in c(0, 10)) { f <- fit_eval(S$tr_rev, SCOLS, gm); nm <- sprintf("B2 stable gamma=%g", gm); R[[nm]] <- c(rev = f$rev, irr = f$irr); M[[nm]] <- f }
for (gm in c(0, 10, 100)) { f <- fit_eval(S$tr_irr, OCOLS, gm); nm <- sprintf("B3 irr gamma=%g", gm); R[[nm]] <- c(rev = f$rev, irr = f$irr); M[[nm]] <- f }
f <- fit_eval(S$tr_irr, SCOLS, 10); R[["B3 irr stable gamma=10"]] <- c(rev = f$rev, irr = f$irr); M[["B3 irr stable gamma=10"]] <- f
saveRDS(M, file.path(out, "models.rds"))
T <- rbindlist(lapply(names(R), function(nm) as.data.table(as.list(round(R[[nm]], 3)))[, model := nm])); setcolorder(T, "model")
cat("\n== Test groups: median |ln error| (err), within-group SD of ln lambda (wsd), slope of the error on O_asym_d1 (asym_slope); reversible and irreversible test sets ==\n")
print(T, row.names = FALSE)
