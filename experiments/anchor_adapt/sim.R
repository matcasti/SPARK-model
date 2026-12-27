# ==============================================================================
# experiments/anchor_adapt/sim.R -- EXPERIMENTAL. T1-T3 of README.md.   Rscript experiments/anchor_adapt/sim.R   (from the repository root, after experiments/ordinal/sim.R)
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/features/lib.R"); source("experiments/ordinal/lib.R"); source("experiments/anchor_adapt/lib.R")
n_cores <- max(1L, min(7L, cfg$cores)); out <- "experiments/anchor_adapt/_out"; dir.create(out, showWarnings = FALSE)
rnd <- function(d) d[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]
D <- readRDS("experiments/ordinal/_out/sim_features.rds"); q1 <- readRDS("experiments/ordinal/_out/sim_q1.rds"); mO <- readRDS("experiments/ordinal/_out/models.rds")$O
y <- log(D$lambda_eff); folds <- q1$folds; N <- nrow(D)

# ---- T1: the 1000 simulations, AW added; out-of-fold stacking C = a + b ln W + c O ---------------------------------------------------------------------
t1 <- function(i) { p <- draw_truth(id_seed(paste("features", i), cfg$seed), i > N / 2); s <- simulate_one(p, id_seed(paste("features", i), cfg$seed)); a <- anchor_variants(s$rr)
  data.table(i = i, lnAW = log(a$AW), f_r = a$f_r) }
log_msg("T1: AW on %d simulations", N); A <- rbindlist(drop_failed(map_recordings(seq_len(N), t1, n_cores), "t1")); D <- merge(D, A, by = "i"); setkey(D, i)
D[, `:=`(lnW = S_anchor, O = q1$pred$O[match(i, D$i)])]
stack_oof <- function(xcol) { p <- rep(NA_real_, N); for (k in 1:5) { tr <- folds != k; m <- lm(y[tr] ~ D[[xcol]][tr] + D$O[tr]); p[!tr] <- cbind(1, D[[xcol]][!tr], D$O[!tr]) %*% coef(m) }; p }
P1 <- list(W = D$lnW, AW = D$lnAW, O = D$O, C = stack_oof("lnW"), C_AW = stack_oof("lnAW"))
cat("\n== T1: out-of-fold median |ln error| (1000 simulations) ==\n")
print(rnd(rbindlist(lapply(names(P1), function(nm) data.table(anchor = nm, all = median(abs(P1[[nm]] - y)), model = median(abs(P1[[nm]] - y)[!D$osc]), oscillator = median(abs(P1[[nm]] - y)[D$osc]))))), row.names = FALSE)
cfC <- coef(lm(y ~ D$lnW + D$O)); cfCA <- coef(lm(y ~ D$lnAW + D$O)); cat("\nStacking weights C (a, b_W, c_O):", round(cfC, 3), " C_AW:", round(cfCA, 3), "\n")
saveRDS(list(D = D[, .(i, osc, lambda_eff, lnW, lnAW, O, f_r)], P1 = P1, cfC = cfC, cfCA = cfCA), file.path(out, "sim_t1.rds"))

#' All anchors of one RR series (ln lambda).
anchors_all <- function(rr) { a <- anchor_variants(rr); o <- mO(as.data.table(t(ordinal_features(rr))))
  c(W = log(a$W), AW = log(a$AW), O = o, C = sum(cfC * c(1, log(a$W), o)), C_AW = sum(cfCA * c(1, log(a$AW), o)), f_r = a$f_r) }
corrupt <- function(rr, share, seed) { if (share == 0) return(rr); with_seed(seed, { k <- sample(length(rr), round(share * length(rr))); rr[k] <- rr[k] * ifelse(runif(length(k)) > 0.5, 1.7, 0.45); rr }) }

# ---- T2: slow breathing (oscillator at 0.06-0.14 Hz) -------------------------------------------------------------------------------------------------------
t2 <- function(j) { seed <- id_seed(paste("adapt-slow", j), cfg$seed); p <- draw_truth(seed, TRUE); p$o$f_hz <- with_seed(seed + 3L, runif(1, 0.06, 0.14))
  s <- simulate_one(p, seed); a <- anchors_all(s$rr); data.table(j = j, f_true = p$o$f_hz, f_r = a[["f_r"]], anchor = names(a)[1:5], err = a[1:5] - log(s$lambda_eff)) }
log_msg("T2: 300 slow-breathing simulations"); T2 <- rbindlist(drop_failed(map_recordings(1:300, t2, n_cores), "t2")); saveRDS(T2, file.path(out, "sim_t2.rds"))
cat("\n== T2: slow breathing, median |ln error| (bias) ==\n"); print(rnd(T2[, .(err = median(abs(err)), bias = median(err)), by = anchor]), row.names = FALSE)
cat("f_r detection: median |f_r - f_true| =", round(T2[anchor == "W", median(abs(f_r - f_true))], 3), "Hz; within 0.02 Hz:", round(T2[anchor == "W", mean(abs(f_r - f_true) < 0.02)], 2), "\n")

# ---- T3: four windows per simulated subject, 0% and 3% artifacts --------------------------------------------------------------------------------------------
t3 <- function(j) { seed <- id_seed(paste("adapt-subj", j), cfg$seed); p <- draw_truth(seed, j > 150)
  rbindlist(lapply(1:4, function(w) { s <- simulate_one(p, seed + 101L * w); rbindlist(lapply(c(0, 0.03), function(a) { x <- anchors_all(corrupt(s$rr, a, seed + 7L * w))
    data.table(subject = j, win = w, artifacts = a, anchor = names(x)[1:5], ln_l = x[1:5], truth = log(s$lambda_eff)) })) })) }
log_msg("T3: 300 subjects x 4 windows x 2 artifact levels"); T3 <- rbindlist(drop_failed(map_recordings(1:300, t3, n_cores), "t3")); saveRDS(T3, file.path(out, "sim_t3.rds"))
truth <- unique(T3[, .(subject, truth)])
res <- rbindlist(lapply(c(0, 0.03), function(a) rbindlist(lapply(list(`1` = 1, `2` = 1:2, `4` = 1:4), function(ws) {
  P <- if (length(ws) == 1) T3[artifacts == a & win == 1, .(subject, anchor, m = ln_l, eb = ln_l)] else pool_eb(T3[artifacts == a], ws)
  P <- merge(P, truth, by = "subject"); P[, .(raw = median(abs(m - truth)), eb = median(abs(eb - truth))), by = anchor] }), idcol = "K")[, artifacts := a]))
cat("\n== T3: median |ln error| against the truth, by number of pooled windows K (raw mean; EB) ==\n")
print(rnd(dcast(res, anchor + artifacts ~ K, value.var = c("raw", "eb"))), row.names = FALSE)
wsd <- T3[, .(sd = sd(ln_l)), by = .(subject, anchor, artifacts)][, .(within_sd = sqrt(mean(sd^2))), by = .(anchor, artifacts)]
cat("\nWithin-subject SD of ln lambda across the 4 windows:\n"); print(rnd(dcast(wsd, anchor ~ artifacts, value.var = "within_sd")), row.names = FALSE)
