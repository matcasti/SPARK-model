# ==============================================================================
# experiments/conditioning/analytic.R -- EXPERIMENTAL. Q1 (structural identifiability), Q3 (empirical boundary), Q5 (separation margin) and the design table (README.md).
#   Rscript experiments/conditioning/analytic.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/conditioning/lib.R")
out <- "experiments/conditioning/_out"; dir.create(out, showWarnings = FALSE); options(width = 200)
base <- list(tau_p = 4, lR = 0.02, sig2 = 9e-4, nu0 = 1.2)
TH <- function(tau_s, lambda, tau_p = base$tau_p, lR = base$lR, sig2 = base$sig2) th_make(1 / tau_p, 1 / tau_s, lambda, lR, sig2)
beats <- function(T, nu0 = base$nu0) round(T * nu0)
rows <- function(th, N, nu0 = base$nu0) { F <- fisher_auto(th, nu0, N); a <- crb(F); b <- crb(F, fixed = "llp")
  c(sd_ln_tau_p = a[["sd_lkp"]], sd_ln_tau_s = a[["sd_lks"]], sd_ln_lambda = a[["sd_llp"]], cond = a[["cond"]],
    sd_ln_tau_p_anchor = b[["sd_lkp"]], sd_ln_tau_s_anchor = b[["sd_lks"]], wiener_cor(th, nu0)) }

# ---- Q1: rank and degeneracies ---------------------------------------------------------------------------
G <- CJ(ratio = c(1.1, 1.5, 3, 10, 30, 100, 300), lambda = c(0.05, 0.5, 2.5, 50), T = c(120, 600, 3600), lR = c(0.005, 0.02, 2))
Q1 <- G[, as.list(rows(TH(ratio * base$tau_p, lambda, lR = lR), beats(T))), by = .(ratio, lambda, T, lR)]
saveRDS(Q1, file.path(out, "q1.rds"))
cat("\n== Q1: largest condition number on the grid (exact information for <= 1500 beats, Whittle above) ==\n")
cat(sprintf("max cond = %.3g at %s; all < 1e12: %s\n", max(Q1$cond), paste(Q1[which.max(cond), .(ratio, lambda, T, lR)], collapse = "/"), all(Q1$cond < 1e12)))
cat("\n-- median condition number and SD(ln lambda) along each degeneracy (others at production: ratio 30, lambda 2.5, 600 s, lR 0.02) --\n")
along <- function(var) { g <- Q1[ratio %in% c(ratio, 30)]; key <- list(ratio = 30, lambda = 2.5, T = 600, lR = 0.02); for (k in setdiff(names(key), var)) g <- g[get(k) == key[[k]]]
  g[, .(value = get(var), cond = signif(cond, 3), sd_ln_lambda = round(sd_ln_lambda, 2), sd_ln_tau_s = round(sd_ln_tau_s, 2), sd_ln_tau_p = round(sd_ln_tau_p, 2))] }
for (v in c("ratio", "lambda", "T", "lR")) { cat("\n", v, "\n"); print(along(v), row.names = FALSE) }

# ---- Q3: the empirical boundary cells ----------------------------------------------------------------------
E <- readRDS("experiments/identifiability/_out/sim.rds"); E[, collapse := est_share < 0.05 | est_share > 0.95]
emp <- merge(E[spec == "M0", .(m0_collapse = mean(collapse), m0_sd_ln_lambda = mad(ln_err_lp)), by = .(ratio, lambda, duration)],
             E[spec == "M3", .(m3_cor_s = median(cor_x_s), m3_cor_p = median(cor_x_p)), by = .(ratio, lambda, duration)], by = c("ratio", "lambda", "duration"))
Q3 <- cbind(emp, emp[, as.list(rows(TH(ratio * base$tau_p, lambda), beats(duration))), by = seq_len(nrow(emp))][, -1])
saveRDS(Q3, file.path(out, "q3.rds"))
cat("\n== Q3: analytic vs empirical, per cell ==\n")
print(Q3[order(lambda, ratio, duration), .(ratio, lambda, T = duration, sd_ln_lambda = round(sd_ln_lambda, 2), m0_collapse = round(m0_collapse, 2), m0_mad_ln_lambda = round(m0_sd_ln_lambda, 2),
                                        wiener_s = round(cor_s, 2), m3_cor_s = round(m3_cor_s, 2), wiener_p = round(cor_p, 2), m3_cor_p = round(m3_cor_p, 2))], row.names = FALSE)
sp <- function(a, b) cor(a, b, method = "spearman")
cat(sprintf("\n(a) Spearman SD(ln lambda) vs M0 one-process share: %.2f (prediction >= 0.7)\n", sp(Q3$sd_ln_lambda, Q3$m0_collapse)))
cat(sprintf("(b) Spearman Wiener bound vs M3 median cor(x_s): %.2f (prediction >= 0.7); cells with M3 below the bound: %d of %d\n", sp(Q3$cor_s, Q3$m3_cor_s), sum(Q3$m3_cor_s < Q3$cor_s), nrow(Q3)))
cat(sprintf("    same for x_p: Spearman %.2f; below the bound %d of %d\n", sp(Q3$cor_p, Q3$m3_cor_p), sum(Q3$m3_cor_p < Q3$cor_p), nrow(Q3)))
cat(sprintf("    extra: Spearman SD(ln lambda) vs M0 MAD of ln lambda error: %.2f\n", sp(Q3$sd_ln_lambda, Q3$m0_sd_ln_lambda)))
r_grid <- exp(seq(log(1.2), log(300), length.out = 80))
C3 <- rbindlist(lapply(c(300, 600, 1800), function(T) data.table(T = T, ratio = r_grid, sd = sapply(r_grid, function(r) crb(fisher_auto(TH(r * base$tau_p, 2), base$nu0, beats(T)))[["sd_llp"]]))))
cat("(c) ratio tau_s/tau_p where SD(ln lambda) first drops to <= 1 (lambda = 2):\n"); print(C3[sd <= 1, .(ratio_at_sd_1 = round(min(ratio), 1)), by = T], row.names = FALSE)
cat("    minimum SD(ln lambda) over the ratio (lambda = 2):\n"); print(C3[, .(min_sd = round(min(sd), 2), at_ratio = round(ratio[which.min(sd)], 1)), by = T], row.names = FALSE)
saveRDS(C3, file.path(out, "q3_curve.rds"))

# ---- Q5: separation margin ----------------------------------------------------------------------------------
pr <- spark_priors(); U <- function(r) (r - 1) / (r + 1)
Q5 <- data.table(ratio = r_grid)[, as.list(rows(TH(ratio * base$tau_p, 2.5), beats(600))), by = ratio][, U := U(ratio)]
U_star <- Q5[sd_ln_lambda <= 1, min(U)]; r_star <- Q5[sd_ln_lambda <= 1, min(ratio)]
saveRDS(Q5, file.path(out, "q5.rds"))
cat(sprintf("\n== Q5 (production: tau_p 4 s, lambda 2.5, 600 s) ==\nU* = %.3f (ratio %.1f): SD(ln lambda) <= 1 for U >= U*\n", U_star, r_star))
cat(sprintf("Beta separation prior: mass below U* = %.3f (Beta(%.2f, %.2f))\n", pbeta(U_star, pr$alpha_minus_1 + 1, pr$beta_minus_1 + 1), pr$alpha_minus_1 + 1, pr$beta_minus_1 + 1))
m <- pr$log_tau_s_mu - pr$log_tau_p_mu; s <- sqrt(pr$sigma_log_tau_s^2 + pr$sigma_log_tau_p^2)
cat(sprintf("Log-normal tau priors: implied ratio median %.0f; mass below ratio %.1f = %.2g\n", exp(m), r_star, pnorm(log(r_star), m, s)))
cat("SD(ln lambda) and SD(ln tau_s) at selected ratios:\n"); print(Q5[ratio %in% Q5[sapply(c(2, 4, 10, 20, 40, 100), function(x) which.min(abs(ratio - x))), ratio], .(ratio = round(ratio, 1), U = round(U, 3), sd_ln_lambda = round(sd_ln_lambda, 2), sd_ln_tau_s = round(sd_ln_tau_s, 2), sd_ln_tau_s_anchor = round(sd_ln_tau_s_anchor, 2))], row.names = FALSE)

# ---- Design table: minimum length (data alone) --------------------------------------------------------------
Tg <- c(120, 180, 300, 450, 600, 900, 1200, 1800, 2700, 3600, 5400, 7200, 10800, 14400, 21600, 28800, 43200, 86400)
D <- CJ(tau_s = c(60, 100, 150, 300), lambda = c(0.5, 2, 8), T = Tg)[, as.list(rows(TH(tau_s, lambda), beats(T))[c("sd_ln_tau_s_anchor", "sd_ln_lambda", "sd_ln_tau_p")]), by = .(tau_s, lambda, T)]
saveRDS(D, file.path(out, "design.rds"))
first <- function(T, sd) { i <- which(sd <= 0.5)[1]; if (is.na(i)) ">24 h" else if (T[i] >= 3600) sprintf("%.1f h", T[i] / 3600) else sprintf("%d min", round(T[i] / 60)) }
cat("\n== Design: shortest length (grid) for SD <= 0.5 from the data alone (tau_p 4 s, stationary) ==\n")
print(dcast(D[, .(v = sprintf("tau_s: %s | lambda: %s", first(T, sd_ln_tau_s_anchor), first(T, sd_ln_lambda))), by = .(tau_s, lambda)], tau_s ~ lambda, value.var = "v"), row.names = FALSE)

# ---- Figure ----------------------------------------------------------------------------------------------------
library(ggplot2)
M <- CJ(ratio = exp(seq(log(1.3), log(200), length.out = 40)), T = exp(seq(log(180), log(3600), length.out = 30)))
M[, sd := mapply(function(r, T) crb(fisher_whittle(TH(r * base$tau_p, 2), base$nu0, beats(T)))[["sd_llp"]], ratio, T)]
p <- ggplot(M, aes(ratio, T / 60, z = log10(sd))) + geom_contour_filled(breaks = c(-2, -0.5, -0.3, 0, 0.3, 0.6, 1, 3)) +
  geom_contour(breaks = 0, colour = "black", linewidth = 0.8) +
  geom_text(data = Q3[lambda == 2], aes(ratio, duration / 60, label = sprintf("%.2f", m3_cor_s)), inherit.aes = FALSE, size = 3) +
  scale_x_log10() + scale_y_log10() + labs(x = expression(tau[s] / tau[p]), y = "Recording length (min)", fill = expression(log[10] ~ SD(ln ~ lambda)),
  title = "Data-only Cramér–Rao SD of the split (lambda = 2, Whittle)", subtitle = "Black: SD = 1. Numbers: median M3 correlation of x_s with the truth (experiments/identifiability)") + theme_minimal()
ggsave(file.path(out, "conditioning_map.png"), p, width = 8, height = 5.5, dpi = 150)
cat("\nFigure: experiments/conditioning/_out/conditioning_map.png\n")
