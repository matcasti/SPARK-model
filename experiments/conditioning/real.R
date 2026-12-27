# ==============================================================================
# experiments/conditioning/real.R -- EXPERIMENTAL. Q4: how much of each M3 estimate comes from the data, at the 313 stored fits (README.md).
#   Rscript experiments/conditioning/real.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/conditioning/lib.R")
out <- "experiments/conditioning/_out"; options(width = 200); pr <- spark_priors(); n_cores <- max(1L, min(7L, cfg$cores))
fits <- rbindlist(lapply(c("fantasia", "prcp", "exercise"), function(ds) { x <- readRDS(sprintf("results/fit_%s.rds", ds))
  x$summary[, .(ds, id = SubjectID, N = NumValidBeats, nu0 = Nu_0, sig2 = Sigma_sys2, kp = Kappa_P, ks = Kappa_S, lR = Lambda_R, lp = sapply(x$params[SubjectID], `[[`, "lp"))] }))
one <- function(i) { r <- fits[i]; th <- th_make(r$kp, r$ks, r$lp, r$lR, r$sig2); F <- fisher_auto(th, r$nu0, r$N); P <- prior_info(th, r$nu0, pr)
  a <- crb(F); b <- crb(F, fixed = "llp"); post <- crb(F, fixed = "llp", prior = P)
  share <- function(nm) { f <- 1 / b[[paste0("sd_", nm)]]^2; f / (f + P[nm, nm]) }
  data.table(r[, .(ds, id, N)], tau_p = 1 / r$kp, tau_s = 1 / r$ks, lambda = r$lp, sd_ln_lambda_data = a[["sd_llp"]], sd_ln_tau_p_data = b[["sd_lkp"]], sd_ln_tau_s_data = b[["sd_lks"]],
             sd_ln_tau_p_post = post[["sd_lkp"]], sd_ln_tau_s_post = post[["sd_lks"]], share_tau_p = share("lkp"), share_tau_s = share("lks")) }
Q4 <- if (file.exists(file.path(out, "q4.rds"))) readRDS(file.path(out, "q4.rds")) else rbindlist(parallel::mclapply(seq_len(nrow(fits)), one, mc.cores = n_cores)); saveRDS(Q4, file.path(out, "q4.rds"))
med <- function(x) round(median(x), 2)
cat("\n== Q4: medians per dataset (data-only SDs at the M3 fit; data share = F / (F + prior curvature), lambda fixed by the anchor) ==\n")
print(Q4[, .(n = .N, beats = as.numeric(median(N)), share_tau_p = med(share_tau_p), share_tau_s = med(share_tau_s), sd_ln_tau_p_data = med(sd_ln_tau_p_data), sd_ln_tau_s_data = med(sd_ln_tau_s_data),
             sd_ln_lambda_data = med(sd_ln_lambda_data), frac_sd_lambda_ge_0.7 = round(mean(sd_ln_lambda_data >= 0.7), 2), sd_ln_tau_s_post = med(sd_ln_tau_s_post)), by = ds], row.names = FALSE)
cat(sprintf("\nAll recordings: SD(ln lambda) from the data alone >= 0.7 in %.0f%% (prediction >= 75%%); >= 1 in %.0f%%\n", 100 * mean(Q4$sd_ln_lambda_data >= 0.7), 100 * mean(Q4$sd_ln_lambda_data >= 1)))
cat(sprintf("Data share of ln tau_s: quartiles %s; of ln tau_p: %s\n", paste(round(quantile(Q4$share_tau_s, c(.25, .5, .75)), 2), collapse = " / "), paste(round(quantile(Q4$share_tau_p, c(.25, .5, .75)), 2), collapse = " / ")))
# (d) Fantasia: data share of ln tau_s (full-window fit) vs test-retest agreement of the production estimator (experiments/reparam, windows 600-1200 / 1200-1800 s)
rt <- readRDS("experiments/reparam/_out/real_retest.rds")[method == "C0"]; rt <- dcast(rt, id ~ win, value.var = "tau_s")
rt[, agree := -abs(log(`600`) - log(`1200`))]; d <- merge(Q4[ds == "fantasia"], rt, by = "id")
cat(sprintf("(d) Fantasia (n = %d): Spearman of the tau_s data share with test-retest agreement: %.2f (prediction > 0)\n", nrow(d), cor(d$share_tau_s, d$agree, method = "spearman")))
