# ==============================================================================
# experiments/multiwindow/diag.R -- EXPERIMENTAL, POST HOC (added after the Scenario A results; README.md, "Post-hoc diagnostic").
# Is the downward bias of tau_s caused by splitting the record into separate windows (each with its own nu0)?
#   D1  Scenario-A people: one continuous 3000-s record, fitted as one window (flat prior: anchored lambda; and lambda free), vs five separate 600-s windows.
#   D2  Fantasia: continuous 0-3000 s and 3000-6000 s fits (flat prior, lambda free), test-retest.
#   Rscript experiments/multiwindow/diag.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/multiwindow/lib.R")
out <- "experiments/multiwindow/_out"; options(width = 200); n_cores <- max(1L, min(7L, cfg$cores)); r3 <- function(x) round(x, 3)
truth <- unique(readRDS(file.path(out, "sim_A_methods.rds"))[, .(id, tau_p, tau_s, lambda, nu0, sig2)])
f1 <- file.path(out, "diag_D1.rds")
if (!file.exists(f1)) {
  D1 <- rbindlist(parallel::mclapply(seq_len(nrow(truth)), function(p) { t <- truth[p]; seed <- id_seed(paste("multiwindow diag cont", p), cfg$seed)
    lR <- with_seed(seed + 1L, exp(rnorm(1, log(0.05), 0.7)))
    s <- prepare_series(simulate_rr(3000, t$nu0, 1 / t$tau_p, 1 / t$tau_s, t$sig2, t$lambda, lR, h = cfg$simulation$h, seed = seed)$rr); g <- win_grid(s)
    a <- joint_fit(list(s), list(g), "Jw"); b <- joint_fit(list(s), list(g), "Jl"); c1 <- fit_p1(s)
    data.table(id = t$id, method = c("cont_Jw", "cont_Jl", "cont_P1"), u = c(a[["u"]], b[["u"]], c1[["u"]]), v = c(a[["v"]], b[["v"]], c1[["v"]]), l = c(a[["l"]], b[["l"]], c1[["l"]])) }, mc.cores = n_cores))
  saveRDS(D1, f1) } else D1 <- readRDS(f1)
M <- readRDS(file.path(out, "sim_A_methods.rds"))[k == 5 & method %in% c("Jw", "Jl", "J"), .(id, method = paste0("win5_", method), u, v, l)]
X <- merge(rbind(D1, M), truth, by = "id")[, `:=`(e_p = u - log(tau_p), e_s = v - log(tau_s), e_l = l - log(lambda))]
cat("\n== D1 (Scenario A people): continuous 3000-s record vs five separate 600-s windows ==\n")
print(X[, .(tau_p = r3(median(abs(e_p))), tau_s = r3(median(abs(e_s))), bias_s = r3(median(e_s)), lambda = r3(median(abs(e_l))), bias_l = r3(median(e_l))), by = method][order(method)], row.names = FALSE)

f2 <- file.path(out, "diag_D2.rds"); d <- load_dataset("fantasia", cfg); ids <- names(d$rr)
if (!file.exists(f2)) {
  jobs <- unlist(lapply(ids, function(id) lapply(c(0, 3000), function(st) list(id = id, st = st))), recursive = FALSE)
  D2 <- rbindlist(parallel::mclapply(jobs, function(j) { rr <- window_rec(d$rec_full[[j$id]], start_s = j$st, duration_s = 3000)$rr; s <- prepare_series(rr[is.finite(rr)]); g <- win_grid(s)
    a <- joint_fit(list(s), list(g), "Jw"); b <- joint_fit(list(s), list(g), "Jl"); c1 <- fit_p1(s)
    data.table(id = j$id, half = j$st, method = c("cont_Jw", "cont_Jl", "cont_P1"), u = c(a[["u"]], b[["u"]], c1[["u"]]), v = c(a[["v"]], b[["v"]], c1[["v"]]), l = c(a[["l"]], b[["l"]], c1[["l"]])) }, mc.cores = n_cores))
  saveRDS(D2, f2) } else D2 <- readRDS(f2)
W2 <- dcast(D2, id + method ~ half, value.var = c("u", "v", "l"))
cat("\n== D2 (Fantasia): continuous 50-min fits, first vs second half, ICC of logs and medians ==\n")
print(W2[, .(tau_p = r3(icc(u_0, u_3000)), tau_s = r3(icc(v_0, v_3000)), lambda = r3(icc(l_0, l_3000)), med_tau_p = r3(exp(median(u_0))), med_tau_s = r3(exp(median(v_0))), med_lambda = r3(exp(median(l_0)))), by = method], row.names = FALSE)
