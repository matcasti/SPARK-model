# ==============================================================================
# experiments/multiwindow/real.R -- EXPERIMENTAL. Fantasia: interleaved window sets O / E, test-retest, kinetic held-out score, group validity (README.md).
#   Rscript experiments/multiwindow/real.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/multiwindow/lib.R")
out <- "experiments/multiwindow/_out"; dir.create(out, showWarnings = FALSE); options(width = 200); n_cores <- max(1L, min(7L, cfg$cores))
d <- load_dataset("fantasia", cfg); ids <- names(d$rr); f_grid <- file.path(out, "real_grids.rds")
if (!file.exists(f_grid)) {
  jobs <- unlist(lapply(ids, function(id) lapply(1:10, function(w) list(id = id, w = w))), recursive = FALSE)
  one <- function(j) { rr <- window_rec(d$rec_full[[j$id]], start_s = (j$w - 1) * 600, duration_s = 600)$rr; rr <- rr[is.finite(rr)]
    if (length(rr) < 300) return(list(id = j$id, w = j$w, s = NULL)); s <- prepare_series(rr); list(id = j$id, w = j$w, s = s, g = win_grid(s), p1 = fit_p1(s)) }
  log_msg("Fantasia: %d windows", length(jobs)); R <- parallel::mclapply(jobs, one, mc.cores = n_cores); saveRDS(R, f_grid)
} else R <- readRDS(f_grid)
W <- lapply(ids, function(id) { r <- R[vapply(R, function(x) x$id == id, TRUE)]; r <- r[order(vapply(r, `[[`, 0L, "w"))]
  list(s = lapply(r, `[[`, "s"), g = lapply(r, `[[`, "g"), p1 = do.call(rbind, lapply(r, function(x) if (is.null(x$s)) c(u = NA, v = NA, l = NA) else x$p1)),
       ok = vapply(r, function(x) !is.null(x$s), TRUE)) }); names(W) <- ids
cat(sprintf("Valid windows: %d of %d\n", sum(sapply(W, function(w) sum(w$ok))), 10 * length(ids)))
sets <- list(O = c(1, 3, 5, 7, 9), E = c(2, 4, 6, 8, 10)); win <- lapply(sets, function(st) setNames(lapply(ids, function(id) st[W[[id]]$ok[st]]), ids))
M <- rbindlist(lapply(names(sets), function(st) rbindlist(lapply(c(1, 2, 3, 5), function(k) { log_msg("set %s, k = %d", st, k); methods_k(W, win[[st]], k, n_cores) }), fill = TRUE)[, set := st]), fill = TRUE)
# kinetic held-out score: estimates from set O, scored on every valid window of set E
iO <- which(M$set == "O")
M[iO, heldout := unlist(parallel::mclapply(iO, function(i) { id <- M$id[i]; heldout(W[[id]]$s[win$E[[id]]], M$u[i], M$v[i], M$l[i], M$method[i] %in% c("Jl", "Hl")) }, mc.cores = n_cores))]
saveRDS(M, file.path(out, "real_methods.rds"))
r3 <- function(x) round(x, 3)
O <- M[set == "O"]; E <- M[set == "E"]; OE <- merge(O, E, by = c("id", "method", "k"), suffixes = c("_O", "_E"))
cat("\n== Fantasia: test-retest ICC between interleaved window sets O and E (logs) ==\n")
I <- OE[, .(tau_p = r3(icc(u_O, u_E)), tau_s = r3(icc(v_O, v_E)), lambda = r3(icc(l_O, l_E)), med_tau_p = r3(exp(median(u_O))), med_tau_s = r3(exp(median(v_O))), med_lambda = r3(exp(median(l_O)))), by = .(method, k)]
print(I[order(method, k)], row.names = FALSE)
bt <- function(x, B = 2000) { x <- x[is.finite(x)]; b <- with_seed(1, replicate(B, mean(sample(x, replace = TRUE)))); c(mean(x), quantile(b, c(.025, .975))) }
ref <- O[method == "P1" & k == 1, .(id, ref = heldout)]
cat("\n== Kinetic held-out score on set E (kinetics from set O), difference from P1 (nats/beat), mean [bootstrap 95% CI] ==\n")
Hd <- merge(O, ref, by = "id")[, { b <- bt(heldout - ref); .(diff = sprintf("%.4f [%.4f, %.4f]", b[1], b[2], b[3]), lo = b[2]) }, by = .(method, k)]; print(Hd[order(method, k), .(method, k, diff)], row.names = FALSE)
auc <- function(x, young) { a <- x[young]; b <- x[!young]; mean(outer(a, b, ">") + 0.5 * outer(a, b, "==")) }
cat("\n== Young vs older AUC (set O; > 0.5 = young larger) ==\n")
print(O[, .(tau_p = r3(auc(u, grepl("y", id))), tau_s = r3(auc(v, grepl("y", id))), lambda = r3(auc(l, grepl("y", id)))), by = .(method, k)][order(method, k)], row.names = FALSE)
anc <- O[method == "Avg" & k == 5, .(id, l_anchor = l)]
cat("\n== Split: Spearman of the data-determined lambda with the mean window anchor (set O, k = 5) ==\n")
for (m in c("Jl", "Hl")) { x <- merge(O[method == m & k == 5], anc, by = "id"); cat(sprintf("%s: rho = %.2f; median lambda %.2f vs anchor %.2f\n", m, cor(x$l, x$l_anchor, method = "spearman"), exp(median(x$l)), exp(median(x$l_anchor)))) }
g <- function(m, kk, col) I[I$method == m & I$k == kk][[col]]; lo <- function(m, kk) Hd[Hd$method == m & Hd$k == kk]$lo
cat(sprintf("\nC1 (Fantasia): ICC tau_s J_5 = %.2f, Jw_5 = %.2f (one >= 0.6); held-out J_5 - P1 lower bound %.4f (> -0.002)\n", g("J", 5, "tau_s"), g("Jw", 5, "tau_s"), lo("J", 5)))
cat(sprintf("C2 (Fantasia): ICC tau_s H_1 = %.2f vs P1 = %.2f (gain >= 0.1); held-out H_1 - P1 lower bound %.4f (> -0.002)\n", g("H", 1, "tau_s"), g("P1", 1, "tau_s"), lo("H", 1)))
cat(sprintf("C3 (Fantasia): ICC lambda Jl_5 = %.2f (>= 0.6); Hl_5 = %.2f\n", g("Jl", 5, "lambda"), g("Hl", 5, "lambda")))
