# ==============================================================================
# experiments/resp_mod/sim.R -- EXPERIMENTAL. S1 (neutral generator with measured respiration, 6 scenarios) and S2 (M3R's own generator) (README.md).
#   PATH=/usr/bin:$PATH Rscript experiments/resp_mod/sim.R dev|conf|smoke [models, comma-separated; default M3VR,M3GR]
# The base (M3 production fit and readouts, M3R fit, S2 held-out of M3 and M3R) is cached per phase; each modulated model separately.
# ==============================================================================
args <- commandArgs(TRUE); phase <- if (length(args)) args[1] else "dev"
source("analysis/00_setup.R"); source("experiments/resp_mod/lib.R")
models <- if (length(args) > 1 && nzchar(args[2])) strsplit(args[2], ",")[[1]] else c("M3VR", "M3GR")
out <- "experiments/resp_mod/_out"; n_cores <- max(1L, min(as.integer(Sys.getenv("RESPMOD_CORES", "5")), cfg$cores)); options(width = 230); r2 <- function(x) round(x, 2)
N1 <- c(dev = 20L, conf = 30L, smoke = 1L)[[phase]]; N2 <- N1; FROM <- 100; TO <- 600; TC <- 300
jobs <- c(unlist(lapply(names(SCEN6), function(s) lapply(seq_len(N1), function(i) list(b = "S1", scen = s, sim = i, seed = id_seed(paste("respmod", phase, "S1", s, i), cfg$seed)))), recursive = FALSE),
          lapply(seq_len(N2), function(i) list(b = "S2", scen = "m3r", sim = i, seed = id_seed(paste("respmod", phase, "S2", i), cfg$seed))))
key <- function(j) paste(j$b, j$scen, j$sim)
make_data <- function(j) { g <- if (j$b == "S1") gen_resp(j$scen, j$seed) else gen_m3r(j$seed); c(g, list(des = make_design(g$rr, g$tb, g$R))) }
score <- function(ro, g, j) { sc <- score_s(ro, g$tb, g$vagal, g$symp, FROM, TO, if (j$b == "S1" && j$scen != "rest") TC else NULL)
  if (!is.null(ro$A) && !is.null(g$tone)) sc[, r_mod := cc(bin_mean(g$tb, ro$A, FROM, TO), bin_mean(g$tb, g$tone, FROM, TO))]; sc }
ho_of <- function(m, g, j, f3h) if (j$b == "S2") rm_heldout(m, g$rr, g$des, f3h) else NA_real_
tag <- function(dt, j, m, dLP, ho, fail = FALSE) dt[, `:=`(b = j$b, scen = j$scen, sim = j$sim, model = m, dLP = dLP, ho = ho, fail = fail)]

# ---- Base ----
fb <- file.path(out, sprintf("sim_%s_base.rds", phase)); B0 <- if (file.exists(fb)) readRDS(fb) else list()
todo <- Filter(function(j) !key(j) %in% vapply(B0, `[[`, "", "key"), jobs)
if (length(todo)) { log_msg("%s base: %d records", phase, length(todo))
  B <- parallel::mclapply(todo, function(j) { g <- make_data(j); f3 <- tryCatch(fit_var("M3", g$rr), error = function(e) NULL); if (is.null(f3)) return(list(key = key(j), fail = TRUE))
    fR <- tryCatch(rm_fit("M3R", g$rr, f3, g$des), error = function(e) NULL); if (is.null(fR)) return(list(key = key(j), fail = TRUE))
    f3h <- if (j$b == "S2") fit_var("M3", g$rr[seq_len(floor(0.7 * length(g$rr)))]) else NULL
    r0 <- rm_readouts(list(model = "M3", th = m3_theta0(f3), pr = rm_prep(g$rr, "M3", f3$lam, g$des))); rR <- rm_readouts(fR)
    list(key = key(j), fail = FALSE, f3 = f3, f3h = f3h, objR = fR$obj,
         rows = rbind(tag(score(r0, g, j), j, "M3", NA_real_, ho_of("M3", g, j, f3h)), tag(score(rR, g, j), j, "M3R", 0, ho_of("M3R", g, j, f3h))[, G := rR$G], fill = TRUE)) }, mc.cores = n_cores)
  saveRDS(c(B0, B), fb) }
B <- readRDS(fb); BK <- setNames(B, vapply(B, `[[`, "", "key"))

# ---- Modulated models ----
for (m in models) { f <- file.path(out, sprintf("sim_%s_%s.rds", phase, m)); R0 <- if (file.exists(f)) readRDS(f) else NULL
  done <- if (is.null(R0)) character(0) else R0[, paste(b, scen, sim)]; Jm <- Filter(function(j) !key(j) %in% done, jobs); if (!length(Jm)) next
  t0 <- Sys.time(); log_msg("%s %s: %d records", phase, m, length(Jm))
  R <- parallel::mclapply(Jm, function(j) { bk <- BK[[key(j)]]; if (bk$fail) return(data.table(b = j$b, scen = j$scen, sim = j$sim, model = m, fail = TRUE))
    g <- make_data(j); fm <- tryCatch(rm_fit(m, g$rr, bk$f3, g$des), error = function(e) NULL)
    if (is.null(fm)) return(data.table(b = j$b, scen = j$scen, sim = j$sim, model = m, fail = TRUE))
    ro <- rm_readouts(fm); tag(score(ro, g, j), j, m, bk$objR - fm$obj, ho_of(m, g, j, bk$f3h))[, `:=`(G = ro$G, sP = ro$sP, tauP = ro$tauP)] }, mc.cores = n_cores)
  bad <- vapply(R, inherits, TRUE, "try-error"); if (any(bad)) { log_msg("%s %s: %d jobs errored, first: %s", phase, m, sum(bad), as.character(R[[which(bad)[1]]])); R <- R[!bad] }
  saveRDS(rbindlist(c(list(R0), R), fill = TRUE), f); log_msg("%s %s done in %.1f min", phase, m, as.numeric(difftime(Sys.time(), t0, units = "mins"))) }

# ---- Summary ----
S <- rbindlist(c(lapply(B, function(x) if (x$fail) data.table(b = strsplit(x$key, " ")[[1]][1], model = c("M3", "M3R"), fail = TRUE) else x$rows),
                 lapply(list.files(out, sprintf("^sim_%s_M3[VG]R\\.rds$", phase), full.names = TRUE), readRDS)), fill = TRUE)
S[, model := factor(model, RM_MODELS)]; S[is.na(fail), fail := FALSE]; md <- function(x) median(x, na.rm = TRUE)
S[, `:=`(share = d_sym / (-d_vag + d_sym), share_true = d_ts / (-d_tv + d_ts))]
cat(sprintf("\n== G1 (%s): fit failure rate ==\n", phase)); print(dcast(S[, .(f = r2(mean(fail))), by = .(model, b)], model ~ b, value.var = "f"), row.names = FALSE)
S1 <- S[b == "S1" & !fail]
cat(sprintf("\n== S1 (%s): median r vagal / r sympathetic ==\n", phase))
print(dcast(S1[, .(v = sprintf("%.2f/%.2f", md(r_vag), md(r_sym))), by = .(scen, model)], model ~ scen, value.var = "v"), row.names = FALSE)
cat("x_s share of the sustained change, median [truth] |error|:\n")
print(dcast(S1[scen %in% c("vagal_only", "symp_only", "tilt", "exercise"), .(v = sprintf("%.2f [%.2f] %.2f", md(share), md(share_true), md(abs(share - share_true)))), by = .(scen, model)], model ~ scen, value.var = "v"), row.names = FALSE)
s1 <- S1[, .(vo_share = md(share[scen == "vagal_only"]), mean_err = mean(sapply(c("vagal_only", "symp_only", "tilt", "exercise"), function(s) md(abs(share - share_true)[scen == s]))),
             vo_false_s = mean(abs(z_sym[scen == "vagal_only"]) >= 1, na.rm = TRUE), so_detect = mean(z_sym[scen == "symp_only"] >= 1, na.rm = TRUE),
             rd_false_v = mean(abs(z_vag[scen == "resp_depth"]) >= 1, na.rm = TRUE), vo_dLP2 = mean(dLP[scen == "vagal_only"] >= 2, na.rm = TRUE),
             r_mod = md(r_mod[scen %in% c("vagal_only", "tilt", "exercise")])), by = model]
rr1 <- S1[, .(rv = md(r_vag), rs = md(r_sym)), by = .(scen, model)]; rr1 <- merge(rr1, rr1[model == "M3R", .(scen, rv0 = rv, rs0 = rs)], by = "scen")
s1 <- merge(s1, rr1[, .(worst_r = min(rv - rv0, rs - rs0), best_r = max(rv - rv0, rs - rs0), n_sym_up = sum(rs - rs0 >= 0.03)), by = model], by = "model"); R3 <- s1[model == "M3R"]
s1[, `:=`(P1 = vo_dLP2 >= 0.6, P3 = best_r >= 0.03 | mean_err <= R3$mean_err - 0.05 | rd_false_v <= R3$rd_false_v - 0.20,
          B2 = worst_r >= -0.02 & (vo_share <= R3$vo_share - 0.10 | mean_err <= R3$mean_err - 0.05 | rd_false_v <= R3$rd_false_v - 0.20),
          R1 = vo_false_s <= 0.5 & vo_share <= 0.25 & so_detect >= 0.9 & rd_false_v <= 0.2)]
cat("\nS1 criteria inputs (against M3R):\n"); print(s1[order(model), lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)
S2 <- S[b == "S2" & !fail]; g2 <- S2[, .(ho = mean(ho, na.rm = TRUE), rv = md(r_vag), rs = md(r_sym), dLP2 = mean(dLP >= 2, na.rm = TRUE)), by = model]
g2 <- merge(g2, S2[, .(model, sim, ho)][S2[model == "M3R", .(sim, ho0 = ho)], on = "sim"][, .(gain = mean(ho - ho0, na.rm = TRUE)), by = model], by = "model")
g2[, `:=`(G2 = gain >= -0.005 & rv >= g2[model == "M3R", rv] - 0.02 & rs >= g2[model == "M3R", rs] - 0.02, P2 = dLP2 <= 0.3)]
cat(sprintf("\n== S2 (%s): M3R's generator: held-out gain over M3R, tracking, ΔLP >= 2 share ==\n", phase)); print(g2[order(model), lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)], row.names = FALSE)
cat("\nModulation parameters (median, S1 by scenario):\n"); print(dcast(S1[model %in% c("M3VR", "M3GR"), .(v = sprintf("sP %.2f tauP %.0f", md(sP), md(tauP))), by = .(model, scen)], model ~ scen, value.var = "v"), row.names = FALSE)
saveRDS(list(s1 = s1, g2 = g2, g1 = S[, .(fail = mean(fail)), by = .(model, b)]), file.path(out, sprintf("sim_%s_summary.rds", phase)))
