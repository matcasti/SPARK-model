# ==============================================================================
# experiments/physobs/sim.R -- EXPERIMENTAL. S1 (neutral generator, 6 scenarios), S3 (mechanism generators), S2 (M3's generator) (README.md).
#   PATH=/usr/bin:$PATH Rscript experiments/physobs/sim.R dev|conf [models, comma-separated; default all but M3]
# The M3 base (production fit, refined objective for ΔLP, readouts, S2 held-out) is cached once per phase; each model is cached separately.
# ==============================================================================
args <- commandArgs(TRUE); phase <- if (length(args)) args[1] else "dev"
source("analysis/00_setup.R"); source("experiments/physobs/lib.R")
models <- if (length(args) > 1 && nzchar(args[2])) strsplit(args[2], ",")[[1]] else setdiff(PH_MODELS, "M3")
out <- "experiments/physobs/_out"; n_cores <- max(1L, min(7L, cfg$cores)); options(width = 230); r2 <- function(x) round(x, 2)
N1 <- c(dev = 20L, conf = 30L, smoke = 1L)[[phase]]; N3 <- c(dev = 15L, conf = 20L, smoke = 1L)[[phase]]; N2 <- N1
FROM <- 100; TO <- 600; TC <- 300; S3_SCEN <- c("rest", "vagal_only", "symp_only")
sd_ <- function(...) id_seed(paste("physobs", phase, ...), cfg$seed)
jobs <- c(unlist(lapply(names(SCEN6), function(s) lapply(seq_len(N1), function(i) list(b = "S1", mech = "none", scen = s, sim = i, seed = sd_("S1", s, i)))), recursive = FALSE),
          unlist(lapply(MECHS, function(m) unlist(lapply(S3_SCEN, function(s) lapply(seq_len(N3), function(i) list(b = "S3", mech = m, scen = s, sim = i, seed = sd_("S3", m, s, i)))), recursive = FALSE)), recursive = FALSE),
          lapply(seq_len(N2), function(i) list(b = "S2", mech = "m3", scen = "m3", sim = i, seed = sd_("S2", i))))
key <- function(j) paste(j$b, j$mech, j$scen, j$sim)
make_data <- function(j) {
  if (j$b == "S2") { s <- simulate_rr(600, nu0 = 1.15, kp = 1 / 4, ks = 1 / 150, sig2 = 9e-4, lp = 2.5, lR = 0.02, seed = j$seed); return(list(rr = s$rr, tb = cumsum(s$rr), tv = s$x_p, ts = s$x_s)) }
  g <- gen_phys(j$mech, j$scen, j$seed); list(rr = g$rr, tb = g$tb, tv = g$vagal, ts = g$symp) }
score <- function(ro, d, j) score_s(ro, d$tb, d$tv, d$ts, FROM, TO, if (j$b == "S2" || j$scen == "rest" || j$scen == "resp_depth") NULL else TC)

# ---- Base ----
fb <- file.path(out, sprintf("sim_%s_base.rds", phase))
B0 <- if (file.exists(fb)) readRDS(fb) else list(); todo <- Filter(function(j) !key(j) %in% vapply(B0, `[[`, "", "key"), jobs)
if (length(todo)) { log_msg("%s base: %d records", phase, length(todo))
  B <- parallel::mclapply(todo, function(j) { d <- make_data(j); f3 <- tryCatch(fit_var("M3", d$rr), error = function(e) NULL); if (is.null(f3)) return(list(key = key(j), fail = TRUE))
    fm <- ph_fit("M3", d$rr, f3); ro <- ph_readouts(list(model = "M3", th = m3_base(f3, "M3"), pr = ph_prep(d$rr, "M3", f3$lam)))
    f3h <- if (j$b == "S2") fit_var("M3", d$rr[seq_len(floor(0.7 * length(d$rr)))]) else NULL
    list(key = key(j), fail = FALSE, f3 = f3, f3h = f3h, obj0 = if (is.null(fm)) NA_real_ else fm$obj,
         row = score(ro, d, j)[, `:=`(b = j$b, mech = j$mech, scen = j$scen, sim = j$sim, model = "M3", dLP = 0, ho = if (j$b == "S2") ph_heldout("M3", d$rr, f3h = f3h) else NA_real_)]) }, mc.cores = n_cores)
  saveRDS(c(B0, B), fb) }
B <- readRDS(fb); BK <- setNames(B, vapply(B, `[[`, "", "key"))

# ---- Per model ----
for (m in models) { f <- file.path(out, sprintf("sim_%s_%s.rds", phase, m)); R0 <- if (file.exists(f)) readRDS(f) else NULL
  done <- if (is.null(R0)) character(0) else R0[, paste(b, mech, scen, sim)]
  Jm <- Filter(function(j) (j$b != "S3" || j$mech == m) && !key(j) %in% done, jobs); if (!length(Jm)) next; t0 <- Sys.time(); log_msg("%s %s: %d records", phase, m, length(Jm))
  R <- parallel::mclapply(Jm, function(j) { bk <- BK[[key(j)]]; base <- data.table(b = j$b, mech = j$mech, scen = j$scen, sim = j$sim, model = m)
    if (bk$fail) return(base[, fail := TRUE]); d <- make_data(j)
    fm <- tryCatch(ph_fit(m, d$rr, bk$f3), error = function(e) NULL); if (is.null(fm)) return(base[, fail := TRUE])
    ro <- ph_readouts(fm); mpar <- ph_mech(fm)
    cbind(base, score(ro, d, j))[, `:=`(fail = FALSE, dLP = bk$obj0 - fm$obj, sign_ok = ph_sign_ok(m, mpar),
      ho = if (j$b == "S2") ph_heldout(m, d$rr, f3h = bk$f3h) else NA_real_, pars = list(mpar))] }, mc.cores = n_cores)
  bad <- vapply(R, inherits, TRUE, "try-error"); if (any(bad)) { log_msg("%s %s: %d jobs errored, first: %s", phase, m, sum(bad), as.character(R[[which(bad)[1]]])); R <- R[!bad] }
  R <- rbindlist(c(list(R0), R), fill = TRUE); saveRDS(R, f); log_msg("%s %s done in %.1f min", phase, m, as.numeric(difftime(Sys.time(), t0, units = "mins"))) }

# ---- Summary ----
M0 <- rbindlist(lapply(B, `[[`, "row"), fill = TRUE)[, fail := FALSE]
S <- rbindlist(c(list(M0), lapply(list.files(out, sprintf("^sim_%s_(%s)\\.rds$", phase, paste(setdiff(PH_MODELS, "M3"), collapse = "|")), full.names = TRUE), readRDS)), fill = TRUE)
lev <- PH_MODELS[PH_MODELS %in% unique(S$model)]; S[, model := factor(model, lev)]
S[, `:=`(share = d_sym / (-d_vag + d_sym), share_true = d_ts / (-d_tv + d_ts))]
md <- function(x) median(x, na.rm = TRUE)

cat(sprintf("\n== G1 (%s): fit failure rate by battery ==\n", phase)); print(dcast(S[, .(f = r2(mean(fail))), by = .(model, b)], model ~ b, value.var = "f"), row.names = FALSE)

S1 <- S[b == "S1" & !fail]
cat(sprintf("\n== S1 (%s): median r vagal / r sympathetic ==\n", phase))
print(dcast(S1[, .(v = sprintf("%.2f/%.2f", md(r_vag), md(r_sym))), by = .(scen, model)], model ~ scen, value.var = "v"), row.names = FALSE)
cat("x_s share of the sustained change, median [truth]; median |share error|:\n")
print(dcast(S1[!scen %in% c("rest", "resp_depth"), .(v = sprintf("%.2f [%.2f] %.2f", md(share), md(share_true), md(abs(share - share_true)))), by = .(scen, model)], model ~ scen, value.var = "v"), row.names = FALSE)
s1 <- S1[, .(
  worst_r = NA_real_, vo_share = md(share[scen == "vagal_only"]), mean_err = mean(sapply(c("vagal_only", "symp_only", "tilt", "exercise"), function(s) md(abs(share - share_true)[scen == s]))),
  vo_false_s = mean(abs(z_sym[scen == "vagal_only"]) >= 1, na.rm = TRUE), so_detect = mean(z_sym[scen == "symp_only"] >= 1, na.rm = TRUE),
  rest_dLP2 = mean(dLP[scen == "rest"] >= 2, na.rm = TRUE)), by = model]
rr1 <- S1[, .(rv = md(r_vag), rs = md(r_sym)), by = .(scen, model)]; rr1 <- merge(rr1, rr1[model == "M3", .(scen, rv0 = rv, rs0 = rs)], by = "scen")
s1 <- merge(s1[, worst_r := NULL], rr1[, .(worst_r = min(rv - rv0, rs - rs0), n_sym_up = sum(rs - rs0 >= 0.03)), by = model], by = "model")
m3 <- s1[model == "M3"]
s1[, `:=`(B2 = worst_r >= -0.02 & (vo_share <= m3$vo_share - 0.10 | mean_err <= m3$mean_err - 0.05 | n_sym_up >= 2), R1 = vo_false_s <= 0.5 & vo_share <= 0.25 & so_detect >= 0.9, P2 = rest_dLP2 <= 0.3)]
cat("\nS1 criteria inputs (P2 specificity, B2 states, R1 split):\n"); print(s1[order(model), lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)

S3 <- S[b == "S3" & !fail]; S3m <- S3[model == "M3" | as.character(model) == mech]
cat(sprintf("\n== S3 (%s): each mechanism's generator, M3 vs the matching model: median r vagal / sympathetic, |share error| ==\n", phase))
print(dcast(S3m[, .(v = sprintf("%.2f/%.2f e%.2f", md(r_vag), md(r_sym), md(abs(share - share_true)))), by = .(mech, scen, model = ifelse(model == "M3", "M3", "model"))], mech + scen ~ model, value.var = "v"), row.names = FALSE)
p3 <- S3m[, .(rv = md(r_vag), rs = md(r_sym), e = md(abs(share - share_true))), by = .(mech, scen, who = ifelse(model == "M3", "M3", "X"))]
p3 <- dcast(p3, mech + scen ~ who, value.var = c("rv", "rs", "e"))
p3 <- p3[, .(P3 = any(rv_X >= rv_M3 + 0.03 | rs_X >= rs_M3 + 0.03) | md(e_X[scen != "rest"]) <= md(e_M3[scen != "rest"]) - 0.05), by = mech]
p1 <- S3[model != "M3" & as.character(model) == mech, .(dLP2 = mean(dLP >= 2, na.rm = TRUE), sign = mean(sign_ok, na.rm = TRUE)), by = mech][, P1 := dLP2 >= 0.6 & (is.na(sign) | sign >= 0.8)]
cat("\nS3 criteria (P1 detectable, P3 helps when present):\n"); print(merge(p1, p3, by = "mech")[, lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)

S2 <- S[b == "S2" & !fail]; g2 <- S2[, .(ho = mean(ho, na.rm = TRUE), rv = md(r_vag), rs = md(r_sym)), by = model]
g2 <- merge(g2, S2[model != "M3", .(model, sim, ho)][S2[model == "M3", .(sim, ho0 = ho)], on = "sim"][, .(gain = mean(ho - ho0, na.rm = TRUE)), by = model], by = "model", all.x = TRUE)
g2[, G2 := (is.na(gain) | gain >= -0.005) & rv >= g2[model == "M3", rv] - 0.02 & rs >= g2[model == "M3", rs] - 0.02]
cat(sprintf("\n== S2 (%s): M3's generator: held-out gain over M3 and tracking ==\n", phase)); print(g2[order(model), lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)], row.names = FALSE)

cat("\nMechanism parameters (median; S1 rest and S3 own generator):\n")
pp <- S[model %in% MECHS & !fail & ((b == "S1" & scen == "rest") | (b == "S3" & as.character(model) == mech)) & lengths(pars) > 0]
for (mm in intersect(MECHS, unique(as.character(pp$model)))) for (bb in c("S1", "S3")) { q <- pp[model == mm & b == bb]; if (!nrow(q)) next
  cat(sprintf("  %-5s %s (n %d): %s\n", mm, bb, nrow(q), paste(sprintf("%s %.3g", names(q$pars[[1]]), sapply(names(q$pars[[1]]), function(k) median(sapply(q$pars, `[[`, k)))), collapse = ", "))) }
saveRDS(list(s1 = s1, p1 = p1, p3 = p3, g2 = g2, g1 = S[, .(fail = mean(fail)), by = .(model, b)]), file.path(out, sprintf("sim_%s_summary.rds", phase)))
