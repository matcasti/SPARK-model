# ==============================================================================
# experiments/physobs/real.R -- EXPERIMENTAL. Fantasia (held-out, PPC, reliability), exercise (held-out, rest-to-end changes) and, in confirmation,
# Lancaster (pharmacology; BARO's latent pressure against finger arterial pressure) (README.md).
#   PATH=/usr/bin:$PATH Rscript experiments/physobs/real.R dev|conf|smoke [models, comma-separated; default all but M3] [batteries: F,E,L]
# ==============================================================================
args <- commandArgs(TRUE); phase <- if (length(args)) args[1] else "dev"
source("analysis/00_setup.R"); source("experiments/physobs/lib.R")
models <- if (length(args) > 1 && nzchar(args[2])) strsplit(args[2], ",")[[1]] else setdiff(PH_MODELS, "M3")
bats <- if (length(args) > 2) strsplit(args[3], ",")[[1]] else if (phase == "conf") c("F", "E", "L") else c("F", "E")
out <- "experiments/physobs/_out"; n_cores <- max(1L, min(as.integer(Sys.getenv("PHYSOBS_CORES", "7")), cfg$cores)); options(width = 230); r2 <- function(x) round(x, 2)
cached <- function(name, expr) { f <- file.path(out, paste0(name, ".rds")); if (file.exists(f)) return(readRDS(f)); v <- expr; saveRDS(v, f); v }
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }
auc <- function(x, g) { x1 <- x[g]; x0 <- x[!g]; mean(outer(x1, x0, ">") + 0.5 * outer(x1, x0, "==")) }
md <- function(x) median(x, na.rm = TRUE); N_PPC <- 10L

#' PPC: real statistics and |z| against N_PPC simulations from the fit.
ppc <- function(f, rr, seed0) { real <- ppc_stats(rr); S <- t(sapply(seq_len(N_PPC), function(i) { s <- tryCatch(ph_simulate(f, sum(rr), seed0 + i), error = function(e) NULL)
  if (is.null(s) || length(s) < 100) rep(NA_real_, 3) else ppc_stats(s) })); z <- (real - colMeans(S, na.rm = TRUE)) / apply(S, 2, sd, na.rm = TRUE)
  setNames(as.list(c(real, z)), c(paste0("real_", names(real)), paste0("z_", names(real)))) }
#' One record for one model (M3 = the production fit run in this filter). base: list(f3, f3h, obj0) from the M3 base.
rec_model <- function(m, rr, base, ho = FALSE, do_ppc = FALSE, seed0 = 1L) {
  f <- if (m == "M3") list(model = "M3", th = m3_base(base$f3, "M3"), pr = ph_prep(rr, "M3", base$f3$lam), obj = base$obj0) else tryCatch(ph_fit(m, rr, base$f3), error = function(e) NULL)
  if (is.null(f)) return(NULL); ro <- ph_readouts(f); dg <- diag_pit(ro$pit, ro$gm); mp <- ph_mech(f)
  c(list(model = m, f = f, ro = ro, dLP = base$obj0 - f$obj, sign_ok = ph_sign_ok(m, mp), pars = mp, lsd_v = log(sd(ro$vagal)), lsd_s = log(sd(ro$symp)),
         ks_ok = dg[["ks_ok"]], pacf = dg[["pacf_viol"]], ho = if (ho) ph_heldout(m, rr, f3h = base$f3h) else NA_real_), if (do_ppc) ppc(f, rr, seed0) else list()) }
base_of <- function(rr, ho) { f3 <- fit_var("M3", rr); if (is.null(f3)) return(NULL); fm <- ph_fit("M3", rr, f3)
  list(f3 = f3, obj0 = if (is.null(fm)) NA_real_ else fm$obj, f3h = if (ho) fit_var("M3", rr[seq_len(floor(0.7 * length(rr)))]) else NULL) }
row_of <- function(r, ...) if (is.null(r)) NULL else data.table(..., model = r$model, dLP = r$dLP, sign_ok = r$sign_ok, lsd_v = r$lsd_v, lsd_s = r$lsd_s, ks_ok = r$ks_ok, pacf = r$pacf, ho = r$ho,
  porta = r$real_porta %||% NA_real_, z_porta = r$z_porta %||% NA_real_, z_guzik = r$z_guzik %||% NA_real_, z_lvl = r$z_lvl %||% NA_real_, pars = list(r$pars))
`%||%` <- function(a, b) if (is.null(a)) b else a
run_models <- function(pfx, items, fun) for (m in c("M3", models)) cached(sprintf("%s_%s_%s", pfx, phase, m), { log_msg("%s %s %s", pfx, phase, m); t0 <- Sys.time()
  R <- parallel::mclapply(items, function(x) tryCatch(fun(m, x), error = function(e) conditionMessage(e)), mc.cores = n_cores)
  err <- vapply(R, function(r) is.character(r) || inherits(r, "try-error"), TRUE); if (any(err)) log_msg("%s %s %s: %d errors, first: %s", pfx, phase, m, sum(err), as.character(R[[which(err)[1]]])[1])
  R <- rbindlist(Filter(function(r) !is.null(r) && is.data.frame(r), R), fill = TRUE)
  log_msg("%s %s %s done in %.1f min (%d rows)", pfx, phase, m, as.numeric(difftime(Sys.time(), t0, units = "mins")), nrow(R)); R })

# ---- Fantasia ----
if ("F" %in% bats) {
  d_f <- load_dataset("fantasia", cfg); grp <- d_f$index[, .(id = SubjectID, older = Group == "older")]
  WINS <- if (phase == "conf") list(E = c(4800, 5400), F = c(5400, 6000)) else list(A = c(600, 1200), B = c(1200, 1800)); W1 <- names(WINS)[1]
  ids <- names(d_f$rr); if (phase == "smoke") ids <- ids[c(1, 25, 33)]
  f_data <- function(id, win) { wr <- window_rec(d_f$rec_full[[id]], start_s = WINS[[win]][1], duration_s = 600); wr$rr[is.finite(wr$rr)] }
  FB <- cached(sprintf("F_%s_base", phase), { jobs <- CJ(id = ids, win = names(WINS))
    parallel::mclapply(seq_len(nrow(jobs)), function(i) { j <- jobs[i]; b <- base_of(f_data(j$id, j$win), j$win == W1); if (is.null(b)) NULL else c(list(id = j$id, win = j$win), b) }, mc.cores = n_cores) })
  FB <- Filter(Negate(is.null), FB)
  run_models("F", FB, function(m, x) { rr <- f_data(x$id, x$win); r <- rec_model(m, rr, x, ho = x$win == W1, do_ppc = x$win == W1, seed0 = id_seed(paste("ppc", x$id), 1L)); row_of(r, id = x$id, win = x$win) })
}

# ---- Exercise ----
if ("E" %in% bats) {
  d_ex <- load_dataset("exercise", cfg); ex_ids <- names(d_ex$rr); set.seed(21); a21 <- sort(sample(ex_ids, 60)); set.seed(22); a22 <- sort(sample(setdiff(ex_ids, a21), 60))
  EX_IDS <- switch(phase, dev = a21, conf = a22, smoke = a21[1:3])
  fe <- read_result("fit_exercise", cfg); end_method <- exercise_settings(cfg, read_result("recovery_choice", cfg, required = FALSE))$end_method
  EB <- cached(sprintf("E_%s_base", phase), parallel::mclapply(EX_IDS, function(id) { st <- fe$states[SubjectID == id]; b <- base_of(st$RR_Interval, TRUE); if (is.null(b)) return(NULL)
    ev <- tryCatch(exercise_define_events(copy(st), id, fe$params[[id]], end_method, cfg), error = function(e) NULL)
    ok <- !is.null(ev) && is.finite(ev$t_on) && is.finite(ev$t_end) && ev$t_on - cfg$exercise$rest_skip_s >= 30; tb <- st$Time
    c(list(id = id, rest = if (ok) tb >= cfg$exercise$rest_skip_s & tb < ev$t_on - 5 else NULL, endw = if (ok) tb >= ev$t_end - cfg$exercise$end_window_s & tb <= ev$t_end else NULL), b) }, mc.cores = n_cores))
  EB <- Filter(Negate(is.null), EB)
  run_models("E", EB, function(m, x) { rr <- fe$states[SubjectID == x$id, RR_Interval]; r <- rec_model(m, rr, x, ho = TRUE); if (is.null(r)) return(NULL)
    dd <- function(a) if (is.null(x$rest)) NA_real_ else mean(a[x$endw]) - mean(a[x$rest])
    row_of(r, id = x$id)[, `:=`(d_v = dd(r$ro$vagal), d_s = dd(r$ro$symp))] })
}

# ---- Lancaster (confirmation; smoke for testing) ----
bp_beats <- function(s, tb) { f <- file.path(out, "bp", sprintf("bp_S%d_d%d.rds", s$subject, s$day))
  if (!file.exists(f)) { dir.create(dirname(f), showWarnings = FALSE)
    x <- fread(cmd = sprintf("unzip -p '%s' 'Subject%d_day%d/Blood Pressure.dat' | tr -d '\\000'", cfg$paths$blockade_zip, s$subject, s$day), sep = "\t", header = FALSE, col.names = c("t", "v"), colClasses = "character")[, `:=`(t = as.numeric(t), v = as.numeric(v))]
    x <- x[is.finite(t) & is.finite(v), .(bp = mean(v)), by = .(k = floor(t * 10))][, t := (k + 0.5) / 10]; saveRDS(x[, .(t, bp)], f) }
  x <- readRDS(f); k <- findInterval(x$t, c(-Inf, tb)); m <- x[, .(bp = mean(bp)), by = .(k = k)]; out <- rep(NA_real_, length(tb)); ok <- m$k >= 2 & m$k <= length(tb)
  out[m$k[ok]] <- m$bp[ok]; out }                                                                  # mean pressure over each beat interval (beat k ends at tb[k])
if ("L" %in% bats && phase %in% c("conf", "smoke")) {
  protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); sess <- unique(protocol[, .(subject, day)]); if (phase == "smoke") sess <- sess[1:2]
  l_data <- function(s) { pr <- protocol[subject == s$subject & day == s$day]; tk <- blockade_peaks(cfg, s$subject, s$day); tk <- tk[tk >= min(pr$t0) & tk <= max(pr$t1)]
    tb <- tk[-1]; rr <- diff(tk); ok <- rr > 0.25 & rr < 2.5; list(pr = pr, tb = tb[ok], rr = rr[ok]) }
  LB <- cached(sprintf("L_%s_base", phase), parallel::mclapply(seq_len(nrow(sess)), function(i) { s <- sess[i]; d <- l_data(s); b <- base_of(d$rr, FALSE); if (is.null(b)) NULL else c(list(s = s), b) }, mc.cores = n_cores))
  LB <- Filter(Negate(is.null), LB)
  run_models("L", LB, function(m, x) { d <- l_data(x$s); r <- rec_model(m, d$rr, x); if (is.null(r)) return(NULL)
    bp <- if (m == "BARO") bp_beats(x$s, d$tb) else NULL
    d$pr[, { k <- d$tb >= t0 + 20 & d$tb <= t1
      .(vagal = mean(r$ro$vagal[k]), symp = mean(r$ro$symp[k]), r_bp = if (!is.null(bp)) suppressWarnings(cor(r$ro$p[k], bp[k], use = "complete.obs")) else NA_real_) },
      by = .(subject, day, cond, breathing)][, `:=`(model = m, dLP = r$dLP)] })
}

# ---- Summary ----
load_all <- function(pfx) rbindlist(lapply(c("M3", setdiff(PH_MODELS, "M3")), function(m) { f <- file.path(out, sprintf("%s_%s_%s.rds", pfx, phase, m)); if (file.exists(f)) readRDS(f) }), fill = TRUE)
ordm <- function(x) x[order(match(model, PH_MODELS))]; HO <- list(); REAL <- list()
if ("F" %in% bats) { FA <- load_all("F"); REAL$F <- FA[win == W1]
  Fw <- dcast(FA, id + model ~ win, value.var = c("lsd_v", "lsd_s")); setnames(Fw, sub(paste0("_", names(WINS)[1], "$"), "_1", sub(paste0("_", names(WINS)[2], "$"), "_2", names(Fw))))
  Fi <- merge(Fw, grp, by = "id")[, .(icc_v = icc(lsd_v_1, lsd_v_2), icc_s = icc(lsd_s_1, lsd_s_2), auc_v = auc(lsd_v_1, !older)), by = model]
  P <- FA[win == W1, .(n = .N, ks = mean(ks_ok, na.rm = TRUE), pacf = as.numeric(md(pacf)), cal_porta = mean(abs(z_porta) <= 1.645, na.rm = TRUE), cal_guzik = mean(abs(z_guzik) <= 1.645, na.rm = TRUE),
                       cal_lvl = mean(abs(z_lvl) <= 1.645, na.rm = TRUE), dLP2 = mean(dLP >= 2, na.rm = TRUE)), by = model]
  cat(sprintf("\n== Fantasia (%s): residuals, PPC calibration (share within ±1.645 SD; ideal 0.9), reliability (ICC of ln SD of readouts), ΔLP >= 2 share ==\n", phase))
  print(ordm(merge(P, Fi, by = "model"))[, lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)
  cat(sprintf("Real Porta index, median %.1f (50 = time-reversible)\n", md(FA[model == "M3" & win == W1, porta])))
  HO$F <- merge(FA[win == W1, .(id, model, ho)], FA[win == W1 & model == "M3", .(id, ho0 = ho)], by = "id") }
if ("E" %in% bats) { EA <- load_all("E"); REAL$E <- EA
  cat(sprintf("\n== Exercise (%s): rest-to-end changes (vagal falls and sympathetic rises), x_s share of the net change, residuals, ΔLP >= 2 share ==\n", phase))
  print(ordm(EA[, .(n = .N, both = r2(mean(d_v < 0 & d_s > 0, na.rm = TRUE)), share_s = r2(md(d_s / (-d_v + d_s))), ks = r2(mean(ks_ok, na.rm = TRUE)), pacf = as.numeric(md(pacf)), dLP2 = r2(mean(dLP >= 2, na.rm = TRUE))), by = model]), row.names = FALSE)
  HO$E <- merge(EA[, .(id, model, ho)], EA[model == "M3", .(id, ho0 = ho)], by = "id") }
if (length(HO)) { H <- rbindlist(HO, idcol = "ds")[model != "M3"]
  Hg <- H[, { b <- boot_ci(ho - ho0); .(gain = round(b[1], 4), lo = round(b[2], 4), n = sum(is.finite(ho - ho0))) }, by = .(ds, model)]
  cat(sprintf("\n== Held-out gain over M3 (%s), nats/beat (mean, bootstrap lower bound) ==\n", phase)); print(ordm(dcast(Hg, model ~ ds, value.var = c("gain", "lo", "n"))), row.names = FALSE)
  R <- rbindlist(REAL, fill = TRUE, idcol = "ds")
  sg <- R[model %in% MECHS, .(dLP2 = mean(dLP >= 2, na.rm = TRUE), same_sign = { s <- unlist(lapply(pars, function(p) switch(as.character(model[1]), TH = p$omega > 0.5, PRC = p$z1 > 0, KIN = p$rv > 0, MUL = p$c > 0, NA)))
    if (all(is.na(s))) NA_real_ else max(mean(s, na.rm = TRUE), 1 - mean(s, na.rm = TRUE)) }), by = model]
  cat("\nReal ΔLP >= 2 share (Fantasia first window + exercise) and sign consistency:\n"); print(ordm(sg)[, lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)
  cat("\nMechanism parameters on real data (median):\n")
  for (mm in intersect(MECHS, unique(R$model))) { q <- R[model == mm & lengths(pars) > 0]; if (!nrow(q)) next; nm <- names(q$pars[[1]])
    cat(sprintf("  %-5s (n %d): %s\n", mm, nrow(q), paste(sprintf("%s %.3g", nm, sapply(nm, function(k) median(sapply(q$pars, `[[`, k)))), collapse = ", "))) }
  saveRDS(list(H = H, Hg = Hg, sg = sg, P = if (exists("P")) merge(P, Fi, by = "model") else NULL), file.path(out, sprintf("real_%s_summary.rds", phase))) }
if ("L" %in% bats && phase %in% c("conf", "smoke")) { L <- load_all("L")[breathing == "spontaneous"]
  con <- function(a, b, day_b, lab) merge(L[cond == a], L[cond == b & day == day_b, .(subject, model, v0 = vagal, s0 = symp)], by = c("subject", "model"))[, .(subject, model, contrast = lab, d_v = vagal - v0, d_s = symp - s0)]
  D <- rbind(con("atropine_high", "saline", 1, "atr"), con("propranolol", "saline", 2, "pro"), con("double", "atropine_high", 1, "dbl"))
  D[, share := d_s / (-d_v + d_s)]
  R2 <- D[, .(n = uniqueN(subject), atr_share = md(share[contrast == "atr"]), pro_s_fall = mean(d_s[contrast == "pro"] < 0), dbl_s_fall = mean(d_s[contrast == "dbl"] < 0)), by = model]
  vv <- dcast(D[contrast %in% c("atr", "pro")], subject + model ~ contrast, value.var = "d_v")[, .(v_spec = mean(abs(pro) < abs(atr), na.rm = TRUE)), by = model]
  R2 <- merge(R2, vv, by = "model")[, R2 := atr_share <= 0.25 & pro_s_fall >= 0.8 & dbl_s_fall >= 0.7 & v_spec >= 0.8]
  cat("\n== Lancaster (spontaneous): x_s share of the atropine change, x_s falls with propranolol / double - atropine, vagal specificity ==\n"); print(ordm(R2)[, lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)
  if ("BARO" %in% L$model) cat(sprintf("BARO latent pressure vs finger pressure, saline spontaneous: median r %.2f (n %d)\n", md(L[model == "BARO" & cond == "saline", r_bp]), L[model == "BARO" & cond == "saline", sum(is.finite(r_bp))]))
  saveRDS(list(D = D, R2 = R2), file.path(out, sprintf("lanc_%s_summary.rds", phase))) }
