# ==============================================================================
# experiments/asym/real.R -- EXPERIMENTAL. Fantasia, exercise and Lancaster batteries (README.md).
#   PATH=/usr/bin:$PATH Rscript experiments/asym/real.R dev|conf [models, comma-separated; default all AS models in dev] [batteries: F,E,L]
# dev: Fantasia A/B (held-out on A), exercise seed-21 sample, Lancaster sessions. conf: Fantasia E/F (held-out on E), exercise seed-22 sample.
# ==============================================================================
args <- commandArgs(TRUE); phase <- if (length(args)) args[1] else "dev"
source("analysis/00_setup.R"); source("experiments/asym/lib.R")
models <- if (length(args) > 1 && nzchar(args[2])) strsplit(args[2], ",")[[1]] else AS_MODELS
bats <- if (length(args) > 2) strsplit(args[3], ",")[[1]] else if (phase == "dev") c("F", "E", "L") else c("F", "E")
out <- "experiments/asym/_out"; n_cores <- max(1L, min(7L, cfg$cores)); options(width = 230); r2 <- function(x) round(x, 2)
cached <- function(name, expr) { f <- file.path(out, paste0(name, ".rds")); if (file.exists(f)) return(readRDS(f)); v <- expr; saveRDS(v, f); v }
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }
auc <- function(x, g) { x1 <- x[g]; x0 <- x[!g]; mean(outer(x1, x0, ">") + 0.5 * outer(x1, x0, "==")) }
med <- function(x) median(x, na.rm = TRUE)
#' ln SD of the fast fluctuation (Hz for IPFM models; RR or log units otherwise).
lsz <- function(fm) { s <- spec(fm$model, fm$th, fm$pr); if (MP[[fm$model]]$kernel == "none") 0.5 * log(s$R0) else 0.5 * log(s$vz) }

# Fantasia respiration (copied from experiments/resp_input/lib.R: format 16 or 212, reduced to 10 Hz) and its ln envelope (0.1-0.6 Hz) at the beats.
read_fantasia_resp <- function(id, FS_U = 10) {
  hl <- readLines(file.path("data-raw/fantasia", paste0(id, ".hea"))); h <- strsplit(hl[1], " ")[[1]]; ns <- as.integer(h[2]); fs <- as.numeric(h[3]); n <- as.integer(h[4])
  sig <- strsplit(hl[1 + seq_len(ns)], " "); fmt <- sig[[1]][2]; ch <- which(vapply(sig, function(s) tail(s, 1) == "RESP", TRUE))
  path <- file.path("data-raw/fantasia", paste0(id, ".dat")); nb <- file.size(path)
  if (fmt == "16") { con <- file(path, "rb"); v <- readBin(con, "integer", n = ns * n, size = 2, signed = TRUE, endian = "little"); close(con) }
  else if (fmt == "212") { b <- as.integer(readBin(path, "raw", n = nb)); b <- b[seq_len(3 * floor(length(b) / 3))]; m <- matrix(b, nrow = 3)
    s1 <- m[1, ] + bitwShiftL(bitwAnd(m[2, ], 15L), 8L); s2 <- m[3, ] + bitwShiftL(bitwAnd(m[2, ], 240L), 4L); v <- as.vector(rbind(s1, s2)); v[v > 2047] <- v[v > 2047] - 4096L }
  else stop("format ", fmt)
  v <- v[seq_len(ns * floor(length(v) / ns))]; x <- matrix(v, ncol = ns, byrow = TRUE)[, ch]; k <- floor((seq_along(x) - 1) / (fs / FS_U)); mm <- tapply(as.numeric(x), k, mean)
  data.table(t = (as.numeric(names(mm)) + 0.5) / FS_U, u = as.numeric(mm)) }
resp_lenv <- function(id, tb, fs = 10, band = c(0.1, 0.6)) { R <- read_fantasia_resp(id); w <- R[t >= min(tb) - 20 & t <= max(tb) + 20]; x <- w$u - mean(w$u); n <- length(x)
  X <- stats::fft(x); i <- 0:(n - 1); f <- i * fs / n; pos <- i > 0 & i < n / 2; X[!(pos & f >= band[1] & f <= band[2])] <- 0; X[pos] <- 2 * X[pos]
  approx(w$t, log(pmax(Mod(stats::fft(X, inverse = TRUE) / n), 1e-9)), xout = tb, rule = 2)$y }
rbin <- function(tb, a, b) cc(bin_mean(tb, a, min(tb), max(tb)), bin_mean(tb, b, min(tb), max(tb)))

#' One record: M3 base readouts and comparators, or one model's readouts. Returns per-beat readouts and summary values.
base_rec <- function(rr, tb) { f3 <- fit_var("M3", rr); if (is.null(f3)) return(NULL); ro <- readouts(fit_as("M3", rr, f3))
  list(f3 = f3, chrono = ro$chrono, m3sd = roll_lsd(ro$xfast, tb, 30), env = rsa_env(rr), lsz = 0.5 * log(f3$lam * f3$sig2), dg = diag_pit(ro$pit, ro$gm)) }
model_rec <- function(m, rr, f3) { fm <- tryCatch(fit_as(m, rr, f3), error = function(e) NULL); if (is.null(fm)) return(NULL); ro <- readouts(fm); s <- spec(m, fm$th, fm$pr)
  list(A = ro$A, lsz = lsz(fm), dg = diag_pit(ro$pit, ro$gm), sP = s$sP, tauP = s$tauP, fast = s$fast, tau_S = if ("lts" %in% names(fm$th)) exp(fm$th[["lts"]]) else exp(-fm$th[["lks"]])) }

# ---- Fantasia ----
d_f <- load_dataset("fantasia", cfg); grp <- d_f$index[, .(id = SubjectID, older = Group == "older")]
WINS <- if (phase == "dev") list(A = c(600, 1200), B = c(1200, 1800)) else list(E = c(4800, 5400), F = c(5400, 6000)); HO_WIN <- names(WINS)[1]
f_jobs <- CJ(id = names(d_f$rr), win = names(WINS))
f_data <- function(id, win) { wr <- window_rec(d_f$rec_full[[id]], start_s = WINS[[win]][1], duration_s = 600); ok <- is.finite(wr$rr); list(rr = wr$rr[ok], tb = wr$time[ok]) }
if ("F" %in% bats) {
  FB <- cached(sprintf("F_%s_base", phase), parallel::mclapply(seq_len(nrow(f_jobs)), function(i) { j <- f_jobs[i]; d <- f_data(j$id, j$win); b <- base_rec(d$rr, d$tb); if (is.null(b)) return(NULL)
    le <- tryCatch(resp_lenv(j$id, d$tb), error = function(e) rep(NA_real_, length(d$tb)))
    list(id = j$id, win = j$win, f3 = b$f3, le = le, rows = data.table(id = j$id, win = j$win, model = c("M3", "RSA-env"), lsz = c(b$lsz, NA), ks_ok = c(b$dg[["ks_ok"]], NA), pacf = c(b$dg[["pacf_viol"]], NA),
      r_resp = c(rbin(d$tb, b$m3sd, le), rbin(d$tb, b$env, le)), ho = c(if (j$win == HO_WIN) heldout_all(d$rr, "M3")[["M3"]] else NA_real_, NA))) }, mc.cores = n_cores))
  fkey <- vapply(FB, function(x) paste(x$id, x$win), "")
  for (m in models) cached(sprintf("F_%s_%s", phase, m), { log_msg("Fantasia %s %s", phase, m)
    rbindlist(parallel::mclapply(FB, function(x) { d <- f_data(x$id, x$win); r <- model_rec(m, d$rr, x$f3); if (is.null(r)) return(NULL)
      data.table(id = x$id, win = x$win, model = m, lsz = r$lsz, ks_ok = r$dg[["ks_ok"]], pacf = r$dg[["pacf_viol"]], r_resp = rbin(d$tb, r$A, x$le), sdA = sd(r$A), sP = r$sP, tauP = r$tauP, fast = r$fast, tau_S = r$tau_S,
                 ho = if (x$win == HO_WIN) heldout_all(d$rr, m)[[m]] else NA_real_) }, mc.cores = n_cores), fill = TRUE) })
}

# ---- Exercise ----
d_ex <- load_dataset("exercise", cfg); ex_ids <- names(d_ex$rr); set.seed(21); a21 <- sort(sample(ex_ids, 60)); set.seed(22); a22 <- sort(sample(setdiff(ex_ids, a21), 60))
EX_IDS <- if (phase == "dev") a21 else a22
if ("E" %in% bats) {
  fe <- read_result("fit_exercise", cfg); end_method <- exercise_settings(cfg, read_result("recovery_choice", cfg, required = FALSE))$end_method
  EB <- cached(sprintf("E_%s_base", phase), parallel::mclapply(EX_IDS, function(id) { st <- copy(fe$states[SubjectID == id]); rr <- st$RR_Interval; tb <- st$Time
    ev <- tryCatch(exercise_define_events(st, id, fe$params[[id]], end_method, cfg), error = function(e) NULL); b <- base_rec(rr, tb); if (is.null(b)) return(NULL)
    ok <- !is.null(ev) && is.finite(ev$t_on) && is.finite(ev$t_end) && ev$t_on - cfg$exercise$rest_skip_s >= 30
    rest <- if (ok) tb >= cfg$exercise$rest_skip_s & tb < ev$t_on - 5 else NULL; endw <- if (ok) tb >= ev$t_end - cfg$exercise$end_window_s & tb <= ev$t_end else NULL
    dA <- function(a) if (ok) mean(a[endw]) - mean(a[rest]) else NA_real_
    list(id = id, f3 = b$f3, rest = rest, endw = endw, rows = data.table(id = id, model = c("M3", "RSA-env"), dA = c(dA(b$m3sd), dA(b$env)), ks_ok = c(b$dg[["ks_ok"]], NA), pacf = c(b$dg[["pacf_viol"]], NA),
      ho = c(heldout_all(rr, "M3")[["M3"]], NA))) }, mc.cores = n_cores))
  for (m in models) cached(sprintf("E_%s_%s", phase, m), { log_msg("Exercise %s %s", phase, m)
    rbindlist(parallel::mclapply(Filter(Negate(is.null), EB), function(x) { rr <- fe$states[SubjectID == x$id, RR_Interval]; r <- model_rec(m, rr, x$f3); if (is.null(r)) return(NULL)
      data.table(id = x$id, model = m, dA = if (!is.null(x$rest)) mean(r$A[x$endw]) - mean(r$A[x$rest]) else NA_real_, ks_ok = r$dg[["ks_ok"]], pacf = r$dg[["pacf_viol"]],
                 ho = heldout_all(rr, m)[[m]], sP = r$sP, tauP = r$tauP) }, mc.cores = n_cores), fill = TRUE) })
}

# ---- Lancaster continuous sessions (development only) ----
if ("L" %in% bats && phase == "dev") {
  protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); sess <- unique(protocol[, .(subject, day)])
  l_data <- function(s) { pr <- protocol[subject == s$subject & day == s$day]; tk <- blockade_peaks(cfg, s$subject, s$day); tk <- tk[tk >= min(pr$t0) & tk <= max(pr$t1)]
    tb <- tk[-1]; rr <- diff(tk); ok <- rr > 0.25 & rr < 2.5; list(pr = pr, tb = tb[ok], rr = rr[ok]) }
  seg <- function(pr, tb, a, model) pr[, { k <- tb >= t0 + 20 & tb <= t1; ab <- bin_mean(tb[k], a[k], t0 + 20, t1); .(A = mean(a[k]), sdb = sd(ab, na.rm = TRUE)) }, by = .(subject, day, cond, breathing)][, model := model]
  LB <- cached("L_dev_base", parallel::mclapply(seq_len(nrow(sess)), function(i) { s <- sess[i]; d <- l_data(s); b <- base_rec(d$rr, d$tb); if (is.null(b)) return(NULL)
    list(s = s, f3 = b$f3, rows = rbind(seg(d$pr, d$tb, b$m3sd, "M3"), seg(d$pr, d$tb, b$env, "RSA-env"))) }, mc.cores = n_cores))
  for (m in models) cached(sprintf("L_dev_%s", m), { log_msg("Lancaster %s", m)
    rbindlist(parallel::mclapply(Filter(Negate(is.null), LB), function(x) { d <- l_data(x$s); r <- model_rec(m, d$rr, x$f3); if (is.null(r)) return(NULL); seg(d$pr, d$tb, r$A, m) }, mc.cores = n_cores)) })
}

# ---- Summary ----
load_all <- function(pfx) rbindlist(lapply(list.files(out, sprintf("^%s_(base|M3V|AS).*\\.rds$", pfx), full.names = TRUE), function(f) { x <- readRDS(f); if (grepl("_base", f)) rbindlist(lapply(Filter(Negate(is.null), x), `[[`, "rows"), fill = TRUE) else x }), fill = TRUE)
lev <- c("M3", "RSA-env", AS_MODELS); ordm <- function(x) x[order(match(model, lev))]
HO <- list()
if ("F" %in% bats) { FA <- load_all(sprintf("F_%s", phase))
  Fg <- FA[model != "RSA-env", .(ks_pass = mean(ks_ok, na.rm = TRUE), pacf = as.numeric(med(pacf)), r_resp = med(r_resp)), by = model]
  Fw <- dcast(FA[model != "RSA-env"], id + model ~ win, value.var = "lsz"); setnames(Fw, names(WINS), c("w1", "w2"))
  Fi <- merge(Fw[, .(icc = icc(w1, w2)), by = model], merge(Fw, grp, by = "id")[, .(auc_young_higher = auc(w1, !older)), by = model], by = "model")
  Fr <- FA[model == "RSA-env", .(model = "RSA-env (I1)", r_resp = med(r_resp))]
  HO$F <- merge(FA[win == HO_WIN & model != "RSA-env", .(id, model, ho)], FA[win == HO_WIN & model == "M3", .(id, ho0 = ho)], by = "id")
  cat(sprintf("\n== Fantasia (%s): residuals, ICC (%s vs %s) and young>older AUC of ln SD of the fast fluctuation; I1 = median within-record r of A with the respiration envelope ==\n", phase, names(WINS)[1], names(WINS)[2]))
  print(ordm(merge(Fg, Fi, by = "model"))[, lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE); cat(sprintf("RSA-env I1: %.2f; M3 row I1 is M3-sd\n", Fr$r_resp))
  print(FA[!model %in% c("M3", "RSA-env"), .(sP = r2(med(sP)), tauP = round(med(tauP)), fast = r2(med(fast)), tau_S = round(med(tau_S))), by = model][order(match(model, lev))], row.names = FALSE) }
if ("E" %in% bats) { EA <- load_all(sprintf("E_%s", phase))
  cat(sprintf("\n== Exercise (%s): change of the modulation readout from rest to the end of exercise (share negative, median), residuals ==\n", phase))
  print(ordm(EA[, .(n = .N, dA_neg = r2(mean(dA < 0, na.rm = TRUE)), dA_med = round(med(dA), 3), ks_pass = r2(mean(ks_ok, na.rm = TRUE)), pacf = as.numeric(med(pacf))), by = model]), row.names = FALSE)
  HO$E <- merge(EA[model != "RSA-env", .(id, model, ho)], EA[model == "M3", .(id, ho0 = ho)], by = "id") }
if (length(HO)) { H <- rbindlist(HO, idcol = "ds")
  cat(sprintf("\n== B1 (%s): held-out gain over M3, nats/beat (mean [95%% bootstrap]) on the common RR density scale ==\n", phase))
  Hg <- H[model != "M3", { b <- boot_ci(ho - ho0); .(gain = round(b[1], 4), lo = round(b[2], 4), hi = round(b[3], 4), n = sum(is.finite(ho - ho0))) }, by = .(ds, model)]
  print(dcast(Hg, model ~ ds, value.var = c("gain", "lo"))[order(match(model, lev))], row.names = FALSE)
  B1 <- Hg[, .(B1 = all(gain >= 0.01 & lo > 0)), by = model]; print(B1[order(match(model, lev))], row.names = FALSE)
  if (all(c("AS-ou") %in% H$model)) { cat("\nQ2: paired held-out gain over AS-ou, Fantasia and exercise pooled:\n")
    Q2 <- merge(H[model != "M3", .(ds, id, model, ho)], H[model == "AS-ou", .(ds, id, hoA = ho)], by = c("ds", "id"))[model != "AS-ou", { b <- boot_ci(ho - hoA); .(gain = round(b[1], 4), lo = round(b[2], 4), hi = round(b[3], 4)) }, by = model]
    print(Q2[order(match(model, lev))], row.names = FALSE) }
  saveRDS(H, file.path(out, sprintf("real_%s_heldout.rds", phase))) }
if ("L" %in% bats && phase == "dev") { LA <- load_all("L_dev")[breathing == "spontaneous"]
  con <- function(a, b, day_b) merge(LA[cond == a], LA[cond == b & day == day_b, .(subject, model, A0 = A, sd0 = sdb)], by = c("subject", "model"))[, .(subject, model, dA = A - A0, d = (A - A0) / sd0)]
  atr <- con("atropine_high", "saline", 1); pro <- con("propranolol", "saline", 2); dbl <- con("double", "atropine_high", 1)
  L5 <- merge(atr[, .(subject, model, atr = dA, d_atr = d)], pro[, .(subject, model, pro = dA)], by = c("subject", "model"), all.x = TRUE)
  B5 <- L5[, .(n = .N, atr_fall = sum(atr < 0), spec = sum(abs(pro) < abs(atr), na.rm = TRUE), d_atr = r2(med(d_atr)), atr_med = round(med(atr), 2), pro_med = round(med(pro), 2)), by = model]
  B5 <- merge(B5, dbl[, .(dbl_med = round(med(dA), 2)), by = model], by = "model"); m3d <- B5[model == "M3", d_atr]
  B5[, B5 := atr_fall >= 6 & spec >= 6 & d_atr <= m3d]
  cat("\n== B5 Lancaster (spontaneous): change of the modulation readout (atropine, propranolol, double - atropine); d = atropine effect in SD units of saline 10-s bins (more negative = larger); M3 row = M3-sd ==\n")
  print(ordm(B5), row.names = FALSE) }
