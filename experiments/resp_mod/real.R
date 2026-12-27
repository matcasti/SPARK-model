# ==============================================================================
# experiments/resp_mod/real.R -- EXPERIMENTAL. Fantasia (development A/B, confirmation E/F) and, in confirmation, Lancaster 300-s segments and whole
# sessions with expired CO2 as the respiratory input (README.md).
#   PATH=/usr/bin:$PATH Rscript experiments/resp_mod/real.R dev|conf|smoke [models; default M3VR,M3GR] [batteries: F,LS,LW; LG after LS and LW]
# ==============================================================================
args <- commandArgs(TRUE); phase <- if (length(args)) args[1] else "dev"
source("analysis/00_setup.R"); source("experiments/resp_mod/lib.R")
models <- if (length(args) > 1 && nzchar(args[2])) strsplit(args[2], ",")[[1]] else c("M3VR", "M3GR")
bats <- if (length(args) > 2) strsplit(args[3], ",")[[1]] else if (phase == "dev") "F" else c("F", "LS", "LW")
out <- "experiments/resp_mod/_out"; n_cores <- max(1L, min(as.integer(Sys.getenv("RESPMOD_CORES", "5")), cfg$cores)); options(width = 230); r2 <- function(x) round(x, 2)
cached <- function(name, expr) { f <- file.path(out, paste0(name, ".rds")); if (file.exists(f)) return(readRDS(f)); v <- expr; saveRDS(v, f); v }
icc <- function(a, b) { x <- cbind(a, b); x <- x[stats::complete.cases(x), , drop = FALSE]; n <- nrow(x); gm <- mean(x); msr <- 2 * sum((rowMeans(x) - gm)^2) / (n - 1)
  mse <- sum((x - rowMeans(x) - matrix(colMeans(x) - gm, n, 2, byrow = TRUE))^2) / (n - 1); (msr - mse) / (msr + mse) }
auc <- function(x, g) { ok <- is.finite(x); x <- x[ok]; g <- g[ok]; x1 <- x[g]; x0 <- x[!g]; mean(outer(x1, x0, ">") + 0.5 * outer(x1, x0, "==")) }
md <- function(x) median(x, na.rm = TRUE)

#' Base of one record: production M3 fit, M3 and M3R rows, the M3R objective (ΔLP baseline) and, for held-out, the head M3 fit.
base_rec <- function(rr, tb, R, ho) { des <- make_design(rr, tb, R); f3 <- fit_var("M3", rr); if (is.null(f3)) return(NULL)
  fR <- rm_fit("M3R", rr, f3, des); if (is.null(fR)) return(NULL); f3h <- if (ho) fit_var("M3", rr[seq_len(floor(0.7 * length(rr)))]) else NULL
  rows <- rbind(row_of(rm_readouts(list(model = "M3", th = m3_theta0(f3), pr = rm_prep(rr, "M3", f3$lam, des))), "M3", NA_real_, if (ho) rm_heldout("M3", rr, des, f3h) else NA_real_),
                row_of(rm_readouts(fR), "M3R", 0, if (ho) rm_heldout("M3R", rr, des, f3h) else NA_real_))
  list(des = des, f3 = f3, f3h = f3h, objR = fR$obj, rows = rows) }
row_of <- function(ro, m, dLP, ho) { dg <- diag_pit(ro$pit, ro$gm)
  data.table(model = m, dLP = dLP, ho = ho, lsd_v = log(sd(ro$vagal)), lsd_s = log(sd(ro$symp)), lnG = log(ro$G), ks_ok = dg[["ks_ok"]], pacf = as.numeric(dg[["pacf_viol"]]),
             sP = ro$sP, tauP = ro$tauP, vag = list(ro$vagal), sym = list(ro$symp)) }
mod_rec <- function(m, rr, b, ho) { fm <- tryCatch(rm_fit(m, rr, b$f3, b$des), error = function(e) NULL); if (is.null(fm)) return(NULL)
  row_of(rm_readouts(fm), m, b$objR - fm$obj, if (ho) rm_heldout(m, rr, b$des, b$f3h) else NA_real_) }
run_all <- function(pfx, items, data_fun, ho_fun, keys) {
  base <- cached(sprintf("%s_%s_base", pfx, phase), parallel::mclapply(items, function(x) { d <- data_fun(x); tryCatch(c(keys(x), base_rec(d$rr, d$tb, d$R, ho_fun(x))), error = function(e) NULL) }, mc.cores = n_cores))
  base <- Filter(function(b) !is.null(b$rows), base)
  for (m in models) cached(sprintf("%s_%s_%s", pfx, phase, m), { log_msg("%s %s %s", pfx, phase, m); t0 <- Sys.time()
    R <- parallel::mclapply(base, function(b) { d <- data_fun(b); r <- tryCatch(mod_rec(m, d$rr, b, ho_fun(b)), error = function(e) conditionMessage(e)); if (is.character(r)) return(r)
      if (is.null(r)) NULL else cbind(as.data.table(keys(b)), r) }, mc.cores = n_cores)
    err <- vapply(R, is.character, TRUE); if (any(err)) log_msg("%s %s %s: %d errors, first: %s", pfx, phase, m, sum(err), R[[which(err)[1]]])
    R <- rbindlist(Filter(is.data.frame, R), fill = TRUE); log_msg("%s %s %s done in %.1f min (%d rows)", pfx, phase, m, as.numeric(difftime(Sys.time(), t0, units = "mins")), nrow(R)); R })
  rbindlist(c(lapply(base, function(b) cbind(as.data.table(keys(b)), b$rows)), lapply(models, function(m) readRDS(file.path(out, sprintf("%s_%s_%s.rds", pfx, phase, m))))), fill = TRUE) }

# ---- Fantasia ----
if ("F" %in% bats) {
  d_f <- load_dataset("fantasia", cfg); grp <- d_f$index[, .(id = SubjectID, older = Group == "older")]
  WINS <- if (phase == "conf") list(E = c(4800, 5400), F = c(5400, 6000)) else list(A = c(600, 1200), B = c(1200, 1800)); W1 <- names(WINS)[1]
  ids <- names(d_f$rr); if (phase == "smoke") ids <- ids[c(1, 25)]
  fdat <- function(x) { wr <- window_rec(d_f$rec_full[[x$id]], start_s = WINS[[x$win]][1], duration_s = 600); ok <- is.finite(wr$rr); list(rr = wr$rr[ok], tb = wr$time[ok], R = read_fantasia_resp10(x$id)) }
  jobs <- lapply(seq_len(nrow(CJ(id = ids, win = names(WINS)))), function(i) as.list(CJ(id = ids, win = names(WINS))[i]))
  FA <- run_all("F", jobs, fdat, function(x) x$win == W1, function(x) list(id = x$id, win = x$win))
  FA[, model := factor(model, RM_MODELS)]
  cat(sprintf("\n== Fantasia (%s): held-out gain (window %s) over M3R and over M3, nats/beat [bootstrap lower bound] ==\n", phase, W1))
  H <- FA[win == W1, .(id, model, ho)]; H <- merge(merge(H, H[model == "M3R", .(id, hoR = ho)], by = "id"), H[model == "M3", .(id, ho3 = ho)], by = "id")
  print(H[model != "M3", { a <- boot_ci(ho - hoR); b <- boot_ci(ho - ho3); .(n = sum(is.finite(ho - hoR)), vs_M3R = round(a[1], 4), lo_R = round(a[2], 4), vs_M3 = round(b[1], 4), lo_3 = round(b[2], 4)) }, by = model][order(model)], row.names = FALSE)
  W <- dcast(FA, id + model ~ win, value.var = c("lsd_v", "lsd_s", "lnG")); setnames(W, sub(paste0("_", W1, "$"), "_1", sub(paste0("_", names(WINS)[2], "$"), "_2", names(W))))
  Rl <- merge(W, grp, by = "id")[, .(icc_v = icc(lsd_v_1, lsd_v_2), icc_s = icc(lsd_s_1, lsd_s_2), icc_G = icc(lnG_1, lnG_2), auc_G = auc(lnG_1, !older)), by = model]
  Cl <- FA[win == W1, .(n = .N, ks = mean(ks_ok, na.rm = TRUE), pacf = mean(pacf, na.rm = TRUE), dLP2 = mean(dLP >= 2, na.rm = TRUE), sP = md(sP), tauP = md(tauP)), by = model]
  cat(sprintf("\n== Fantasia (%s): reliability (ICC %s vs %s), age AUC of ln G, residuals, ΔLP >= 2 share over M3R ==\n", phase, W1, names(WINS)[2]))
  print(merge(Cl, Rl, by = "model")[order(model), lapply(.SD, function(x) if (is.numeric(x)) r2(x) else x)], row.names = FALSE)
  saveRDS(list(H = H, Rl = Rl, Cl = Cl), file.path(out, sprintf("F_%s_summary.rds", phase)))
}

# ---- Lancaster (confirmation): 300-s segments and whole sessions, expired CO2 ----
if (any(c("LS", "LW", "LG") %in% bats) && phase %in% c("conf", "smoke")) {
  protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); co2 <- function(s, dd) read_lancaster_co2(s, dd)
  peaks <- function(s, dd, t0, t1) { tk <- blockade_peaks(cfg, s, dd); tk <- tk[tk >= t0 & tk <= t1]; tb <- tk[-1]; rr <- diff(tk); ok <- rr > 0.25 & rr < 2.5; list(rr = rr[ok], tb = tb[ok]) }
  if ("LS" %in% bats) {
    segs <- protocol[cond %in% c("saline", "atropine_high", "propranolol", "double")]; if (phase == "smoke") segs <- segs[subject == 1]
    sdat <- function(x) c(peaks(x$subject, x$day, x$t0, x$t1), list(R = co2(x$subject, x$day)))
    LS <- run_all("LS", lapply(seq_len(nrow(segs)), function(i) as.list(segs[i])), sdat, function(x) TRUE, function(x) list(subject = x$subject, day = x$day, cond = x$cond, breathing = x$breathing, t0 = x$t0, t1 = x$t1))
    LS[, model := factor(model, RM_MODELS)]
    H <- LS[, .(subject, day, cond, breathing, model, ho)]; H <- merge(H, H[model == "M3R", .(subject, day, cond, breathing, hoR = ho)], by = c("subject", "day", "cond", "breathing"))
    cat("\n== Lancaster segments (confirmation): held-out gain over M3R, nats/beat [lower bound] ==\n")
    print(H[model != "M3R", { a <- boot_ci(ho - hoR); .(n = sum(is.finite(ho - hoR)), gain = round(a[1], 4), lo = round(a[2], 4)) }, by = model][order(model)], row.names = FALSE)
    G0 <- LS[cond == "saline", .(subject, day, breathing, model, lnG0 = lnG)]
    GR <- merge(LS[cond != "saline"], G0, by = c("subject", "day", "breathing", "model"))[, .(subject, cond, breathing, model, ratio = exp(lnG - lnG0))]
    GR <- rbind(GR[cond %in% c("atropine_high", "double")], merge(LS[cond == "propranolol"], G0[day == 2], by = c("subject", "day", "breathing", "model"))[, .(subject, cond, breathing, model, ratio = exp(lnG - lnG0))], fill = TRUE)
    GR <- unique(GR)
    cat("\nRespiratory gain G, median ratio to the same-day saline segment (atropine expected <= 0.3, propranolol 0.7-1.4):\n")
    print(dcast(GR[model != "M3", .(v = r2(md(ratio))), by = .(model, breathing, cond)], model + breathing ~ cond, value.var = "v"), row.names = FALSE)
    saveRDS(list(H = H, GR = GR), file.path(out, sprintf("LS_%s_summary.rds", phase)))
  }
  if ("LW" %in% bats) {
    sess <- unique(protocol[, .(subject, day)]); if (phase == "smoke") sess <- sess[1:2]
    wdat <- function(x) { pr <- protocol[subject == x$subject & day == x$day]; c(peaks(x$subject, x$day, min(pr$t0), max(pr$t1)), list(R = co2(x$subject, x$day))) }
    LW <- run_all("LW", lapply(seq_len(nrow(sess)), function(i) as.list(sess[i])), wdat, function(x) FALSE, function(x) list(subject = x$subject, day = x$day))
    seg <- rbindlist(lapply(seq_len(nrow(LW)), function(i) { w <- LW[i]; d <- wdat(w); pr <- protocol[subject == w$subject & day == w$day & breathing == "spontaneous"]
      pr[, { k <- d$tb >= t0 + 20 & d$tb <= t1; .(vagal = mean(w$vag[[1]][k]), symp = mean(w$sym[[1]][k])) }, by = .(cond)][, `:=`(subject = w$subject, day = w$day, model = w$model)] }))
    con <- function(a, b, day_b, lab) merge(seg[cond == a], seg[cond == b & day == day_b, .(subject, model, v0 = vagal, s0 = symp)], by = c("subject", "model"))[, .(subject, model, contrast = lab, d_v = vagal - v0, d_s = symp - s0)]
    D <- rbind(con("atropine_high", "saline", 1, "atr"), con("propranolol", "saline", 2, "pro"), con("double", "atropine_high", 1, "dbl"))[, share := d_s / (-d_v + d_s)]
    cat("\n== Lancaster whole sessions (confirmation, spontaneous): x_s share of the atropine change, x_s falls with propranolol / double - atropine ==\n")
    print(D[, .(n = uniqueN(subject), atr_share = r2(md(share[contrast == "atr"])), pro_s_fall = r2(mean(d_s[contrast == "pro"] < 0)), dbl_s_fall = r2(mean(d_s[contrast == "dbl"] < 0))), by = model][order(match(model, RM_MODELS))], row.names = FALSE)
    saveRDS(D, file.path(out, sprintf("LW_%s_summary.rds", phase)))
  }
  # Post hoc: does M3GR's gain follow the drugs WITHIN a session? Refits M3GR on the whole sessions (LW keeps no gain course) and reads the filtered
  # ln G(t) in each protocol segment; the reference is M3R fitted to each segment on its own (LS).
  if ("LG" %in% bats) {
    base <- Filter(function(b) !is.null(b$rows), readRDS(file.path(out, sprintf("LW_%s_base.rds", phase))))
    LG <- cached(sprintf("LG_%s", phase), rbindlist(parallel::mclapply(base, function(b) {
      pr <- protocol[subject == b$subject & day == b$day]; d <- peaks(b$subject, b$day, min(pr$t0), max(pr$t1)); f <- rm_fit("M3GR", d$rr, b$f3, b$des); A <- rm_readouts(f)$A
      pr[, .(lnG_w = mean(A[d$tb >= t0 + 20 & d$tb <= t1])), by = .(cond, breathing, t0)][, `:=`(subject = b$subject, day = b$day, dLP = b$objR - f$obj)] }, mc.cores = n_cores)))
    ref <- rbindlist(lapply(readRDS(file.path(out, sprintf("LS_%s_base.rds", phase))), function(b) data.table(subject = b$subject, day = b$day, cond = b$cond, breathing = b$breathing, lnG_s = b$rows[model == "M3R", lnG])))
    Z <- merge(LG[cond != "atropine_low"], ref, by = c("subject", "day", "cond", "breathing")); Z0 <- Z[cond == "saline", .(subject, day, breathing, w0 = lnG_w, s0 = lnG_s)]
    Z <- merge(Z, Z0, by = c("subject", "day", "breathing"))[, `:=`(within = exp(lnG_w - w0), segment = exp(lnG_s - s0))]
    cat("\n== Lancaster whole sessions (post hoc): G relative to the same session's saline, M3GR within one fit against M3R per segment ==\n")
    print(Z[cond != "saline", .(n = .N, within = r2(md(within)), lo = r2(min(within)), hi = r2(max(within)), segment = r2(md(segment)), ok = if (cond[1] == "propranolol") sum(within >= 0.7 & within <= 1.4) else sum(within <= 0.3)), by = .(cond, breathing)], row.names = FALSE)
    cat(sprintf("r of ln ratios, within vs segment: %.2f (n = %d)\n", Z[cond != "saline", cor(log(within), log(segment))], Z[cond != "saline", .N]))
    saveRDS(Z, file.path(out, sprintf("LG_%s_summary.rds", phase)))
  }
}
