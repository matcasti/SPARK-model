# ==============================================================================
# experiments/xs_level/figs.R -- EXPERIMENTAL. Figures comparing M3 with V2AF (README.md, Verdict). Outputs in _out/figs.
#   PATH=/usr/bin:$PATH Rscript experiments/xs_level/figs.R
# 1 mechanism (prior spectra), 2 simulated records, 3 estimated vs true share, 4 one Lancaster session, 5 Lancaster shares per subject.
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/regimes/lib.R"); source("experiments/xs_level/lib.R"); suppressMessages(library(ggplot2))
out <- "experiments/xs_level/_out"; fd <- file.path(out, "figs"); dir.create(fd, showWarnings = FALSE)
COL <- c(Truth = "#3a3a3a", M3 = "#257de0", V2AF = "#f47230", V2AT = "#00a37f"); LT <- c(Truth = "solid", M3 = "solid", V2AF = "solid")
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
  strip.text = element_text(face = "bold", hjust = 0), legend.position = "top", legend.title = element_blank(), plot.title.position = "plot")
save <- function(p, name, w, h) ggsave(file.path(fd, name), p, width = w, height = h, dpi = 160, bg = "white")

# ---- 1. Mechanism: prior spectral density of each state at typical MAP values ----
f <- 10^seq(-3.3, log10(0.5), length.out = 300); ou <- function(V, tau) 2 * V * tau / (1 + (2 * pi * f * tau)^2)
lam <- 2; tp <- 3.3; ts <- 163; tv <- 58; rho <- 0.81
S <- rbind(data.table(model = "M3", state = "x_p (vagal, fast)", f = f, S = ou(lam, tp)), data.table(model = "M3", state = "x_s (sympathetic)", f = f, S = ou(1, ts)),
  data.table(model = "V2AF", state = "x_p (vagal, fast)", f = f, S = ou(lam, tp)), data.table(model = "V2AF", state = "x_ps (vagal, slow)", f = f, S = ou(rho, tv)),
  data.table(model = "V2AF", state = "x_s (sympathetic)", f = f, S = ou(1 - rho, ts)))
S[, state := factor(state, c("x_p (vagal, fast)", "x_ps (vagal, slow)", "x_s (sympathetic)"))]
p1 <- ggplot(S, aes(f, S, colour = state)) + annotate("rect", xmin = 5e-4, xmax = 1 / 300, ymin = 0, ymax = Inf, fill = "grey90", alpha = 0.6) +
  annotate("text", x = 1.3e-3, y = 3e-3, label = "sustained\nchanges", size = 3, colour = "grey35") + geom_line(linewidth = 0.9) + facet_wrap(~model) +
  scale_x_log10() + scale_y_log10() + scale_colour_manual(values = c("#00b894", "#7a5cc7", "#f2a600")) +
  labs(x = "Frequency (Hz)", y = expression("Prior spectral density (units of " * sigma^2 * " s)"),
       title = "1. Where a sustained change can go, before seeing the data",
       subtitle = "In M3 only x_s has power at the lowest frequencies, so every sustained shift lands there. V2AF gives the vagal side a slow state (x_ps);\nwithout another source of information its prior ρ decides the split. The RSA amplitude channel is what lets the data decide.") + th
save(p1, "1_mechanism_prior_spectra.png", 10, 4.2)

# ---- 2. Simulated records (neutral generator, confirmation seeds): truth vs readouts ----
bins <- function(t, x, w = 10) { b <- floor(t / w) * w + w / 2; data.table(t = b, x = x)[, .(x = mean(x, na.rm = TRUE)), by = t] }
rec <- function(sc, i = 1) { g <- gen_neutral(sc, id_seed(paste("xslev", "conf", sc, i), cfg$seed)); fm <- fit_var("M3", g$rr); fa <- fit_var("V2AF", g$rr); ft <- fit_var("V2AT", g$rr)
  rel <- function(d) d[, x := x - mean(x[t > 100 & t < 300], na.rm = TRUE)][t >= 100]
  hr <- rel(bins(g$tb, 60 / g$rr)); amp <- rsa_logamp(g$rr, rate = TRUE); am <- rel(bins(g$tb[is.finite(amp)], amp[is.finite(amp)]))
  rbind(hr[, `:=`(row = "Heart rate (bpm)", who = "Truth")], am[, `:=`(row = "RSA amplitude (log)", who = "Truth")],
    rel(bins(g$tb, -g$vagal))[, `:=`(row = "Vagal (bpm)", who = "Truth")], rel(bins(g$tb, g$symp))[, `:=`(row = "Sympathetic (bpm)", who = "Truth")],
    rel(bins(g$tb, -60 * fm$vagal))[, `:=`(row = "Vagal (bpm)", who = "M3")], rel(bins(g$tb, 60 * fm$symp))[, `:=`(row = "Sympathetic (bpm)", who = "M3")],
    rel(bins(g$tb, -60 * fa$vagal))[, `:=`(row = "Vagal (bpm)", who = "V2AF")], rel(bins(g$tb, 60 * fa$symp))[, `:=`(row = "Sympathetic (bpm)", who = "V2AF")],
    rel(bins(g$tb, -60 * ft$vagal))[, `:=`(row = "Vagal (bpm)", who = "V2AT")], rel(bins(g$tb, 60 * ft$symp))[, `:=`(row = "Sympathetic (bpm)", who = "V2AT")])[, scen := sc] }
D2 <- rbindlist(parallel::mclapply(c("vagal_only", "symp_only", "tilt"), rec, mc.cores = 3))
D2[, `:=`(row = factor(row, c("Heart rate (bpm)", "RSA amplitude (log)", "Vagal (bpm)", "Sympathetic (bpm)")),
          scen = factor(scen, c("vagal_only", "symp_only", "tilt"), c("Vagal tone falls only", "Sympathetic tone rises only", "Both (tilt-like)")), who = factor(who, names(COL)))]
p2 <- ggplot(D2, aes(t, x, colour = who)) + geom_vline(xintercept = 300, colour = "grey70", linetype = "dashed") + geom_hline(yintercept = 0, colour = "grey80") +
  geom_line(linewidth = 0.8) + facet_grid(row ~ scen, scales = "free_y", switch = "y") + scale_colour_manual(values = COL) +
  labs(x = "Time (s); change at 300 s", y = NULL, title = "2. One simulated record per scenario: truth against each model's readouts (change from the pre-change mean)",
       subtitle = "Rows 3-4 are contributions to heart rate. Pure vagal fall: the RSA amplitude falls too, and V2AF keeps the shift on the vagal side while M3 leaks it into x_s.\nPure sympathetic rise: the amplitude stays flat; M3 and V2AF give x_s less than half of the shift, V2AT somewhat more (x_s is slow to follow in all three).\nBoth: the amplitude fall pulls nearly everything to the vagal side in V2AF; V2AT (channel on the total vagal level) keeps the sympathetic part.") +
  th + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90))
save(p2, "2_simulated_records.png", 11, 8.5)

# ---- 3. Estimated vs true share, every confirmation record ----
S3 <- rbindlist(lapply(c("M3", "V2AF", "V2AT"), function(v) readRDS(file.path(out, sprintf("sim_conf_%s.rds", v)))[b == "S1" & scen != "rest", .(variant = v, scen, est = d_sym / (-d_vag + d_sym), tru = d_ts / (-d_tv + d_ts))]))
S3[, scen := factor(scen, c("vagal_only", "tilt", "exercise", "symp_only"), c("vagal only", "tilt", "exercise", "sympathetic only"))]
M3s <- S3[, .(est = median(est, na.rm = TRUE), tru = median(tru, na.rm = TRUE)), by = .(variant, scen)]
p3 <- ggplot(S3, aes(tru, pmin(pmax(est, -0.3), 1.3), colour = scen)) + geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = "dashed") +
  geom_point(alpha = 0.45, size = 1.6, position = position_jitter(width = 0.015, height = 0, seed = 1)) + geom_point(data = M3s, aes(tru, est), shape = 23, size = 4, fill = "white", stroke = 1.2) +
  facet_wrap(~variant) + scale_colour_manual(values = c("#00b894", "#7a5cc7", "#f2a600", "#e24d8b")) + coord_equal(xlim = c(-0.3, 1.3), ylim = c(-0.3, 1.3)) +
  labs(x = "True sympathetic share of the sustained change", y = "Share attributed to x_s",
       title = "3. Does the attribution follow the truth? (200 records each; diamonds = medians; dashed = perfect)",
       subtitle = "M3: the four scenarios land at about the same height (0.25–0.42), so the split is set by the model, not the data.\nV2AF: vagal-only falls to about 0 and sympathetic-only rises (0.37), but mixed changes are also pulled to about 0.\nV2AT: closest to the diagonal in every scenario (0.11 / 0.25 / 0.22 / 0.56; truth 0 / 0.34 / 0.31 / 1).") + th
save(p3, "3_share_estimated_vs_true.png", 14, 5.6)

# ---- 4. One Lancaster day-1 session fitted as one record ----
protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv")); subj <- 1L; pr <- protocol[subject == subj & day == 1]
tk <- blockade_peaks(cfg, subj, 1); tk <- tk[tk >= min(pr$t0) & tk <= max(pr$t1)]; tb <- tk[-1]; rr <- diff(tk); ok <- rr > 0.25 & rr < 2.5; tb <- tb[ok]; rr <- rr[ok]
F4 <- parallel::mclapply(c("M3", "V2AF", "V2AT"), function(v) fit_var(v, rr), mc.cores = 3); names(F4) <- c("M3", "V2AF", "V2AT")
base <- tb >= pr[cond == "saline" & breathing == "spontaneous", t0] + 20 & tb <= pr[cond == "saline" & breathing == "spontaneous", t1]
b20 <- function(x) bins(tb, x, 20); rel0 <- function(x) x - mean(x[base])
D4 <- rbind(b20(60 / rr)[, `:=`(row = "Heart rate (bpm)", who = "Truth")],
  rbindlist(lapply(names(F4), function(v) rbind(b20(rel0(-60 * F4[[v]]$vagal))[, `:=`(row = "Vagal (bpm vs saline)", who = v)],
                                                b20(rel0(60 * F4[[v]]$symp))[, `:=`(row = "Sympathetic (bpm vs saline)", who = v)]))))
D4[, `:=`(row = factor(row, c("Heart rate (bpm)", "Vagal (bpm vs saline)", "Sympathetic (bpm vs saline)")), who = factor(who, names(COL)))]
bands <- pr[, .(t0 = min(t0), t1 = max(t1)), by = cond][, lab := c(saline = "saline", atropine_low = "atropine\nlow", atropine_high = "atropine\nhigh", double = "+ propranolol\n(double)")[cond]]
p4 <- ggplot(D4) + geom_rect(data = bands, aes(xmin = t0, xmax = t1, ymin = -Inf, ymax = Inf), fill = "grey93", inherit.aes = FALSE) +
  geom_text(data = bands[, .(x = (t0 + t1) / 2, lab, row = factor("Heart rate (bpm)", levels(D4$row)))], aes(x, Inf, label = lab), vjust = 1.2, size = 3, colour = "grey30", inherit.aes = FALSE) +
  geom_hline(data = data.table(row = factor(levels(D4$row)[2:3], levels(D4$row)), y = 0), aes(yintercept = y), colour = "grey75") +
  geom_line(aes(t, x, colour = who), linewidth = 0.7) + facet_grid(row ~ ., scales = "free_y", switch = "y") + scale_colour_manual(values = COL, labels = c(Truth = "Observed", M3 = "M3", V2AF = "V2AF")) +
  labs(x = "Session time (s); grey = protocol segments, gaps = drug infusion", y = NULL, title = sprintf("4. Lancaster subject %d, day 1, fitted as one continuous record", subj),
       subtitle = "High-dose atropine removes vagal tone, so the rate rise should appear in the vagal contribution, with the sympathetic one flat. Adding propranolol\nshould lower only the sympathetic contribution. M3 gives much of the atropine rise to x_s; V2AF and V2AT move part of it to the vagal side.") +
  th + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90))
save(p4, "4_lancaster_session.png", 11, 7.5)

# ---- 5. Lancaster shares per subject (spontaneous) ----
L <- rbindlist(lapply(c("M3", "V2AF", "V2AT"), function(v) readRDS(file.path(out, sprintf("L_%s.rds", v)))))[breathing == "spontaneous"]
W <- dcast(L, subject + day + variant ~ cond, value.var = c("vagal", "symp"))
sh <- function(dv, ds) ds / (-dv + ds)
P5 <- rbind(W[day == 1, .(subject, variant, contrast = "High-dose atropine − saline\n(expected ≤ 0.25)", share = sh(vagal_atropine_high - vagal_saline, symp_atropine_high - symp_saline))],
  W[day == 1 & is.finite(vagal_double), .(subject, variant, contrast = "Double blockade − atropine\n(expected ≈ 1)", share = sh(vagal_double - vagal_atropine_high, symp_double - symp_atropine_high))],
  W[day == 2, .(subject, variant, contrast = "Propranolol − saline (day 2)", share = sh(vagal_propranolol - vagal_saline, symp_propranolol - symp_saline))])
P5[, contrast := factor(contrast, unique(contrast))]; ref <- data.table(contrast = factor(levels(P5$contrast)[1:2], levels(P5$contrast)), y = c(0.25, 1))
p5 <- ggplot(P5, aes(variant, pmin(pmax(share, -0.5), 1.5))) + geom_hline(data = ref, aes(yintercept = y), linetype = "dashed", colour = "grey50") +
  geom_line(aes(group = subject), colour = "grey75") + geom_point(aes(colour = variant), size = 3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.35, linewidth = 0.4, colour = "grey20") + facet_wrap(~contrast) + scale_colour_manual(values = COL, guide = "none") +
  labs(x = NULL, y = "Sympathetic share of the rate change", title = "5. Lancaster, spontaneous breathing: share of each drug's rate change given to x_s (lines join subjects; bar = median)",
       subtitle = "Atropine: median 0.60 (M3), 0.38 (V2AF), 0.25 (V2AT, at the criterion). Double blockade: V2AT gives x_s 0.63 of the fall (M3 0.38), still short of 1.\n Propranolol alone changes rate little, so its shares are unstable (values beyond 1.5 drawn at 1.5).") + th
save(p5, "5_lancaster_shares.png", 11, 5)
log_msg("figures in %s", fd)
