# ==============================================================================
# experiments/closed_form/bands.R -- EXPERIMENTAL, POST HOC diagnostic (README.md, Log). Where does the H-E coupling live?
# Median Cor_B(H, E) and the share of records with Cor_B < 0, per band, in simulations and real data.
#   PATH=/usr/bin:$PATH Rscript experiments/closed_form/bands.R
# ==============================================================================
source("analysis/00_setup.R"); source("experiments/regimes/lib.R"); source("experiments/closed_form/lib.R"); options(width = 200)
BANDS <- list(`0.005-0.02` = c(0.005, 0.02), `0.01-0.03` = c(0.01, 0.03), `0.02-0.05` = c(0.02, 0.05), `0.03-0.08` = c(0.03, 0.08), `0.05-0.12` = c(0.05, 0.12))
corb <- function(rr, tb) vapply(BANDS, function(B) cf_decompose(rr, tb, "ols", B, k_fallback = 1)$cor_B, 0)
sets <- list()
sets$`S1 rest` <- lapply(1:15, function(i) { g <- gen_neutral("rest", id_seed(paste("xslev conf rest", i), cfg$seed)); list(rr = g$rr, tb = g$tb) })
sets$`S1 vagal_only` <- lapply(1:15, function(i) { g <- gen_neutral("vagal_only", id_seed(paste("xslev conf vagal_only", i), cfg$seed)); list(rr = g$rr, tb = g$tb) })
d <- load_dataset("fantasia", cfg); w <- cfg$windows$fantasia$stability_A
sets$Fantasia <- lapply(names(d$rr), function(id) { rr <- window_rec(d$rec_full[[id]], start_s = w[1], duration_s = w[2] - w[1])$rr; rr <- rr[is.finite(rr)]; list(rr = rr, tb = cumsum(rr)) })
protocol <- fread(file.path(cfg$paths$blockade, "protocol.csv"))
sets$`Lancaster saline` <- lapply(seq_len(nrow(protocol[cond == "saline"])), function(i) { p <- protocol[cond == "saline"][i]; tk <- blockade_peaks(cfg, p$subject, p$day); tk <- tk[tk >= p$t0 & tk <= p$t1]
  rr <- diff(tk); ok <- rr > 0.25 & rr < 2.5; list(rr = rr[ok], tb = tk[-1][ok]) })
fp <- read_result("fit_prcp", cfg); sets$PRCP <- lapply(unique(fp$index$SubjectID), function(id) { st <- fp$states[SubjectID == id]; list(rr = st$RR_Interval, tb = st$Time) })
R <- rbindlist(lapply(names(sets), function(s) { m <- do.call(rbind, parallel::mclapply(sets[[s]], function(x) tryCatch(corb(x$rr, x$tb), error = function(e) rep(NA_real_, length(BANDS))), mc.cores = 7))
  data.table(set = s, band = names(BANDS), cor_med = round(apply(m, 2, median, na.rm = TRUE), 2), neg_share = round(colMeans(m < 0, na.rm = TRUE), 2)) }))
cat("Median Cor_B(H, E) / share of records with Cor_B < 0 (the method needs clearly negative values):\n")
print(dcast(R[, .(set, band, v = sprintf("%+.2f / %.0f%%", cor_med, 100 * neg_share))], set ~ band, value.var = "v"), row.names = FALSE)
