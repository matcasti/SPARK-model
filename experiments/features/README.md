# Do entropy, Poincaré and fractal HRV measures carry information that M3 does not use?

> **Short answer (2026-11-16).** Yes for the spectral anchor, modestly and with conditions. No for the time constants.
> - **Anchor:** a learned map from scale-free entropy, Poincaré-ratio and DFA summaries estimates the variance ratio λ_P better than our production wavelet anchor (median error factor 1.7 against 3.0) and better than spectral summaries. It depends on the simulation prior it was trained on.
> - **Time constants:** neither τ_p nor τ_s is identified any better by any domain.
> - **Blockade:** the learned anchor only partly passes the blockade test.
> - **Real recordings:** real RR series contain nonlinear, time-irreversible structure that a linear Gaussian model like SPARK does not represent.
>
> Nothing was adopted. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (λ_P, anchor, τ_p, τ_s, M3, x_s, coverage, IAAFT surrogate) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

Reviewers in HRV commonly ask why a model would ignore the large literature on nonlinear measures: entropy, Poincaré-plot geometry, detrended fluctuation analysis (DFA). We asked two questions:
1. Do these other information domains help to identify the spectral anchor λ_P = V_p / V_s?
2. Do they help to identify the other parameters (τ_p, τ_s) and the latent states?

## What theory predicts (written before the first run)

- **Under SPARK's generative model,** the RR series is, to first order, a linear Gaussian process. Its distribution is fixed by its spectrum, and the Kalman likelihood already uses all of it.
- **For such a process,** sample and permutation entropy, multiscale entropy, SD1/SD2 and the DFA exponents are functions of the spectrum, and the Poincaré asymmetry indices (Guzik, Porta) are 50% in expectation (time reversibility). No summary can carry more information about the parameters than the likelihood.
- **So in model-generated data,** features can only help as *estimators*: a learned map from summaries to λ_P. Any gain must be compared with a learned map from spectral summaries alone.
- **Information beyond the spectrum** can only come from real data that depart from the model. Whether it bears on the vagal/sympathetic split can only be judged against an external manipulation such as blockade.

## What we did

**Feature sets** (`lib.R`), all computed from the RR series alone:
- **S, spectral and time domain:** wavelet anchor, its LF and HF energies, periodogram LF, HF and VLF (0.01–0.04 Hz), LF/HF, total power, mean RR, SDNN, RMSSD (log scale).
- **E, entropy:** sample entropy (m = 2, r = 0.2 SD), permutation entropy (orders 3 and 4, delays 1 and 2), multiscale sample entropy (scales 1–8: values, area, slope).
- **G, geometric:** SD1, SD2, SD1/SD2, CSI, CVI, and the Guzik and Porta asymmetry indices.
- **F, fractal:** DFA α1 (4–16 beats) and α2 (16–64 beats).

**Simulations** (`sim.R`): 1000 recordings of 420 s, half from the model and half with an unmodelled respiratory oscillator.
- Parameters were drawn independently: τ_p U(2.5, 10) s, τ_s logU(60, 400) s, λ_P logU(0.25, 12), timing noise logU(0.005, 0.08), σ² logU(10⁻⁴, 10⁻²) and ν0 U(0.8, 1.8) Hz.
- σ² is randomised on purpose. With a fixed σ² (as in an earlier anchor experiment), total power reveals λ_P trivially.
- The analyses:
  - **Q1:** an elastic net (alpha 0.5, features and their squares, 5-fold cross-validation) predicting ln λ_P from each feature set. Score: out-of-fold median |ln error| and R².
  - **Q2a:** M3 refitted with λ_P fixed at each predicted anchor, against the production anchor, a constant and the oracle (true λ_P).
  - **Q2b:** direct prediction of ln τ_p, ln τ_s and the true variance share. Do the features add anything beyond M3's own estimates?

**Real data** (`real.R`):
- **R1, structure beyond the spectrum:**
  - E, G and F features of the 313 production analysis windows, against 19 IAAFT surrogates each. A surrogate has the same amplitude distribution and periodogram, with randomised phases.
  - We counted the share of recordings with the real value outside the surrogate range (nominal 10%).
  - IAAFT assumes stationarity, so non-stationary recordings (exercise) can reject for that reason alone.
- **R2, external test on the Lancaster blockade segments:**
  - The simulation-trained anchors were applied, M3 refitted, and the ratios of SD_p and SD_s to saline computed as in the paper.
  - **Criterion, set in advance:** a better anchor keeps SD_p under atropine below 0.3 of saline *and* moves SD_s under atropine toward 1, without raising SD_p under propranolol. Atropine does not block sympathetic outflow; the production anchor gives an SD_s ratio of 0.26.

**Predictions (written before the run):**
- **P1:** S+E+G+F improves on S by less than 10% in simulation.
- **P2:** learned anchors beat the production anchor, mostly through the training prior.
- **P3:** gains in τ and states stay below the oracle's.
- **P4:** E, G and F differ from surrogates in a sizable share of real recordings.

## Deviations from the design (found after the first run)

1. **Amplitude leak.** Even with σ² randomised, amplitude features (total power, SDNN, SD1, SD2, band powers) correlated with ln λ_P (Spearman 0.43–0.61). Total variance is (1 + λ) σ², and the two are drawn independently, so high power "reveals" high λ through the simulation prior rather than through the recording.
   - We added scale-free sets: `Sf` (wavelet anchor, LF/HF, relative band powers, RMSSD/SDNN) and `Gf` (SD1/SD2, CSI, Guzik, Porta). E and F are scale-free already.
   - These are the fair comparison. We report the pre-specified S and S+E+G+F but do not interpret them.
2. **IAAFT miscalibration for SD1/SD2-type features.** In model-generated (linear) series, the surrogate test rejected SD1, SD2, SD1/SD2, CSI and CVI in 84% (model) and 60% (oscillator) of recordings: IAAFT alters the lag-1 structure enough for these. We excluded them from R1. The other features rejected in 4–20% of simulated series (nominal 10%).
3. **Two decisive checks added** (`second_order.R`):
   - a full scale-free second-order set, A: autocorrelations at lags 1–20 and relative log power in 12 bins over 0.01–0.5 Hz;
   - the profiled M3 log-likelihood over a 9-point grid of λ_P from 0.25 to 12, L.

## What we found

### Q1. Estimating the anchor (out-of-fold median |ln error| of ln λ_P, R² in brackets; 1000 simulations)

| Set | All | Model | Oscillator |
|---|---|---|---|
| production wavelet anchor | 1.087 (−0.47) | 1.032 | 1.170 |
| constant (training median) | 0.843 (0.00) | 1.017 | 0.734 |
| Sf, scale-free spectral | 0.746 (0.09) | 0.922 | 0.639 |
| A, full second order | 0.611 (0.34) | 0.693 | 0.496 |
| L, M3 likelihood profile | 0.658 (0.28) | 0.800 | 0.552 |
| E + Gf + F (entropy, geometry, DFA) | 0.550 (0.44) | 0.625 | 0.475 |
| Sf + E + Gf + F | 0.530 (0.45) | 0.616 | 0.477 |
| Sf + A + E + Gf + F | 0.512 (0.50) | 0.552 | 0.488 |
| L + E + Gf + F | 0.541 (0.40) | 0.626 | 0.481 |
| L + Sf + A + E + Gf + F | 0.535 (0.49) | 0.575 | 0.493 |
| (leaky) S / S + E + G + F | 0.475 / 0.459 | | |

- **The non-spectral summaries do extract information about λ_P that the other sets miss.** With this learner, the band ratios, a 32-number second-order description and the M3 likelihood profile all do worse. E+Gf+F alone beats all three, and adding it cuts the error by 29% over Sf, 12% over A and 18% over L.
- **The signal is in short-term correlation measures:** DFA α1 (squared), SD1/SD2, RMSSD/SDNN, sample entropy and permutation entropy (order 4). For a Gaussian process these are functions of the autocorrelation, so we read the gain as a *better summary* of beat-scale correlation (and of the mild non-Gaussianity of integrate-and-fire intervals), not as information outside second order.
- **The M3 likelihood is nearly flat in λ_P:** a median range of 3.8 log-likelihood units over a 48-fold range of λ_P, and its maximum misses the truth by a factor e^0.88. That is why a learned summary can do better: it borrows the joint prior of the simulation (amortised inference). The gain is therefore conditional on the simulated parameter ranges.
- **The production anchor is worse than a constant**, as in the earlier anchor experiments.

### Q2a. M3 refitted with each anchor (1000 simulations; medians; coverage is a mean)

| Anchor | |ln err| λ | |ln err| τ_p | |ln err| τ_s | cor x_s | RMSE x_s | Coverage x_s | |share error| |
|---|---|---|---|---|---|---|---|
| wavelet (production) | 1.087 | 0.354 | 0.446 | 0.615 | 1.246 | 0.853 | 0.099 |
| constant | 0.843 | 0.344 | 0.455 | 0.627 | 1.216 | 0.865 | 0.081 |
| Sf | 0.746 | 0.348 | 0.452 | 0.629 | 1.203 | 0.864 | 0.074 |
| Sf + E + Gf + F | 0.530 | 0.355 | 0.455 | 0.629 | 1.176 | 0.881 | 0.067 |
| oracle (true λ) | 0 | 0.357 | 0.451 | 0.637 | 1.143 | 0.904 | 0.055 |

- **x_p is insensitive to the anchor:** correlation 0.847–0.853, coverage 0.92–0.93.
- **The best feature anchor recovers about two thirds of the oracle's gain** in x_s RMSE, coverage and variance share.
- **The time constants do not move with the anchor at all, not even with the true λ.**

### Q2b. Direct prediction of the time constants and the share

Out-of-fold median |ln error|. In brackets, the 223 simulations whose truth lies inside the production priors.
- **τ_p:** M3 0.354 (0.190), Sf+E+Gf+F 0.203 (0.228), M3 + Sf+E+Gf+F 0.196 (0.202). The learners' overall gain is prior mismatch: the truth was drawn over 2.5–10 s while M3's prior is 3–6 s. Inside the prior, the features add nothing to M3.
- **τ_s:** nothing predicts it (R² ≤ 0.04 for every set; M3 0.446, best 0.443). In 420-s recordings τ_s is not identified by any domain.
- **Variance share:** M3 0.099 (0.093), M3 + Sf+E+Gf+F 0.070 (0.060), the same gain as through a better anchor.

### R1. Structure beyond the spectrum in real recordings (share outside 19 IAAFT surrogates; nominal 0.10)

| Feature | Fantasia (40) | PRCP (10) | Exercise (263) | Simulated, model / oscillator |
|---|---|---|---|---|
| sample entropy | 0.58 | 0.6 | 0.62 | 0.18 / 0.12 |
| permutation entropy, order 4 | 0.60 | 0.8 | 0.54 | 0.14 / 0.14 |
| MSE area | 0.69 | 0.8 | 0.39 | 0.12 / 0.06 |
| Guzik asymmetry | 0.62 | 0.9 | 0.65 | 0.04 / 0.18 |
| Porta asymmetry | 0.52 | 0.9 | 0.55 | 0.04 / 0.10 |
| DFA α1 / α2 | 0.22 / 0.05 | 0.1 / 0.1 | 0.17 / 0.21 | 0.12 / 0.04–0.12 |

Real RR series carry nonlinear, time-irreversible structure that a linear Gaussian process, and SPARK, do not represent. This includes the resting Fantasia recordings, where non-stationarity is least likely to explain the rejection. DFA, a second-order measure, is close to nominal.

### R2. Blockade (Lancaster, simulation-trained anchors; ratio to saline, geometric mean [95% CI], spontaneous breathing)

| Anchor | Atropine SD_p | Atropine SD_s | Double SD_s | Propranolol SD_p | Anchor saline → atropine |
|---|---|---|---|---|---|
| wavelet (production) | 0.16 [0.11, 0.21] | 0.26 [0.16, 0.40] | 0.13 | 1.42 [0.96, 2.06] | 4.57 → 1.02 |
| Sf | 0.15 [0.11, 0.20] | 0.16 [0.12, 0.20] | 0.10 | 1.45 | 1.64 → 1.31 |
| Sf + E + Gf + F | 0.13 [0.09, 0.19] | 0.38 [0.22, 0.76] | 0.11 | 1.32 [0.90, 1.96] | 3.64 → 0.79 |

Paced breathing, atropine SD_s ratio: 0.36 (wavelet), 0.21 (Sf), 0.55 [0.31, 1.02] (Sf+E+Gf+F).

The pre-set criterion is met only in part:
- with the feature anchor, SD_p stays below 0.3 and propranolol does not raise it;
- SD_s under atropine moves toward 1 (0.26 → 0.38 spontaneous, 0.36 → 0.55 paced), but stays well below it, and the intervals overlap with the production anchor's;
- the scale-free spectral anchor alone is worse than production on this criterion.

### The predictions

| Prediction | Outcome |
|---|---|
| **P1:** < 10% gain over the spectrum | **Not supported** in the fair, scale-free comparison (29% over Sf, 12% over A). Supported only for the leaky S (3%) |
| **P2:** learned anchors beat production mostly through the prior | They beat it, and beat the constant too, so not only through the prior. Part of the gain is the simulated joint prior |
| **P3:** gains below the oracle's | Supported. τ_p and τ_s do not change even with the oracle |
| **P4:** real recordings differ from surrogates | Supported for entropy and asymmetry (0.39–0.9 vs 0.04–0.20 in simulations) |

## What this does and does not show

1. **Anchor: yes, modestly and conditionally.** Entropy, Poincaré-ratio and DFA summaries estimate λ_P better than the production anchor and better than spectral ratios or the likelihood profile. But a learned anchor depends on a simulation prior that would have to be defended, and on real data it only partly passes the blockade test (7 subjects).
2. **Other parameters and states: little.**
   - A better anchor improves the sympathetic-like state and the variance share: RMSE of x_s −6%, coverage 0.85 → 0.88, share error −32%, about two thirds of the oracle's gain.
   - No domain identifies the time constants better: the τ_p gains are prior mismatch, and τ_s cannot be recovered in 420 s from anything.
3. **The nonlinear structure of real RR lies outside the model.** It cannot inform the parameters of a linear Gaussian latent model except through a learned map. Using it would require model extensions, such as asymmetric or state-dependent dynamics.
4. **Nothing to adopt for the submitted paper.** A learned anchor would need a defended training prior, external validation on more than 7 subjects, and longer records. A candidate for future work is an amortised anchor from scale-free short-term features, validated on blockade data with more subjects (`experiments/ordinal` and `experiments/ordinal_noise` continue this line).
5. **Limits:**
   - simulations of 420 s only;
   - one learner, an elastic net with squares;
   - timing noise in real data (10⁻⁴ to 2.3) far wider than simulated (0.005–0.08);
   - IAAFT assumes stationarity;
   - blockade n = 6–7.

## Reproducing it

```bash
Rscript experiments/features/sim.R
Rscript experiments/features/real.R
Rscript experiments/features/second_order.R    # about 15 min in total on 6 cores
```

Features are in `lib.R`; sample and permutation entropy are in `features.cpp`. Outputs go in `_out/` (git-ignored).
