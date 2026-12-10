# Should the vagal drive's noise grow with its level? A CIR "vagal brake" against M3

> **Short answer (2026-11-19).** No. We replaced M3's vagal drive with a Cox–Ingersoll–Ross (CIR) process, whose noise grows with the level of the vagal brake. We tested it on development data, then once on fresh confirmation data, with a rule written before any fit.
> - It is never meaningfully better on the states.
> - It predicts held-out beats slightly worse.
> - It fails catastrophically in a few exercise recordings.
> - It cannot predict the intrinsic heart rate under blockade (error 45 bpm, against 7.8 bpm for a constant).
>
> On real data the likelihood itself pushes the model back toward M3. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, x_p, x_s, OU process, λ_P, held-out score, nats/beat, KS, PACF, coverage) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

In M3 the vagal drive fluctuates with the same amplitude whatever its level. Physiologically, the vagal "brake" on heart rate is non-negative, and its fluctuations might shrink when vagal tone is withdrawn: a process whose variance is proportional to its level, the CIR, captures that. A side benefit would be important: if the noise depends on the level, the data might reveal the level itself, and with it the intrinsic heart rate (the rate with no autonomic input). We asked whether a CIR vagal drive performs better or worse than M3.

## Model C (CIR-SPARK)

**Rate equation.** The rate is ν_int − B + x_s, where:
- B ≥ 0 is the vagal brake, with dB = κ_p(θ − B)dt + σ_c √B dW;
- x_s is the M3 sympathetic-like OU;
- ν_int is the intrinsic rate.

Writing x_p = B − θ recovers the M3 rate equation (ν0 − x_p + x_s) with ν0 = ν_int − θ. Model C therefore adds one parameter to M3, the mean brake θ (Hz). M3 is the limit θ → ∞, where the noise no longer depends on the level.

**Filter.**
- The CIR conditional mean is linear, as in the OU, so the transitions are unchanged.
- The conditional covariance over an interval is affine in the starting level: Q = Q_OU + (r − 1)·Q_extra, with r = B/θ and Q_extra in closed form (`cir_filter.cpp`). Averaged over the filtered distribution, Q is evaluated at the filtered mean, r = 1 + x̂_p/θ (floor 0.02).
- The filter is therefore the exact linear minimum-variance (moment-matched) filter; it is a quasi-likelihood, not an exact likelihood.
- ν0 enters r, so its GLS profile is solved by fixed-point iteration (4 passes).
- The spectral anchor (λ_P, the ratio of stationary variances), the time-scale and ordering priors, the jitter prior, the gate and σ² profiling are as in M3.

**Prior and Feller condition.**
- Prior on θ: ln θ ~ N(ln 0.5, 1²), broad and independent of the blockade data.
- The Feller condition 2κθ ≥ σ_c² is equivalent to θ ≥ SD_p, the stationary SD of the brake. It is imposed softly (penalty below SD_p) and its share is reported.

**Fitting.** We fit by BFGS on (ln k_s, ln(k_p − k_s), ln λ_R, ln θ), started from the M3 optimum with ln θ = ln{0.3, 0.8, 2}; the best of the three is kept.

## Stage 0 (development data, run before the model was built; `descriptive/stage0.R`)

In 30-s windows, we regressed the variance of the successive differences of the rate (Hz²) on the mean rate. If all rate changes were vagal, the rate at which the line reaches zero is the intrinsic rate.

| Data | n | Within-record heart-rate range | Spearman ρ (variance vs rate), median | Share ρ < 0 | Extrapolated intrinsic rate (bpm), median [IQR] |
|---|---|---|---|---|---|
| PRCP (tilts) | 10 | 28 bpm | −0.28 | 0.70 | 102 [92–128] |
| Fantasia young, windows A/B | 40 | 9 bpm | −0.04 | 0.52 | 87 [80–91] |
| Fantasia older, windows A/B | 40 | 4 bpm | 0.06 | 0.42 | 78 [62–95] |
| Exercise (M4e dev sample, ≥ 60 y) | 60 | 40 bpm | 0.14 | 0.40 | 150 [133–275] |

**Reading.**
- **Tilt supports a level-dependent vagal variance.** The extrapolated intrinsic rate is plausible for young adults (Jose & Collison: about 100 bpm at 30 y).
- **Rest is uninformative**, because the rate barely moves.
- **The step test contradicts it.** The variance does not fall while heart rate rises 40 bpm, and the extrapolated intrinsic rate (150 bpm) is implausible for adults ≥ 60 y (about 80 bpm). This is the same finding as M4f stage 0.
- **Expectation, registered here:** C can help in tilt-like changes; it should be neutral at rest, and in exercise it will either mis-assign the rise or drive θ high and fall back to M3.

## Pre-registration (written before any fit of C)

**Comparisons.**
- **Simulation.** Truth is either M3-like (OU, `sim_regime`) or CIR (`sim_cir`, same profiles). The vagal withdrawal is a fall of the brake's mean θ(t) = θ0 − m(t), with θ0 ~ U(0.45, 0.9) Hz and θ0 − amplitude ≥ 0.12 Hz. Scenarios: rest, regime and exercise.
- **Real data.** Held-out score of the last 30% of each recording from a fit to the first 70% (mean log predictive density per beat), KS pass, PACF violations, τ_p, τ_s, θ, and the likelihood ratio LR = 2(LL_C − LL_M3) on the same filter.
- **Blockade (descriptive, n = 7).** ν_int predicted from the saline segments of day 1 against the mean rate under double blockade (the intrinsic rate). The reference is a leave-one-subject-out constant predictor. θ̂ should collapse under atropine.

**Predictions.**
- P1: OU truth, C ≈ M3 (state RMSE ratio 0.98–1.02); θ̂ drifts high.
- P2: CIR truth at rest, C ≈ M3.
- P3: CIR truth in regime and exercise, C better on x_p, and θ0 recovered (median |ln θ̂/θ0| < 0.5).
- P4: real data, C ≥ M3 on held-out in PRCP, ≈ M3 in Fantasia, ≤ M3 in exercise.
- P5: blockade, the C prediction of the intrinsic rate beats the constant predictor.

**Decision rule.** C is better than M3 only if all of the following hold:
- **S1'** (M4e): state RMSE ≤ 1.02 × M3 in stationary scenarios and ≤ 0.90 × M3 in non-stationary ones, under both truths.
- **Held-out:** in each real dataset, C − M3 has a bootstrap 95% lower bound > −0.002 nats/beat, and the gain is positive pooled.
- **KS:** the KS pass share is not lower by more than 5 points.
- **Reliability:** the within-subject SD of ln τ_p (Fantasia, two windows) is ≤ 1.10 × M3.

The blockade result is descriptive.

**Data split.** The confirmation data were reserved for M4f and are unused.

| | Development | Confirmation |
|---|---|---|
| Simulation seeds | "cir-dev", 30 per cell | "cir-conf", 60 per cell |
| Exercise | M4e dev sample (seed 21) | 60 of the 143 never-used recordings (seed 23) |
| Fantasia | windows A (600–1200 s), B (1200–1800 s) | windows E (4800–5400 s), F (5400–6000 s) |
| PRCP | all 10 | — |
| Blockade | descriptive, run once | — |

Development may change only the implementation (bugs, numerical floors), not the prior or the rule.

## Files

`lib.R` (filter, fit, simulator), `cir_filter.cpp`, `sim.R`, `real.R`, `analyze.R`; `descriptive/stage0.R` and `descriptive/blockade.R`. Run everything from the repository root; outputs go in `_out/` (git-ignored).

## Log

### Development (2026-11-19)

- **Implementation checks.**
  - With θ = 0 the filter reproduces the production M3 filter exactly: ΔLL = 0, Δν0 = 0, and the states and their variances are identical.
  - The closed-form Q_extra matches numerical integration.
  - A fit of C takes under 1 s.
- **Post hoc simulation cell.** After the first dev simulations, we added a CIR scenario `rest_strong`, with θ0 = 1.2–3 stationary SDs (a low brake, so the noise depends strongly on the level). It gives C its best case; we added it before the confirmation run. It is not part of the pre-registered cells.
- **Results.** The dev results are the same in direction and size as the confirmation results below. Two numbers that appear only here:
  - PRCP: held-out C − M3 −0.0011 [−0.0018, −0.0005]; θ̂ median 7.2 Hz, so the data push C back to M3, against the stage-0 expectation.
  - Exercise: in 35% of recordings C fits better in-sample (LR > 3.84), but the held-out score is worse.
- **We changed nothing** after dev, so the confirmation ran the model as frozen.

### Blockade (descriptive, run once)

- **θ̂ is prior-dominated.** Under atropine it is 0.51–0.58 Hz, the prior median, and LR ≈ 0 in every condition, so the data carry no information on θ.
- **The intrinsic rate is badly predicted.** C was fitted to the day-1 saline segments and compared with heart rate under double blockade (7 subjects).
  - Mean absolute error 45.0 bpm; individual predictions 66–218 bpm against 80–109 observed; Spearman 0.29.
  - References: leave-one-subject-out constant 7.8 bpm; Jose & Collison at the mean age 11.7 bpm.
  - P5 fails.

## Confirmation (2026-11-19; frozen model, unused data)

**Simulation.** 60 per cell. "Ratio" is the median of the per-simulation C/M3 RMSE; "C better" is the share of simulations in which C has the lower RMSE.

| Truth | Scenario | x_p ratio | C better (x_p) | x_s ratio | C better (x_s) | τ_s error M3 / C | Coverage x_p M3 / C | LR median | θ error (median abs ln) | Intrinsic-rate error (bpm) |
|---|---|---|---|---|---|---|---|---|---|---|
| OU | rest | 1.001 | 0.42 | 1.001 | 0.40 | 0.19 / 0.20 | 0.97 / 0.97 | −0.4 | — | — |
| OU | regime | 1.029 | 0.00 | 1.018 | 0.02 | 0.38 / 0.41 | 0.64 / 0.63 | −1.2 | — | — |
| OU | exercise | 1.051 | 0.03 | 0.976 | 0.98 | 0.45 / 0.48 | 0.71 / 0.66 | −2.4 | — | — |
| CIR | rest | 1.002 | 0.35 | 1.001 | 0.48 | 0.20 / 0.18 | 0.96 / 0.96 | 0.7 | 0.29 | 10.2 |
| CIR | rest_strong (post hoc) | 0.990 | 0.58 | 0.994 | 0.53 | 0.19 / 0.17 | 0.97 / 0.97 | 31.4 | 0.16 | 1.3 |
| CIR | regime | 1.080 | 0.00 | 1.034 | 0.05 | 0.43 / 0.43 | 0.62 / 0.60 | 3.6 | 0.44 | 8.7 |
| CIR | exercise | 1.165 | 0.02 | 0.947 | 0.98 | 0.49 / 0.56 | 0.65 / 0.54 | 5.8 | 0.46 | 32.3 |

**Real data.** Held-out score of the tail, C − M3 in nats/beat: mean [bootstrap 95% CI], then the median. KS and PACF are from the full fits.

| Data | n | Held-out mean [95% CI] | Held-out median | C better | KS pass M3 / C | PACF violations M3 / C | LR median | LR > 3.84 | θ̂ median (Hz) | ν_int (bpm) |
|---|---|---|---|---|---|---|---|---|---|---|
| Fantasia older, E/F | 40 | −0.0013 [−0.0027, 0.0002] | −0.0019 | 0.30 | 0.68 / 0.68 | 4.8 / 4.8 | −1.4 | 0.07 | 1.15 | 123 |
| Fantasia young, E/F | 40 | −0.0044 [−0.0074, −0.0023] | −0.0021 | 0.07 | 0.62 / 0.58 | 5.7 / 5.6 | −2.9 | 0.00 | 2.35 | 206 |
| Exercise (seed 23) | 60 | −0.2116 [−0.6202, 0.0010] | −0.0022 | 0.25 | 0.17 / 0.22 | 13.9 / 14.0 | −2.0 | 0.28 | 1.89 | 200 |

- **Pooled held-out:** −0.092 [−0.269, −0.002]. In exercise, 10% of recordings lose more than 0.05 nats/beat; the worst loses −12.1.
- **Reliability:** the within-subject SD of ln τ_p (Fantasia E/F) is 0.153 for M3 and 0.154 for C.

## Decision

| Criterion | Result |
|---|---|
| S1', stationary scenarios (≤ 1.02 × M3) | pass: 0.990–1.002 |
| S1', non-stationary scenarios (≤ 0.90 × M3) | **fail**: x_p 1.03–1.17 under both truths |
| Held-out (lower bound > −0.002 in every dataset; pooled gain > 0) | **fail**: Fantasia young [−0.0074, −0.0023]; pooled −0.092 |
| KS pass share (not lower by > 5 points) | pass: −4 to +5 points |
| Reliability (within-subject SD of ln τ_p ≤ 1.10 × M3) | pass: 0.154 vs 0.153 |
| P5, blockade intrinsic rate | **fail**: MAE 45 bpm vs 7.8 for a constant |

**C does not replace M3.** It is never meaningfully better on the states, slightly worse in held-out prediction, and occasionally catastrophic in exercise.

## What this does and does not show

1. **The real data prefer M3.**
   - The likelihood ratio is negative in the median in every dataset, PRCP included. θ̂ is pushed to 1–7 Hz, where the level dependence vanishes; the implied intrinsic rates of 120–500 bpm are not physiological.
   - Stage 0 had shown level-dependent variance in tilt, but at the scale and time constants that SPARK's vagal drive represents, the data do not show it.
2. **CIR noise hurts transients.**
   - During vagal withdrawal, C lowers its process noise just as the level falls, so it follows the change more slowly. Under a CIR truth with a moving mean it is 8–17% worse on x_p and has lower coverage (0.54 vs 0.65 in exercise).
   - A CIR can only help if the level shift itself is modelled, for example with regimes, which neither model has.
3. **C wins only in its best case.** With a low brake (rest_strong), it identifies θ (error 16%) and the intrinsic rate (1.3 bpm), and the LR is large. But the gain on the states is about 1%, and real recordings do not look like this case.
4. **One systematic gain: x_s in exercise** (ratio 0.95–0.98, better in 98% of simulations under both truths). In the real step test, C also has a higher KS pass share (0.22 vs 0.17). But it has catastrophic held-out failures, where the filtered brake approaches zero, the noise collapses and the recovery tail cannot be followed. The worst case: −12 nats/beat.
5. **The intrinsic-rate idea fails on real data.** At rest the variance–level link is too weak relative to the size of the brake, so θ is set by the prior, and the predictions are far worse than a constant.
6. **For a future attempt:** the brake level would need external information (a measured intrinsic rate, or an age-based prior), or regimes for the level shifts. We tried neither.
7. **Limits:** one form of level dependence (CIR); a moment-matched quasi-likelihood filter rather than an exact likelihood; blockade with 7 subjects; the post hoc `rest_strong` cell is labelled as such.

## Reproducing it

```bash
Rscript experiments/cir/descriptive/stage0.R     # stage 0
Rscript experiments/cir/sim.R                     # simulations
Rscript experiments/cir/real.R                    # real data
Rscript experiments/cir/descriptive/blockade.R    # blockade (descriptive)
Rscript experiments/cir/analyze.R                 # tables
```
