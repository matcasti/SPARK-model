# Regimes, round 2: fixing round 1's weaknesses, a hybrid, and reliability

> **Short answer (2026-11-06).**
> 1. **Round 1's weaknesses had identifiable causes.** The poor held-out exercise score came from degenerate recordings. The poor vagal reconstruction came from regimes pushing both drives in the same direction, which a "reciprocity" prior forbids.
> 2. **The resulting model, HMMr, is better than or equal to M3 on most criteria, with one exception:** its person-level indices during manoeuvres are less reliable (sympathetic ICC 0.55 against 0.81).
> 3. **A hybrid (HYB) is the best retrospective estimator.** The regime model dates the episodes and the events model estimates the states. But it predicts held-out beats worse than M3.
> 4. **A frozen validation (round 3)** could not establish held-out non-inferiority.
>
> Nothing in this folder changes the published model, pipeline or manuscript.

This is the second of four rounds; the overview and the model are in [`../README.md`](../README.md). Terms are explained in [`experiments/README.md`](../../README.md#glossary).

## What was wrong in round 1, and what it turned out to be

- **The held-out exercise mean was negative (−0.106 nats/beat).** The model was not the cause. Three recordings dominated it, and one of them (104) ends with 560 s of constant 15 bpm, a sensor dropout. With degenerate tails excluded, the median is about 0 and the mean −0.025.
- **The vagal state was worse than M3 in the exercise-like simulation** (+7%; 30% of simulations worse; worst 7.9×). The change-point initialisation sometimes produced unphysiological targets: vagal and sympathetic set-points of the same sign, which cancel in heart rate (e.g. μ_p = −1.5, μ_s = −1.5). Nothing in the model excluded this.
- **The regime posterior flickered at rest and onsets were dated late.** Filtered probabilities only see the past.

## What we added

1. **A reciprocity prior** (`recip = 20` in `fit_regime`): a penalty 20 · max(μ_p · μ_s, 0), so a regime may not push both drives in the same direction. Either reciprocal pattern is allowed: vagal withdrawal with sympathetic activation, or the reverse. The change-point initialisation is sign-corrected.
2. **Smoothed regime probabilities:** Kim's backward recursion (`regime_smooth`), used for dating onsets and for plots. States can use GPB1 plus an RTS smoother (`reg2_filter`, `smooth = TRUE`).
3. **An oscillator variant (HMMO):** the damped respiratory oscillator of M3O inside the regime filter.

## Ideas that did not help (scripts in `rounds/`)

| Idea | Result |
|---|---|
| Tight prior on the targets (SD 0.4, bound 1.5) | exercise vagal +45% vs M3 (true amplitudes are larger) |
| Anchor the time scales to the M3 fit | exercise vagal +10 to +18%: M3's τ_p is inflated by the step |
| Graded chain 0–1–2 (a staircase for ramps) | worse everywhere (exercise vagal +62%) |
| Recovery regime with its own slower rates (`reg3_filter.cpp`) | log-likelihood gain 0–2 nats, no RMSE gain |
| Three starting points for the fit | no change (fits already reach the same optimum, 0.1 s each) |
| Kim regime smoother feeding a soft-input state smoother | no better than GPB1 + RTS for the states (the smoothed regime probability itself is much better for timing) |
| Second-stage gate on the fitted log-likelihood gain | no benefit: the change-point gate never opens in simulated rest; it only costs power |

## Results

**Simulations** (40 per scenario, truth known, respiratory oscillator in the simulator, gate 9). RMSE relative to M3 (%; negative is better), mean over simulations, filtered estimates:

| Scenario | Vagal | Sympathetic | 95% coverage vagal / sympathetic (M3) | Simulations worse than M3 (vagal) |
|---|---|---|---|---|
| One regime | −62 | −49 | 0.93 / 0.78 (0.67 / 0.80) | 0% |
| Two regimes | −38 | −21 | 0.76 / 0.70 (0.49 / 0.78) | 2% |
| Exercise-like (slow, asymmetric responses) | −16 | −40 | 0.59 / 0.49 (0.70 / 0.62) | 25% |
| Rest (no regime) | 0 | 0 | gate closed in 100% | 0% |

- **Smoothed states (RTS):** −71 / −56 (one regime), −42 / −22 (two), −17 / −31 (exercise).
- **Round 1, same exercise scenario:** +7 (vagal), −23 (sympathetic).
- **The oscillator does not improve state recovery:** HMMO exercise vagal −1%; M3O vs M3 −3% at best.

**Real recordings** (60 exercise, 20 Fantasia, 10 PRCP):
- HMM0 = round 1; HMMr = reciprocity prior; HMMOr = reciprocity plus oscillator.
- The regime models are gated: a closed gate falls back to M3 (or to M3O for HMMOr).

| | M3 | M3O | HMM0 | **HMMr** | HMMOr |
|---|---|---|---|---|---|
| Exercise: KS pass % | 18 | 20 | 20 | **23** | 18 |
| Exercise: PACF violations | 14.2 | 13.2 | 9.3 | **8.8** | 8.4 |
| Exercise: log-likelihood vs M3 (median) | 0 | +34 | +66 | **+72** | +92 |
| Exercise: τ_p median (s) | 17.9 | 19.4 | 5.3 | **5.0** | 6.2 |
| Exercise: vagal faster than sympathetic % | 97 | 97 | 90 | **93** | 95 |
| Exercise: expected signs % | 97 | 97 | 88 | **95** | 97 |
| Exercise held-out vs M3 (nats/beat, mean) | 0 | +0.010 | −0.025 | **+0.003** | +0.007 |
| PRCP held-out vs M3 (mean) | 0 | +0.056 | +0.019 | **+0.021** | +0.069 |
| PRCP PACF violations | 14.1 | 13.7 | 11.3 | **11.0** | 10.2 |
| Fantasia: gate opens in-sample | | | 25% | **25%** | 25% |

**Annotated PRCP onsets found within 30 s** (62 in total):

| Model | Onsets found |
|---|---|
| M3 | 0 |
| HMM0 (round 1) | 13 |
| HMMr, filtered | 8 |
| **HMMr, smoothed** | **18** (24 within 60 s) |
| M3E_det | 31 |

Smoothed regime probabilities remove the resting flicker and line up with the annotated tilts (`_out/figure.png`).

**Interim verdict.** HMMr (two regimes, reciprocity prior, gate), with smoothed regime probabilities and GPB1 + RTS states for retrospective use, is better than or equal to M3 on:
- state reconstruction;
- informativeness: it dates 18 of 62 annotated tilts, where M3 has no notion of a regime;
- residual structure;
- realism: τ_p 5.0 s instead of 17.9 s; ordering and signs 93–95% against 97%;
- held-out prediction: parity to slightly better.

It is not better in everything:
1. **Slow, asymmetric recoveries:** in 25% of simulated exercise-like recordings the vagal state is worse than M3's (worst 1.7×), and coverage drops to 0.59 / 0.49 (M3 0.70 / 0.62).
2. **Ordering and sign checks:** 93–95% against 97% for M3.
3. **Against M3O rather than M3,** the held-out exercise gain is about 0 (−0.007). The oscillator gives the predictive gain and the regimes give the structure.
4. **PRCP:** KS pass is 0% (M3 20%), and HMMr finds fewer onsets than M3E_det (18 vs 31).
5. **The gate opens in 25% of Fantasia recordings.**

## Round 2b: a hybrid (HYB)

**How HYB works:**
1. Fit the gated reciprocity-prior HMM.
2. Take as events the episodes where the smoothed probability of the non-reference regime exceeds 0.5 for at least 30 beats (at most the 6–8 longest).
3. Fit M3E, i.e. rectangular inputs with GLS amplitudes, as in the pipeline's events model.

Scripts: `hybrid_sim.R`, `hybrid_real.R`; code in `lib2.R` (`regime_episodes`).

**Simulations** (40 per scenario, filtered estimates; RMSE vs M3 in %, negative is better). M3E_true uses the true events and is the oracle.

| Scenario | M3E_det | M3E_true (oracle) | HMMr | **HYB** |
|---|---|---|---|---|
| One regime, vagal / sympathetic | −30 / −14 | −63 / −50 | −62 / −49 | **−62 / −50** |
| Two regimes | −38 / −11 | −63 / −32 | −38 / −21 | −36 / −17 |
| Exercise-like | −30 / −42 | −31 / −43 | −16 / −40 | −25 / −41 |
| Rest | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| Simulations worse than M3 (vagal), exercise | 5% | 2% | 25% | **10%** |
| 95% coverage vagal / sympathetic, exercise | 0.67 / 0.63 | 0.68 / 0.64 | 0.59 / 0.49 | **0.64 / 0.63** |
| 95% coverage vagal / sympathetic, one regime | 0.78 / 0.80 | 0.95 / 0.97 | 0.93 / 0.78 | **0.95 / 0.97** |

Smoothed estimates give the same ordering (HYB: −72 / −59 one regime, −29 / −35 exercise, −40 / −18 two).

**Real recordings** (in-sample, smoothed states). HYB applies only where the gate opens: 57 of 60 exercise and 8 of 10 PRCP recordings.

| | M3 | M3E_det | HMMr | **HYB** |
|---|---|---|---|---|
| Exercise: KS pass % | 18 | 23 | 23 | **26** |
| Exercise: PACF violations | 14.2 | 9.4 | 8.8 | 8.9 |
| Exercise: log-likelihood gain over M3 / minus parameter count | 0 | 55 / 53 | **72 / 68** | 63 / 60 |
| Exercise: τ_p (s) | 17.9 | 6.6 | 5.0 | 6.6 |
| Exercise: expected signs % | 97 (filtered) | 70 | 93 | 91 |
| PRCP: KS pass % | 20 | 11 | 0 | **12** |
| PRCP: log-likelihood gain / minus parameters | 0 | 100 / 88 | 83 / 79 | **121 / 109** |
| PRCP: onsets within 30 s (of 62) / detections without annotation | 0 / 0 | 31 / 17 | 18 / 18 | 16 / **12** |

The smoothed M3 states break the vagal-faster check (17%), while the regime and events models keep it at 91–93%. M3's 97% in the table uses filtered states.

HYB reaches the oracle in the one-regime scenario with calibrated intervals, and closes most of HMMr's exercise gap. It has the best KS in exercise and the best likelihood in PRCP. But it dates its events using the whole record, so it needed a held-out test (round 2c).

## Round 2c: held-out score of the hybrid, and calibration of the gate

**Held-out score** (`hybrid_held.R`):
- **Setup:** everything detected and fitted on the first 70% of beats; the last 30% scored with the head's parameters. An episode still active at the end of the head is assumed to persist. Recordings with a degenerate tail are excluded.
- **Values:** nats per beat minus M3.

| | M3E_det | HMMr (regime inferred online) | HYB |
|---|---|---|---|
| Exercise (60): mean / median / trimmed mean | −0.022 / +0.005 / −0.004 | **+0.003 / +0.010 / +0.001** | −0.073 / +0.005 / −0.011 |
| Exercise: better than M3 / worst | 55% / −0.53 | 57% / −0.36 | 52% / −1.87 |
| PRCP (10): mean | −0.016 (10% better) | **+0.021 (90% better)** | −0.016 (0% better) |

Both events-based models lose to M3 out of sample; their per-recording scores correlate at 0.92. Only the regime model with online inference wins. Two reasons:
- fixed events cannot anticipate changes in the tail (PRCP alternates every few minutes);
- parameters fitted with events (shorter τ_p, smaller σ²) are overconfident about unmodelled changes.

**HYB is a retrospective estimator, not a predictor.**

**Gate calibration** (`gate_calib.R`):
- **Setup:** 20 Fantasia recordings, 6 parametric bootstraps each from their M3 and M3O fits.
- **Null distribution:** under the stationary null, the change-point gain has a 95th percentile of 8.5 (M3) and 8.9 (M3O). Our gate of 9 therefore has a false-open rate of about 3–5%.
- **Real rest:** the gain is larger than under the null (median 5.8 vs 4.8; 90th percentile 10.7 vs 7.7; 30% of these 20 recordings and 20% of all 40 exceed 9). So the Fantasia openings are not a calibration artefact: real rest is less stationary than the model.
- **Size of what opens:** the regimes found there are small (median gain 3–4 nats in round 1, no change in the metrics when gated).
- **Decision:** we kept 9. A gate of 13 would cut Fantasia openings to about 5%, at a cost in power (PRCP median gain 15).

## Round 2d: repeated manoeuvres as a test–retest (PRCP)

**Why PRCP:** the exercise cohort has one record per person and no session labels. PRCP has 6–7 annotated tilts or stand-ups per recording (60 usable blocks in 10 people), which gives a within-recording retest (`prcp_reliability.R`).

**The index, per block:** mean state in [onset + 30 s, return] minus mean state in the supine window [onset − 90 s, onset − 10 s].
- **SNR** = mean / SD of the block effect, with the vagal sign flipped so that positive is the expected direction.
- **ICC** = one-way, between recordings.

| Model (smoothed states) | Vagal: SNR / expected sign / ICC | Sympathetic: SNR / expected sign / ICC |
|---|---|---|
| Heart rate (reference) | 1.88 / – / 0.83 | |
| **M3** | 1.31 / 93% / **0.86** | **1.78 / 100% / 0.81** |
| M3E_det | 1.73 / 96% / 0.74 | 0.77 / 78% / 0.41 |
| HMMr | 1.32 / 92% / **0.88** | 1.39 / 93% / 0.55 |
| HYB | 1.05 / 93% / 0.71 | 1.28 / 92% / 0.51 |

Filtered states give the same picture. **The regime models do not make the manoeuvre indices more reliable than M3's.**
- **M3's sympathetic index** is already close to the heart-rate change itself (SNR 1.78 vs 1.88, ICC 0.81) and has the expected sign in every block.
- **The regime models** move part of that change into the regime target, leaving a smaller, noisier state deviation (sympathetic ICC 0.55).
- **The vagal index** is equally reliable in M3 and HMMr (0.86 vs 0.88).

So their benefit is in structure, not in the reliability of a person-level index. Caveats: 10 people, three kinds of manoeuvre mixed.

## Round 3: frozen validation on untouched exercise recordings

`validation/` holds three things:
- a protocol written before the run (`protocol.md`, with md5 hashes of the frozen code);
- the run on 109 exercise recordings that no earlier analysis had used;
- the report (`report.md`).

Endpoints were pre-specified, with paired bootstrap and Holm adjustment.

- **Superiority in residual structure is established for HMMg:**
  - PACF violations −5.1 per recording [−5.8, −4.5];
  - KS pass +13.8 percentage points [+4.6, +22.9].
- **Non-inferiority in physiological ordering and signs:** established.
- **The held-out endpoint fails:** mean −0.036 nats/beat [−0.094, 0.002], against a margin of −0.01. The median is 0 and HMMg is better in 50% of recordings; two recordings drive the mean (−2.53 and −0.91). So the verdict for HMMg is "not established".
- **HYB additionally fails the expected-signs margin:** −4.6 points [−9.2, −0.9].

Details and the exploratory sensitivity analyses are in [`validation/report.md`](validation/report.md).

## Reproducing it

- **Library:**
  - `lib2.R` loads `../lib.R` and adds regime smoothing, recovery-regime and chain fits.
  - `reg2_filter.cpp` adds the oscillator, RTS and the soft-input smoother.
  - `reg3_filter.cpp` gives each regime its own rates.
  - Fit options added to `../lib.R`: `mu_sd`, `mu_max`, `anchor_sd`, `osc`, `recip`, `multi`.
- **Scripts:**

```bash
Rscript experiments/regimes/v2/sim.R
Rscript experiments/regimes/v2/real.R
Rscript experiments/regimes/v2/summarize.R sim     # or: real
Rscript experiments/regimes/v2/hybrid_sim.R
Rscript experiments/regimes/v2/hybrid_real.R
Rscript experiments/regimes/v2/hybrid_held.R
Rscript experiments/regimes/v2/gate_calib.R
Rscript experiments/regimes/v2/prcp_reliability.R
Rscript experiments/regimes/v2/figure.R
```

Ablation scripts for "Ideas that did not help" are in `rounds/`.
