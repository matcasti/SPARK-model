# M4: can a combination of the best extensions replace M3?

> **Short answer (2026-11-16/17).** No. We assembled the most promising ideas from earlier experiments into a nested ladder of candidate models ("M4") and judged each against M3 with a rule written before the run:
> - multi-start fitting;
> - a respiratory oscillator;
> - a learned anchor;
> - latent regimes;
> - population priors;
> - known inputs.
>
> No candidate passed:
> - **Latent regimes** gave the largest gain on non-stationary recordings (state errors 30–60% lower; the bias of τ_p in exercise removed).
> - **The oscillator** gave a held-out gain of about +0.03 nats per beat, but lowered the test–retest reliability of τ_p.
> - **The learned anchor** failed outside the stationary data it was trained on.
>
> Follow-ups [`e/`](e/README.md) (M4e, with a development/confirmation split) and [`f/`](f/README.md) (M4f, design only) also failed. We kept M3, and confirmed that decision on 2026-12-03. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, x_p, x_s, λ_P, anchor, τ_p, τ_s, RMSE, coverage, held-out score, nats/beat, KS, PACF, ICC, gate) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we did this

Several extensions had each improved some aspect of M3 in earlier experiments:
- the oscillator, smoother and inputs in `experiments/m3plus`;
- the regime model HMMr in `experiments/regimes/v2`;
- a learned anchor in `experiments/features`.

The natural question is whether combining them gives a model that is better than M3 *on everything that matters*, in which case it should replace M3. We built them as a ladder, so that each step's contribution could be seen, and fixed a strict decision rule before any result.

## The candidates (a nested ladder)

| Model | Definition |
|---|---|
| M3 | production specification (extended filter, three production starts) |
| M4a | M3 + multi-start (production starts + 12 dispersed starts, τ_p 2–20 s × τ_s 60–600 s) + damped respiratory oscillator in the vagal pathway (frequency on a 0.15–0.40 Hz grid, two damping starts); states reported filtered and RTS-smoothed |
| M4b | M4a + probabilistic anchor: ln λ_P ~ N(ln m, 0.5²), where m is a scale-free feature anchor (entropy, SD1/SD2, DFA, spectral ratios; elastic net trained on the 1000 simulations of `experiments/features`); MAP over a 5-point grid m × e^{−1, −0.5, 0, 0.5, 1} |
| M4c | M4b + latent regimes of the set-points: change-point gate (gain ≥ 9 log-likelihood units), then the two-regime HMM with reciprocity prior and the M4b oscillator; closed gate = M4b |
| M4c-w (post hoc) | M4a + the same regimes as M4c, with the production wavelet anchor; closed gate = M4a. We added it after the first simulation run showed that M4b's feature anchor fails on non-stationary records, to separate the effect of the regimes from that of the anchor. It was not part of the pre-specified ladder |
| M4d-H | M4c with empirical-Bayes time-scale priors: mean and between-recording SD (floor 0.15) of ln τ_p and ln τ_s from weak-prior fits of the *other* recordings of the same dataset or scenario |
| M4d-I | M4b + known inputs (rectangular events with GLS amplitudes) where they are independent of the RR: true events in simulation, annotated tilts in PRCP. Not applicable to exercise (events would come from the same RR) or Fantasia |

Not included:
- the adaptive noise scale, which is a two-stage rescaling rather than a likelihood, and which the regime filter does not take;
- the ideas already rejected in `experiments/m3plus`.

## How we judged them

**Simulations with known truth** (40 per scenario; generator `sim_regime` of `experiments/regimes`, with M3's kinetics, 420 s):

| Scenario | Content |
|---|---|
| rest | the model, no oscillator |
| RSA | rest + oscillator |
| regime | one rectangular regime + oscillator |
| exercise | asymmetric on/off responses + oscillator |
| two | two tilt-like regimes, 640 s, + oscillator |

We scored normalised RMSE and 95% coverage of both states, and the |ln error| of τ_p and τ_s.

**Real recordings:** 60 exercise, 40 Fantasia, 10 PRCP. We scored:
- residual diagnostics (KS, PACF);
- τ_p;
- held-out score (fit on the first 70% of beats, score the last 30%);
- exercise realism: vagal-like falls, sympathetic-like rises, and the vagal-like drive reaches half its change first;
- Fantasia test–retest ICC of ln τ_p, ln SD_p, ln SD_s between windows A and B.

**Blockade:** the Lancaster data, 81 segments; ratios to saline of SD_p and SD_s, as in the paper.

**Decision rule (fixed before the run).** A candidate improves on M3 only if it passes all of:
- **S1:** mean RMSE of both states ≤ M3 in every simulated scenario.
- **S2:** 95% coverage ≥ min(0.90, M3 − 0.05).
- **S3:** median |ln error| of τ_p and τ_s ≤ M3 + 0.10.
- **R1:** KS pass and PACF violations no worse than M3.
- **R2:** mean held-out gain > 0, with bootstrap 95% lower bound > 0.
- **R3:** exercise expected signs and vagal-first ordering in ≥ 95% of recordings.
- **R4:** Fantasia ICC of τ_p, SD_p, SD_s ≥ M3 − 0.05.
- **B:** atropine SD_p ratio < 0.3; atropine SD_s ratio closer to 1 than M3's; propranolol SD_p ratio ≥ 0.8.

## What we found

The run (2026-11-16/17) covered 200 simulations, 110 real recordings (300 jobs) and 81 blockade segments. Logs are in `_out/*_log.txt`.

### Simulation (filtered states; mean normalised RMSE, vagal / sympathetic)

| Model | rest | RSA | regime | exercise | two |
|---|---|---|---|---|---|
| M3 | 0.500 / 1.62 | 0.522 / 1.29 | 0.680 / 1.32 | 0.784 / 0.81 | 0.958 / 1.65 |
| M4a | 0.499 / 1.62 | 0.514 / 1.27 | 0.656 / 1.28 | 0.781 / 0.83 | 0.929 / 1.61 |
| M4b | 0.484 / 1.54 | 0.508 / 1.24 | 0.951 / 1.83 | 1.095 / 0.72 | 1.075 / 1.88 |
| M4c | 0.487 / 1.54 | 0.508 / 1.24 | 0.381 / 0.84 | 0.506 / 0.47 | 1.000 / 1.76 |
| M4c-w | 0.502 / 1.61 | 0.514 / 1.27 | **0.245 / 0.61** | 0.680 / 0.56 | **0.619 / 1.16** |
| M4d-H | 0.482 / 1.52 | 0.510 / 1.24 | 0.490 / 1.07 | 1.296 / 0.89 | 1.051 / 1.94 |
| M4d-I | — | — | 0.280 / 0.71 | 0.559 / 0.59 | 0.412 / 1.07 |

- **τ_p error** (median |ln error|, M3 → best):
  - exercise 1.09 → 0.09 (M4c) and 0.15 (M4c-w);
  - RSA 0.40 → 0.11, with every oscillator model;
  - M4a alone worsens it in exercise (1.21) and regime (0.44), and M4d-H gives 1.88 in exercise.
- **τ_s error:** M4c and M4c-w reach 0.18–0.23 in the non-stationary scenarios (M3 0.36–0.46); M4d-H 0.68–0.76 everywhere.
- **Coverage:**
  - M4b, M4c and M4d-H cover x_s in only 80% of beats at rest (M3 95%), because the feature anchor moves λ_P.
  - M4c-w covers x_p 57% and x_s 46% in exercise (M3 66% and 60%): better point estimates, intervals too narrow.
- **The feature anchor (M4b) fails outside its training distribution.** It was trained on stationary simulations. In the regime, exercise and two-regime scenarios it worsens the vagal RMSE by 12–43%, and is worse than M3 in 85–100% of simulations.

### Real recordings

| Model | KS pass (ex / Fa / PRCP) | PACF viol. (ex / Fa / PRCP) | Held-out gain vs M3, nats/beat [bootstrap lower 95%] | Exercise signs / vagal-first, % | Fantasia ICC τ_p / τ_s / SD_p / SD_s |
|---|---|---|---|---|---|
| M3 | 18 / 60 / 20 | 14.2 / 6.8 / 14.1 | — | 97 / 97 | 0.88 / 0.31 / 0.95 / 0.90 |
| M4a | 20 / 65 / 0 | 13.1 / 5.2 / 13.7 | 0.034 [0.022] | 97 / 97 | 0.62 / 0.39 / 0.95 / 0.88 |
| M4b | 22 / 70 / 0 | 10.6 / 5.2 / 10.9 | 0.035 [0.020] | 95 / 93 | 0.65 / 0.27 / 0.95 / 0.82 |
| M4c | 18 / 72 / 0 | 8.2 / 5.2 / 10.4 | 0.040 [0.020] | 95 / 88 | 0.68 / 0.24 / 0.93 / 0.81 |
| M4c-w | 18 / 68 / 0 | 8.4 / 5.0 / 10.3 | 0.034 [0.014] | 97 / 95 | 0.67 / 0.15 / 0.94 / 0.87 |
| M4d-H | 18 / 70 / 0 | 8.2 / 4.8 / 9.2 | 0.038 [0.015] | 98 / 82 | 0.68 / 0.26 / 0.93 / 0.78 |
| M4d-I (PRCP only) | — / — / 0 | — / — / 13.6 | not scoreable | — | — |

- **The held-out gain is nearly the same from M4a to M4d-H** (0.034–0.040), so it comes mainly from the oscillator: Fantasia +0.06 (90% of recordings better), PRCP +0.06–0.08, exercise +0.01.
- **The regime gate opens** in 98–100% of exercise recordings, 18–20% of Fantasia, 90% of PRCP and 14% of blockade segments.
- **The feature anchor fails on real data too:** the median λ_P in exercise falls from 1.52 to 0.18, the same failure as in simulation.
- **The oscillator frees τ_p from the respiratory band:**
  - in Fantasia, the median rises from 3.9 to 4.8 s, and the share inside 3–6 s from 55% to 70–80%;
  - but the ICC of τ_p falls from 0.88 to 0.62–0.68.

  So part of M3's τ_p stability is the stability of the respiratory peak that τ_p absorbs.
- **M4d-I cannot be scored on held-out beats.** Tilts starting after the fitted head have no amplitude estimated from it, so their extrapolation is degenerate in 4 of 10 records. It also fails the KS check in PRCP.

### Blockade (ratio to saline; geometric mean, n = 6–7)

| Model | Atropine SD_p (spontaneous / paced) | Atropine SD_s | Propranolol SD_p |
|---|---|---|---|
| M3 | 0.16 / 0.19 | 0.26 / 0.38 | 1.42 / 0.54 |
| M4a | 0.16 / 0.17 | 0.38 / 0.38 | 1.08 / 0.45 |
| M4b | 0.13 / 0.11 | 0.42 / 0.51 | 1.09 / 0.38 |
| M4c | 0.12 / 0.09 | 0.41 / 0.39 | 1.09 / 0.38 |
| M4c-w | 0.13 / 0.12 | 0.30 / 0.27 | 1.08 / 0.46 |
| M4d-H | 0.15 / 0.12 | 0.51 / 0.54 | 1.11 / 0.39 |

- **Every model** keeps the atropine SD_p ratio below 0.3, and brings the spontaneous propranolol ratio closer to 1 than M3 (1.08–1.11 against 1.42).
- **The atropine SD_s ratio** is closer to 1 with the feature anchor (0.39–0.54). M4c-w is mixed.
- **The paced propranolol ratio** is below 0.8 for every model, M3 included, with intervals of about 0.1–1.1.

### Decision rule

| Criterion | M4a | M4b | M4c | M4c-w (post hoc) | M4d-H | M4d-I |
|---|---|---|---|---|---|---|
| S1 RMSE ≤ M3, all scenarios | no (exercise x_s +2%) | no | no (two) | no, by 0.4% (rest x_p 0.502 vs 0.500) | no | yes (3 applicable scenarios) |
| S2 coverage | no, by 0.002 (exercise x_s) | no | no (rest x_s 0.80) | no (exercise 0.57 / 0.46) | no | yes |
| S3 τ errors ≤ M3 + 0.10 | no (τ_p exercise, regime) | no (τ_s exercise) | yes | yes | no | no (τ_s exercise 0.58) |
| R1 KS / PACF (pooled) | yes | yes | yes | yes | yes | no (PRCP KS) |
| R2 held-out gain, lower bound > 0 | yes | yes | yes | yes | yes | not scoreable |
| R3 exercise ≥ 95% | yes | no (93) | no (88) | yes (97 / 95) | no (82) | n/a |
| R4 Fantasia ICC | no (τ_p 0.62) | no | no | no (τ_p 0.67) | no | n/a |
| B blockade | no (paced propranolol; M3 also fails) | no | no | no (paced propranolol; M3 also fails) | no (paced propranolol) | n/a |

On R1: pooled across datasets, KS passes in 38–41 of 110 recordings with M4 against 37 with M3, and PACF violations are fewer in every dataset. In PRCP, KS falls from 2 of 10 to 0 of 10 with every M4.

**No candidate passed the pre-specified rule. Nothing was adopted.**

## What this does and does not show

1. **Latent regimes are the real gain for non-stationary records.** M4c and M4c-w reduce the state RMSE by 30–60% in regime, exercise and two-regime scenarios, and correct M3's largest bias, τ_p in exercise. M4c-w passes S3, R1, R2 and R3, and fails S1 by 0.4% at rest, S2 in exercise and R4.
2. **A learned anchor is harmful outside its training distribution.** Any learned anchor would need non-stationary training data, or a gate that applies it only to stationary records.
3. **The oscillator has two sides.**
   - It improves forward prediction and removes the τ_p bias under respiration.
   - It barely changes the states (0–4%) and lowers the ICC of τ_p.

   For the paper, this means the τ_p reliability reported for M3 rests in part on the respiratory peak.
4. **Population priors on τ (M4d-H) hurt.** Pooling time constants across heterogeneous recordings biases τ_s. Known inputs (M4d-I) give the best states where true events exist, but they are not general and cannot be scored forward.
5. **Limits of the test itself:**
   - the simulations use M3's kinetics, a favourable case;
   - the real samples are modest (60 exercise, 40 Fantasia, 10 PRCP);
   - M4c-w was added after seeing results.

   The development/confirmation split of `e/` addresses the last point.

## Fixes during the run

- `real.R`: invalid data.table syntax in the PRCP subset, replaced by base subsetting.
- `blockade.R`: inside `W[...]`, `protocol$subject[j]` resolved `j` to a column of W. The other-subject set was therefore empty, and all 81 M4d-H refits failed. We renamed the variable and re-ran the blockade script.

## Reproducing it

```bash
Rscript experiments/m4/sim.R
Rscript experiments/m4/real.R
Rscript experiments/m4/blockade.R
```

`lib.R` defines the ladder. Outputs go in `_out/` (git-ignored).
