# Does M4 beat M3 in the three datasets of the paper?

> **Short answer.** Yes, on this rubric. M4 gets 69.6 points in PRCP, 69.4 in Fantasia and 70.1 in exercise, against 50 for M3, and it meets in all three the rule that we wrote before running PRCP and Fantasia. The advantage in real recordings is in prediction and calibration. The price is that its time constants are less repeatable, and τ_p comes out 11 to 29% longer.

**M3** is production. **M4** is *combined*, the best model of [`variants`](../variants/README.md), in its fast version ([`fast`](../fast/README.md)): M3, plus a respiratory oscillator that is used only when it is needed, plus predictions whose noise adapts. It has nothing to do with the folder `m4`, an earlier series of models. Other terms are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

M4 was built and chosen on exercise recordings. PRCP (changes of posture) and Fantasia (rest, young and older people) had no part in it, so they show whether its advantage travels.

## What we do

The rubric is that of [`candidates`](../candidates/README.md), unchanged: 17 items, 100 points, and production has 50 by construction.

| Part | Points | Recordings |
|---|---|---|
| Real | 40 | exercise: the 143 not used to develop M4. PRCP: all, whole. Fantasia: all, the 600 s window of the paper |
| Simulated | 55 | the 440 of the confirmation of `variants`. They have known states, and are the same for the three datasets |
| Parameters and time | 5 | |

- **One item is missing outside exercise.** "Vagal tone falls and sympathetic rises in exercise" (5 points) cannot be measured in PRCP or Fantasia. There the other 95 points are scaled to 100.
- **The real part is also given on its own**, because the simulated part cannot tell the datasets apart.
- **Uncertainty:** 95% interval from 2,000 resamples of the recordings.

**How we decide** (written before running PRCP and Fantasia). M4 is better in a dataset if the interval of its real part is above 50 *and* it predicts unseen beats better in most recordings. If the interval contains 50, that dataset does not decide.

Two things are reported that the rubric does not measure: how much each state varies in M4 relative to M3 (M4 can flatten x_s), and the change in τ.

## What we found

| | PRCP | Fantasia | Exercise |
|---|---|---|---|
| Recordings | 10 | 40 | 143 |
| **Total of M4** (M3 = 50) | **69.6** [66.3, 71.8] | **69.4** [67.3, 71.3] | **70.1** [69.6, 70.5] |
| **Real part of M4** (M3 = 50) | **74.6** [65.4, 80.4] | **74.1** [68.3, 79.3] | **75.4** [74.2, 76.6] |
| Recordings where M4 predicts better | 10 of 10 | 39 of 40 | 136 of 143 |
| **By the rule** | M4 | M4 | M4 |

Item by item, in the real recordings (M3 → M4):

| | PRCP | Fantasia | Exercise |
|---|---|---|---|
| Prediction of unseen beats (nats per beat) | 2.09 → 2.17 | 2.12 → 2.21 | 2.60 → 2.81 |
| Recordings with calibrated predictions | 20% → 100% | 60% → 100% | 13% → 67% |
| Partial autocorrelations out of their limits, of 40 | 14.1 → 14.2 | 6.8 → 4.6 | 14.2 → 12.5 |
| Log change of the states with artifacts (lower is better) | -1.22 → -1.22 | -1.45 → -1.43 | -0.59 → -0.61 |
| **Repeatability of τ** (ICC) | 0.96 → 0.94 | 0.87 → 0.78 | 0.67 → 0.60 |
| Expected response to exercise | | | 99% → 99% |
| Time per recording (ms) | 2,380 → 72 | 305 → 13 | 396 → 32 |

Not in the rubric (median of M4 / M3):

| | PRCP | Fantasia | Exercise |
|---|---|---|---|
| SD of x_p | 1.04 | 1.04 | 1.03 |
| SD of x_s | 0.96 | 0.96 | 0.98 |
| τ_p | 1.29 | 1.17 | 1.11 |
| τ_s | 1.01 | 1.00 | 1.02 |
| Recordings that use the oscillator | 100% | 90% | 75% |

## What this does and does not show

- **The gain in prediction and calibration travels.** M4 was not developed with PRCP or Fantasia, and it also gains there, although less in prediction: 0.08 nats per beat on average, against 0.21 in exercise.
- **It does not show that the states are better in real recordings.** Their true values are not known. That M4 recovers them better is seen only in simulations, which are the same in the three columns.
- **The time constants of M4 cannot be mixed with those of M3.** τ_p is longer, and its values are not comparable with those of the paper. In simulations M4 estimates τ_p better, so part of the change may be a correction, but it is also less repeatable.
- **x_s varies almost as much as in M3 over a whole recording.** This does not measure its response to a tilt.
- **The rubric was written after seeing the candidates** (post hoc), and its weights are ours. PRCP has only 10 recordings, so its interval is the widest.
- **The pharmacological blockade is not here.**
- **The anchor agrees with the `biwavelet` package.** This run used the package; an earlier run of simulations and exercise with a replacement gave the same measured values, to 0.02, apart from the times.
- **The engine and the paper were not changed.**

## Reproducing it

```bash
Rscript experiments/three_datasets/run.R                 # the three datasets, if they are in data/
Rscript experiments/three_datasets/run.R exercise        # only one
```

All of it takes 5 min on 7 cores. Finished parts are kept in `_out/` and not repeated.
