# Does M4 beat M3 in the three datasets of the paper?

> **Short answer.** Yes, in the three, by the rule fixed before running PRCP and Fantasia. On real recordings M4 scores 74–75 points against M3's 50, and predicts unseen beats better in 95–100% of the recordings. The advantage that these recordings can show is one of prediction and calibration: their true states are unknown. It has a cost in the three: the time constants are less repeatable. M4's τ_p is also 11–29% longer, so its values cannot be compared with M3's.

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

Run on 2026-12-26. No recording failed (440 simulated, 10 PRCP, 40 Fantasia, 143 exercise).

| | PRCP | Fantasia | Exercise |
|---|---|---|---|
| Recordings | 10 | 40 | 143 |
| **Real part, points of M4** (M3 = 50) [95% interval] | **74.6** [65.4–80.4] | **74.1** [68.3–79.3] | **75.4** [74.2–76.6] |
| Total, points of M4 [95% interval] | 69.6 [66.3–71.8] | 69.4 [67.3–71.3] | 70.1 [69.6–70.5] |
| **Recordings whose unseen beats M4 predicts better** | **10 of 10** | **39 of 40** | **136 of 143** |
| Median gain, nats per beat | 0.053 | 0.065 | 0.083 |
| **By the rule, M4 is better** | **yes** | **yes** | **yes** |

| Real recordings, M3 → M4 | PRCP | Fantasia | Exercise |
|---|---|---|---|
| Prediction of unseen beats (mean, nats per beat) | 2.09 → 2.17 | 2.12 → 2.21 | 2.60 → 2.81 |
| Recordings that pass Kolmogorov–Smirnov | 20% → 100% | 60% → 100% | 13% → 67% |
| Residual correlations out of limits, of 40 | 14.1 → 14.2 | 6.8 → 4.6 | 14.2 → 12.5 |
| Repeatability of τ (ICC between the first and the last 70%, mean of τ_p and τ_s) | 0.96 → 0.94 | 0.87 → 0.78 | 0.67 → 0.60 |
| Log change of the states with artifacts (lower is better) | −1.22 → −1.22 | −1.45 → −1.43 | −0.59 → −0.61 |
| Time per recording (ms) | 2,380 → 72 | 305 → 13 | 396 → 32 |
| Recordings in which the oscillator opens | 100% | 90% | 75% |
| τ_p, M4 / M3 (median) | 1.29 | 1.17 | 1.11 |
| τ_s, M4 / M3 (median) | 1.01 | 1.00 | 1.02 |
| Variation of x_p, M4 / M3 (median) | 1.04 | 1.04 | 1.03 |
| Variation of x_s, M4 / M3 (median) | 0.96 | 0.96 | 0.98 |

- **The advantage travels.** PRCP and Fantasia had no part in building M4, and the real part is about the same in the three.
- **M4 hardly flattens x_s:** its variation falls 2–4% in the median recording.
- **A longer τ_p is expected.** In simulated recordings with breathing, M3's τ_p is wrong by 0.76 in ln units and M4's by 0.13 ([`variants`](../variants/README.md)). In real recordings the true value is unknown.

## What this does and does not show

- **It does not show that M4 separates the two drives better in real recordings.** Its better states (8.4 points of 10 for x_p and 7.5 for x_s, against M3's 5) come from the simulated part.
- **Calibration is partly by construction.** M4 corrects each prediction with the errors of the previous beats, which is meant to pass this test.
- **PRCP has 10 recordings,** hence its wide interval.
- **The rubric was written after seeing results in `candidates`.** It was fixed before these runs, but its weights are a judgement.
- **It does not test the paper's own findings, or the pharmacological blockade.** That is the subject of [`m4_adoption`](../m4_adoption/README.md).

## Reproducing it

```bash
Rscript experiments/three_datasets/run.R                 # the three datasets, if they are in data/
Rscript experiments/three_datasets/run.R exercise        # only one
```

The three datasets take 5.5 min on 7 cores. Finished parts are kept in `_out/` and not repeated.
