# Can the winner of `candidates` score higher?

> **Short answer.** Yes, a little. Three changes together (*combined*) raise the winner from 66.7 to **69.4** points of 100 on recordings that played no part in choosing them (difference +2.7; 95% interval +1.8 to +3.6; production 50). It also runs 12 times faster (0.2 s instead of 2.4 s). About 60% of the gain is better calibrated predictions, which leave the parameters and the states as they are; the rest is more accurate states and speed. Repeatability does not improve: the ICC of τ is still below that of production. Ten further adjustments stayed within half a point, so this model seems close to its ceiling on this rubric.

Terms (M3, MAP, x_p, x_s, τ_p, τ_s, held-out score, ICC) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

In [`candidates`](../candidates/README.md), the best of eleven models was M3 with a respiratory oscillator that opens only when needed and an adaptive noise scale. It lost points in four places: calibration, the states during exercise, repeatability and time. Here we change one piece at a time to recover them.

Tuning a model to a rubric can reward the rubric and not the model. So we chose the variant with some recordings and scored it with others.

## What we did

| Variant | What changes from the winner |
|---|---|
| **memory 10** | half-life of the adaptive scale: 10 beats instead of 25 |
| **vagal scale** | the scale acts on the vagal drive only |
| **plain states** | the scale acts on the fit and the predictions, not on the states |
| **plain fit and states** | the scale acts on the predictions only |
| **fine frequency** | respiratory frequency from a grid every 0.01 Hz (0.12–0.45 Hz), screened with one evaluation per point, instead of one fit for each of six frequencies |
| **fixed damping** | damping of the oscillator fixed at 0.2 s⁻¹: one parameter less |
| **no gate** | the oscillator is always open |
| **averaged choices** | average over the frequencies and over open or closed, instead of choosing; scale in the predictions only |
| **heavy tails** | Student-t predictions with 7 degrees of freedom |
| **recalibrated** | each prediction is corrected with the histogram of the errors of the previous beats |
| **combined** | fine frequency + plain fit and states + recalibrated |
| **combined, 6 parameters** | the same with fixed damping |

**How recalibration works.** For each beat we know which quantile of its prediction it fell in. If predictions are calibrated, those quantiles are uniform. We keep their histogram (10 bins, each starting with 20 beats) and use it to correct the next prediction. It uses past beats only.

**Data**

| | Simulated (11 situations) | Real (exercise) |
|---|---|---|
| **Development** | 20 recordings of each | 60 |
| **Confirmation** | 40 of each, new | 143, not used in `candidates` |

*Memory 10*, *vagal scale* and *fixed damping* were slow and no better in development, so they were not run again.

## How we decided

The rubric is the one in `candidates`, unchanged (`candidates/rubric.R`): 17 items, 100 points, production 50 by construction. After development and before running the confirmation, we chose *combined* and set one rule: it is confirmed if it beats the winner there, with a 95% bootstrap interval of the difference above zero.

The variants themselves, including *combined*, were designed after exploring the 60 real development recordings.

## What we found

### Totals

| | Development | **Confirmation** | Over the winner (95% interval) | Seconds |
|---|---|---|---|---|
| **combined** | 67.3 | **69.4** | +2.7 (+1.8 to +3.6) | 0.2 |
| recalibrated | 66.3 | **68.5** | +1.8 (+1.4 to +2.2) | 2.4 |
| combined, 6 parameters | 66.6 | **68.2** | +1.5 (+0.6 to +2.5) | 0.2 |
| plain states | 64.8 | **67.6** | +0.9 (+0.7 to +1.1) | 2.4 |
| fine frequency | 64.6 | **67.2** | +0.5 (+0.1 to +0.9) | 1.2 |
| averaged choices | 64.9 | **66.8** | +0.1 (−0.8 to +1.0) | 0.9 |
| plain fit and states | 64.9 | **66.7** | +0.0 (−0.8 to +0.9) | 0.9 |
| winner of `candidates` | 63.9 | **66.7** | | 2.4 |
| no gate | 63.7 | **66.6** | −0.1 (−0.4 to +0.2) | 2.4 |
| heavy tails | 63.8 | **65.9** | −0.7 (−1.1 to −0.3) | 2.4 |
| vagal scale | 64.0 | | | 2.3 |
| memory 10 | 63.8 | | | 2.3 |
| fixed damping | 63.5 | | | 1.8 |
| production | 50.0 | **50.0** | −16.7 (−18.4 to −15.2) | 0.06 |

*Combined* passes the rule. It is first in 98% of the resampled confirmation sets, and in every draw when the weights move at random by up to 50%. If the two calibration items are removed, it still leads the winner, 67.8 to 66.5.

### Where the points come from (confirmation)

| | Fit | States | Time constants | Robustness | Repeatability | Physiology | Simplicity |
|---|---|---|---|---|---|---|---|
| **combined** | 23.4 | 18.2 | 10.7 | 9.6 | 3.3 | 2.5 | 1.7 |
| winner | 21.8 | 17.5 | 10.7 | 9.1 | 3.8 | 2.5 | 1.2 |
| production | 12.5 | 12.5 | 7.5 | 7.5 | 5.0 | 2.5 | 2.5 |

| | production | winner | combined |
|---|---|---|---|
| Recordings that pass Kolmogorov–Smirnov | 13% | 27% | **68%** |
| Unseen real beats: gain per beat, mean / median | 0 | +0.217 / +0.073 | +0.206 / +0.083 nats |
| Real recordings predicted better than production | | 85% | **95%** |
| Residual correlations out of limits, of 40 | 14.2 | **12.0** | 12.5 |
| Error of x_p / x_s, mean of 11 situations | 0 | −13% / −11% | **−16% / −12%** |
| Error of x_p / x_s in simulated exercise | 0 | +9% / +9% | **0 / 0** |
| Mean error of ln τ_p with breathing | 0.76 | 0.13 | 0.13 |
| ICC of ln τ, real recordings (mean of τ_p and τ_s) | **0.67** | 0.62 | 0.60 |
| ICC of ln τ, two halves of a simulated recording | **0.40** | 0.33 | 0.31 |

- **The adaptive scale belongs in the predictions.** It improves them, but it harms the states during exercise. Leaving the fit and the states out of it removes that cost, and unseen beats lose 0.03 of the 0.22 nats gained.
- **The shape of the errors can be learned.** The errors of real recordings are skewed, and differently in each one. Fixed heavy tails do not capture that; the histogram does.
- **A fine frequency improves x_p** where breathing does not fall on the six frequencies of the grid: −47% instead of −39% in physiological rest.
- **Smaller changes add nothing.** After development we also tried ten versions of *combined*: other bins and prior weights, a shorter memory, the scale on the vagal drive only, a refit with the scale, averaging and refining the frequency, and another fixed damping. They scored 65.7–67.8, against 67.3. We kept the version already defined.

## What this does and does not show

- **The gain holds on new recordings, not in a new population.** The 143 real recordings come from the same cohort and protocol, and earlier experiments (`m3plus`, `m4`) had used the cohort. Fantasia is still the test that matters. *Later:* *combined* was run on PRCP and Fantasia in [`three_datasets`](../three_datasets/README.md), where it is called M4, and the gain held.
- **The advantage over production is confirmed too.** The winner had been chosen post hoc in `candidates`. On new recordings and with the rubric fixed it scores 66.7, against 50.
- **Development and confirmation totals are not comparable with each other**: they come from different recordings. The differences within each set are.
- **Recalibration repairs the predictions, not the mechanism.** The model still leaves correlation between errors, and it does not know why its errors are skewed. For whoever only uses τ and the states, it changes nothing.
- **Predictions and states use the noise differently.** Both come from the same fitted parameters, but the adaptive scale enters only the predictions. This has to be said if the model is reported.
- **Coverage is still short.** The 95% intervals of the states are no better than in production.
- **τ is less repeatable than in production**, as in every model with the oscillator. If τ_p is used as an individual trait, that matters more than its 5 points here.
- **Parameters are counted as in `candidates`**: the frequency, chosen from a grid, is not one of the seven.

**What adoption would mean:** the same as in `candidates`, a new observation block and refitting every table and figure. For the paper as it stands, nothing changes. If the model is taken to Fantasia, *combined* is the version to take.

## Reproducing it

```bash
Rscript experiments/variants/run.R development sim     # 15 min on 3 cores
Rscript experiments/variants/run.R development real    # 22 min
Rscript experiments/variants/run.R confirmation sim    # 15 min
Rscript experiments/variants/run.R confirmation real   # 30 min
Rscript experiments/variants/score.R confirmation      # 15 s: the tables above (or `development`)
```
