# Can a hidden Markov model fitted to M3's states detect regime changes?

> **Short answer (2026-11-10).** Yes, provided the HMM respects the uncertainty of the estimated states.
> - **At rest:** our uncertainty-aware version finds no regimes in any resting recording (0 of 40).
> - **Perturbations:** it separates tilt periods (AUC 0.88) and splits exercise recordings into rest, exercise and recovery (95%).
> - **The naive version:** a standard Gaussian HMM finds regimes in every resting recording.
>
> The price is a delay of 13–22 s in dating onsets. The method is retrospective and descriptive. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, x_p, x_s, filtered state, AUC, BIC) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

Physiological perturbations (standing up, tilting, exercising) are often described as switches between regimes. We wanted to know whether such regimes can be found in a principled way *after* fitting M3, leaving the production model untouched. A detector of this kind must not invent regimes at rest.

This differs from `experiments/regimes`, where the regimes are built into the filter and M3 is refitted.

## What we did

- **Stage 1:** production M3, with filtered states x_p and x_s and their estimation variances v_t, averaged on a 5-s grid.
- **Stage 2:** a K-regime hidden Markov model, fitted by EM with a "sticky" prior that favours staying in a regime, then forward–backward and Viterbi decoding. Two versions of the emission model:
  - **aware:** y_t | regime k ~ N(μ_k, V + v_t) for each drive. V is the stationary variance of the drive implied by the M3 fit (λ_P σ² or σ²). Only the regime means are free, and a state the filter knows poorly carries little weight.
  - **naive:** a free variance per regime, ignoring the estimation uncertainty (a standard Gaussian HMM).
- **Detection.**
  - **Statistic:** LR = 2 (log L for K = 2 − log L for K = 1).
  - **Threshold:** the 95th percentile of LR under the null, from 100 stationary M3 simulations with no regimes. It came out at **72 (aware) and 199 (naive)**; the null medians were 8.5 and 119.
  - **Number of regimes:** chosen by BIC among K = 1, 2, 3.
  - **Baseline regime:** the one occupying the first 75 s.
- **Approximations we accept:**
  - 5-s bins are treated as independent given the regime; the slow drive is strongly autocorrelated, which is why the null threshold is high.
  - We use only the diagonal uncertainty.
  - M3 shrinks the states toward zero, so regime shifts are underestimated.

## What we found

**Simulations with known events** (60 recordings each; the generator of the M3O comparison):

| Scenario | Version | Detected | Onset within 30 s | Onset error (median) | End error | Shift x_p / x_s, estimated / true | BIC picks K = 2 |
|---|---|---|---|---|---|---|---|
| exercise | **aware** | 100% | 100% | +12.8 s | +35 s | 1.07 / 0.60 | 0% (K = 3: rest, exercise, recovery) |
| exercise | naive | 100% | 100% | +5.7 s | +124 s | 0.59 / 0.54 | 0% |
| tilt | **aware** | 67% | 50% | +20 s | +57 s | 0.39 / 1.08 | **100%** |
| tilt | naive | 62% | 58% | +14 s | +75 s | 0.34 / 1.00 | 7% |

The aware version is slower to call an onset, because the states themselves respond with their own time constants. It returns to baseline more accurately and picks the right number of regimes. The naive version chatters: it chooses K = 3 in 84% of the null recordings.

**Real data** (313 recordings; `real.R`; example in `_out/hmm_examples.png`):

| | Aware | Naive |
|---|---|---|
| **Fantasia, rest (40):** recordings above the null threshold | **0%** | 10% |
| BIC chooses 2 or more regimes | 12% | 100% |
| Transitions per hour | 6 | 30 |
| **PRCP (10):** above the threshold | 100% | 100% |
| AUC of "left the baseline regime" against tilt angle > 20° (K = 2) | **0.88** | 0.82 |
| Tilt onsets with a transition within 30 s | 48% | 72% |
| **Exercise (263):** above the threshold | 100% | 100% |
| BIC chooses K = 3 | 95% | 100% |
| Onset within 30 s of the heart-rate detector | 62% (median +22 s) | 68% (+6.5 s) |
| A second transition within 60 s of the end of exercise | **57%** | 34% |

## What this does and does not show

1. **It shows** that respecting the estimation uncertainty and the model's own variance is what makes regime detection usable. Without it, every resting recording appears to contain regimes.
2. **It shows** that the detected regimes follow the protocol: tilt periods, and rest / exercise / recovery, with recovery returning to the resting regime. Onset hit rates are moderate (48% of tilt onsets, 62% of exercise onsets within 30 s). They are about double those of the in-filter regimes of `experiments/regimes` (21% of PRCP onsets), at a fraction of the computing cost.
3. **It does not test** the regimes against an independent event. The exercise onsets come from a detector on the same RR series. The method dates changes in reconstructed states; it does not prove that the changes are physiological switches.
4. **Not done:**
   - a threshold calibrated per recording length;
   - group-specific baselines;
   - covariance between the drives;
   - smoothed instead of filtered states;
   - regime summaries (duration, size) as indices;
   - a comparison with a change-point detector run on the RR itself.

## Reproducing it

```bash
Rscript experiments/hmm_states/sim.R      # null threshold and simulations with events
Rscript experiments/hmm_states/real.R     # real recordings
Rscript experiments/hmm_states/figure.R   # example figure
```
