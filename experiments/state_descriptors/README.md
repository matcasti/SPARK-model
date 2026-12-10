# Perturbation-response descriptors (STATE theory) computed from M3's states

> **Short answer (2026-11-10).** The four descriptors of the STATE theory can be computed from M3's reconstructed states, with uncertainty. They are trustworthy only in rank and order of magnitude:
> - maximum displacement is attenuated;
> - recovery time is biased by about +30 s after strong perturbations;
> - uncertainty intervals under-cover;
> - repeatability is poor in 10 people.
>
> What they offer is information that static resting HRV does not carry: recovery time is nearly independent of resting heart rate, SDNN and RMSSD. Two lessons are essential for any use:
> - the scale has to come from M3 refitted on the resting beats alone;
> - the time horizon has to be reported with each descriptor.
>
> **Where this went.** This was exploratory when we ran it. On 2026-11-16 we moved it into the pipeline as step 16 (`analysis/validation/16_state_descriptors.R`, writing `results/state_descriptors.rds`). It is reported in the supplement as Figure S12. The production model itself did not change.

Terms (M3, x_p, x_s, λ_P, σ², filtered state, ICC, HMM) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

STATE is a companion theory (Castillo-Aguilar, Mabe-Castro, Núñez-Espinosa; bioRxiv 10.64898/2026.11.02.763675, section 3.3). It describes autonomic responses by how a latent state leaves and returns to its resting region. SPARK reconstructs such a latent state, (x_p, x_s), so the natural question is whether STATE's descriptors can be computed on it, with their uncertainty, and whether the numbers can be trusted.

## What we did

We fixed the specification in `lib.R` before looking at the real data.

**The rest region and the distance:**
- The state is A_t = (x_p, x_s).
- The resting region is a disc around the resting mean, in coordinates scaled by each drive's stationary SD (V_p = λ_P σ², V_s = σ²).
- The distance d_t is the Euclidean norm in those coordinates, smoothed over 5 s.

**The descriptors:**
- **Dmax:** the largest distance during the perturbation.
- **Trec(δ, τ):** the first delay after the perturbation ends at which d stays ≤ δ for τ = 15 s.
- **Preturn(H, τ):** whether Trec ≤ H, with H = 300 s for exercise and 100 s for tilt. It is undefined if the follow-up is shorter than H and there was no return.
- **d_H:** the distance at the horizon H.
- **The threshold δ** = √(−2 ln 0.001) = 3.717, the exact 0.999 quantile of the resting distance for two independent OU drives. This is the model-based version of STATE's rule of calibrating δ on the resting regime.
- **Ptransition(H):** whether, at the horizon, the state sits in a persistent regime other than rest. The regimes come from the uncertainty-aware HMM of `experiments/hmm_states` (K = 1–3 by BIC). The post-perturbation regime is the one occupying the last 30 s before t_end + H. We also report the mean posterior probability of not being at rest.

**Two estimators:**
- **plug-in:** the filtered mean path, with scale and δ from its own resting window. This is the literal rule.
- **draws:** 100 paths sampled from the filter's marginal posterior N(x_t, v_t), with AR(1) errors matching each drive's correlation. This is an approximation, because the joint filtering law is not stored. We report the median and the 90% interval, and Preturn as the share of draws that returned.

**Simulations:** 60 recordings per scenario with known truth (exercise-like, tilt-like). We added a "shift" scenario, where the displacement persists after the perturbation: a true regime change, so the true Preturn is 0.

## What we found

### 1. The scale must come from the resting regime, not from the whole fit

With the stationary variances of an M3 fit to the *whole* recording, the estimated variance was 5.9× (V_p) and 7.1× (V_s) the true one in exercise-like recordings, and 1.7× and 2.1× in tilt-like ones. σ² absorbs the perturbation, so Dmax came out at 0.39 of its true value and Trec 28 s too short.

Taking the scale from the variance of the resting window alone was worse, because the slow drive barely moves in 100 s. Refitting **M3 on the resting beats only**, which is STATE's rule, brought the variance ratio to 1.4–1.8.

With the rest-refit scale, in the simulations:

| | Exercise | Tilt |
|---|---|---|
| Dmax, true / estimated (median) | 17.5 / 14.0 | 5.0 / 4.4 |
| Dmax, Spearman with truth | 0.48 | 0.74 |
| 90% interval covers the true Dmax | 27% | 77% |
| Trec, true / estimated (median, s) | 69 / 96 | 3 / 5 |
| Trec, Spearman with truth | 0.68 | 0.84 |
| Trec, bias (median, s) | +30 | 0 |
| 90% interval covers the true Trec | 68% | 92% |
| Share of rest samples above δ (nominal 0.1%) | 6.7% | 0.09% |

How to read this: in strong perturbations (exercise) the recovery time is overestimated by about 30 s, because the resting scale is underestimated (rest exceeds δ 6.7% of the time instead of 0.1%) and the displacement is attenuated. The intervals cover less than they should. The plug-in estimator was worse still: Trec of 174 s against 69 s true, and 10% of recordings never returned.

### 2. Ptransition in simulations

Horizon H = 300 s for exercise and shift, 120 s for tilt; 60 recordings per scenario.

| Scenario | True state at the horizon | Regimes found (K ≥ 2) | Ptransition (share of recordings) | Preturn, draws | Preturn, plug-in |
|---|---|---|---|---|---|
| exercise (recovers) | returned in 100% | 100% | **0.00** | 0.99 | 0.85 |
| tilt (recovers) | returned in 100% | 93% | **0.12** | 0.99 | 0.68 |
| shift (persistent displacement) | not returned in 100% | 100% | **1.00** | 0.00 | 0.00 |

Ptransition separates a persistent shift from a recovery. It raises no false alarms after exercise, and 12% after tilt, from the HMM's occasional extra regime. The draws-based Preturn agrees. The plug-in Preturn is biased downward in recordings that recover.

### 3. Real recordings

Scale and time constants come from M3 refitted on the resting beats (`real.R`).

**Exercise, 263 recordings.** Median rest 342 s and median follow-up after exercise 407 s; 255 recordings have at least 300 s of follow-up.
- **Descriptors:**
  - Dmax: 18 [10, 34] stationary SDs (median [10th, 90th percentile]).
  - Trec: 173 s [80, 311].
  - Share of draws returned within 300 s: median 0.93 [0.17, 1.00], so recordings differ widely. The plug-in estimate returned in 56% of 260.
  - Rest exceeded δ 13% of the time; the simulations say this inflates Trec.
- **Sensitivity:**
  - Trec (plug-in) barely moves with the δ quantile (0.99 vs 0.999) or the dwell time (5–30 s): 199–215 s.
  - Preturn depends almost entirely on H: 0.10 at 120 s, 0.56 at 300 s, 0.89 at 600 s. **H must be reported with the descriptor**, as STATE says.
- **Agreement with the pipeline's recovery times (frac90):** Spearman 0.72 (x_p) and 0.63 (x_s). Consistent, but not the same quantity.
- **Redundancy with resting HRV** (descriptive; there is no outcome):
  - Trec is nearly independent of resting heart rate, SDNN and RMSSD (R² of the ranks 0.07 for draws, 0.03 for plug-in).
  - Dmax is not independent (R² 0.35 / 0.28). Most of that comes from the resting SDs: larger baseline variability means a smaller distance in scaled units.

**PRCP, 60 tilts and stand-ups in 10 people** (H = 100 s).
- **Descriptors:** Dmax is about 7.3 for all three kinds of maneuver. Trec is 3, 24 and 30 s for slow tilt, rapid tilt and stand-up. The draws say every maneuver returns; the plug-in says 70%.
- **Repeatability:** ICC(1) across the two repeats of each kind, 10 people, so imprecise. Values are slow tilt / rapid tilt / stand-up:

  | Descriptor | Draws | Plug-in |
  |---|---|---|
  | Dmax | 0.00 / 0.81 / 0.04 | 0.38 / 0.76 / 0.63 |
  | Trec | 0.43 / 0.55 / −0.45 | – |
  | Dmax, kind removed | 0.13 | 0.55 |
  | Trec, kind removed | 0.42 | – |

**Ptransition, real data.**
- **Exercise:**
  - BIC chose three regimes (rest, exercise, recovery-like) in 261 of 263 recordings, and two in 2.
  - Ptransition at H = 300 s was **0.31** among the 255 recordings with enough follow-up (mean posterior probability 0.31).
  - It agreed with the distance-based return (more than half of draws returned) in 195 of 255 recordings (76%; Cohen's κ about 0.41). Of the 80 flagged as transitions, 40 had returned by the distance criterion: the slow drive can sit in a recovery-like regime while the distance is already within δ, or the reverse.
- **PRCP:** transitions in 15% (slow tilt), 10% (rapid tilt) and 15% (stand-up). This matches the 12% false-alarm rate of the tilt simulations: no evidence of a persistent shift within 100 s of the end of a tilt.

## What this does and does not show

- **Supported:**
  - the descriptors can be computed on the same states, with uncertainty;
  - Trec carries something that static resting HRV does not;
  - the dependence on H, δ and τ is large and must be stated.
- **Not supported:**
  - Dmax in absolute terms, because it is attenuated;
  - a precise Trec: the interval under-covers, and the bias is +30 s after strong perturbations;
  - repeatability: ICC 0.0–0.8 depending on kind and descriptor, in only 10 people.
- **Ptransition:**
  - In simulations it separates a persistent shift from a recovery.
  - In real exercise 31% of recordings sit in a non-rest regime at 300 s, which agrees only moderately with the distance criterion.
  - The HMM almost always gives recovery its own regime, so a "transition" means "a regime other than rest", not necessarily a pathological state.
- **Open:**
  - an HMM threshold calibrated per recording length;
  - posterior draws from the smoother with the joint covariance;
  - a protocol with repeated exercise tests;
  - outcome data.

## Reproducing it

```bash
Rscript experiments/state_descriptors/sim.R test   # unit checks of the descriptor code
Rscript experiments/state_descriptors/sim.R        # simulations, about 5 min
Rscript experiments/state_descriptors/real.R       # about 3 min; needs results/exercise.rds, results/prcp.rds and the fit_*.rds files
```
