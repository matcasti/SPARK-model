# An alternative formulation: two OU drives in ln(RR) with an exact per-beat filter

> **Short answer (2026-11-09/10).** We implemented an alternative formulation from an internal specification: two Ornstein–Uhlenbeck drives acting on ln(RR) instead of on the rate, an exact per-beat Kalman filter, and a hook for blockade data. We compared six variants of it against M3 with a rule written before the comparison.
> - **The exact core passes every check,** but the specification as written fails our exercise scenario. Its fast drive cannot hold a plateau, so the slow drive absorbs the whole response.
> - **With M3's priors and anchor,** the alternative reproduces M3's states almost exactly (correlation 0.99–1.00), with no gain and with worse interval calibration and τ_p reliability.
>
> M3 stays. The alternative's one real asset is a capability rather than an accuracy gain: a level in ln(RR) units and a hook for blockade data. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (OU process, M3, τ_p, τ_s, λ_P, anchor, coverage, KS, PACF, ICC, AUC) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we did this

A specification circulated within the team proposed a different formulation, with these elements:
- two OU drives in ln(RR);
- the timing error fixed at 1 ms;
- a slow prior of 60–100 s for τ_s;
- a planned "blockade layer" that would let pharmacological data calibrate the drives in absolute units.

Before considering it, we needed to know whether it is better than M3 or only different.

## How the specification compares with this repository's engine

The specification describes a baseline engine that is not `engine/model_engine.R`. The differences we found:

| Item | Specification | This repository |
|---|---|---|
| Prior on τ_s | 60–100 s | log-normal 100–300 s (`spark_priors`, not overridden in `config.R`) |
| Noise | scale depending on x_p, with a low-pass filter and a Lomax prior | not here; rate-dependent noise was tried in `experiments/m3plus` and not supported |
| Optimiser | BFGS from one start | BFGS from three starts (since 2026-11-04) |
| Observation, λ_P, profiling | phase-domain threshold observation; λ_P fixed from the Morlet wavelet; σ² and ν0 profiled by GLS; MAP by BFGS | the same |

Exercise records 133 (1192 beats) and 008 (1881 beats), named in the specification, exist in `data/tmst`. The specification's reference value for record 133 (τ_s near 68.6 s) cannot come from this repository's defaults; we did not check it by running.

## Step 1: the exact core (14 checks, all pass)

`lib.R`: OU transition, observation noise, a double scalar Kalman filter with the level c profiled, RTS smoother, priors, posterior, fitting, innovations. The observation row h = (1 − b_p, −(1 − b_s)) is an argument, so a blockade layer would need no new filter.

The checks (`test_core.R`):

| Check | Agreement |
|---|---|
| Transition over two consecutive intervals against one merged step | 10⁻¹⁹ |
| Filter likelihood against the dense multivariate normal (N = 200) | 10⁻¹² |
| Profiled level against numerical optimisation | 2 × 10⁻⁹ |
| Covariance positive definite | every beat |
| Smoother variance never above the filtered one; last point identical | holds |
| Skipping a beat's update against merging its interval | 10⁻¹⁷ |
| Smoother mean and variance against the dense Gaussian posterior | 10⁻¹⁵ |

A fit takes 0.4 s (10 min of RR) to 2 s (exercise, 940 beats) in pure R.

## Step 2: recovery with known truth

**Generator G1:** σ_t = 1 ms, τ_p 4.5 s, τ_s 75 s, V_p = V_s = 0.00125, c = ln 0.85. The table gives the median [10th, 90th percentile] of estimate / truth. The bands are the specification's proposals.

**E1, stationary:**

| | 10 min (100 records) | 30 min (60 records) | Proposed band |
|---|---|---|---|
| τ_p | 0.96 [0.84, 1.10] | 0.97 [0.83, 1.09] | 0.67–1.5 |
| τ_s | 1.03 [1.01, 1.04] | 1.02 [0.99, 1.06] | 0.67–1.5 |
| V_p | 0.99 [0.84, 1.17] | 0.97 [0.87, 1.13] | 0.75–1.33 |
| V_s | **0.73** [0.19, 1.62] | 0.86 [0.48, 1.29] | 0.75–1.33 |
| 95% coverage x_p / x_s | 0.92 / **0.83** | 0.93 / 0.90 | 0.90–0.98 |

- **Innovations pass:** mean 0.01, variance 1.00, Ljung–Box p > 0.05 in 96%.
- **V_s is poorly determined at 10 min.** τ_s = 75 s gives only about four slow cycles. This is an information limit that shrinks with record length, not a bug.

**E2, exercise:** 300 s rest, 120 s exercise with a fast vagal step to −0.25 and a linear sympathetic ramp to +0.30, then 300 s recovery; 60 records per variant. The table gives the change from rest to the end of exercise, estimated / true (true: x_p −0.25, x_s +0.29). The step's time constants (5, 20, 50 s) were our own choice for the specification's "fast step and slow ramp".

| Variant | x_p change | x_s change | V_p | V_s | Coverage x_p / x_s |
|---|---|---|---|---|---|
| **Specification as written** (strict τ priors, V free) | **0.03** | **1.84** | 0.36 | 11.7 | 0.57 / 0.10 |
| wide τ_p prior (3–60 s), V free | unstable | unstable | 13 | 0.015 | 0.05 / 0.09 |
| strict τ, V_p/V_s fixed at truth | 0.74 | 1.22 | 2.4 | 2.4 | 0.69 / 0.53 |
| **wide τ_p, V_p/V_s fixed at truth** | 1.09 | 0.92 | 6.8 | 6.8 | 0.94 / 1.00 |
| wide τ_p, ratio 3× too high | 1.61 | 0.45 | 10.5 | 3.5 | 0.97 / 0.86 |
| wide τ_p, ratio 3× too low | 0.53 | 1.41 | 3.2 | 9.7 | 0.77 / 0.87 |

**What step 2 says:**
1. **The specification as written fails the exercise scenario.** The vagal plateau is lost (3% of the true change), and the slow drive absorbs the whole net change (1.84×). V_s is inflated 12×, and V_p falls to 0.36×.
   - **Mechanism:** a zero-mean OU with τ_p of 3–6 s returns to zero within seconds and cannot hold a plateau. ln(RR) fixes the sum of the two changes but not the split.
2. **Only a wide τ_p together with an accurate ratio recovers the split.** Widening τ_p alone swaps the branches; fixing the ratio alone leaves the plateau biased.
3. **The split then follows the ratio.** A 3× error in V_p/V_s moves the vagal change to 1.6× or 0.5× of the truth. The production anchor misses λ_P by a median factor of about 3 in simulation (`experiments/softanchor`), so the same dependence is expected on real data.

## Comparison against M3 (2026-11-09; scripts in `compare/`)

**Variants:**

| | Candidate | Priors on τ | V_p / V_s |
|---|---|---|---|
| **M3** | production | τ_p 3–6, τ_s 100–300 s | production wavelet anchor |
| F1 | specification + anchor | 3–6 / 60–100 s | anchor |
| F2 | specification, V free | 3–6 / 60–100 s | free |
| F3 | "effector" time scales | 0.5–2 / 10–20 s | anchor |
| F4 | wide τ_p (our addition, from the exercise result) | 3–60 / 60–100 s | anchor |
| F5 | M3's priors with the candidate's observation model (isolates the observation layer) | 3–6 / 100–300 s | anchor |

**Units.** Production states are in Hz and the candidate's in ln(RR). The candidate was converted with x_Hz = exp(−c) x (first order), and M3 to ln(RR) with 1/ν0. All scores are unit-free: RMSE over the SD of the truth, correlation, and 95% coverage.

**Variances.** The candidate's variances include the uncertainty of the profiled level, as M3's do for ν0. A first run without it under-covered; that was our omission, not the specification's.

**Decision rule** (written before we looked at any scenario other than `stationary`, or at the real data). The burden of proof is on the candidate: M3 stays unless a variant is non-inferior to M3 on everything below *and* clearly better on something that matters.

*Simulation* (filtered states, every scenario of both generators):
- **S1 point accuracy:** mean standardised RMSE not above M3's by more than 10% (relative), and correlation not lower by more than 0.03, in both states.
- **S2 calibration:** 95% coverage within 0.90–0.98, or not lower than M3's by more than 0.03.
- **S3 exercise and tilt:** each state's change from rest to the end of the event, estimated / true, within 0.67–1.5; the vagal drive reaches half its change first as often as in the truth.
- **S4 time constants:** median |ln error| of τ_p and τ_s not above M3's by more than 0.1.

*Real data* (313 recordings):
- **R1 admissibility:** convergence 100%; share of τ_p and τ_s inside the production prior ranges not lower than M3's by more than 10 points.
- **R2 diagnostics:** KS pass and PACF violations (lags 1–20) not worse than M3's.
- **R3 structure:** vagal-first ordering in exercise in at least as many recordings as M3, minus 5 points; PRCP expected signs not lower than M3's, minus 5 points.
- **R4 reliability:** Fantasia test–retest ICC of SD_p, SD_s and τ_p not lower than M3's by more than 0.05; young vs older AUC of SD_p not lower by more than 0.03.
- **R5 agreement:** correlation with M3's states, descriptive only. A variant that disagrees with M3 must be better on S1–S4, not merely different.

**Simulation results** (6 scenario groups, 30–120 series each). Failing cells by criterion:

| | S1 accuracy | S2 calibration | S3 exercise/tilt | S4 time constants | Total |
|---|---|---|---|---|---|
| F1 specification + anchor | 0 | 5 | 0 | 4 | 9 |
| F2 specification, V free | 3 | 6 | 3 | 4 | 16 |
| F3 effector | 5 | 6 | 3 | 4 | 18 |
| F4 wide τ_p | 1 | 1 | 1 | 5 | 8 |
| **F5 M3 priors, candidate observation** | **0** | 5 | **0** | 1 | **6** |

**Real-data results** (313 recordings; Fantasia reliability on 40; "ok" means the rule is met):

| | F1 | F2 | F3 | F4 | F5 | M3 |
|---|---|---|---|---|---|---|
| R1 converged | 100% | 100% | 100% | 100% | 100% | 100% |
| R1 τ_s inside the production prior | 17% (own prior 60–100 s) | 19% | 1% | 7% | 93% | 99% |
| R2 KS pass / PACF violations | 21% / 9.7 ok | 28% / 7.5 ok | 23% / 9.6 ok | 26% / 8.2 ok | 20% / 9.6 ok | 22% / 9.3 |
| R3 exercise: vagal reaches half first | 100% ok | 99% ok | **47%** | **69%** | 98% ok | 99% |
| R3 PRCP: both expected signs | 98% ok | 98% ok | 100% ok | 98% ok | 98% ok | 98% |
| R4 ICC SD_p / SD_s | .95 / .92 ok | **.44 / .01** | .95 / .92 ok | .94 / .89 ok | .95 / .91 ok | .95 / .90 |
| R4 ICC τ_p | **.75** | **.81** | **.73** | **.74** | **.75** | .88 |
| R4 AUC young vs older, SD_p | .97 ok | .97 ok | .97 ok | .94 ok | .96 ok | .93 |
| R5 correlation with M3 (x_p / x_s) | .98 / .99 | .63 / .94 | .91 / .94 | .93 / .96 | .99 / 1.00 | — |

**Exercise cohort**, change from rest to the end of exercise in rest SDs (median, x_p / x_s), and time to half (s):

| Variant | Change, x_p / x_s | Time to half, x_p / x_s (s) | Note |
|---|---|---|---|
| M3 | −8.4 / 37.7 | 13 / 57 | |
| F1 | −6.2 / 28.4 | 9 / 47 | |
| F5 | −5.8 / 31.7 | 9 / 51 | |
| F2 | −1.1 / 16.2 | – | vagal response lost |
| F3 | −11.1 / 15.2 | 26 / 19 | order reversed in half of the recordings |
| F4 | −10.1 / 18.8 | 17 / 33 | |

**F6, added 2026-11-10.** We suspected that F5's gaps against M3 (calibration, KS, τ_p reliability) came from fixing the timing error at 1 ms, so F6 = F5 with σ_t estimated under M3's jitter prior (log-normal, 0.5–20 ms).

| | M3 | F5 | F6 |
|---|---|---|---|
| KS pass (313 recordings) | 22.0% | 20.1% | 17.9% |
| PACF violations | 9.3 | 9.6 | 9.3 |
| Exercise: vagal reaches half first | 99% | 98% | 95% |
| PRCP tilts with both expected signs | 98% | 98% | 98% |
| Fantasia ICC SD_p / SD_s / τ_p / τ_s | 0.95 / 0.90 / 0.88 / 0.31 | 0.95 / 0.91 / 0.75 / 0.37 | 0.92 / 0.89 / **0.66** / 0.39 |
| AUC young vs older, τ_p | 0.14 | 0.30 | 0.12 |
| Correlation of the states with M3 | – | 0.99 / 1.00 | 0.99 / 1.00 |

The hypothesis is not supported. F6 fails the same 6 decision cells as F5, and estimating σ_t lowers τ_p reliability further (0.75 → 0.66).

## Verdict and what this does and does not show

**No variant meets the rule, so M3 stays.**
- **The specification as written does not pass.**
  - F1 matches M3's states but under-covers (bands cover 0.83–0.89, against M3's 0.87–0.97), misses the time constants and loses τ_p reliability (0.75 vs 0.88).
  - F2 collapses the vagal response and makes SD_s unreliable (ICC 0.01).
- **Variations on the specification do not repair it.**
  - F3 reverses the order of the responses in half of the recordings.
  - F4 cuts the vagal-first share to 69%.
- **The ln(RR) observation is not what would improve M3.** With M3's priors and anchor (F5), it gives the same states as M3, with lower coverage and lower τ_p reliability. The remaining differences come from the priors and the noise model.
- **What the alternative adds is a capability, not accuracy:** a level in ln(RR) units and the hook for blockade data. F5 would be the natural starting point for a blockade module. It would need the specification's blockade steps (not done) on the Lancaster data or equivalent before any claim.
- **Limits:**
  - the thresholds are ours, and S3 was amended after seeing that M3 itself misses the band in tilt;
  - two simulation generators, with one parameter draw each;
  - Fantasia reliability on 40 recordings.

  Not tested: an oscillator, the blockade steps, and the specification's second generator and further scenarios.

## Reproducing it

```bash
Rscript experiments/ou_logrr/test_core.R                     # step 1
Rscript experiments/ou_logrr/sim.R E2 60 variant=wide_oracle  # step 2 (scenario, records, variant)
Rscript experiments/ou_logrr/compare/sim_compare.R           # comparison, simulations
Rscript experiments/ou_logrr/compare/real_compare.R          # comparison, real data
Rscript experiments/ou_logrr/compare/verdict.R               # applies the rule
```

`ONLY=F6` restricts the comparison scripts to F6. Outputs go in `_out/` (git-ignored).
