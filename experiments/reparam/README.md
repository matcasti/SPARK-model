# Does the choice of coordinates change M3's point estimates for the better?

> **Short answer (2026-11-23).** No coordinate system or point estimator is globally better by our pre-registered rule. Moving the posterior mode changes the time constants by 2–10% and leaves the states, their coverage and held-out prediction unchanged to the fourth decimal.
> - **Rate coordinates:** the mode taken there is marginally better on τ_s, but not enough to justify changing the paper.
> - **The more important finding:** M3's intervals for the time constants are calibrated only when the model is right. Under realistic misspecification, coverage of τ_p falls to 0–67% whatever the coordinates.
>
> Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, MAP, τ_p, τ_s, λ_R, coverage, held-out score, ICC) are explained in [`experiments/README.md`](../README.md#glossary).

**Why we asked.** A reviewer could object that a posterior mode depends on the parametrisation, so the reported time constants are partly an artefact of how we wrote the model. We checked whether another parametrisation, or the posterior mean, would give better estimates.

## What a reparametrization can and cannot change

A bijective change of coordinates leaves the M3 model, its likelihood and its posterior unchanged.

**What it can change:**
1. **The optimizer's path.** Already studied in `experiments/parametrization` (2026-11-04). It led to the production scheme: prior-whitened coordinates and 3 starts, which reach the best-known optimum in about 100% of recordings.
2. **The location of the MAP.** A density's mode depends on the coordinates through the Jacobian. Production minimizes −(LL + log-normal priors on ln τ_s, ln τ_p and ln jitter + the Beta separation term). That is the posterior mode in the coordinates ω0 = (ln τ_s, ln τ_p, ln λ_R), treating the Beta term as a penalty.
3. **Approximations built on the mode** (Laplace intervals).

The question is therefore: **is there a coordinate system, or a point estimator, in which M3's point estimate is better overall?**

## Candidates (`lib.R`)

All use the same model, likelihood and priors, and the production optimizer (`.optimize_m3`, 3 starts). They differ only in the coordinates of the mode.

| | Mode in coordinates | log-Jacobian added to the log posterior |
|---|---|---|
| C0 | ω0 = (ln τ_s, ln τ_p, ln λ_R): production | 0 |
| C2 | Natural units (τ_s, τ_p, λ_R) | −ln τ_s − ln τ_p − ln λ_R |
| C3 | Rates (κ_s, κ_p, ln λ_R) | + ln τ_s + ln τ_p |
| C5 | Separation (ln √(κ_s κ_p), logit U, ln λ_R), U = (κ_p − κ_s)/(κ_p + κ_s) | + ln(2U/(1 + U)) |
| C4 | Not a mode: the posterior mean of ω0 | — |

C4 is computed by importance sampling with a Laplace proposal: a multivariate t (5 df) centred on the C0 mode, scaled by the inverse Hessian, 400 draws. It also gives 95% posterior intervals of ln τ.

Expected effects:
- C2 pulls τ and the jitter down; C3 pulls τ up.
- C5 rewards separation of the two time scales.
- C4 is the Bayes estimate under squared log loss.

## Design (fixed before the first run)

**Simulations (`sim.R`).**
- 300 recordings from the `experiments/features` generator, seeds "reparam i", half with a respiratory oscillator. Truth: τ_p ~ U(2.5, 10) s and τ_s ~ logU(60, 400) s, partly outside the priors.
- 150 `sim_regime` recordings: rest, regime and exercise, 50 each.

Scores:
- median |ln error| of τ_p and τ_s;
- normalized RMSE of x_p and x_s;
- 95% coverage of x_p and x_s;
- for C0 (Laplace) and C4, coverage of the 95% intervals of ln τ_p and ln τ_s;
- share of failed fits.

**Real data (`real.R`).**
- Held-out score: fit to the first 70% of each of the 313 recordings, then mean log predictive density of the tail (nats/beat; ν0 and σ² fixed from the head fit).
- Test–retest: Fantasia windows A/B (600–1200 s vs 1200–1800 s), ICC of ln τ_p, ln τ_s, ln SD_p and ln SD_s.

**"Globally better than C0"** requires all of the following:
- |ln error| of τ_p and τ_s ≤ 1.02 × C0, and at least one ≤ 0.95 × C0;
- x_p and x_s RMSE ≤ 1.01 × C0;
- x_s coverage ≥ C0 − 0.01;
- held-out: mean difference vs C0 with a bootstrap 95% lower bound > −0.002 nats/beat in every dataset;
- test–retest ICCs ≥ C0 − 0.02;
- failure share ≤ C0's.

**Predictions.**
- P1: the differences between modes are small, because the likelihood dominates for τ_p and the prior for τ_s.
- P2: C2 helps where the truth is below the prior (τ_p < 3 s); C3 where it is above.
- P3: C4 gives the best τ accuracy and calibrated intervals, with no held-out gain.
- P4: none is globally better on every criterion.

## Files

`lib.R`, `sim.R`, `real.R`. Outputs go in `_out/` (git-ignored). Run from the repository root.

## Log

- 2026-11-23: C0 reproduces the production fit exactly (`fit_variant(M3)`: identical τ_p and τ_s). The importance-sampling ESS was about 300 of 400. Both scripts ran once.

## Results (2026-11-23)

### Simulations (450; medians; coverage = mean)

| Method | \|ln err\| τ_p | \|ln err\| τ_s | Bias τ_p | Bias τ_s | RMSE x_p | RMSE x_s | Coverage x_p | Coverage x_s |
|---|---|---|---|---|---|---|---|---|
| C0 (production) | 0.365 | 0.421 | −0.136 | −0.184 | 0.589 | 1.172 | 0.875 | 0.819 |
| C2 (natural units) | 0.386 | 0.432 | −0.182 | −0.245 | 0.591 | 1.172 | 0.877 | 0.819 |
| **C3 (rates)** | **0.360** | **0.403** | −0.116 | **−0.115** | 0.588 | 1.172 | 0.876 | **0.827** |
| C4 (posterior mean) | 0.369 | 0.418 | −0.148 | −0.170 | 0.589 | 1.172 | 0.877 | 0.824 |
| C5 (separation) | 0.365 | 0.419 | −0.136 | −0.180 | 0.588 | 1.172 | 0.875 | 0.819 |

- **By generator.**
  - Stationary simulations: C3 improves τ_p (0.318 vs 0.336) and worsens τ_s slightly (0.483 vs 0.474).
  - Regime simulations: C3 improves τ_s (0.280 vs 0.327) and worsens τ_p (0.455 vs 0.428).
  - C2 is best only when the true τ_p < 3 s (0.218 vs 0.255).
- **Failures:** none, for any method.

**95% intervals for ln τ (C4 importance-sampled; C0 Laplace)**, by generator:

| Generator | Truth inside the priors | n | τ_p coverage (IS / Laplace) | τ_s coverage (IS) |
|---|---|---|---|---|
| Model | yes | 31 | **0.97 / 0.97** | 0.97 |
| Model | no | 119 | 0.47 / 0.44 | 0.46 |
| Oscillator | yes | 27 | 0.63 / 0.67 | 1.00 |
| Oscillator | no | 123 | 0.17 / 0.17 | 0.55 |
| Rest (regime simulator) | yes | 50 | 0.92 / 0.92 | 1.00 |
| Regime | yes | 50 | 0.10 / 0.08 | 0.48 |
| Exercise | yes | 50 | 0.00 / 0.00 | 0.46 |

The intervals are calibrated when the model is right and the truth lies inside the priors. They fail under misspecification (an unmodelled oscillator or non-stationarity) or prior mismatch, whatever the coordinates.

### Real data

**Held-out score of the tail**, method − C0 (nats/beat), mean [bootstrap 95% CI]:

| Method | PRCP | Fantasia | Exercise | Pooled |
|---|---|---|---|---|
| C2 | +0.0001 | −0.0027 [−0.0060, −0.0000] | −0.0014 [−0.0034, 0.0001] | −0.0015 [−0.0032, −0.0002] |
| C3 | +0.0001 | −0.0000 [−0.0003, 0.0002] | −0.0000 [−0.0004, 0.0003] | −0.0000 [−0.0003, 0.0003] |
| C4 | +0.0000 | −0.0010 [−0.0020, −0.0002] | −0.0007 [−0.0016, 0.0001] | −0.0007 [−0.0015, −0.0000] |
| C5 | −0.0000 | −0.0000 | −0.0000 | −0.0000 |

**Fantasia test–retest, ICC of logs:**

| Method | τ_p | τ_s | SD_p | SD_s |
|---|---|---|---|---|
| C0 | 0.877 | 0.310 | 0.947 | 0.901 |
| C2 | 0.754 | 0.295 | 0.931 | 0.892 |
| C3 | 0.879 | **0.330** | 0.947 | 0.901 |
| C4 | 0.875 | 0.302 | 0.948 | 0.903 |
| C5 | 0.877 | 0.296 | 0.947 | 0.901 |

## Decision

| Criterion (vs C0) | C2 | C3 | C4 | C5 |
|---|---|---|---|---|
| τ errors ≤ 1.02×, and one ≤ 0.95× | fail | **fail by a hair** (0.986 and 0.957; neither ≤ 0.95) | fail | fail |
| x_p and x_s RMSE ≤ 1.01× | pass | pass | pass | pass |
| x_s coverage ≥ C0 − 0.01 | pass | pass (+0.008) | pass | pass |
| Held-out lower bound > −0.002 in every dataset | **fail** (Fantasia −0.0060) | pass | pass, barely (Fantasia −0.0020) | pass |
| Test–retest ICC ≥ C0 − 0.02 | **fail** (τ_p 0.754) | pass (τ_s +0.02) | pass | pass |
| Failures ≤ C0 | pass | pass | pass | pass |

**No reparametrization is globally better by the pre-registered rule.**
- C3 (the mode in rate coordinates) is at least as good as production on every criterion, and slightly better on τ_s: error −4%, bias −0.115 vs −0.184, x_s coverage +0.008, τ_s test–retest +0.02. It misses only the 5% improvement margin.
- The other candidates are equal or worse.

## What this does and does not show

1. **What limits M3 is not the coordinates.** Moving the mode changes the τ estimates by 2–10% and leaves the states, coverage of the states and held-out prediction unchanged, to the fourth decimal. The posterior mean (C4) is no better than the mode.
2. **C3 is the only, small, free improvement.** Taking the mode in the rate coordinates κ adds +ln τ_s + ln τ_p to the log posterior. It reduces the downward bias of τ_s, which mostly comes from the prior pulling against the data. Adopting it would change the reported time constants by a few percent for a gain within noise; it is not worth a change to the submitted paper.
3. **The parameter intervals are calibrated only when the model is right.** Model-generated data with the truth inside the priors give 97% coverage. With an unmodelled respiratory oscillator, non-stationarity or the truth outside the priors, coverage of τ_p falls to 0–67%, whatever the coordinates. This is the real weakness of M3's uncertainty, and it comes from misspecification, not parametrization. It supports reporting the time constants as prior-conditioned (as the paper does), and gives a concrete number for the revision round.

## Reproducing it

```bash
Rscript experiments/reparam/sim.R
Rscript experiments/reparam/real.R
```
