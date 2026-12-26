# Is the M3 optimum really the best one, and can a better optimizer find it faster?

> **Short answer.** Yes, it is the best one. An independent search of the whole parameter space found nothing better in 402 of 403 recordings; the exception is a simulated one, where τ_p moves from 3.7 to 3.9 s. A better optimizer therefore cannot make the estimates more robust. It can make them faster: a two-state filter with exact gradients and a trust-region search (PORT) reaches the same optimum in all 403, in about a quarter of the time. The engine was not changed.

Terms (M3, MAP, τ_p, τ_s, λ_R, prior-whitened coordinates) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

`parametrization` fixed the starting points of the fit, and production now reaches the best optimum *known* in essentially every recording. Two questions stayed open:
- **Is the best known optimum the global one?** The benchmark there was the best of our own runs. All of them could share a blind spot.
- **Is there a better optimizer?** Exact gradients, trust-region steps and global searches were not tried.

What `parametrization` and `m3plus` already settled is not repeated: other parametrisations, L-BFGS-B, Nelder–Mead polishing, profiling λ_R out, and stopping rules.

## What we did

**The objective does not change.** Every strategy minimises the production objective of M3, in the production coordinates. Only the search differs.

**A new way of computing the likelihood** (`filter_ad.cpp`). The engine's filter tracks four states: the two drives and their integrated phases. The phases are reset at every beat, so only the two drives carry information from one beat to the next. We rewrote the filter with two states, which is algebraically the same. The same code also gives exact derivatives, by automatic differentiation.

**Strategies** (`lib.R`):

| Strategy | Search | Starts |
|---|---|---|
| production | BFGS, numerical gradients, engine filter | the three designed ones |
| 2-state filter | the same, with the two-state filter | three |
| BFGS + exact gradient | BFGS | three |
| PORT + exact gradient | trust region (`nlminb`) | three |
| PORT + Hessian | trust region with second derivatives | three |
| PORT, one start | trust region | the default only |
| evolution + PORT | differential evolution (30 members, 40 generations), then PORT | random |

**An independent reference.** For each recording we evaluate the objective on a lattice of 8,640 points, far wider than the priors (τ_p 0.05–60 s, τ_s 3–5,000 s, λ_R 10⁻⁷–30), and polish its local minima (up to 12). This search uses none of the designed starts, so it can contradict them.

**Data:** the 263 exercise recordings, and 140 simulated ones (20 in each of the seven situations of [`robust_fit`](../robust_fit/README.md)). Fantasia and PRCP were not available on the machine used.

## How we decided (fixed before the first run)

1. **The production optimum is confirmed** if it lies within 0.01 nats of the best value of every search in at least 99% of the recordings.
2. **A strategy deserves to replace production** if it reaches the best value (within 0.01) in at least 99.5% of the recordings, with no gap above 1 nat, *and* halves the median time per fit.

**Predictions:** production is confirmed; exact gradients save evaluations but little time; the two-state filter saves time and changes nothing else.

## What we found

**The production optimum is confirmed** (criterion 1): 263 of 263 exercise recordings and 139 of 140 simulated ones lie within 0.01 nats of the best value of every search. The one miss (artifacts, 1.27 nats) is a local optimum shared by the three starts when BFGS is used; PORT escapes it from the same starts.

**The surface is not simple.** The lattice finds more than one local optimum in 85% of the exercise recordings (median 2, up to 6) and in 13% of the simulated ones. This is why one start is not enough: PORT from the default start alone misses 4 exercise recordings, one of them by 474 nats, and 5 simulated ones.

| Strategy | Best value reached, exercise | Simulated | Worst gap (nats) | Median time per fit |
|---|---|---|---|---|
| production | 263/263 | 139/140 | 1.27 | 120 ms |
| 2-state filter | 263/263 | 139/140 | 1.27 | 31 ms |
| BFGS + exact gradient | 263/263 | 139/140 | 1.27 | 25 ms |
| **PORT + exact gradient** | **263/263** | **140/140** | **< 10⁻⁶** | **27 ms** |
| PORT + Hessian | 263/263 | 140/140 | < 10⁻⁶ | 96 ms |
| PORT, one start | 259/263 | 135/140 | 474 | not timed alone |
| evolution + PORT | 263/263 | 140/140 | < 10⁻⁶ | not timed alone |

Times come from a separate run on 30 exercise recordings, one core, nothing else running. The times printed by `run.R` were measured with other jobs on the machine; their order is the same.

**Only PORT + exact gradient meets criterion 2.** The same filter with BFGS is as fast but keeps production's one miss. Nearly all the gain comes from the two-state filter (120 to 31 ms); exact gradients add little, as predicted.

**The estimates do not move.** Between production and PORT + exact gradient, τ_p differs by at most 0.4% in the exercise recordings.

## What this does and does not show

- **It shows** that the weak points of the time constants (bias when the model is wrong, intervals that are too narrow) come from the model and the estimator, not from the search. [`robust_fit`](../robust_fit/README.md) takes up that question.
- **It does not cover** Fantasia, PRCP or the blockade recordings, nor the nested specifications M0–M2.
- **The wavelet package was a stand-in.** `biwavelet` could not be installed on the machine used, so the anchor came from a local copy of the same Morlet transform. On the test series it gives 4.14948 against the recorded 4.14941 (a difference of 0.002%). All strategies share the same anchor, so the comparison is unaffected.

**What adoption would change:** the filter and `.optimize_m3` in the engine, its fingerprint, and the web app that mirrors them. Reported numbers would change only within the tolerance of the search. The benefit is computing time alone, so there is no reason to do it while the paper is under review.

## Reproducing it

```bash
Rscript experiments/optimizers/run.R
```
