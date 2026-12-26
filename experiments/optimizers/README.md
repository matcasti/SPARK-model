# Is the M3 optimum really the best one, and can a better optimizer find it faster?

> **Short answer.** _(pending: design written 2026-12-26, before the first run)_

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

## Reproducing it

```bash
Rscript experiments/optimizers/run.R
```
