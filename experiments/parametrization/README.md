# Does the M3 fit find its best optimum? Parametrizations, optimizers and starting points

> **Short answer (2026-11-04).** Not always, and we changed production because of this.
> - **The problem:** the original production fit (BFGS from one default start) ended in a worse local optimum in 12 of the 313 recordings of the paper (11 exercise, 1 PRCP), with gaps of 10–470 log-likelihood units.
> - **The fix:** starting BFGS from three designed points in prior-whitened coordinates reaches the best known optimum in about 100% of recordings, at about 2.5 times the cost (about 0.07 s per fit).
>
> **This is the one experiment in this folder that changed production.** On 2026-11-04 we adopted the three-start scheme in `engine/model_engine.R` (`.optimize_m3`), and the app mirrors it for retrospective fits. The likelihood, priors and filter did not change.

Terms (M3, MAP, BFGS, τ_p, τ_s, λ_R, prior-whitened coordinates) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

The manuscript already said that a local optimum "cannot be excluded". We wanted to measure how often the fit misses its best optimum and what fixes it, because a reviewer could ask whether reported parameters depend on where the optimiser starts.

## What we did

- **Data:** the M3 objective, unchanged, on all 313 recordings of the paper.
- **What varied:** parametrisations, optimisers and starting points (`strategies.R`).
- **Benchmark:** for each recording, the best optimum found by any run (the "best known").
  - This makes the measured miss rate a lower bound on the true one.
- **Later rounds** (`rounds/`) searched for the cheapest scheme that reaches about 100%.

## What we found

- **The miss rate.** The production fit of the time (base coordinates, BFGS, one default start) missed the best known optimum in **12 of 313 recordings**, with gaps of 10–470 nats on the same gated beats.
  - Seven of the 12 had τ_p < 0.15 s: an attractor where the vagal drive becomes white noise, with RMSE of 0.04–0.07 ms or 93 ms.
  - So the true miss rate of the old scheme is at least 3.8%.
- **Reparametrising alone barely helps.**
- **Prior-whitened coordinates help a lot:**
  - with nlminb, 98.4% from the default start, with about 40% fewer evaluations;
  - with three dispersed starts, 100% of best known, at about 2.5 times the cost.
- **Profiling λ_R out was worse:** 8 times the evaluations.
- **Rounds 2–5:**
  - **Cheapest near-100% scheme:** racing three designed starts for 5–6 iterations each, then finishing the best. It takes about 130–140 evaluations, 1.3 times the old production cost.
  - **Out of sample** (626 head and tail series of 70%): 99.8% of best known (worst gap 0.1 nats), against 97.9% for the old scheme (worst gap 360).
  - **Hard cases** (091, 145, 13960): narrow optima found by only 1 of 7 random starts.
  - **Failed ideas:** stopping when two runs agree (fooled by a shared local attractor); a data-informed AR(1) start (93.6% alone).

## What we adopted

On 2026-11-04 we adopted BFGS from three starts in prior-whitened coordinates in `engine/model_engine.R` (`.optimize_m3`). The three starts are:
- the default;
- a noise-free start (τ_p 12 s, τ_s 160 s, λ_R 10⁻⁶);
- a noisy start (τ_p 25 s, τ_s 150 s, λ_R 0.3).

The lowest objective is kept, taking the earliest start within 0.01 if several tie. We chose BFGS rather than nlminb so that the web app can mirror the engine exactly.

- **Scope:** it is used by `fit_model`, `fit_model_fast` and the M3 variant fit. Explicit starting values, the nested specifications M0–M2 and the leave-one-out variants keep one start.
- **Effect on the full pipeline:**
  - 13 recordings changed;
  - PRCP unchanged (10/10);
  - exercise recovery 42 s / 341 s;
  - median τ_p 15.05 s.
- **Fingerprint:** the engine's fingerprint (`tests/fixtures/engine.md5`) was refreshed.

**Why M0–M2 keep one start.** The default start misses the best objective in 65%, 29%, 41% and 4.7% of 150 recordings for M0, M1, M2 and M3. For M0 the miss *is* the ambiguity the identifiability analysis is about. Refitting M0–M2 with three starts (pipeline steps 02 and 04, about 10 minutes) would be done only if a reviewer asks.

## What this does and does not show

- **It shows** that the reported M3 fits now reach the best known optimum in essentially every recording.
- **It does not prove** a global optimum: the benchmark is the best of our own runs.
- **It does not change** the model. Only the search for its optimum changed.

## Reproducing it

```bash
Rscript experiments/parametrization/run.R full       # strategies on all recordings (quick: a subset)
Rscript experiments/parametrization/summary.R
Rscript experiments/parametrization/rounds/run2.R    # later rounds: run2.R ... run5.R
```

Outputs go in `_out/` (git-ignored).
