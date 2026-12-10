# When can the two drives be told apart? An identifiability map by simulation

> **Short answer (2026-11-10).** The split between the fast (vagal-like) and slow (sympathetic-like) drives can be recovered moderately well when:
> - their time scales differ by a factor of 10 or more;
> - the recording lasts at least 10 minutes.
>
> Our priors and spectral anchor do not create that identifiability. What they do is stop the model from collapsing into a single drive when the data cannot separate two. Below a time-scale ratio of 10, the full model (M3) still returns two drives, but they correlate poorly with the truth.
>
> **Where this went.** This was exploratory when we ran it. On 2026-11-16 we moved it into the pipeline as step 13 (`analysis/validation/13_identifiability_boundary.R`, writing `results/ident_boundary.rds`). It is reported in the supplement as Figure S11, with the same design and numbers. The production model itself did not change.

Terms (M0–M3, λ_P, τ_p, τ_s, filtered state) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

A reviewer can fairly ask whether two drives with different time scales can really be recovered from one RR series, or whether the second drive is an artefact of the priors.

The paper compares four nested specifications:
- **M0:** structural constraints only;
- **M1:** plus time-scale priors;
- **M2:** plus the spectral anchor;
- **M3:** both, the reported model.

Here we map, with simulations where the truth is known, where each specification recovers the drives. This connects to a general result: two processes with identical dynamics cannot be separated from their sum, while distinct time scales restore separability.

## What we did

- **Generator:** the production one, i.e. the model's own. τ_p = 4 s; σ² and the timing noise as in the pipeline. Recording lengths of 300, 600 and 1800 s.
- **Two axes, 33 cells, 30 simulations per cell (990 recordings):**
  - **time-scale axis:** τ_s/τ_p from 1.5 to 100, at λ_P = 2;
  - **variance axis:** λ_P from 0.2 (sympathetic-dominant) to 20 (vagal-dominant), at τ_s/τ_p = 30.
- **Fits:** M0–M3, scored by the correlation of each filtered state with its true drive. For M0 we also count fits that collapse to one process.

Scripts: `sim.R` writes `_out/sim.rds`; `summary.R` writes the tables and `_out/identifiability.png`.

## What we found

**M3 on the time-scale axis** (λ_P = 2; median correlation of the state with the truth over 30 simulations):

| τ_s / τ_p | 5 min | 10 min | 30 min | Share of M0 fits collapsing to one drive |
|---|---|---|---|---|
| 1.5–2 | 0.38–0.45 | 0.40–0.43 | 0.40–0.43 | 67–83% |
| 4 | 0.48 | 0.48 | 0.55 | 40–57% |
| 10 | 0.68 | 0.65 | 0.66 | 3–37% |
| 30 | 0.62 | 0.71 | 0.79 | 0–57% |
| 100 | 0.55 | 0.54 | 0.80 | 7–53% |

- **Collapse, ratio below 10:** the unconstrained model collapses to one drive in 66% of fits. With time-scale priors only it collapses in 89%, with the anchor only in 46%.
- **Collapse, ratio ≥ 10 and ≥ 10 min:** 17% (M0), 23% (M1) and 8% (M2). **M3 never collapsed (0%).**
- **The cost of never collapsing:** below a ratio of 10, M3 returns a structured answer that correlates poorly with the truth (median 0.44, against 0.71 above).
- **Variance axis** (M3, ratio 30): the weaker drive is the one that gets lost.
  - With λ_P = 20 (vagal-dominant), the sympathetic-like state correlates only 0.25 (5 min) to 0.38 (30 min) with the truth.
  - With λ_P = 0.2, the vagal-like state reaches 0.57–0.63 and the sympathetic-like state 0.81–0.88.
  - The dominant drive is recovered at 0.85–0.90.
- **Where real data sit:** typical fitted values (τ_p about 4 s, τ_s 100–300 s, 10-min windows) fall where the correlation is about 0.7. Longer recordings help mainly at large ratios (0.62 → 0.79 from 5 to 30 min at ratio 30).

## What this does and does not show

- **It shows** that the separation rests on the time-scale difference and on recording length. In the setting of the paper it is moderate (about 0.7), not excellent.
- **It shows** that the constraints prevent collapse but cannot turn poorly separated drives into well separated ones. A reader should treat the split with more caution when τ_s/τ_p is small or the weaker drive is much weaker.
- **It does not test** generators other than the model's own. That is the most favourable case, so these numbers are upper bounds. The later folders `saipai` and `xs_level` use a generator that is not M3.
- **Other limits:** τ_p was fixed at 4 s, there are 30 simulations per cell, the noise level is the pipeline's, and the truth contains no respiratory oscillator.

## Reproducing it

```bash
Rscript experiments/identifiability/sim.R
Rscript experiments/identifiability/summary.R
```
