# Does a softer or blockade-informed spectral anchor help?

> **Short answer (2026-11-05 and 2026-11-10).** No, not on real data.
> - **Simulation:** freeing the variance ratio λ_P under a prior centred near 3 cuts its error and improves the slow drive.
> - **Real recordings:** the likelihood pulls λ_P to values 30–100 times smaller than any sensible centre, and the test–retest reliability of the sympathetic-like amplitude drops. The better fit on real data is not more information. It is the model taking a degenerate, slow-dominated split.
>
> The production model keeps its fixed ("hard") anchor. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (λ_P, anchor, M3, coverage, ICC, KS) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

M3 fixes λ_P, the ratio of the fast drive's variance to the slow drive's, at a value computed from each recording's wavelet spectrum: the "spectral anchor". Two concerns follow:
- the anchor may be inaccurate;
- a fixed value may hide uncertainty.

The obvious alternatives are to let λ_P move under a prior (a "soft" anchor), to drop the anchor, or to centre a prior on an external value. For the external value we used the variance ratio estimated from pharmacological blockade data (`experiments/blockade`).

## What we did

**First round (2026-11-05; `run.R`, `sim.R`):**
- soft anchors of width 0.15–1.2 (in ln units) around each recording's own anchor;
- no anchor;
- in simulation, an "oracle" anchor equal to the true λ_P.

**Second round (2026-11-10; `blockade_prior.R`).** λ_P free with a log-normal prior:

| Variant | Prior centre (ln) | Width (ln) | Note |
|---|---|---|---|
| const_s1.4 | ln 3.5 | 1.4 | structural estimate from the blockade data; recording's own anchor ignored |
| const_s0.7 | ln 3.5 | 0.7 | |
| anchor2x_s0.6 | twice the own anchor | 0.6 | |
| mix_s1.0 | geometric mean of own anchor and 3.5 | 1.0 | |
| hard | production anchor | none | fixed |
| free | none | none | no anchor |

- **Simulation:** 400 recordings in the pipeline's four scenarios, with the truth known.
- **Real data:** the paper's 313 recordings, plus Fantasia test–retest (windows A and B).

## What we found

**Simulation** (median):

| Variant | |ln error| of λ_P | Correlation x_p / x_s | RMSE x_s | Coverage x_p / x_s |
|---|---|---|---|---|
| hard (production) | 1.12 | 0.862 / 0.585 | 1.275 | 0.93 / 0.90 |
| const_s1.4 | **0.64** | 0.864 / **0.601** | **1.164** | 0.91 / 0.85 |
| const_s0.7 | 0.61 | 0.872 / 0.577 | 1.156 | 0.92 / 0.84 |
| anchor2x_s0.6 | 0.72 | 0.870 / 0.578 | 1.168 | 0.92 / 0.87 |
| mix_s1.0 | 0.63 | 0.863 / 0.593 | 1.197 | 0.93 / 0.89 |
| free | 2.40 | 0.853 / 0.582 | 1.215 | 0.88 / 0.59 |

- **The hard anchor misses λ_P by a median factor of about 3** (e^1.12). Any prior centred near 3 cuts that to about 1.9 and the RMSE of x_s by about 8%, at the cost of 3–6 points of x_s coverage.
- **A constant does as well as each recording's own anchor**, because the constant happens to fall in the range of the simulated scenarios. Median error, constant vs hard:

  | Scenario | Constant (const_s1.4) | Hard |
  |---|---|---|
  | in-prior | 0.72 / 1.20 | 0.61 / 1.37 |
  | vagal-dominant | 0.30 / 1.31 | 1.90 / 1.74 |
  | sympathetic-dominant | 0.68 | 1.47 |
  | off-prior | 1.30 (worse) | 0.76 |
- **First round:**
  - an oracle anchor cut the RMSE of x_s by 12% and fixed its coverage in sympathetic-dominant series (0.71 → 0.93);
  - no anchor at all collapsed x_s in vagal-dominant series (coverage 0.27).

**Real data (313 recordings).** The data do not follow the prior.
- Whatever the centre, the median λ_P ends at 0.04–0.11, against 1.49 for the production anchor.
- τ_p moves to 4.4–5.2 s (61–76% inside 3–6 s, against 11%).
- KS pass rises to 29–31% (from 22%), and the profiled log-likelihood improves by 27–35 nats (better by more than 2 nats in 87–89% of recordings).

So the likelihood wants a split dominated by the slow drive, which no prior of width 0.7–1.4 around 3.5 holds back. In the first round, the same pattern appeared as soon as the width exceeded 0.15: in-sample fit rose monotonically with width, while τ_p fell to the prior centre, i.e. the model collapsed toward one process.

**Reliability** (Fantasia windows A and B, ICC of log values):
- SD_p: 0.95 (hard) against 0.92–0.95.
- **SD_s: 0.90 against 0.54 for const_s1.4 and 0.72 for mix_s1.0** (0.87 for const_s0.7 and anchor2x_s0.6).
- τ_p: 0.88 against 0.85–0.88.
- τ_s: 0.31 against 0.13–0.39.
- Young vs older AUC of SD_p: 0.93–0.94 in all variants.

## What this does and does not show

- **It shows** that the anchor's accuracy is the lever: the oracle helps. Freeing λ_P on real data does not get closer to the truth; it drifts to a degenerate split, and a better in-sample fit of that kind is not evidence of a better model.
- **It shows** why the production model keeps a hard anchor: reliability is preserved and the split stays in a physiologically plausible range.
- **It does not give** a better anchor. Later folders tried anchors from other information (`features`, `ordinal`, `ordinal_noise`, `anchor_adapt`); none was adopted.

## Reproducing it

```bash
Rscript experiments/softanchor/run.R              # first round, real data
Rscript experiments/softanchor/sim.R              # first round, simulations
Rscript experiments/softanchor/blockade_prior.R   # second round
```
