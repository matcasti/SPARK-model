# Would population-estimated priors make the time constants more reliable?

> **Short answer (2026-11-10).** Partly, and only for the slow time constant.
> - **Unaffected:** the variability amplitudes keep their reliability whatever the prior.
> - **τ_p:** its high reliability under the production prior (ICC 0.88) is partly the prior compressing the values.
> - **τ_s:** under a population-estimated prior it becomes both more reliable (ICC 0.31 → 0.54) and informative about age.
>
> This points to a hierarchical model as future work, not to a drop-in change: the prior would need to differ by group, and it is estimated from the same people it is applied to.
>
> **Where this went.** This was exploratory when we ran it. On 2026-11-16 we moved it into the pipeline as step 14 (`analysis/datasets/14_fantasia_pooling.R`, writing `results/pooling.rds`). It is reported in the supplement (section "Partial pooling of the time constants"). The production model itself did not change.

Terms (τ_p, τ_s, SD_p, SD_s, ICC, AUC) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

M3 places fixed priors on the time constants: τ_p mostly within 3–6 s and τ_s within 100–300 s (central 95% intervals). A reviewer may ask whether those fixed ranges, rather than the data, drive the reliability and group differences we report. Partial pooling, i.e. estimating the prior from the population, is the standard alternative.

## What we did

- **Data:** Fantasia, 40 subjects, two non-overlapping 10-minute windows (600–1200 s and 1200–1800 s).
- **M3 refitted under three priors:**
  1. **production:** τ_p 3–6 s, τ_s 100–300 s;
  2. **weak:** τ_p 0.5–60 s, τ_s 10–2000 s;
  3. **empirical Bayes:** a normal prior on ln τ_p and ln τ_s, with the mean and between-subject SD estimated on the *other* half of the subjects (two folds). The between-subject SD comes from the covariance of the two windows of the weak fits.
- **Scores:**
  - test–retest ICC(3,1) of the log values between the two windows;
  - AUC for young vs older;
  - share of estimates inside the production ranges.

Script: `run.R`. Outputs: `_out/fits.rds`, `_out/run.log`.

## What we found

| ICC(3,1) of log values between windows | Production | Weak | Empirical Bayes |
|---|---|---|---|
| SD_p | 0.95 | 0.91 | 0.91 |
| SD_s | 0.90 | 0.88 | 0.88 |
| τ_p | 0.88 | 0.54 | 0.70 |
| τ_s | 0.31 | 0.48 | 0.54 |

- **Young vs older AUC** (above 0.5 means larger in the young), production / weak / empirical Bayes:
  - τ_p: 0.14 / 0.23 / 0.14;
  - τ_s: 0.48 / 0.27 / 0.17.
- **Share of estimates inside the production ranges**, same order:
  - τ_p inside 3–6 s: 55% / 7% / 15%;
  - τ_s inside 100–300 s: 100% / 48% / 25%.
- **Population values from the weak fits:** τ_p 3.2–4.0 s, τ_s 72–81 s.

How to read this:
- **τ_p:** under the production prior the spread of ln τ_p is 0.46, against 1.04 with weak priors. Part of its reliability comes from the prior narrowing the values.
- **τ_s:** under the production prior every estimate sits in the prior range, so its value mostly reflects the prior. With a population prior it becomes more reliable and separates the groups (AUC 0.17: older adults have longer τ_s).

## What this does and does not show

- **It shows** that the amplitudes, our main comparative quantities, do not depend on the choice of time-constant prior.
- **It shows** that τ_s as reported by production M3 should not be read as an individual measurement. The paper says this.
- **It does not give** a production-ready prior. A group-specific prior estimated from the same sample would be circular in a single study. A proper hierarchical model belongs to future work.
- **Limits:** 40 subjects, one dataset, two folds, and a between-subject variance taken from a two-window covariance.

## Reproducing it

```bash
Rscript experiments/pooling/run.R
```
