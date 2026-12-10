# Can the fitted model give absolute vagal and sympathetic levels?

> **Short answer (2026-11-06).** No. The fitted model gives quantities that are comparable across people and over time: heart rate, the size of each drive's fluctuations (in Hz or bpm) and the fast time constant. It does not give an absolute *level* of vagal or sympathetic tone. An age formula turns heart rate into a "net tone" index, but that index adds nothing beyond heart rate. Splitting net tone into two levels needs an assumption that fails when we test it person by person. Nothing in this folder changes the published model, pipeline or manuscript.

Terms used below (M3, x_p, x_s, λ_P, τ_p, τ_s, ICC, AUC) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

Readers of a model with a "vagal-like" and a "sympathetic-like" drive naturally want to know *how much* vagal or sympathetic tone a person has. In M3 the heart rate is ν(t) = ν0 − x_p(t) + x_s(t). The baseline rate ν0 and any constant offset of the two drives enter the likelihood only as one sum, ν0 − μ_p + μ_s. So the RR series alone cannot say how large each tonic level is: the data fix only the sum.

We checked whether any external assumption could recover the levels, and which fitted quantities are comparable without one.

## What we did

- **Data:**
  - Fantasia: 40 resting adults, 20 young and 20 older. M3 was fitted to each whole record and to four 30-minute windows.
  - The exercise cohort: 100 recordings, fitted with M3 plus the detected exercise events.
- **Stability:** for each candidate quantity, the ICC across the four windows, plus the young vs older difference.
- **Net tone:** mean rate minus an intrinsic rate from an age formula (118.1 − 0.57 × age, bpm). Fantasia gives only the age group, so we used the group midpoints, 27.5 and 76.5 years.
- **Splitting net tone into two levels:** this needs a "closure", an assumption that ties tone to variability. We tried:
  - two free coefficients (μ_p = β_p·SD_p, μ_s = β_s·SD_s);
  - one common coefficient of variation.

Scripts: `run.R` (fits), `analyze.R` (tables). Outputs in `_out/`.

## What we found

### Quantities that are stable and comparable without extra assumptions

| Quantity (physical units) | ICC across four 30-min windows | Young vs older (whole record) |
|---|---|---|
| Mean heart rate | 0.99 | 61.8 vs 57.9 bpm, d = −0.52 |
| Vagal-like variability SD_p = √(λ_P σ²) | 0.86 | 0.077 vs 0.026 Hz, **d = −2.06, AUC 0.93** |
| Sympathetic-like variability SD_s = √σ² | 0.83 | 0.044 vs 0.019 Hz, d = −1.41, AUC 0.85 |
| τ_p | 0.75 | 3.2 vs 5.4 s, d = +1.53 |
| τ_s | 0.21 | 165 vs 167 s, d = −0.10 |

The variability amplitudes and τ_p are stable within a person over half-hour windows. They separate young from older adults in the expected direction: older adults have less variability and a slower vagal process. τ_s is not stable at this window length.

How to read this:
- These are measures of **variability, not of tonic level**.
- The ratio SD_p / SD_s equals √λ_P, the spectral anchor, so the split between the two amplitudes is only as accurate as the anchor.

### Net tone with an age-based intrinsic rate

Net tone (sympathetic minus vagal, in bpm) came out at −40.7 bpm in young and −16.6 bpm in older adults (d = 2.49), the expected direction. **This separation is built in:**
- The formula's intrinsic rate differs by 26 bpm between the groups, while their heart rates are similar.
- Within a group, the index is just heart rate shifted by a constant (ICC 0.99).

The fitted states and parameters add nothing to it. It needs the person's age and carries the formula's error, about 5–10 bpm per person.

### Splitting net tone into vagal and sympathetic levels: not supported

- **Two coefficients** are not identified: β_s = −0.8 (SE 4.6), β_p = 6.9 (SE 3.0). SD_p and SD_s correlate 0.91, because the anchor ties them together.
- **A common coefficient of variation**, c = 5.7% (young 5.8%, older 4.2%), reproduces the group difference in net tone (uncentred R² 0.76) but not differences between people. Within each group, predicted and observed net tone correlate −0.20 (older) and −0.14 (young). In effect it is one parameter fitted to two group means.
- **The implied levels are implausible:**
  - Young adults would have a median vagal tone of 81 bpm and a sympathetic tone of 46 bpm (older: 27 and 20 bpm).
  - The implied intrinsic rate would be 93 and 62 bpm, against 102 and 74 bpm from the formula.
  - In 25% of young adults the implied vagal tone exceeds the intrinsic rate, which would mean a negative heart rate without it.

  For orientation, blockade studies commonly report resting vagal tone of roughly 30–50 bpm and sympathetic tone of roughly 10–20 bpm in young supine adults. This is general background, not something these data show.
- **Exercise cohort, a consistency check:**
  - The implied intrinsic rate has a median of 79 bpm (10th–90th percentile 64–109).
  - Vagal withdrawal during exercise, as a share of the implied resting vagal tone, has a median of 0.08, and never exceeds 1.

  The check passes, but it is weak because the implied tone is large.

## What this does and does not show

- **It shows** which fitted quantities can be compared between people and over time: SD_p, SD_s, τ_p and heart rate.
- **It shows** that any statement about absolute tone of either branch needs information the RR series does not contain. The closures we tried fail at the person level.
- **It does not test** a calibration against pharmacological blockade, which is what a defensible split would need. The later folders `blockade`, `xs_level`, `closed_form` and `resp_input` take that up.
- **Limits:** one resting dataset, group midpoints instead of individual ages, and a population age formula.

**Consequence for the paper.** We report variability amplitudes, time scales and heart rate as the comparable quantities. We make no claim about absolute tone of either branch.

## Reproducing it

```bash
Rscript experiments/absolute/run.R
Rscript experiments/absolute/analyze.R
```
