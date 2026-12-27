# Do the paper's findings hold if M4 replaces M3?

> **Short answer.** Yes: the findings we could test hold. M4 meets the eight criteria fixed in advance and one added later, including the pharmacological blockade. So nothing found here prevents adopting it. Three things qualify it. (1) Most of M4's better calibration comes from a correction applied to the predictions, not from the model: without it, 27% of recordings pass, against 22% for M3 and 68% with it. (2) The oscillator improves prediction at rest and in tilts, but hardly in exercise. (3) τ_p is less repeatable (ICC 0.73 against 0.88), and several numbers of the abstract change. The steps to production are in [`PLAN.md`](PLAN.md).

**M3** is production. **M4** is *combined* from [`variants`](../variants/README.md) in its fast version ([`fast`](../fast/README.md)): M3, plus a respiratory oscillator that is used only when it is needed, plus predictions whose noise adapts. It is not the folder `m4`, an earlier series of models. Other terms are explained in [`experiments/README.md`](../README.md#glossary).

## Why we ask

M4 predicts better than M3 in the three datasets of the paper ([`three_datasets`](../three_datasets/README.md)), so we are preparing to adopt it during the revision. That comparison scored the *model*. It did not say what happens to the paper's *findings*, and it did not include the pharmacological blockade. A model that predicts better but loses a finding would change the paper, not just improve it. We want to know before touching production.

## What we do

We run the paper's own analysis scripts, unchanged, with M4 in place of M3, and write the results to this folder (`shadow.R`). Production, its results and the manuscript are not touched.

| Pipeline step | Finding |
|---|---|
| 01 | fits of the 313 recordings |
| 05 | response to tilts and stand-ups (PRCP) |
| 06 | age, test–retest, respiration (Fantasia) |
| 09 | exercise and recovery |
| 10 | comparison with conventional HRV |
| 15 | pharmacological blockade and nerve activity |

**Choices we had to make**
- **The vagal-like state is the sum of the fast drive and the oscillator.** Respiratory modulation of the heart rate is mostly vagal.
- **λ_P is the ratio of variances of the two states,** so it includes the oscillator. The anchor still fixes the ratio without the oscillator, as in M3.
- **The innovation diagnostics use M4's predictions,** which adapt their noise and are recalibrated.

**Not covered**, because they need code that does not exist for M4 yet: the rest of step 03 (its count of alternative solutions was added later, see C7), recovery and coverage in simulation (02, 11), sensitivity to the priors (04), the identifiability boundary (13), pooling (14) and the state descriptors (16).

## Criteria (fixed before the first run)

**Blocking.** If one fails, M4 does not replace M3 as the reported model until we understand why.

| | Finding of the paper | M3 | M4 must give |
|---|---|---|---|
| **T1** | Technical: every recording is fitted | 313 of 313 | the same |
| **T2** | Technical: the fast anchor equals the `biwavelet` one, which could not be checked where `fast` was written | — | V_p/V_s within 1% in every recording |
| **C1** | In tilts, x_p falls and x_s rises | 39 of 40 tilts | ≥ 90% |
| **C2** | In exercise, x_p falls and x_s rises | 98% of 263 | ≥ 90% |
| **C3** | Older adults have a smaller SD of x_p and of x_s | δ −0.81 and −0.61 | same sign, adjusted p < 0.05 in both |
| **C4** | The SDs of the states are repeatable | ICC 0.91 (x_p), 0.82 (x_s) | no more than 0.10 lower |
| **C5** | Atropine reduces the SD of the vagal drive | 0.16 and 0.18 of saline | ≤ 0.30, upper limit < 0.50, in both breathing modes |
| **C6** | Propranolol alone does not | 1.42 [0.96–2.06] and 0.51 [0.12–1.13] | the interval reaches 0.80 in both modes |

**Added on 2026-12-26, after seeing the results of T1–C6 and before running it.** The first claim of the abstract turned out to be cheap to test with the fast version (`multistart.R`), so it became a blocking criterion too:

| | Finding of the paper | M3 | M4 must give |
|---|---|---|---|
| **C7** | From 100 dispersed starts, the fit reaches one solution and does not collapse into a single drive | median 1.0 solutions; 4% of fits collapse (150 recordings) | median 1.0; ≤ 10% |

**To report, not blocking.** Values that may move without contradicting a finding, but that change the text: τ_p and τ_s (values, age contrast, ICC), recovery times (42 s and 341 s), the fit diagnostics, how much HRV predicts the latent summaries (R² 0.42), the fall of x_s under atropine, and the nerve-activity comparison.

## Predictions

1. **T1–T2 and C1–C6 hold.** The oscillator changes the fast part of x_p, and these findings rest on slow changes or on total amplitude.
2. **τ_p becomes less repeatable,** from 0.88 to 0.60–0.70, as it did in `m3plus` and `m4/e` with an oscillator.
3. **The age contrast of τ_p (δ 0.72) weakens.** Part of it may be respiratory amplitude, which falls with age.
4. **Recovery times change little.**

## What we found

**The script is right:** run with M3, it reproduces every published value in the table below.

### Criteria

| | M3 | M4 | |
|---|---|---|---|
| **T1** recordings fitted | 313 | 313 | pass |
| **T2** largest difference of the fast anchor | — | 0.8% | pass, close to the limit |
| **C1** tilts with both signs | 97.5% | 97.5% | pass |
| **C2** exercise with both signs | 98.5% | 98.5% | pass |
| **C3** age, SD of x_p / x_s (δ) | −0.81 / −0.61 | −0.93 / −0.56 (adjusted p < 0.001 / 0.005) | pass |
| **C4** ICC of the SD of x_p / x_s | 0.91 / 0.82 | 0.94 / 0.81 | pass |
| **C5** atropine, SD_p: spontaneous | 0.16 [0.11–0.21] | 0.16 [0.12–0.21] | pass |
| paced | 0.18 [0.13–0.22] | 0.17 [0.13–0.23] | pass |
| **C6** propranolol, SD_p: spontaneous | 1.42 [0.96–2.06] | 1.08 [0.73–1.49] | pass |
| paced | 0.51 [0.12–1.13] | 0.35 [0.05–1.01] | pass, see below |
| **C7** (added later) median solutions from 100 starts | 1.0 | 1.0 | pass |
| fits that collapse into one drive | 3.5% | 5.7% | pass |

- **Paced propranolol depends on one subject.** In subject 1 both models give a degenerate fit, in which the drives vanish and all the variation is taken as noise. The other six are between 0.76 and 1.53 with M3, and between 0.62 and 1.28 with M4.
- **In Fantasia, collapse rises from 2.5% to 10%.** A fit counts as collapsed when one drive has over 95% of the variance, and in M4 the vagal state includes respiration.

### What changes without contradicting a finding

| | M3 | M4 |
|---|---|---|
| τ_p, median: PRCP / Fantasia / exercise (s) | 7.1 / 3.9 / 16.8 | 9.2 / 4.7 / 19.3 |
| τ_s, median (s) | 150 | 154 |
| **ICC of τ_p** / τ_s | **0.88** / 0.31 | **0.73** / 0.31 |
| Age contrast of τ_p (δ) | 0.72 | 0.68 |
| Recovery, x_p / x_s (s) | 42 / 341 | 48 / 351 |
| AUC of age, latent summaries (HRV: 0.83) | 0.86 | 0.91 |
| Median R² of the latent summaries from HRV | 0.41 | 0.28 |
| Atropine, SD_s: spontaneous / paced | 0.26 / 0.36 | 0.36 / 0.39 |
| Hyperventilation and breath-hold | x_s does not follow the nerve signal | the same |

### What each piece of M4 gives (post hoc)

M4 is M3, plus an oscillator, plus a correction of the predictions (adaptive noise and recalibration). The correction changes neither the states nor τ, and it can be added to M3 too. On the real recordings of `three_datasets` (`decompose.R`):

| Median gain over M3 on unseen beats, nats per beat [lower limit] | PRCP | Fantasia | Exercise |
|---|---|---|---|
| M3 + correction | 0.018 [0.010] | 0.013 [0.009] | 0.060 [0.051] |
| M3 + oscillator | 0.044 [0.010] | 0.045 [0.020] | 0.000 [0.000] |
| M4 (both) | 0.053 [0.038] | 0.065 [0.047] | 0.083 [0.067] |
| **What the oscillator adds to M3 + correction** | **0.040** [0.008] | **0.043** [0.018] | **0.001** [0.000] |

| Recordings that pass Kolmogorov–Smirnov (all 313) | PRCP | Fantasia | Exercise | All |
|---|---|---|---|---|
| M3 | 20% | 60% | 16% | 22% |
| M4 without the correction | 0% | 72% | 21% | 27% |
| M4 | 100% | 100% | 62% | 68% |

So what M4 changes in the *physiology* of the paper comes from the oscillator alone, and what it changes in the *diagnostics* comes mostly from the correction.

### Predictions

- **1 (the criteria hold): right.**
- **2 (ICC of τ_p falls to 0.60–0.70): right in direction,** but it falls less, to 0.73.
- **3 (the age contrast of τ_p weakens): only slightly,** from 0.72 to 0.68. Respiratory amplitude does not explain it.
- **4 (recovery times change little): right.** They are 6 s and 10 s longer.

## What this does and does not show

**What it shows.** The paper's main findings do not depend on whether respiration is modelled. That is useful whatever we decide: it answers a likely question from a reviewer.

**What it does not show.**
- **That M4 separates the two drives better in real recordings.** The findings hold about equally with both models. The evidence for more accurate states and τ_p comes from simulation.
- **That the uncertainty of the states is right.** In simulation the coverage of the intervals is no better than M3's (`variants`).
- **That it was chosen independently of these data.** M4 was selected with 120 of the 263 exercise recordings. PRCP, Fantasia and the blockade were not used.
- **The pipeline steps listed as not covered.**

## Reproducing it

```bash
Rscript experiments/m4_adoption/shadow.R M4        # 3 min on 7 cores
Rscript experiments/m4_adoption/shadow.R M3        # 3 min; needs results/ of the published pipeline
Rscript experiments/m4_adoption/compare.R          # the criteria
Rscript experiments/m4_adoption/multistart.R       # 1 min; C7
Rscript experiments/m4_adoption/decompose.R        # 15 s; what each piece gives
```

Outputs go in `_out/`, which git ignores.
