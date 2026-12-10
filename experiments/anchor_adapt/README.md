# Can a respiration-aware or pooled anchor beat the production anchor?

> **Short answer (2026-11-23).** No. We tried two ideas, and neither works; the production anchor stays.
> - **A spectral partition that follows the respiratory frequency estimated from the RR itself.** It fails because the RR does not reveal the respiratory frequency reliably, and because it misfires when respiratory modulation is absent (atropine).
> - **Pooling or combining anchors over several windows** to tame the instability of the ordinal anchor of `experiments/ordinal`. It fails because that instability is a slow drift within the recording, not window-to-window noise.
>
> A side finding matters for interpretation: the most stable anchor (ours) is the least accurate in simulation, so stability is not validity. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (λ_P, anchor, W/O anchors, M3, SD_p, SD_s, ICC) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

Our production anchor splits the wavelet spectrum with a crossover fixed at 0.10 Hz. When a person breathes slowly, the respiratory oscillation (which is vagally mediated) falls below that crossover and is counted as sympathetic. Separately, the ordinal anchor of `experiments/ordinal` was more accurate in simulation but too noisy within a person. We asked:

1. **AW, respiration-adaptive wavelet partition.** Does a partition that follows the respiratory frequency, estimated from the RR itself, beat the production partition, whose crossover is fixed at 0.10 Hz?
2. **Pooling and combination.** Do the following reduce the within-subject noise that sank the ordinal anchor while keeping its accuracy and robustness?
   - pooling an anchor over several windows of the same subject (mean of ln λ; empirical-Bayes shrinkage);
   - combining the ordinal anchor with the calibrated wavelet anchor.

## Methods

**AW (`lib.R`).**
- It uses the same global wavelet spectrum and logistic weights as the engine (`extract_spectral_priors`). With AW off it reproduces the production anchor exactly.
- The respiratory frequency f_r is the largest positive residual of ln power on ln f within 0.06–0.40 Hz (the spectral peak above the 1/f trend).
- The vagal weight becomes max(w_vagal, g(f)), with g a Gaussian bump of SD max(0.03, 0.3 f_r) Hz centred on f_r; the sympathetic weight is 1 − that.
- In normal breathing (f_r in HF) nothing changes. In slow breathing, the respiratory peak inside LF is counted as vagal.

**Combination C.**
- Out-of-fold linear stacking on the 1000 simulations of `experiments/features`: ln λ ≈ a + b·ln λ_W + c·ln λ_O, with λ_O the out-of-fold ordinal anchor from `experiments/ordinal`.
- This is the precision-weighted combination of the ordinal anchor and the calibrated wavelet anchor. C_AW uses AW instead of W.

**Pooling.**
- For K windows of a subject, we take the anchor as the mean of ln λ over the windows.
- EB: shrinkage of that mean towards the sample mean, with factor B = τ²/(τ² + σ_w²/K), where τ² and σ_w² are estimated from the subjects at hand.

## Design (fixed before the first run)

**Simulations (`sim.R`).** Generators as in `experiments/features` (`draw_truth`, `simulate_one`): half the model, half with a respiratory oscillator; truth λ_eff.
- **T1, the 1000 simulations of `experiments/features`** (same seeds): out-of-fold median |ln error| of W, AW, O, C and C_AW.
- **T2, slow breathing:** 300 new simulations with the oscillator at f ~ U(0.06, 0.14) Hz (seeds "adapt-slow"): W, AW, O, C and C_AW. These are out of distribution for the learned anchors.
- **T3, multi-window:** 300 new simulated subjects (seeds "adapt-subj"), each with 4 independent 420-s windows and the same parameters (half with the oscillator), at 0% and 3% artifacts.
  - Anchors W, AW, O, C and C_AW at K = 1, 2 and 4 windows; raw mean and EB.
  - Score: median |ln error| against the truth.

**Real data (`real.R`; fresh Fantasia windows never used for the anchor).**
- **R1, test–retest.** Fantasia windows J (0–600 s), G (1800–2400 s), H (2400–3000 s) and I (3000–3600 s).
  - Single-window reliability: G vs H.
  - Pooled reliability (K = 2): mean of (J, G) vs mean of (H, I).
  - Scores: ICC of ln λ and within-subject SD.
- **R2, blockade** (all 81 segments, plus the one session paced at 0.1 Hz).
  - λ by condition, the M3 ratios to saline with each anchor, and the estimated f_r.
  - Criterion as before: atropine SD_p < 0.3; SD_s moving towards 1; propranolol SD_p not raised.
  - Paced 0.1 Hz: AW should raise λ relative to W in saline.

**Decision rules.**
- **AW replaces W** if all of the following hold:
  - T1 error ≤ 1.02 × W;
  - T2 error ≤ 0.80 × W;
  - R1 single-window ICC ≥ W − 0.05;
  - R2: atropine SD_p < 0.3 and the atropine SD_s ratio ≥ W's, in both breathing modes.
- **A pooled or combined anchor informs** if its best version at K = 2 meets all of the following:
  - T3 error ≤ 0.80 × pooled W at K = 2;
  - error increase from 0% to 3% artifacts ≤ 10%;
  - R1 pooled ICC ≥ pooled W ICC − 0.05;
  - R1 pooled within-subject SD ≤ 1.5 × pooled W's.

**Predictions.**
- P1: AW ≈ W in T1, better in T2, and the same as W in normal breathing.
- P2: pooling halves the within-subject variance at K = 2 for every anchor; it does not change the ranking of their noise.
- P3: C sits between O and W: more stable than O and more accurate than W.

## Files

`lib.R`, `sim.R`, `real.R`. Outputs go in `_out/` (git-ignored). Run from the repository root.

## Log

- 2026-11-23: checks and run.
  - W from `anchor_variants()` equals `extract_spectral_priors()$energy_ratio` exactly; AW = W when f_r lies in HF.
  - `sim.R` and `real.R` ran once with no change to the design.
  - Added for reading (not pre-registered): the within-subject correlation of each anchor's window-to-window changes with heart rate (Fantasia).

## Results (2026-11-23)

### T1. In distribution (1000 simulations): out-of-fold median |ln error|

| Anchor | All | Model | Oscillator |
|---|---|---|---|
| W, production | 1.087 | 1.032 | 1.170 |
| AW, respiration-adaptive | 1.124 | 1.087 | 1.153 |
| O, ordinal | **0.675** | 0.778 | 0.608 |
| C = 0.21 − 0.17·ln W + 0.84·O | 0.685 | 0.835 | 0.588 |
| C_AW | 0.686 | 0.815 | 0.577 |

The stacking weight of the wavelet anchor is **negative** once the ordinal anchor is known, so W adds nothing to O in simulation.

### T2. Slow breathing (respiration 0.06–0.14 Hz, 300 simulations): median |ln error| (bias)

| W | AW | O | C | C_AW |
|---|---|---|---|---|
| 0.79 (−0.36) | 0.92 (+0.14) | 0.66 (+0.22) | **0.60 (+0.17)** | 0.61 (+0.17) |

- AW removes W's downward bias but overshoots, and its error is larger.
- The respiratory frequency is found within 0.02 Hz in only 48% of these simulations (median error 0.021 Hz).

### T3. Four windows per simulated subject: median |ln error| against the truth (raw mean; EB in brackets)

| Anchor | Artifacts | K = 1 | K = 2 | K = 4 | Within-subject SD of ln λ |
|---|---|---|---|---|---|
| W | 0% | 1.00 | 1.07 (1.06) | 1.07 (1.07) | 0.16 |
| W | 3% | 1.09 | 1.08 | 1.08 | 0.18 |
| AW | 0% | 1.12 | 1.15 (1.00) | 1.19 | 0.61 |
| O | 0% | 0.73 | 0.70 (0.73) | 0.71 | 0.29 |
| O | 3% | 0.72 | 0.72 | 0.74 | 0.27 |
| C | 0% | 0.72 | 0.70 (0.74) | 0.73 | 0.25 |
| C | 3% | 0.80 | 0.76 | 0.79 | 0.23 |
| C_AW | 0% | 0.71 | 0.68 (0.72) | 0.71 | 0.26 |
| C_AW | 3% | 0.81 | 0.75 | 0.78 | 0.24 |

**Pooling does not improve accuracy for any anchor.** The error is dominated by a per-subject bias of the anchor (its mapping from spectrum or patterns to λ), not by window-to-window noise. EB shrinkage does not help either.

### R1. Test–retest, fresh Fantasia windows (40 subjects)

Single = windows G vs H; pooled = the mean of (J, G) vs the mean of (H, I).

| Anchor | ICC single | Within-subject SD single | ICC pooled | Within-subject SD pooled | Median λ | Within-subject correlation of Δ ln λ with Δ heart rate |
|---|---|---|---|---|---|---|
| W | **0.88** | **0.19** | **0.88** | **0.20** | 2.02 | −0.15 |
| AW | 0.47 | 0.50 | 0.52 | 0.42 | 2.55 | −0.15 |
| O | 0.70 | 0.74 | 0.73 | 0.73 | 1.02 | −0.27 |
| C | 0.68 | 0.62 | 0.70 | 0.61 | 1.05 | −0.26 |
| C_AW | 0.70 | 0.63 | 0.72 | 0.61 | 1.13 | −0.26 |

- In real data, pooling two windows does **not** lower the within-subject SD of the ordinal anchors (0.74 → 0.73).
- Their variation is therefore not sampling noise but a slow drift over the 1-h rest recording.
- That drift follows heart rate in the physiological direction (faster heart rate, lower λ) only weakly (r = −0.27).
- The respiratory frequency estimated from the RR is below 0.15 Hz in 29% of resting windows, which is implausible for spontaneous breathing. The detector often picks an LF peak.

### R2. Blockade (anchors with M3 refitted)

**λ by condition** (median, spontaneous breathing):

| Condition | W | AW | O | C | C_AW |
|---|---|---|---|---|---|
| Saline | 4.57 | 5.07 | 1.13 | 1.03 | 1.11 |
| Atropine | 1.02 | **10.53** | 0.02 | 0.04 | 0.03 |
| Double blockade | 4.13 | 4.13 | 0.10 | 0.12 | 0.13 |
| Propranolol | 3.69 | 5.70 | 0.73 | 0.69 | 0.75 |

**Ratio to saline** (geometric mean):

| Anchor | Atropine SD_p (spont / paced) | Atropine SD_s (spont / paced) | Propranolol SD_p (spont) |
|---|---|---|---|
| W | 0.16 / 0.18 | 0.26 / 0.36 | 1.42 |
| AW | 0.17 / 0.19 | **0.15 / 0.26** | 1.42 |
| O | 0.06 / 0.06 | 0.40 / 0.68 | 1.29 |
| C | 0.08 / 0.06 | 0.37 / 0.58 | 1.21 |
| C_AW | 0.08 / 0.06 | 0.38 / 0.61 | 1.30 |

- **AW fails under atropine.** With the vagal oscillation gone, the detector locks onto residual noise, the bump assigns it to the vagal branch, and λ rises tenfold, which is the wrong direction.
- **Paced 0.1 Hz session (one subject).** The detector found f_r = 0.171 Hz, not 0.1. In saline, W already gives a high λ (7.97) and AW changes little (8.11).

## Decision

| Criterion | AW | Best pooled/combined (C_AW, K = 2) |
|---|---|---|
| T1 error ≤ 1.02 × W | **fail** (1.124 vs 1.109) | — |
| T2 error ≤ 0.80 × W | **fail** (0.92 vs 0.63) | — |
| T3 error ≤ 0.80 × pooled W | — | pass (0.68 vs 0.85) |
| Error increase at 3% artifacts ≤ 10% | — | pass, barely (+9.8%; C +8%, O +2%) |
| Test–retest ICC ≥ reference − 0.05 | **fail** (0.47 vs ≥ 0.83) | **fail** (0.72 vs ≥ 0.83) |
| Within-subject SD ≤ 1.5 × pooled W | — | **fail** (0.61 vs ≤ 0.30) |
| Blockade (SD_s under atropine ≥ W) | **fail** (0.15/0.26 vs 0.26/0.36) | pass (0.38/0.61) |

**Neither strategy works. The production anchor stays.**

## What this does and does not show

1. **The respiration-adaptive partition fails for three reasons.**
   - **The RR does not reveal the respiratory frequency reliably.** f_r falls below 0.15 Hz in 29% of resting windows, it was wrong in the 0.1-Hz paced session, and in slow-breathing simulations it is within 0.02 Hz only half the time.
   - **Correcting the respiratory band does not calibrate the ratio.** The wavelet ratio is not V_p/V_s, so moving one band changes its error but does not reduce it.
   - **Without respiratory modulation it misfires.** Under atropine it assigns noise to the vagal branch.

   A respiration-adaptive partition needs a measured respiration signal, not an RR-derived one.
2. **Pooling cannot fix the ordinal anchor's instability**, because the instability is not window noise.
   - In simulation, accuracy does not improve with more windows: the per-subject bias dominates.
   - In real data, the ordinal anchor drifts within a 1-h rest recording, and pooling adjacent windows does not cancel the drift.
   - The drift correlates only weakly with heart rate (−0.27). It is either real slow state change or the features moving off the training distribution (beat-scale irreversibility, `experiments/ordinal` R3), and the data cannot separate the two.
3. **The combination C is a compromise, not an improvement.**
   - It is more stable than O (within-subject SD 0.62 vs 0.74) and best in slow breathing (0.60).
   - It keeps O's physiological blockade behaviour.
   - But it is far from W's stability (0.19), and in simulation it is no more accurate than O.
4. **Stability is not validity.**
   - The wavelet anchor is the most reliable across windows (ICC 0.88) and the least accurate in simulation (error 1.09, negative R²), and it does not collapse under atropine.
   - Its stability probably reflects a stable individual spectral shape that is not the vagal/sympathetic variance ratio.
   - Whether to prefer a stable but uninformative anchor or a responsive but noisy one depends on the use. For between-subject comparisons, stability matters; for pharmacological contrasts, the ordinal anchor behaves better.
5. **What remains:**
   - external information (measured respiration, intrinsic rate, larger blockade sets);
   - a simulation-based estimator trained on a simulator that reproduces the real departures (irreversibility, drift, artifacts), validated on blockade data with more subjects.

   `experiments/resp_input` later used measured respiration directly.

## Reproducing it

```bash
Rscript experiments/anchor_adapt/sim.R
Rscript experiments/anchor_adapt/real.R
```
