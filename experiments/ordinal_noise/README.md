# Can the ordinal anchor be made less noisy, and is its drift physiological?

> **Short answer (2026-11-23).**
> - **The drift is an artifact.** The ordinal anchor's within-person drift follows beat-scale time irreversibility of the RR, which our training simulations did not contain, not heart rate or physiology. The anchor even rises during tilt, the wrong direction.
> - **Noise can be reduced, at a cost.** Penalising sensitivity to irreversibility, and training on irreversible simulations, makes the anchor as stable as our production anchor. But it then stops responding to atropine.
> - **No best of both.** We found no RR-only ordinal anchor that is both stable and drug-responsive.
>
> This also withdraws the claim, from `experiments/ordinal`, that the ordinal anchor behaves "more physiologically" under blockade. The production anchor stays. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (λ_P, anchor, W/O, ICC, variogram) are explained in [`experiments/README.md`](../README.md#glossary).

## Starting point

The ordinal anchor O (an elastic net on ordinal-pattern features) varies within subject:
- in simulation, where λ is constant across windows, its within-subject SD of ln λ is 0.29 (W, the wavelet anchor: 0.16);
- in real Fantasia windows it is 0.74 (W: 0.19), and pooling adjacent windows does not reduce it.

So about 85% of the real within-subject variance is not sampling noise but a slow drift. Two questions follow:
- **A.** Is the drift physiological signal or an artifact?
- **B.** Can the part that is estimator noise be reduced?

## Design (fixed before the first run)

### A. Diagnosis (`diag.R`)

**A1, tilt (PRCP, 10 recordings, the pipeline's 40 maneuvers).** We compute anchors on the RR of the baseline window (180 s before onset), the tilt window (onset + 30 s to the return) and the recovery window (return + 30 s to the end of the analysis window).
- Score: share of maneuvers with λ lower in tilt than at baseline, the median Δ ln λ, and the share that comes back up in recovery, for W and O.
- Vagal withdrawal during tilt predicts a fall in λ.

**A2, drift over a 2-hour rest (Fantasia, 40 subjects).** Anchors on consecutive 5-min segments over the whole recording.
- Variogram: RMS of the within-subject difference of ln λ at lags of 5, 10, 20, 40 and 80 min.
- Sampling noise gives a flat variogram; drift gives one that rises with lag.

**A3, correlates of the drift (same segments, demeaned within subject).** Correlation of Δ ln λ_O with:
- Δ mean heart rate (physiology);
- Δ ordinal irreversibility (O_asym_d1, O_irr_d1; a candidate artifact, since the training simulations are reversible);

and partial correlations of each controlling for the other.

**Reading of A.**
- **Physiological** if O falls during tilt in ≥ 70% of maneuvers, more consistently than W, and its drift follows heart rate more than irreversibility.
- **Artifact** if it follows irreversibility rather than heart rate and does not track tilt.

### B. Noise reduction (`train.R`)

**Training and test simulations.** Groups of 3 independent 420-s windows sharing the parameters (generator as in `experiments/features`: `draw_truth`, half with a respiratory oscillator).
- Training: "onoise-train", 500 groups.
- Test: "onoise-test", 200 groups.

**Models**, all on the O features and their squares, standardized:

| Model | Description |
|---|---|
| O_base | The existing model of `experiments/ordinal` (elastic net trained on the 1000 single-window simulations) |
| B1, invariance | Penalized least squares, ‖y − Xβ‖² + λ‖β‖² + γ Σ_groups ‖X_w β − X̄_g β‖²: the extra term penalizes predictions that differ across windows of the same truth. λ by group cross-validation at γ = 0; γ ∈ {0, 1, 3, 10, 30, 100} |
| B2, stable subset | The same learner on the low-variance features only: PE of orders 3 and 4 at delays 1 and 2, and the monotone-pattern probabilities (up-up + down-down) at delays 1, 2, 4 and 8 |
| B3, irreversible training | Groups simulated with a vagal drive that has sudden negative jumps (compound Poisson, 0.3 jumps/s, exponential sizes, a share w ~ U(0, 1) of the vagal noise variance), which makes the RR time-irreversible, as in real data. "onoise-irr-train", 500 groups; tested on "onoise-irr-test", 200 groups, and on the reversible test set |

**Scores on the test groups.** Median |ln error| (accuracy) and within-group SD of ln λ (stability).

**Real data, every B model and W.**
- Fantasia 5-min segments: within-subject SD at a 10-min lag, and the variogram.
- Blockade: λ in saline vs atropine (median ratio; collapse expected).
- Tilt: share of maneuvers with λ falling.

**Success.** A B model is "less noisy" if all of the following hold:
- in simulation, its within-group SD is ≤ 0.20 (from 0.29) with an accuracy loss ≤ 10% (median error ≤ 0.74);
- on real data, its within-subject SD at 10 min is lower than O_base's;
- it keeps the blockade collapse (atropine/saline λ ≤ 0.2);
- it keeps tilt tracking (share falling ≥ O_base's − 0.1).

**Predictions.**
- A: tilt is tracked by O better than by W, and the drift correlates with both heart rate and irreversibility.
- B1 and B2 reduce the simulated noise to about 0.2 at a small accuracy cost, but leave the real drift.
- B3 reduces the real drift only if the drift is driven by irreversibility.

## Files

`lib.R`, `diag.R`, `train.R`, `real.R`. Outputs go in `_out/` (git-ignored). Run from the repository root.

## Log

- 2026-11-23: simulator check. Ordinal asymmetry at delay 1 is −0.001 at w = 0, 0.073 at w = 0.5 and 0.256 at w = 1; real data are 0.03–0.08, so training uses w ~ U(0, 0.8). All scripts ran once.

## Results (2026-11-23)

### A. Diagnosis: the drift is an artifact, not physiology

| | W | O_base |
|---|---|---|
| Tilt: share of maneuvers with λ falling (60 maneuvers) | 0.75 | **0.31** |
| Tilt: median Δ ln λ | −0.40 | **+0.66** |
| Fantasia variogram (RMS), 5 / 10 / 20 / 40 / 80 min | 0.27 / 0.28 / 0.28 / 0.31 / 0.37 | 1.08 / 1.04 / 1.11 / 1.16 / 1.29 |
| Partial r of Δ ln λ with heart rate, given irreversibility | −0.12 | −0.03 |
| Partial r of Δ ln λ with ordinal asymmetry, given heart rate | 0.07 | **−0.49** |

- The ordinal anchor **rises** during tilt (in slow tilts, rapid tilts and stand-ups alike), against the vagal withdrawal.
- Its window-to-window variation is mostly noise at 5 min (a nearly flat variogram), plus a small drift.
- That variation follows the beat-scale time irreversibility of the RR, which the training simulations did not contain, and not heart rate.

### B. Noise reduction (test groups of 3 windows)

Error is the median |ln error|; "wsd" is the within-group SD of ln λ; "asym slope" is the slope of the error on O_asym_d1 (sensitivity to irreversibility).

| Model | Reversible test: error | Reversible test: wsd | Irreversible test: error | Irreversible test: wsd | Irreversible test: asym slope |
|---|---|---|---|---|---|
| O_base | 0.796 | 0.272 | 0.755 | 0.534 | −15.2 |
| B1, γ = 0 | 0.724 | 0.308 | 0.708 | 0.504 | −13.6 |
| B1, γ = 3 | 0.778 | 0.172 | 0.653 | 0.250 | −7.5 |
| B1, γ = 10 | 0.830 | 0.101 | 0.652 | 0.137 | −5.6 |
| B1, γ = 100 | 0.889 | 0.020 | 0.729 | 0.025 | −4.9 |
| B2 stable, γ = 0 | 0.728 | 0.231 | 0.611 | 0.254 | −3.6 |
| B3 irreversible training, γ = 0 | 0.718 | 0.271 | **0.582** | 0.297 | **−1.2** |
| B3, γ = 10 | 0.833 | 0.086 | 0.626 | 0.098 | −2.7 |
| B3 stable, γ = 10 | 0.829 | 0.077 | 0.630 | 0.084 | −3.0 |

**Real data.** Tilt: share of maneuvers with λ falling and median Δ ln λ. Fantasia: variogram and partial r. Blockade: median λ ratio to saline.

| Anchor | Tilt: falls | Tilt: Δ | Drift 5 min | Drift 80 min | r(HR \| asym) | r(asym \| HR) | Atropine | Double | Propranolol | Fantasia median λ |
|---|---|---|---|---|---|---|---|---|---|---|
| W | **0.75** | −0.40 | 0.27 | 0.37 | −0.12 | 0.07 | 0.26 | 0.61 | 0.86 | 1.94 |
| O_base | 0.31 | +0.66 | 1.08 | 1.29 | −0.03 | −0.49 | **0.01** | 0.11 | 0.98 | 0.86 |
| B1, γ = 3 | 0.49 | 0.00 | 0.48 | 0.59 | −0.03 | −0.32 | **0.16** | 0.47 | 0.75 | 1.20 |
| B1, γ = 10 | 0.39 | +0.10 | 0.25 | 0.32 | 0.00 | −0.23 | 0.49 | 0.73 | 0.83 | 1.46 |
| B2 stable, γ = 0 | 0.34 | +0.31 | 0.42 | 0.53 | 0.08 | −0.03 | 0.22 | 0.73 | 1.15 | 1.37 |
| B3, γ = 0 | 0.32 | +0.44 | 0.49 | 0.57 | 0.12 | −0.10 | 0.82 | 1.69 | 0.87 | 1.83 |
| B3, γ = 10 | 0.29 | +0.24 | **0.16** | **0.18** | 0.16 | −0.02 | 1.15 | 1.32 | 0.96 | 1.94 |
| B3 stable, γ = 10 | 0.19 | +0.23 | 0.15 | 0.18 | 0.14 | 0.02 | 1.11 | 1.39 | 0.95 | 1.91 |

### Against the success criteria

| Criterion | B1, γ = 3 | B3, γ = 10 |
|---|---|---|
| Simulated wsd ≤ 0.20 with error ≤ 0.74 | wsd 0.172; error 0.778 (≤ O_base, below the 0.74 bound only in the irreversible test, 0.653) | wsd 0.086; error 0.833 (**fail**) |
| Real drift below O_base's | pass (0.48 vs 1.08) | pass (0.16, below W's 0.27) |
| Blockade collapse (atropine/saline ≤ 0.2) | pass (0.16) | **fail** (1.15) |
| Tilt (share falling ≥ O_base − 0.1) | pass (0.49) | pass (0.29) |

## What this does and does not show

1. **Yes, it can be made less noisy, but stability and drug response trade off.**
   - The invariance penalty and irreversible training work as intended. B3, γ = 10 is as stable as the wavelet anchor (drift 0.16 vs 0.27), insensitive to irreversibility, and at the wavelet's level on real data (median λ 1.94).
   - But it no longer responds to atropine (ratio 1.15) or to tilt.
   - B1, γ = 3 is the intermediate point. It halves the noise (1.08 → 0.48), keeps the atropine collapse (0.16) and is neutral in tilt. It is still twice as noisy as W and tilt-blind.
2. **The base ordinal anchor's "physiological" blockade behaviour was largely an artifact.**
   - As the anchor is made insensitive to irreversibility, the atropine collapse disappears: 0.01 (base) → 0.16 → 0.49 → 0.82 → 1.15.
   - Atropine changes the ordinal statistics of the RR (irreversibility and pattern entropy) in ways the reversible model does not represent. The base anchor read that change as a fall in λ.
   - The same sensitivity makes it rise in tilt, the wrong direction, and drift at rest.
3. **"Best of both worlds" was not reached.** No RR-only ordinal anchor was found that is both as stable as W and responsive to the drugs.
   - The wavelet anchor remains the only one that falls in tilt (75%) and falls under atropine (0.26) while staying stable.
   - Its simulated accuracy is poor, so it is not a validated vagal ratio either.
4. **Consequence for the planned sensitivity analysis in the revision.**
   - Still valid: the downstream sensitivity analysis (the paper's findings unchanged with the base ordinal anchor) remains a valid robustness check.
   - Withdrawn: the claim that the ordinal anchor behaves "more physiologically on blockade". It reflects sensitivity to irreversibility.

## Reproducing it

```bash
Rscript experiments/ordinal_noise/diag.R    # A, diagnosis
Rscript experiments/ordinal_noise/train.R   # B, noise reduction (simulations)
Rscript experiments/ordinal_noise/real.R    # B, real data
```
