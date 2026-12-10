# Can ordinal patterns (permutation entropy, AAPE) inform or replace the spectral anchor?

> **Short answer (2026-11-23).** Not by our pre-registered rule, though some gates were missed narrowly.
> - **Robustness:** an anchor learned from ordinal-pattern statistics is the first learned anchor that survives artifacts and non-stationarity.
> - **Within-person stability:** it fails here. Its value moves by a factor of e^0.87 between two 10-minute windows of the same person, against e^0.26 for our production anchor.
> - **Blockade:** it seemed to behave more physiologically than any earlier anchor. A follow-up (`experiments/ordinal_noise`) showed that this was largely an artifact of beat-scale time irreversibility.
> - **The paper's findings:** re-running the main pipeline with this anchor in place of ours leaves them unchanged (tilt 10/10, every aging contrast, exercise recovery). We keep that as a sensitivity analysis for the revision.
>
> Nothing in this folder changes the published model, pipeline or manuscript.

Terms (λ_P, anchor, M3, x_s, coverage, ICC, IAAFT) are explained in [`experiments/README.md`](../README.md#glossary).

## Question

Can ordinal rank motifs, permutation entropy (PE) or amplitude-aware permutation entropy (AAPE) **inform** the spectral anchor λ_P = V_p/V_s, or even **replace** it?

Builds on `experiments/features`, which already includes PE of orders 3 and 4 at delays 1 and 2. On its 1000 simulations, the out-of-fold median |ln error| of λ was:

| Anchor | Median abs ln error |
|---|---|
| Production wavelet anchor | 1.087 |
| Constant | 0.843 |
| Scale-free spectral features (Sf) | 0.746 |
| M3 likelihood profile | 0.658 |
| Entropy + geometry + DFA (E + Gf + F) | 0.550 |
| Best combination | 0.512 |

## Theory (why a gain, if any, is as an estimator)

- **Ordinal statistics depend only on the autocorrelation in a Gaussian process.**
  - Order-3 pattern probabilities at delay d depend only on ρ(d) and ρ(2d). For example, P(monotone) = 1/2 + arcsin(r)/π, with r = (2ρ1 − ρ2 − 1)/(2(1 − ρ1)) (Bandt & Shiha 2007).
  - Under SPARK, ordinal statistics therefore carry no information beyond the second-order structure, which the likelihood already uses.
- **Replacing the anchor by model-based inversion** (matching observed pattern frequencies to those implied by the M3 autocorrelation) is dominated by the M3 likelihood profile, which was worse than learned summaries (0.658). We did not build it.
- **"Replace" therefore means:** a learned (amortized) ordinal anchor used instead of the wavelet anchor.
- **What ordinal statistics can add:**
  - **Robustness.** They are rank-based, invariant to monotone transforms (RR vs rate), and insensitive to amplitude outliers such as ectopic beats and missed detections.
  - **Time irreversibility**, a non-Gaussian feature of real RR. The model is reversible, so a model-trained learner cannot use it.

## Ordinal features (set O, `lib.R`)

| Feature | Delays | Count |
|---|---|---|
| Order-3 motif frequencies (6 patterns) | 1, 2, 4, 8 | 24 |
| Normalized PE, order 3 | 1, 2, 4, 8 | 4 |
| Normalized PE, order 4 | 1, 2, 4, 8 | 4 |
| AAPE, orders 3 and 4, A = 0.5 (Azami & Escudero 2016) | 1, 2 | 4 |
| Ordinal irreversibility: P(up-up) − P(down-down), and Σ over the 3 mirror pairs of \|p(π) − p(reversed π)\| | 1, 2, 4, 8 | 8 |

All are scale-free. The sub-set "PE only" (O_pe: the 8 PE values) separates PE from the full motif distribution.

## Design (fixed before the first run)

**Learner.** As in `experiments/features`: elastic net (α 0.5, features and their squares) on the same 1000 simulations (same seeds; half with an unmodelled respiratory oscillator), predicting ln λ_eff.

**Q1, in distribution.** Out-of-fold median |ln error| and R² for: O_pe, O, O + Sf, O + E + Gf + F, and O + Sf + E + Gf + F. They are compared with the features-experiment table.

**Q2, robustness to artifacts.** Anchors are trained on all 1000 clean simulations (`train_full`) and applied to 300 new simulations (seeds "ordinal-art i", same generator).
- Corruption: 0%, 1% and 3% of the intervals multiplied by 1.7 or 0.45, the pipeline's artifact model (`sim_ext`).
- Anchors: wavelet (production, computed on the corrupted series), Sf, E + Gf + F, O_pe, O, O + E + Gf + F.
- Score: median |ln error|, and its increase from 0% to 3%.

**Q3, out of distribution (non-stationary).** The same clean-trained anchors applied to 100 `sim_regime` recordings per scenario (seeds "ordinal-ood"), with λ_P = lp, no oscillator, and parameters inside the training ranges.
- Scenarios: rest, regime (tilt-like), exercise.
- Score: median |ln error| and the median signed error (bias), since the feature anchor of M4b collapsed λ in exercise.

**Q4, effect on the states.** M3 refitted on the 1000 simulations with the O and O + Sf + E + Gf + F out-of-fold anchors, as Q2a of the features experiment: RMSE, coverage and correlation of x_s, and the share error. Compared with the wavelet and oracle rows.

**Real data (descriptive; `real.R`).**
- R1, blockade (Lancaster, 81 segments), with the clean-trained O and O + E + Gf + F anchors: λ by condition, and the M3 ratios to saline. Criterion as in the features experiment: atropine SD_p < 0.3, SD_s moving towards 1, propranolol SD_p not raised.
- R2, test–retest: the ICC of ln λ between Fantasia windows A and B (600–1200 s vs 1200–1800 s), for each anchor.
- R3, irreversibility: the share of Fantasia/PRCP/exercise analysis windows with ordinal irreversibility outside the 95% range of the 1000 model simulations, as context.

**Predictions.**
- P1: O alone ≈ E + Gf + F (PE4 was already a driver), with median error 0.50–0.65; adding O to the best set improves it by < 5%.
- P2: under 3% artifacts, O and O_pe degrade less than the wavelet anchor and the Sf learner.
- P3: every learned anchor, O included, is biased downward in exercise (as M4b), and O is not better than E + Gf + F there.
- P4: no prediction for the blockade.

**Decision rule.**
- **O informs the anchor** if adding it to the best set cuts the Q1 error by ≥ 5%, **or** if it is clearly more robust (Q2: at 3% artifacts, its error is ≥ 20% lower than that of every non-ordinal anchor).
- **O can replace the wavelet anchor** only if it beats the wavelet anchor in Q1, Q2 and Q3 (error and |bias|), and it meets the blockade criterion and has test–retest ICC ≥ the wavelet's.

## Files

`lib.R` (ordinal features), `sim.R` (Q1–Q4), `real.R` (R1–R3), `downstream.R` and `compare_downstream.R` (the paper's pipeline with the ordinal anchor). Outputs go in `_out/` (git-ignored). Run from the repository root.

## Log

- 2026-11-23: unit checks.
  - In white noise, normalized PE = 1.00.
  - In AR(1), ρ = 0.5, the monotone-pattern probability is 0.4191 against 0.4196 in theory.
  - Each pattern's time-reversed code was checked.
- 2026-11-23: `sim.R` and `real.R` ran once, without changes to the design.
- Added for reading Q3 (not pre-registered): the constant anchor (training median, λ = 1.84) and the rank correlation of each anchor with the truth.

## Results (2026-11-23)

### Q1. In distribution: out-of-fold median |ln error| (R²), same 1000 simulations and folds as `experiments/features`

| Anchor | All | Model | Oscillator |
|---|---|---|---|
| Production wavelet | 1.087 (−0.47) | 1.032 | 1.170 |
| Constant | 0.843 (0.00) | 1.017 | 0.734 |
| Sf, scale-free spectral | 0.746 (0.09) | 0.922 | 0.639 |
| O_pe, PE only (8 values) | 0.742 (0.15) | 0.800 | 0.677 |
| **O, full ordinal set** | **0.675 (0.19)** | 0.778 | 0.608 |
| O + Sf | 0.595 (0.37) | 0.672 | 0.527 |
| E + Gf + F | 0.550 (0.44) | 0.625 | 0.475 |
| O + E + Gf + F | 0.545 (0.44) | 0.628 | 0.486 |
| O + Sf + E + Gf + F | 0.545 (0.45) | 0.621 | 0.484 |
| Sf + E + Gf + F (best of the features experiment) | 0.530 (0.45) | 0.616 | 0.477 |

- The full motif distribution beats PE alone (0.675 vs 0.742) and the spectral ratios, but not the entropy, geometry and DFA set.
- Adding O to the best set does not help (0.545 vs 0.530).
- Largest coefficients: PE of order 3 and 4 at delay 1, the order-3 motifs at delays 2 and 4, and the asymmetry terms.

### Q2. Robustness to artifacts (300 new simulations; anchors trained on clean simulations): median |ln error|

| Anchor | 0% | 1% | 3% |
|---|---|---|---|
| Production wavelet | 1.020 | 1.126 | 1.149 |
| Sf | 0.673 | 0.675 | 0.739 |
| E + Gf + F | 0.582 | **3.679** | **4.673** |
| O + E + Gf + F | 0.571 | **3.285** | **4.141** |
| O_pe | 0.693 | 0.704 | 0.735 |
| O | 0.716 | 0.709 | 0.745 |

- The best clean anchors (entropy, Poincaré, DFA) collapse with 1% of ectopic-like intervals: an error factor of e^3.7 ≈ 40. Sample entropy, SD1/SD2 and DFA α1 are dominated by a few large jumps.
- The ordinal anchors do not move; neither do the spectral ratios (Sf).

### Q3. Out of distribution (non-stationary; 100 per scenario; λ_P within the training range): median |ln error| (median signed error)

| Anchor | Rest | Regime | Exercise | Spearman with truth (rest / regime / exercise) |
|---|---|---|---|---|
| Constant (training median) | 0.29 (−0.29) | 0.37 (−0.37) | 0.32 (−0.32) | — |
| Production wavelet | 0.66 (−0.66) | 0.77 (−0.77) | 0.70 (−0.70) | — |
| Sf | 0.18 (0.01) | 1.76 (−1.76) | **4.13 (−4.13)** | — |
| E + Gf + F | 0.32 (0.08) | 1.34 (−1.34) | 0.65 (−0.36) | — |
| O + E + Gf + F | 0.32 (0.03) | 1.79 (−1.79) | **4.11 (−4.11)** | — |
| O_pe | **0.17 (−0.02)** | **0.22 (−0.02)** | **0.23 (−0.04)** | 0.24 / 0.14 / 0.16 |
| O | 0.21 (−0.03) | 0.24 (0.03) | 0.28 (−0.10) | 0.23 / 0.20 / 0.19 |

- Spectral and entropy-based learners collapse λ under non-stationarity, as the M4b anchor did: λ is divided by e^4 in exercise.
- The ordinal anchors stay unbiased and beat the constant, but their rank correlation with the true λ is weak (0.14–0.24). Most of their error is shrinkage towards the centre of the training prior, not information.

### Q4. M3 refitted with each anchor (1000 simulations; medians, coverage = mean)

| Anchor | abs ln err λ | Correlation x_s | RMSE x_s | Coverage x_s | Abs share error |
|---|---|---|---|---|---|
| Production wavelet | 1.087 | 0.615 | 1.246 | 0.853 | 0.099 |
| O | 0.675 | 0.628 | 1.189 | 0.873 | 0.070 |
| O + Sf + E + Gf + F | 0.545 | 0.632 | 1.177 | 0.880 | 0.067 |
| Sf + E + Gf + F | 0.530 | 0.629 | 1.176 | 0.881 | 0.067 |
| Oracle | 0 | 0.637 | 1.143 | 0.904 | 0.055 |

The O anchor recovers about 60% of the oracle's gain in x_s (RMSE, coverage, share). x_p is insensitive (RMSE 0.553–0.570).

### R1. Blockade (anchors trained on all clean simulations)

**λ_P by condition** (median, spontaneous breathing):

| Condition | Wavelet | E + Gf + F | O | O + E + Gf + F |
|---|---|---|---|---|
| Saline | 4.57 | 3.75 | 1.13 | 2.26 |
| Atropine | 1.02 | 0.59 | **0.02** | 0.03 |
| Double blockade | 4.13 | 5.53 | 0.10 | 0.12 |
| Propranolol | 3.69 | 4.98 | 0.73 | 3.80 |

**Ratio to saline** (geometric mean [95% CI]):

| Anchor | Atropine SD_p (spont / paced) | Atropine SD_s (spont / paced) | Propranolol SD_p (spont) |
|---|---|---|---|
| Wavelet | 0.16 / 0.18 | 0.26 [0.16, 0.40] / 0.36 [0.29, 0.44] | 1.42 [0.96, 2.06] |
| E + Gf + F | 0.13 / 0.14 | 0.33 / 0.48 | 1.45 |
| O | 0.06 / 0.06 | 0.40 [0.24, 0.66] / 0.68 [0.41, 1.08] | 1.29 [0.87, 1.98] |
| O + E + Gf + F | 0.07 / 0.05 | **0.70 [0.44, 1.04] / 0.90 [0.56, 1.41]** | 1.27 [0.89, 1.88] |

- With the ordinal anchors, λ collapses under atropine (vagal removal) and double blockade, and not under propranolol, as a vagal ratio should.
- The sympathetic-like SD keeps more of its variability under atropine than with any earlier anchor: O + E + Gf + F gives 0.70/0.90, with intervals that include 1.
- Caveats: n = 6–7, and the paced propranolol ratios are uninformative ([0.03, 1.26]).

### R2. Test–retest, Fantasia windows A vs B (40 subjects)

| Anchor | ICC of ln λ | Median λ | Within-subject SD of ln λ |
|---|---|---|---|
| Wavelet | **0.81** | 2.03 | **0.26** |
| E + Gf + F | 0.51 | 3.07 | 0.62 |
| O | 0.76 | 0.82 | 0.87 |
| O + E + Gf + F | 0.76 | 1.60 | 1.00 |

The ordinal anchor separates subjects almost as well (ICC 0.76), but it is three times noisier within subject. Its level on real data (median 0.82) is well below the wavelet's.

### R3. Ordinal irreversibility (share of analysis windows outside the 95% range of the model simulations)

| Data | n | Asymmetry, delay 1 | Irreversibility, delay 1 | Asymmetry, delay 2 |
|---|---|---|---|---|
| Fantasia | 40 | 0.68 | 0.60 | 0.38 |
| PRCP | 10 | 0.80 | 0.40 | 0.10 |
| Exercise | 263 | 0.46 | 0.33 | 0.17 |

Real RR is time-irreversible at beat scale (more up-up than down-down patterns; median asymmetry 0.03–0.08 against ±0.05 in the model). The real ordinal features therefore lie partly outside the training distribution.

### Predictions

- P1 (O ≈ E + Gf + F, error 0.50–0.65; < 5% gain when added): **partly**. O is worse (0.675), and the added gain is nil.
- P2 (O more robust than the wavelet and Sf): **supported against the wavelet and the entropy, geometry and DFA learners**; not against Sf, which is equally robust.
- P3 (all learned anchors biased downward in exercise, O no better than E + Gf + F): **refuted for O.** The ordinal anchors stay unbiased, while Sf and E + Gf + F collapse.

## Decision

| Criterion | Result |
|---|---|
| Informs: ≥ 5% Q1 gain when added to the best set | **fail** (0.545 vs 0.530) |
| Informs: ≥ 20% lower error at 3% artifacts than every non-ordinal anchor | **fail** against Sf (0.745 vs 0.739); passes against the wavelet (−35%) and E + Gf + F (−84%) |
| Replaces: beats the wavelet in Q1, Q2 and Q3 (error and \|bias\|) | pass (0.675 vs 1.087; 0.745 vs 1.149; 0.21–0.28 vs 0.66–0.77, bias ≤ 0.10 vs 0.66–0.77) |
| Replaces: blockade criterion | pass, and better than any earlier anchor |
| Replaces: test–retest ICC ≥ wavelet | **fail** (0.76 vs 0.81; within-subject SD 0.87 vs 0.26) |

**By the pre-registered rule, ordinal features neither inform nor replace the anchor.** They fail each gate narrowly, except the within-subject noise, which is large. Nothing is adopted.

## What this does and does not show

1. **The ordinal anchor is the first learned anchor that does not break.**
   - Entropy, Poincaré and DFA summaries are the most accurate on clean model data, but fail with 1% artifacts or under non-stationarity, where λ is divided by e^1.3–e^4.
   - Ordinal statistics are rank-based and lose little: error +4% at 3% artifacts, bias ≤ 0.10 in exercise.
   - If a learned anchor were ever adopted, the ordinal set (or ordinal + Sf) is the safe one to build it on.
2. **The information is the same as in the spectrum.** Ordinal patterns of a Gaussian process are functions of the autocorrelation. The full motif distribution adds over PE (0.675 vs 0.742), but adds nothing to the best set. Their advantage is robustness, not new information.
3. **On blockade the ordinal anchor behaves the most physiologically of all tried.**
   - λ collapses under atropine and double blockade, and not under propranolol.
   - The sympathetic-like amplitude survives atropine better (0.40–0.90 of saline against 0.26–0.36).
   - This is the direction the features experiment was looking for, with n = 7.
4. **Within-subject noise is the obstacle.**
   - Across two 10-min windows, ln λ of the ordinal anchor moves by a factor of e^0.87 within subject, against e^0.26 for the wavelet.
   - On real data its level is lower (median 0.82 vs 2.03), partly because real RR is time-irreversible at beat scale (R3) and so lies outside the simulated training distribution.
5. **The prior.** In and out of distribution, part of every learned anchor's advantage is shrinkage towards the simulation prior (rank correlation with the truth only 0.14–0.24 in Q3).
6. **Worth trying next, not run here:**
   - Ordinal + Sf trained on simulations that include non-stationarity, artifacts and beat-scale irreversibility.
   - A reliability-weighted combination with the wavelet anchor, for example a precision-weighted mean of the two in ln λ.
   - Either would need its own confirmation data.

## Downstream check (2026-11-23): the paper's pipeline with the ordinal anchor

`downstream.R` re-runs 01 (fits), 05 (PRCP), 06 (Fantasia, including the test–retest refits) and 09 (exercise) with λ_P from the ordinal anchor O (trained on all 1000 clean simulations) in place of the wavelet anchor. Nothing else changes. `compare_downstream.R` compares the outputs with the production `results/`.

**Fits.** All 313 recordings converge with both anchors.

| Dataset | λ median, W → O | KS pass, W → O | PACF violations, W → O | Median LL, W → O | τ_p (s), W → O |
|---|---|---|---|---|---|
| PRCP | 1.71 → 1.10 | 0.20 → 0.20 | 14.1 → 12.6 | 15261 → 15265 | 7.1 → 4.5 |
| Fantasia | 2.13 → 0.63 | 0.60 → 0.62 | 6.8 → 7.1 | 2204 → 2202 | 3.9 → 3.8 |
| Exercise | 1.44 → 1.35 | 0.16 → 0.17 | 13.9 → 13.5 | 5902 → 5910 | 16.8 → 15.5 |

The likelihood is indifferent to the anchor (ΔLL ≤ 8), as expected from its flatness in λ.

**Paper findings.**

| Finding | Wavelet (production) | Ordinal |
|---|---|---|
| Tilt: vagal down and sympathetic up | 10/10 recordings, 0.98 of events | 10/10, 0.98 |
| Tilt: median z-change x_p / x_s | −1.61 / 9.39 | −0.95 / 9.02 |
| Aging, Cliff's δ (BH p): sd_x_p | −0.81 (0.0001) | −0.79 (0.0002) |
| Aging: τ_p | 0.72 (0.0005) | 0.69 (0.001) |
| Aging: share_p | −0.54 (0.005) | −0.57 (0.005) |
| Aging: λ_P | −0.53 (0.006) | −0.54 (0.007) |
| Aging: sd_x_s | −0.61 (0.002) | −0.43 (0.03) |
| Aging: σ² | −0.71 (0.0005) | −0.46 (0.02) |
| Aging: τ_s | 0.04 (0.90) | −0.31 (0.12) |
| Median LOO R² of latent summaries from HRV | 0.42 | −0.04 |
| Exercise recovery, KM median (s): vagal / sympathetic | 42 / 341 | 43 / 342 |

**Test–retest (Fantasia windows A/B, ICC of logs).**

| Variable | Wavelet | Ordinal |
|---|---|---|
| SD_p (Hz) | 0.95 | 0.88 |
| SD_s (Hz) | 0.90 | 0.84 |
| sd_x_p | 0.91 | 0.78 |
| sd_x_s | 0.82 | 0.75 |
| λ_P | 0.81 | 0.76 |
| τ_p | 0.88 | 0.87 |
| **τ_s** | **0.31** | **0.67** |

**Reading.**
1. **The paper's conclusions do not depend on the anchor.** The tilt pattern (10/10), the direction and significance of every aging contrast, and the exercise recovery times are unchanged.
2. **Amplitude reliability drops modestly but stays good** (ICC 0.95 → 0.88 for SD_p, 0.90 → 0.84 for SD_s), because the ordinal anchor's window-to-window noise passes into the amplitudes. τ_s reliability more than doubles (0.31 → 0.67).
3. **With the ordinal anchor, HRV metrics no longer predict the latent summaries** (LOO R² 0.42 → −0.04). Two readings are possible:
   - the wavelet anchor ties the latent summaries to the same spectral content that HRV measures;
   - or the ordinal summaries are noisier.
   The data cannot separate them.
4. **Use.** Not a replacement (lower amplitude reliability, a level set by the simulation prior), but a strong sensitivity analysis: the main results hold with an anchor built on a different principle (ordinal patterns, robust to artifacts and non-stationarity, with physiological blockade behaviour).

**Update (2026-11-23, `experiments/ordinal_noise`), which a reader of the blockade results above must keep in mind.** The blockade behaviour reported in R1, and in Reading 3, is largely an artifact.
- O tracks beat-scale irreversibility (partial r −0.49) and rises during tilt (λ falls in only 31% of maneuvers).
- Made invariant to irreversibility, it no longer collapses under atropine.
- The downstream sensitivity check above is unaffected.

## Reproducing it

```bash
Rscript experiments/ordinal/sim.R
Rscript experiments/ordinal/real.R
Rscript experiments/ordinal/downstream.R           # the paper's pipeline with the ordinal anchor
Rscript experiments/ordinal/compare_downstream.R   # comparison with results/
```
