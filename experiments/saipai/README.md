# How does M3 compare with the published SAI and PAI indices (Barbieri group)?

> **Short answer (2026-12-08).** Mixed, by the rule we fixed before the run. We re-implemented the Sympathetic and Parasympathetic Activity Indices (SAI, PAI; Valenza, Citi, Saul, Barbieri 2018), which were derived from pharmacological blockade, and scored them on the same RR series and the same batteries as M3.
> - **Tracking (M3 much better):** on simulated data from a generator that is *not* M3, M3's states follow both branches far better (vagal r 0.99 vs 0.70; sympathetic about 0.92 vs about 0).
> - **Leakage between branches (SAI/PAI better):** mostly because SAI barely moves at all.
> - **Independent blockade data:** a tie.
>
> The comparison also exposed a real weakness of M3. A sustained change in vagal tone is partly reported as a sympathetic change, because the fast vagal state cannot hold a level for minutes. We followed this up in `experiments/xs_level`. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, x_p, x_s, SD_p, SD_s, the neutral and home generators, d, AUC, ICC) are explained in [`experiments/README.md`](../README.md#glossary).

## Question

The Sympathetic and Parasympathetic Activity Indices (SAI, PAI) are presented as heartbeat-derived measures of the two autonomic branches. Their combination weights were derived from pharmacological blockade (Valenza, Citi, Saul, Barbieri 2018, J Appl Physiol 125:19-39, doi 10.1152/japplphysiol.00842.2017).

The question: on the batteries SPARK is judged by, do they separate and track the branches better or worse than M3? The comparison is meant to be fair:
- the same RR series;
- the same readout functions;
- scale-free scores;
- each method in its published configuration, with no tuning on our data;
- the competitor's better formulation used wherever the paper is ambiguous.

## The SAI / PAI method as published (`lib.R`)

**Model.** RR is modelled as a history-dependent inverse-Gaussian point process. The mean is an autoregression expanded on discrete-time orthonormal Laguerre functions:
- φ_j(n) = α^((n−j)/2) (1−α)^(1/2) Σ_{i=0..j} (−1)^i C(n,i) C(j,i) α^(j−i) (1−α)^i;
- α = 0.2;
- orders j = 0..8; j = 0, 1 are "sympathetic" (P_symp = 1), j = 2..8 "parasympathetic" (P_parsymp = 8).

**Estimation.**
- Local maximum likelihood on a sliding window W = 90 s of past beats.
- Coefficients ξ = (θ, g0, g1(0..8)), θ the inverse-Gaussian shape.
- Warm start from the previous estimate; initial values by least squares.
- No priors.

**Indices** (weights of Table I of the paper, the "working model coefficients"):
- SAI = Ψ_S0 + Ψ_S1 g1(0) + Ψ_S2 g1(1), with Ψ_S = (39.2343, 10.1963, −5.9242).
- PAI = Ψ_P0 + Σ_{j=1..7} Ψ_Pj g1(j+1), with Ψ_P = (28.4875, −17.3627, 5.8798, 12.0628, 5.6408, −7.0664, −5.6779, −3.9474).

**Derivation of the weights.** Saul's blockade data during posture change:
- 7 subjects with atropine, regressed on a supine-low / standing-high step template → Ψ_S;
- 7 with propranolol, reversed template → Ψ_P;
- the weights were averaged over subjects and are claimed to need no per-subject calibration.

The Lancaster blockade data used here are an independent set (different laboratory, different subjects).

**Ambiguities in the paper, and how they are handled.**
1. **The regressors l_j.**
   - The main text (eqs. 1–2) filters the past RR levels, with μ = g0 + Σ g1(j) l_j.
   - The block scheme (supplement Fig. 11) and the patent (US 11,075,009) filter past RR differences, with μ = RR_last + g0 + Σ g1(j) l_j.

   Both are implemented: **F1** (levels) and **F2** (differences).
2. **Index alignment.** Eq. (2) starts the convolution at n = 1 and skips the most recent RR. The supplement's eq. (7), the standard ARL form, uses φ_j(0) on the most recent RR. Eq. (7) is used.
3. **PAI indices.** Eq. (4), with N2 = 6, does not match the eight published Ψ_P values. Reading them as an intercept plus g1(2..8), seven terms, uses every published weight and every parasympathetic order, so that reading is used.
4. **Time resolution.** The paper evaluates at 5 ms with the point process, or beat by beat with a Kalman filter. Here the estimates are taken at every beat (the local likelihood is refitted at each R wave), as M3's filtered states are. Medians over time are close to the same.
5. **Windowing and shape.** Uniform weights within W. The shape θ is profiled. The mean is maximised by iteratively reweighted least squares with weights 1/(μ² RR), which is the inverse-Gaussian score equation. Two passes per beat from the previous estimate.

**Burn-in.** The first 90 s have no estimate. Every score below uses only times with an estimate, for every method. For the dataset readout functions, the first available value is carried backward so that the pipeline functions receive complete series; all baselines start after 90 s anyway (checked in the Log).

**Verdicts.** SAI/PAI is scored with F1 and with F2. The verdict uses **whichever formulation does better on each endpoint**: the competitor's best case. This is conservative for any claim in M3's favour.

## Comparators

| Code | Vagal readout | Sympathetic readout |
|---|---|---|
| **M3** | filtered x_p; between-condition: SD_p = √(λ_P σ²) | filtered x_s; between-condition: SD_s = √σ² |
| **SP-F1**, **SP-F2** | PAI(t); between-condition: median PAI | SAI(t); between-condition: median SAI |
| HRV (reference only) | ln HF power (0.15–0.40 Hz), 60-s sliding window | ln LF power (0.04–0.15 Hz) |

Each method uses its own published readout:
- **Within a record** (time courses): both use the state or index time series.
- **Between conditions** (blockade, age groups): M3 uses its stationary amplitudes, as in the paper. SAI/PAI uses its levels, as in Valenza et al.

**Signs.** Positive x_p means more vagal effect (lower rate); positive PAI means more vagal activity. Likewise for x_s and SAI. No sign flips are needed.

M3 is the production fit. Where the pipeline already stored it (`results/fit_*.rds`, `results/blockade.rds`), the stored fit is used.

## Batteries

### S1. Neutral generator (primary)

This generator is not M3, so neither method has a home advantage. `sim.R`, 40 records per scenario, 600 s, change at 300 s.

**Neural tones (dimensionless, baseline 1):**
- v(t) = 1 + step_v(t) + η_v(t). η_v is low-pass noise (second order, corner 0.03 Hz), CV 0.10.
- s(t) = 1 + step_s(t) + η_s(t). η_s is low-pass noise (second order, corner 0.01 Hz), CV 0.10, plus a Mayer-like oscillation at U(0.08, 0.12) Hz with amplitude 0.08.

**Effectors (bpm), with transfer functions from the human and animal literature:**
- vagal: first-order low-pass, corner U(0.15, 0.40) Hz, delay 0.3 s;
- sympathetic: critically damped second-order low-pass, corner U(0.015, 0.03) Hz, delay 2 s.

HR(t) = HR_int − G_v T_v[v (1 + a_r sin 2π f_r t)] + G_s T_s[s].
- **RSA scales with vagal tone.** This coupling is supported by atropine in `experiments/m4/f` and is absent from M3.
- HR_int ~ U(95, 110).
- G_v is set so the resting vagal effect is U(25, 40) bpm; G_s so the resting sympathetic effect is U(5, 15) bpm.
- f_r ~ U(0.2, 0.33) Hz; a_r ~ U(0.1, 0.3).

**Beats.** Integrate-and-fire of HR/60, with threshold jitter SD 0.01.

**Scenarios.** Steps are logistic ramps over 20 s unless noted.

| Scenario | Vagal step | Sympathetic step |
|---|---|---|
| rest | none | none |
| tilt | −40% | +60% |
| vagal-only | −40% | none |
| sympathetic-only | none | +60% |
| exercise | −60%, exponential approach τ 10 s | +100%, exponential approach τ 60 s |

**Truth.** The effector contributions without the respiratory term, c_v = G_v T_v[v] and c_s = G_s T_s[s]: what RR can reveal of each branch.

**Scores.** Both truth and estimates are averaged in 10-s bins over 90–600 s.
- **Tracking:** Pearson r(vagal readout, c_v) and r(sympathetic readout, c_s), per record, in scenarios where that branch changes.
- **Leakage:**
  - r(sympathetic readout, c_v) in vagal-only;
  - r(vagal readout, c_s) in sympathetic-only.

  Ideal 0. The sign is kept, so a negative r counts as wrong-direction leakage.
- **Step detection:** z = (mean 360–600 s − mean 90–300 s) / SD over 90–300 s, for each readout.
  - share of records with the expected sign and |z| ≥ 1 in the changing branch;
  - in single-branch scenarios, the share of records whose other readout shows |z| ≥ 1 (a false change).
- **Rest:** false-change rate of the same z, with a split at 300 s.

### S2. Home generator (secondary; favours M3)

M3's own kinetics with a respiratory oscillator (`sim_regime` of `experiments/regimes`), 600 s (two: 640 s), 40 per scenario: rest, rsa, regime, exercise, two.

**Truth:** x_p + oscillator and x_s, in 10-s bins over 90 s to the end.

**Scores:** tracking r, as in S1. Reported, but expected to favour M3 by construction.

### B. Independent pharmacological blockade (primary)

Lancaster data: 7 volunteers, 81 five-minute segments, spontaneous and paced breathing at 0.25 Hz.

**Effect per condition.** For each condition (high-dose atropine, double blockade, propranolol alone) and breathing mode:
- Δ = condition − saline of the same day, per subject;
- standardized effect d = mean Δ / SD_noise;
- SD_noise = SD over subjects of (saline day 2 − saline day 1): the method's own day-to-day noise floor.

M3 uses ln SD_p and ln SD_s from the stored pipeline fits; SAI/PAI uses the segment medians.

**Expected pattern** (fixed). A "decrease" means d ≤ −1 with the expected sign in ≥ 80% of subjects.

| Condition | Vagal readout | Sympathetic readout |
|---|---|---|
| atropine | decreases | falls less than the vagal: \|d_s\| < \|d_p\| (specificity) |
| double | decreases | decreases |
| propranolol | does not decrease (d_p > −1) | decreases |

**Score.** Number of the six checks met, per breathing mode (12 in all).

### M. Muscle sympathetic nerve activity (secondary)

Lancaster saline period: 14 sessions with hyperventilation and breath-hold. This is the analysis of `blockade_maneuver_session`, with the sympathetic readout swapped in.

**Scores:**
- peak lagged correlation of the sympathetic readout with MSNA (lags −40 to 40 s);
- sign agreement of its maneuver change (z against baseline) with the MSNA change.

### T. Tilt (PRCP, 10 recordings, secondary)

`prcp_analyse_recording` is run unchanged on a states table whose x_p and x_s are replaced by each method's readouts.

**Scores, per tilt and then per recording:**
- expected signs (vagal ↓, sympathetic ↑);
- z-change;
- placebo (baseline halves).

### E. Exercise (263 recordings, secondary)

Events and windows come from `exercise_define_events` and `exercise_rest_response`, rest → end of exercise.

**Scores:**
- both expected signs;
- z-change;
- vagal half-change before sympathetic (t50, 5-beat smoothing, as in `experiments/m4`).

### F. Fantasia (40, secondary)

- **Young vs older AUC:** older expected lower vagal; higher sympathetic (from the MSNA literature).
- **Test–retest ICC** between stability windows A and B (log values for M3 amplitudes, raw for SAI/PAI).

## Endpoints and verdict (fixed before the first run)

**Primary endpoints:**
- **P1:** S1 tracking, vagal and sympathetic. Median r over the changing scenarios; paired difference M3 − SAI/PAI with a bootstrap 95% CI over records.
- **P2:** S1 leakage. Median signed r and the false-change rate.
- **P3:** B. Checks met out of 12, and specificity under atropine.

**Secondary endpoints:** S2, M, T, E, F, all with paired bootstrap CIs where pairing exists.

**Verdict per endpoint:**
- **M3 better:** the CI of the difference excludes 0 in M3's favour (for P3: at least two more checks met).
- **SAI/PAI better:** the reverse.
- **Tie:** otherwise.

**Claims the experiment can support:**
- "M3 is at least as good as SAI/PAI": no primary endpoint is lost.
- "M3 is better": at least one primary endpoint is won and none is lost.
- "SAI/PAI is better": the reverse.

Secondary endpoints are reported with the same labels but do not change the claim.

## Predictions

1. **S1.**
   - Vagal: both track (r > 0.7).
   - Sympathetic: M3 tracks better. SAI is built from Laguerre orders 0–1 at α = 0.2, which span about 2–4 beats, so it responds to short-term RR structure rather than to a 20–60 s sympathetic process.
   - Leakage: SAI follows vagal changes (r(SAI, c_v) strongly negative in vagal-only).
2. **B.**
   - Atropine: both vagal readouts fall.
   - SAI specificity under atropine is poor: SAI shifts as much as PAI, because both come from one AR fit whose coefficients all change when the RR variability collapses.
   - Propranolol: neither method clearly reduces its sympathetic readout in spontaneous breathing. M3 failed the paced propranolol check in `experiments/m4`.
3. **T and E.** Both get the vagal signs. SAI's sympathetic signs are frequent but noisier.
4. **F.** Both show lower vagal readouts in older adults. M3's amplitudes are more reliable (ICC).

## Files

- `lib.R`: Laguerre basis, local inverse-Gaussian fit, SAI/PAI from RR, HRV reference, scoring helpers.
- `check.R`: implementation checks (orthonormality; recursion = convolution; recovery of known ARL coefficients from simulated inverse-Gaussian series; published value range).
- `sim.R`: S1, S2.
- `real.R`: B, M, T, E, F.

Outputs go in `_out/` (git-ignored). Run from the repository root.

## Log
- 2026-12-08, before any battery was run:
  - In S1 the RSA depth a_r was set to U(0.1, 0.3); the first draft had U(0.2, 0.5), which gives unrealistically large RSA.
  - Bins and pre-change windows start at 100 s rather than 90 s, so that every SAI/PAI bin is complete.
  - Exercise: the pipeline's rest window starts at 20 s; it was set to 100 s for **every** method. All 263 recordings remained usable.
  - PRCP: no tilt baseline starts before 100 s, so none was excluded.
- **Implementation checks (`check.R`):**
  - the Laguerre basis is orthonormal (error 2e-15);
  - the supplement's recursion equals the convolution (error 1e-14);
  - the local inverse-Gaussian fit recovers known ARL coefficients: SAI 41.9 against a true 42.4 (F1), 41.0 against 40.8 (F2); PAI 26.8 against 27.0 (F1), 27.0 against 27.8 (F2).
- **Value range on real data.**
  - F2 gives SAI 25–38 and PAI 27–38, inside the published range (about 30–39 and 30–38).
  - F1 gives SAI 42–46, above it.
  - F2 is therefore probably the formulation the weights were fitted with. Both were kept, as pre-registered.
- **Secondary endpoints.** After the first real-data run, paired bootstrap CIs were added for the secondary endpoints (`real.R`, last block), using the cached results. Nothing else changed.

## Results (2026-12-08)

### S1. Neutral generator (40 records per scenario)

Median r with the truth (10-s bins):

| Scenario | M3 vagal | M3 symp | SP-F1 vagal | SP-F1 symp | SP-F2 vagal | SP-F2 symp | HRV vagal (ln HF) | HRV symp (ln LF) |
|---|---|---|---|---|---|---|---|---|
| tilt | **0.99** | **0.91** | 0.61 | −0.03 | −0.26 | −0.06 | 0.86 | −0.49 |
| vagal-only | **0.95** | (0.21) | 0.76 | (−0.01) | 0.00 | (0.11) | 0.86 | (−0.16) |
| sympathetic-only | (0.75) | **0.88** | (−0.02) | −0.13 | (−0.03) | −0.18 | (−0.03) | −0.20 |
| exercise | **0.99** | **0.98** | 0.66 | −0.18 | −0.41 | −0.24 | 0.88 | −0.66 |

Parentheses mark a branch that does not change in that scenario.

**Step detection** (expected sign with |z| ≥ 1):
- **Tilt and exercise, both branches right:** M3 100%; SP-F1 5–7%; SP-F2 0%; HRV 0%.
- **Vagal-only:**
  - vagal fall detected: M3 100%, SP-F1 72%;
  - false sympathetic change: M3 **100%**, SP-F1 40%.
- **Sympathetic-only:**
  - sympathetic rise detected: M3 100%, SAI 12–17%;
  - false vagal change: M3 70%, SP 60–68%.
- **Rest, false change:** M3 3% (vagal) / 62% (sympathetic); SP 23–35%.

**Primary endpoints:**
- **P1, tracking (M3 − SAI/PAI, median paired difference [95% CI]):**
  - vagal: +0.28 [0.18, 0.39] against F1, +1.25 against F2;
  - sympathetic: +1.01 [0.88, 1.11] against F1, +1.10 against F2.

  **M3 better.**
- **P2, leakage** (|r| of the other branch's readout; positive = M3 better):
  - vagal-only: −0.59 [−0.71, −0.47] (F1) and −0.57 (F2);
  - sympathetic-only: −0.03 [−0.16, 0.09] (F1) and −0.16 [−0.33, −0.02] (F2).

  **SAI/PAI better.**

### S2. Home generator (M3 kinetics + oscillator)

| Method | vagal r | sympathetic r |
|---|---|---|
| M3 | 0.88–0.94 | 0.71–0.93 |
| SAI/PAI | ≤ 0.44 | 0.46–0.76 in regime and exercise; about 0 at rest and in "two" |

M3 better, as expected by construction.

### B. Independent blockade (Lancaster)

**Standardized effects.** d = change / day-to-day SD of saline; in brackets, the share of subjects with a fall.

| | M3 (ln SD_p / ln SD_s) | SP-F2 (PAI / SAI) | SP-F1 | HRV (ln HF / ln LF) |
|---|---|---|---|---|
| atropine, spontaneous | −2.96 (100%) / −2.44 (100%) | −1.23 (100%) / +1.05 (17%) | −0.90 / +1.82 | −8.9 / −12.2 |
| atropine, paced | −2.80 / −1.73 | −1.20 / +0.98 | −1.28 / +1.66 | −7.7 / −7.7 |
| double, spontaneous | −3.63 / −3.58 | −1.51 / +0.79 | −0.66 / +1.41 | −8.1 / −11.9 |
| double, paced | −3.14 / −2.89 | −1.38 / +0.41 | −2.52 / +1.02 | −6.2 / −8.1 |
| propranolol, spontaneous | +0.56 / +0.75 | −0.03 / +0.13 | −0.26 / −0.02 | +0.2 / +1.3 |
| propranolol, paced | −1.09 (71%) / −1.14 (43%) | +0.17 / −0.37 (86%) | +0.56 / −0.19 (86%) | +0.4 / −0.3 |

**Checks met, of 12:** M3 **9**, SP-F2 8, HRV 8, SP-F1 3.

**P3: tie** (the difference is under 2).

What the checks show:
- **No method detects the sympathetic fall under propranolol alone.** That includes SAI, whose Ψ_P weights were derived from propranolol data.
- **M3's misses:**
  - the propranolol sympathetic check in both modes;
  - the paced propranolol vagal check, as in `experiments/m4`.
- **SAI/PAI's misses:**
  - the double-blockade sympathetic fall in both modes: SAI *rises* under atropine and double blockade (d +0.4 to +1.8), when cardiac sympathetic effect is gone;
  - the propranolol sympathetic fall.
- **Specificity under atropine:** M3's SD_s also falls, but less than SD_p. Its readout is an amplitude, and atropine removes most of the RR power at every frequency (`experiments/blockade`).

### Secondary endpoints

Paired difference M3 − SAI/PAI, with bootstrap 95% CI; positive = M3 better.

| Endpoint | vs F1 | vs F2 | Label |
|---|---|---|---|
| **M**, peak lagged r of the sympathetic readout with MSNA (14 sessions) | −0.08 [−0.25, 0.10] | −0.05 [−0.23, 0.11] | tie (medians: M3 0.12, F1 0.35, F2 0.17) |
| **M**, sign agreement with MSNA in the late breath-hold | −0.50 [−0.79, −0.14] | −0.36 [−0.64, 0.00] | SAI/PAI better (M3 0.21, F1 0.71) |
| **T**, both expected signs per tilt (10 recordings) | +0.45 [0.22, 0.68] | +0.25 [0.10, 0.40] | M3 better (0.98 vs 0.52 / 0.72) |
| **E**, both expected signs, exercise (263) | +0.75 [0.70, 0.80] | +0.66 [0.60, 0.71] | M3 better (0.98 vs 0.24 / 0.33); vagal first: M3 99%, SP 34–49% |
| **F**, AUC vagal, young higher | +0.68 [0.47, 0.85] | +0.26 [0.10, 0.45] | M3 better (0.93 vs 0.25 / 0.67) |
| **F**, AUC sympathetic, older higher | −0.55 [−0.71, −0.37] | −0.45 [−0.61, −0.28] | SAI/PAI better (M3 0.15, F1 0.69, F2 0.60) |

Further results:
- **Fantasia test–retest ICC:**
  - vagal: M3 0.95, SP 0.60–0.75;
  - sympathetic: M3 0.90, SP 0.91–0.93.
- **PRCP placebo** (median |z| between the baseline halves): M3 vagal 0.30, SP 1.36–1.73. The PAI placebo change is as large as its tilt change.
- **HRV (reference):**
  - ln HF tracks vagal changes nearly as well as M3 in S1 (0.86) and is the most reliable (ICC 0.98);
  - ln LF tracks nothing sympathetic and falls under every drug.

## Verdict

| Endpoint | Label |
|---|---|
| P1, tracking | **M3 better**, both branches, against both formulations |
| P2, leakage | **SAI/PAI better** |
| P3, independent blockade | **tie** (9 vs 8 of 12) |

By the pre-registered rule:
- M3 loses one primary endpoint, so neither "M3 is at least as good" nor "M3 is better" holds.
- SAI/PAI loses P1, so "SAI/PAI is better" does not hold either.

**The comparison is mixed.** Of the secondary endpoints, M3 wins four and SAI/PAI two.

## What this does and does not show

1. **The P2 leakage score rewards an index that does not move.** SAI tracks no sympathetic change in any scenario: median r −0.03 to −0.24 in S1, and 12–17% of sympathetic steps detected. Its low leakage is therefore mostly inertness. *(Post hoc, not part of the verdict.)* Selectivity, r(target) − |r(leak)| in the single-branch scenarios:
   - vagal-only: M3 0.09, SP-F1 0.75. PAI is a moderately specific vagal index.
   - sympathetic-only: M3 0.34, SAI below 0.
2. **M3's real weakness, shown by the neutral generator.** A sustained change of vagal tone is reported partly as a sympathetic change: x_s rises in 100% of the vagal-only records.
   - x_p is a fast mean-reverting state (τ_p ≈ 4 s), so any shift lasting minutes ends up in the slow state.
   - This is the step ambiguity found in `experiments/m4/e` ("the split of an RR step is weakly identified"). It also bears on the size of the sympathetic response to tilt (M3 z: vagal −1.6, sympathetic +9.4).
   - It does not reverse the order in exercise: vagal first in 99%, both in simulation and in real data.
   - It deserves a sentence in the Limitations.
3. **SAI/PAI on independent data.**
   - PAI falls under atropine, but by d ≈ −1.2, against −2.8 to −3.6 for M3's SD_p.
   - SAI rises when the sympathetic effect on the heart is removed by double blockade.
   - Neither index detects propranolol.
   - Outside the tilt protocol it was trained on, the published combination does not separate the branches as claimed.
4. **Where SAI/PAI does better:**
   - the direction of sympathetic level with age;
   - MSNA sign agreement in the breath-hold.

   Both are *level* constructs that M3's stationary amplitudes do not represent (M3's SD_s is lower in older adults). They are a different readout, not a better separation of the dynamics.
5. **For the paper.** The fair statement is:
   - M3 tracks both branches' dynamics far better than SAI/PAI on a generator that is not M3, and on tilt, exercise and blockade;
   - SAI/PAI's apparent specificity comes from an index (SAI) that barely responds;
   - M3 has a known vagal-to-sympathetic leak for sustained shifts.

   Suitable as a supplementary comparison, or for a reviewer who asks about SAI/PAI. It is not a headline claim of superiority, because the pre-registered rule was not met.

## Reproducing it

```bash
Rscript experiments/saipai/check.R   # implementation checks of SAI/PAI
Rscript experiments/saipai/sim.R     # S1, S2
Rscript experiments/saipai/real.R    # B, M, T, E, F
```
