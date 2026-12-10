# M4e: the closest M4 candidate, refined on development data and tested once on fresh data

> **Short answer (2026-11-17).** Neither frozen candidate is a strong replacement for M3.
>
> We took the post hoc M4c-w from [`../README.md`](../README.md) and pre-registered three changes:
> - a gated oscillator;
> - a stricter regime gate;
> - recalibrated intervals.
>
> We tuned them on development data, iterated six times (E1–E6, each logged before it was run), froze two candidates and evaluated each once on unseen data.
>
> **What replicated:**
> - equality with M3 on stationary records;
> - large state gains in regime scenarios;
> - the τ_p bias in exercise removed;
> - better residuals;
> - a held-out gain of about +0.03 nats per beat.
>
> **What did not replicate:** the vagal state in exercise. The vagal/sympathetic split of a heart-rate step is weakly identified from RR alone, and about 5% of regime fits fail badly.
>
> The confirmation data are now used up. Nothing in this folder changes the published model, pipeline or manuscript.

Terms are explained in [`experiments/README.md`](../../README.md#glossary). The candidate ladder, the original decision rule (S1–S3, R1–R4, B) and the base model M4c-w are described in [`../README.md`](../README.md).

## Why we did this

In the first M4 run no candidate passed, and the closest one, M4c-w, had been added after seeing results. A fair test needs two things:
- a design fixed in advance;
- data that played no part in shaping it.

This folder does both. We wrote the design and split the data before the first run, and recorded every later change in the log *before* running it.

## Pre-registration (written before any M4e run)

**Candidate M4e** = M4c-w with three changes. M4c-w is the multi-start base, the production wavelet anchor and the respiratory oscillator, plus the two-regime HMM with reciprocity prior behind a change-point gate.

- **C1, gated oscillator.**
  - The oscillator is kept only if LR = 2 (cost without − cost with oscillator) ≥ q_osc.
  - q_osc is the 95th percentile of LR in the development simulations without an oscillator (rest), with a floor of 11.3 (the 0.99 quantile of χ² with 3 df).
- **C2, regime gate tuned on rest.**
  - The gate threshold G is the smallest value ≥ 9 that opens in at most 2% of the development rest and RSA simulations.
- **C3, recalibrated intervals.**
  - With the gate open, the posterior SDs of the two states are multiplied by factors c_p and c_s.
  - Each factor is the smallest value on a grid from 1.0 to 2.5 that brings the pooled 95% coverage of the development regime, exercise and two-regime simulations to ≥ 0.95. Filtered and smoothed states get separate factors.
  - A closed gate is not rescaled.

q_osc, G, c_p and c_s are estimated **only** on development data and then frozen.

**Data split:**

| | Development (tuning and sub-experiments) | Confirmation (run once per frozen candidate) |
|---|---|---|
| Simulation | seeds `m4e-dev`, 40 per scenario | seeds `m4e-conf`, 40 per scenario, never used for tuning |
| Exercise | the 60 recordings of `../real.R` | a disjoint random sample of 60 of the remaining 203 |
| Fantasia | full, head, windows A (600–1200 s) and B (1200–1800 s) | full, head, windows C (3600–4200 s) and D (4200–4800 s) |
| PRCP | the 10 recordings, for development only (too few for confirmation) | |
| Blockade | none | the 81 segments |

**Decision rule.** That of `../README.md`, with two amendments fixed before any M4e result, because the original versions could not be passed by M3 itself or were decided by noise:
- **S1'.** Mean RMSE of both states ≤ 1.02 × M3 in the stationary scenarios (rest, RSA), and ≤ 0.90 × M3 in the non-stationary ones (regime, exercise, two). The 2% is a non-inferiority margin: the original rule failed M4c-w on a difference of 0.4%.
- **B'.** Atropine SD_p ratio < 0.3 in both breathing modes, and the propranolol SD_p ratio and the atropine SD_s ratio no farther from 1 than M3's in either mode. M3 itself fails the original propranolol condition (0.54 with paced breathing).

S2, S3, R1 (pooled), R2, R3 and R4 are unchanged. A candidate is **strong** if it passes every criterion on the confirmation data.

**Sub-experiments.** If the frozen M4e failed on development, we would:
1. diagnose the failing criterion on development data only;
2. specify a change and register it in the log before running it;
3. test it on development.

Confirmation data are used only for candidates frozen in the log.

## Log (in order; each entry says what changed, why, and whether it was decided before seeing the result)

**E1 (2026-11-17 00:47), M4e as pre-registered, development simulations.**
- **Tuned values:**
  - q_osc = 11.3, the χ² floor. The oscillator was kept in 0% of rest and 100% of RSA simulations.
  - G = 9. The gate opened in 0% of rest/RSA, 98–100% of regime/exercise and 80% of two-regime simulations.
  - c_p = c_s = 2.5, the top of the grid. Even at 2.5 the pooled coverage stayed short of 0.95.
- **Outcome:**
  - passes S1'–S3 in rest, RSA, regime and two-regime;
  - fails exercise: vagal RMSE 0.947 × M3 against the 0.90 required, τ_s error 0.48 against 0.44;
  - exercise coverage after rescaling 0.84 / 0.83.
- **Diagnosis.** In the exercise generator the set-point responses have their own kinetics:
  - vagal on 6–12 s and off 12–60 s;
  - sympathetic on 15–30 s and off 25–100 s.

  The regime HMM forces the response to follow the OU rates (τ_s about 170 s), so the sympathetic response is far too slow. That misfit is also why no constant factor could calibrate the intervals.

**E2 (registered before implementation), regime response kinetics.**
- **Structure:** each drive becomes u_b + m_b.
  - u_b is the OU deviation, as before.
  - m_b is a deterministic set-point response that relaxes toward μ_b(s), at a rate r_on,b when entering the active regime and r_off,b when returning to the reference.
  - With r = κ_b this is exactly the previous model.
- **Priors:** ln r ~ N(ln κ_b, 1.5²), bounded to 1/600–2 s⁻¹.
- **Starts:** r = κ, and physiological values (1/8, 1/30, 1/20, 1/60 s⁻¹).
- **Filter:** GPB1 with regime-specific transition matrices (`reg4_filter.cpp`). The smoother is RTS with a prior-weighted transition matrix, an approximation.
- **Check:** with r = κ the filter reproduces the old one exactly. In one exercise simulation it recovered the sympathetic on/off constants (16.6 / 26.7 s against the true 19.3 / 27.9 s).

**E2 result (development simulations).** Not better on average.
- **Exercise:** vagal RMSE 0.972 × M3 and sympathetic 0.790, against 0.947 and 0.668 for E1. τ_s improved to 0.17.
- **The regime models win in the median** (vagal 0.84 × M3), but a few catastrophic fits (up to 4.7 × M3) dominate the mean.
- **Components:** RB (regimes without the oscillator) beats RO (with it) in exercise, 0.84 / 0.61 against 0.96 / 0.67.

The problem is selection and robustness between components, not structure.

**E1 result (development real recordings).**
- **Criteria:** M4e passes R1, R2 and R3, and fails R4 (Fantasia ICC of τ_p 0.66 against 0.88).
- **Diagnosis on windows A/B:**
  - With the oscillator, the within-subject SD of ln τ_p is almost unchanged (0.16 → 0.18), while the between-subject SD falls (0.45 → 0.29).
  - The age-group separation is kept: R² of ln τ_p on young/old 0.26 with the oscillator, against 0.25 for M3.
  - Within age groups, M3's extra between-subject spread of τ_p correlates with the strength of the respiratory oscillation (r = −0.39 with the oscillator LR), not with respiratory frequency (r = 0.03).

  So the ICC of M3's τ_p rewards the stability of the respiratory amplitude that τ_p absorbs; it does not measure the precision of τ_p.

**Amendment R4' (post hoc, from development data only; confirmation windows C/D unseen).** Reported alongside the original R4, and labelled post hoc wherever used:
- (i) the within-subject SD of ln τ_p, ln SD_p and ln SD_s between windows is ≤ 1.10 × M3's;
- (ii) the R² of ln τ_p on the Fantasia age group is ≥ M3's − 0.05.

**E3 (registered before looking at the component costs), selection between components by likelihood ratio.**
- **Fixed stages:** linear stage with the oscillator if LR_osc ≥ 11.3, and gate G = 9, both unchanged.
- **With the gate open,** the regime model is chosen within {RB, RO, QB, QO} by likelihood ratios:
  - the oscillator if 2 (cost_RB − cost_RO) ≥ 11.3;
  - free response kinetics (Q) if 2 (cost_R − cost_Q) ≥ 13.28 (χ², 4 df, 0.99).
- **Intervals:** c_p and c_s re-tuned by the same rule.

**E3 result (development).** It does not fix exercise: vagal 1.015 × M3, sympathetic 0.769.
- **The information is in the components:** an oracle choosing the best component per simulation would reach a vagal RMSE of 0.62 × M3 in exercise.
- **Diagnosis of the six worst exercise simulations:**
  - the oscillator estimated by the stationary linear fit is strongly biased under exercise (lo = 0.02–0.09 against the true 0.3); held fixed in the regime model it degrades the states, while the regime likelihood still prefers it;
  - the vagal set-point shift is over-assigned (about 1.7× the true one), because the sympathetic response is forced to the slow OU rate;
  - one simulation has a sign error (vagal +0.42 with the sympathetic shift at 0) that the reciprocity prior does not penalise.

**E4 (post hoc, suggested by the E3 component analysis; registered before its evaluation), regimes without the oscillator.** With the gate open, the regime model is RB.

**E4 result (development).**
- **Simulation:** exercise passes S1' (0.838 / 0.608), but S3 fails (τ_p in regime and two-regime 0.39 / 0.38; τ_s in exercise 0.55).
- **Real data:** vagal-first falls to 93% (R3), and the τ_p ICC to 0.49 (R4), because windows mix models with and without the oscillator.

Trading one criterion for another by choosing components is not the way forward.

**E5 (registered before its run; the kinetics statistic was inspected on the E3 development costs), a model check on the response kinetics, plus a jointly estimated oscillator.**
- **New component JO:** regime model with response rates = κ and the oscillator estimated jointly (α and lo free, ω from the linear fit).
- **Kinetics check K = 2 (cost_RB − cost_QB),** a likelihood-ratio test of "set-point responses follow the OU rates", with threshold 13.28:
  - on E3 development costs, K ≥ 13.28 in 88% of exercise simulations, 0% of regime, 3% of two-regime and 0% of rest/RSA;
  - on development real data with the gate open, in 71% of exercise, 72% of PRCP and 9% of Fantasia records.
- **Rule:** with the gate open, if K ≥ 13.28 use RB (variant M4e5a) or QB (M4e5b); otherwise JO if 2 (cost_RB − cost_JO) ≥ 11.3, else RB.

**E5 result (development).**
- **M4e5a:**
  - passes S1' in every scenario (exercise 0.846 / 0.610) and S2;
  - fails S3 on τ_s in exercise (0.55);
  - fails R3 on real data (vagal-first 93%);
  - fails R4' marginally (within-subject SD of τ_p 0.179 against 0.176).
- **M4e5b** is worse for the states.

**E6 (registered before its run), ordered response kinetics.** Q models with vagal on-rate ≥ sympathetic on-rate (the analogue of τ_p < τ_s), without (QBo) and with (QJo) the joint oscillator.
- **The ordering does not fix the states:** exercise vagal 0.98 (QBo) and 1.08 (QJo) × M3.
- **But QJo has the most accurate parameters in exercise** (τ_p 0.12, τ_s 0.16).

So in exercise the regime models trade states against parameters: with free kinetics, the split of an RR step between the two drives is weakly identified from RR alone, and RB's fixed kinetics regularise it.

**Freeze (2026-11-17 01:50; before any confirmation result was read).** To stop iterating on development data, we froze two candidates, with settings in `_out/frozen_o.rds`: q_osc = 11.3, G = 9, qk = 13.28, c_p = c_s = 2.5 (filtered and smoothed, regime components only).
- **M4e:** the pre-registered design (gated oscillator; regimes RO/RB behind the gate; rescaled intervals).
- **M4e-h:** the result of E1–E6, with states and parameters taken from different components.
  - Linear stage: oscillator if LR ≥ 11.3.
  - Gate open and kinetics check K ≥ 13.28: states from RB, parameters (τ_p, τ_s, SD_p, SD_s) from QJo.
  - Gate open and no mismatch: JO if its oscillator LR ≥ 11.3, else RB, for both.
  - Rationale: under a detected mismatch, the constrained model regularises the weakly identified split of the state, while the model whose kinetics pass the check estimates the parameters.
  - Development: it passes S1', S2 and S3 in every scenario. Real development data with QJo were not run before the freeze.

## Confirmation (2026-11-17 02:00; frozen settings, unseen data)

**Simulation** (seeds `m4e-conf`, 40 per scenario, filtered RMSE ratio to M3):

| Scenario | M4e vagal / sympathetic | M4e-h vagal / sympathetic | M4e-h τ_p, τ_s error (M3) |
|---|---|---|---|
| rest | 1.000 / 1.000 | 1.000 / 1.000 | 0.08, 0.19 (0.08, 0.19) |
| RSA | 0.981 / 0.987 | 0.981 / 0.987 | 0.11, 0.20 (0.35, 0.19) |
| regime | 0.385 / 0.524 | 0.380 / 0.522 | 0.14, 0.10 (0.21, 0.45) |
| exercise | **1.112** / 0.692 | **0.976** / 0.620 | 0.11, 0.28 (1.14, 0.45) |
| two | 0.663 / 0.826 | 0.663 / 0.838 | 0.16, 0.20 (0.13, 0.38) |

- **S2** is met by both (filtered coverage 0.79–1.00 in the non-stationary scenarios, against M3's 0.56–0.77).
- **S3** is met by M4e-h; M4e fails τ_s in exercise (0.58).
- **Both fail S1' in exercise, on the vagal state.** For M4e-h's state component (RB), the per-simulation ratio has a median of 0.77 and is better than M3 in 72% of simulations, but 5% of fits are catastrophic (> 1.5 × M3) and drive the mean to 0.97. In development the same rule gave 0.85, so this result is also unstable between seed sets.

**Real recordings** (60 new exercise recordings; Fantasia full / head / C / D; 100 per part):

| | M3 | M4e | M4e-h |
|---|---|---|---|
| KS pass (full) | 32 | 45 | 46 |
| PACF violations | 11.07 | 7.43 | 7.52 |
| Held-out gain [lower 95%] | — | 0.031 [0.004] | 0.026 [−0.003] |
| Exercise signs / vagal-first | 98 / 98 | 98 / 98 | 98 / 97 |
| ICC τ_p / SD_p / SD_s | 0.86 / 0.95 / 0.90 | 0.65 / 0.92 / 0.88 | 0.61 / 0.92 / 0.86 |
| Within-subject SD τ_p / SD_p / SD_s | 0.162 / 0.144 / 0.198 | 0.151 / 0.166 / 0.217 | 0.155 / 0.175 / 0.250 |
| R² of τ_p on age group | 0.19 | 0.23 | 0.35 |

**Blockade** (atropine SD_p; atropine SD_s; propranolol SD_p; spontaneous / paced):

| | Atropine SD_p | Atropine SD_s | Propranolol SD_p |
|---|---|---|---|
| M3 | 0.16 / 0.19 | 0.26 / 0.38 | 1.42 / 0.54 |
| M4e | 0.13 / 0.12 | 0.30 / 0.27 | 1.07 / 0.46 |
| M4e-h | 0.12 / 0.11 | 0.23 / 0.22 | 1.07 / 0.46 |

**Decision:**

| Criterion | M4e | M4e-h |
|---|---|---|
| S1' | fails (exercise vagal 1.11) | fails (exercise vagal 0.98) |
| S2 | passes | passes |
| S3 | fails (exercise τ_s) | passes |
| R1 | passes | passes |
| R2 | passes | fails (lower bound −0.003) |
| R3 | passes | passes |
| R4 | fails | fails |
| R4' (post hoc) | fails (within-subject SD of SD_p 0.166 > 0.158) | fails (SD_p, SD_s) |
| B' | fails (paced propranolol 0.46 vs 0.54; paced atropine SD_s farther from 1) | fails (same, plus atropine SD_s) |

**Neither frozen candidate is a strong replacement for M3.**

## What this does and does not show

1. **What replicates on unseen data**, for both candidates:
   - stationary records equal to M3;
   - the respiratory bias of τ_p removed (0.35 → 0.11);
   - states 34–62% better in regime scenarios, with calibrated intervals;
   - the τ_p bias in exercise removed (1.14 → 0.11–0.22);
   - better residual diagnostics;
   - a held-out gain of about +0.03 nats per beat (significant for M4e);
   - a spontaneous propranolol ratio closer to 1 (1.07 vs 1.42).
2. **What does not replicate: the vagal state in exercise.** When set-point responses have their own kinetics, the split of an RR step into vagal and sympathetic parts is weakly identified from RR alone:
   - fixed kinetics regularise the split but bias τ_s;
   - free kinetics estimate the parameters well but split the step badly;
   - 5% of regime fits fail catastrophically, including sign errors.

   No selection rule fixed this robustly in six development rounds.
3. **The τ_p reliability trade-off is real but subtle.** With the oscillator, the within-subject precision of τ_p is equal or better (0.151–0.155 vs 0.162) and the age signal stronger (R² 0.23–0.35 vs 0.19). The ICC falls (0.61–0.65 vs 0.86) because M3's between-subject spread partly reflects respiratory amplitude. The stationary amplitude SD_p is somewhat less stable with M4 (within-subject SD 0.166–0.175 vs 0.144).
4. **What would be needed** is information that is not in the RR step itself:
   - a vagal modulation of the respiratory oscillation amplitude, designed in [`../f/`](../f/README.md) and tested in `experiments/xs_level` and `experiments/resp_input`;
   - or measured inputs.

   Either is a new model and needs new confirmation data. Iterating further on these data would mean fitting the evaluation.

## Reproducing it

```bash
Rscript experiments/m4/e/sim_e.R
Rscript experiments/m4/e/real_e.R
Rscript experiments/m4/e/blockade_e.R
Rscript experiments/m4/e/analyze_e.R
```

`lib_e.R` and `reg4_filter.cpp` hold the candidates. Outputs go in `_out/`.
