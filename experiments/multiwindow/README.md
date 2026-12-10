# Can several windows of the same person, or a hierarchy across people, pin down τ_s and the split?

> **Short answer (2026-12-03).** Not by splitting records into windows; nothing was adopted.
> - **Shared kinetics across windows:** fitting several 10-minute windows of the same person, with shared time constants, biases τ_s downward, because a separate baseline in each window absorbs part of the slow drive.
> - **A hierarchical model across people:** it inherits that bias.
> - **What does help is one long continuous record:** in Fantasia, the test–retest ICC of τ_s rises from 0.12 to 0.62 with a continuous 50-minute fit.
>
> For the paper this is a limitation and a recommendation (fit the longest continuous stationary stretch), not a method change. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, τ_s, λ_P, anchor, ν0, ICC, held-out score) are explained in [`experiments/README.md`](../README.md#glossary).

## Motivation

`experiments/conditioning` found that in one 10-min stationary window the data alone barely inform M3's slow time constant and the split:
- data-only SD of ln τ_s ≈ 1.3; ln λ ≈ 0.85;
- on the real fits, τ_s is about 95% prior;
- λ is set by the anchor in about 9 of 10 recordings.

Information adds across independent windows. The analytic prediction for six shared 10-min windows is SD(ln τ_s) 0.53 and SD(ln λ) 0.35, if the kinetics are stable across windows.

Two ways to add information without new signals:
1. **Several windows of the same person**, sharing the kinetic parameters.
2. **A hierarchical model**, borrowing strength across people. `experiments/pooling` (empirical-Bayes priors, now pipeline step 14) already raised the τ_s ICC from 0.31 to 0.54 in Fantasia.

## Model and computation (`lib.R`)

**Window-level nuisances.** For each window w, the production filter (LL_star, which profiles ν0 and σ²) gives a window profile:

ℓ_w(τ_p, τ_s, λ) = max over λ_R,w of [LL_star + the production jitter prior].

- ν0, σ² and λ_R stay window-specific, so amplitudes and noise may drift across windows.
- **Shared across a person's windows:** τ_p and τ_s, and, in the λ-free variants, λ.
- **Anchored variants:** λ is each window's own wavelet anchor (production).

**Grid.** ℓ_w is computed on a grid:
- ln τ_p: 35 points over 0.5–60 s;
- ln τ_s: 35 points over 10–2000 s;
- ln λ: 13 points over 0.05–50, for the λ-free variants;
- points with τ_p ≥ τ_s are excluded.

A person's joint profile over k windows is Σ_w ℓ_w. The grid makes the non-quadratic likelihood (conditioning Q2) safe to handle. Point estimates of the joint fits are refined by continuous optimization from the grid maximum.

**Methods.**

| Code | Windows | Kinetics | λ | Prior on (τ_p, τ_s) |
|---|---|---|---|---|
| P1 | 1 | per window | anchor | production (log-normal + Beta), production optimizer: **the reference** |
| Avg_k | k | P1 per window, log estimates averaged | mean log anchor | production |
| J_k | k | shared | anchor per window | production, counted once |
| Jw_k | k | shared | anchor per window | flat on the grid box ("weak") |
| Jλ_k | k | shared | shared, free | flat on the grid box |
| H_k | k | person-level, from a population | anchor per window | population N₂(μ, Σ) |
| Hλ_k | k | person-level | person-level, from the population | population N₃(μ, Σ) over (ln τ_p, ln τ_s, ln λ) |

**Hierarchical fit (H, Hλ).**
- The population (μ, Σ, full covariance) is estimated by marginal likelihood over the grid (empirical Bayes, type II ML), **leaving the person out**.
- The person's posterior on the grid ∝ exp(Σ_w ℓ_w) × the normalized population density.
- Estimate: posterior mean. Interval: 2.5–97.5% marginal quantiles.

**k** ∈ {1, 2, 3, 5}.

## Data

### Simulation with known truth (`sim.R`)

40 simulated people × 10 windows × 600 s, seeds "multiwindow <scenario> <person> <window>".

**Person-level truth:**
- ln τ_p ~ N(ln 4, 0.35);
- ln τ_s ~ N(ln 80, 0.5): the Fantasia population estimate of `experiments/pooling`, below the production prior's centre (173 s);
- ln λ ~ N(ln 1.5, 0.8);
- ν0 ~ U(0.9, 1.3);
- σ²_person ~ logN(ln 9e-4, 0.5).

**Window-level variation:**
- σ²_w = σ²_person × exp(N(0, 0.25));
- ln λ_R,w ~ N(ln 0.05, 0.7).

**Scenarios:**
- **A:** the model itself (`simulate_rr`).
- **B:** A plus an unmodelled respiratory oscillator (`simulate_rr_osc`; f ~ U(0.2, 0.33) Hz per person, damping 0.18 s⁻¹, variance 1 × σ²). This is the misspecification that broke the τ intervals in `experiments/reparam`.

**Scores:**
- median |ln error| of τ_p, τ_s and λ (for anchored methods, the λ used is the anchor or its mean);
- coverage of the 95% intervals (H, Hλ).

### Fantasia (`real.R`)

40 subjects, windows 1–10 = 0–6000 s (every recording is at least 6231 s long). Interleaved sets:
- O = windows 1, 3, 5, 7, 9;
- E = windows 2, 4, 6, 8, 10.

Method_k uses the first k windows of a set. P1 uses window 1 (set O) and window 2 (set E). Windows with fewer than 300 valid beats are dropped.

**Scores:**
- **Test–retest:** ICC (as in `experiments/reparam`) between the O and E estimates of ln τ_p, ln τ_s and ln λ.
- **Kinetic held-out score:** kinetics estimated on O, evaluated on every E window. Mean LL_star per beat, with λ_R re-profiled on the test window and λ = the test window's anchor, or the fitted λ for the λ-free methods. Reported as the difference from P1 (window 1), with a bootstrap 95% CI over subjects.
- **Group validity (descriptive):** young vs older AUC of each estimate.
- **Split (descriptive):** Spearman correlation of Jλ_5 / Hλ_5 λ with the mean window anchor.

## Criteria (fixed before the first run)

**C1. Several windows make τ_s data-determined.**
- Sim A: Jw_5 median |error| of ln τ_s ≤ 0.6 × P1's.
- Fantasia: ICC of ln τ_s ≥ 0.6 for J_5 or Jw_5 (P1: 0.31 in earlier windows).
- Fantasia: the held-out score of J_5 ≥ P1's (bootstrap lower bound > −0.002 nats/beat).

**C2. The hierarchical model helps a single window.** H_1 against P1:
- Sim A: τ_s error ≥ 20% lower, τ_p error ≤ 1.05 × P1's, 95% coverage of ln τ_s ≥ 0.85.
- Fantasia: ICC of ln τ_s ≥ P1 + 0.1.
- Fantasia: held-out score of H_1 not below P1's (lower bound > −0.002).

**C3. Several windows make the split data-determined.**
- Sim A: Jλ_5 median |error| of ln λ ≤ 0.5 × the single-window anchor's error.
- Fantasia: ICC of ln λ (Jλ_5) ≥ 0.6.

Scenario B is reported against the same criteria, but does not decide.

## Predictions

1. **Jw_5 τ_s.** Median |error| ≈ 0.35–0.45 in Sim A, against P1's ≈ 0.7, which is mostly the prior pulling toward 173 s. Fantasia ICC > 0.6. **C1 passes.**
2. **H_1 vs P1.** H_1 improves τ_s accuracy over P1 because the population centre is right, but a single window still carries little information, so H_1 ≈ the population mean. ICC gain ≥ 0.1 (as in `experiments/pooling`). **C2 passes in simulation.** Coverage is uncertain.
3. **Jλ_5.** λ error ≈ 0.3 in Sim A, against ≈ 1.0 for the anchor. **C3 passes in simulation.** In Fantasia the ICC depends on whether λ is stable over 100 min. It may fail if the vagal / sympathetic balance drifts.
4. **Scenario B.** τ_p is biased by the oscillator in every method. More windows do not fix a misspecification.
5. **Held-out.** Shared kinetics generalize at least as well as single-window kinetics.

## Files

- `lib.R`: window profiles, joint fits, hierarchy.
- `sim.R`.
- `real.R`.
- `diag.R`: post-hoc diagnostic (continuous records), added after the Scenario A results.

Outputs go in `_out/` (git-ignored). Run from the repository root.

## Log

- 2026-12-03, first Scenario A run:
  - `hier_fit` had a parenthesis error. Fixed.
  - Hλ failed on every core because the population covariance went singular. Fixed: the log-SDs are clamped to [0.03, 5], a 1e-6 ridge is added, and a failed evaluation counts as 1e12. Rerun.
- The criterion lines in `sim.R` and `real.R` matched every k (lookup `get("k") == k`), so they printed one line per k. Fixed to `S$k == kk`. The values reported below are the k = 5 lines (k = 1 for C2). The Scenario A log still carries the old repeated lines.
- Grids took about 50 min per 400 windows, against the 12 min estimated.
- **Post hoc.** The Scenario A results showed a downward τ_s bias of about 0.9 log for every flat-prior shared fit, and the bias did not shrink with k. `diag.R` was added to test one cause: each 600-s window profiles its own ν0, which removes the slow drive's low-frequency power. It is not part of the pre-registered criteria.

## Results (2026-12-03)

### Scenario A (the model), 40 people

Median |ln error| (bias = median signed error):

| Method | k | τ_p | τ_s (bias) | λ |
|---|---|---|---|---|
| P1 | 1 | 0.130 | 0.681 (+0.68) | 0.726 (anchor) |
| Avg | 5 | 0.116 | 0.639 (+0.64) | 0.794 |
| J | 5 | 0.091 | 0.518 (+0.52) | 0.794 |
| Jw | 5 | 0.143 | 0.891 (−0.89) | 0.794 |
| Jλ | 5 | 0.105 | 0.679 (−0.68) | **0.286** |
| H | 1 | 0.202 | 0.777 (−0.78) | 0.726 |
| H | 5 | 0.145 | 0.864 (−0.86) | 0.794 |
| Hλ | 5 | 0.079 | 0.612 (−0.61) | 0.267 |

Points to note:
- **P1** is pulled up by the production prior (centre 173 s; truth median 80 s).
- **Flat-prior shared fits** are pulled down by about the same amount. More windows do not reduce this bias.
- **The hierarchical population** settles at a τ_s of 23–29 s, against a true 80 s.
- **Coverage of ln τ_s:**
  - H_1: 0.90.
  - H_5: 0.43. As k grows, the intervals shrink around the biased value.
  - Hλ: 0.05–0.25.
- **Coverage of ln λ (Hλ):** 0.65–0.83.

### Scenario B (unmodelled respiratory oscillator)

- **τ_p** is biased by −1.4 log in every flat-prior and hierarchical method, as predicted. P1 is biased by −0.54.
- **τ_s:**
  - J_5's τ_s error falls to 0.33.
  - Every other shared or hierarchical method stays above 1.0.
- **λ:** Jλ does not improve on the anchor (0.67 vs 0.64).
- **Coverage:** the hierarchical intervals cover ln τ_p in 0–8% of cases.

### Fantasia, 40 subjects, interleaved window sets O and E

| Method | k | ICC τ_p | ICC τ_s | ICC λ | median τ_s (s) | held-out vs P1 (nats/beat) |
|---|---|---|---|---|---|---|
| P1 | 1 | 0.83 | 0.12 | 0.91 | 165 | 0 |
| Avg | 5 | 0.96 | 0.64 | 0.97 | 162 | +0.0017 [0.0002, 0.0035] |
| J | 5 | 0.96 | **0.86** | 0.97 | 142 | +0.0053 [0.0034, 0.0075] |
| Jw | 5 | 0.82 | 0.51 | 0.97 | 16 | +0.0088 [0.0066, 0.0110] |
| Jλ | 5 | 0.86 | 0.52 | 0.55 | 16 | +0.0099 [0.0077, 0.0123] |
| H | 1 | 0.82 | 0.49 | 0.91 | 23 | +0.0041 [0.0010, 0.0070] |
| Hλ | 5 | 0.81 | 0.74 | 0.75 | 19 | +0.0097 [0.0074, 0.0123] |

**Flat-prior and hierarchical fits:**
- τ_s collapses to 16–23 s, the same direction as the bias seen in simulation.
- The held-out score favours these fits. It is computed with the same per-window profile (ν0 per window), so it shares the bias and is not an independent check.

**Data-determined λ:**
- Spearman with the anchor: −0.17 (Jλ_5) and −0.09 (Hλ_5).
- Medians: 1.48 (Jλ_5) and 2.50 (Hλ_5), against an anchor of 1.91.

**Young vs older AUC:**
- τ_s and λ: no method separates the groups better than P1.
- Jλ and Hλ lose the λ separation (AUC 0.75 → 0.5–0.57).

### Criteria

| Criterion | Simulation A | Fantasia | Verdict |
|---|---|---|---|
| C1: several windows make τ_s data-determined | Jw_5 / P1 = 1.31 (≤ 0.6): fail | ICC J_5 0.86, held-out lower bound +0.0034: pass | **fails** |
| C2: the hierarchy helps a single window | τ_s ratio 1.14 (≤ 0.8), τ_p ratio 1.55: fail; coverage 0.90: pass | ICC +0.37, held-out lower bound +0.0010: pass | **fails** |
| C3: several windows make the split data-determined | Jλ_5 / anchor = 0.39 (≤ 0.5): pass | ICC Jλ_5 0.55 (≥ 0.6): fail | **fails** (narrowly) |

### Post-hoc diagnostic (`diag.R`)

**D1: Scenario A people, one continuous 3000-s record against five separate 600-s windows.** Median |ln error|:

| Fit | τ_p | τ_s (bias) | λ |
|---|---|---|---|
| continuous, flat prior (Jw) | 0.158 | 0.529 (−0.27) | 0.731 |
| continuous, λ free (Jλ) | 0.089 | **0.377** (−0.28) | **0.221** |
| continuous, production M3 (P1) | 0.116 | 0.437 (+0.44) | 0.731 |
| 5 windows, Jw | 0.143 | 0.891 (−0.89) | 0.794 |
| 5 windows, Jλ | 0.105 | 0.679 (−0.68) | 0.286 |
| 5 windows, J | 0.091 | 0.518 (+0.52) | 0.794 |

**D2: Fantasia, continuous 50-min fits, first against second half (0–3000 s vs 3000–6000 s):**

| Fit | ICC τ_p | ICC τ_s | ICC λ | median τ_s (s) | median λ |
|---|---|---|---|---|---|
| production M3 (P1) | 0.88 | **0.62** | 0.89 | 177 | 2.03 (anchor) |
| flat prior (Jw) | 0.77 | 0.34 | 0.89 | 147 | 2.03 (anchor) |
| λ free (Jλ) | 0.77 | 0.52 | 0.52 | 102 | 1.55 |

What the diagnostic shows:
- **The bias comes from splitting the record.** For the same 50 min of data, one continuous record cuts the flat-prior τ_s bias from −0.89 to −0.27. In Fantasia the median τ_s goes back to 100–150 s, against 16 s with split windows.
- **The cause** is that each window profiles its own ν0. This throws away the slow drive's variance at periods longer than the window. Summing window likelihoods therefore does not add the information that a continuous record carries.
- **The production M3 on a continuous 50-min record** raises the τ_s test–retest ICC from 0.12 (10-min windows) to 0.62, with no change to the method. Part of this is still the prior: the median is 177 s.

## Decision

**Nothing adopted.** All three pre-registered criteria fail:
- Separate windows with shared kinetics do not make τ_s data-determined, because splitting biases it.
- The hierarchical model inherits that bias and, in simulation, does not beat P1 on a single window.
- A free λ is data-determined in simulation but not reproducible in Fantasia (ICC 0.55), and it is unrelated to the anchor.

## What this does and does not show

1. **More data does help, but only as one continuous record.** For τ_s and a free λ, fit the longest stationary continuous stretch available. Do not split it into windows and pool them. For the paper, this is a limitation and a recommendation, not a method change.
2. **Splitting a record into windows with separate ν0 is not neutral for the slow drive.** This applies to any future pooling across windows: in an ICU record, for example, a per-window baseline would need to be shared or modelled as a slow process.
3. **A hierarchical prior built from short windows** would learn a biased population (τ_s ≈ 25 s). A hierarchical model would only make sense on continuous records of 30 min or more.
4. **The held-out likelihood is computed on separate windows with ν0 profiled per window.** It rewards the same bias, so it should not be used to choose τ_s.

## Reproducing it

```bash
Rscript experiments/multiwindow/sim.R
Rscript experiments/multiwindow/real.R
Rscript experiments/multiwindow/diag.R
```
