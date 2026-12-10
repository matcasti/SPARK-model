# Is the vagal/sympathetic split well posed? An analytic answer

> **Short answer (2026-12-02).** The split is **structurally identifiable but practically ill conditioned.**
> - **Identifiable:** two drives with different time scales give a unique decomposition of the spectrum.
> - **Ill conditioned:** at the paper's 10-minute windows, the data alone know the variance ratio λ only within a factor of about 2.4, and τ_s only within a factor of about 3.4. On real fits, τ_s is about 95% prior and λ is set by the anchor in about 9 of 10 recordings.
>
> The analytic boundary coincides with the simulated one of `experiments/identifiability`, and explains why the paper makes the split conditional on the anchor and the priors. One pre-registered check failed: the analytic information did not match the observed curvature closely enough. So we treat the numbers as qualitative except in long records. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, λ_P, τ_p, τ_s, anchor, Fisher information, Cramér–Rao bound) are explained in [`experiments/README.md`](../README.md#glossary).

## Motivation

Sadoun et al. (arXiv 2606.03679, 2026) treat the reconstruction of a latent autonomic input from heart rate as an inverse problem. They ask for well-posedness in the sense of Hadamard:
- existence;
- uniqueness (left-invertibility);
- stability, through an explicit bound on how much output error is amplified in the input.

They then use that bound to choose the margins of their identifiability constraints. Their estimator (a per-subject neural network on a deterministic model) does not transfer to SPARK. The framing does.

M3 is linear and Gaussian, so the same three questions have closed-form answers:
- **Uniqueness** is structural identifiability of the parameters from the second-order structure of the RR series.
- **Stability** is the Fisher information, whose inverse (the Cramér–Rao bound) is the conditioning constant: the smallest error any unbiased estimator can reach for a given recording length.

The paper's identifiability evidence so far is empirical:
- multi-start fits (Main 3.1);
- the boundary simulation of `experiments/identifiability` (split recovered when τ_s/τ_p ≥ 10 and the recording is ≥ 10 min);
- the reparametrization check (`experiments/reparam`: τ intervals calibrated only when the model is right).

This experiment asks whether an analytic account reproduces that evidence. If it does, it explains *why* the anchor and the time-scale priors are needed, and gives a design formula (how long a recording must be).

## Model as seen by the analysis (`lib.R`)

The pacing rate is ν(t) = ν0 − x_p(t) + x_s(t), where:
- x_p is an OU process with rate κ_p and variance λσ²;
- x_s is an OU process with rate κ_s and variance σ²;
- the threshold jitter adds white noise of intensity σ²λ_R to the accumulated phase.

The rate series y_k = 1/RR_k is approximated as:
- the beat average of ν(t) over a fixed interval Δ = 1/ν0;
- plus white noise of variance σ²λ_R/Δ.

Its autocovariance in closed form, for an OU process of rate κ and variance V averaged over Δ, with x = κΔ:
- c(0) = 2V(x − 1 + e^−x)/x²;
- c(h) = V(1 − e^−x)² e^−x(h−1)/x² for h ≥ 1;
- c_y(h) = σ²[λ c_p(h) + c_s(h)] + 1{h = 0}·σ²λ_R/Δ.

Parameters, on the log scale: θ = (ln κ_p, ln κ_s, ln λ, ln λ_R, ln σ²). ν0 enters only the mean and Δ.

Quantities:
- **Exact information of N beats:** F_ij = ½ tr(Σ⁻¹ ∂_iΣ Σ⁻¹ ∂_jΣ), with Σ the N × N Toeplitz covariance. About 1 s for 720 beats.
- **Whittle information:** F_ij = N ∫₀^½ ∂_i ln S ∂_j ln S df. This is the asymptotic form, used for the closed-form reading and checked against the exact one.
- **Cramér–Rao SDs** of ln τ_p, ln τ_s and ln λ, with σ² and λ_R as nuisance parameters. Two versions:
  - λ free: what the data alone say about the split;
  - λ fixed: what M3 does, through the anchor.
- **Prior information:** the negative Hessian of M3's log-priors (log-normal on ln τ, Beta on the separation U, log-normal on the jitter) in the same coordinates. The data share of a parameter is F/(F + prior), computed after removing the nuisance parameters.
- **Wiener bound for the states:** the best mean-squared error of x_s (and x_p) given the true parameters, from the non-causal Wiener filter, MSE = ∫ S_s S_rest / S_y. It is converted to a best attainable correlation √(1 − MSE/V). This is a different notion of identifiability from the parameters: how well the states can be recovered even if the split is known.

## Questions and predictions (fixed before the first run)

### Q1. Uniqueness (structural identifiability)

**Claim to check.** The spectrum of y is a constant plus a sum of two Lorentzians (aliased by beat sampling). Its partial-fraction decomposition is unique when κ_p ≠ κ_s, λ > 0 and σ² > 0, with labels fixed by κ_p > κ_s. So θ is identified from the second-order structure.

**Degeneracies** (the analogues of the paper's non-degeneracy and non-saturation margins):
- κ_p → κ_s: the two poles merge;
- λ → 0 or λ → ∞: one drive vanishes;
- κ_s T → small: the slow pole is not resolved within the record;
- the fast Lorentzian falling below the jitter floor.

**Check.** On a grid (τ_s/τ_p 1.1–300, λ 0.05–50, T 120–3600 s, λ_R 0.005–2), the exact information is full rank everywhere off the diagonal (condition number < 1e12), and the condition number diverges at each degeneracy.

### Q2. Is the analytic information the information of the actual likelihood?

**Simulations.** 100 recordings per cell from `simulate_rr` (the production generator), seeds "conditioning q2 <cell> <i>". Cells (τ_p = 4 s, λ_R = 0.02, σ² = 9e-4, ν0 = 1.2 unless stated):

| Cell | τ_s (s) | λ | T (s) |
|---|---|---|---|
| P (production) | 150 | 2.5 | 600 |
| P300 | 150 | 2.5 | 300 |
| P1800 | 150 | 2.5 | 1800 |
| R4 (poor separation) | 16 | 2.5 | 600 |
| L20 (vagal dominant) | 150 | 20 | 600 |

**For each recording**, using the production filter's likelihood (LL_star, which profiles ν0 and σ²) with no priors and λ free:
- the observed information: the numerical Hessian of −LL_star at the true (ln κ_p, ln κ_s, ln λ, ln λ_R);
- the local ML estimate, by BFGS started at the truth.

**Scores, per cell:**
- the SD implied by the mean observed information, against the exact Cramér–Rao SD (with σ² as nuisance; ν0 does not enter the covariance);
- the empirical SD of the local ML estimates, against the same bound.

**Criterion.** "Analytic information valid" requires the ratio of observed-information SD to analytic SD to lie within [0.8, 1.25] for ln τ_p, ln τ_s and ln λ in at least 4 of the 5 cells.

**Predictions.**
- The analytic SDs match the observed information within that range.
- The ML spread exceeds the bound where the bound is large (SD > 0.5: non-linearity and ridges), and matches it where it is small.

### Q3. Does the analytic account reproduce the empirical identifiability boundary?

**Data.** The 30 distinct cells of `experiments/identifiability/_out/sim.rds`, re-used without new simulations. Two axes, each at 300, 600 and 1800 s:
- τ_s/τ_p from 1.5 to 100 at λ = 2;
- λ from 0.2 to 20 at τ_s/τ_p = 30.

**For each cell, compute:**
- the analytic SD(ln λ) with λ free;
- SD(ln τ_s) with λ fixed;
- the Wiener bound on the correlation of x_s and x_p.

**Predictions:**
- (a) Spearman correlation across cells between analytic SD(ln λ) and the M0 one-process share: ≥ 0.7.
- (b) Spearman between the Wiener correlation bound of x_s and the median M3 correlation of x_s: ≥ 0.7. Every cell's M3 median lies below its bound: M3 estimates the parameters and uses a causal filter.
- (c) The contour SD(ln λ) = 1 (the split known only within a factor e) falls between τ_s/τ_p = 4 and 30 at 600 s, as the empirical boundary (ratio 10) suggests.

### Q4. How much of each M3 estimate comes from the data? (real recordings)

**Method.** For the 313 recordings, compute at each recording's stored M3 fit (`results/fit_*.rds`: κ_p, κ_s, λ_P, λ_R, σ², ν0, number of beats):
- the analytic SDs from the data alone (λ free, and λ fixed);
- the prior information;
- the data share of ln τ_p and ln τ_s.

**Predictions:**
- (a) ln τ_s: median data share ≤ 0.2 in every dataset. This is the analytic reason for its low test–retest ICC (0.31).
- (b) ln τ_p: median data share ≥ 0.4 in Fantasia, lower in the exercise cohort (non-stationary, τ_p at the edge of its prior).
- (c) The data alone give SD(ln λ) ≥ 0.7 in at least 75% of recordings. The split is not determined by the RR series, consistent with `experiments/anchors` (the likelihood is flat in λ_P), so the anchor is needed rather than a convenience.
- (d) Across the 40 Fantasia subjects, the data share of ln τ_s correlates positively (Spearman > 0) with test–retest agreement, measured as minus |Δ ln τ_s| between the pipeline's two windows. This is an exploratory, weak test.

### Q5. Margins: is the separation prior where the conditioning says it should be?

The paper tunes its constraint margins from its stability bound. The analogue here:
- At the production setting (τ_p = 4 s, λ = 2.5, T = 600 s), compute SD(ln λ) and SD(ln τ_s) as functions of U = (κ_p − κ_s)/(κ_p + κ_s).
- Find U* such that SD(ln λ) ≤ 1 for U ≥ U*.
- Report the mass that the production Beta prior (mode at a ratio of 20, weight 10) puts below U*.

This is descriptive, with no decision attached. It says whether the prior excludes the ill-conditioned region, or whether that margin is set by the log-normal τ priors instead.

### Outputs that do not need a criterion

- A design table: the minimum recording length for SD(ln τ_s) ≤ 0.5 and SD(ln λ) ≤ 0.5 from the data alone, across τ_s ∈ {60, 100, 150, 300} s and λ ∈ {0.5, 2, 8}.
- A figure: log10 SD(ln λ) over (τ_s/τ_p, T), with the empirical boundary cells overlaid.

## Decision (what this can change)

Nothing in M3 or the submitted paper. If Q2 passes and Q3 meets (a) or (b), the analytic account goes into the revision round as:
- an answer for reviewers to "Is the split identifiable at all?";
- a candidate supplement paragraph: identifiability is structural, conditioning is poor, and the numbers show where the priors and the anchor take over.

If Q2 fails, the results are reported as qualitative only, and the reason (the approximation that failed) is recorded.

## Limits of the approach (stated in advance)

- **Stationarity.** The analysis is for the stationary model. Real recordings are non-stationary (exercise, tilt), which adds information about the slow drive through level changes. So Q4 is a lower bound on what the data say about τ_s in non-stationary records.
- **Approximations.** It uses the second-order (Gaussian) structure with fixed Δ beat sampling and the linearization 1/RR. Stage 0 checks this approximation.
- **A bound, not an estimate.** Cramér–Rao is a local bound for unbiased estimators. M3 is a biased (MAP) estimator, so the data share, not the bound alone, is the relevant quantity for M3.

## Files

- `lib.R`: covariance, spectrum, information, priors, Wiener bound.
- `stage0.R`: feasibility check.
- `analytic.R`: Q1, Q3, Q5, the design table and the figure.
- `q2.R`: simulations.
- `real.R`: Q4.

Outputs go in `_out/` (git-ignored); the figure is `_out/conditioning_map.png`. Run from the repository root.

## Log

- **2026-12-02, Stage 0** (`stage0.R`, plus a 60-simulation re-check).
  - **Closed-form check.** The closed-form autocovariance of 1/RR matches long simulations (60 × 6000 s, after correcting the sample autocovariance for the divisor N and the subtracted mean). Ratios were 0.99–1.03 at lags 0–100 beats, within 1–2 standard errors, for (ν0, λ) = (1.02, 0.9), (1.2, 0.9) and (1.02, 2.5). A first run with 20 simulations had shown 5–15% shortfalls in one set; that was Monte Carlo noise.
  - **Exact vs Whittle information** at the production set (720 beats) agree within 5%:

    | | SD(ln κ_p) | SD(ln κ_s) | SD(ln λ) |
    |---|---|---|---|
    | Exact | 0.19 | 1.29 | 0.85 |
    | Whittle | 0.19 | 1.26 | 0.89 |

    The exact computation takes 1.1 s.
  - **Not yet a result.** These values already suggest the predicted pattern: τ_s is barely informed by 10 min of stationary data (a data-only SD of 1.3 against the prior's 0.28), and the split is only weakly informed (0.85).
- **2026-12-02, run.** All scripts ran once. Deviations from the design:
  - The information is exact up to 1500 beats and Whittle above that (the long Q1 cells, PRCP and part of the exercise cohort), because the exact computation needs N × N matrices. The two agree within 5% at 720 beats (Stage 0).
  - The design table uses a grid of lengths, not a search.
  - In Q2, the SD of the local ML estimates is reported as a MAD, because single runs to the edge of the parameter space inflate the SD.

## Results (2026-12-02)

### Q1. Uniqueness: holds, except at the degeneracy itself

- **Away from the degeneracy:** for every τ_s/τ_p ≥ 1.5 (216 of 252 grid cells), the information is full rank, with condition number ≤ 3e9.
- **At the degeneracy:** at τ_s/τ_p = 1.1 the condition number is 2e10–2e13. It exceeds the pre-registered 1e12 in 12 cells, all of them at a ratio of 1.1 with λ at an extreme (0.05 or 50), where the merging poles and a vanishing drive combine.
- **Along each degeneracy** the conditioning diverges as expected. SD(ln λ) at the production setting (600 s, λ 2.5):

  | τ_s/τ_p | 1.1 | 1.5 | 3 | 10 | 30 | 100 | 300 |
  |---|---|---|---|---|---|---|---|
  | SD(ln λ) | 6900 | 94 | 5.6 | 1.09 | 0.84 | 1.04 | 1.27 |

  - It also rises for λ → 50 (4.4) and for short records (1.8 at 2 min).
  - It is insensitive to the jitter level (0.83–0.88 for λ_R from 0.005 to 2).
- **The conditioning is not monotone in the time-scale ratio.** At a fixed recording length it is best near τ_s/τ_p ≈ 20–30 and worsens again at larger ratios. There, the slow drive is not resolved within the record (κ_s T small).

### Q2. Analytic vs observed information: fails the pre-registered criterion (1 of 5 cells)

SDs on the log scale. Columns:
- **Analytic:** exact Cramér–Rao.
- **Observed:** from the mean observed information of the production filter at the truth, over 100 simulations.
- **ML MAD:** the spread of local ML estimates started at the truth.

| Cell | Parameter | Analytic | Observed | ML MAD | Observed / analytic |
|---|---|---|---|---|---|
| P (600 s) | ln τ_p | 0.20 | 0.21 | 0.19 | 1.05 |
| | ln τ_s | 1.29 | 2.99 | 0.97 | 2.32 |
| | ln λ | 0.86 | 1.44 | 1.48 | 1.68 |
| P300 | ln τ_p | 0.28 | 0.21 | 0.28 | 0.76 |
| | ln τ_s, ln λ | 1.90, 1.17 | not positive definite | 1.02, 3.07 | — |
| **P1800** | ln τ_p | 0.11 | 0.11 | 0.10 | **1.02** |
| | ln τ_s | 0.73 | 0.82 | 0.65 | **1.13** |
| | ln λ | 0.51 | 0.55 | 0.51 | **1.09** |
| R4 (ratio 4) | all | 0.56 / 1.97 / 3.11 | not positive definite | 0.36 / 0.78 / 1.11 | — |
| L20 (λ 20) | ln τ_p | 0.17 | 0.34 | 0.19 | 1.99 |
| | ln τ_s | 3.34 | 8.22 | 1.18 | 2.46 |
| | ln λ | 2.04 | 2.96 | 3.49 | 1.45 |

The observed information at the truth was not positive definite in 20 (P1800) to 90 (L20) of the 100 recordings per cell.

**What the failure means.** The analytic information equals the filter's information where the problem is well conditioned:
- in P1800, all three ratios are within 13%;
- ln τ_p matches in every cell except R4, measured by the ML spread (0.92–1.09).

Where the analytic SD is about 1 or more, the likelihood of a single recording is far from quadratic: flat, ridge-shaped, often indefinite at the truth. There, neither the mean curvature nor the bound describes the actual spread:
- the ML spread of ln λ is 1.7–2.6 times the bound (except at ratio 4, where local fits stay near their start);
- the ML estimates of ln τ_s pile up about one log unit below the truth (median bias −1.0 at 600 s, −0.5 at 1800 s), even without priors.

So the bound is a valid number only in the well-conditioned regime, and a qualitative signal of non-identifiability elsewhere.

### Q3. The empirical boundary: reproduced in shape, mixed by the pre-registered criteria

The 30 cells of `experiments/identifiability`:
- **(a) Fails.** Spearman correlation between the analytic SD(ln λ) and the M0 one-process share is 0.52 (prediction ≥ 0.7). The one-process share mixes identifiability with the optimizer: it is 0.80–0.87 at λ = 0.2 even where SD(ln λ) is 0.45. Against the spread of the M0 λ errors (MAD), the Spearman correlation is 0.87. This comparison was not pre-registered.
- **(b) Passes.** Spearman between the Wiener bound on the correlation of x_s and the median M3 correlation is 0.92 (x_p: 0.96). M3 lies below the bound in 30 of 30 cells. The gap is 0.08–0.39 for x_s: estimated parameters plus a causal filter. The gap is largest at the extremes of λ and at ratio 100 with short records.
- **(c) Passes.** SD(ln λ) = 1 is reached at τ_s/τ_p = 10.5 for 600 s (5.6 for 1800 s), where the empirical boundary put it (10). At 300 s the bound never reaches 1 (minimum 1.10). The non-monotone shape matches the empirical one: M3's correlation of x_s falls again at ratio 100 in short records (0.55 at 5 and 10 min, 0.80 at 30 min).

See `_out/conditioning_map.png`.

### Q4. Real recordings: the data barely inform τ_s or the split

Data-only quantities at each recording's M3 fit (stationary bound):

| Dataset | n | Beats | Data share ln τ_p | Data share ln τ_s | SD(ln τ_s), data, λ fixed | SD(ln λ), data | SD(ln λ) ≥ 0.7 |
|---|---|---|---|---|---|---|---|
| Fantasia | 40 | 604 | 0.37 | 0.05 | 1.21 | 0.86 | 100% |
| PRCP | 10 | 4274 | 0.75 | 0.21 | 0.52 | 0.41 | 20% |
| Exercise | 263 | 1426 | 0.32 | 0.04 | 1.24 | 1.49 | 90% |

Against the predictions:
- **(a)** ln τ_s data share ≤ 0.2 in every dataset: holds in Fantasia and exercise (0.04–0.05); **misses narrowly in PRCP (0.21)**, the only dataset with long records.
- **(b)** ln τ_p ≥ 0.4 in Fantasia: **misses narrowly (0.37)**. It is lower in the exercise cohort, as predicted (0.32).
- **(c)** SD(ln λ) ≥ 0.7 in at least 75%: **holds (89%; ≥ 1 in 67%)**.
- **(d)** τ_s data share vs Fantasia test–retest agreement: **fails (Spearman −0.09)**. The share hardly varies between subjects (0.03–0.06), so it cannot rank them.

### Q5. The separation margin is set by the τ priors, not by the Beta prior

At the production setting:
- SD(ln λ) ≤ 1 requires U ≥ 0.847 (τ_s/τ_p ≥ 12).
- The Beta separation prior (Beta(10.05, 1.95)) puts **46%** of its mass below that.
- The log-normal τ priors put **0.01%** below it (implied ratio median 41).

So the region where the split is ill conditioned is excluded by the τ priors, and the Beta term barely contributes to this margin.

### Design table (data alone, stationary, τ_p = 4 s)

Shortest length on the grid for SD ≤ 0.5 (a factor of 1.65):

| τ_s | λ = 0.5 | λ = 2 | λ = 8 |
|---|---|---|---|
| 60 s | τ_s 30 min, λ 30 min | τ_s 45 min, λ 30 min | τ_s 2 h, λ 2 h |
| 100–150 s | τ_s 30 min, λ 20–30 min | τ_s 1 h, λ 30 min | τ_s 3 h, λ 1.5 h |
| 300 s | τ_s 30 min, λ 45 min | τ_s 1 h, λ 1 h | τ_s 3 h, λ 1.5 h |

## Decision

By the pre-registered rule, Q2 failed, so **the results are qualitative only**. The analytic SDs are not to be quoted as error bars for M3 except in the well-conditioned regime: 30-min records, or τ_p in any record. The reason is that the single-recording likelihood is far from quadratic wherever the bound is large, so the bound under-describes the spread of ln λ and does not describe the bias of ln τ_s. Nothing changes in M3 or the paper.

## What this does and does not show

1. **The split is structurally identifiable but practically ill conditioned.** Both statements are now shown analytically, not only by multi-start fits. Uniqueness holds wherever τ_s ≠ τ_p and both drives carry variance. At the paper's recording length (10 min), the data alone know λ only within a factor of about 2.4 (SD 0.86), and τ_s within a factor of about 3.4 (SD 1.2), even with λ fixed. In Sadoun et al.'s terms, existence and uniqueness hold and stability fails.
2. **It explains the paper's empirical identifiability result.** The SD = 1 contour falls at the empirical boundary (ratio 10 at 10 min). The Wiener bound ranks the cells as M3's state recovery does (0.92), with M3 always below it. It also predicts the non-monotone loss at large ratios in short records, which the boundary experiment showed but did not explain.
3. **Where M3's estimates come from, per recording.**
   - τ_s is 95% prior at 10–25 min. This is the analytic reason for its poor test–retest reliability.
   - τ_p is about one third data.
   - The split is set by the anchor in about 9 of 10 recordings.
   - Only the long PRCP records (70 min) carry real information on τ_s (21%) and λ (SD 0.41).

   These figures are a lower bound for non-stationary records, whose level changes add information that the stationary analysis ignores.
4. **The Beta separation prior is nearly redundant for this purpose.** The log-normal τ priors already keep the fit out of the ill-conditioned region. This is worth knowing if the prior structure is ever simplified, but it is no reason to change the paper.
5. **Design consequence.** Data-determined τ_s or λ needs about 30 min to 1 h of stationary recording (2–3 h when the vagal drive dominates).

**Use in the revision round (qualitative).** If a reviewer asks whether the split is identifiable at all, the answer has three parts:
- yes, structurally (unique decomposition of two Lorentzians);
- no, practically, at 10 min, which is why the paper makes the split conditional on the anchor;
- the analytic boundary coincides with the simulated one.

Quote numbers only from the well-conditioned rows, or as orders of magnitude.

## Reproducing it

```bash
Rscript experiments/conditioning/stage0.R
Rscript experiments/conditioning/analytic.R
Rscript experiments/conditioning/q2.R
Rscript experiments/conditioning/real.R
```
