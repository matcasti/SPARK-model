# Regimes, round 4: the held-out tail, and indices built from regime parameters

> **Short answer (2026-11-06).** Two obstacles stood between the gated regime model (HMMg) and replacing M3. Neither was removed.
> 1. **Held-out losses.** Its losses on held-out beats come from a few outlier beats. A robust predictive density, applied equally to both models, brings it to parity with M3 (−0.002 nats/beat). But the 95% lower bound (−0.016) still crosses the pre-set margin of −0.01, so non-inferiority is not shown. This analysis was also chosen after seeing the plain result.
> 2. **Person-level indices.** Indices built from the regime parameters are *less* reliable than M3's state indices.
>
> M3 stays the default for person-level latent states. Nothing in this folder changes the published model, pipeline or manuscript.

This is the last of four rounds; the overview is in [`../README.md`](../README.md). Terms are explained in [`experiments/README.md`](../../README.md#glossary).

Our code changes after the round-3 validation freeze are additive. The defaults reproduce the frozen results, and the one-regime filter equals M3's to 10⁻¹³.

## 1. The held-out tail

**Diagnosis.** The losing recordings (163 and 164 in validation; 104 and 099 in development) lose almost everything in a few beats. In 163, 93% of the tail loss sits in the worst 10% of beats, with a minimum of −127 nats in a single beat. These beats fall around stretches of 20 bpm or abrupt jumps that the artefact gate does not flag.

The regime model's σ² is 3–12 times smaller than M3's, because the regimes absorb the non-stationarity. So an outlier beat costs it that many times more.

**Candidate fixes, designed only on development data** (`tail_dev.R`: 154 exercise recordings used before the validation, plus 10 PRCP). Held-out score minus M3 (mean / median / worst):

| Candidate | Exercise (153) | PRCP (10) |
|---|---|---|
| none (as validated) | −0.016 / +0.007 / −2.35 | +0.021 / +0.015 / 0.00 |
| σ² inflated ×2, ×4, ×8, ×16 | +0.023 / −0.069; −0.12 / −0.28; −0.37; −0.66 | worse (−0.06 to −0.78) |
| σ² floor at 0.25, 0.5, 1 times M3's | −0.08, −0.10, −0.26 (worst −5.2 to −5.9) | +0.020, −0.004, −0.100 |
| **contamination density (ε 0.01, κ 25 or 100), same for both models** | **+0.005 / +0.008 / −0.35** | **+0.021 / +0.017 / 0.00** |

- **Inflating or flooring σ² is the wrong fix.** The model is not overconfident on average, only on outlier beats.
- **A contamination density is the right one.** It mixes a small probability of a wide error into the predictive density (`logdens_rob` in `reg2_filter`), which bounds the cost of an outlier beat. It brings the worst loss from −2.35 to −0.35. Both models are scored with the same density, so M3 gets the same protection.

**Applied to the 109 validation recordings** (`tail_validate.R`). These recordings are not independent: we had seen them under the plain density, and their worst tails motivated this check.

| Density | Mean [95% CI] | Median | Trimmed mean | Better than M3 | Worst |
|---|---|---|---|---|---|
| plain | −0.036 [−0.094, 0.002] | – | – | – | −2.53 |
| robust | **−0.002 [−0.016, 0.010]** | +0.002 | +0.001 | 52% | −0.43 |

The point estimate is at parity, but the lower bound is below the −0.01 margin (one-sided p = 0.12). **Non-inferiority is not established**: the data cannot exclude a loss of 0.01–0.016 nats per beat. Because the robust endpoint was declared after seeing the plain result, even a pass would have been exploratory.

## 2. An index from the regime parameters (split-half reliability, PRCP)

Each PRCP recording was cut between its third and fourth manoeuvre, and each half was fitted independently (`prcp_halves.R`). The table shows the correlation between halves across people (n = 9–10, so the intervals are wide):

| Index | Pearson | Spearman |
|---|---|---|
| M3 block effect, vagal | 0.93 | 0.88 |
| M3 block effect, sympathetic | 0.88 | 0.89 |
| Regime model block effect, vagal | 0.84 | 0.72 |
| Regime model block effect, sympathetic | 0.34 | 0.18 |
| Regime target μ_p (vagal) | 0.08 | 0.38 |
| Regime target μ_s (sympathetic) | 0.74 | 0.00 |
| Rate change (−μ_p + μ_s) | 0.31 | 0.30 |
| Fraction of time in the regime | 0.73 | 0.55 |

**None of the regime-based indices is as reliable as M3's block effects.**
- μ_s has a high Pearson but a null rank correlation, driven by one or two people.
- μ_p and the rate change are unreliable.
- The fraction of time in the regime mostly reflects how many manoeuvres each half contains.

The gate opened in both halves for 9 of 10 people.

## What this does and does not show

- **It shows** that the regime model's held-out weakness is about outlier beats, not about the model being wrong on average. A robust density fixes the worst losses for both models.
- **It shows** that person-level indices from the regime model are less reliable than M3's. Our priorities are informative, robust latent states, with a fit not worse than M3, so **the regime model does not displace M3**.
- **It does not show** a formal non-inferiority on held-out prediction, which would need a fresh sample: the 109 recordings are now used.
- **The regime model remains the better tool** for fit quality, residual structure and detecting and dating transitions.

## Reproducing it

```bash
Rscript experiments/regimes/v3/tail_dev.R
Rscript experiments/regimes/v3/tail_validate.R
Rscript experiments/regimes/v3/prcp_halves.R
```

Outputs go in `_out/`.
