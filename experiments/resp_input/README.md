# M3 with measured respiration as an input: is a follow-up paper viable?

> **Short answer (2026-12-09).**
> - **Stage 1 is viable, and strong.** Adding measured respiration to M3 as a known input is the largest improvement to M3 in any of our experiments:
>   - held-out prediction improves by 0.19 nats per beat (Fantasia) and 0.26 (Lancaster), about three times the gain of a latent respiratory oscillator, while a placebo with misaligned respiration loses;
>   - the fitted respiratory gain G behaves as a reliable, pharmacologically specific vagal index: test–retest ICC 0.92, young vs older AUC 0.99, abolished by atropine, untouched by propranolol.
> - **Stage 2 is inconclusive.** We asked whether G tracks vagal *level* within a recording. It does in Fantasia (belt respiration) but not in Lancaster (CO₂, 5-min segments).
>
> This is the proposed basis for a follow-up paper. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, held-out score, nats/beat, ICC, AUC, KS, PACF, τ_p, SD_p, SD_s) are explained in [`experiments/README.md`](../README.md#glossary).

## Question

`experiments/xs_level` and `experiments/closed_form` showed two things:
- From one RR stream the vagal/sympathetic split of sustained changes is set by the prior.
- The respiratory-band amplitude is a vagal gauge across large tonic changes (blockade) but not within a record, where breathing pattern dominates and even inverts the sign of the coupling.

So the natural base for a follow-up paper is **M3 plus measured respiration as a known input**, not V2AT. This experiment asks two questions with the data at hand:
1. **Stage 1:** does a measured respiratory input improve M3 (fit, forward prediction, τ_p, reliability), and is its respiratory gain a valid vagal index?
2. **Stage 2:** once normalised by measured respiration, does the respiratory gain track vagal *level* within a record? This is the precondition for a level-attribution model, which the raw amplitude failed.

## Data with respiration

| Data | Respiratory signal | Use |
|---|---|---|
| Fantasia (40 subjects, 20 young / 20 older, supine rest) | respiration channel, 250 Hz (`data-raw/fantasia/*.dat`), reduced to 10 Hz | windows A/B (600–1200 s, 1200–1800 s) of the pipeline |
| Lancaster blockade (7 subjects; saline, atropine, double blockade; day 2 propranolol) | expired CO₂, 500 Hz, from the local zip, reduced to 10 Hz by `prep_co2.py` | each 300-s protocol segment, spontaneous and paced 0.25 Hz |

PRCP and exercise have no respiration.

CO₂ marks the respiratory phase (expiration plateau), not volume. Its transfer to heart rate has a different lag and shape from a belt signal, which the lags absorb.

## Model (`lib.R`)

Production M3 (OU drives, IPFM observation, production priors, wavelet anchor λ, three starts) plus extra regressors in the observation:

  1 = ν0·Δ_k + Σ_j b_j ∫_beat u(t − τ_j) dt + ∫_beat (−x_p + x_s) dt + jitter

- u is the respiratory signal, band-passed 0.05–1 Hz and standardised.
- The lags τ_j form a finite impulse response of the respiratory → rate transfer.
- The coefficients b_j are profiled by GLS together with ν0, as in `experiments/m3plus` (`ext_filter.cpp`).
- **Respiratory gain:** G = |Σ_j b_j e^{−i2πf_r τ_j}| at the respiratory peak f_r, in Hz of rate per SD of respiration.

**Variants:**

| Code | Respiratory input | Purpose |
|---|---|---|
| M3 | none | reference |
| **M3R** | lags −2 … 4 s, step 0.5 s (13 regressors) | main |
| M3Rc | lags 0 … 4 s (causal, 9 regressors) | the real-time question |
| M3Rλ | M3R, with the anchor recomputed on the RR after removing the fitted respiratory component | the anchor no longer counts respiratory power as fast-vagal |
| M3P | M3R with the respiration circularly shifted by half the window | placebo: any gain here is overfitting |
| M3O | none; latent damped oscillator (`m3plus` M3O, frequency grid) | is *measured* respiration better than a latent one? |

## Scores

- **In-sample:** ΔLL, KS pass, PACF violations, τ_p (median, share in the prior range 3–6 s), λ, share of rate variance explained by the input.
- **Held-out:** fit on the first 70% of the beats, then the mean log predictive density of the last 30% with every coefficient, ν0 and σ² fixed from the head. Fantasia windows A and B.
- **Reliability:** Fantasia A/B ICC of ln SD_p, ln SD_s, τ_p and ln G.
- **Validity of G:**
  - Fantasia young vs older AUC (RSA is larger in the young);
  - Lancaster ratio to the same-breathing saline segment (expected: atropine and double blockade about 0.1, propranolol about 1).
- **Blockade split:** SD_s ratio under atropine (M3: 0.26; `experiments/blockade`). Does removing measured respiration change the split?
- **Stage 2, within-record coupling** (`coupling()`): in 60-s windows, step 15 s, local G (OLS of band-passed rate on the respiratory lags) against local mean rate; Spearman correlation per record. The raw envelope amplitude is the comparison. A vagal-level gauge needs a negative correlation.

## Viability criteria (fixed before the first run)

| | Criterion |
|---|---|
| V1 | Fantasia held-out gain of M3R over M3 > 0 with bootstrap 95% lower bound > 0 |
| V2 | placebo M3P: no held-out gain (lower bound ≤ 0) |
| V3 | M3R moves τ_p into the prior range more often than M3 |
| V4 | ICC of ln SD_p and ln SD_s ≥ M3 − 0.05; ICC of ln G ≥ 0.75 |
| V5 | G higher in young (AUC ≥ 0.7); Lancaster atropine G ratio ≤ 0.3 and propranolol 0.7–1.4 |
| V6 (stage 2) | median within-record Spearman(ln G_local, rate_local) < 0 with ≥ 60% of records negative, in Fantasia and in Lancaster saline |

- **Stage 1 is viable** if V1–V5 hold.
- **Stage 2 is viable** if V6 holds.

## Files

- `prep_co2.py`: Lancaster CO₂ from the zip to 10 Hz (`_out/co2/`).
- `lib.R`: respiratory signals, design matrix, fit, held-out, gain, coupling.
- `fantasia.R`: Fantasia batteries.
- `lancaster.R`: Lancaster batteries.

Run from the repository root with `PATH=/usr/bin:$PATH`. Outputs go in `_out/` (git-ignored).

## Log
- 2026-12-09, preparation:
  - Lancaster CO₂ extracted for 14 sessions.
  - Fantasia respiration read from the raw files: format 16 for f1, format 212 with 3 channels for f2.
  - **Alignment.** Against the per-beat `resp` column of the processed CSVs, the best lag is −0.4 to −0.8 s (median −0.5), with correlation 0.60–0.97 (median 0.85). The processed beat clock runs about 0.5 s behind the raw signal clock, and the lags (−2 … 4 s) absorb it.
  - **Smoke test on f1y01, window A.**
    - M3R explains 51% of the rate variance.
    - ΔLL +383; held-out +0.47 nats/beat over M3.
    - τ_p 1.5 → 3.0 s.
- 2026-12-09, single run of both batteries (`_out/fantasia.log`, `_out/lancaster.log`).

## Results

**Fantasia** (40 subjects × windows A/B; held-out on both windows).

| Variant | ΔLL (median) | KS pass | PACF viol. | τ_p median (share in 3–6 s) | rate var. explained by input | Held-out gain vs M3, nats/beat [95% CI] |
|---|---|---|---|---|---|---|
| M3 | 0 | 0.66 | 6.4 | 4.37 s (0.59) | – | 0 |
| **M3R** | +169 | 0.45 | 4.0 | 5.05 s (0.62) | 0.12 | **+0.189 [0.115, 0.252]** |
| M3Rc (causal) | +159 | 0.49 | 4.1 | 5.04 s (0.61) | 0.13 | +0.204 [0.140, 0.259] |
| M3Rλ | +169 | 0.44 | 4.1 | 4.97 s (0.62) | 0.12 | +0.190 [0.116, 0.252] |
| M3P (placebo) | +6 | 0.71 | 6.3 | 4.38 s (0.54) | 0.01 | −0.031 [−0.045, −0.019] |
| M3O (latent oscillator) | +31 | 0.74 | 5.0 | 4.85 s (0.69) | – | +0.067 [0.042, 0.099] |

| Variant | ICC ln SD_p | ICC ln SD_s | ICC τ_p | ICC ln G | AUC young: SD_p | SD_s | ln G |
|---|---|---|---|---|---|---|---|
| M3 | 0.91 | 0.82 | 0.86 | – | 0.90 | 0.81 | – |
| M3R | 0.90 | 0.80 | 0.79 | **0.92** | 0.93 | 0.80 | **0.99** |
| M3Rc | 0.90 | 0.80 | 0.81 | 0.93 | 0.93 | 0.80 | 0.99 |
| M3Rλ | 0.90 | 0.80 | 0.80 | 0.92 | 0.92 | 0.84 | 0.99 |
| M3P | 0.91 | 0.82 | 0.86 | 0.50 | 0.91 | 0.81 | 0.82 |
| M3O | 0.94 | 0.78 | 0.66 | – | 0.97 | 0.77 | – |

**Stage 2, Fantasia.** The within-window correlation of local G with local rate has median −0.22, negative in 78% of windows. The raw respiratory amplitude gives 0.00 (50%) on the same windows. Normalising by measured respiration reveals the negative coupling that the raw amplitude hid.

**Lancaster** (78 segments of 300 s; CO₂ input). Median ratio to the same-breathing saline segment:

| | atropine low | atropine high | double | propranolol |
|---|---|---|---|---|
| G (M3R), spontaneous / paced | 0.85 / 0.84 | **0.11 / 0.07** | **0.08 / 0.13** | **1.07 / 1.04** |
| SD_s, M3 (spontaneous) | 0.83 | 0.89 | 0.40 | 0.78 |
| SD_s, M3R (spontaneous) | 0.83 | 0.80 | 0.47 | 0.89 |

- **Held-out:** M3R +0.256 nats/beat (lower bound 0.201); placebo −0.071.
- **Rate variance explained by CO₂:** 0.25–0.33, except 0.01–0.03 under high-dose atropine and 0.13–0.19 under double blockade.
- **Stage 2 in saline:** median within-segment correlation of local G with rate +0.03 (spontaneous, 43% negative) and +0.34 (paced, 29% negative). The raw amplitude gives +0.40 / +0.10.

**Criteria:**

| | Result |
|---|---|
| V1 | pass (all three M3R variants) |
| V2 | pass (placebo lower bound −0.045; it loses) |
| V3 | pass (narrowly: 0.62 vs 0.59) |
| V4 | pass (SD ICCs within 0.02 of M3; ln G ICC 0.92) |
| V5 | pass (AUC 0.99; atropine 0.11, propranolol 1.07) |
| V6 | pass in Fantasia, **fail in Lancaster** |

## Verdict

- **Stage 1 is viable.** A measured respiratory input is the largest improvement to M3 seen in any experiment:
  - held-out +0.19 (Fantasia) and +0.26 (Lancaster) nats/beat, about 3× the latent oscillator's gain, with the placebo losing;
  - its respiratory gain G is a reliable and pharmacologically specific vagal index (ICC 0.92; young vs older AUC 0.99; abolished by atropine, untouched by propranolol).
- **Stage 2 is inconclusive.** The within-record gain–rate coupling has the sign a vagal-level gauge needs in Fantasia (belt respiration, 10-min windows) but not in Lancaster (CO₂, 5-min segments).
- **Measured respiration does not change the blockade split by itself.** SD_s under atropine is 0.80 with M3R against 0.89 with M3.

## What this does and does not show

**For a follow-up paper.** "SPARK with measured respiration" has a strong core:
- a large, honest forward-prediction gain;
- a vagal index (G) that beats the variability amplitudes on reliability, age contrast and blockade specificity.

The latent oscillator (M3O) recovers only a third of the gain and costs τ_p reliability (0.66).

**Costs to address:**
- **KS pass falls** (0.66 → 0.45 in Fantasia) while PACF improves. The innovations are less Gaussian once respiration is removed, probably heteroscedasticity, as `m3plus/structure` found.
- **τ_p ICC drops** 0.86 → 0.79.
- **M3P's G still collapses under atropine** (0.06), because any gain in the respiratory band does. The specificity of the true G shows in Fantasia: AUC 0.99 against 0.82 for the placebo, and ICC 0.92 against 0.50.

**Stage 2 (level attribution) needs:**
- belt or volume respiration (CO₂ marks phase, not depth);
- records longer than 5 minutes;
- ideally a blockade dataset with a respiratory belt.

The Fantasia sign is the first evidence that a respiration-normalised gain can track vagal level within a record, which the raw amplitude never did (`closed_form`).

**Data note.** The Fantasia beat times in `data/fantasia/*.csv` run about 0.5 s behind the raw signal clock: the lags absorb it, but an integrated model should align them.

## Reproducing it

```bash
PATH=/usr/bin:$PATH .venv/bin/python3 -I experiments/resp_input/prep_co2.py data-raw/blockade/BlockerData.zip experiments/resp_input/_out/co2
PATH=/usr/bin:$PATH Rscript experiments/resp_input/fantasia.R
PATH=/usr/bin:$PATH Rscript experiments/resp_input/lancaster.R
```
