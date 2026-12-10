# Latent regimes (hidden Markov switching) inside M3

> **Short answer (2026-11-05 to 2026-11-06, four rounds).** We built M3 variants in which the drives' set-points switch between discrete regimes, such as rest and tilt, following a hidden Markov chain.
> - **Where the gated two-regime model is better than M3:** state reconstruction in scenarios with regime changes (RMSE 20–60% lower), residual structure (fewer autocorrelation violations, better KS pass) and dating transitions.
> - **What it fails:** a frozen validation on 109 untouched exercise recordings could not establish that it predicts held-out beats as well as M3.
> - **The deciding factor:** its person-level indices are less reliable than M3's.
>
> We kept M3 as the model for person-level latent states. The regime model is the better tool only when the question is fit, residuals or the timing of transitions. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, x_p, x_s, τ_p, held-out score, nats/beat, KS, PACF, coverage, ICC, gate) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

M3 treats each drive as an Ornstein–Uhlenbeck process fluctuating around a fixed level. Physiological perturbations look more like *switches*: tilting the table or starting exercise moves both drives to a new level, which they hold for minutes. M3 represents such a switch only through its noise.

That mismatch shows up in several ways:
- the fast time constant inflates (median τ_p of 16.5 s in exercise, against a prior of 3–6 s);
- residuals are autocorrelated;
- residual tests fail.

We asked whether discrete latent regimes explain transitions better. The yardstick was to be at least as good as M3 on four things: state reconstruction, informativeness, physiological realism and residual structure.

## The model, in plain terms

Each drive relaxes toward a set-point μ_b(s_k) that depends on the current regime s_k. The regime is constant within a beat and follows a Markov chain across beats. Regime 0 has μ = 0, which is M3 itself.

Regimes shift only the predicted mean, not the noise. The Kalman filter runs once per regime, and the results are merged after each beat. This merge (GPB1) is an approximation.

The model adds three things to M3's priors:
- a prior on the set-points, μ ~ N(0, 0.8²);
- a "persistence" prior that favours staying in a regime;
- a **gate**: the regime model is used only if a change-point search gains at least 9 log-likelihood units over M3. Otherwise the result is M3. This keeps it from inventing regimes at rest.

Code: `reg_filter.cpp` (filter), `lib.R` (fitting, change-point search, simulation).

## The four rounds

| Round | Folder | What changed | Main finding |
|---|---|---|---|
| 1 | this file | first prototype; variants CP, HMM2, HMM3, gated HMM2 (HMM2g) | HMM2g wins among regime variants; held-out exercise score worse than M3 |
| 2 | [`v2/`](v2/README.md) | reciprocity prior, smoothed regime probabilities, oscillator variant, hybrid with the events model, gate calibration, repeated-manoeuvre reliability | the held-out loss came from degenerate recordings and unphysiological targets; the reciprocity prior fixes the latter |
| 3 | [`v2/validation/`](v2/validation/report.md) | frozen protocol on 109 untouched exercise recordings | residual structure better (established); held-out non-inferiority **not established** |
| 4 | [`v3/`](v3/README.md) | robust predictive density for the held-out tail; indices from regime parameters | parity on held-out but non-inferiority still not shown; regime-based indices less reliable than M3's |

## Round 1 in detail

**Variants:**

| Variant | Description |
|---|---|
| M3 | production model |
| M3E_det | M3 plus step events estimated from the same RR (the pipeline's events model) |
| CP | one rectangular regime [t0, t1] found by grid + Nelder–Mead, amplitudes by GLS |
| HMM2 | two regimes (reference + one), persistence prior 7 (SD 0.7) |
| HMM3 | three regimes; it overfitted and switched constantly, so we dropped it |
| **HMM2g** | HMM2 behind the gate (9 log-likelihood units) |

**Tuning** (`run_tune2.R`, `run_sim2.R`): a gate of 9 and a persistence prior of 7 (SD 0.7) were the best compromise across simulations and PRCP. Stricter priors (9, 11) lost the real transitions; looser ones switched constantly.

**Simulations** (40–60 per scenario, truth known). RMSE of the filtered states relative to M3 (negative is better), gated HMM2:

| Scenario | Vagal | Sympathetic | Onsets found (true) |
|---|---|---|---|
| One regime | −45% | −24% | 1.02 (1) |
| Two regimes | −28% | −20% | 1.81 (2) |
| Exercise-like step | +4% | −29% | 1.03 (1) |
| Rest (no regime) | 0% (gate closed) | 0% | 0 |

- **The gate is needed.** Without it the model finds regimes in noise at rest, and the vagal and sympathetic RMSE rise by 55% and 54%. The gate stayed closed in every simulated rest recording.
- **The exercise-like step favours the events model.** M3E_det, which has the true step structure, beat HMM2 on the vagal drive (−23% against +4%).

**Real data** (150 recordings; `run_real.R`, `analyze_real.R`), HMM2g:

| Dataset | Gate opens | KS pass (M3 → HMM2g) | PACF violations | τ_p median (M3 → HMM2g) | ΔLL vs M3 (median) |
|---|---|---|---|---|---|
| Exercise (100) | 100% | 13% → 25% | 14.1 → 9.7 | 16.5 → 5.3 s | +71.5 |
| PRCP (10) | 90% | 20% → 0% | 14.1 → 11.3 | 7.1 → 3.4 s | +75 |
| Fantasia (40) | 20% | 60% → 60% | 6.8 → 6.7 | 3.9 → 3.9 s | 0 |

- **KS in PRCP:** it fell from 20% to 0% while likelihood and PACF improved. With 10 recordings this is weak evidence either way.
- **Realism** (exercise, change from rest to end):
  - the vagal drive is faster than the sympathetic one in 93% of recordings (M3 98%, M3E_det 94%);
  - the expected signs hold in 94% (M3 98%, M3E_det 75%).
- **Held-out score** (fit on the first 70%, score the last 30%; HMM2 minus M3, nats per beat):
  - exercise −0.106 (better in 49% of recordings);
  - PRCP +0.019 (better in 90%);
  - Fantasia about 0.
- **PRCP annotated tilts:**
  - HMM2 finds 21% of onsets and 19% of all annotated changes within 30 s. Of its 71 detections, 48 have no annotation nearby.
  - M3E_det finds 50% and 28%, with 50 detections.
  - CP finds 5%.

Figure: `_out/figure.png` shows an exercise recording and PRCP 12734 (heart rate, regime posterior, vagal and sympathetic states under M3 and HMM2).

**Why round 1 was not enough:**
1. It does not beat the simpler events model when the transition is a single step.
2. The held-out exercise score was worse than M3 (−0.106 nats/beat), so part of the in-sample gain was fit, not prediction.
3. The gate opened in 20% of resting Fantasia recordings, and HMM2 detected many PRCP changes that the annotations do not list.
4. GPB1 is an approximation, and the regime posterior flickers at rest.
5. It adds a layer (gate, persistence prior, number of regimes) that has to be justified.

## Where this leaves the candidates (after round 4)

| Use | Best model |
|---|---|
| Online or forward prediction, event timing | HMMr (reciprocity prior, gate, online regime inference) |
| Retrospective states with calibrated intervals | HYB (smoothed regime episodes fed to the events model); best KS and calibration, worse held-out score |
| Exercise recordings where the pipeline's profile detector applies | M3E_det (−30% vagal RMSE in exercise-like simulations) |
| Size of a state change during a manoeuvre, as a person-level index | **M3**: as reliable as or more reliable than any regime model |

## What this does and does not show

- **It shows** that M3's inflated τ_p and autocorrelated residuals in perturbation protocols come largely from treating level switches as noise. Regimes, or known events, fix much of that.
- **It shows** that a better in-sample fit and better residuals did not translate into better held-out prediction or more reliable person-level indices. Those are the properties the paper relies on.
- **It does not show** that the detected regimes are physiological states. The only independent timing reference was the PRCP annotations, 10 people.

## Reproducing it (round 1)

```bash
Rscript experiments/regimes/run_sim.R
Rscript experiments/regimes/run_sim2.R
Rscript experiments/regimes/run_tune2.R
Rscript experiments/regimes/run_real.R 7 9    # <persistence prior> <gate>
Rscript experiments/regimes/analyze_real.R
Rscript experiments/regimes/figure.R
```

Outputs go in `_out/`. Rounds 2–4 have their own instructions in `v2/` and `v3/`.
