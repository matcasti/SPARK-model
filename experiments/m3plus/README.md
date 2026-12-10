# Extensions of M3: respiratory oscillator, smoother, known inputs and others

> **Short answer (2026-11-05 to 2026-11-10).** We tried six extensions of the production model. None replaced M3:
> - **Respiratory oscillator (M3O):** the most useful idea. It predicts held-out beats better and improves residual diagnostics, but it loses calibration of its uncertainty bands in exercise and tilt, and lowers the test–retest reliability of τ_p from 0.88 to 0.62. We judged it an optional extension, not a default.
> - **RTS smoother:** more accurate state estimates, at no cost to the model. It is not used for the paper's summaries, because smoothed states change their scale.
> - **Known inputs (events as regressors):** large gains, but only where the event times are known independently of the RR series.
> - **Rate-dependent noise and robust (Student-t) weights:** not supported.
>
> Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, x_p, x_s, τ_p, held-out score, nats/beat, KS, PACF, coverage, ICC) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we did this

Before considering anything hierarchical or structurally new, we wanted to know whether simple, well-understood additions to M3 would improve it for individual recordings. The candidates were:
- a damped oscillator that absorbs the respiratory oscillation;
- a backward smoothing pass;
- noise that depends on heart rate;
- robust weights for outlying beats;
- known events (tilt or exercise onsets) entered as inputs.

## What we did

- **Code:** `ext_filter.cpp` generalises the production Kalman filter to accept:
  - an oscillator block;
  - a per-beat noise scale;
  - extra regression columns, profiled like the baseline rate;
  - a Rauch–Tung–Striebel (RTS) smoother;
  - fixed-parameter predictive densities for held-out scoring.

  `lib.R` holds the fitting and simulation helpers.
- **Checks:**
  - the generalised filter reproduces the pipeline filter to 1.8 × 10⁻¹²;
  - the oscillator block matches an exact Van Loan computation to 10⁻¹⁷.
- **Evidence for each extension:**
  - simulations with known truth (`sim/`);
  - the 313 real recordings of the paper (`real/`);
  - a held-out forward score: fit on the first 70% of beats, then score the one-step predictive density of the last 30% with the parameters fixed.

  We relied mostly on the held-out score, because in-sample likelihood rewards degenerate solutions.

## What we found

### Respiratory oscillator (M3O)

A damped oscillator, with its frequency searched on a 0.15–0.40 Hz grid, added to the vagal pathway (two extra parameters).

- **Real data (313 recordings):**
  - in-sample fit better in 86% of recordings;
  - KS pass 22% → 26%, PACF violations 13.0 → 11.9;
  - fitted frequency about 0.30 Hz.
- **Simulation:** it recovers the respiratory frequency (error 0.002 Hz) and removes the bias of τ_p that respiration induces.
- **Go / no-go against production M3 (2026-11-10; `compare/go_nogo.R`).** The decision rule was written in the script header before the run. It used:
  - stored simulations, 80 per scenario, plus 60 new exercise and 60 new tilt simulations;
  - the stored 313 real fits;
  - the Fantasia test–retest windows.

| Criterion | Result |
|---|---|
| S1 accuracy (RMSE, correlation) | **passes** in all four scenario groups (stationary, RSA, exercise, tilt); e.g. RSA vagal RMSE 0.53 → 0.50 |
| S2 calibration (95% coverage) | **fails** in exercise (vagal / sympathetic 0.70 / 0.62 → 0.62 / 0.56) and tilt (0.83 / 0.91 → 0.82 / 0.87); passes in stationary and RSA |
| S3 exercise / tilt, change rest → end, estimated / true | passes: exercise vagal 1.12 → 1.21, sympathetic 0.90 → 0.84; tilt vagal 0.47 → 0.60, sympathetic 1.70 → 1.58; the vagal drive reaches half of its change first in 100% (truth 92–93%) |
| S4 time constants | fails in exercise (error of τ not below M3's + 0.1); passes elsewhere |
| R1 real diagnostics | passes: KS pass 21.7% → 26.2%, PACF violations 13.0 → 11.9; τ_p inside 3–6 s 11% → 10% (median τ_p 15.1 → 16.7 s) |
| R2 held-out score (nats per beat) | **M3O better**: +0.0205 [0.0006, 0.0347]; better in 65% of 313 recordings (Fantasia +0.064, PRCP +0.056, exercise +0.013) |
| R3 structure | passes: PRCP tilts with both expected signs 100% in both; exercise responses unchanged (z_p −6.3 → −6.5, z_s 19.8 → 19.9) |
| R4 Fantasia test–retest and groups | amplitudes pass (ICC SD_p 0.95 → 0.93, SD_s 0.90 → 0.88; young vs older AUC of SD_p 0.93 → 0.94); **τ_p ICC falls 0.88 → 0.62** (τ_s 0.31 → 0.39) |

**Verdict.** M3O wins where the model is stationary and where the criterion is predictive (diagnostics, held-out score), and ties on the physiological summaries. It loses on two things that matter for the paper: the coverage of its uncertainty bands in exercise and tilt, and the reliability of τ_p. The lower reliability of τ_p suggests that part of M3's between-subject spread of τ_p reflects the respiratory peak. The oscillator also moves about 10% of the net exercise response from the sympathetic to the vagal drive. By our rule it is not a default.

### RTS smoother

- **Accuracy in simulation:** state RMSE −15% (x_p) and −10% (x_s); correlation with the truth 0.83 → 0.88 and 0.54 → 0.62; coverage about unchanged.
- **Caveat:** smoothed states have a larger resting SD (x_s 0.014 → 0.029) and halve the standardised sympathetic response (24.6 → 12.4). The paper's summaries cannot switch to smoothed states without changing their meaning.

### Known events as regressors

- **Simulation:** RMSE −60% (vagal) and −43% (sympathetic); τ_p error 1.13 → 0.10.
- **PRCP (annotated tilts):** fit better in 8 of 10 recordings; median ΔLL +66; both expected signs in 32 of 40 tilts; τ_p 7.1 → 4.4 s.
- **Limit:** in the exercise cohort the events are detected from the same RR series, so using them as inputs is circular.

### Rate-dependent noise and robust weights

- **Rate-dependent noise:** the real-data exponent came out *negative* (−0.8 to −1.7) and the held-out gain was +0.006. It is not supported, and in simulation the states got worse.
- **Student-t robust weights:** worse than the production artefact gate (simulated vagal RMSE 0.42 → 0.60; KS pass 0%).
- **Uncertainty propagation:** propagating parameter uncertainty (Laplace) did not change coverage. Propagating anchor uncertainty raised coverage slightly (x_p 0.913 → 0.929, x_s 0.919 → 0.933).
- **Automatic differentiation:** not worth it; a fit takes 0.05 s and numerical Hessians are stable.

### Why residual tests fail, and adaptive scale (`structure/`)

The KS test fails mostly because the local scale of the innovations varies (up to 3.5-fold) and because of short-range serial dependence, not because of heavy tails:
- clipping |z| > 3 changes nothing;
- normalising the local scale raises KS pass from 21.7% to 28.8%;
- AR(4) prewhitening raises it to 35.8%;
- both together raise it to 62.3%.

An adaptive noise scale (M3A, no extra parameters) raises KS pass in 150 recordings (26.0% → 34.7%; with the oscillator 39.3%) and keeps the vagal-first order in exercise (97–98%). It is a two-stage rescaling, not a proper likelihood: it repairs calibration, not mechanism.

Stochastic set-points (random-walk targets for the drives) break the interpretation: in exercise the sympathetic half-time falls to 28–32 s and the vagal-first order to 51–59%, and they do not predict better on held-out beats.

## What this does and does not show

- **It shows** that M3 can be made to fit and predict better (oscillator, adaptive scale, smoother), but not without costs that matter for a paper about interpretable latent states.
- **It shows** that the clearest route to a better model is information from outside the RR series: known events, or measured respiration (tested later in `experiments/resp_input`).
- **It does not show** the effect of these extensions on every summary of the manuscript. We did not re-run the paper with M3O as the model.

## Reproducing it

Scripts are grouped by purpose: `sim/` (simulations), `real/` (real-data yardstick and inputs), `compare/` (the M3O go / no-go and comparison figure), `structure/` (residual diagnostics and stochastic set-points). Each script states its command in its header, e.g.

```bash
Rscript experiments/m3plus/real/real_yardstick.R
Rscript experiments/m3plus/compare/go_nogo.R
```
