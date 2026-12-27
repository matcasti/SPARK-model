# M3 with measured respiration, with and without a modulation state

> **Short answer.** M3 with measured respiration and a constant respiratory gain (M3R) stays the reference; neither modulation state replaces it. Letting the variance of the vagal drive drift (M3VR) predicts clearly better on every dataset, but the vagal readout breaks down in simulated sustained changes and the drives become less reliable between windows: *promising*, the lowest of our three tiers. Letting the respiratory gain drift (M3GR) keeps M3R's readouts but adds no confirmed predictive gain, so it falls below *promising*. It does offer something M3R cannot, a respiratory gain that follows vagal blockade within one recording; that analysis is post hoc. No model separates the two branches: under atropine, where the slow drive should explain about none of the change, it takes 0.48 to 0.70 of it.

Terms (M3, x_p, x_s, OU process, λ, τ_p, τ_s, IPFM, the neutral generator, held-out score, nats/beat, ICC, AUC, KS, PACF) are explained in [`experiments/README.md`](../README.md#glossary).

**How to read this file.** The design, criteria and predictions below were written before the first run. The Log records, in order, every result and every change made afterwards, each labelled as pre-registered or post hoc.

## Why we asked

Two additions to M3 have stood out in our experiments:
- **Measured respiration as a known input** (`resp_input`): the largest held-out gain of any change (+0.19 nats/beat in Fantasia, +0.26 in Lancaster), and a respiratory gain G that behaves as a reliable, pharmacologically specific vagal index.
- **A slowly varying amplitude of the fast fluctuation** (M3V in `asym`, SHOT in `physobs`): a robust held-out gain (+0.03 to +0.25), but a modulation readout that changes when vagal tone does not.

Both may end up in a follow-up paper built on M3 with measured respiration. Here we ask:
1. **Does the modulation state still add anything once respiration is measured?** Part of M3V's gain may be respiratory amplitude, which the input now explains.
2. **Does it add it without costing what makes M3 + respiration attractive** (reliable states, a specific respiratory gain, a sound split)?

We grade the answer with the three tiers used in `physobs`, against M3 + respiration as the reference.

## Models (`lib.R`, `resp_filter.cpp`)

Every model shares:
- M3's latent core: x_s, slow OU; x_p, fast OU; the production priors on τ_p, τ_s and their separation; the wavelet anchor λ; the jitter prior; the jump gate;
- M3's integrate-and-fire observation, y_k = 1 − ν0·RR_k = ∫(x_s − x_p) dt + noise.

**The respiratory input** follows `resp_input`:
- the measured signal (Fantasia belt, Lancaster expired CO₂) is band-passed to 0.05–1 Hz and standardised;
- its per-beat integrals at 7 lags (−2 to 4 s, 1-s steps) enter the observation as X_k β.

**One change from `resp_input`:** the coefficients β are carried as static states of the filter, with a N(0, 1) prior that is diffuse at the scale of β (about 0.01–0.05), instead of being profiled by GLS. This is the only way to use the same filter for M3V, which is not linear-Gaussian. For M3R the two methods differ only by the prior on β. Seven lags instead of thirteen keep the state small; check 2 compares the result with `resp_input`'s M3R.

| Model | Respiration | Modulation state P (unit OU u, τ_P; P = s_P·u − s_P²/2; IMM over 17 grid points as in `asym`) | Extra parameters |
|---|---|---|---|
| M3 | no | no | — (reference for the gain from respiration only) |
| **M3R** | yes | no | — (**the reference model**) |
| **M3VR** | yes | multiplies the variance of x_p's noise by e^{P} (M3V) | τ_P, s_P |
| **M3GR** (secondary) | yes | multiplies the respiratory term by e^{P/2}: a time-varying respiratory gain | τ_P, s_P |

Priors on the modulation (as in `asym`): ln τ_P ~ N(ln 60 s, 0.7), with τ_P ≥ 3τ_p; s_P ~ half-normal(0, 1).

**Readouts:**
- vagal x_p (filtered);
- sympathetic x_s (filtered);
- respiratory gain G = |Σ β_l e^{−2πi f_r l}| at the respiratory peak f_r (posterior mean of β at the end of the record);
- modulation A(t) = ln SD of the fast term + P/2, for M3VR (as M3V), or ln G(t) = ln G + P/2, for M3GR (smoothed).

**Fitting.** MAP, started from the production M3 fit (two starts for the modulation: s_P = 0.05 and 0.5); Nelder–Mead (1000 iterations) then BFGS (30). **ΔLP** is the gain in log posterior over M3R in the same framework.

## Generators

- **S1, neutral generator with measured respiration**, six scenarios (rest, vagal-only, sympathetic-only, tilt, exercise, breathing depth).
  - The generator's RSA is vagal tone × (1 + depth × respiration), so the true respiratory gain follows vagal tone.
  - "Measured" respiration is the generator's respiratory waveform with a random walk in phase (irregular breathing) and 20% measurement noise.
  - In breathing depth, depth halves at 300 s with no autonomic change.
- **S2, M3R's own generator:** M3 plus a constant-gain respiratory term at a 0.5-s lag. This is the guard: when M3R is true, a modulation should not cost much.

## Batteries and scores

- **States (S1):** in 10-s bins, median r of the vagal and sympathetic readouts with the truths; false change (|z| ≥ 1) of the other branch; x_s share of the sustained change against the true share.
- **The breathing-depth confound (S1, breathing depth):** share of records with a false change (|z| ≥ 1) in the vagal readout x_p. With respiration measured, a halving of depth should no longer look like a vagal fall.
- **Tracking of vagal tone by the modulation readout (S1; M3VR and M3GR):** median r of A(t) or ln G(t) with the true vagal tone in vagal-only, tilt and exercise.
- **Prediction:** held-out gain over M3R (fit on the first 70%, mean RR log density of the last 30%, gated beats out). In Fantasia A (development), Fantasia E and Lancaster 300-s segments (confirmation). The filter keeps updating β on the tail, so each beat is predicted from the past only, for every model.
- **Residuals:** KS pass rate and PACF violations of the PIT.
- **Reliability:** Fantasia ICC (first vs second window) of ln SD of x_p, ln SD of x_s and ln G; young vs older AUC of ln G reported.
- **Lancaster (confirmation only):**
  - 300-s segments, spontaneous breathing: ratio of G to the same-day saline segment under atropine (expected ≤ 0.3) and propranolol (expected 0.7–1.4);
  - whole sessions fitted as one record: x_s share of the atropine change (truth ≈ 0), x_s falls with propranolol.

## Data and phases

- **Development:** S1 (6 scenarios × 20), S2 (20), Fantasia windows A (600–1200 s) and B (1200–1800 s).
- **Confirmation:** S1 × 30, S2 × 30 with new seeds; Fantasia windows E (4800–5400 s) and F (5400–6000 s); Lancaster (7 subjects).
  - Fantasia E/F and Lancaster were used before (`cir`, `asym`, `physobs`, and `resp_input` for Lancaster), but never with these models or to design them.
- **Going to confirmation:** every model that reaches at least *promising* on development, with M3R and M3. If none does, we run the confirmation descriptively and say so.

## Criteria in three tiers (fixed before the first run)

The comparison is against **M3R**. Each model is graded at the highest tier whose conditions it meets; every tier includes the tiers below.

**Guards (every tier).**
- **G1:** fit failures ≤ 5% in every battery.
- **G2:** on S2 (M3R's generator), held-out gain over M3R ≥ −0.005 nats/beat, and median vagal and sympathetic r ≥ M3R's − 0.02.

**Tier 1, promising (development).** All of:
- **P1, detectable:** on S1 vagal-only, where the respiratory gain truly falls, ΔLP ≥ 2 in ≥ 60% of records.
- **P2, specific:** on S2, where nothing is modulated, ΔLP ≥ 2 in ≤ 30% of records.
- **P3, helps on S1**, at least one of:
  - median vagal or sympathetic r ≥ M3R's + 0.03 in at least one scenario;
  - mean |share error| over the four change scenarios ≤ M3R's − 0.05;
  - breathing-depth false vagal change ≤ M3R's − 0.20.
- **P4, real support**, at least one of:
  - Fantasia A held-out gain over M3R with bootstrap lower bound > 0;
  - ΔLP ≥ 2 in ≥ 50% of Fantasia A records.

**Tier 2, good (development and confirmation).** Promising, plus all of:
- **B1, prediction:** held-out gain over M3R ≥ +0.005 with lower bound > 0 in Fantasia (development and confirmation) and in Lancaster segments (confirmation).
- **B2, states on S1:**
  - in no scenario is the median vagal or sympathetic r below M3R's − 0.02;
  - and at least one of: vagal-only x_s share ≤ M3R's − 0.10; mean |share error| ≤ M3R's − 0.05; breathing-depth false vagal change ≤ M3R's − 0.20.
- **B3, reliability:** Fantasia ICCs of ln SD_p, ln SD_s and ln G, each ≥ M3R's − 0.05.
- **B4, calibration:** KS pass rate ≥ M3R's + 0.10 in Fantasia, without more PACF violations.

  `physobs` used posterior predictive checks here. With 40 records they proved too noisy to rank models, so we use the residual calibration instead.

**Tier 3, replaces M3R (development, confirmation and Lancaster).** Good, plus all of:
- **R1, split and confound on S1:**
  - vagal-only: false x_s change ≤ 50% and x_s share ≤ 0.25;
  - sympathetic-only: x_s rise detected in ≥ 90%;
  - breathing depth: false vagal change ≤ 20%.
- **R2, pharmacology (Lancaster):**
  - G ratio ≤ 0.3 under atropine and within 0.7–1.4 under propranolol;
  - whole-session atropine x_s share ≤ 0.25;
  - x_s falls with propranolol in ≥ 80% of subjects.
- **R3, stricter guards:** held-out gain ≥ +0.01 in Fantasia and Lancaster; all ICCs ≥ M3R's − 0.02.

**Reported, not graded:**
- M3R against M3 (does `resp_input`'s gain replicate in this framework?);
- the modulation's tracking of vagal tone;
- the age AUC of ln G;
- all parameter estimates.

## Predictions (written before the first run)

1. **M3R vs M3:** M3R gains about as in `resp_input` (+0.1 to +0.2 nats/beat in Fantasia). Part of M3's breathing-depth false vagal change disappears.
2. **M3VR:** it still gains over M3R in Fantasia, but less than M3V gained over M3 (+0.01 to +0.03 instead of +0.06). Part of the amplitude drift was respiratory, part is not. Its false changes and lower ICC from `asym` remain. Expected tier: *promising* at most.
3. **M3GR:** its ln G(t) tracks vagal tone in S1 better than M3VR's A(t), because the generator builds RSA ∝ vagal tone. On real data its gain over M3R is smaller than M3VR's, because the non-respiratory amplitude drift remains unexplained.
4. **Neither modulation moves the split.** The Lancaster atropine x_s share stays near M3's 0.6, because the input explains fast respiratory variance, not sustained level changes.
5. **Overall:** M3R stays the reference for a follow-up paper. A modulation is at most a calibration add-on.

## Files

- `resp_filter.cpp`: IMM Kalman filter with M3's states, static respiratory coefficients and a modulation grid.
- `lib.R`: models, priors, fitting, readouts, held-out score, generators (neutral with measured respiration; M3R's own).
- `check.R`: implementation checks.
- `sim.R`: S1 and S2 (`Rscript ... dev|conf [models]`).
- `real.R`: Fantasia (F); in confirmation also Lancaster segments (LS), whole sessions (LW) and the post hoc within-session gain (LG) (`Rscript ... dev|conf [models] [batteries]`).

Run from the repository root with `PATH=/usr/bin:$PATH` and `CPLUS_INCLUDE_PATH=$(xcrun --show-sdk-path)/usr/include/c++/v1`; `RESPMOD_CORES` sets the number of parallel workers. Outputs go in `_out/` (git-ignored).

## Log
- **2026-12-22, implementation (before any development battery was run):**
  - **Checks pass** (`check.R`):
    - without respiration and modulation the filter reproduces M3's likelihood exactly (`asym`'s filter);
    - with s_P → 0, M3VR and M3GR reproduce M3R within 1.3e-3;
    - M3R's held-out gain over M3 in this framework (7 lags, β as states) matches `resp_input`'s (13 GLS-profiled lags) record by record on Fantasia A (for example 0.317 vs 0.334, 0.468 vs 0.469, 0.569 vs 0.591).
  - **A bound was too tight.** One record's production M3 fit has a jitter-variance ratio of 50 (its upper limit), which our bound (10) rejected. We widened it to 200. The same bound in `physobs` explains the one Fantasia record missing there (79 of 80 for the non-M3 models). That is within G1, so no grade changes.
  - **M3GR's gain readout.** In M3GR the static gain and the modulation trade off, so its G is the time-averaged gain, exp(mean ln G(t)).
  - **Timing per 10-min fit:** 0.2–0.4 s for M3R; 30–45 s for M3VR and M3GR.
  - **A smoke run** (one record per scenario) went through `sim.R`. With n = 1 it is not interpretable, but M3VR's s_P reaches its upper bound (4) in changing scenarios.
- **2026-12-22, development paused.** We paused the development run at about 16:55. Fantasia A/B is complete for every model; in simulation the base (M3, M3R) and M3VR are cached, M3GR is pending. Results are cached per model, so `RESPMOD_CORES=5 Rscript experiments/resp_mod/sim.R dev` resumes where it stopped (the Fantasia part does not need rerunning).
- **2026-12-22, a readout error in M3GR, found and corrected (post hoc) before grading.**
  - **What was wrong.** M3GR's gain was read as ln G(final β) + P/2. The scale of β and e^{P/2} is arbitrary, and the mixing step of the IMM filter lets the nominally static β move, so P alone is not the gain. In simulation this readout correlated *negatively* with the true vagal tone (median r −0.46).
  - **We had missed two signs of it:** the same negative correlation in the smoke run, which we put down to n = 1, and a gain about 50 times M3R's in the first check, which we worked around by averaging over time (see the implementation entry) instead of finding the cause.
  - **Correction.** The gain is now the filtered effective gain, from E[e^{P/2} β] at every beat; its record mean leaves out the first 60 s, while β is learned.
  - **Effect.** The likelihood does not use this readout, so ΔLP, held-out scores and states are unchanged (ΔLP identical in all 140 refitted records). In simulation r with vagal tone becomes 0.93–0.95. In Fantasia the ICC of ln G becomes 0.90 (it was 0.52) and the age AUC 0.98 (0.91).
- **2026-12-22, development results (pre-registered).** Numbers are from `_out/real_dev.log`, `sim_dev2.log` and the refreshed M3GR readouts.
  - **Fantasia A/B:**

    | | Held-out vs M3R [lower bound] | vs M3 | KS pass | PACF viol. | ICC SD_p | ICC SD_s | ICC ln G | AUC ln G | ΔLP ≥ 2 |
    |---|---|---|---|---|---|---|---|---|---|
    | M3 | −0.268 | — | 0.60 | 6.8 | 0.91 | 0.82 | — | — | — |
    | M3R | — | +0.268 [0.215] | 0.45 | 4.3 | 0.90 | 0.81 | 0.92 | 0.99 | — |
    | M3VR | +0.143 [0.088] | +0.411 | 0.82 | 4.1 | 0.88 | 0.63 | 0.90 | 0.99 | 1.00 |
    | M3GR | +0.025 [0.005] | +0.293 | 0.52 | 4.0 | 0.89 | 0.78 | 0.90 | 0.98 | 0.68 |
  - **S1, median r vagal / sympathetic:**

    | | Exercise | Breathing depth | Rest | Sympathetic-only | Tilt | Vagal-only |
    |---|---|---|---|---|---|---|
    | M3 | 1.00 / 0.98 | 0.92 / 0.22 | 0.88 / 0.26 | 0.58 / 0.89 | 0.99 / 0.92 | 0.95 / −0.11 |
    | M3R | 0.99 / 0.98 | 0.97 / 0.22 | 0.94 / 0.22 | 0.51 / 0.85 | 1.00 / 0.91 | 0.99 / −0.08 |
    | M3VR | 0.38 / 0.96 | 0.97 / 0.28 | 0.91 / 0.23 | 0.44 / 0.90 | 0.34 / 0.98 | 0.41 / −0.03 |
    | M3GR | 0.99 / 0.98 | 0.97 / 0.22 | 0.94 / 0.22 | 0.50 / 0.86 | 0.99 / 0.92 | 0.99 / −0.07 |
  - **x_s share of a sustained change** (truth 0.30 exercise, 0.99 sympathetic-only, 0.29 tilt, 0 vagal-only): M3R 0.16 / 0.13 / 0.13 / 0.19; M3VR 0.99 / 1.00 / 0.99 / 0.98; M3GR 0.12 / 0.13 / 0.11 / 0.15. M3VR's s_P is 3.2–3.7 in these scenarios, close to its upper bound of 4.
  - **S2 (M3R's generator):** held-out loss 0.000 (M3VR) and −0.002 (M3GR); ΔLP ≥ 2 in no record. Both guards pass.
  - **Grades:**
    - **M3VR: promising.** P1 1.00, P2 0.00, P3, P4 and the guards pass. P3 passes by its letter only: sympathetic r rises by at least 0.03 in four scenarios, while the vagal readout collapses in three. It fails B2 (vagal r −0.66 against M3R) and B3 (ICC of SD_s 0.63 against 0.76 required), so confirmation cannot raise it.
    - **M3GR: below promising.** It passes P1, P2, P4 and the guards, and fails P3: it leaves x_p and x_s as they are in M3R. Its tracking of vagal tone (r 0.93–0.95) was pre-registered as reported, not graded, and we keep it so.
  - **Confirmation.** M3VR goes by the rule. M3GR is run on the real data only, as a descriptive analysis.
- **2026-12-23, confirmation (pre-registered), run once.** Every record was fitted: 80 Fantasia windows, 71 Lancaster segments, 14 Lancaster sessions, 210 simulated records. No criterion or model changed after development. Results are in the next section.
- **2026-12-23, M3GR's gain within a session (post hoc).** The whole-session battery had not stored the course of M3GR's gain, the one readout M3R does not offer. We refitted M3GR to the 14 sessions (the fits reproduce the first ones exactly) and read the gain in each drug segment (`real.R conf "" LG`). It does not enter the grades.

## Results (confirmation)

Development results are in the Log. Confirmation repeats them, with two exceptions: M3GR's predictive gain is not confirmed, and M3VR also loses reliability in SD_p.

**Prediction: held-out gain over M3R, nats/beat [bootstrap lower bound].**

| | Fantasia A (development) | Fantasia E | Lancaster segments |
|---|---|---|---|
| M3 | −0.268 | −0.179 | −0.279 |
| M3VR | +0.143 [0.088] | +0.129 [0.072] | +0.062 [0.043] |
| M3GR | +0.025 [0.005] | +0.027 [−0.002] | −0.006 [−0.027] |

- M3R's gain over M3 holds on fresh windows: +0.179 [0.076] in Fantasia E, +0.279 [0.237] in Lancaster, positive on average in all 7 Lancaster subjects.
- M3VR's gain over M3R is also positive in all 7.

**Fantasia E/F: calibration and reliability.**

| | KS pass | PACF violations | ICC SD_p | ICC SD_s | ICC ln G | Age AUC of ln G | ΔLP ≥ 2 |
|---|---|---|---|---|---|---|---|
| M3 | 0.62 | 5.6 | 0.90 | 0.80 | — | — | — |
| M3R | 0.42 | 3.9 | 0.91 | 0.76 | 0.86 | 0.97 | — |
| M3VR | 0.80 | 3.5 | 0.81 | 0.64 | 0.86 | 0.98 | 0.98 |
| M3GR | 0.50 | 3.3 | 0.91 | 0.76 | 0.88 | 0.98 | 0.75 |

**S1 (30 records per scenario; M3GR was not run, see the Log).** x_s share of a sustained change; the truth is in the header:

| | Exercise (0.34) | Sympathetic-only (1.00) | Tilt (0.31) | Vagal-only (0.00) | Mean absolute error |
|---|---|---|---|---|---|
| M3 | 0.20 | 0.53 | 0.24 | 0.32 | 0.28 |
| M3R | 0.11 | 0.14 | 0.08 | 0.10 | 0.36 |
| M3VR | 0.98 | 0.99 | 0.99 | 0.99 | 0.59 |

- **M3VR assigns every sustained change to x_s,** whatever its cause. Its vagal readout falls to r 0.32–0.40 in exercise, tilt and vagal-only, against 0.99–1.00 for M3R. Our reading is that, once the variance of x_p can change, a sustained shift is cheaper to explain with x_s; we did not test that explanation.
- **M3R does not improve the split over M3.** It gives less of every change to x_s. That is closer to the truth when the change is vagal and further when it is sympathetic.
- **Every model shows a false x_s change (|z| ≥ 1) in all vagal-only records,** M3 and M3R included.
- **S2 (M3R's own generator):** M3VR costs 0.0007 nats/beat and is never preferred (ΔLP ≥ 2 in no record).

**Lancaster segments: respiratory gain relative to the same-day saline segment** (median; in brackets, segments in the expected range).

| | Atropine, spontaneous | Atropine, paced 0.25 Hz | Propranolol, spontaneous | Propranolol, paced 0.25 Hz |
|---|---|---|---|---|
| Expected | ≤ 0.3 | ≤ 0.3 | 0.7–1.4 | 0.7–1.4 |
| M3R | 0.11 (6/6) | 0.09 (7/7) | 1.07 (5/7) | 1.16 (5/7) |
| M3VR | 0.11 (6/6) | 0.09 (7/7) | 1.08 (3/7) | 1.27 (5/7) |
| M3GR | 0.11 (6/6) | 0.09 (7/7) | 0.83 (4/7) | 1.10 (6/7) |

The fall under atropine is consistent in every segment. Under propranolol the medians stay near 1, but single subjects range from 0.6 to 2.6.

**Lancaster whole sessions, spontaneous breathing.**

| | x_s share of the atropine change (truth ≈ 0; n = 6) | x_s falls with propranolol | x_s falls when propranolol is added to atropine |
|---|---|---|---|
| M3 | 0.60 | 6/7 | 6/6 |
| M3R | 0.57 | 6/7 | 6/6 |
| M3VR | 0.70 (range 0.31–0.94) | 6/7 | 6/6 |
| M3GR | 0.48 | 6/7 | 4/6 |

M3GR's share is below M3R's in all 6 subjects, but about twice the limit we had set (0.25), and it loses part of the propranolol response under atropine.

**Post hoc: M3GR's gain within one session.** One fit per session, gain relative to that session's saline segment of the same breathing condition; M3R fitted to each segment on its own is the comparison.

| | M3GR within the session, median (range) | M3R per segment, median |
|---|---|---|
| Atropine, spontaneous (6) | 0.02 (0.01–0.03) | 0.11 |
| Atropine, paced 0.25 Hz (7) | 0.02 (0.01–0.05) | 0.09 |
| Atropine + propranolol, spontaneous (6) | 0.03 (0.01–0.09) | 0.08 |
| Atropine + propranolol, paced 0.25 Hz (7) | 0.04 (0.01–0.06) | 0.13 |
| Propranolol, spontaneous (7) | 0.75 (0.53–1.88) | 1.07 |
| Propranolol, paced 0.25 Hz (7) | 1.12 (0.76–2.31) | 1.16 |

- The gain falls under atropine in every segment and shows no such fall under propranolol.
- The two ways of measuring it agree across the 14 propranolol segments (r 0.88 of ln ratios), but not among the 28 atropine ones (r 0.18), where the gain is close to zero. The size of the fall under atropine should therefore not be read as a measurement.
- Individual propranolol values are as scattered as M3R's or more: 6 of 14 lie within 0.7–1.4, against 10 of 14 for M3R.

## Grades

| | Promising | Good | Replaces M3R | Tier |
|---|---|---|---|---|
| **M3VR** | pass (P3 by its letter only, see the Log) | **fail**: B1 and B4 pass; B2 fails (vagal r down to 0.67 below M3R's); B3 fails (ICC of SD_p 0.81 vs 0.91, of SD_s 0.64 vs 0.76) | fail (R1; R2: atropine share 0.70) | **promising** |
| **M3GR** | **fail**: P3 | not graded (B1 would fail: no gain in Lancaster) | not graded (R2 would fail: atropine share 0.48) | **below promising** |

**Predictions.**
- **1 (M3R's gain over M3; fewer breathing-depth false changes): half right.** The gain is +0.18 to +0.28, at or above the predicted range. There was no confound to remove: M3 itself shows no false vagal change when breathing depth halves in this generator.
- **2 (M3VR gains less than M3V did, and keeps its faults): wrong on the size, right on the rest.** The gain is +0.06 to +0.14, not +0.01 to +0.03, so little of the amplitude drift is explained by a constant respiratory gain. The tier is as predicted.
- **3 (M3GR tracks vagal tone better in S1 but gains less on real data): right.** Median r with vagal tone is 0.94, against −0.31 for M3VR's modulation.
- **4 (neither modulation moves the split): right in substance.** M3GR lowers the atropine share a little (0.48 against 0.57); no model comes near the criterion.
- **5 (M3R stays the reference): right.**

## Verdict

**M3R stays the reference for a follow-up paper on M3 with measured respiration.** M3VR is *promising* and cannot go higher: it buys prediction and calibration at the price of the readouts we care about. M3GR is below *promising* by our criteria, and we do not change its grade. Its time-varying respiratory gain is a lead that needs its own pre-registered test.

## What this does and does not show

**What it shows.**
- **Measured respiration is the solid gain.** It improves prediction on all the real data, in a second implementation and on fresh windows, and gives a respiratory gain that falls about 90% under atropine.
- **Better prediction is not a better autonomic readout.** M3VR has the best held-out score and the worst vagal readout. `asym` and `physobs` showed the same.
- **Respiration does not solve the split.** Neither the measured input nor the two modulations tells a sustained vagal change from a sympathetic one.

**What it does not show.**
- **That M3GR's gain tracks vagal tone in general.** In simulation the generator builds respiratory arrhythmia proportional to vagal tone, so the high correlation is partly by design. In Lancaster the evidence is a near-complete blockade in 7 people, analysed post hoc; partial or physiological changes were not tested.
- **That the respiratory gain is a pure vagal index.** It also depends on breathing rate and depth, and on the CO₂ signal used as input. Segments are compared within the same breathing condition, which limits this but does not remove it.
- **That M3R is better calibrated than M3.** Its KS pass rate is lower in both phases (0.45 vs 0.60; 0.42 vs 0.62), although it has fewer PACF violations.
- **Independence from earlier work.** Fantasia E/F and Lancaster had been used in other experiments, though never with these models.

**For the paper.** Nothing here changes the current manuscript, which uses RR alone. It is groundwork for a possible follow-up paper.

## Reproducing it

```bash
Rscript experiments/resp_mod/check.R                    # implementation checks
Rscript experiments/resp_mod/sim.R dev                  # S1 and S2, development
Rscript experiments/resp_mod/real.R dev                 # Fantasia A/B
Rscript experiments/resp_mod/sim.R conf M3VR            # S1 and S2, confirmation seeds
Rscript experiments/resp_mod/real.R conf "" F,LS,LW     # Fantasia E/F, Lancaster segments and whole sessions
Rscript experiments/resp_mod/real.R conf "" LG          # post hoc: M3GR's gain within a session (needs LS and LW)
```

The confirmation takes about 3.5 h with 7 workers. The respiratory signals for Lancaster come from `experiments/resp_input/prep_co2.py`. The environment is described under Files.
