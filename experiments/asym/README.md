# An asymmetric state-space model as a rival to M3, with several observation models

> **Short answer (2026-12-21).** No. Taken as a rival to M3, the asymmetric model **predicts beats better but its readouts are not better**. The predictive gain held on fresh confirmation data (+0.03 nats/beat in Fantasia, +0.19 in exercise). But its own states are not identifiable well enough, its modulation readout changes falsely when only the sympathetic drive or nothing changes, and it is less reliable across windows than M3. The gain does not come from the asymmetric construction: it comes from letting the amplitude of the fast fluctuation vary over time, and M3 with only that addition (M3V) gains as much. Of the six observation models, the respiratory oscillator informed the latent states best; observing RR or ln RR directly, putting the modulation on phase noise, or adding an explicit amplitude measurement did not help.

Terms (M3, x_p, x_s, OU process, λ, τ_p, τ_s, IPFM, the neutral and home generators, held-out score, nats/beat, ICC, AUC, KS, PACF) are explained in [`experiments/README.md`](../README.md#glossary).

**How to read this file.** The design, criteria and predictions below were written before the first run. The Log records, in order, every result and every change made afterwards, each labelled as pre-registered or post hoc.

## Why we asked

A reviewer may reasonably ask whether a different representation of the model would do better than M3. We considered one such representation, an *asymmetric* state-space model:
- one latent state explains the **first moment** of RR (the chronotropic level);
- another latent state explains the **second moment** (the amplitude of the fluctuations around that level), interpreted as vagal modulation;
- the separation would come from these two observation channels, not from imposing two time scales and a spectral anchor.

Earlier experiments tested the *strong* form of this idea: that the fluctuation amplitude identifies the vagal **level**, and with it the vagal/sympathetic split of sustained changes (`xs_level` V2A–V2AT, `m4/f`, `closed_form`, `cir`). From RR alone that failed. Here we ask two different questions:

1. **Taken on its own terms, as a model that is different by construction (not an extension of M3), is the asymmetric model better than M3?**
2. **Which way of specifying the observation model informs its latent states best?** The same latent structure can be tied to the beats in several ways: the rate driving integrate-and-fire beats (as in M3), RR or ln RR observed directly, the modulation acting on phase noise instead of on a correlated fluctuation, or an explicit amplitude measurement.

The asymmetric model gives up, by construction, a claim that M3 makes and cannot fully support: a split of the heart-rate *level* into vagal and sympathetic parts. In exchange it claims two other things:
1. a **chronotropic state S(t)**, the rate level, not attributed to a branch;
2. a **modulation state P(t)**, the time-varying log-amplitude of the fast fluctuations, as a vagal modulation index.

So "better" cannot mean "a better sympathetic readout". We judge it on what both models can be scored on:
- forward prediction of beats;
- tracking of the chronotropic level and of vagal modulation in simulation;
- pharmacological specificity of the vagal readout;
- reliability;
- whether its own states are identifiable.

## Latent structure (`lib.R`)

**The asymmetric (AS) family.** Three latent processes:
- **S**: chronotropic state, OU (time constant τ_S, variance σ_S²);
- **z**: fast fluctuation, either a fast OU (τ_z; kernel "ou") or a damped respiratory oscillator (damping α, frequency ω fixed at the wavelet peak in 0.12–0.45 Hz as in `m3plus` M3O; kernel "osc");
- **P**: modulation, P = s_P·u − s_P²/2, with u a unit OU of time constant τ_P, so that E[e^P] = 1.

The modulation enters the diffusion of z, dz = −z/τ_z dt + √(2σ_z² e^{P}/τ_z) dW (oscillator analogously). For P much slower than z this equals scaling z's amplitude by e^{P/2}. The **modulation readout** is A(t) = ln σ_z + P(t)/2, the log SD of the fast fluctuation, comparable across records.

**Priors of the AS family** (weak on purpose: the model's claim is that the channels, not the priors, separate the states):
- ln τ_S ~ N(ln 60 s, 1.5);
- kernel ou: ln τ_z ~ N(ln 3 s, 1), with τ_z < τ_S only to fix the labels; kernel osc: ln α ~ N(ln 0.2 s⁻¹, 0.6), as in M3O;
- ln σ_S², ln σ_z² ~ N(empirical log variance of the observed series, 2) each;
- observation noise: the production prior on the RR-domain jitter SD (log-normal, median about 3 ms);
- ln τ_P ~ N(ln 60 s, 0.7), with τ_P ≥ 3 × the fast time constant;
- s_P ~ half-normal(0, 1);
- the baseline (ν0 or the mean RR) is free;
- **no spectral anchor.**

**M3 and M3V.** M3 is the reference. M3V adds the modulation state P to M3's x_p, keeping the production priors and the anchor: it is the "extension" reading of the idea, kept as an ablation.

## Observation models

| Code | Latent | How the beats inform the states | What P modulates |
|---|---|---|---|
| **AS-ou** | S, z (ou), P | rate ν0 + S − z drives integrate-and-fire beats (M3's observation): one beat each time the integrated rate reaches 1, with jitter | the correlated fast fluctuation z |
| **AS-osc** | S, z (osc), P | as AS-ou | the respiratory oscillator |
| **AS-rr** | S, z (ou), P | RR_k = μ + S(t_k) + z(t_k) + ε_k: RR observed directly, states in seconds of RR, sampled at each beat | z, in RR units |
| **AS-log** | S, z (ou), P | ln RR_k = μ + S(t_k) + z(t_k) + ε_k | z, in relative (log) units: a coefficient of variation, free of the mechanical RR² dependence of RR variability on rate |
| **AS-phase** | S, P (no z) | rate ν0 + S drives integrate-and-fire beats; P scales the **phase noise** (the jitter variance J·e^{P}): a phase-diffusion form, dφ = ν(S)dt + σ_φ(P)dW | uncorrelated beat-timing noise |
| **AS-env** | as AS-ou | AS-ou **plus an explicit amplitude measurement**: every 10 s, the ln Hilbert envelope of the 0.15–0.40 Hz band of heart rate, a_k = c + P/2 + noise (c, noise SD free) | z, and the envelope reads P directly |
| AS0-ou | S, z (ou) | as AS-ou with s_P = 0 | nothing: ablation of the second-moment channel |
| M3V | x_p, x_s, P | M3's observation | x_p |
| M3 | x_p, x_s | M3's observation | — |

What each variant tests:
- **IPFM against direct RR or ln RR:** whether generating the beats (rate → phase → beat) or treating RR as a time series informs S and P better. Neither is obviously right, so we compare them.
- **AS-log against AS-rr:** whether the amplitude should be relative (ln RR) or absolute (RR).
- **AS-phase:** whether the modulation is better placed on beat-timing noise than on a correlated fluctuation.
- **AS-env:** whether an explicit summary of the second moment, added as a measurement, helps or merely counts the same information twice.

**Filter (`asym_filter.cpp`).** Given the path of P, every variant is linear and Gaussian.
- We discretise u on 17 points in [−3, 3] as a continuous-time birth–death chain whose limit is the OU. The transition over each beat is the matrix exponential of the chain's generator.
- An interacting-multiple-model (IMM) Kalman filter runs over the 17 modes. The mixture is collapsed to one Gaussian per mode at each beat (the IMM approximation).
- The per-beat transition and process covariance come from Van Loan's matrix exponential (with the within-beat integral for IPFM variants), as Q = Q_S + e^{P_j} Q_z, cached by beat length.
- The smoothed posterior of P comes from forward–backward on the grid, using the IMM's per-mode beat likelihoods.
- With s_P = 0, the filter of an IPFM variant is exactly M3's Kalman filter (checked).
- The baseline and the variances are parameters. They are not profiled as in M3, because profiling does not carry over to a mixture.

**Common likelihood scale.** To compare forward prediction across observation models, every variant reports the predictive density **of RR_k in seconds**:
- direct RR: as is;
- ln RR: divided by RR_k;
- IPFM: the density of the phase residual times the predicted instantaneous rate at the end of the beat. This is the change of variables from the threshold crossing to the crossing time, to first order. `check.R` verifies that it integrates to 1 over RR.

**Fitting.** MAP by Nelder–Mead, then BFGS, from two starts:
1. one mapped from the M3 fit of the record (S ← x_s, z ← x_p, converted to the variant's units; s_P = 0.5, τ_P = 60 s);
2. one with τ_S = 20 s and equal variances.

The best is kept. M3 itself is fitted by the production-equivalent code of `xs_level` (ν0 and σ² profiled), and its densities are computed by the same filter as the others.

## Data and phases

**Development:**
- **S0**, the AS-ou generator (seeds "asym-dev", 20 records of 600 s per parameter set):
  - slow modulation: τ_P = 60 s, s_P = 0.6;
  - fast modulation: τ_P = 20 s, s_P = 0.4;
- **S1**, the neutral generator of `experiments/saipai` / `xs_level` (seeds "asym-dev", 20 per scenario). It is extended to return the vagal tone v(t), and has one added scenario, **resp_depth**: respiratory depth halves at 300 s with no autonomic change;
- **S2**, M3's own generator (`simulate_rr`, production-like parameters, 20 records);
- **Fantasia** windows A (600–1200 s) and B (1200–1800 s), with the respiration channel;
- **exercise**: the development sample (seed 21, 60 recordings);
- **Lancaster** continuous sessions, each fitted as one record.

**Confirmation** (the frozen variant and M3 only):
- S0, S1, S2 with seeds "asym-conf" (30 per scenario or parameter set);
- Fantasia windows E (4800–5400 s) and F (5400–6000 s);
- the exercise sample of seed 22 (60 recordings).

**No real recording is entirely unused.**
- Fantasia E/F were used by `cir` and `multiwindow`; the seed-22 exercise sample by `m4/e`.
- None has been used for this model or to tune anything in it, which is the property the confirmation needs.
- Lancaster has 7 subjects, cannot be split, and is used once.

**Freezing rule (fixed now).** After development we freeze the AS variant (any kernel or observation model, AS0 excluded) with the largest mean held-out gain over M3 (Fantasia A and exercise pooled), among those that pass B2. If none passes B2, we freeze the one with the largest gain and report B2 as failed.

## Batteries and scores

**Simulation readouts** are scored in 10-s bins from 100 to 600 s.
- **Chronotropic tracking, r_chrono:** the model's filtered heart rate without the fast fluctuation (AS: the rate implied by the baseline + S; M3: ν0 − x_p + x_s), against the true chronotropic effect (−vagal effect + sympathetic effect).
- **Modulation tracking, r_mod:** the smoothed A(t) against ln v(t), the true vagal tone that scales the respiratory modulation in the neutral generator. Comparators:
  - **M3-sd:** the ln SD of M3's filtered x_p over a centred 30-s window;
  - **RSA-env:** the ln Hilbert envelope of the 0.15–0.40 Hz band of instantaneous heart rate, centred 10-s mean (the V2AR channel of `xs_level`).
- **Step z** of each modulation readout (post − pre mean, divided by the pre SD, as in `xs_level`): detection in vagal-only; false change in sympathetic-only and in resp_depth.

**S0, the AS generator:**
- r(Â, A_true);
- 95% coverage of A from the grid posterior, for the IPFM variants (the others have A in other units);
- |ln error| of s_P and τ_P, for the IPFM variants.

**Held-out forward score:**
- fit on the first 70% of beats;
- filter the whole record with every parameter fixed;
- mean log predictive density of RR over the last 30% (gated beats out), as a gain over M3.

It is computed on Fantasia window A (dev) / E (conf), the exercise samples and S2. For AS-env the envelope measurements are used only in the first 70%, because they are computed from future beats.

**Residuals:** KS pass rate and PACF violations of the probability-integral-transformed predictions.

**Lancaster continuous sessions:**
- mean A(t) per condition segment (spontaneous breathing, first 20 s skipped);
- contrasts as in `xs_level`: high-dose atropine − saline; propranolol − saline (day 2); double − high-dose atropine;
- comparator: M3-sd, from the M3 fit of the same session.

**Fantasia reliability and age.** ICC (A vs B in development; E vs F in confirmation) and young vs older AUC of:
- ln σ_z (AS);
- ln SD of x_p (M3).

**Interpretation check on Fantasia (I1).** The within-record correlation, in 10-s bins, of A(t) with the ln envelope of the measured respiration (band 0.1–0.6 Hz). The same correlation is reported for RSA-env.

## Criteria (fixed before the first run)

**Question 1.** The frozen AS variant is **better than M3** if it meets all of the following.

- **B1, prediction.** Mean held-out gain over M3 ≥ +0.01 nats/beat, with the bootstrap 95% lower bound > 0, in Fantasia and in exercise, on development and on confirmation.
- **B2, its own states are identifiable** (S0, both parameter sets):
  - median r(Â, A_true) ≥ 0.7;
  - for IPFM variants, also coverage of A in [0.85, 0.99] and median |ln error| of s_P ≤ 0.5.
- **B3, vagal modulation readout** (S1):
  - median r_mod ≥ max(M3-sd, RSA-env) + 0.05 in vagal-only, tilt and exercise;
  - vagal-only fall detected (z ≤ −1) in ≥ 80% of records;
  - false change (|z| ≥ 1) in sympathetic-only in ≤ 20%.
- **B4, chronotropic readout not worse** (S1): median r_chrono ≥ M3's − 0.02 in every scenario.
- **B5, pharmacological specificity** (Lancaster, spontaneous, development only):
  - A falls with atropine (Δ < 0) in ≥ 6 of 7 subjects;
  - |Δ propranolol| < |Δ atropine| in ≥ 6 of 7;
  - the atropine effect, in SD units of the saline segment, is not smaller than M3-sd's.
- **B6, reliability.** Fantasia ICC of ln σ_z ≥ M3's ICC of ln SD_p − 0.05, on development and confirmation.

The following are reported but are not criteria:
- residuals;
- S2 (AS on M3's own data: a held-out loss is expected);
- the ablations (AS0-ou, M3V);
- the age AUC;
- I1.

**Verdict categories (fixed now):**
- *better*: all criteria met;
- *predicts better but its readouts are not better*: B1 only, or B1 with some of B3–B6;
- *not better*: B1 fails.

**Question 2.** The observation models are ranked, on development, by:
1. held-out gain;
2. r_mod in S1 (vagal-only, tilt, exercise);
3. S0 recovery (r of A).

An observation model **informs the latent states better** than AS-ou if it improves 1 by at least +0.01 nats/beat (bootstrap lower bound > 0, paired against AS-ou) or 2 by at least +0.05, without losing more than 0.05 on the other. This is descriptive: only the frozen variant goes to confirmation.

## Predictions (written before the first run)

1. **B1.** A modulation state adds a small held-out gain (+0.005 to +0.03 nats/beat), mostly in non-stationary exercise records.
   - M3V and AS-ou gain about the same, so any gain comes from the second-moment channel, not from dropping the anchor.
   - AS-osc predicts better than AS-ou, as M3O did in `m3plus`.
2. **B2.** s_P and A(t) are identifiable in 10 min with slow modulation. Fast modulation (τ_P = 20 s) is harder.
3. **B3.** A(t) beats M3-sd, because M3's fast state has no slow amplitude dynamics. Its margin over RSA-env, a simple envelope, is small, because both read the same RR feature. Every readout misreads the resp_depth scenario as a vagal fall: RR alone cannot tell breathing depth from vagal tone.
4. **B4.** Without the anchor and time-scale priors, S and z can trade variance. Chronotropic tracking stays close to M3's.
5. **B5.** Atropine collapses A in every subject, and propranolol barely moves it. M3-sd shows the same: this is the across-condition amplitude effect already known from `m4/f` and `closed_form`.
6. **Observation models:**
   - IPFM beats direct RR in prediction (it respects how beats are generated);
   - AS-log beats AS-rr in the modulation readout under the sympathetic-only and exercise scenarios (RR amplitude falls mechanically when rate rises);
   - AS-phase is worst (uncorrelated timing noise cannot carry respiratory modulation);
   - AS-env tracks A more tightly in simulation but does not predict better (it counts the same information twice) and inherits the envelope's respiratory confound.
7. **I1.** Within a resting record, A(t) correlates substantially with measured breathing depth (median r > 0.3). Its within-record dynamics are therefore largely respiratory, as `closed_form` found for the raw envelope.
8. **Overall verdict:** *predicts better but its readouts are not better*, or *not better*. The asymmetric model reorganises information that M3 already has (heart rate, SD_p) and adds a time-varying amplitude that a simple envelope approximates.

## Files

- `asym_filter.cpp`: IMM filter over the modulation grid, Van Loan moments, forward–backward smoother of P, common RR density scale.
- `lib.R`: model definitions, priors, fitting, readouts, held-out score, AS generator, extended neutral generator, benchmarks.
- `check.R`: implementation checks (s_P = 0 reproduces M3's likelihood; the grid chain's stationary distribution and autocorrelation; the IPFM RR density integrates to 1; timing of one fit per variant).
- `sim.R`: S0, S1, S2 (`Rscript ... dev|conf [models]`).
- `real.R`: Fantasia, exercise, Lancaster (`Rscript ... dev|conf [models]`).

Run from the repository root with the system compiler first on the PATH (`PATH=/usr/bin:$PATH`). Outputs go in `_out/` (git-ignored).

## Log
- **2026-12-21, implementation (before any battery was run):**
  - **Checks pass** (`check.R`):
    - with s_P = 0 the IMM filter reproduces M3's likelihood (difference ≤ 5e-7);
    - closed-form moments match Van Loan to 1e-13, and the oscillator's 2-ms interpolation matches it to 1e-6;
    - the grid chain reproduces the OU's stationary variance, autocorrelation and conditional variance within 1% at 0.8–60 s;
    - the IPFM density of RR integrates to 1.0003.
  - **Speed, not a design change.** Four changes, made only to cut computing time:
    - closed-form moments for independent OU drives;
    - stack-allocated small matrices;
    - the P chain at a 10-ms resolution;
    - 17 grid points instead of the 25 written in the design. With 17 points, the chain's accuracy is the same as with 25: slope 0.9866 vs 0.9868 at 0.8 s; conditional variance 0.858 vs 0.865 at 60 s.

    The optimizer was also shortened (Nelder–Mead 1000 iterations, BFGS 30).
  - **Compiling.** Apple's clang no longer finds the C++ standard library after a Command Line Tools update. Scripts run with `CPLUS_INCLUDE_PATH=$(xcrun --show-sdk-path)/usr/include/c++/v1` as well as `PATH=/usr/bin:$PATH`.
- **2026-12-21, development results (pre-registered batteries; all eight models).** Numbers are from `_out/real_dev_FE.log`, `sim_dev.log` and `real_dev_L.log`.
  - **B1 passes for every AS variant and for M3V; it fails for AS0-ou.** Mean held-out gain over M3, in nats/beat [bootstrap lower bound]:

    | Model | Fantasia A | Exercise |
    |---|---|---|
    | AS-osc | +0.098 [0.049] | +0.240 [0.164] |
    | AS-ou | +0.074 [0.033] | +0.206 [0.134] |
    | AS-env | +0.067 [0.030] | +0.193 [0.125] |
    | M3V | +0.064 [0.023] | +0.251 [0.174] |
    | AS-log | +0.061 [0.018] | +0.214 [0.138] |
    | AS-rr | +0.055 [0.016] | +0.214 [0.139] |
    | AS-phase | +0.052 [0.011] | +0.216 [0.141] |
    | AS0-ou | +0.014 [0.009] | −0.010 [−0.031] |

    The gain is 3–10 times what we predicted. It comes from the modulation state, not from the asymmetric construction: AS0-ou (no modulation) gains almost nothing, and M3V (M3 plus the same modulation state, with the anchor and production priors) gains as much as the best AS variant.
  - **B2 fails for every variant.** On the AS generator (S0), r(Â, A_true) is 0.84–0.87 with slow modulation but 0.63–0.69 with fast modulation, below 0.7. The 90% bands of A are too narrow:
    - coverage is 0.67–0.93 for AS-ou, AS-log and AS-rr;
    - it is near 0 for AS-osc and AS-phase, which also overestimate s_P (ln error 0.6–0.9).

    The S0 generator uses an OU fast kernel, so AS-osc is misspecified there. Its B2 failure is partly that.
  - **B3 fails for every variant.**
    - r_mod beats M3-sd but not RSA-env by the required 0.05. In vagal-only / tilt / exercise, r_mod is 0.94 / 0.94 / 0.97 for AS-ou, 0.96 / 0.97 / 0.98 for AS-rr, and 0.89 / 0.89 / 0.93 for AS-osc; RSA-env gets 0.92 / 0.90 / 0.93.
    - The vagal-only fall is detected in 80–100% of records.
    - The decisive failure is false changes. The modulation readout moves by |z| ≥ 1 in 50–100% of sympathetic-only records and in 30–70% of resting ones; M3-sd does so in 15% and 10%.
  - **B4 passes only for AS-osc (and M3V).** With the OU kernel, S and z trade variance: median r_chrono at rest is 0.81–0.85 against M3's 0.98.
  - **B5 passes for every AS variant and for M3V** (6 subjects have all the sessions needed; 6 of 6 meet each condition). The atropine effect in saline-SD units is −32 for AS-osc and −39 for AS-ou, against −12 for M3-sd. Propranolol barely moves any readout.
  - **B6 fails for every AS variant.** The Fantasia ICC of ln σ_z is 0.54–0.87 (AS-osc 0.73); M3's ICC of ln SD_p is 0.95.
  - **Not criteria.**
    - Residuals: KS pass rate 0.80–0.86 in Fantasia and 0.40–0.65 in exercise for the AS variants, against M3's 0.66 and 0.18.
    - S2: on M3's own generator every model loses a little held-out score, as expected (M3V −0.001, AS-osc −0.008, AS-rr −0.028).
    - I1: the median within-record correlation of A with the respiration envelope is 0.10–0.30; RSA-env gets 0.32 and M3-sd 0.21. A is less respiratory than we predicted.
    - Exercise, real data: A falls from rest to the end of exercise in 40–43% of recordings for the IPFM variants, in 83% for AS-rr and in 68% for AS-log; the RR-domain amplitude falls mechanically when rate rises.
  - **Question 2 (descriptive).** Paired against AS-ou (Fantasia and exercise pooled):
    - AS-osc predicts better, +0.030 [0.010, 0.053], and loses 0.047 of r_mod, just inside the 0.05 allowance, so by our rule it informs the latent states better;
    - M3V predicts better too, +0.017 [0.003, 0.035];
    - AS-rr, AS-log and AS-phase are indistinguishable from AS-ou in prediction, and AS-rr and AS-log gain only +0.02–0.03 in r_mod;
    - AS-env predicts worse, −0.011 [−0.021, −0.002], and does not track A better in S0.
  - **Freezing (rule applied as written).** No variant passes B2, so we froze the one with the largest pooled gain: **AS-osc**. Its development profile is B1, B4 and B5 met; B2, B3 and B6 failed. That is *predicts better but its readouts are not better*.
  - **Post hoc addition to the confirmation.** We also run M3V on the confirmation data. It is an ablation, reported but not a criterion. We add it because, on development, it carries the whole predictive gain while keeping M3's structure.
  - **Fixed in the summary code:** an integer/double type clash in the exercise table. It did not affect any cached result.
- **2026-12-21, confirmation results (pre-registered; AS-osc and M3 on fresh data, M3V added as an ablation).** Numbers are from `_out/sim_conf.log` and `real_conf_FE.log`.
  - **B1 passes for AS-osc:** +0.033 [lower bound 0.001] in Fantasia E and +0.194 [0.106] in exercise. The Fantasia gain is a third of its development value and only just clears zero.
  - **B2 fails:**
    - r(Â, A_true) is 0.66 (fast) and 0.76 (slow);
    - coverage of A is 0.02–0.07;
    - s_P is overestimated (ln error 0.47–0.63).
  - **B3 fails:**
    - r_mod in vagal-only / tilt / exercise is 0.90 / 0.88 / 0.92; RSA-env gets 0.90 / 0.90 / 0.93;
    - the vagal-only fall is detected in 93% of records;
    - false changes occur in 80% of sympathetic-only and 80% of resting records (M3-sd: 23% and 13%).
  - **B4 passes:** r_chrono ≥ 0.99 in every scenario.
  - **B6 fails:** ICC of ln σ_z (E vs F) is 0.84, against 0.88 required (M3: 0.93).
  - **B5** was a development-only criterion; it passed there.
  - **M3V (ablation, not a criterion):**
    - held-out gain +0.028 [0.013] in Fantasia and +0.146 [0.081] in exercise;
    - ICC 0.88, exactly at the B6 limit;
    - r_chrono unchanged;
    - false changes in 67% of sympathetic-only and 63% of resting records;
    - S2 loss −0.0004.

    Paired held-out difference, AS-osc minus M3V, Fantasia and exercise pooled: +0.009 [−0.004, 0.024] on development and +0.005 [−0.010, 0.021] on confirmation. The two cannot be told apart.

    M3V gave no usable fit for 3–4 of the 60 exercise recordings in each phase. We have not looked into why; the paired comparisons use the rest.
  - **Verdict for the frozen variant (rule as written):** *predicts better but its readouts are not better*.

## Results

| | B1 prediction | B2 own states | B3 vagal readout | B4 chronotropic | B5 blockade | B6 reliability |
|---|---|---|---|---|---|---|
| AS-osc, development | pass (+0.098 F, +0.240 E) | fail (coverage 0.03–0.08) | fail (false changes 70–75%) | pass | pass (d −32 vs −12) | fail (ICC 0.73 vs 0.95) |
| AS-osc, confirmation | pass (+0.033 F, +0.194 E) | fail (coverage 0.02–0.07) | fail (false changes 80%) | pass | — | fail (ICC 0.84 vs 0.93) |
| Other AS variants, development | pass (+0.05–0.07 F, +0.19–0.22 E) | fail | fail (false changes 30–100%) | fail (r_chrono at rest 0.81–0.96 vs 0.98) | pass | fail (ICC 0.54–0.87) |
| AS0-ou (no modulation), development | fail (+0.014 F, −0.010 E) | — | — | fail | fail | pass (0.93) |
| M3V (ablation), development / confirmation | +0.064 / +0.028 F; +0.251 / +0.146 E | fail (coverage 0.70–0.85) | false changes 55–67% | pass | pass (d −24) | 0.88 / 0.88 |

**Observation models (question 2, development).** Ranked by held-out gain, paired against AS-ou:
1. AS-osc, +0.030 [0.010, 0.053];
2. M3V, +0.017;
3. AS-log, AS-phase and AS-rr, all within ±0.004 of AS-ou;
4. AS-env, −0.011 [−0.021, −0.002].

In modulation tracking, AS-rr and AS-log are best (+0.02–0.03 over AS-ou) and AS-phase worst. AS-phase also has a poor ICC (0.54) and coverage near 0.

**Predictions.**
- **1 (small gain): wrong in size.** The gain was 3–10 times larger, and largest in exercise as predicted. M3V ≈ AS (right). AS-osc > AS-ou (right).
- **2: right in direction.** Fast modulation is harder. But even slow modulation failed coverage.
- **3: right.** A beats M3-sd, but not RSA-env by a useful margin. resp_depth is misread by every readout.
- **4: wrong for the OU kernel.** S and z trade variance at rest (r_chrono 0.81–0.85).
- **5: right.**
- **6: mostly wrong.**
  - IPFM did not beat direct RR in prediction.
  - AS-log did not beat AS-rr under sympathetic change.
  - AS-phase was worst in readouts but not in prediction.
  - AS-env did not track A better.
- **7 (I1 > 0.3): wrong.** A correlates 0.10–0.30 with the respiration envelope, less than RSA-env (0.32–0.35).
- **8: right.**

## Verdict

**The asymmetric model is not better than M3 by our pre-registered rule.** It predicts better and its readouts are not better. M3 stays in the paper.

- **The predictive gain is real and replicates.** It comes from one ingredient: a slowly varying amplitude of the fast fluctuation. Dropping the anchor and the production priors, observing RR directly, or rebuilding the model around a first-moment/second-moment split adds nothing to it. M3V, which only adds that amplitude state to M3, matches it.
- **The modulation readout A(t) is not a usable vagal index.**
  - It changes falsely in most records where vagal tone is constant.
  - Its uncertainty bands are too narrow.
  - It is less reliable across windows than M3's ln SD_p.

  Its larger atropine effect is the across-condition amplitude effect that M3-sd already shows.

## What this does and does not show

**What it shows.**
- Real RR has heteroscedastic fast fluctuations: their amplitude drifts within a 10-minute record, most strongly in exercise.
- A model that lets the amplitude drift predicts beats markedly better and gives better-calibrated residuals (KS pass rate 0.72–0.86 against 0.65 in Fantasia, and 0.48–0.65 against 0.13–0.18 in exercise). This is a known weakness of M3 that a reviewer may raise.
- **A different representation does not answer the reviewer's question better.** The asymmetric representation, with its states read from the first and second moments, does not identify its states better than M3, and its readouts are not better. The only improvement transfers to M3 unchanged.

**What it does not show.**
- **That the amplitude drift is vagal.** In simulation the readout cannot tell vagal changes from sympathetic or respiratory ones. Within records it is only weakly tied to measured breathing depth.
- **That M3V should replace M3.** M3V was not pre-registered as a candidate. It has the same false-change problem and a lower ICC (0.88 against 0.93–0.95).

**For the paper.**
- If a reviewer asks whether another representation would do better, this experiment answers that it would predict better but its readouts are not better.
- If a model change is wanted at revision, M3V (M3 with heteroscedastic fast noise) is the candidate. It keeps M3's states, priors and readouts and improves prediction and residuals.

  It would need:
  - its own pre-registered test against the paper's results (does any reported finding change?);
  - a check that ν0 and σ² can still be profiled as in production.

## Reproducing it

```bash
Rscript experiments/asym/check.R [fit]                 # implementation checks; "fit" times one fit per variant
Rscript experiments/asym/sim.R dev                      # or: conf AS-osc,M3V
Rscript experiments/asym/real.R dev                     # or: conf AS-osc,M3V F,E
```
