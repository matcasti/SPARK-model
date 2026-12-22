# Physiologically motivated observation models against M3

> **Short answer (2026-12-22).** No. None of the six physiologically motivated observation models reached even the lowest of our three tiers (*promising*), and M3 stays. Each mechanism either leaves no identifiable trace in 10 minutes of RR (phase response, direction-dependent kinetics, multiplicative antagonism, vagal shot noise) or fits better at the cost of unreliable states (vagal threshold channel, baroreflex loop). None changes how M3 splits a sustained change between the branches: under atropine every model except two degenerate ones gives x_s 52–64% of the change, as M3 does (60%). The only robust predictive gain comes again from letting the amplitude of the fast fluctuation vary (SHOT, as M3V in `asym`). One physiological signal stands out: real records prefer the vagal effect to act on the beat *period* rather than on the rate.

Terms (M3, x_p, x_s, OU process, λ, τ_p, τ_s, IPFM, the neutral and home generators, held-out score, nats/beat, ICC, AUC, KS, PACF) are explained in [`experiments/README.md`](../README.md#glossary).

**How to read this file.** The design, criteria and predictions below were written before the first run. The Log records, in order, every result and every change made afterwards, each labelled as pre-registered or post hoc.

## Why we asked

In M3 the two drives reach the beats in the same way: the rate is ν0 − x_p + x_s, and only their time scales tell them apart. That is why the split of a sustained change between them is set by the priors (`xs_level`, `conditioning`). The sinus node does not treat the two branches alike:
- acetylcholine hyperpolarises the pacemaker cell;
- noradrenaline steepens its diastolic depolarisation;
- vagal effects depend on when in the cycle they arrive, and switch on and off within a beat;
- sympathetic effects are delayed and decay slowly;
- the two branches interact;
- both sit inside a baroreflex loop.

An observation model closer to this physiology may (a) fit the beats better and (b) give each branch a distinct signature in RR, so the data, not only the priors, would separate them. A reviewer may reasonably ask whether such a model would do better than M3. We test six such mechanisms, each added to M3, and compare them with M3 on equal terms.

## The models (`lib.R`, `phys_filter.cpp`)

Every model keeps M3's latent core:
- x_s, slow OU, rate k_s;
- x_p, fast OU, rate k_p;
- the production priors on τ_p, τ_s and their separation;
- the wavelet anchor λ (the variance of x_p is λσ²);
- the jitter prior and the jump gate.

Each adds one mechanism, with parameters chosen so that a null value recovers M3 (or, for MUL, M3 written on the log-rate scale).

| Model | Mechanism | Observation (per beat k, interval RR_k) | Extra parameters (prior) |
|---|---|---|---|
| **M3** | reference | ∫(ν0 + x_s − x_p) dt = 1 + noise | — |
| **TH** | two channels: the vagal effect moves the firing threshold (hyperpolarisation), the sympathetic effect the slope | ∫(ν0 + x_s − (1 − ω)x_p) dt = 1 + ω·x_p(t_k)/ν0 + noise. With ω = 1 the vagal state adds to the *period*, the sympathetic state to the *rate*. | ω ~ Beta(1, 1) |
| **PRC** | phase-dependent vagal effect (a phase response curve) | ∫(ν0 + x_s − Z(φ)·x_p) dt = 1 + noise, with Z(φ) = 1 + z1·cos 2πφ + z2·sin 2πφ and φ ∈ [0, 1) the phase within the beat (8 sub-steps per beat) | z1, z2 ~ N(0, 0.3²), z1² + z2² < 0.95 |
| **KIN** | direction-dependent effector kinetics | Effectors e_v, e_s follow the drives, de/dt = (x − e)/τ, with a different τ when the effect rises and when it falls. Rate = ν0 + e_s − e_v. The direction is set per beat by the sign of the filtered (x − e). | ln τ_v↑, ln τ_v↓ ~ N(ln 0.5 s, 0.7); ln τ_s↑, ln τ_s↓ ~ N(ln 5 s, 0.7) |
| **MUL** | multiplicative branches with accentuated antagonism (Rosenblueth–Simeone, Levy) | Rate = exp(b + x_s − x_p − c·x_s·x_p), on the log scale: −ln RR_k = b + mean over the beat of (x_s − x_p) − c·x_s·x_p + noise. The bilinear term is linearised at the predicted means (extended Kalman). | c ~ N(0, 3²) |
| **BARO** | baroreflex loop with a latent pressure p | Each beat moves p by −(RR_{k−1} − mean RR); p decays with τ_bp and has its own noise. p feeds x_p (gain G_v, fast) and, through a 2-stage delay τ_d, x_s (gain −G_s). The observation is M3's. | ln τ_bp ~ N(ln 2 s, 0.5), ln σ_bp ~ N(ln 0.02 s, 1), ln G_v ~ N(ln 0.2, 1.5), ln G_s ~ N(ln 0.01, 1.5), ln τ_d ~ N(ln 2.5 s, 0.3) |
| **SHOT** | vagal traffic as bursts (shot noise): a slow vagal tone sets both the mean vagal effect and the variance of the fast vagal fluctuation (Campbell's theorem) | A grid state u (unit OU, τ_T). In mode u the rate gets −V0(e^{P} − 1) and the variance of x_p is multiplied by e^{P}, where P = s_T·u − s_T²/2. Filtered by IMM over 17 grid points, as in `asym`. | ln τ_T ~ N(ln 60 s, 0.7), τ_T ≥ 3τ_p; s_T ~ half-normal(0, 0.5); ln V0 ~ N(ln 0.6 Hz, 0.5) |
| MUL0 (ablation) | MUL with c = 0: M3 on the log-rate scale | | — |

**Readouts:**
- vagal: x_p (TH, PRC, BARO), e_v (KIN), x_p plus the filtered tone offset (SHOT), the vagal term converted to Hz at the current rate (MUL);
- sympathetic: x_s (e_s for KIN, converted to Hz for MUL).

All readouts are filtered means, as M3 reports them.

**Fitting.**
- MAP fit from two starts: the M3 fit with the mechanism at its null, and the M3 fit with the mechanism at a moderate value.
- Nelder–Mead (1000 iterations), then BFGS (30).
- M3 itself is the production GLS-profiled fit.
- **Evidence for a mechanism** in a record is ΔLP, the gain in log posterior over M3's, evaluated in the same framework.

**Common likelihood scale.** As in `asym`, every model's predictive density is put on the RR scale:
- IPFM forms: density × predicted rate at the end of the beat;
- MUL: density divided by RR.

Held-out scores are then comparable across models.

## Generators

- **S1, neutral generator** (`xs_level`/`asym`, not M3), six scenarios (rest, vagal-only, sympathetic-only, tilt, exercise, breathing depth).
  - Truths: the vagal and sympathetic chronotropic effects.
  - Known bias: its RSA amplitude is proportional to vagal tone by construction, which favours models with a tone–amplitude link (SHOT, and partly TH and MUL).
- **S3, mechanism generators** (`gen_phys`): the neutral generator with one mechanism switched on at a physiological strength.
  - The mechanisms:
    - TH: vagal effect on the threshold;
    - PRC: Z(φ) = 1 + 0.6·cos 2πφ;
    - KIN: vagal τ↑ 1.5 s, τ↓ 0.2 s; sympathetic τ↑ 5 s, τ↓ 30 s;
    - MUL: vagal factor scaled by 1 + 0.5 × the relative sympathetic deviation;
    - BARO: a closed loop through a beat-driven pressure, 0.4 vagal and 0.3 sympathetic loop gain, 2.5 s sympathetic delay;
    - SHOT: fast vagal noise with variance proportional to the slow vagal tone.
  - Scenarios: rest, vagal-only, sympathetic-only.
  - Fitted with M3 and with the matching model.
- **S2, M3's own generator** (`simulate_rr`): a guard. A model should not lose much when M3 is true.

## Batteries and scores

- **States (S1, S3)**, scored in 10-s bins from 100 to 600 s:
  - median r of the vagal and sympathetic readouts with the truths;
  - false change (|z| ≥ 1, post-step vs pre-step bins) of the other branch;
  - **x_s share** of a sustained change: Δsymp / (−Δvag + Δsymp), compared with the true share (0 vagal-only, 1 sympathetic-only, about 0.3 tilt and exercise).
- **Prediction:** held-out gain over M3 (fit on the first 70%, mean log density of the last 30%, gated beats out), Fantasia and exercise.
- **Realism, posterior predictive checks** (Fantasia, first window). For each record and model we simulate 10 series of the same length from the fitted model (`phys_sim`) and compute three statistics on the real and simulated RR:
  - Porta's index (share of negative ΔRR, time irreversibility);
  - Guzik's index (share of squared positive ΔRR, time irreversibility);
  - the amplitude–level correlation (Spearman, across 30-s windows, of mean RR with the SD of ΔRR; heteroscedasticity).

  Calibration is the share of records whose real value lies within ±1.645 SD of the simulated ones (ideal 0.9).
- **Reliability:** Fantasia ICC (first vs second window) of the ln SD of the vagal and sympathetic readouts; young vs older AUC reported.
- **Exercise:** share of recordings with the vagal readout falling and the sympathetic readout rising from rest to the end of exercise (reported).
- **Lancaster, confirmation only:** whole sessions fitted as one record, spontaneous breathing.
  - Contrasts:
    - atropine − saline: the x_s share of the net change, truth ≈ 0;
    - propranolol − saline: x_s should fall;
    - double − atropine: x_s should fall;
    - vagal change under propranolol, which should be smaller than under atropine.
  - **BARO only:** median correlation of its latent pressure with measured finger arterial pressure (mean of each beat) in the saline segments. It validates a latent state against a measurement never used in fitting.

## Data and phases

- **Development:**
  - S1: 6 scenarios × 20;
  - S3: 6 mechanisms × 3 scenarios × 15;
  - S2: 20;
  - Fantasia windows A (600–1200 s) and B (1200–1800 s); held-out and PPC on A;
  - exercise: the seed-21 sample (60).
- **Confirmation:**
  - S1 × 30, S3 × 20, S2 × 30, all with new seeds;
  - Fantasia windows E (4800–5400 s) and F (5400–6000 s);
  - exercise: the seed-22 sample (60);
  - Lancaster (7 subjects, 14 sessions).

  These real data were used before (`cir`, `asym` confirmation), but never for these models or to design them. Lancaster is used only here, so the pharmacological test is independent of every design choice.
- **Going to confirmation:** every model that reaches at least *promising* on development, together with M3.

## Criteria in three tiers (fixed before the first run)

Each model is graded at the highest tier whose conditions it meets. Every tier includes the conditions of the tiers below it.

**Guards (required at every tier).**
- **G1:** fit failures ≤ 5% in every battery.
- **G2:** on S2 (M3's generator):
  - held-out gain ≥ −0.005 nats/beat;
  - median vagal and sympathetic r ≥ M3's − 0.02.

**Tier 1, promising (development).** All of:
- **P1, the mechanism is detectable:** on its S3 generator:
  - ΔLP ≥ 2 in ≥ 60% of records;
  - for signed mechanisms (TH: ω > 0.5; PRC: z1 > 0; KIN: τ_v↑ > τ_v↓ and τ_s↓ > τ_s↑; MUL: c > 0), the right sign in ≥ 80%.
- **P2, it is specific:** on S1 rest (mechanism absent), ΔLP ≥ 2 in ≤ 30% of records.
- **P3, it helps when present:** on its S3 generator, at least one of:
  - median vagal or sympathetic r ≥ M3's + 0.03 in at least one scenario;
  - median |share error| ≤ M3's − 0.05.
- **P4, some real support**, at least one of:
  - held-out gain with bootstrap lower bound > 0 in Fantasia or exercise;
  - PPC calibration ≥ M3's + 0.15 on one statistic, without losing > 0.10 on another;
  - ΔLP ≥ 2 in ≥ 50% of real records (Fantasia A and exercise), with the sign consistent (≥ 70% same sign) for signed mechanisms.

**Tier 2, good (development and confirmation).** Promising, plus all of:
- **B1, prediction:** held-out gain ≥ +0.005 nats/beat with bootstrap lower bound > 0, in Fantasia and in exercise.
- **B2, states on S1:**
  - in no scenario is the median vagal or sympathetic r below M3's − 0.02;
  - and at least one of:
    - vagal-only x_s share ≤ M3's − 0.10;
    - mean |share error| over the four change scenarios (vagal-only, sympathetic-only, tilt, exercise) ≤ M3's − 0.05;
    - median sympathetic r ≥ M3's + 0.03 in ≥ 2 scenarios.
- **B3, reliability:** Fantasia ICC of the ln SD of the vagal and of the sympathetic readout, each ≥ M3's − 0.05.
- **B4, realism:** PPC calibration not below M3's − 0.05 on any statistic, and ≥ M3's + 0.10 on at least one.

**Tier 3, replaces M3 (development, confirmation and Lancaster).** Good, plus all of:
- **R1, the split on S1:**
  - vagal-only: false x_s change in ≤ 50% of records and x_s share ≤ 0.25;
  - sympathetic-only: x_s rise detected (z ≥ 1) in ≥ 90%.
- **R2, pharmacology (Lancaster):**
  - atropine x_s share ≤ 0.25 (M3: 0.60 in `xs_level`);
  - x_s falls with propranolol in ≥ 80% of subjects;
  - x_s falls with double blockade − atropine in ≥ 70%;
  - the vagal change under propranolol is smaller in magnitude than under atropine in ≥ 80%.
- **R3, stricter guards:**
  - held-out gain ≥ +0.01 in both datasets;
  - reliability ICCs ≥ M3's − 0.02.

**What we report but do not grade:** the MUL0 ablation, the age AUC, the exercise sign pattern, the residual KS/PACF, BARO's pressure validation (reported for BARO with its own prediction below), and every parameter estimate.

## Predictions (written before the first run)

1. **TH:** ω is identifiable only through how the RR amplitude of vagal fluctuations scales with rate. Expected to be detectable on S3 but weak on real data, with ω̂ spread over [0, 1]. Little held-out gain (≤ 0.005). The split may improve modestly in sympathetic-only, where the rate rise shrinks vagal RR amplitude.
2. **PRC:** z1, z2 are hard to identify in 10 min. Real ΔLP small. Some gain in irreversibility calibration, but less than KIN.
3. **KIN:** the best candidate for realism. It reproduces part of the real time irreversibility (Porta and Guzik calibration better than M3's). A small held-out gain. Vagal τ↓ < τ↑ on real data (withdrawal is faster).
4. **MUL:** the log scale helps exercise prediction a little (heteroscedasticity); ĉ is unidentified (near 0, wide). MUL ≈ MUL0.
5. **BARO:** fits better in-sample, and the latent pressure correlates positively with measured pressure (median r > 0.2) but weakly. It may reduce the vagal-only leak, because the loop gives the sympathetic branch its own delayed response. Unidentifiable gains in many records; risk of fit failures.
6. **SHOT:** the largest held-out gain, because it contains M3V's variance modulation, which gained +0.03 to +0.25 in `asym`. It shows the same false changes as M3V. It improves the vagal-only split on S1, but partly by construction (the neutral generator's RSA ∝ vagal tone); its Lancaster atropine share falls below M3's.
7. **Overall:** at most *promising* or *good* for one or two models (SHOT, KIN). None replaces M3, because the split under pharmacology needs information beyond RR.

## Files

- `phys_filter.cpp`:
  - `phys_filter`, a generalised IMM Kalman filter (sub-step weighted integrals, a point channel, a linearised bilinear term, direction-switched dynamics, known inputs at beats, mode-dependent mean offsets);
  - `phys_sim`, the simulator from fitted parameters, used for the PPCs.
- `lib.R`: model definitions, priors, fitting, readouts, held-out score, `gen_phys` (the mechanism generators), PPC statistics.
- `check.R`: implementation checks.
- `sim.R`: S1, S2, S3 (`Rscript ... dev|conf [models]`).
- `real.R`: Fantasia, exercise, PPC; Lancaster in confirmation (`Rscript ... dev|conf [models]`).

Run from the repository root with `PATH=/usr/bin:$PATH` and `CPLUS_INCLUDE_PATH=$(xcrun --show-sdk-path)/usr/include/c++/v1`. Outputs go in `_out/` (git-ignored).

## Log
- **2026-12-21, implementation (before any development battery was run):**
  - **Checks pass** (`check.R`):
    - with each mechanism at its null, the likelihood equals M3's within 1.3e-3 (TH 1.3e-4, PRC 2e-11, KIN −9e-4 at τ = 0.02 s, BARO 7e-4, SHOT −1.3e-3);
    - M3 in the new filter equals M3 in `asym`'s filter exactly;
    - the interpolated 4-ms Van Loan grid matches exact moments to 3e-6 (KIN, BARO).
  - **Fixes and changes, all made before any battery:**
    - Van Loan lost precision for stiff dynamics (effector τ of 0.02 s over a 1-s beat), so moments are now computed on a short step and doubled.
    - The SHOT generator's fast vagal noise was reduced from 0.35 to 0.15 × √tone: the first value gave an RR SD of 0.14 s, three times the neutral generator's.
    - The third PPC statistic is now a Spearman correlation instead of a regression slope. On stationary 10-min records the slope was unstable (−9 and +13 on the first two Fantasia records), because mean RR barely varies across 30-s windows; the correlation is bounded.
    - SHOT's starting τ_T is raised to 4τ_p when the M3 fit has a long τ_p, because the prior's constraint τ_T ≥ 3τ_p otherwise made both starts invalid (one exercise record, τ_p = 52 s).
  - **A smoke run** (one record per scenario, three Fantasia, three exercise and two Lancaster sessions) went through every script.
  - **Timing per 10-min fit:** 0.3–2.5 s for TH, PRC, KIN, MUL and BARO; about 10 s for SHOT.
- **2026-12-21, development results (pre-registered batteries).** Numbers are from `_out/real_dev.log`, `sim_dev.log` and `sim_dev_mulfix.log`.
  - **Generator error found and fixed (post hoc).** The MUL generator's antagonism term (vagal effect × (1 + 0.5 × relative sympathetic deviation)) was strong enough to invert the net sympathetic effect: its linear part is −1.5 times the sympathetic effect. We replaced it with vagal effect × (1 + (sympathetic effect − mean)/HRi), whose bilinear coefficient is +1 in model units, and reran MUL on S3 only. MUL still fails P1 (ĉ = −3.8, right sign in 39%).
  - **Self-consistency check (diagnostic, added post hoc, `check.R recover`).** On 8 series simulated from each model itself:
    - TH recovers ω = 0.84 (truth 0.95);
    - MUL recovers c = 1.1 (truth 3);
    - KIN recovers the vagal asymmetry only partly (ln ratio 0.33, truth 2.0) and not the sympathetic one;
    - PRC recovers nothing (z1 = −0.01, truth 0.6; ΔLP ≈ 0). With OU drives of τ_p ≈ 4 s, x_p hardly changes within a beat, so a phase weighting of the vagal effect leaves no trace in RR. PRC's preference for z1 ≈ 0.97 on the neutral generator (ΔLP ≥ 2 in every rest record) therefore reflects something else there, most likely the generator's 0.3-s vagal delay.

    So the implementation is sound. The weak recoveries are identifiability limits.
  - **Guards.**
    - G1 passes for every model (the worst failure rate is 2%).
    - G2 fails for TH (held-out on M3's generator −0.0071 nats/beat) and BARO (sympathetic r 0.61 against M3's 0.65).
  - **Tier 1 conditions on simulation:**

    | | TH | PRC | KIN | MUL | BARO | SHOT |
    |---|---|---|---|---|---|---|
    | P1 detectable (ΔLP ≥ 2 / right sign) | 0.82 / 0.07 ✗ | 0.67 / 0.84 ✓ | 0.76 / 0.53 ✗ | 0.34 / 0.39 ✗ | 0.96 / — ✓ | 0.33 / — ✗ |
    | P2 specific (ΔLP ≥ 2 at rest, mechanism absent) | 1.00 ✗ | 1.00 ✗ | 1.00 ✗ | 0.35 ✗ | 1.00 ✗ | 0.05 ✓ |
    | P3 helps when present | ✗ | ✗ | ✓ | ✓ | ✓ | ✓ |
  - **States on the neutral generator (S1).**
    - PRC, KIN, MUL and MUL0 are indistinguishable from M3.
    - TH breaks the states in tilt and exercise (sympathetic r −0.15 and −0.49).
    - BARO's vagal readout collapses (r 0.19–0.63 against 0.94–0.99): with the observed RR as input, its loop acts as an autoregressive term and the latent states lose their meaning. It sends every sustained change to x_s (share 0.94–1.01).
    - SHOT sends every sustained change to the slow vagal tone:
      - x_s share 0.00–0.09, against truths of 0 to 0.99;
      - it removes the vagal-only leak but misses sympathetic-only changes (share 0.09 against 0.99), and its sympathetic r falls to 0.56 in tilt and exercise.
  - **Real data:**
    - **Held-out gain over M3 (Fantasia A / exercise, nats/beat [lower bound]):**
      - SHOT +0.031 [0.005] / +0.164 [0.105];
      - BARO +0.011 [0.002] / −0.006;
      - PRC +0.002 [0.0004] / −0.003;
      - MUL0 +0.005 [0.0005] / +0.006 [−0.020];
      - the rest are not distinguishable from 0.
    - **PPC calibration** (share within ±1.645 SD; Porta / Guzik / amplitude–level):
      - M3: 0.50 / 0.38 / 0.70;
      - best on Porta: KIN, 0.54;
      - best on Guzik: SHOT, 0.49, but it loses on amplitude–level (0.44).
      - No model improves one statistic by ≥ 0.10 without losing > 0.10 on another. The median real Porta index is 49, close to reversible at this scale.
    - **Reliability (ICC of the vagal / sympathetic readout):**
      - M3: 0.91 / 0.82;
      - PRC, KIN, MUL and MUL0: 0.90–0.91 / 0.69–0.76;
      - SHOT: 0.84 / 0.65;
      - BARO: 0.92 / 0.19;
      - TH: 0.19 / 0.54.
    - **Mechanism estimates (median):**
      - TH: ω = 1.00 in real records. The data prefer the vagal "period" channel in 88% of records, with a consistent sign in 85%. This is the clearest physiological signal here, but TH's states are unreliable.
      - KIN: vagal rise 0.44 s, fall 0.41 s; the sign is random (53%).
      - PRC: z1 = 0.12.
      - MUL: c = +0.56. Additive data give about −2.3, but the sign is only 58% consistent.
      - BARO: G_v = 0.021, G_s = 0.016.
      - SHOT: s_T = 0.41, τ_T = 134 s, V0 = 0.47 Hz.
  - **Grades (rule as written): no model reaches *promising*.**
    - TH and BARO fail the guards.
    - PRC fails specificity.
    - KIN, MUL and SHOT fail detectability on their own generators.
  - **Post hoc decision.** Under the rule, nothing goes to confirmation. We still run the confirmation real-data batteries (Fantasia E/F, exercise seed 22, Lancaster) for every model, as a descriptive analysis that cannot change any grade. Lancaster is the only independent pharmacological test, and SHOT's predictive gain is worth checking on fresh data. Simulations are not repeated.
- **2026-12-21/22, confirmation paused and resumed.** We paused the descriptive confirmation run at 19:38. Fantasia E/F is complete for every model; exercise seed 22 is complete for M3, TH, PRC, KIN, MUL and MUL0; BARO and SHOT on exercise and all of Lancaster are pending. Results are cached per model, so `PHYSOBS_CORES=5 Rscript experiments/physobs/real.R conf "" F,E,L` resumes where it stopped. Resumed on 2026-12-22 with 4 cores (`_out/real_conf2.log`).
- **2026-12-22, confirmation results (descriptive, post hoc; real data only).** Numbers are from `_out/real_conf2.log`. They cannot change any grade.
  - **Held-out gain over M3 (Fantasia E / exercise seed 22, nats/beat [lower bound]):**
    - SHOT +0.013 [0.003] / +0.147 [0.070]: the predictive gain replicates;
    - MUL +0.012 [0.004] / +0.048 [−0.030];
    - MUL0 +0.010 [0.004] / +0.016 [−0.051];
    - KIN +0.005 [−0.001] / +0.015 [0.0003];
    - PRC +0.002 [0.0006] / −0.001;
    - TH and BARO are not distinguishable from 0, or negative.
  - **PPC calibration** (Porta / Guzik / amplitude–level):
    - M3: 0.48 / 0.25 / 0.40;
    - TH: 0.60 / 0.55 / 0.60;
    - MUL: 0.52 / 0.28 / 0.75;
    - the others are close to M3.

    These rankings differ from development (there M3 was best on amplitude–level), so with 40 records and 10 simulations each, PPC differences of 0.1–0.2 are within noise.
  - **Reliability** (ICC vagal / sympathetic):
    - M3 0.90 / 0.80;
    - PRC, KIN, MUL0 0.89–0.90 / 0.79–0.80;
    - MUL 0.90 / 0.75;
    - SHOT 0.75 / 0.69;
    - BARO 0.96 / 0.61;
    - TH 0.24 / 0.73.
  - **Mechanism estimates** repeat development:
    - TH ω = 1.00 (ΔLP ≥ 2 in 91%, sign consistent in 84%);
    - KIN rise/fall times equal (0.46 / 0.44 s, sign 52%);
    - MUL c = +0.58 (sign 54%);
    - PRC z1 = 0.15;
    - SHOT s_T = 0.44, τ_T = 129 s.
  - **Lancaster (7 subjects, spontaneous breathing):**
    - atropine x_s share: M3 0.60; PRC, KIN, MUL, MUL0 and SHOT 0.52–0.64; BARO 0.98; TH −1.78 (wrong sign). No model reaches ≤ 0.25.
    - x_s falls with propranolol in 86% for every model except TH (71%).
    - Vagal specificity (the propranolol change smaller than the atropine change) holds in 100%, except BARO (67%).
  - **BARO's latent pressure** correlates with measured finger pressure at median r = 0.15 (14 saline segments). It is positive but weak, below our predicted 0.2.

## Results

| | Guards | P1 detectable | P2 specific | P3 helps | Real support (dev) | Held-out conf (F / E) | ICC v / s (conf; M3 0.90 / 0.80) | Atropine x_s share (M3 0.60) | Tier |
|---|---|---|---|---|---|---|---|---|---|
| TH | fail | fail (sign 7%) | fail | fail | ΔLP ≥ 2 in 88%, ω = 1 | n.s. | 0.24 / 0.73 | −1.78 | none |
| PRC | pass | pass* | fail | fail | Fantasia +0.002 | +0.002 / n.s. | 0.90 / 0.80 | 0.59 | none |
| KIN | pass | fail (sign 53%) | fail | pass | — | n.s. / +0.015 | 0.90 / 0.80 | 0.56 | none |
| MUL | pass | fail (sign 39%) | fail | pass | — | +0.012 / n.s. | 0.90 / 0.75 | 0.52 | none |
| BARO | fail | pass | fail | pass | Fantasia +0.011 | n.s. | 0.96 / 0.61 | 0.98 | none |
| SHOT | pass | fail (33%) | pass | pass | +0.031 / +0.164 | +0.013 / +0.147 | 0.75 / 0.69 | 0.60 | none |

\* PRC "detects" z1 ≈ 0.9 equally when the mechanism is absent, and recovers nothing on its own simulations; its P1 pass is not a real detection.

**Predictions.**
- **1 (TH weak on real data): wrong.** Real data choose ω = 1 almost always. But TH's states are unreliable and its held-out score is not better.
- **2 (PRC unidentified): right.** It is not identifiable even in principle with smooth drives.
- **3 (KIN best for realism, faster vagal withdrawal): wrong.** Rise and fall times are equal on real data, and its PPC is not better.
- **4 (MUL ≈ MUL0, c unidentified): right.** Both gain a little in Fantasia.
- **5 (BARO latent pressure r > 0.2, leak reduced): wrong.** The correlation is 0.15, and BARO sends every sustained change to x_s.
- **6 (SHOT largest gain, same false changes as M3V): right on the gain.** Its Lancaster atropine share equals M3's, not lower as predicted.
- **7 (at most promising or good for SHOT or KIN): wrong.** None reached promising.

## Verdict

**No physiologically motivated observation model is better than M3 by our pre-registered tiers; none reaches *promising*.** The descriptive confirmation agrees: no model moves the pharmacological split (atropine x_s share 0.52–0.64 against M3's 0.60), and the only replicated predictive gain is SHOT's, which comes from its variance modulation, not from its vagal-tone mechanism.

## What this does and does not show

**What it shows.**
- **M3's symmetric observation is not what limits the split.** Making the branches enter the beats differently (threshold vs slope, multiplicative interaction, phase dependence, asymmetric kinetics) leaves the pharmacological split where it was. With smooth autonomic drives these differences are second order in RR, and the fit cannot see them in 10 minutes.
- **More physiology can make the readouts worse.** A baroreflex loop driven by the observed RR acts as an autoregressive term and empties the latent states of meaning. A free threshold channel lets sustained changes jump between branches.
- **The robust lesson repeats** (`m3plus`, `asym`, here): real RR has a time-varying fluctuation amplitude, and modelling it improves prediction, mainly in exercise. That is a calibration improvement, not a better autonomic readout.
- **A physiological signal worth reporting.** Real records consistently prefer the vagal effect to add to the beat period rather than to the rate (ω = 1 in 84–91% of records). This agrees with the classic finding that heart period is linear in vagal stimulation frequency (Levy and Zieske). Simulations show ω is only weakly identifiable, so this preference may partly reflect how RR amplitude scales with RR level rather than the threshold mechanism itself.

**What it does not show.**
- **That these mechanisms are absent.** They may well act in the sinus node. The point is that 10 minutes of RR do not reveal them.
- **That a different implementation would fail.** A measured pressure input for the baroreflex, or vagal bursts on a beat-locked time scale, was not tested.
- **That PPC realism differs between models.** With 40 records and 10 simulations, the rankings changed between development and confirmation.

**For the paper.** This is reviewer material. It answers "would a more physiological observation model do better?" with pre-registered evidence that it would not, at least not from RR alone. The vagal period-channel preference could be one sentence in the Discussion if a reviewer raises the observation model.

## Reproducing it

```bash
Rscript experiments/physobs/check.R [fit|recover]          # implementation checks; one fit per model; self-consistency recovery
Rscript experiments/physobs/sim.R dev                       # S1, S2, S3; optional comma-separated model list
Rscript experiments/physobs/real.R dev                      # Fantasia A/B, exercise seed 21
Rscript experiments/physobs/real.R conf "" F,E,L            # descriptive confirmation: Fantasia E/F, exercise seed 22, Lancaster
```

Run with `PATH=/usr/bin:$PATH` and `CPLUS_INCLUDE_PATH=$(xcrun --show-sdk-path)/usr/include/c++/v1`; `PHYSOBS_CORES` sets the number of parallel workers (default 7).
