# Can the slow drive follow the sympathetic *level* without absorbing vagal changes?

> **Short answer (2026-12-08/09).** No variant passed all of our pre-registered criteria, and M3 stays. We tested 11 structural changes, then two post hoc ones, with development and fresh confirmation data.
> - **What we learned:** for every structure that uses RR alone, how a *sustained* change in heart rate is split between the vagal and sympathetic drives is set by the priors, not by the data. The split is nearly the same whether the true change was vagal or sympathetic.
> - **The closest variant (V2AT)** adds the respiratory-band amplitude of heart rate as a vagal gauge, with a gain fixed across recordings. It is the only one whose split follows the truth in every scenario, and it passes the blockade criterion at the limit. But it fails the leak criterion and, narrowly, the held-out guard. It was designed after seeing the blockade data, and its key assumption is contradicted by spontaneous fluctuations in real data (`experiments/closed_form`).
>
> We closed this line on 2026-12-08: V2AT is future work, not a change to the paper. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (M3, x_p, x_s, OU process, λ, τ_p, τ_s, the neutral and home generators, share, held-out score, nats/beat, ICC) are explained in [`experiments/README.md`](../README.md#glossary).

**How to read this file.** The design and criteria below were written before the first run. The Log records, in order, every result and every change made afterwards, each labelled as pre-registered or post hoc. The Results, Verdict and "What this does and does not show" sections give the final picture.

## Motivation

Two findings point to one root cause.

1. **`experiments/saipai`, neutral generator.** When only the vagal tone shifts and stays shifted, M3's x_s rises in 100% of records:
   - |r| of x_s with the vagal truth is 0.86;
   - x_p mean-reverts in about 4 s, so any shift lasting minutes is carried by the slow state.
2. **`experiments/blockade`.** Atropine removes 92–95% of RR power below 0.05 Hz, so slow fluctuations at rest are mostly vagal. The production partition gives the sympathetic branch 64–74% of that band, so M3's SD_s falls under atropine (d ≈ −2.4 in `experiments/saipai`).

**The common cause.** In M3 the only process with substantial low-frequency power is x_s. Its spectral density at f → 0 is 2σ²τ_s (about 300σ² s), against 2λσ²τ_p (about 8–20σ² s) for x_p. So sustained shifts and slow drifts are attributed to x_s whatever their origin.

**Goal.** A structure in which x_s follows sympathetic changes and does not absorb vagal ones, judged on:
- the neutral generator;
- continuous blockade sessions across the drug transitions (a new test of *level* attribution);
- guards that M3 already passes.

## Already tried (not repeated)

- Stochastic set-points of the sympathetic drive or of both drives (`m3plus/structure`).
- Latent regimes (`regimes`, `m4`).
- CIR vagal brake (`cir`).
- RSA amplitude coupled to vagal level (`m4/f`, stage 0).
- Rate-dependent noise.
- log-RR coordinate (`ou_logrr`).
- Constant-CV closure (`absolute`).
- Soft, feature, ordinal and adaptive anchors.
- Hierarchical and multi-window fits.

## Variants (`lib.R`, generic linear filter `gen_filter.cpp`)

**Common structure.** All variants keep M3's observation:
- 1 = ν0 Δ_k + ∫_beat (Σ c_i x_i) dt + jitter, with ν0 and σ² profiled by GLS;
- the production priors on τ_p, τ_s and the separation Beta;
- the production jitter prior;
- the production wavelet anchor λ;
- three starts.

**Readouts:**
- vagal readout = sum of the vagal states;
- sympathetic readout = the sympathetic output state.

| Code | States | New parameters and priors | Idea |
|---|---|---|---|
| M3 | x_p (OU, κ_p, variance λσ²), x_s (OU, κ_s, variance σ²) | none | reference |
| **V2** | x_pf (OU, κ_p, variance λσ²), **x_ps** (OU, κ_v, variance ρσ²), x_s (OU, κ_s, variance (1−ρ)σ²) | τ_v ~ logN(ln 30 s, 0.5), with τ_p < τ_v; ρ ~ Beta(8.5, 1.5), mean 0.85 | **Slow vagal component.** ρ = vagal share of the low band, set from the literature: atropine abolishes about 90% of VLF/LF power (Taylor et al. 1998; Pomeranz 1985), not from Lancaster. Sustained shifts then have a vagal home with comparable low-frequency density. |
| **E2** | x_p as M3; **x_s = output of a critically damped second-order cascade** z → x_s, both at rate 2κ_s (mean delay τ_s), variance σ² | none | **Sympathetic onset shape.** Zero initial slope and a lag, as in sympathetic transfer functions (Berger 1989; Saul 1991). An abrupt change cannot start in x_s. |
| **VSP** | x_p relaxes to a **vagal set-point m_p** (random walk, intensity qσ²); x_s OU | q ~ logN(ln(1/300) s⁻¹, 1.5) | **Vagal level.** Only the vagal set-point is stochastic. That variant (sympathetic-only and both-drive set-points were tried) was never tried. |
| **V2E2** | V2 with the E2 sympathetic kernel | as V2 | both |
| **VSPE2** | VSP with the E2 sympathetic kernel | as VSP | both |

**Computation.**
- Per-beat transition and process covariance by Van Loan's matrix exponential of the drift augmented with the within-beat integral. These are cached by beat length (10-µs key).
- MAP by Nelder–Mead from three starts, then BFGS polishing.
- M3 is refitted with the same code and starts, so that every variant shares the optimizer.

## Data and phases

**Development:**
- S1 (neutral generator of `experiments/saipai`, seeds "xslev-dev", 30 per scenario);
- S2 (`sim_regime`, M3 kinetics + oscillator, 20 per scenario);
- Lancaster continuous sessions;
- PRCP;
- Fantasia windows A/B;
- the exercise development sample of earlier experiments (seed 21, 60 recordings).

Post-hoc variants may be added after the development results; they are labelled.

**Confirmation** (frozen variants):
- S1 with seeds "xslev-conf", 40 per scenario;
- the 83 exercise recordings outside the seed-21/22/23 samples. These were used only by the regime experiments and never for these variants. No exercise recording is entirely unused.

Lancaster has only 7 subjects and cannot be split. It is used once, and any variant changed after seeing it is reported as such.

## Batteries and scores

**S1, neutral generator.** Scored as in `experiments/saipai`:
- tracking r with the effector truths (10-s bins, 100–600 s);
- step z;
- leakage in single-branch scenarios;
- false-change rates.

**L, Lancaster continuous sessions (new).** Each session's RR (day 1: saline → low-dose atropine → high-dose atropine → propranolol on top, i.e. double blockade; day 2: saline → propranolol) is fitted *as one record*.

- For each condition's spontaneous segment (first 20 s skipped), the mean vagal and sympathetic readouts are computed.
- Contrasts:
  - Δ = condition − saline of the same day;
  - for double blockade, also double − high-dose atropine.
- Net change Δnet = Δ(−vagal + sympathetic), in Hz of rate.
- Sympathetic share = Δ_s / Δnet.

| Contrast | Expected |
|---|---|
| high-dose atropine − saline | rate rises by vagal withdrawal: share ≤ 0.25 |
| propranolol − saline (day 2) | Δ_s < 0 |
| double − high-dose atropine | Δ_s < 0 |

The paced segments are reported as a replicate.

**S2, home generator.** Tracking r. This is a guard: a variant must not lose more than 0.05 against M3.

**Guards on real data:**
- **PRCP:** both expected signs per tilt, via `prcp_analyse_recording`.
- **Exercise:** both signs and vagal-first, via `exercise_define_events` / `exercise_rest_response` and t50.
- **Fantasia:** test–retest ICC of ln SD of the readouts, windows A/B.
- **Held-out forward score:** fit on the first 70% of beats, then the mean log predictive density of the last 30% with ν0 and σ² fixed from the head. Exercise development sample and Fantasia window A.

## Criteria (fixed before the first run)

A variant **succeeds** if it meets all of the following.

- **C1, leak.** In S1 vagal-only:
  - false sympathetic change (|z_sym| ≥ 1) in ≤ 50% of records (M3: 100% in `saipai`);
  - median |r(sympathetic readout, vagal truth)| ≤ 0.5 (M3: 0.86).
- **C2, no reverse leak, tracking kept:**
  - in S1 sympathetic-only: sympathetic rise detected (z ≥ 1) in ≥ 90%, false vagal change no more frequent than M3's + 10 pp;
  - in tilt and exercise: median r of both readouts ≥ M3's − 0.05.
- **C3, level attribution in blockade (L, spontaneous):**
  - atropine median share ≤ 0.25;
  - Δ_s < 0 in ≥ 5 of 7 subjects for propranolol alone;
  - Δ_s < 0 in ≥ 5 of the subjects with a double-blockade segment for double vs high-dose atropine.
- **C4, guards:**
  - S2 tracking ≥ M3 − 0.05;
  - PRCP both-sign share ≥ M3 − 0.1;
  - exercise both signs and vagal-first each ≥ 95%;
  - Fantasia ICC ≥ M3 − 0.05;
  - held-out mean gain over M3 with the bootstrap 95% lower bound > −0.002 nats/beat.

The criteria are judged on development, then on confirmation for frozen variants (C1, C2, C4 on fresh data; C3 cannot be refreshed).

## Predictions

1. **E2 alone** delays but does not stop the leak: x_p still cannot hold a shift. It fails C1.
2. **V2** roughly halves the leak. The low-frequency densities become comparable (ρσ² · 2 · 30 s against (1−ρ)σ² · 2 · 150 s, about 51 vs 45). Sustained shifts are split about evenly. It passes C1 marginally at best.
3. **VSP** fixes the vagal leak but creates the reverse leak: a random-walk set-point absorbs slow sympathetic ramps, as the sympathetic set-point absorbed 100% of the net change in `m3plus/structure`. It fails C2.
4. **V2E2 and VSPE2.** The onset shape helps only for abrupt changes. Blockade transitions are slow, so C3 depends on the low-frequency prior rather than on the shape.
5. **M3** attributes most of the atropine rise to x_s (share > 0.5). It fails C3.
6. **Overall expectation:** sustained attribution from RR alone is set by the prior ratio of low-frequency power. A variant may trade the vagal leak for a sympathetic one, but no variant meets every criterion.

## Files

- `gen_filter.cpp`: generic linear-Gaussian IPFM filter (Van Loan, cached).
- `lib.R`: variant definitions, priors, fitting, readouts, neutral generator.
- `check.R`: the filter reproduces the production M3 likelihood; Lyapunov and Erlang variances; Van Loan accuracy.
- `sim.R`: S1, S2 (`Rscript ... dev|conf`).
- `real.R`: L and the guards (`Rscript ... dev|conf`).
- `figs.R`: M3 against V2AF in five figures (prior spectra, simulated records, estimated vs true share, one Lancaster session, Lancaster shares per subject), written to `_out/figs/`.

Run from the repository root with the system compiler first on the PATH (`PATH=/usr/bin:$PATH`): Homebrew's clang does not compile against the SDK headers here. Outputs go in `_out/` (git-ignored).

## Log
- 2026-12-08, development:
  - **Implementation checks pass.** The generic filter reproduces the production M3 likelihood (difference < 1e-7), and the M3 refit matches the stored production MAP.
  - **Compiling.** Homebrew's clang fails against the SDK headers, so scripts run with `PATH=/usr/bin:$PATH`.
- **S1/S2 development results** (`_out/sim_dev.log`):
  - **C1 fails for every variant.** In vagal-only, false sympathetic change is 100%, |leak| 0.82–0.85.
  - **C2:** passes for M3 and E2. V2, VSP and the combinations fail: false vagal change in sympathetic-only rises from 77% to 97%, the reverse leak.
  - **C4a (S2):** only E2 passes.
  - **VSP:** q is pushed far above its prior (median 0.17 against 0.003) and τ_p falls to 1.5 s.
- **Post hoc, after S1 dev:**
  - **New metric.** The z / r leak metrics flag *any* sympathetic movement. The share of the sustained change attributed to x_s (Δx_s / Δnet) was added to `score_s` (columns d_vag, d_sym, d_tv, d_ts). The S1 dev runs must be redone to get it (delete `_out/sim_dev_*.rds`).
  - **New variants** (in `lib.R`, not yet run):
    - V2r50 and V2r95: V2 with ρ fixed, to map the trade-off;
    - **V2A**: V2 plus a second observation channel, the respiratory-band log amplitude of RR (10-s means, one value every 10 s), loading on the slow vagal state with β ~ logN(ln 3 per Hz, 1).

    Caveats on V2A: the prior centre comes from the Lancaster atropine amplitude ratio (`m4/f`), so L is not independent for V2A; and the S1 generator builds RSA ∝ vagal tone in by design.
  - `gen_filter.cpp` gained the optional second channel. It is untested: rerun `check.R` first.
- **Paused 2026-12-08** (the computer was going offline). Done: `L_M3.rds`, `T_M3.rds`. The real-data dev run was stopped during the Fantasia fits of M3.

  **To resume:**
  1. Rerun `check.R`.
  2. Delete `_out/sim_dev_*.rds` and rerun `sim.R dev` with the post-hoc variants: `M3,V2,E2,VSP,V2E2,VSPE2,V2r50,V2r95,V2A`.
  3. Run `real.R dev` for the same list (cached batteries are reused).
  4. Choose frozen variants.
  5. Run `sim.R conf` and `real.R conf`.
- **Resumed 2026-12-08.** `check.R` passes (including the second channel). Full dev run of 9 variants (`_out/sim_dev.log`, `_out/real_dev.log`):
  - **C1 fails for all.** False sympathetic change 100%, |leak| 0.80–0.85.
  - **The sustained split is set by the prior, not the data.** For every RR-only variant, the share attributed to x_s is almost the same in vagal-only and sympathetic-only (difference ≤ 0.06): M3 0.42 / 0.46, V2 0.08 / 0.09, V2r50 0.22 / 0.26, V2r95 0.02 / 0.03.
  - **C3 is passed only by V2, V2E2, VSPE2 and V2r95, and only because they send almost every sustained change to the vagal side.** The same variants give sympathetic-only a share of 0.03–0.13 (truth 0.99) and the exercise share falls from 0.54 to 0.01–0.20.
  - **V2A does not discriminate either** (0.07 / 0.12). Diagnosis on six records: the channel is informative (|r| with vagal truth 0.97, small noise). But β is free per record, so the fit shrinks β in sympathetic-only and lets the slow vagal state carry the shift. Also, RR-domain amplitude falls with sympathetic rate rises (RR amplitude ∝ rate amplitude × RR²).
- **Post hoc 2 (after the full dev run):**
  - **V2AR.** V2A with the amplitude taken on instantaneous heart rate.
  - **V2AF.** V2AR with β pinned (logN(ln 3, 0.3)): same centre as before, not tuned to the generator, whose implied value is about 60/G_v ≈ 1.9 per Hz. Also a weak ρ prior, Beta(2, 2).

  Dev results:
  - V2AF is the only variant whose split responds to the data (vagal-only 0.06, sympathetic-only 0.40), but it still under-attributes mixed changes (tilt 0.04, exercise 0.03; truth 0.30).
  - V2AF passes C2, C4a and C4 real.
  - V2AF fails C1 and narrowly fails C3 (atropine share 0.38 against 0.25; M3 0.60).
  - V2AR behaves like V2A.
  - **Every variant fails the double − atropine contrast in spirit.** With the vagal branch already blocked, the change should be entirely sympathetic (share ≈ 1), but all shares are 0.02–0.58 (M3 0.38). The signs of Δ_s are right in 6/6.
- **Frozen for confirmation:** M3 (reference), E2 (neutral shape, passes every guard), V2r50 (split fixed by the prior only, for comparison) and V2AF (the only data-driven split).
- **Confirmation 2026-12-08** (`_out/sim_conf.log`, `_out/real_conf.log`; S1 fresh seeds, 40 per scenario; 83 unused exercise recordings). It replicates dev:
  - C1 fails for all four variants.
  - C2 passes for M3, E2 and V2AF; it fails for V2r50.
  - Sustained x_s share, vagal-only / sympathetic-only / tilt / exercise (truth 0 / 1.00 / 0.34 / 0.31):

    | Variant | Vagal-only | Sympathetic-only | Tilt | Exercise |
    |---|---|---|---|---|
    | M3 | 0.33 | 0.42 | 0.30 | 0.25 |
    | E2 | 0.38 | 0.47 | 0.35 | 0.29 |
    | V2r50 | 0.17 | 0.22 | 0.15 | 0.13 |
    | V2AF | 0.04 | 0.37 | 0.05 | 0.03 |
  - Exercise guards: both signs and vagal-first 100% for all variants. Held-out lower bound > −0.002 except E2 (−0.006).

- **Post hoc 3, 2026-12-08: correcting mixed changes.**
  - **Diagnosis on six dev tilt records.** V2AF's fitted β was 3.5–5.6, so the channel allowed a slow vagal shift of only about 0.1 Hz, yet the vagal readout moved 0.2–0.37 Hz. The fast vagal state, which the channel does not constrain, carried the sustained residual in the filter while x_s, with small prior variance (1−ρ)σ², followed slowly.
  - **V2AT.** V2AF with the channel loading on the total vagal level: x_ps plus a 5-s low-pass m of the fast vagal state (augmented state).
  - **Smoke test on 15 dev records.**

    | Scenario | V2AT share | Truth |
    |---|---|---|
    | Tilt | 0.13–0.28 | 0.20–0.41 |
    | Sympathetic-only | about 0.60 | 1 |
    | Vagal-only | 0.04–0.15 | 0 |
    | Exercise | 0.08–0.14 | 0.20–0.32 |

    The fitted β was about 2.
  - **V2AT is frozen as is** before the full dev and confirmation runs.
  - **Dev results** (`_out/sim_dev3.log`, `_out/real_dev3.log`):
    - Sustained x_s share, vagal-only / sympathetic-only / tilt / exercise: 0.11 / 0.60 / 0.21 / 0.20 (truth 0 / 0.99 / 0.31 / 0.30). The median |error| is the smallest of all variants in every scenario.
    - C2 passes; C4a passes at the limit (−0.05); C1 fails (false sympathetic change 100%, |leak| 0.79).
    - Lancaster, spontaneous breathing:
      - atropine share 0.25, so C3 passes, at the limit;
      - double − atropine share 0.63 (M3 0.38), the best of all variants;
      - propranolol Δ_s < 0 in 6 of 7 subjects; double − atropine Δ_s < 0 in 6 of 6.
    - Paced breathing: atropine 0.33, double − atropine 0.45.
    - Guards:
      - exercise both signs 0.97, vagal-first 0.98;
      - PRCP 0.95 (M3 0.975);
      - Fantasia ICC 0.90 / 0.83 (M3 0.91 / 0.83);
      - held-out −0.001 nats/beat, lower bound −0.003: **C4 fails narrowly**.
  - **Confirmation** (`_out/sim_conf2.log`, `_out/real_conf2.log`):
    - Shares 0.11 / 0.56 / 0.25 / 0.22 (truth 0 / 1.00 / 0.34 / 0.31); median |error| 0.11 / 0.45 / 0.12 / 0.10, against M3's 0.33 / 0.60 / 0.14 / 0.11.
    - C2 passes; C1 fails.
    - Exercise: both signs and vagal-first 100%.
    - Held-out −0.002 nats/beat, lower bound −0.004: C4 fails narrowly again.

- **Post hoc 4, 2026-12-08: V2AT plus the respiratory oscillator.**
  - **V2ATO.** V2AT plus M3O's damped oscillator in the vagal pathway, with ω fixed at the wavelet peak (0.12–0.45 Hz) and ln α ~ N(ln 0.2, 0.6).
  - **Two smoke-test revisions** (13 dev S1 records + 7 Fantasia held-out):
    1. Driving the low-pass m by x_pf + z1 changed nothing. The channel was not the problem.
    2. With M3O's separate oscillator variance on top of the anchored λσ², σ² shrank 3–6×. x_s then lacked variance to follow sympathetic steps (sympathetic-only share 0.10–0.24), and the fast vagal state held the level. Fix: the anchor fixes the *total* fast-band variance, and the oscillator takes a fraction φ ~ Beta(1.5, 1.5).
  - **Smoke test of the final V2ATO:**
    - share: tilt 0.05–0.23, sympathetic-only 0.36–0.80, vagal-only 0.05–0.12, exercise 0.01–0.08;
    - Fantasia held-out vs M3: −0.001 to +0.180, mean +0.037 nats/beat (V2AT: mean +0.001).
    - α is pushed to about 0.01, a near-undamped oscillator, because the S1 generator's RSA is a constant-frequency sinusoid.
  - **V2ATO is frozen as is** before the full dev and confirmation runs.
  - **Stopped 2026-12-08**, during the dev simulations, before any full result. We decided that no variant would replace M3 in production and that further runs were not worth it. V2ATO rests on the smoke test only.

## Results

| | C1 leak | C2 | C3 blockade (atropine share; M3 0.60) | C4 guards | Split responds to the data |
|---|---|---|---|---|---|
| M3 | fail | pass | fail (0.60) | pass | no (0.33 vs 0.42) |
| E2 | fail | pass | fail (0.65) | fail in conf (held-out) | no |
| V2, V2E2, V2r95 | fail | fail | pass, everything sent to the vagal side | S2 fail | no (≈0.05 everywhere) |
| VSP, VSPE2 | fail | fail | fail or trivially pass | fail | no |
| V2r50 | fail | fail in conf | fail (0.30) | pass | no (0.17 vs 0.22) |
| V2A, V2AR | fail | fail / pass | fail (0.34 / 0.42) | fail | no |
| V2AF | fail | pass | fail narrowly (0.38) | pass | yes (0.04 vs 0.37), but mixed changes sent to the vagal side |
| **V2AT** | fail | pass | **pass at the limit (0.25)** | fail narrowly: held-out lower bound −0.004 (mean −0.002 nats/beat) | **yes, in every scenario (0.11 / 0.56 / 0.25 / 0.22; truth 0 / 1 / 0.34 / 0.31)** |

Double blockade − high-dose atropine (the vagal branch is already blocked, so the true share ≈ 1): every variant gives 0.02–0.58 except V2AT (0.63), with the sign of Δ_s right in 6/6.

## Verdict

**No variant succeeds by the pre-registered rule.** M3 stays in the paper.

- Prediction 6 holds for every RR-only structure: the split of sustained changes between the branches is set by the prior ratio of low-frequency power, not by the data.
- **Most promising: V2AT** (post hoc 3). It is a slow vagal state plus an RSA-amplitude channel on heart rate, with a pinned gain, loading on the total vagal level.
  - It is the only variant whose split follows the truth in every scenario, and it passes C2 and C3.
  - It fails C1 (any movement of x_s in vagal-only is flagged) and, narrowly, the held-out guard: it loses about 0.002 nats/beat of forward prediction against M3.
  - Under double blockade it gives x_s 0.63 of the fall (M3 0.38), still short of 1.
- **Caveats:**
  - V2AT was designed after seeing the development results, including Lancaster. Only S1 and exercise were refreshed in confirmation.
  - The gain prior centre comes from Lancaster.
  - The generator builds RSA ∝ vagal tone in by design.
  - So the blockade result is not independent, and the simulation gains are optimistic.
- V2AF, its predecessor, sent mixed changes to the vagal side, because the fast vagal state escaped the channel.

## What this does and does not show

**Why RR alone cannot do it.**
- A sustained change in mean rate has the same signature whichever branch causes it.
- Kinetics (E2), slow vagal states (V2) and vagal set-points (VSP) only change *which prior wins*.

**What can identify the vagal level.**
- Information beyond the mean, such as RSA amplitude, does carry it, but only when the gain from vagal level to amplitude is fixed across records.
- When the gain is free per record (V2A, V2AR), the fit decouples it and the prior wins again.

**Mixed changes.**
- In V2AF the amplitude fall was read as vagal, and the *fast* vagal state, which the channel did not constrain, absorbed the sympathetic residual in the filter.
- Loading the channel on the total vagal level (V2AT) closes that route. The vagal side can then hold only what the amplitude fall supports, and the rest goes to x_s.
- The remaining shortfall (sympathetic-only 0.56 against 1) comes from x_s's slow prior kinetics (τ_s ≈ 160 s), not from the vagal side.

**For the paper.**
- The finding supports the existing framing: M3's x_s is a slow, mostly sympathetic, low-frequency component, not a calibrated sympathetic level.
- V2AT is a candidate extension for future work, needing independent calibration of the gain and fresh blockade data. It is not a change for this paper.
- **Line closed 2026-12-08 (our decision).** No further M3 variants. The oscillator combination (V2ATO) was stopped after its smoke test: the predictive gain returned (+0.037 nats/beat in Fantasia), but the share in mixed changes fell below V2AT's.
- A reviewer question about level attribution under blockade can be answered with the share table and the double-blockade contrast.

## Reproducing it

```bash
Rscript experiments/xs_level/check.R          # filter checks
Rscript experiments/xs_level/sim.R dev        # or conf; optional comma-separated variant list
Rscript experiments/xs_level/real.R dev       # or conf
Rscript experiments/xs_level/figs.R           # M3 against V2AF and V2AT
```
