# M4f: could the respiratory amplitude tell vagal from sympathetic steps? (design and a preliminary check)

> **Short answer (2026-11-17).** We designed a model in which the amplitude of the respiratory oscillation in heart rate depends on the vagal level, and checked the key assumption before building it.
> - **Under drugs, the assumption holds:** atropine collapses the respiratory amplitude to about 0.1 of saline, and propranolol leaves it unchanged.
> - **In real exercise steps, it fails:** the amplitude barely changes (median ratio 0.79–0.89) while heart rate rises by 16–37 bpm.
>
> Built on these data, the model would assign almost every exercise step to the sympathetic drive because of its assumption, not because of the data. We did not implement it, and recommended stopping the M4 line. The same idea was later tested in other forms in `experiments/xs_level`, `experiments/closed_form` and `experiments/resp_input`. Nothing in this folder changes the published model, pipeline or manuscript.

Terms are explained in [`experiments/README.md`](../../README.md#glossary). The M4 line is introduced in [`../README.md`](../README.md).

## Why

M4e confirmed a structural limit. From RR alone, how a heart-rate step splits between the vagal and the sympathetic drive is not identified (exercise vagal state; about 5% catastrophic fits).

A second observable could separate the two drives. Vagal withdrawal should shrink the respiratory oscillation of heart rate, while a sympathetic change should not. If that holds:
- a step with a falling respiratory amplitude is vagal;
- a step with an unchanged amplitude is sympathetic.

## The model we designed (not implemented)

M4f starts from the M4e component RB (two-regime HMM with the respiratory oscillator). Heart rate is ν0 − x_p + x_s − z1, where z1 is the oscillator, so a lower vagal level μ_p means a faster rate.

- **Coupling (primary).** The oscillator's stationary variance depends on the regime through the vagal shift: lo(s) = lo0 · exp(2γ · (μ_p(s) − μ_p(0))), with γ ≥ 0. The respiratory amplitude ratio between regimes is then exp(γ Δμ_p). There is no coupling to μ_s.
- **Frequency.** Each regime gets its own oscillator frequency, because respiration changes with exercise.
- **Calibrating γ.**
  - γ cannot be estimated freely per recording: it is confounded with the very split it should resolve.
  - It would come from the Lancaster blockade segments (already used in M4e's confirmation, so here they serve as calibration data), with a prior γ ~ N(γ̂, 1) truncated at 0.
- **Continuous variant (secondary).** The oscillator noise is scaled by exp(2γ x̂_p), using the predicted vagal state. This is an approximate plug-in filter, kept only if the primary model passes.

**Planned simulator and data.**
- The simulator would gain a coupling option, lo(t) = lo0 · exp(2γ_true · m_p(t)), with γ_true ∈ {0, 1.5, 3}.
  - At γ_true = 0 (the current simulator) M4f is misspecified, and it must not lose to M3 or M4e.
  - A gain at γ_true > 0 is expected by construction, so on its own it would not be evidence.
- Fresh data were reserved:

| | Development | Confirmation |
|---|---|---|
| Simulation seeds | "m4f-dev" | "m4f-conf" |
| Exercise | the M4e development sample (seed 21) | 60 of the 143 never-used recordings (seed 23) |
| Fantasia windows | A, B | E (4800–5400 s), F (5400–6000 s); every recording ≥ 6233 s |
| Blockade | calibration only (no test) | — |

**Rules.**
- S1', S2, S3, R1–R4 and R4' (now pre-registered), applied to γ_true = 0 and γ_true = 3 separately.
- B' becomes descriptive.
- Real exercise has no ground truth, so the inferred vagal share of the heart-rate rise would be reported, not scored.

## Stage 0: does the identifying assumption hold in the data?

We ran this check before any implementation, on development data only.
- **Signal:** the respiratory-band envelope of instantaneous heart rate in Hz (FFT band-pass and Hilbert transform, 20-s detrend).
- **Caveat:** the pass/fail threshold (the gate below) is post hoc. We defined it after seeing the blockade numbers and the first exercise numbers.

**Blockade.** Amplitude ratio and rate change against saline of the same day:

| Condition | Amplitude ratio (spontaneous / paced) | Δrate (Hz) | n (spontaneous / paced) |
|---|---|---|---|
| Atropine high | 0.10 / 0.09 | +0.77 | 6 / 7 |
| Double | 0.10 / 0.13 | +0.47 to +0.52 | 6 / 7 |
| Propranolol | 0.97 / 1.02 | −0.06 | 7 / 7 |
| Atropine low | 0.70 / 0.74 | about 0 | 5 / 5 |

- **With the vagal effect removed** (high atropine, double blockade), the amplitude collapses. **With the sympathetic effect removed** (propranolol), it is unchanged.
- **Low-dose atropine** lowers the amplitude by about 30% with no change in rate, which a coupling to level alone cannot produce.
- **Implied γ̂ ≈ −ln(0.095) / 0.77 ≈ 3.1 Hz⁻¹.** This assumes the whole atropine shift is vagal and that the relation is log-linear up to full blockade.

**Step-test exercise** (M4e development sample, 60 recordings; resting heart rate 67 bpm):

| Window | ΔHR | Amplitude ratio, median [IQR] (0.15–0.5 Hz) | Amplitude ratio, median (0.15–0.8 Hz) | Share < 0.5 |
|---|---|---|---|---|
| Early (10–40 s) | +16 bpm | 0.90 [0.69–1.36] | 0.96 | 0.12–0.15 |
| End (last 30 s) | +37 bpm | 0.79 [0.55–1.25] | 0.89 | 0.15–0.20 |

- **The amplitude does not track the heart-rate change** (Spearman ρ between −0.07 and 0.09).
- **The respiratory peak moves** from 0.22 to 0.17 Hz early in exercise, and returns to 0.23–0.25 Hz at the end.

**Reading.**
- **The assumption holds under pharmacology and fails in the step test.**
- **With γ̂ ≈ 3,** the end-of-exercise ratios imply a vagal shift of 0.04–0.08 Hz: 6–13% of the heart-rate rise. That compares with about 40% in the simulator's exercise profile, and with the usual physiological reading of a rise from 67 to 104 bpm.
- **So M4f would push real exercise steps onto the sympathetic drive.** Without a ground truth we cannot tell the two explanations apart:
  - larger tidal volume or mechanical (non-vagal) respiratory modulation during stepping;
  - a genuinely small vagal share.
- **In simulation,** M4f would win only when the truth is built with the coupling, which is circular.

**Gate G0 (post hoc): not met.** G0 required a median end-of-exercise ratio ≤ 0.6, about what γ̂ = 3 predicts for the simulator's typical vagal share (exp(−3 × 0.24) ≈ 0.49). The observed values were 0.79–0.89.

## Options we considered

1. **Stop the M4 line here and keep M3.** This was our recommendation, and the decision taken on 2026-11-17. M4, M4e and M4f together document why: no candidate beats M3 on parameters and states at the same time, and the vagal/sympathetic split needs information the RR does not carry.
2. **Build M4f as a drug or posture model, not as a replacement for M3,** scoped to conditions where the coupling is supported. There are no fresh public blockade data (the 7 Lancaster subjects are all used).
3. **Build M4f anyway and report its exercise split as a finding.** This would be exploratory and could not be confirmed.

**What happened next.**
- `experiments/xs_level` added the respiratory amplitude as a second observation channel inside the filter (variants V2A, V2AF, V2AT).
- `experiments/closed_form` tested a closed-form version.
- `experiments/resp_input` used measured respiration instead of the amplitude.

## Reproducing it

```bash
Rscript experiments/m4/f/stage0.R    # about 1 min, writes no outputs
```
