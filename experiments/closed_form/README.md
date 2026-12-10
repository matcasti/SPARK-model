# Can the vagal/sympathetic split be solved in closed form from one RR stream?

> **Short answer (2026-12-08/09).** No. The idea:
> - write heart rate as intrinsic rate − vagal effect + sympathetic effect;
> - read the vagal effect from the amplitude of the respiratory oscillation;
> - calibrate the gain between the two inside each recording, from a frequency band where the sympathetic branch is silent.
>
> It failed every pre-registered criterion. The reason is informative:
> - **Across conditions,** the respiratory amplitude does behave as a vagal gauge: atropine collapses it to about 0.1 of saline, and propranolol leaves it at about 1.
> - **Within a resting recording,** spontaneous slow rises in heart rate come with *larger*, not smaller, respiratory amplitude, in every band from 0.005 to 0.12 Hz. Breathing pattern dominates.
>
> So the gain cannot be calibrated from RR alone. A per-person calibration needs a known vagal manoeuvre or measured respiration (`experiments/resp_input`). Nothing in this folder changes the published model, pipeline or manuscript.

Terms are explained in [`experiments/README.md`](../README.md#glossary).

## Idea

Write heart rate (in Hz) below the respiratory band as **H(t) = IHR − V(t) + S(t)**, where:
- IHR is the intrinsic rate (constant: it only fixes the level of S);
- V is the vagal effect;
- S is the sympathetic effect.

If the respiratory modulation is multiplicative in vagal tone, HR = IHR − V(t)·[1 + a·r(t)] + S(t), its envelope is **E(t) = a·V(t)**. This gives two equations for V, S and the gain a.

**Estimating a without an external calibration.** The sympathetic transfer to the sinus node is low-pass, with a corner of about 0.015–0.03 Hz (Berger 1989; Saul 1991), so in an intermediate band B the fluctuations of H are vagal. The per-record gain k = 1/a then comes from the covariation of H and E in B:

  k = −Cov_B(H, E) / Var_B(E)   (OLS)

The rest is algebra: **V(t) = k·E(t)** and **S(t) = H(t) + V(t)** − constant.

**How this differs from `xs_level`.**
- V2A left the gain free and fitted it on the whole record, so the fit decoupled it to explain level steps.
- V2AT pinned it with a prior centred on Lancaster.
- Here the gain is identified in a band fixed in advance, where the sympathetic branch has little power, and before looking at level changes.

## Method (`lib.R`, `cf_decompose`)

1. Instantaneous rate 1/RR at the beat times, interpolated at 4 Hz.
2. **H:** zero-phase FFT low-pass at 0.12 Hz (mirror padding, cosine edges 0.01 Hz).
3. **E:** band-pass 0.15–0.40 Hz, analytic-signal envelope, then the same 0.12 Hz low-pass. E is in Hz of rate.
4. **Gain:** H and E band-passed to B, with 30 s trimmed at each end; k by OLS.
   - A record is *valid* if Cor_B(H, E) < 0.
   - Invalid records take the median k of the valid records of the same battery (fixed before running), and the share of invalid records is reported.
5. **Readouts at the beat times:** V(t) = k·E(t) (positive = more vagal) and S(t) = H(t) + V(t), minus its mean (positive = more sympathetic). These are in the conventions of `xs_level` (vagal readout positive = more vagal), so its scoring functions apply unchanged.

**Variants, all fixed before the first run:**

| Code | Gain estimator | Band B |
|---|---|---|
| **CF** (primary) | OLS | 0.05–0.12 Hz |
| CFr | reduced major axis, k = sd_B(H)/sd_B(E) when Cor_B < 0 (less attenuation from a noisy E) | 0.05–0.12 Hz |
| CFl | OLS | 0.03–0.08 Hz (more vagal power, more sympathetic leakage) |

## Batteries

Each battery is compared with M3 and V2AT on the identical records, using the cached `xs_level` outputs.

**Simulations:**
- **S1, neutral generator** (`xs_level` confirmation seeds "xslev conf", 40 per scenario): share of the sustained change attributed to S, its median |error|, tracking r, leak. *Optimistic*: this generator builds RSA ∝ vagal tone in by design, which is the assumption of the method.
- **S1, development seeds** ("xslev dev", 30 per scenario): replicate.
- **S2, M3's generator with an additive oscillator** (`xs_level` dev seeds, 20 per scenario). Here the RSA amplitude does *not* follow the vagal level: a stress test with the assumption false.

**Real data:**
- **Lancaster sessions as one record** (as `xs_level` L):
  - sympathetic share of the atropine − saline rate change;
  - sign of ΔS for propranolol − saline and for double blockade − atropine;
  - E itself across conditions: it should collapse under atropine and stay under propranolol.
- **PRCP tilts:** both expected signs (`prcp_analyse_recording`).
- **Exercise:** both signs, vagal-first, sympathetic share. Development sample (seed 21, 60 recordings) and the 83 confirmation recordings.
- **Fantasia windows A/B:** test–retest ICC of ln SD(V), ln SD(S); young vs older AUC.
- **Diagnostics per dataset:** valid share, median Cor_B, median k.

## Criteria (fixed before the first run)

CF **succeeds** if all of the following hold.

| Criterion | Requirement |
|---|---|
| D1, S1 attribution | median |share error| lower than M3's in ≥ 3 of the 4 non-rest scenarios, and vagal-only share ≤ 0.2, in both seed sets |
| D2, blockade | atropine share ≤ 0.25; propranolol ΔS < 0 in ≥ 5 of 7 subjects; double − atropine ΔS < 0 in ≥ 5 of 6 |
| D3, guards | PRCP both signs ≥ M3 − 0.1; exercise both signs and vagal-first ≥ 0.9 in both samples; Fantasia ICC of SD(V) ≥ 0.75 |
| D4, assumption holds in real data | valid share ≥ 80% in each real dataset |

S2 is reported, not scored: a failure there shows the method's dependence on the RSA–tone link.

## Files

- `lib.R`: `cf_decompose` (filters, envelope, gain), scoring helpers (reuses `experiments/xs_level/lib.R`).
- `sim.R`: S1 (conf, dev) and S2.
- `real.R`: Lancaster, PRCP, exercise, Fantasia, diagnostics.

Run from the repository root with `PATH=/usr/bin:$PATH Rscript experiments/closed_form/<script>.R`. Outputs go in `_out/` (git-ignored).

## Log
- 2026-12-08, single run (`_out/sim.log`, `_out/real.log`). One crash fix before any result: records with no gain and no fallback crashed the interpolation.
- **Post hoc diagnostic** `bands.R` (`_out/bands.log`), run after the results to see where the H–E coupling lives.

## Results

**S1, neutral generator.** CF gives S almost all of every sustained change: share 0.97–1.00 in every scenario (truth 0 / 1 / 0.34 / 0.31), conf and dev alike.
- The fitted gain is tiny: k = 0.24–0.25, against about 1/(a_r × filter gain) ≈ 5 in the generator.
- Cor_B is only −0.05 to −0.14, so OLS is attenuated by envelope noise. CFr (k ≈ 1.8–2.0) and CFl (k ≈ 0.7) are less attenuated but still give 0.79–0.99.
- In this generator the vagal fluctuations sit below 0.03 Hz, so band B carries little vagal signal.
- D1 fails for every CF variant; V2AT passes.

**S2 (RSA not tied to vagal level).** Vagal tracking r −0.07 to −0.16: the method has no vagal information when its assumption is false.

**Lancaster.**

| Contrast (spontaneous) | Expected | CF | CFr | CFl |
|---|---|---|---|---|
| Atropine share | ≤ 0.25 | 0.97 | 0.80 | 0.99 |
| Propranolol ΔS < 0 | ≥ 5/7 | 6/7 | 6/7 | 6/7 |
| Double − atropine ΔS < 0 | ≥ 5/6 | 6/6 | 6/6 | 6/6 |

D2 fails for all three variants. But the envelope itself behaves as a vagal gauge *across conditions*: E falls to 0.09–0.11 of saline under atropine and stays at 0.83–1.06 under propranolol.

**Guards.**
- PRCP both signs: 0.50 (M3 0.98).
- Exercise both signs: 0.68 / 0.73 (dev / conf); vagal-first 0.75–0.87.
- Fantasia ICC of SD(V): 0.61 (CF), 0.86 (CFr), 0.34 (CFl).
- D3 fails.

**Diagnostics.** The valid share (Cor_B < 0) in real data is only 14–51%, with median Cor_B *positive* (+0.02 to +0.22). D4 fails.

**Post hoc, by band.** Median Cor_B(H, E) / share of records negative:

| Set | 0.005–0.02 | 0.01–0.03 | 0.02–0.05 | 0.03–0.08 | 0.05–0.12 |
|---|---|---|---|---|---|
| S1 rest | −0.62 / 93% | −0.56 / 93% | −0.48 / 93% | −0.30 / 93% | −0.09 / 87% |
| S1 vagal-only | −0.79 / 100% | −0.66 / 100% | −0.41 / 100% | −0.19 / 80% | −0.04 / 60% |
| Fantasia | +0.05 / 40% | +0.09 / 42% | +0.14 / 32% | +0.06 / 35% | +0.06 / 35% |
| Lancaster saline | +0.23 / 24% | +0.22 / 28% | +0.36 / 21% | +0.31 / 31% | +0.14 / 31% |
| PRCP | +0.04 / 40% | +0.08 / 10% | +0.06 / 20% | +0.09 / 40% | +0.07 / 20% |

## Verdict

**Fails every criterion (D1–D4). Not adopted.**

## What this does and does not show

**The assumption fails where the method needs it.** In real resting data, spontaneous slow rises of heart rate come with *larger*, not smaller, respiratory amplitude, in every band from 0.005 to 0.12 Hz. A plausible reading is that spontaneous slow fluctuations are dominated by breathing pattern (deeper or slower breaths raise both RSA and mean rate) rather than by vagal tone modulating RSA. So the gain cannot be calibrated inside a record from spontaneous covariation; any band choice gives the wrong sign.

**The RSA–tone link does hold for large tonic changes.** Under atropine, E collapses to about 0.1 of saline; under propranolol it stays at about 1. The link exists across conditions, but not in spontaneous within-record fluctuations. This is why V2AT needed an external, pinned gain, and why V2A, with its gain free per record, decoupled it.

**Caution for V2AT.** V2AT assumes the negative coupling at every time scale. Real data contradict this for spontaneous fluctuations, which may explain V2AT's small held-out loss and limits its credibility outside large tonic changes.

**Closed-form identification of the split from one RR stream is not available.** A per-person gain would need a known vagal manoeuvre (deep breathing, paced breathing changes) or measured respiration. This answers the question that motivated the experiment.

## Reproducing it

```bash
Rscript experiments/closed_form/sim.R     # simulations (S1 conf/dev, S2)
Rscript experiments/closed_form/real.R    # Lancaster, PRCP, exercise, Fantasia
Rscript experiments/closed_form/bands.R   # post hoc band diagnostic
```
