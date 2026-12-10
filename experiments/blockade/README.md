# What pharmacological blockade says about the vagal/sympathetic split, and about M3's states

> **Short answer (2026-11-10).** We analysed the public Lancaster blockade data (7 volunteers given atropine, which blocks the vagal effect on the heart, and propranolol, which blocks the sympathetic one) in three steps.
>
> 1. **The production spectral partition is not what blockade shows at rest.** Atropine removes 92–99% of RR power at every frequency from 0.01 to 0.4 Hz. Our anchor's frequency rule gives the sympathetic branch 64–74% of the power below 0.07 Hz.
> 2. **But the anchor's order of magnitude is plausible.** Fitting the model's own spectrum to the blockade spectra gives a variance ratio λ_P of about 1.4–9 for the prior range of τ_s, and confirms τ_p of 3–4 s once the respiratory peak is modelled. The power below 0.05 Hz that our slow drive takes is mostly vagal at rest: the slow drive is "sympathetic-like" by time scale, not by what blockade removes.
> 3. **M3's states respond to the drugs as expected for the vagal drive.**
>    - The vagal-like amplitude falls to 0.16 of saline under atropine (6 of 6 subjects) and does not fall under propranolol.
>    - The sympathetic-like amplitude also falls under atropine (0.26).
>    - The slow drive does not follow muscle sympathetic nerve activity.
>
> **Where this went.**
> - Steps 1–2 remain exploratory.
> - Step 3 was moved into the pipeline on 2026-11-16 as step 15 (`analysis/datasets/15_blockade.R`). It is reported in the manuscript (Results 3.6, Figure 5), with predictions fixed before the run.
> - The production model did not change.

Terms (M3, λ_P, anchor, τ_p, τ_s, SD_p, SD_s, OU process) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we did this

Our spectral anchor splits the RR spectrum between the two drives with a fixed frequency rule: a logistic curve with its transition at 0.10 Hz and a 25% vagal floor at low frequencies. Blockade data are the only direct way to see how much of each frequency band each autonomic branch produces. We wanted to know three things:
- whether our rule agrees with blockade;
- whether a better rule exists;
- whether M3's reconstructed drives respond to the drugs as their labels imply.

## The data

- **Source:** the "Blocker data" of Lancaster University (doi 10.17635/lancaster/researchdata/280; CC BY-NC; 514.8 MB). It was downloaded by hand because the server blocks scripted downloads. It is not in git; `_data/` is ignored.
- **Subjects:** 7 healthy volunteers (6 men, 29 ± 2 years), 14 sessions.
- **Protocol:**
  - day 1: saline → low-dose atropine → high-dose atropine (0.04 mg/kg) → propranolol added (0.2 mg/kg; double blockade);
  - day 2: saline → propranolol alone.
- **Recording:** each condition has 5 min of spontaneous breathing and 5 min of breathing paced at 0.25 Hz.
- **Signals:** ECG at 500 Hz, blood pressure, CO₂ and the integrated muscle sympathetic nerve signal (MSNA). There is no respiratory belt.
- **Usable segments:** all 81 segments of 300 s.
  - Heart rate (spontaneous breathing): saline 47–87 bpm, high-dose atropine 93–117, double blockade 81–99, propranolol alone 44–71.
  - Gaps: subject 4 has no spontaneous segment under atropine or double blockade, and subject 2 has no low-dose atropine segment.
- **Ratios and noise floor:** ratios use the saline segment of the same day. Saline on day 2 over day 1 ranges 0.65–1.45 per frequency bin, which is the day-to-day noise floor.

**Preparation:**

| Step | File |
|---|---|
| Segment table (81 segments of 300 s) parsed from the free-text logs and checked by hand | `prep/protocol.py` → `_out/protocol.csv` |
| R peaks from the ECG, read directly from the zip (other signals never extracted) | `prep/ecg_to_rr.py` → `_out/rpeaks/` |
| Spectra per segment and bin (smoothed periodogram of heart rate or ln RR, 12 bins 0.01–0.40 Hz), double detections removed | `lib.R` |
| Pooled power ratios with bootstrap over subjects | `analysis.R` |
| Functional forms with leave-one-subject-out error | `forms.R` |
| The anchor λ_P implied on the 310 production recordings | `anchor.R` |
| The model's own spectrum fitted to the blockade spectra (Whittle likelihood) | `ou_fit.R` |
| M3 refitted with λ_P fixed (likelihood profile), figures | `extras/` |
| M3 states under the drugs; states against MSNA and maneuvers | `validation/` |

## Step 1. Which share of power does each branch produce?

R(f) = P(atropine) / P(saline) is the share of power at frequency f that survives vagal blockade, i.e. the non-vagal share. The table shows ln RR, spontaneous breathing, 6 subjects, pooled ratio of power with 95% bootstrap CI. Our production rule gives the sympathetic branch the weight 1 − L(f).

| f (Hz) | R(f), data | Double blockade / saline | Sympathetic residual (atropine − double) / saline, heart rate | Production sympathetic weight |
|---|---|---|---|---|
| 0.014 | 0.076 [0.046, 0.117] | 0.023 | 0.19 | 0.745 |
| 0.035 | 0.076 [0.023, 0.138] | 0.037 | 0.17 | 0.734 |
| 0.049 | 0.047 [0.017, 0.093] | 0.026 | 0.10 | 0.715 |
| 0.069 | 0.011 [0.004, 0.023] | 0.010 | 0.017 | 0.644 |
| 0.089 | 0.002 [0.001, 0.005] | 0.003 | 0.002 | 0.488 |
| 0.112 | 0.001 [0.000, 0.002] | 0.001 | 0.000 | 0.250 |
| 0.224 | 0.002 [0.001, 0.004] | 0.004 | −0.007 | 0.001 |
| 0.274 | 0.008 [0.004, 0.017] | 0.007 | 0.006 | 0.000 |

- **Vagal share:** 0.92–0.95 at 0.014–0.035 Hz, about 0.95 at 0.05 Hz, and 0.99 from 0.07 Hz up.
- **Sympathetic share** left under vagal blockade: 0.10–0.19 below 0.05 Hz, and zero above 0.09 Hz.
- **Our rule:** it places the transition at 0.10 Hz and gives the sympathetic branch 0.64–0.74 of the power between 0.01 and 0.07 Hz, 10–60 times what blockade leaves.
- **Atropine leaves little:** 0.1–8% of the power by bin when given alone, and 0.1–4% with propranolol on top.
- **Propranolol alone does not remove power.** It raises it (ratio to saline 1.8–2.6 at 0.09–0.17 Hz, ln RR), so the two effects are not additive.
- **Low-dose atropine** is not a partial version of the high dose (subject 1: heart rate falls, and power at 0.11–0.14 Hz rises 24–30-fold). We excluded it from the shares.

**Functional forms** (log of the power ratio; RMSE in ln units, where 1 means a factor 2.7):

| Form | Parameters | Leave-one-subject-out RMSE, four settings (ln RR / heart rate, spontaneous / paced 0.25 Hz) |
|---|---|---|
| Production logistic (fixed) | 0 | 3.4–3.9 / 2.7–3.2 |
| Constant | 1 | 2.1–2.3 |
| **Free logistic in ln f** | 4 | **1.3–1.8** |
| Lorentzian + floor, R = i + a / (1 + (f/f_c)²) | 3 | 1.4–1.9 |
| Power law + floor | 3 | 1.4–1.9 |

- **Free logistic** (ln RR, spontaneous): R falls from 0.043 at low f to 0.0015 at high f, with its centre at 0.057 Hz and a steepness of 10 per ln f.
  - Across the four settings the centre is 0.052–0.057 Hz, the steepness 8–10, R_high 0.0015–0.005 and R_low 0.04–0.26.
  - R_low depends on units: in heart rate, the atropine tachycardia inflates the ratio, while ln RR is scale-free.
- **Lorentzian + floor:** corner 0.007–0.011 Hz (τ about 15–22 s), floor 0.001–0.004.
- **Separating the forms:** with 6–7 subjects the three free forms cannot be told apart. The production logistic and the constant are clearly worse. None reproduces the small residual peak at the respiratory frequency (0.22–0.35 Hz, R about 0.005–0.02).

**What blockade-derived weights would do to the anchor** (`anchor.R`; figure `_out/blockade_shares.png`). Our bin version of the production rule reproduces the stored λ_P (Spearman 0.94, median ratio 0.99 on 310 recordings). Using the blockade-derived weights instead, λ = Σ(1 − R)P / ΣRP:

| | Production | Free logistic | Lorentzian + floor |
|---|---|---|---|
| Lancaster saline spectra (6 subjects), median | 3.9 | 289 | 337 |
| Fantasia (40), median | 2.1 | 129 | 247 |
| PRCP (10) | 1.7 | 113 | 229 |
| Exercise (260) | 1.4 | 84 | 203 |

- **The ranking is kept:** the rank order of the recordings agrees with the production anchor (Spearman 0.85–0.92), but the level is 60–140 times higher.
- **The likelihood rejects it.** Refitting M3 with λ_P fixed at 30–300 (60 recordings, `extras/profile_lambda.R`):
  - lowers the profiled log-likelihood in PRCP (median −24 to −26) and in exercise (−1.3 to −1.6; 10th percentile −20);
  - is neutral in Fantasia (+0.7);
  - moves τ_p up (exercise 17 s at λ = 3 → 24 s at 300; PRCP 8 → 12 s).

  The production recordings do not support a λ_P of the order of 100.

**Why the two disagree.** A share of in-band power is not a ratio of variances V_p / V_s. The anchor equates the two, but a slow process puts most of its variance *below* the band. So a very high vagal share in the band does not imply a variance ratio of the same size.

## Step 2. The model's own spectrum fitted to the blockade spectra (`ou_fit.R`)

- **What we fitted:** the spectrum the model implies, per subject, three conditions together, by Whittle likelihood on the ln RR periodogram (0.011–0.5 Hz). Each OU drive has the spectrum S(f) = 4Vτ / (1 + (2πfτ)²).
  - saline = vagal OU (τ_p, V_p) + slow OU (τ_s, V_s) + respiratory peak + floor;
  - atropine = slow OU + floor;
  - double blockade = floor only.
- **Assumption:** the slow component is unchanged by atropine. Left free, that scale factor ran into its bounds, so it is not identified.
- **Recovery check:** on spectra drawn from the model (20 simulated subjects; median [10th, 90th percentile] of estimate / truth):
  - τ_p 0.88 [0.64, 1.25];
  - V_p 0.92 [0.76, 1.09];
  - V_s 1.00 [0.90, 1.25];
  - respiratory variance 0.95 [0.82, 1.21].

**τ_s is not identified.** Five-minute segments reach only 0.011 Hz, where a slow OU is a tail proportional to V_s / τ_s. The likelihood is flat in τ_s (median change ≤ 0.5 log-likelihood units from 20 to 300 s). So V_s grows with τ_s, and we report λ_P = V_p / V_s as a function of it:

| τ_s fixed (s) | λ_P, vagal OU only, paced / spontaneous | λ_P, counting the respiratory peak as vagal, paced / spontaneous |
|---|---|---|
| 20 | 20 / 44 | 28 / 68 |
| 50 | 8.3 / 18 | 12 / 29 |
| 100 | 4.2 / 8.9 | 5.8 / 14 |
| 200 | 2.1 / 4.4 | 2.9 / 7.3 |
| 300 | 1.4 / 3.0 | 1.9 / 4.8 |

These are medians over 7 (paced) and 6 (spontaneous) subjects. The spread between subjects is wide: spontaneous, at τ_s = 100 s, λ_P ranges 2.0–99, with a 10th–90th percentile of 2–61.

- **τ_p is supported by blockade.**
  - With the respiratory peak modelled: 3.2 s [1.8, 5.2] (paced) and 4.3 s [2.3, 23] (spontaneous; one subject at the bound), inside our prior of 3–6 s.
  - Without the peak, the fit puts τ_p at 1.7 s [1.2, 2.1], and the log-likelihood is worse by 37–77 units for 3 more parameters.
  - Production M3 on our recordings gives a median τ_p of about 14 s. That is not what the blockade spectra show, and points to the unmodelled respiratory peak.
- **The production anchor's order of magnitude is plausible; 100 is not.** For our τ_s prior (100–300 s), the structural λ_P is 1.4–9 (vagal OU only; 1.9–14 counting respiration). Our production median (1.4–2.1) sits at the low end, which corresponds to τ_s of 200–300 s. The band-share value of about 100 is an artefact of comparing in-band energies.
- **The fit is not perfect** (`_out/ou_fit_spectra.png`). The observed saline spectrum has a trough at 0.03–0.08 Hz that the sum of one vagal and one slow OU over-predicts, by about 2–5-fold in the pooled plot (part of it is the known bias of averaging log periodogram values). Atropine removes most power below 0.05 Hz (R = 0.05–0.08), so at rest the slow part of the spectrum belongs to the vagal pathway.

## Step 3. Do M3's states respond to the drugs and follow the nerve signal? (`validation/`)

### A. Response to the drugs (`validation/m3_blockade.R`)

- **Model:** production M3, with its own anchor and the production priors, fitted to every 5-min segment.
- **Amplitudes:** SD_p = √(λ_P σ²) and SD_s = √σ², in Hz.
- **Ratios:** to saline of the same day; geometric mean over subjects [95% bootstrap CI].
- **Predictions:** written in the script header before the run.

| Condition (spontaneous breathing) | n | SD_p / saline | SD_s / saline | Heart rate change |
|---|---|---|---|---|
| atropine, low dose | 5 | 0.82 [0.51, 1.33] | 0.88 [0.62, 1.26] | −4 bpm |
| **atropine, high dose** | 6 | **0.16 [0.11, 0.20]** | 0.26 [0.16, 0.40] | +47 bpm |
| double blockade | 6 | 0.10 [0.07, 0.16] | 0.13 [0.08, 0.23] | +31 bpm |
| propranolol alone | 7 | 1.42 [0.95, 2.06] | 1.52 [0.94, 2.46] | −2 bpm |

Paced breathing (0.25 Hz, 7 subjects), SD_p / SD_s ratios:
- atropine 0.18 [0.13, 0.23] / 0.36 [0.29, 0.45];
- double blockade 0.14 [0.10, 0.21] / 0.18 [0.12, 0.26];
- propranolol 0.51 [0.12, 1.14] / 0.51 [0.11, 1.33].

**Predictions:**
- **P1 (confirmed):** high-dose atropine lowers SD_p below 0.3 of saline, in 6 of 6 subjects.
- **P3 (confirmed):** propranolol alone does not lower SD_p (ratio ≥ 0.8 in 6 of 7).
- **P4 (confirmed):** double blockade leaves both SDs below 0.5, in 6 of 6.
- **P2 (not confirmed):** we expected SD_s to be preserved under atropine. It fell to 0.11–0.57 of saline, by more than 3-fold in 3 of 6 subjects.
  - Why: M3's SD_s is the global scale, divided between the drives by the anchor, and the anchor re-estimates the split from whatever spectrum remains (median λ_P 4.2 → 1.0).
  - So the sympathetic-like amplitude is not independent of the vagal one.

Also: M3 parameters from saline to high-dose atropine (median): τ_p 2.6 → 6.5 s, τ_s 169 → 147 s.

### B. States against the nerve signal and breathing maneuvers (`validation/maneuvers.R`)

- **Sessions:** 14 (7 subjects × 2 days), saline period.
- **Model:** M3 fitted to the RR of the whole period: baseline, paced breathing, hyperventilation and breath-hold.
- **Comparison:** filtered x_p and x_s against 10-s means of MSNA, all as z-scores against the spontaneous baseline of the session.
- **Expectations:** written before the run.

| Change from baseline (median [min, max], z) | MSNA | x_s | x_p | Heart rate |
|---|---|---|---|---|
| breath-hold, second half | 2.35 [−10.7, 23.9], up in **11/14** | −1.33 [−15.7, 1.4], up in **3/14** | 0.08, up in 9/14 | −0.17, up in 6/14 |
| hyperventilation | 3.97, up in 9/14 | 10.35, up in **14/14** | −3.21, up in 1/14 | 5.14, up in 14/14 |

- **H1 (confirmed):** MSNA rises in the second half of the breath-hold, in 11 of 14 sessions.
- **H2 (not confirmed):** x_s rises in only 3 of 14.
- **H3 (not confirmed):** across sessions the change in MSNA correlates with the change in x_s at Spearman −0.17 (x_p −0.13, heart rate 0.01). Lagged correlations over the whole period (±40 s): x_s 0.05, x_p −0.07, heart rate 0.10.
- **Hyperventilation:** x_s rises in every session together with heart rate, and x_p falls. The slow drive behaves as an acceleratory component of heart rate. It does not follow the muscle sympathetic nerve signal here: during the breath-hold the heart slows while MSNA rises.

## What this does and does not show

- **It shows** that our anchor's frequency rule is not the partition blockade reveals at rest. Even so, its order of magnitude for the variance ratio is plausible, and the blockade-share value (about 100) is not.
- **It shows** that the vagal-like drive is pharmacologically specific: it falls with atropine and not with propranolol.
- **It shows two limits of the sympathetic-like drive:**
  - its amplitude is tied to the vagal one through the anchor;
  - at rest its slow power is mostly vagal.

  So "sympathetic-like" is a label for a slow, acceleratory component, not a measure of sympathetic outflow. The manuscript says this.
- **It does not give** a defensible new default:
  - there are 6–7 young, mostly male, supine subjects at a single dose;
  - there is no respiration belt, and the effects are not additive;
  - 5-min segments cannot resolve τ_s;
  - MSNA is a muscle, not a cardiac, sympathetic signal.

  A default would need more subjects (the other blockade datasets are available only on request) and longer records. Any default shipped in the app would also need the CC BY-NC licence checked.
- **Other caveats:**
  - one simple R-peak detector (subject 5, day 2 had 73 RR intervals below 0.3 s, cleaned as double detections);
  - 300-s spectra (lowest bin 0.01–0.02 Hz);
  - an integrated neurogram of unknown quality (subject 4, day 1 has a very low signal);
  - long breath-holds (110–380 s) after hyperventilation, which are strong, non-physiological perturbations;
  - maneuver times parsed from free-text logs and reviewed by hand (one breath-hold end corrected).

## Reproducing it

```bash
python3 experiments/blockade/prep/protocol.py        # segment table
python3 experiments/blockade/prep/ecg_to_rr.py       # R peaks
Rscript experiments/blockade/analysis.R              # power ratios
Rscript experiments/blockade/forms.R                 # functional forms
Rscript experiments/blockade/anchor.R                # implied anchors
Rscript experiments/blockade/ou_fit.R                # model spectrum
Rscript experiments/blockade/validation/m3_blockade.R
Rscript experiments/blockade/validation/maneuvers.R
```

The pipeline version of step 3 is `analysis/datasets/15_blockade.R`. Its data are prepared by `tools/prep/blockade.R`.
