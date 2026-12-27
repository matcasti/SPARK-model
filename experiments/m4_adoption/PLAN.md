# Plan: M4 in production during the revision

The evidence is in [`README.md`](README.md). `main` is unchanged. The engine part (section 1) is done on the branch `m4-port`.

## Rule for the timing

`main` keeps reproducing the submitted version until the reviews arrive. The port is developed on its own branch and is merged only when we answer the reviewers. Releases `v1.0.0` and `v1.1.1` do not move; the revision gets a new one.

## Decisions for the authors

| | Question | Recommendation | Why |
|---|---|---|---|
| **D1** | Does M4 replace M3, or go next to it? | Replace it if the reviews ask for a major revision or question the residual structure, respiration or τ_p. Otherwise, a supplementary comparison | Replacing it changes the model, most numbers and several figures of a paper under review. A reviewer who did not ask for it can object |
| **D2** | How is the correction of the predictions reported? | As a separate layer, with the diagnostics **with and without** it | It changes neither the states nor τ. Without it, 27% of recordings pass Kolmogorov–Smirnov, not 68% |
| **D3** | What is the vagal-like state? | Fast drive + oscillator, giving the variance of each | It keeps the meaning of the state. The two parts can be shown apart |
| **D4** | What do we say about how M4 was chosen? | That it was selected among candidates, using 120 of the 263 exercise recordings, and confirmed on the rest and on PRCP and Fantasia | It is what happened |

## 1. Engine

Done on `m4-port` (2026-12-26). `cfg$model` in `config.R` chooses the reported model, and it is M3 unless changed.

- [x] **Tests first:** `tests/suites/test_m4.R`, 55 checks. They include values recorded from the experimental code before it was ported (`tests/fixtures/golden_m4.rds`).
- [x] **Nothing from `experiments/`:** `engine/m4_engine.R` (reference in R), `engine/m4_filter.cpp` (compiled port, needs `RcppEigen`) and `R/model/m4.R` (the fit).
- [x] **What was missing:** the phases, the convergence of the optimizer and the uncertainty of ν0. The last one widens the posterior SD of x_s by about 30% in Fantasia, 12% in exercise and 4% in PRCP (medians).
- [x] **Anchor:** `biwavelet`, as in M3.
- [x] **M3 does not change:** steps 01, 05, 06, 09, 10 and 15 give the submitted results (tolerance 1e-8), and `engine.md5` is the same.
- [x] **M4 equals `shadow.R`:** the oscillator opens in the same recordings of the 313, the time constants differ by at most 0.5% and the states by at most 0.005 SD. The criteria table is the same, except for propranolol with paced breathing (0.24 instead of 0.35), which comes from the degenerate fit described at the end.

To know when using it:

- With the oscillator open, an artifact takes longer to fade than in M3. In one simulated recording with a doubled RR interval, 0.14 SD were left in x_s after 30 beats, against 0.01.
- One recording of 313 (exercise, 164) is reported as not converged. Its objective is within 0.0002 of the best one found by a second search.

## 2. Pipeline

The fits of the reported model go through `reported_spec()`, which reads `cfg$model`. Steps 02, 03, 04 and 13 are still written for M0–M3.

| Step | Work |
|---|---|
| 01, 05, 06, 09, 10 | None beyond the engine: they already run with M4 (`shadow.R`) |
| 15 blockade | Done: λ_P comes from the fit, not from the anchor |
| 03 identifiability | Add M4 as a fifth specification; surfaces and curvature |
| 02, 11 recovery and calibration | Fit M4; add simulations with respiration. Coverage of the intervals is not known to improve |
| 04 sensitivity | Add the priors of the oscillator and the threshold of its gate |
| 13 boundary, 14 pooling | Fit M4 |
| 16 state descriptors | The simulated paths assume two drives; add the oscillator |
| 17 figures | Labels, a panel with the oscillator |

## 3. Text

| Where | Now (M3) | With M4 |
|---|---|---|
| Abstract | atropine 0.16 of saline, propranolol 1.42 | 0.16 and 1.08 |
| Abstract | recovery 42 s and 341 s | 48 s and 351 s |
| Abstract | collapse in 4% of fits, one solution | 6%, one solution |
| Abstract | median R² of the latent summaries from HRV 0.42 | lower; about 0.28 (0.41 for M3 with the same calculation) |
| Results | Kolmogorov–Smirnov 22% | 27% without the correction, 68% with it |
| Results 3.4 | ICC of τ_p 0.88 | 0.73 |
| Results | τ_p 7.1 / 3.9 / 16.8 s (PRCP, Fantasia, exercise) | 9.2 / 4.7 / 19.3 s |
| Methods | four nested specifications | a fifth one, the oscillator and its gate, and the correction |
| Discussion | the residual structure "plausibly reflects" respiration | tested: the oscillator removes part of it at rest, little of it in exercise |
| Limitations | no respiratory component | an oscillator inferred from RR, not measured respiration |

The generated text names M3 in `R/report/manuscript_text.R`, `extended_text.R`, `figures.R` and `symbols.R`; the rest is in the two `.qmd` files.

## 4. Before merging

- [ ] The eight criteria and C7 of `README.md` still hold with the production code, and its numbers equal those of `shadow.R`.
- [ ] `make test`, then the whole pipeline, documents and submission files.
- [ ] Response letter: what changed, why, and a table of M3 against M4 for every finding. Draft answers are in `docs/REVIEWER_FAQ.md`, entries B10, B11 and K1b (internal, not in git).

## Also found, and independent of M4

In the blockade data, subject 1 with propranolol and paced breathing has a degenerate fit in **both** models: the drives vanish and all the variation is taken as noise (SD_p 0.01 of saline). That fit enters the submitted results and pulls its group's mean down (0.51 [0.12–1.13]; the other six subjects are between 0.76 and 1.53). It should be reported or explained, whatever we decide about M4.

Its value is also arbitrary. The objective is almost flat once all the variation is noise, so SD_p depends on where the optimizer stops: two runs of M4 with the same τ gave group means of 0.35 and 0.24. Without this subject the mean is 1.00 [0.85–1.21] with M3 and 0.89 [0.74–1.06] with M4.
