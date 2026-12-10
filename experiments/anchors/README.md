# Is the recording's own spectral anchor informative, and are model-based anchors better?

> **Short answer (2026-11-05).** The spectral anchor is the variance ratio λ_P that M3 fixes from each recording's wavelet spectrum.
> - **Model-based alternatives are worse.** Anchors computed from the spectrum the model itself implies miss λ_P by much more than the production anchor.
> - **The data-driven part of the production anchor carries little information about the true ratio.** In simulation, a constant does as well. On real data, a recording's own anchor fits its data no better than a constant, or than another recording's anchor, because the likelihood is nearly flat in λ_P.
>
> The anchor's role is to fix a plausible split, not to measure it. The paper describes the split as conditional on the anchor. Nothing in this folder changes the published model, pipeline or manuscript.

Terms (λ_P, anchor, OU process, M3, likelihood profile) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

λ_P cannot be estimated freely: the likelihood barely constrains it (`experiments/softanchor`, `experiments/conditioning`). M3 fixes it with a rule that splits the wavelet energy of the 0.01–0.4 Hz band between the two drives using a logistic weight in frequency. A reviewer can fairly ask two things:
- whether this rule extracts real information about the ratio;
- whether a rule derived from the model's own spectrum would be better.

## What we did

Anchor rules (`lib.R`):

| Rule | Definition |
|---|---|
| hard | the production anchor (one value per recording) |
| const | the same value (1.3) for every recording: is the data-driven part informative? |
| bandfix | the production anchor corrected for the share of each OU variance that falls inside the band, λ0 · F_s(κ_s) / F_p(κ_p) |
| lfhf | the LF/HF band-power ratio matched to the model's implied spectrum |
| spec | non-negative least squares of the whole global wavelet spectrum on the two OU spectra |
| oracle | the true λ_P (simulations only) |

An OU drive with rate κ and stationary variance V has the spectrum V · 2κ / (κ² + (2πf)²). So the share of its variance inside a band follows in closed form, and the model-based rules use it.

- **Simulations** (`sim.R`, `features.R`): the pipeline's simulated scenarios, same seeds, truth known.
- **Real data** (`real.R`): every recording refitted with λ_P fixed at its own anchor, at a constant, or at another recording's anchor. λ_P is fixed in every variant, so the profiled likelihoods are directly comparable.

## What we found

- **Model-based anchors are worse.** Median |ln error| of λ_P: bandfix 4.0, lfhf 5.5, spec 5.8, against 1.12 for the production anchor. The two OU spectra overlap within the band, so inverting them is ill conditioned.
- **In simulation the production anchor is nearly constant.** It stays at 1.2–1.4 while the true λ_P ranges 0.3–8.6. A constant of 1.3 recovers λ_P as well (error 1.04 vs 1.12).
- **On real data the own anchor is not special.** Fitted with its own anchor, a recording fits no better than with a constant or with another recording's anchor: median ΔLL −0.5 to +1.0, with the own anchor better in about 50% of recordings. The likelihood is flat in λ_P over 0.65–37.
- **A pitfall we found.** In these simulations the true λ_P correlated 0.95 with total band power. That is an artefact of a fixed σ² in the simulator, not information in the recording. Later experiments (`experiments/features`) randomise σ² for this reason.

## What this does and does not show

- **It shows** that the anchor fixes the split rather than measuring it. The paper therefore presents the vagal/sympathetic split as conditional on the anchor, and reports the amplitudes (SD_p, SD_s) with that caveat.
- **It shows** that model-based inversions of the band spectrum are not a way forward.
- **It does not show** that the production anchor is wrong at the population level. Blockade data (`experiments/blockade`, step 2) support its order of magnitude.
- **It does not test** learned anchors. Those came later (`features`, `ordinal`, `ordinal_noise`, `anchor_adapt`), and none was adopted.

## Reproducing it

```bash
Rscript experiments/anchors/sim.R         # rules on simulated scenarios
Rscript experiments/anchors/features.R    # what the spectrum says about the true λ_P
Rscript experiments/anchors/real.R        # own anchor vs constant vs another recording's anchor
```

Outputs go in `_out/` (git-ignored).
