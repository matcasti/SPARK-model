# Which is the best model: production or one of ten candidates?

> **Short answer.** The best of the eleven is **M3 with a respiratory oscillator that opens only when the recording asks for it, plus an adaptive noise scale** (*oscillator? + adaptive*): 64 points of 100, against 50 for production. It predicts unseen beats better (+0.16 nats per beat, better in 95% of real recordings), recovers the two states better (error of x_p −13%, x_s −10%), and removes most of the error that respiration causes in τ_p, with the same response to exercise. It costs repeatability of τ_p, some accuracy of the states during exercise, and about 100 times the computing time (2.5 s per recording). The whole comparison is post hoc, so it ranks the models; it does not confirm the winner.

Terms (M3, MAP, x_p, x_s, τ_p, τ_s, λ_P, held-out score, ICC) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

Earlier experiments tested one idea at a time against criteria fixed in advance, and none replaced production ([`m3plus`](../m3plus/README.md), [`m4`](../m4/README.md), [`robust_fit`](../robust_fit/README.md)). A pass-or-fail rule hides how much a candidate gains and what it gives up. Here we take the best ideas so far, run them all on the same recordings, and score everything that matters.

## What we did

All models share M3's priors, spectral anchor and artifact gate, and one filter (`modes_filter.cpp`). That filter reproduces production's states to 1e-14.

| Model | What it is |
|---|---|
| **production** | M3, MAP |
| **two-stage** | τ from groups of beats about one breath long, then the noise (`robust_fit`) |
| **hybrid** | production, unless two-stage gives a τ_p that differs by more than chance |
| **averaged** | average over the posterior of the parameters instead of its mode |
| **adaptive** | the noise of each beat is scaled by the errors of the previous beats (half-life 25 beats) |
| **oscillator** | a damped respiratory oscillation in the vagal pathway, 0.15–0.40 Hz |
| **oscillator?** | the same, only if its likelihood ratio is at least 11.3 |
| **oscillator? + adaptive** | both |
| **amplitude** | the vagal amplitude varies slowly over time |
| **amplitude + oscillator** | both |
| **regimes? + oscillator?** | rest and another regime with their own levels, only if a change point improves the log-likelihood by at least 9 |

**Simulated recordings (true states known):** 60 for each of 11 situations, 960 windows of 600 s. Eight come from M3-like generators: model right, breathing, varying amplitude, both, drift, exercise, artifacts, and τ outside the priors. Three come from a physiological generator that shares nothing with M3 (rest, tilt, vagal withdrawal). Production has no advantage there.

**Real recordings:** 120 exercise recordings, drawn at random from 263. Each was fitted four times: on the first 70%, on the last 70%, whole, and whole with added artifacts.

## How we scored (post hoc)

There were no criteria before the runs. The items, their weights and the size of a point were chosen afterwards, by judgement. Production gets 5 of 10 in every item, and each fixed improvement adds a point, between 0 and 10. So **production's total is 50 by construction**.

| Group (points) | Items (weight) |
|---|---|
| Fit (25) | density of unseen beats (15), calibration (5), residual correlation (5) |
| States (25) | error of x_p (10), error of x_s (10), coverage of their intervals (5) |
| Time constants (15) | error of τ_p (6), error of τ_s (4), coverage of their intervals (5) |
| Robustness (15) | worst situation (5), failures (5), artifacts (5) |
| Repeatability (10) | ICC of τ in real (5) and simulated recordings (5) |
| Physiology (5) | in exercise vagal tone falls, sympathetic rises, and vagal goes first |
| Simplicity (5) | parameters (3), time (2) |

`rubric.R` holds the size of a point for each item.

## What we found

### The ranking

| | Fit | States | Time constants | Robustness | Repeatability | Physiology | Simplicity | **Total** | 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| **oscillator? + adaptive** | 21.4 | 17.2 | 10.6 | 8.9 | 2.8 | 2.5 | 1.0 | **64.4** | 63.1–65.8 |
| oscillator? | 13.4 | 17.5 | 10.5 | 9.4 | 3.1 | 2.5 | 1.2 | **57.6** | 55.1–59.5 |
| oscillator | 13.4 | 17.5 | 10.4 | 9.4 | 3.0 | 2.5 | 1.2 | **57.4** | 54.9–59.3 |
| amplitude + oscillator | 24.7 | 9.9 | 12.3 | 8.1 | 0.7 | 0.0 | 0.4 | **56.0** | 54.5–57.6 |
| adaptive | 20.3 | 12.0 | 7.6 | 6.9 | 4.3 | 2.5 | 1.8 | **55.5** | 53.8–56.7 |
| two-stage | 12.1 | 14.6 | 11.1 | 8.2 | 3.0 | 2.5 | 2.5 | **54.2** | 52.7–55.5 |
| hybrid | 12.1 | 14.7 | 11.3 | 8.2 | 3.0 | 2.5 | 2.4 | **54.1** | 52.8–55.3 |
| regimes? + oscillator? | 11.6 | 16.2 | 11.3 | 10.5 | 2.2 | 1.9 | 0.2 | **53.9** | 49.1–59.5 |
| averaged | 13.3 | 12.6 | 7.6 | 7.5 | 5.4 | 2.5 | 2.2 | **51.1** | 50.4–52.3 |
| production | 12.5 | 12.5 | 7.5 | 7.5 | 5.0 | 2.5 | 2.5 | **50.0** | |
| amplitude | 24.3 | 2.8 | 10.9 | 5.9 | 4.1 | 0.0 | 1.1 | **49.1** | 47.6–50.4 |

The intervals resample recordings. They do not include the uncertainty of the rubric itself, which the next table explores.

### Does the winner depend on the rubric?

| Change | Result |
|---|---|
| Resampling the recordings (500 times) | the winner is always first |
| Every weight moved at random by up to 50% | always first |
| Equal weights for the 17 items | first (55.9; next 53.6) |
| Removing one group of items | first, except without *fit*: 57.3, against 58.9 for oscillator? |
| Any weights at all (5000 random sets) | first in 41%, more than any other (two-stage and regimes, 17% each); above production in 85% |
| Only simulated items | third (60.1; oscillator? 61.6) |
| Only real items | third (70.8), after amplitude (78.1) and amplitude + oscillator (74.2) |
| A point costs half or twice as much | first |
| A point costs three times as much | second (56.3; amplitude + oscillator 57.5) |

So the order is firm for the recordings and for reasonable weights, but not for every rubric. The only model that overtakes it in several versions, the variable amplitude, does so mostly by prediction (see below).

### What the winner gains and what it costs

| | production | oscillator? + adaptive |
|---|---|---|
| Unseen beats, real: gain per beat, mean / median | 0 | +0.162 / +0.096 nats |
| Recordings that pass Kolmogorov–Smirnov | 19% | 28% |
| Residual correlations out of limits, of 40 | 13.7 | 11.8 |
| Error of x_p / x_s, mean of 11 situations | 0 | −13% / −10% |
| Mean error of ln τ_p with breathing | 0.75 | **0.13** |
| Mean error of ln τ_p, model right | 0.11 | 0.12 |
| Median response to exercise, x_p / x_s | −0.28 / +0.36 | −0.29 / +0.36 |
| ICC of ln τ_p, first against last 70% (real) | **0.74** | 0.55 |
| ICC of ln τ_s (real) | 0.54 | **0.61** |
| ICC of ln τ, two halves of a stationary recording (simulated) | **0.50** | 0.34 |
| Error of x_p / x_s in simulated exercise | 0 | +11% / +11% |
| Parameters / time per recording | 5 / 0.02 s | 7 / 2.5 s |

- **The two parts do different things.** The oscillator improves the states and τ_p; the adaptive scale improves prediction. The adaptive scale is also what costs accuracy in exercise: *oscillator?* alone has none of that cost.
- **The gate works in simulation.** The winner's oscillator opens in every recording with respiration and in 0–2% of the others. In real exercise recordings it opens in 75%.
- **Lower repeatability is not new.** `m3plus` found it for the oscillator, and [`m4/e`](../m4/e/README.md) attributes it to M3's τ_p partly reflecting the amplitude of respiration, which is stable in a person. It is still a cost if τ_p is used as an individual trait.
- **τ_s does not improve** with any model by more than 0.02 in ln units, on average.

### Why the best predictor is not the best model

*Amplitude* predicts unseen real beats best (+0.25 nats; +0.27 with the oscillator), but it explains exercise almost entirely with x_s. The median vagal response is 0.00, and in over 90% of recordings vagal withdrawal is under a tenth of the total. In simulated exercise, where the truth is known, its error in the states is 2.7 times that of production. Good prediction does not guarantee the right split between vagal and sympathetic.

### With marked respiration, M3's best optimum can be the wrong one

M3's posterior can then have several modes. We searched 360 simulated windows with respiration again, from nine more starts (`optima.R`). Production missed the best optimum in 7. More starts would not help: in the six from the physiological generator, the better optimum treats most of the beat-to-beat variation as noise. The remedy is to model respiration. When the model was right, production missed none of 120, and no real fit (480) took the whole signal for noise.

## What this does and does not show

- **It ranks, it does not confirm.** The rubric was written after seeing results. A fair confirmation would fix it and use new recordings. [`variants`](../variants/README.md) later did that with this rubric unchanged: the winner scored 66.7, against 50 for production.
- **It does not overturn the earlier experiments.** The oscillator failed rules on repeatability and calibration; here those same costs count, but they do not veto.
- **The real recordings are from one cohort, during exercise.** Fantasia, PRCP and the pharmacological blockade were not available on the machine used. Fantasia matters most: it is at rest, where respiration matters, and it allows a proper test–retest. *Later:* the best version of the winner was run on PRCP and Fantasia in [`three_datasets`](../three_datasets/README.md), and on the blockade in [`m4_adoption`](../m4_adoption/README.md).
- **The adaptive scale is not a likelihood.** It rescales the noise after a first pass. It repairs calibration, not mechanism (`m3plus`).
- **States are filtered**, that is, estimated from past beats only, for every model.
- **The regimes candidate is simpler than the one in `m4/e`**, and its total is the least certain.
- **Two errors of this experiment were corrected after the first run.** Four recordings failed, and in 13 of the 960 windows a faster version of production stopped at a worse optimum than the pipeline's own. We recomputed those recordings with every model, and *averaged* in all. The winner went from 65.0 to 64.4 points and the first three places did not change. In the real recordings the two versions of production agree. Because the optimizer that supplies the first starting point changed, a run from scratch does not give identical decimals: in 11 recordings, τ_p moved by up to 0.03 s, and the predictive score of unseen beats by up to 0.0001 nats.
- **The wavelet package was a stand-in** with practically the same anchor (see [`optimizers`](../optimizers/README.md#what-this-does-and-does-not-show)).

**What adoption would mean:** a new observation block in the engine and refitting every table and figure. For the paper as it stands, nothing changes. The sensible order is Fantasia first, with this rubric fixed; then, if the winner holds, the next version of the model.

## Reproducing it

```bash
Rscript experiments/candidates/sim.R 60              # about 1 hour on 3 cores
Rscript experiments/candidates/real.R exercise 120   # about 1 hour
Rscript experiments/candidates/score.R               # 20 s: the rubric and the tables above
Rscript experiments/candidates/optima.R              # 80 s: does production miss the best optimum?
```
