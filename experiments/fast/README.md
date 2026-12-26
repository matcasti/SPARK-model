# Can the best model run much faster without losing anything?

> **Short answer.** Yes. *Combined*, the best model of [`variants`](../variants/README.md), now takes **31 ms** per recording instead of 440, about **14 times less** from the RR series to the predictions. It opens the oscillator in the same recordings, gives the same τ to about 0.001 (in ln τ), and gets the same score on the rubric apart from the points for speed (69.7 against 69.4; production 50). Fitting a whole recording cannot be O(1), because every beat has to be read at least once. What is constant now is the cost per beat: about 12 µs, at any length. When a recording grows beat by beat, a live version updates the model in 0.4 ms per beat instead of 21.

Terms (M3, MAP, x_p, x_s, τ_p, τ_s) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

*Combined* reads the whole recording about 360 times: 130 to fit production, where it starts, and the rest to fit M3, to look for the respiratory frequency and to fit the oscillator. Each reading computes the exact moments of every beat again. The objective is not the problem; the way it is computed is.

## What changes, and what does not

The objective, the priors, the gate of the oscillator and the order of the steps are those of *combined*. Six things change in the computing:

| | Before | Now |
|---|---|---|
| **Readings** | one parameter point per reading | four to six points share each reading |
| **Moments of a beat** | computed for every beat | computed once per distinct RR interval. At a resolution of 1 ms, a recording of 1,500 beats has about 340 |
| **ν0 and σ²** | two more parameters to search | the filter does not depend on them: four sums give the likelihood for any value |
| **Search** | numerical slopes, quasi-Newton | the same reading gives the slope and the expected curvature, so a fit needs few steps |
| **Start** | the production fit | the three starting points of production directly, without fitting it |
| **Respiratory frequency** | 102 points | 36 spread over the grid, then the neighbours of the best two frequencies |

The wavelet that gives the anchor V_p/V_s is also computed only at the scales that it uses.

**The live version.** The filter can be stopped and resumed, so a new beat needs one step. ν0 and σ² are updated at every beat, since they have a closed form. The other parameters are fitted again each time the recording is 10% longer. Those fits get longer but rarer, so their mean cost per beat stays constant.

## How we checked it

- **While building it:** 148 recordings of the development set of `variants` (60 real, 88 simulated).
- **At the end:** the confirmation recordings of `variants` (440 simulated recordings in 11 situations, 143 real), with the rubric of `candidates`, unchanged.

## What we found

### The result is the same

| Difference with *combined*, recording by recording | Median | 95% | Largest |
|---|---|---|---|
| ln τ_p, simulated | 0.0001 | 0.0006 | 0.037 |
| ln τ_s, simulated | 0.0001 | 0.001 | 0.003 |
| ln τ_p, real | 0.0003 | 0.001 | 0.002 |
| ln τ_s, real | 0.0008 | 0.003 | 0.004 |
| Predictions, real (nats per beat) | 0.00002 | 0.0002 | 0.0004 |

- **The gate decides the same** in every recording.
- **The largest differences are improvements.** In two of the 148 development recordings, the new search found a slightly better optimum (0.2 and 0.3 nats). In no recording was it worse by more than 0.002.

| Rubric | production | winner of `candidates` | combined | **fast** |
|---|---|---|---|---|
| Total | 50.0 | 66.7 | 69.4 | **69.7** |
| Without the points for time (of 98) | 49.0 | 66.3 | 68.6 | **68.6** |

### It costs much less

| ms per recording (24 real, mean of 1,642 beats, one core) | Anchor | Fit | States and predictions | Total |
|---|---|---|---|---|
| combined | 74 | 365 | 7.7 | 446 |
| **fast** | 6.3 | 24 | 1.2 | **31** |

| Beats | 1,000 | 2,000 | 4,000 | 8,000 | 16,000 | 32,000 |
|---|---|---|---|---|---|---|
| µs per beat | 18 | 14 | 11 | 13 | 12 | 13 |

### Live, x_s lags a little

Each beat is predicted with what was known before it (6 real recordings, from beat 121 on). The reference refits everything after every beat.

| Refit when the recording is longer by | Cost per beat | Prediction (nats per beat) | Difference in x_p / x_s, in SD of the state |
|---|---|---|---|
| every beat | 20.9 ms | 3.03 | |
| 5% | 0.63 ms | 3.03 | 0.03 / 0.07 |
| **10%** | 0.37 ms | 3.03 | 0.04 / 0.18 |
| 25% | 0.22 ms | 3.02 | 0.08 / 0.27 |

Waiting costs nothing in the predictions, but x_s moves a little until the next fit. After the last beat, `fit_fast()` gives the full result.

## What did not work

- **A likelihood of constant cost.** Once the spectrum of a recording is summarised in 60 bands, evaluating a spectral (Whittle) likelihood costs the same for any length. It is not good enough: it ranked first the frequency that the exact likelihood prefers in only 51 of 148 recordings, and the wrong one cost up to 289 nats. As a starting point it failed in one of 148, by 26 nats.
- **One starting point.** Production needs its three starts, and so does this version: with one, some recordings ended up to 473 nats from the optimum.

## What this does and does not show

- **It is faster, not better.** Everything said in `variants` about *combined* still holds, including that τ is less repeatable than in production.
- **The gain depends on the recording.** With a resolution of 1 ms, distinct RR intervals repeat. When every interval is different, as in our simulations, a beat costs about twice as much.
- **The times are from one machine.** The ratios should travel better than the milliseconds.
- **The wavelet has to be checked against the `biwavelet` package.** It could not be installed on the machine used, so both versions ran with a replacement. On the series of the tests, the replacement and `anchor.cpp` give the same V_p/V_s, 0.002% away from the value recorded with the package.
- **Tried in PRCP and Fantasia later**, in [`three_datasets`](../three_datasets/README.md).
- **The engine and the paper were not changed.**

## Reproducing it

```bash
Rscript experiments/variants/run.R confirmation sim    # the reference, if it is not there yet (15 min on 3 cores)
Rscript experiments/variants/run.R confirmation real   # 30 min
Rscript experiments/fast/run.R                         # 4 min: agreement and rubric
Rscript experiments/fast/speed.R fit                   # 20 s
Rscript experiments/fast/speed.R length                # 10 s
Rscript experiments/fast/speed.R live                  # 2 min
```

| File | Contents |
|---|---|
| `fast_filter.cpp` | The filter: several points per reading, and one beat at a time for the live version |
| `anchor.cpp` | The wavelet power at the scales of the anchor |
| `lib.R` | `fit_fast()`, `predict_fast()`, `start_live()`, `add_beat()` |
| `run.R`, `speed.R` | The comparison with *combined*, and the times |
