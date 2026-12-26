# Does M4 beat M3 in the three datasets of the paper?

> **Short answer.** Exercise done, PRCP and Fantasia pending: their data are not on the machine where this was written.

**M3** is production. **M4** is *combined*, the best model of [`variants`](../variants/README.md), in its fast version ([`fast`](../fast/README.md)): M3, plus a respiratory oscillator that is used only when it is needed, plus predictions whose noise adapts. It has nothing to do with the folder `m4`, an earlier series of models. Other terms are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

M4 was built and chosen on exercise recordings. PRCP (changes of posture) and Fantasia (rest, young and older people) had no part in it, so they show whether its advantage travels.

## What we do

The rubric is that of [`candidates`](../candidates/README.md), unchanged: 17 items, 100 points, and production has 50 by construction.

| Part | Points | Recordings |
|---|---|---|
| Real | 40 | exercise: the 143 not used to develop M4. PRCP: all, whole. Fantasia: all, the 600 s window of the paper |
| Simulated | 55 | the 440 of the confirmation of `variants`. They have known states, and are the same for the three datasets |
| Parameters and time | 5 | |

- **One item is missing outside exercise.** "Vagal tone falls and sympathetic rises in exercise" (5 points) cannot be measured in PRCP or Fantasia. There the other 95 points are scaled to 100.
- **The real part is also given on its own**, because the simulated part cannot tell the datasets apart.
- **Uncertainty:** 95% interval from 2,000 resamples of the recordings.

**How we decide** (written before running PRCP and Fantasia). M4 is better in a dataset if the interval of its real part is above 50 *and* it predicts unseen beats better in most recordings. If the interval contains 50, that dataset does not decide.

Two things are reported that the rubric does not measure: how much each state varies in M4 relative to M3 (M4 can flatten x_s), and the change in τ.

## Reproducing it

```bash
Rscript experiments/three_datasets/run.R                 # the three datasets, if they are in data/
Rscript experiments/three_datasets/run.R exercise        # only one
```

The simulated part takes 2.5 min and exercise 4 min on 3 cores. Finished parts are kept in `_out/` and not repeated.
