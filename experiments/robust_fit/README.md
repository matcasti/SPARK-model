# Does a more robust estimator than MAP give better time constants?

> **Short answer.** _(pending: design written 2026-12-26, before the first run)_

Terms (M3, MAP, x_p, x_s, τ_p, τ_s, λ_P, held-out score, ICC) are explained in [`experiments/README.md`](../README.md#glossary).

## Why we asked

M3 is fitted by maximum a posteriori (MAP): the likelihood of each beat given the previous ones, times the priors. This is the efficient choice when the model is right. Real recordings contain things that M3 does not represent: respiration, a vagal amplitude that changes over time, trends, exercise and residual artifacts. A one-beat-ahead likelihood pays most attention to the fastest fluctuations, which is where the model fails most.

A better *optimizer* cannot help with this, because it finds the same optimum ([`optimizers`](../optimizers/README.md)). A different *estimator* might. We asked two things:
1. Does any estimator recover the time constants better than MAP when the model is wrong, without losing when it is right?
2. Does any interval have honest coverage? `reparam` found 0.97 coverage for τ_p when the model is right, and 0–0.67 when it is not.

**Already settled elsewhere, so not repeated:** heavy-tailed (Student-t) noise (`m3plus`, worse); the posterior mean and full posterior sampling (`reparam`, same accuracy); shared kinetics over short windows (`multiwindow`, biases τ_s); a free λ_P (`softanchor`, degenerate); population priors (`pooling`, adopted as a supplement).

## What we did

All estimators share M3's priors, spectral anchor and filter (`lib.R`):

| Estimator | Idea |
|---|---|
| **production** | MAP, beat by beat |
| **blocks** | *Block likelihood.* Predict only the time of every m-th beat (about 4 s, one breath), averaged over the m possible starting beats. For the integrate-and-fire rule this is the exact likelihood of the thinned series. It scores predictions several beats ahead and hardly sees what happens within a breath |
| **tempered** | *Tempered likelihood.* Raise the likelihood to a power w ≤ 1, estimated from the recording as trace(H)/trace(J). H is the curvature of the log-likelihood and J the variance of its slope; they are equal when the model is right |
| **bagged** | *Bagged posterior.* 40 refits with random weights on 30-s batches; the mean of the refits |
| **prior** | No data: the prior mode (τ_p 4.2 s, τ_s 173 s). A check on how much any estimator learns |

**Intervals:** Laplace (production); sandwich; *adjusted* (the likelihood curvature replaced by H J⁻¹ H, the prior kept); tempered; bagged.

**Simulated situations** (600 s each; exercise 420 s): *right* (M3's own generator); *breathing* (respiratory oscillation); *amplitude* (vagal amplitude varies slowly); *drift* (linear trend); *exercise* (rest–exercise–recovery); *artifacts* (1% premature beats, 0.5% missed); *outside* (true τ_p 8–15 s and τ_s 30–70 s, outside the priors). Development: 100 recordings per situation. Confirmation: 200 new ones, run once.

**Real recordings:** the 263 exercise recordings. Fantasia, needed for test–retest reliability, was not available on the machine used; `real.R fantasia` runs it.

## How we decided (fixed before the first run)

**An estimator beats production** if all of these hold, in development and again in confirmation:
1. the mean |ln error| of τ_p and τ_s, over the seven situations, falls by at least 10%, with a 95% bootstrap interval that excludes 0;
2. it is not more than 10% worse in any single situation;
3. the RMSE of x_p and x_s is not more than 2% worse, averaged over situations;
4. on real recordings, the held-out score of the next beat does not fall by more than 0.005 nats, and τ changes no more than production's when artifacts are added.

**An interval beats production's** if its coverage is between 0.90 and 0.99 for both τ when the model is right, its mean distance from 0.95 over all situations is at most half of production's, and its mean interval score is lower.

Block lengths of 2 and 8 s are run in development only, as a sensitivity check.

**Predictions:** blocks help with breathing and lose precision when the model is right; tempering moves estimates towards the prior, which helps inside it and hurts outside; bagging leaves the estimate where it is; the sandwich interval is too narrow for τ_s, whose information comes mostly from the prior.

## Reproducing it

```bash
Rscript experiments/robust_fit/sim.R dev
Rscript experiments/robust_fit/sim.R conf
Rscript experiments/robust_fit/real.R exercise
Rscript experiments/robust_fit/real.R fantasia      # needs data/fantasia (make download, make prep)
```
