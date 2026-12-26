# Does a more robust estimator than MAP give better time constants?

> **Short answer.** One does, for one problem. Estimating the time constants from groups of beats about one breath long, and the beat-to-beat noise afterwards (*two-stage*), removes most of the bias that respiration causes in τ_p (mean error 0.75 to 0.16 in ln units), and predicts unseen beats as well as MAP. It costs precision when the model is right and τ_p is unusual, and it narrowly misses one of our criteria, so it does not replace MAP. It is a good sensitivity analysis for τ_p. Nothing improves τ_s, and no interval is honest when the model is wrong.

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

**Change after the development run, before the confirmation and before any real recording (post hoc):** *blocks* met rules 1 and 2 but missed rule 3 (x_p RMSE +2.6%), because it estimates the beat-to-beat noise λ_R poorly. We added **two-stage**: the time constants from the block likelihood, then λ_R from the production objective with those time constants fixed. *Bagged* had already failed rule 1 (−0.5%) and was not carried forward. The rules did not change.

**Also post hoc:** after the confirmation we added `sim.R wide`, two situations with true τ_p from 1.5 to 12 s, because the *prior* row showed that rule 1 can be met without learning anything (see below).

## What we found

### Time constants in simulation

Confirmation, 200 new recordings per situation. Mean |ln error| of τ_p / τ_s (0.10 is about 10%):

| | right | breathing | amplitude | drift | exercise | artifacts | outside | mean change |
|---|---|---|---|---|---|---|---|---|
| production | 0.11 / 0.26 | 0.75 / 0.27 | 0.12 / 0.29 | 0.14 / 0.27 | 1.49 / 0.38 | 0.11 / 0.27 | 0.54 / 1.16 | |
| two-stage, blocks | 0.13 / 0.26 | **0.16** / 0.27 | 0.14 / 0.29 | 0.15 / 0.27 | 1.05 / 0.45 | 0.14 / 0.27 | 0.63 / 1.16 | −12.8% [−14.4, −11.2] |
| tempered | 0.11 / 0.26 | 0.68 / 0.27 | 0.12 / 0.29 | 0.14 / 0.27 | 1.08 / 0.42 | 0.12 / 0.27 | 0.55 / 1.16 | −6.9% [−7.8, −6.1] |
| prior (no data) | 0.17 / 0.27 | 0.18 / 0.27 | 0.17 / 0.28 | 0.17 / 0.28 | 0.18 / 0.27 | 0.19 / 0.27 | 0.95 / 1.33 | −19.6% [−23.0, −16.1] |

- **Respiration is what blocks fix.** Under breathing, production puts τ_p at half its true value (mean bias −0.69 in ln units); blocks bring the bias to −0.05. In the other situations blocks are slightly worse, except exercise.
- **The gain in exercise is not learning.** There the correlation between estimated and true τ_p is 0.00 for blocks (0.29 for production): the estimate is still about three times too long, only less so.
- **Rule 1 alone is weak evidence.** The prior, which ignores the data, passes it, because the true values of six situations lie inside the prior. It fails rule 2.
- **τ_s does not improve with anything.** No estimator beats the prior's error by more than 0.02 when the truth lies inside the prior. This is the same limit that `conditioning` found.

**When true τ_p is not close to the prior** (1.5–12 s, post hoc):

| Mean error of ln τ_p (correlation with the truth) | model right | breathing |
|---|---|---|
| production | **0.28 (0.95)** | 0.78 (0.45) |
| two-stage, blocks | 0.42 (0.79) | **0.45 (0.69)** |
| prior | 0.52 (0) | 0.54 (0) |

So blocks do learn from the data, and more than production does when there is respiration. The price when the model is right is real: 50% more error.

### Real recordings

263 exercise recordings, fitted on the first 70%:

| | Held-out gain, next beat (nats) | Change of ln τ_p / ln τ_s with added artifacts |
|---|---|---|
| production | 0 | 0.335 / 0.148 |
| two-stage | +0.0015 [−0.0027, +0.0066] | 0.342 / 0.147 |
| blocks | −0.060 [−0.084, −0.038] | 0.342 / 0.147 |
| tempered | −0.013 [−0.027, −0.001] | 0.260 / 0.098 |
| prior | −0.026 [−0.051, +0.005] | 0 / 0 |

Median τ_p is 16.8 s with production and 15.5 s with two-stage, both far above the prior: in this cohort the exercise response dominates, not respiration.

### Verdict against the criteria

| | 1. error −10% | 2. no situation >10% worse | 3. states | 4. held-out | 4. artifacts |
|---|---|---|---|---|---|
| two-stage | yes (−12.8%) | yes (+6.4%) | yes (x_p +1.3%) | yes | **no, narrowly** (τ_p 0.342 against 0.335; difference +0.007 [−0.008, +0.028]) |
| blocks | yes | yes | **no** (x_p +2.4% in development, +1.8% in confirmation) | **no** | **no, narrowly** |
| tempered | **no** (−6.9%) | yes | yes | **no** | yes |
| bagged (dev only) | **no** (−0.5%) | yes | yes | not run | not run |

**No estimator replaces production.** Two-stage comes closest. The artifact difference is within noise, but the rule was fixed in advance and we do not relax it.

### Intervals

No interval meets the criterion. The one closest to it is the usual Laplace interval around the block estimate:

| Coverage of the 95% interval, τ_p / τ_s | right | breathing | exercise | outside | mean distance from 0.95 | score |
|---|---|---|---|---|---|---|
| production | 0.94 / 0.96 | 0.17 / 0.94 | 0.00 / 0.52 | 0.03 / 0.00 | 0.32 | 9.1 |
| two-stage | 0.94 / 0.95 | 0.86 / 0.92 | 0.00 / 0.44 | 0.01 / 0.00 | 0.26 | 6.3 |

The sandwich interval is the worst (with production it covers τ_s 17–41% of the time in the six situations inside the prior), because it measures only what the data say, and about τ_s they say little. When the bias is large no interval of this kind can help: it is centred on the wrong value.

**Against our predictions:** right for blocks, bagging and the sandwich; tempering helped in exercise as expected but did not hurt outside the prior.

## What this does and does not show

- **It shows** that part of the bias of τ_p is due to scoring the model one beat ahead, and that scoring it over a breath removes most of it without changing the model.
- **It does not show** that two-stage is better on real resting recordings, which is where respiration matters. That needs Fantasia (test–retest between windows, `real.R fantasia`), not available on the machine used. PRCP and the blockade data were not run either.
- **Block length matters.** In development, 8 s gave a larger gain (−22%) but was 16% worse in one situation; 2 s gave −11% and distorted x_p under breathing (+56%). We fixed 4 s beforehand and did not tune it.
- **The simulated respiration is a simple oscillation.** Real breathing varies in rate and depth.
- **Correction (same day, 2026-12-26).** *Production* was first fitted here with exact gradients, which in some recordings with marked respiration stop at a worse optimum than the pipeline's own optimizer. `fit_map()` now uses the pipeline's, and every table comes from the repeated runs. The error of production under breathing was 0.82 and is 0.75. The real recordings and every verdict are unchanged.
- **The wavelet package was a stand-in** with practically the same anchor (see [`optimizers`](../optimizers/README.md#what-this-does-and-does-not-show)).

**What adoption would mean:** nothing in the engine. The candidate use is a sensitivity analysis: refit τ_p with two-stage on the resting recordings and report whether the paper's comparisons hold. The Fantasia run should come first.

**Related methods:** block and composite likelihoods (Varin, Reid & Firth 2011), fitting by multi-step prediction (McElroy & Wildi 2013), and tempered or bootstrap posteriors for misspecified models (Lyddon, Holmes & Walker 2019; Huggins & Miller).

## Reproducing it

```bash
Rscript experiments/robust_fit/sim.R dev
Rscript experiments/robust_fit/sim.R conf
Rscript experiments/robust_fit/sim.R wide
Rscript experiments/robust_fit/real.R exercise
Rscript experiments/robust_fit/real.R fantasia      # needs data/fantasia (make download, make prep)
```
