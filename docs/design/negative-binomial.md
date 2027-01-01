# Negative-binomial count outcomes: design

Status: LANDED 2026-07-18 (b7b4ecb); sections 1, 2A and 3-7 AMENDED by
nbinom-log-mean ([Landing](../plans/nbinom-log-mean.md#landing)), LANDED 2026-10-01 (fdfc1fe4): the forest models the log
mean and r is drawn given the means (dec-B170). Section 4 is also AMENDED by
[front-door](../plans/front-door.md#front-door) S2, LANDED 2026-09-09
(44b3fa6d): shape is not a `bart()`/`dbarts()` formal; it is the
`nbinom(shape = NULL)` [`dbartsFamily`](../../R/family.R) constructor's
argument, and `family = "nbinom"` resolves to `nbinom()`'s default. The name
shape for r is nbinom-dispersion-name ([Landing](../plans/nbinom-dispersion-name.md#landing)), LANDED 2026-10-02 (32ea44b2;
dec-B189). Section 2 is REPLACED, and 3 to 7 amended, by negbin-real-dispersion
([Decision](../plans/negbin-real-dispersion.md#decision); dec-B1068, 2026-12-26): r is any positive number. Its prior is
brms's since 2026-12-28 (dec-B1087; [2C: the prior](#2c-the-prior)). A sweep can begin by rescaling the leaves and k
together, LANDED 2027-01-01 (d8865b929 to ff0f1544b; dec-B1148; [Negative binomial counts](collapsed-scale-move.md#negative-binomial-counts)).
Plan: docs/plans/archive/negative-binomial.md (this is
its step 1). Non-negative integer counts fit natively by the Polya-Gamma
negative-binomial augmentation (Polson-Scott-Windle 2013; Zhou-Li-Dunson-Carin
2012), riding the per-observation working weights the LogisticResponse port
already carries ([`LogisticResponse`](../../src/bartcore/model.hpp)). The forest fits the log mean
(section 1); a shape parameter r governs over-dispersion. Surfaced as
`family = "nbinom"`. r is any positive number, estimated or held, and every
draw is exact (section 2).
Poisson (the r -> infinity limit) and zero-inflation are out of scope
(section 7). This note touches NO data layer
(docs/design/data-store.md, "Response family implementer": a family owns only
the working response/weights/latents channel); it is a pure ResponseModel
addition plus its family plumbing, the robust-errors and ordinal precedent.

## 1. The model and link (the parameterization fork)

A negative binomial with shape (size) r > 0 and a mean set by the forest.
The forest fits the log mean (dec-B170). The other choice, a forest on the
log-odds, is written down beside it: the two share every piece of machinery and
differ in what f means and in what the r step holds fixed, and r does not move
under the second.

**Log-mean (shipped): log mu_i = eta_i = f(x_i) + c + o_i.** The count
distribution is NB2, the MASS::glm.nb and Stan `neg_binomial_2` convention:

    y_i ~ NB(size = r, mu = mu_i),   variance mu_i + mu_i^2 / r,

with o_i = log(exposure_i) a log-exposure offset and c the response transform
below. In log-odds terms p_i = mu_i / (mu_i + r) and psi_i = logit(p_i) =
eta_i - log r, and as a function of psi_i the likelihood is the Polya-Gamma
form

    p_i^{y_i} (1 - p_i)^r = e^{y_i psi_i} / (1 + e^{psi_i})^{y_i + r},

so omega_i ~ PG(y_i + r, psi_i) and, with kappa_i = (y_i - r)/2,
psi_i | omega_i ~ N(kappa_i/omega_i, 1/omega_i). Since psi_i = f_i + a_i with
the anchor a_i = o_i + c - log r, the trees see the working response
z_i = kappa_i/omega_i - a_i under per-sweep precisions omega_i - the
LogisticResponse seam, with c and -log r entering exactly as an offset does.
sigma is fixed at 1. f is the log mean less c and the offset, so the reported
link (the train channel, type = "link") is eta = f + c + o, and the mean count is
exp(link) with no r in it ([`negbinMeanCounts`](../../R/bart.R)).

**Why log-mean: r mixes.** In the NB2 (mu, r) parameterization the Fisher
information is diagonal (d2l / dmu dr = (y - mu)/(mu + r)^2, mean zero), so
drawing r given the means costs nothing through them. Under logit-p, moving r
at fixed psi multiplies every mean by r'/r; the information on a common
log-mean shift is sum_i r mu_i / (mu_i + r), so at n = 1000 and r = 8 the grid
neighbor 8 -> 10 cost of order 10^2 nats, and the forest could follow r only
by a coordinated level shift of every tree, which tree-local moves never
propose. The review's probes (n 200 and 1000, mu = 8 exp(x1)) found every chain
frozen within burn-in, mostly at the cold start r = 8, whatever the true r
(3, 5, 30), with 90% predictive coverage of fresh counts 0.78. The same probe
under log-mean: the mixing gate (section 6) passes, r recovered at 5 and 2 and
coverage within 0.89-0.92.

**Logit-p (the recorded alternative): psi_i = f(x_i) + o_i, mu_i = r exp(psi_i).**
The form Zhou-Carin and Polson-Scott-Windle write down: the PG tilt is the fit
itself, p_i is free of r, and so the r conditional separates into a precomputed
kernel plus one O(n) statistic, and real r would have CRT-Gamma conjugacy. f is
then a log-odds, log mu = log r + f + o, and the level of f and log r are the
same direction in the likelihood - the ridge above, which made the cheap r
update useless in practice.

**Response transform and leaf prior.** c = log(max(sum_i y_i, 1/2) /
sum_i exp(o_i)) is the intercept of the Poisson model with offset, computed
over all rows at the time of writing (the aft precedent for a full-data transform; see the amendment below), with the floor
keeping an all-zero response finite. It is [`NBResponse::fitShift`](../../src/bartcore/model.hpp);
fitScale and sigmaScale stay 1. The latent binary families center their leaf
prior at 0 because their link has a natural zero; a log mean has none, so the
gaussian and aft precedent applies on the link scale, with the log rate rather
than a midrange because counts include zeros. Spread: anchor A = 3 on the
log-mean scale ([`defaultLeafScale`](../../R/model.R)) with k drawn under
chi(1.5, 2) by default, as for probit and logistic (dec-B183; the probe and the
alternatives are in the plan's [Leaf prior](../plans/nbinom-log-mean.md#leaf-prior)). A named
sd is stated on the log-mean scale with no conversion.

## 2. The r update

RULED (dec-B1068, the maintainer, 2026-12-26): r is any positive number, estimated or held at one the user gives.
Its prior is brms's, inverse gamma(0.4, 0.3), cut at 1e15 (dec-B1087, dec-B1120; section 2C). Sizes below 1 are common in
real counts, and a list of whole sizes cannot fit them: at a true r of .3 and 300 rows the error of the log mean is .86 on whole sizes from 1 to 50, against .34.

### 2A: how r moves

One slice update of x = log r a sweep, given the log means eta_i, the Polya-Gamma latents summed out
([`NBShapeConditional`](../../src/bartcore/model.hpp)). With w_i a row's count and the sums over the rows in, the log density of x is, up to a constant,

    log p(r) + x + sum_i w_i log[Gamma(y_i + r) / (Gamma(r) r^(y_i))]
      - sum_i w_i (y_i + r) log(1 + mu_i / r),   r = exp(x),   mu_i = exp(eta_i).

- **The step** is Neal's (2003), stepping out at width 1 and then shrinking ([`sliceFromZero`](../../src/bartcore/slice.hpp), the k step's
  too). The posterior sd of log r runs from about .05 at thousands of rows to .7 at 50, and the slice at one width
  serves both at about 5 evaluations a sweep, where a Metropolis step would need its scale tuned. It steps out at most
  20 times, split at random between the two sides, which keeps the target at any limit.
- **The ends.** As r falls to 0 the likelihood falls as r to the number of positive counts, or is flat where there is
  none, and the prior falls as exp(-0.3 / r); as r grows the likelihood levels off at the Poisson's, and the prior's
  tail and its cut at 1e15 end r there.
- **The limit** is there because the stepping out needs one, and 20 widths is about how far the slice goes: from
  a chain's start a million is 13 widths up, and under fits far from the counts the slice ends about 8 to 12 down at 100 to 1,000
  rows of zeros and 18 at a million.
- **A very small r**, which a user may hold, gives a row of count 0 a working response near 1 / r. The running total of
  the fits, kept by adding and taking away against it, then comes back with an error near 1e-14 / r that stays until the
  trees are next summed, up to 99 sweeps on: log means were off by up to 4 where the exponential prior let r fall to 1e-10
  and below. So a sweep at an r under 1e-6, drawn or held, also ends by summing the trees
  ([`workingResponseIsFar`](../../src/bartcore/model.hpp)), which left an error of 3e-8.
- **One evaluation** costs a log-gamma for each distinct positive count, tallied when the counts, their weights or the
  rows in change, and a product or two a row ([`LogProductSum`](../../src/bartcore/logsum.hpp)). From r = 7.5 the ratio of
  gammas is taken from Stirling's series, which does not lose the digits the difference of two log-gammas would
  ([`LogRisingRatio`](../../src/bartcore/model.hpp)). Past r = 1e6 each row's log(1 + mu / r) is taken by itself: the
  product's factors are rounded near 1, and r times the logarithm of that is an error of r 2^-53 a row, 1e-4 at 1e12.
- **A large count.** The two sums cancel: each is near w y log(y / r), so their rounding grows with the counts. Over 200 rows
  it made the posterior sd of r 1.6 times too wide at counts near 1e12 and 70 times at 1e15. So a row with
  w y past a million is in neither sum and brings a term of its own, written as the terms that are left once
  Stirling's series has taken the cancelling parts out ([`NBLargeCountTerm`](../../src/bartcore/model.hpp)): two logarithms
  a row an evaluation, and an error of 2^-53 of the smaller of r and |y - mu|, or of the term itself where that is larger.
  The log-likelihood takes the same form.
- **The prior** is stated once, with its draw, its end and the start of a chain, 2, near its median
  ([`NBShapePrior`](../../src/bartcore/model.hpp)).

### 2B: the Polya-Gamma draw where r is not whole

A row whose w_i (y_i + r) is 100 or more takes gamma latents, whose cost does not grow with it
([large-totals.md](large-totals.md)). For the others omega_i ~ PG(w_i (y_i + r), psi_i) at every r, held or drawn. The whole part of the shape is a sum of PG(1, psi_i) units and
the fraction one exact rejection draw, or past log-odds of 2.25 the shape is drawn in larger pieces, each by an exact
rejection draw ([The per-row rule](approximate-draws.md#the-per-row-rule), [`selectLatentDraw`](../../src/bartcore/pgdraw.hpp)). Nothing in the family is approximate.

Every row's latent is drawn afresh on every sweep, r held or drawn, and again after a comparison that rounding cannot settle
([`PolyaGammaRows::draw`](../../src/bartcore/pgrows.hpp)).

### 2C: the prior

RULED (dec-B1087, the maintainer, 2026-12-27): brms's default, inverse gamma with shape 0.4 and scale 0.3, Vehtari's approximation
to a penalized complexity prior, which starts from the Poisson
([his case study](https://users.aalto.fi/~ave/casestudies/Priors/negbinomial_shape_prior.html)). Half of it is below
2.1, 90 percent between 0.18 and 720, and 1 percent above 40,000. It replaced an exponential with mean 10.

**Why this one** (dec-B1140, the maintainer, 2026-12-30: it stays). In a study of twelve priors none was detectably
better overall, which does not show this one to be the best. The shape says how much one count tells of its mean and
how wide a forecast must be, so its prior matters most with few rows, rare counts or counts near Poisson. Packages
differ: brms has this prior, rstanarm an exponential with mean 1, INLA a penalized complexity prior of rate 7.

- *What was run.* Exponentials with means 1, 3, 10 and 30; inverse gammas of shape 0.4 with scales 0.1, 0.3, 1 and 3;
  penalized complexity priors of rates 1, 2, 3.5 and 7, all cut at a million. Each fitted the evaluation suite's sets
  ([The count problems](../../benchmarks/R/evaluation/README.md#the-count-problems)) as `bart()` runs by default:
  2,231 simulated data sets in 22 settings and 95 real outcomes from 73 sources, 50,172 fits, none failed. What would
  count as better or worse was written down first. Intervals hold for all comparisons of their kind together.
- *Overall.* On the error of the log expected count, averaged over nine settings, the largest gain seen was 0.25
  percent and the intervals allow none above 0.6; the scale of 3 and the rate of 7 lose about 0.5. On new counts of
  the 54 real sources with 500 rows or more to fit, each of the others is better in 25 to 33 and worse in the rest,
  typically by 0.02 to 0.06 percent of a count's probability. In no setting did one predict new counts detectably
  better.
- *Exponentials hold the shape down.* A new Poisson count of mean 100 gets 8 percent less probability from the one with
  mean 1 and 2 percent less from the one with mean 10. On small Poisson counts with unequal exposure their error was 2 to 4 percent lower, but
  that was the chains' own error: it is gone when the disagreement of the four chains is taken out.
- *Priors for a large shape need data to undo them.* With 200 rows of mean 0.2 and shape 0.3 INLA's has 16 percent
  more error (4 to 30), and the scale of 3 and the rate of 3.5 have 12 and 8.
- *Not told apart.* The scale of 0.1 and the rate of 1 differ detectably from this prior nowhere. Of the three only
  this one is in use elsewhere.
- *One set leans the other way.* On road deaths in US states (268 rows, whole states held out) the 95 percent
  intervals for new counts held 74 percent under this prior and 95 under the exponential with mean 1. The log score
  leans that way too, by 0.69 a count, but its joint interval holds zero.

What it cannot say: how the priors do on few rows of rare, nearly Poisson counts, which should favor a large shape, or
on means in the thousands, neither of which was run; and what longer chains would show, since 87 percent of the
simulated rows' expected counts missed the usual advice (R-hat under 1.01, 400 effective draws). 38 of the 95 real
outcomes had been in the smaller study after which this prior was chosen. The study's build had no gamma latents yet
(section 2B), so for time and mixing near Poisson see the table below.

**It is cut at 1e15,** which leaves out 7 parts in ten million of it: the step's search for r needs an end. A state of a
sampler that draws r holds none past it, and a shape held past it by the user, which has no end of its own, starts there
when it is handed to be drawn. Until
dec-B1120 (the maintainer, 2026-12-28) the end was a million, the largest count that a fit took. A
bound that follows the counts, 30 times the largest and at least 1,000, was compared with it, and so was none, on counts Poisson or nearly so
of means 3 to 100,000: intervals for the means and for new counts cover alike and are as wide, within the noise. The bound
that follows the counts gave 1.5 to 1.8 times the effective draws of the fits up to a mean of 100 and no more at 3,000,
for a prior that reads the data; that was with Polya-Gamma latents in every row.

**On counts near Poisson** the likelihood is level in r from some tens of times the mean on, and the prior's tail, as r^-0.4,
says how far it goes: on 200 Poisson counts of mean 3 the posterior's median is about 210 and its 5 and 95 percent points 24
and 95,000. What the shape is there says only that it is large. A row says mu r / (mu + r) about its log mean, so the larger r is
the tighter the counts hold the trees, and the slower such fits move where the mean is large. Against the exponential
with mean 10 on the same data and the same engine, at `bart()`'s defaults (4 chains of 500 draws after 500), 20 data sets a
column, medians (effective draws: in the bulk, for the median row):

| | Poisson, mean 3, 200 rows | Poisson, mean 100, 200 rows | nearly Poisson (r = 1,500), mean 100, 200 rows | Poisson, mean 3,000, 100 rows |
|---|---|---|---|---|
| effective draws of the log means | 306 against 589 | 30 against 49 | 36 against 47 | 7 against 56 |
| largest R-hat of a log mean | 1.03 against 1.02 | 1.35 against 1.33 | 1.32 against 1.33 | 2.5 against 1.3 |
| time, ratio | 0.7 | 1.1 | 1.1 | 1.0 |
| error of the log mean, ratio (standard error) | 1.01 (.004) | 1.01 (.02) | 1.02 (.03) | 1.00 (.03) |
| the same in a run ten times as long (five at 3,000) | 1.01 (.005) | 1.05 (.01) | 1.04 (.01) | 0.92 (.03) |
| width of 95 percent intervals for new counts, ratio | 0.96 | 0.82 | 0.81 | 0.53 |
| their coverage, mean | .98 against .99 | .97 against .99 | .97 against .99 | .98 against 1.00 |

- **It costs mixing, not time.** At a mean of 3,000 the log means have 7 effective draws of 2,000 kept, against 56, and a
  largest R-hat of 2.5 against 1.3. At 100 both priors are short of draws. The time does not grow with r, by the gamma latents (section 2B).
- **The error** at a mean of 100 is the same in a default fit and 4 to 5 percent larger in the long run. At 3,000 it is smaller in the long run.
- **New counts** are predicted better in all four, by the log score too.
- **Which counts meet the cost.** Of 41 real outcomes, at most 5,000 rows of each and two holdouts, two are near Poisson with means
  above 5: Insurance (mean 49, 64 rows) kept .45 of the effective draws and solder (mean 5.5, 900 rows) .67.
  The 35 whose mean is above a fifth of the shape kept .97 on average, in the same time.

**Very small shapes are pulled up,** since the prior falls as exp(-0.3 / r): for the mental health counts of the RAND
experiment (mean .30, 97 percent zeros, 4,421 rows) the median went from .018 to .023, with .4 of the effective draws,
intervals for new counts half as wide again and the log score about the same.

### 2D: what it costs

Whole calls of `bart()`, one chain, one thread, r drawn under the exponential prior of the time, against the version
before, whose r was one of 13 whole sizes; medians of 5 on an idle x86-64 machine (i3-14100), of 3 in the last row:

| rows | mean count | times as long |
|---|---|---|
| 200 | 3 | 1.04 |
| 1,000 | 3 | 1.14 |
| 10,000 | 3 | 1.23 |
| 1,000 | 100 | 1.02 |
| 200 | 10,000 | 2.7 (44 against 16 seconds) |

At ordinary counts the rise is the step on r and the draw of the fraction, one a row. At large counts it was the
units, one for each count on every sweep. Rows of a total of 100 or more have since taken another latent, whose time does
not grow with the count, so the last two rows of the table no longer hold.

### 2E: considered

- **Zhou and Carin's conjugate draw** (table counts, then a gamma) needs p_i free of r, which the logit form had and the
  log-mean model has not (section 1).
- **A finer list of sizes** keeps two ends and a rounding.
- **Stepping r on one sweep in several** is as exact, and saves nothing where rows are redrawn after a change between
  samples.
- **An approximate draw of the fraction** (the gamma series cut short, a saddlepoint or a normal), as other packages
  take, is not needed.

## 3. Survey (the r prior and the estimate-vs-fix default)

**PG real-shape samplers.** `pgdraw` (Makalic-Schmidt, CRAN) is Devroye and its
man page states `b` is an integer scalar/vector - it does NOT ship a real-shape
draw, so dbarts cannot lean on it. `BayesLogit` (Windle/Polson/Scott, CRAN) IS
the real-shape reference: `rpg.devroye(h, z)` (integer h only), `rpg.gamma(h, z,
trunc)` (the truncated gamma-sum series above, any real h, documented "slow"),
`rpg.sp(h, z)` (saddlepoint, any real h, O(1) per draw independent of h), and the
hybrid `rpg` that ROUTES on h: h in {1, 2} -> Devroye, ~13 < h <= 170 ->
saddlepoint, h > 170 -> normal approximation, else -> gamma-sum. The real-shape
methods are Windle-Polson-Scott 2014 ("Sampling Polya-Gamma random variates:
alternate and approximate techniques," arXiv 1405.0506): an alternating-series
generalization of Devroye plus the saddlepoint approximation. The design
implication: the ecosystem's practical real-shape
paths are ALL approximations - the truncated gamma-sum, the saddlepoint, the
large-shape normal - and BayesLogit's own routing concedes it, so there was no
exact sampler for general real b to import; the one used here is dbarts's own
(section 2B). Cost side: summing units is O(y_i + r) per observation, which is why
rows of large totals take another latent.

**Zhou-Carin lineage (the direct CRT precedent).** Zhou-Li-Dunson-Carin (2012,
ICML, arXiv 1206.6456) and Zhou-Carin (2015, IEEE TPAMI 37:307, arXiv 1209.3442)
introduce the CRT-Gamma r update for NB regression under logit-p: L_i ~ CRT(y_i,
r) (Stirling-number PMF, integer y_i, real r), and under r ~ Gamma(a0, rate h0)
the conjugate full conditional is Gamma(a0 + sum L_i, h0 - sum ln(1 - p_i)) =
Gamma(a0 + sum L_i, h0 + sum ln(1 + mu_i/r)) - verified against the paper's own
`Gamma(e0 + L, 1/(f0 - ln(1-p)))`. They ESTIMATE r under a DIFFUSE Gamma (a0, h0
~ 0.01) by default. Neelon (2019, Bayesian Analysis 14:849, "Bayesian
Zero-Inflated Negative Binomial Regression Based on Polya-Gamma Mixtures") is the
closest methodological template: the EXACT NB-PG + CRT machinery this note
builds, for GLM/spatiotemporal regression rather than BART.

**Standard Bayesian NB regression.** All use the log-mean NB2 convention (mu =
exp(eta), variance mu + mu^2/r) and ESTIMATE the dispersion: Stan
`neg_binomial_2(mu, phi)`; brms `negbinomial()` shape, log link, default prior
gamma(0.01, 0.01) (with a known move toward a tail-bounding PC-prior,
approx inv_gamma(0.4, 0.3), brms issue 1614, because the diffuse gamma is weakly
identifying near the Poisson limit); rstanarm `reciprocal_dispersion`; MASS
`glm.nb` theta (ML); PyMC `alpha`. WARNING for reporting: statsmodels
`NegativeBinomial` uses `alpha = 1/r` - the one inverse convention; dbarts's r is
the "size" (variance mu + mu^2/r), matching R's rnbinom `size`, Stan `phi`, brms
`shape`, MASS `theta`, PyMC `alpha` - NOT statsmodels alpha.

**NB-BART precedent.** Murray (2021, JASA 116:756, "Log-Linear BART," arXiv
1701.01503) fits Poisson / NB / multinomial / zero-inflated count BART - but
via a POISSON/GAMMA augmentation (the "gamma trick": phi_i ~ Gamma(n_i, sum_j
f^(j)), rendering each log-intensity a Gaussian-response BART problem), NOT
Polya-Gamma, with the NB dispersion kappa an explicit estimated parameter. So
Murray is the count-BART precedent but a DIFFERENT augmentation; its existence
means the log-mean-count-BART niche is filled by a non-PG method, and a PG NB
is the augmentation dbarts already speaks (LogisticResponse) rather than a new
gamma-trick engine. `BART` (Sparapani-McCulloch), `bartMachine` and `stochtree`
fit no NB count outcome. `bartisan` (CRAN, 2026-10-28) does: its theta is the
size, any positive number under a gamma(0.01, 0.01) prior, moved by one slice
update of log theta a sweep at width 1, the step taken here too.

**Prior and default, characterized like robust-errors' nu.** As with nu, no BART
sets the precedent and the general-Bayesian convention ESTIMATES the dispersion
under a proper prior. The historical default is the DIFFUSE Gamma(0.01, 0.01)
(Zhou, brms) - but the r likelihood FLATTENS toward the Poisson (large-r) limit,
so a diffuse prior leaves the upper tail data-undetermined, exactly robust-
errors' nu weak-identification pathology, and the ecosystem is moving to a
tail-bounding prior (brms's PC-prior direction). Precision matters here: with a
proper Gamma prior the posterior is ALWAYS proper (conjugacy or the bounded
likelihood guarantees it) - the risk is not impropriety but a posterior that
silently LEANS ON THE PRIOR where the data cannot distinguish r = 30 from
r = 300. The shipped prior is brms's (section 2C). An exponential with rate 0.1 stood in before it; its points beside
other priors', and how it did against them at sizes from .1 to 10, are in
[Decision](../plans/negbin-real-dispersion.md#decision). Estimate r by default; a user may hold it.
BART-specific caveat: under the log-mean model r is orthogonal to the means
(section 1), so the level ridge logit-p had is gone, but r stays weakly
identified when counts are small (the variance mu + mu^2/r is then close to mu)
and at large r: at ordinary counts r = 30 and r = 300 are barely
distinguishable, the posterior there leans on the prior, and the
help says so. A flexible mean also takes up part of the over-dispersion, so an
estimated r reads high at one fixed truth (section 6). SBC cannot show it: it
draws the truth from the model's own prior, and a right sampler passes it
however high r reads elsewhere.

## 4. Surface

**The family is `"nbinom"`,** R's own word for the distribution (`stats::dnbinom`, `rnbinom`). brms and VGAM say
`"negbinomial"` and MASS `"negative.binomial"`. `dbarts()` and `bart()` take it ([`dbarts`](../../R/dbarts.R), [`bart`](../../R/bart.R)), and
the model object's check lists it ([`dbartsModel`](../../R/A_class.R)).

**Response validation.** y is non-negative whole numbers, of any size. The
check is in the numeric-response branch of the family resolution ([`resolveSamplerSpec`](../../R/spec.R)), beside the binary
families' 0/1 test, and refuses anything else by name: the distribution puts no mass off the whole numbers.

**A count is a response shape of its own,** as a K-level response is (docs/design/ordinal.md section 4): R marks the response as a
count, and the bridge takes `"nbinom"` on that shape alone and refuses it by name on every other
([`resolveFamily`](../../src/R_interface_bartcore.cpp)). The chain builds an [`NBResponse`](../../src/bartcore/model.hpp) from the options' shape, under
the residualDf convention: a positive number holds r there, a non-positive one estimates it.

**Offset.** o_i = log(exposure_i), entering the mean multiplicatively (section 1);
a fixed-unit-scale family keeps its zero offset meaningful ([`resolveSamplerSpec`](../../R/spec.R)),
as probit/logistic/ordinal do. The offset enters c (section 1), so an offset
swap with updateScale re-derives c, as a gaussian swap re-derives its range.

**Weights are observation counts** (dec-B563, dec-B569): whole numbers, a weight
of 0 leaving a row out. A row of count w is w rows: its latent is PG(w (y + r),
psi), and its terms in the r step and in c are taken w times
([Family by family](frequency-weights.md#family-by-family)). An exposure belongs in the offset, not in a weight. Weights that are
not whole are refused.

**Prediction / reporting.** type = "bart"/"link" returns the log mean
eta = f + c + o per draw. type = "ev"/"response" returns the mean counts
mu = exp(link), which no longer read r. The r draws are still a first-class
posterior output, the `shape` field (the count analog of gaussian's sigma
and ordinal's thresholds; section 5), which ppd (rnbinom(size = r_s, mu = mu_s))
and loglik (dnbinom at the same pair) read. A drawn k rides `k` (or `sd`), as on
a bart fit. fitted()/predict() mean shapes match the gaussian single-column ev
shape. predict requires keepTrees (the predict.bart guard).

**xbart does not take the family.** Its `family` argument lists gaussian, probit and logistic
([`xbart`](../../R/xbart.R)), so `match.arg` refuses the name; its losses are for those responses, and a loss on counts is not built.

## 5. State and mutation

**r is a scalar state block, read by name.** The response model says whether it carries a shape and whether it draws it
([`carriesShape`](../../src/bartcore/model.hpp), [`NBResponse::drawsShape`](../../src/bartcore/model.hpp)), and reads and
restores it ([`NBResponse::shape`](../../src/bartcore/model.hpp), [`NBResponse::restoreShape`](../../src/bartcore/model.hpp)), as the Student t does its degrees
of freedom. Where r is drawn, a chain's state holds it ([`ChainStateData::shape`](../../src/bartcore/combiner.hpp), NaN where absent) and the bridge writes it
as the block `shape` ([`storeState`](../../src/R_interface_bartcore.cpp)). [`Chain::stateIsValid`](../../src/bartcore/chain.hpp) refuses one that is
not positive, not finite or over 1e15. A state without the block leaves the sampler's own r, and a held r stays as the sampler was given it.

**c rides the existing fit.scale block as (c, c + 1).** The response
transform is state: under updateScale = FALSE it is not recoverable from the
data. [`NBResponse::getScale`](../../src/bartcore/model.hpp) writes the pair and
[`NBResponse::restoreScale`](../../src/bartcore/model.hpp) decodes c = min, an
exact round trip (a midrange encoding such as (c - 1/2, c + 1/2) does not
round-trip for about 1% of values); fitScale stays 1 and never reads the width.
[`Chain::stateIsValid`](../../src/bartcore/chain.hpp) refuses an nbinom state
whose pair is not increasing, which is every state written under logit-p
((0, 0)) and the case the chain's restore would otherwise skip silently. No new
block and no version bump: no state format has shipped.

**Rebuild, never shift.** Whenever c, r or the offset change without an omega
draw - setOffset, restoreScale, restoreLatents - the working response is
REBUILT from omega as kappa_i/omega_i - a_i through the one expression the draw
uses, so creation with an offset and setOffset(updateScale = TRUE) to it are
bitwise the same state.

**omega rides the existing latents slot.** The per-observation PG draws omega_i
are the latents, serialized through the existing `latents` slot exactly as
LogisticResponse's omega does ([`NBResponse::latents`](../../src/bartcore/model.hpp)); latents() returns omega_.data().
**r is restored before the latents.** The
working response is ((y_i - r)/2)/omega_i - a_i, so restoreLatents rebuilds
working from omega AND the current r and c; a restore that installs latents before r
would rebuild against the stale r. [`Chain::setState`](../../src/bartcore/chain.hpp) keeps the order,
and a state round trip tests it. The precisions move on every sweep with omega, so the caches of the leaves' statistics are dropped each sweep
([`Chain::run`](../../src/bartcore/chain.hpp)), the logistic behavior.

**refreshLatents order - r FIRST, then omega (the invariance requirement).**
The pair is drawn at the start of each sweep, ahead of the trees ([The order](latents-first.md#the-order)), after the
step that rescales the leaves and k together where a sweep takes it ([Negative binomial counts](collapsed-scale-move.md#negative-binomial-counts)); the
cycle of blocks is the same, begun at block 2. Per sweep: (1) move r by a step that leaves its conditional given the log means
invariant (section 2A), COLLAPSED over omega: it conditions on (y, f) only and never reads
the omega draws; (2) draw omega_i ~ PG(y_i + r_new, psi_i) at the NEW r, every row afresh, with
psi_i = f_i + a_i at the new log r; (3) rebuild the working response with r_new.
The sweep is then a two-block Gibbs sampler: block 1 draws the trees given
(omega, r, y), block 2 moves (r, omega) given the trees, r by its step and omega
drawn from p(omega | r, f, y), which leaves p(r | f, y) p(omega | r, f, y)
invariant whatever step r takes, as long as the step leaves p(r | f, y) so. What the r step holds fixed is the means, not psi. The reverse order (omega first, then r,
then rebuild) is NOT invariant: omega would carry shape y + r_old while the
tree stage consumes kappa built from r_new - the trees then condition on an
omega that has the wrong distribution given the state they see. The
exact-posterior gate and the joint-distribution check (section 6) run the whole
sweep and would show it. sigma is ignored (fixed
at 1) in all three steps.

**setResponse / setData.** Neither draws omega; the next sweep does (amended 2026-11-05, [The order](latents-first.md#the-order)).
setResponse (same n, new y - the embedded-
Gibbs count swap): KEEP the current r (a slow-moving global the outer sampler
wants persisted across a small y perturbation - the ordinal kept-cutpoints
clause), tally the new counts for the r step, and rebuild working from the omega in force. setData
(n may change): KEEP r, tallying the counts, and at an unchanged number of rows keep each row's omega and rebuild working
from it; at another number every omega starts as a new sampler's does
(the shape is drawn with omega integrated out, so a kept r is a valid state under any data);
a new fixed shape through setModel keeps omega too and rebuilds working under it. A new sampler starts omega at its PG(y+r, 0) mean
(y_i + r)/4 - the LogisticResponse coldStart generalization
([`LogisticResponse::coldStart`](../../src/bartcore/model.hpp), which uses w/4) - so the working response starts deterministic and
the first sweep's draw replaces it; setData recomputes c, setResponse and
setOffset recompute it only under updateScale = TRUE (FALSE, the
embedded-Gibbs default, keeps it, as gaussian keeps its range). setWeights tallies
the counts at the new weights and rebuilds working; setSigmaPrior is a
no-op (sigma fixed); setOffset keeps omega and kappa and rebuilds the working
response under the new anchor.

## 6. Gates

**Exact-posterior gate** ([negbin-exact.R](../../benchmarks/R/negbin-exact.R)). One tree on one predictor of two cells, so the
tree space is a root or one split. The likelihood is closed form in (leaf log mean, r), omega summed out, so the
reference is a quadrature over the leaf log means and, where r is drawn, over log r. It never reads omega, so agreement
holds the latents' draw, the r step and their order in the sweep. Its arms: r drawn on counts of size 5 and of size .4, under a
two-level exposure, with rows of count 1 to 3, and on Poisson counts, where r runs up the prior's tail; r held at 5 and at .6; and rows left out by weight. Each is held on the
cells' mean counts and, where r is drawn, on r's distribution function. The script checks the engine's c against its
formula first. Tolerances bound Monte Carlo and quadrature error and are never widened to pass.

**k's exact gate** ([probit-k-scale-exact.R](../../benchmarks/R/probit-k-scale-exact.R), `nbinom`). One frozen tree with k drawn, r held or drawn:
k, r and the leaves' log means against quadrature, with the step that rescales the leaves and k.

**Joint-distribution check** ([geweke-mc.R](../../benchmarks/R/geweke-mc.R), `family=nbinom-r`). r from its prior, f, omega and y drawn from the model
one way, and by sweeps with y redrawn between them the other. The reference's omega takes unit draws for the whole part of
its shape, which the sampler uses too and tests/cpp's pgunit suite holds to its distribution, and the gamma series for the
fraction, which the sampler does not use. Over ten seeds, 10,000 chains, log r's
rank ecdf is within .006 of uniform, its band .017.

**Calibration** ([sbc.R](../../benchmarks/R/sbc.R), `nbinom`). r from its prior, ranked beside the average mean count and the average log mean at new rows. At
the weekly job's size r's rank ecdf is within .069 of uniform, its band .140. With the Jacobian of log r left out, under the exponential
prior before this one, it was at .163, so the arm saw that fault only just; negbin-exact.R saw it at 4 to 9 times its tolerance, and the joint
check stopped, r having run off. About 1 data set in 3 has r below 1.

**Component tests** (tests/cpp): the density of log r against sums of R's own negative-binomial densities, with offset, mask and
weights ([`testNBShapeDensityMatchesRowSums`](../../tests/cpp/test_model.cpp)); draws of r at fixed means against quadrature ([`testNBShapeDraw`](../../tests/cpp/test_model.cpp)); the prior and its draw; the ratio of
gammas; the order of the sweep and of a restore ([`testNBSweepOrderAndRestore`](../../tests/cpp/test_model.cpp)); the mean and variance of omega.

**Mixing gate.** The exact gate checks the stationary distribution on one tree
and n = 50, which cannot see a chain that never leaves its cold start: logit-p
passed it while frozen. [negbin-mixing.R](../../benchmarks/R/negbin-mixing.R)
fits the default forest with two chains at mu = 8 exp(x1) and true r of .5, 8 and 10, the chains' shapes set apart
at the start (.2 and 50), and requires each chain to move, split-Rhat on r below 1.05, the
truth inside the pooled 99.9% set, and predictive coverage of fresh counts
inside a band sized from a correct sampler; the cells, checks and what each
catches are in the script's header and
[check-shape-fixes.md](../plans/check-shape-fixes.md). It fails under logit-p
and passes under log-mean.

**Recovery below 1.** Run once, on 2026-12-26, under the exponential prior of the time, and not kept as a gate: 300 rows of five uniform predictors, the log mean
log 4 + 1.5 (x1 - .5) + sin(2 pi x2) / 2, 40 data sets a size, 75 trees, 1,000 sweeps of burn-in and 2,000 kept.

| true r | median of the posterior medians (range) | 95% interval holds r | RMSE of the log mean, 500 fresh rows | its 95% intervals' cover |
|---|---|---|---|---|
| .1 | .104 (.082 to .140) | 38 of 40 | .465 | .98 |
| .3 | .308 (.249 to .375) | 39 of 40 | .341 | .99 |
| .75 | .785 (.610 to 1.022) | 36 of 40 | .273 | .99 |

At a size of 8 or 10 with 400 or 500 rows the forest takes up part of the dispersion, and r reads high: of 200 data sets of the
mixing gate's two larger cells, the 95% interval lay above the truth in 37 and below it in none. That is the model's and
not the draw's: on 8 data sets of these cells a sampler that draws r from 13 whole sizes puts r's mean within
1% of what these draws give under its prior, and with the log means held at the truth r's exact posterior is right on both sides. Predictions of
fresh counts do not suffer: 90% intervals cover .90.

**Equivalence.** The `nbinom` and `nbinomlarge` scenarios of [equivalence.R](../../benchmarks/R/equivalence.R) record the
log means, the mean counts and the mean and spread of log r. On r itself one draw of the prior's tail can make a chain's mean, and a comparison passes with
every shape doubled.

## 7. Out of scope, and the doors

- **Zero-inflation / hurdle NB.** A two-component (structural-zero + count) model
  is a multi-forest hurdle (docs/design/multinomial.md machinery; the Neelon ZI/
  hurdle lineage), not a single-forest family. OUT OF SCOPE. The door: once NB
  ships as a count family, a hurdle wrapper composing a binary "at-risk" forest
  with an NB count forest is a coherent follow-up, recorded, not designed here.

- **Poisson.** The r -> infinity limit. Deferred until NB lands (the plan's
  sequencing); a Poisson family is a separate log-mean augmentation (no PG shape
  parameter), revisited after NB. Recorded.

- **Mixed-model NB.** Not dbarts's: multilevel structure is stan4bart's
  ([The decision](retire-grouped-random-effects.md#the-decision)).

- **Real r.** CLOSED: it is the shipped model (section 2, dec-B1068).

- **The default prior of r.** CLOSED: brms's (section 2C, dec-B1087, dec-B1140).

- **Log-mean surface.** CLOSED: it is the shipped model (section 1,
  dec-B170).

The flat C API has the family: `DBARTS_FAMILY_NBINOM`, the creation spec's `shape` (positive holds r, else it is estimated) and the
draws' `shape` ([dbarts.h](../../inst/include/dbarts/dbarts.h)).

Amended 2026-10-11 by [Which rows a prior's scale is read from](response-scale-rows.md#which-rows-a-priors-scale-is-read-from): c is taken over the rows in the
likelihood when the sampler is created (the rows of weight 1 under a 0/1 mask, the mask followed by the
sampler's own re-derivation), every row where those hold fewer than two distinct counts, and is then held.
