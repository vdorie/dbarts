# Negative-binomial count outcomes: design

Status: LANDED 2026-07-18 (b7b4ecb); sections 1, 2A and 3-7 AMENDED by
nbinom-log-mean ([Landing](../plans/nbinom-log-mean.md#landing)), LANDED 2026-10-01 (fdfc1fe4): the forest models the log
mean and r is drawn given the means (dec-B170). Section 4 is also AMENDED by
[front-door](../plans/front-door.md#front-door) S2, LANDED 2026-09-09
(44b3fa6d): shape is not a `bart()`/`dbarts()` formal; it is the
`nbinom(shape = NA)` [`dbartsFamily`](../../R/family.R) constructor's
argument, and `family = "nbinom"` resolves to `nbinom()`'s default. The name
shape for r is nbinom-dispersion-name ([Landing](../plans/nbinom-dispersion-name.md#landing)), LANDED 2026-10-02 (32ea44b2;
dec-B189). Section 2 is REPLACED, and 3 to 7 amended, by negbin-real-dispersion
([Decision](../plans/negbin-real-dispersion.md#decision); dec-B1068, 2026-12-26): r is any positive number.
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
RESOLVED twice: logit-p shipped first (2026-07-18) and was replaced by the
log-mean parameterization (dec-B170, 2026-10-01) after the third whole-branch
review measured that r never moved under logit-p. Both are written down here,
since they share every piece of machinery and differ in what f means and in
what the r step holds fixed.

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
Its prior is exponential with rate 0.1 (mean 10, median 6.9) until the default-prior study rules
([Decision](../plans/negbin-real-dispersion.md#decision)). The first design (2026-07-18) took r whole, held or drawn on 13 sizes from 1 to 50,
since no exact Polya-Gamma draw was known at a shape that is not whole. It could not fit counts of size below 1: at a
true r of .3 and 300 rows the error of the log mean was .86, against .34 now.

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
  none; as r grows it levels off at the Poisson's. The prior is proper at both, so r takes no bound.
- **Why the limit.** While the log means are still far from the counts, at a chain's start or after a swap of the
  counts, the slice reaches hundreds of log units down, and without a limit one draw put r at 1e-10 to 1e-300. A row
  of count 0 then has a working response near 1 / r, and the running total of the fits, kept by adding and taking away
  against it, comes back with an error near 1e-14 / r that stays until the trees are next summed, up to 99 sweeps on:
  log means were off by up to 4. Over nine such starts (new samplers, and counts swapped to all or nearly all 0; 100
  and 1,000 rows, 100 seeds each) the limit leaves a least r of 1e-10 and a largest error of 9e-5, several draws in a
  row having gone down. So a sweep at an r under 1e-6, drawn or held, also ends by summing the trees
  ([`workingResponseIsFar`](../../src/bartcore/model.hpp)), which leaves 3e-8.
- **One evaluation** costs a log-gamma for each distinct positive count, tallied when the counts, their weights or the
  rows in change, and a product or two a row ([`LogProductSum`](../../src/bartcore/logsum.hpp)). From r = 100 the ratio of
  gammas is taken from Stirling's series, which does not lose the digits the difference of two log-gammas would
  ([`LogRisingRatio`](../../src/bartcore/model.hpp)).
- **The prior** is stated once, with its draw, the start of a chain (8) and the r at which the cost of a weighted count is
  bounded, 138, which the prior passes with chance 1e-6 ([`NBShapePrior`](../../src/bartcore/model.hpp)).

### 2B: the Polya-Gamma draw where r is not whole

omega_i ~ PG(w_i (y_i + r), psi_i) at every r, held or drawn. The whole part of the shape is a sum of PG(1, psi_i) units and
the fraction one exact rejection draw ([The per-row rule](approximate-draws.md#the-per-row-rule), [`selectLatentDraw`](../../src/bartcore/pgdraw.hpp)). Nothing in the family is approximate.

Where r is drawn it moves on every sweep, so an omega in force was drawn at another r and is no draw from the new
conditional: every row is drawn fresh on every sweep, again after a comparison that rounding cannot settle
([`PolyaGammaRows::drawFresh`](../../src/bartcore/pgrows.hpp)). The accept-or-keep step for large shapes is then never taken; at a held r it is.

### 2C: what it costs

`bart()` at its defaults, one chain, one thread, 5 columns, r drawn, against the design before on x86-64 (Zen 2; the
machine shared):

| rows | mean count | times as long |
|---|---|---|
| 200 | 3 | 1.5 |
| 1,000 | 3 | 2.2 |
| 10,000 | 3 | 3.0 |
| 1,000 and 10,000 | 100 | 1.1 |

These are from before a faster draw of the fraction, which is being worked on and moves no draw. At small counts most of the
rise is that draw, one a row; the step on r is under a tenth of a sweep. A held r that is not whole pays for the fraction as well, and a held whole
one costs what it did. At mean counts near 10,000 the rise is 2 to 4 times, since rows that the accept-or-keep step
took are now drawn fresh.

### 2D: considered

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
(section 2B). Cost side: summing units is O(y_i + r) per observation, and at a held
r the accept-or-keep step takes over at large shapes.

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
r = 300. The stand-in is exponential with rate 0.1, whose 99 percent point is 46: the
tail that brms's prior carries to near 40,000 is also what the cost of a sweep
grows with. Its points beside other priors', and how it did against them at sizes
from .1 to 10, are in [Decision](../plans/negbin-real-dispersion.md#decision). Estimate r by default; a user may hold it.
BART-specific caveat: under the log-mean model r is orthogonal to the means
(section 1), so the level ridge logit-p had is gone, but r stays weakly
identified when counts are small (the variance mu + mu^2/r is then close to mu)
and at large r: at ordinary counts r = 30 and r = 50 are barely
distinguishable, the posterior there leans on the prior, and the
help says so. A flexible mean can still absorb part of the over-dispersion at
small n; the SBC arm at n = 150 is where that would show.

## 4. Surface

**Family value: `family = "nbinom"` (recommend).** The plan's choice, and it
matches R's own distribution vocabulary - `stats::dnbinom`/`rnbinom` - the same
token dbarts otherwise leans on. The ecosystem alternatives are `"negbinomial"`
(brms, VGAM) and `"negative.binomial"` (MASS); `"negbin"` (the task's working
name) is an abbreviation no major package uses. Recommend `"nbinom"` for the
R-core `dnbinom` alignment; `"negbinomial"` is the runner-up if brms-alignment is
valued over R-core. Added to the dbarts and bart2 family vectors ([`dbarts`](../../R/dbarts.R),
[`bart2`](../../R/bart.R)) and to the A_class whitelist ([`dbartsModel`](../../R/A_class.R)).

**Response validation.** y must be non-negative integers. The check belongs in
the numeric-response branch of the family resolution ([`resolveSamplerSpec`](../../R/spec.R), where
the binary families run their 0/1 test): a "nbinom" arm beside the binary check,
refusing a non-integer or negative response by name with a message like
`family "nbinom" requires a non-negative integer (count) response`. This is a
REQUIREMENT, not a nicety: the NB pmf puts zero mass on non-integers. Unlike the binary check, counts are
unbounded, so validation is integrality + non-negativity, not a two-value test.

**A third response-shape channel (the ordinal precedent).** resolveFamily
([`resolveFamily`](../../src/R_interface_bartcore.cpp)) branches on control.responseIsBinary and
control.numOrdinalCategories; a count response is neither, so - exactly as ordinal
added a K-level channel (docs/design/ordinal.md section 4) - NB needs a `count`
response-shape flag plumbed through ParsedControl beside responseIsBinary, with
resolveFamily accepting `"nbinom"` only on that shape and refusing it by name
everywhere else. The engine enum gains ResponseFamily::nbinom (shipped under
that name, not the "negbin" this note originally proposed;
[`ResponseFamily`](../../src/bartcore/model.hpp)),
and the chain family switch ([`Chain::Chain`](../../src/bartcore/chain.hpp)) a case constructing
NBResponse(y, offset, numObservations, rSpec), with the r spec (the residualDf
convention: a positive number holds r there, a non-positive one estimates it) threaded through the options struct as
residualDf and numCategories are ([`fillOptions`](../../src/sampler_build.cpp)).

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

**xbart refusal.** xbart's mechanism is match.arg over its family
vector `c("auto", "gaussian", "probit", "logistic")` ([`xbart`](../../R/xbart.R), matched at
[`xbart`](../../R/xbart.R)): omitting "nbinom" from the vector makes match.arg itself the refusal,
BEFORE resolveClassificationFamily ([`xbart`](../../R/xbart.R)) ever sees the value - and its losses
are misclassification/continuous, so a count loss (NB deviance / log-loss) is a
separate xbart pass. The refusal is the vector-omission mechanism, the
ordinal precedent.

## 5. State and mutation

**r in a new by-name scalar state block - the resid.df pattern EXACTLY.** Add the
virtual trio carriesR() / r() / restoreR() to ResponseModel (default false / 0 /
no-op - retired: shipped as shape() / restoreShape() and a fixed fact of the kind,
[`carriesShape`](../../src/bartcore/model.hpp), instead, [`NBResponse::shape`](../../src/bartcore/model.hpp), [`NBResponse::restoreShape`](../../src/bartcore/model.hpp)), mirroring
[`carriesResidualDf`](../../src/bartcore/model.hpp) / residualDf() / restoreResidualDf()
([`TResponse::residualDf`](../../src/bartcore/model.hpp), [`TResponse::restoreResidualDf`](../../src/bartcore/model.hpp)). r is a scalar, so it needs no length (the residualDf
analog, not the thresholds vector analog), and any positive number up to 1e6 is one.
ChainStateData gains a scalar field near its residualDf field, named
`shape` as shipped (retired: proposed as `r`; [`ChainStateData::shape`](../../src/bartcore/combiner.hpp), NaN
marking absent);
getState writes it when carriesR() ([`Chain::getState`](../../src/bartcore/chain.hpp), the residualDf line);
stateIsValid refuses an NB state with a non-finite/non-positive r
([`Chain::stateIsValid`](../../src/bartcore/chain.hpp)); setState restoreR()s it ([`Chain::setState`](../../src/bartcore/chain.hpp)). The bridge adds a
SLOT_SHAPE enum (retired: renamed from SLOT_R) + name to slotNames
([`storeState`](../../src/R_interface_bartcore.cpp)), a
conditional write when finite ([`storeState`](../../src/R_interface_bartcore.cpp), the resid.df line), and a by-name
read tolerating absence ([`setState`](../../src/R_interface_bartcore.cpp)). Old states omit the slot and load
unchanged - the whole point of the additive by-name block; no
state-format-version bump (additive, per the [`stateFormatVersion`](../../src/R_interface_bartcore.cpp) rule).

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
**Restore-ordering REQUIREMENT: restoreR runs before restoreLatents.** The
working response is ((y_i - r)/2)/omega_i - a_i, so restoreLatents rebuilds
working from omega AND the current r and c; a restore that installs latents before r
rebuilds working against the stale r. setState must sequence the r block ahead
of the latents block (or restoreLatents must be the sole working-rebuild site
and restoreR must re-trigger it); this ordering is a stated contract of the
implementation, tested by a state round-trip. workingWeightsVaryPerSweep() is
true (per-sweep omega), dropping the sufficient-statistic caches each sweep
([`Chain::run`](../../src/bartcore/chain.hpp)), the logistic behavior.

**refreshLatents order - r FIRST, then omega (the invariance requirement).**
The pair is drawn at the start of each sweep, ahead of the trees ([The order](latents-first.md#the-order)); the cycle of blocks is the
same, begun at block 2. Per sweep: (1) move r by a step that leaves its conditional given the log means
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
(n may change): start omega as a new sampler does and KEEP r, tallying the counts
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
two-level exposure, and with rows of count 1 to 3; r held at 5 and at .6; and rows left out by weight. Each is held on the
cells' mean counts and, where r is drawn, on r's distribution function. The script checks the engine's c against its
formula first. Tolerances bound Monte Carlo and quadrature error and are never widened to pass.

**Joint-distribution check** ([geweke-mc.R](../../benchmarks/R/geweke-mc.R), `family=nbinom-r`). r from its prior, f, omega and y drawn from the model
one way, and by sweeps with y redrawn between them the other. The reference's omega takes unit draws for the whole part of
its shape and the gamma series for the fraction, which the sampler does not use. Over ten seeds, 10,000 chains, log r's
rank ecdf is within .013 of uniform, its band .017.

**Calibration** ([sbc.R](../../benchmarks/R/sbc.R), `nbinom`). r from its prior, ranked beside the average mean count and the average log mean at new rows. At
the weekly job's size r's rank ecdf is within .046 of uniform, its band .140; with the Jacobian of log r left out it is at .142, so the arm
sees that fault only just, where the joint check and negbin-exact.R see it plainly. About 1 data set in 10
has r below 1, so that region is negbin-exact.R's to hold.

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

**Recovery below 1.** Run once, on 2026-12-26, and not kept as a gate: 300 rows of five uniform predictors, the log mean
log 4 + 1.5 (x1 - .5) + sin(2 pi x2) / 2, 40 data sets a size, 75 trees, 1,000 sweeps of burn-in and 2,000 kept.

| true r | median of the posterior medians (range) | 95% interval holds r | RMSE of the log mean, 500 fresh rows | its 95% intervals' cover |
|---|---|---|---|---|
| .1 | .104 (.082 to .140) | 38 of 40 | .465 | .98 |
| .3 | .308 (.249 to .375) | 39 of 40 | .341 | .99 |
| .75 | .785 (.610 to 1.022) | 36 of 40 | .273 | .99 |

At a size of 8 or 10 with 400 or 500 rows the forest takes up part of the dispersion, and r reads high: of 90 data sets of the
mixing gate's two larger cells, the 95% interval lay above the truth in 15 and below it in none. That is the model's and
not the draw's: on 8 of those data sets the sampler before this one, whose sizes were 13 whole numbers, puts r's mean within
1% of what these draws give under its prior.

**Equivalence fixture and neutrality.** A NEW scenario in
benchmarks/R/equivalence.R (count response, family = "nbinom") recording the NB
channels: mean counts, r draws, and the omega latents. Existing anchors are
untouched - NB is a new family behind a new enum value and a new response-shape
flag, adds NO draw to any existing family's stream, and does not touch the
gaussian/probit/logistic paths - so the frozen baselines and every RNG-locked
snapshot stay stable; the neutrality trail is verified by re-running
equivalence.R compare and expecting IDENTICAL draws for the existing families (no
re-record), the robust-errors and ordinal precedent.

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

- **The default prior of r.** The exponential stands in until the default-prior
  study rules, and there is no argument for it until then.

- **Log-mean surface.** CLOSED: it is the shipped model (section 1,
  dec-B170).

- **dbarts.h exposure.** NONE in v1, the robust-errors / ordinal precedent. The
  flat C API (inst/include/dbarts/dbarts.h) is unchanged; NB is reachable only
  through the R surface and the internal bartcore .Call path, so no LinkingTo
  consumer (stan4bart) sees an ABI change. Door: a future dbarts.h entry could
  expose the count family for embedded use, deferred until demand.

Amended 2026-10-11 by [Which rows a prior's scale is read from](response-scale-rows.md#which-rows-a-priors-scale-is-read-from): c is taken over the rows in the
likelihood when the sampler is created (the rows of weight 1 under a 0/1 mask, the mask followed by the
sampler's own re-derivation), every row where those hold fewer than two distinct counts, and is then held.
