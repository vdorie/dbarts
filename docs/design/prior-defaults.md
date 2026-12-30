# Prior defaults

Status: reference, current. Documents shipped defaults as-is; not a design
proposal and carries no landing date - update in place whenever a default
changes.

Every default on the current surface, its source, and what it interacts
with. Values are unchanged from BayesTree/BART/dbarts history; this is a
record, not a re-derivation.

## k (leaf-prior scale)

Continuous responses default to 2 (`dbartsPriors$normal()`, `bart2`);
`bart` matches it verbatim. CGM's argument: the leaf prior is
`N(0, sigma_mu^2)` with `sigma_mu = 0.5 / (k sqrt(m))` for `m` trees.
Summed over the forest, `Var(f(x)) = m sigma_mu^2 = 0.25 / k^2`
independent of `m`, so `k` prior standard deviations of `f(x)` always
span the coded response range `[-0.5, 0.5]`; `k = 2` puts that range at
roughly a 95% prior interval. Binary responses (probit/logistic) default
instead to the `chi(1.5, 2)` hyperprior - an empirical choice, proper,
not independently derived. See "Response scaling" below for the
interaction with the response transform and `leaf.scale`.

## power, base (tree prior)

2 and 0.95. CGM's empirical recommendation for the split-probability
decay `base * (1 + depth)^-power`, tuned in their experiments to favor
shallow trees without forbidding deeper ones. Not derived; adopted as-is
across BayesTree/BART/bartMachine/dbarts.

## df, quant (residual variance prior, `chisq()`, `family = gaussian(sigma = )`)

3 and 0.9. CGM's calibration: the inverse-chi-squared prior's scale is
picked so a rough sigma estimate sits at the `quant` quantile with
`df` degrees of freedom - an aggressive default (substantial prior
mass below the naive estimate), not a derived one. The engine's
`ChiSquaredScalePrior` (`src/bartcore/model.hpp`) inherits the mechanics
verbatim from the classic engine; the calibration itself is CGM's.

## leaf.scale (latent reference range)

3.0 for probit - a bare anchor (no formula ties it to anything else; it
is simply the assumed spread of the latent index), inherited unchanged
from the classic engine. Logistic's `pi * sqrt(3)` is mechanically
derived from it: multiply by the ratio of the logistic and normal latent
standard deviations (`(pi / sqrt(3)) / 1`), so the logistic leaf prior
spans the same number of latent standard deviations as probit's rather
than picking an independent constant (`R/dbarts.R`, `leaf.scale`
assignment).

## n.trees

75 (dbarts's own historical default, `dbartsControl`); BayesTree's and
`bart`'s default is 200. Both are unargued round numbers; `k`'s
derivation above holds for either since `sigma_mu` is defined in terms
of `m`.

## dart update.delay

Half of `n.burn`. The BART package's "startdart" convention: hold the
Dirichlet split-probability update until the forest has had time to
become informed by the data, because a cold, uniform-probability forest
under an immediately-sampled concentration is bistable.

## Response scaling

Continuous responses are range-scaled: `y` (net of offset) is mapped to
`[-0.5, 0.5]` by its observed min/max, and every other constant above is
calibrated against that anchor. This is the convention of the entire
BART software lineage (BayesTree, BART, bartMachine), which is what lets
`k` (and `sigma_mu = 0.5 / (k sqrt(m))`) transfer across packages and
papers without re-derivation; changing it would invalidate every
cross-package comparison at once.

The known failure mode is outlier sensitivity: two extreme `y` values
stretch the range and compress the effective leaf prior for everything
else. bartMachine's JSS paper names the same issue and recommends the
fix dbarts offers no automation for: log-transform or winsorize extreme
values before fitting. The in-package alternative is the `chi(1.5, 2)`
hyperprior on `k` (default for binary responses, available for
continuous ones too via `leaf.prior = normal(chi(1.5, 2))`) - letting
the leaf scale adapt some of the outlier's effect away rather than
letting a fixed `k` absorb it.

Because the data's scale is fixed at creation under a k-named prior, a Gibbs sampler
that swaps `y` or the offset between draws (the `dbartsSampler` use
case) would otherwise let the effective prior drift as the range
changes. `setResponse` and `setOffset` both take `updateScale` (default
`FALSE`): locked reuses the scale fixed at creation, so ordinary
sampling and between-draw substitution never drift; `updateScale =
TRUE` re-anchors and is documented as burn-in only, since re-anchoring
mid-run makes fits across iterations no longer comparable.

## Naming the leaf prior: k or sd

Locking the scale is not the same as choosing it. A composed model -
one whose driving R program hands the sampler latents, residuals or
another block's offsets - still inherits whatever spread the
CONSTRUCTION vector implied, which is an accident of how the outer loop
was initialized rather than a modeling statement. So the leaf prior is
named one of two ways, never both: `k`, relative to the scale the data
fixes (a number, or a distribution on k, `chi(df, scale)` or
`halfcauchy(scale)`), or `sd`, the
prior sd of the forest total's leaf parameter on the scale the family's
forest fits (a number, or a distribution on the sd itself,
`invchi(df, scale)`, `halfcauchy(scale)` or `halft(df, scale)`). For the constant leaf `sd` is the prior sd of
f(x); for linear leaves it is each coefficient's, per standardized
covariate.

Only the ratio of k.scale to k enters a draw distribution. Under k ~ s
chi_df the spread is (k.scale / s) / chi_df, a scaled inverse chi on the
sd, so a named k.scale and the k hyperprior's scale are not separately
identified: `chi(df, s)` is `invchi(df, k.scale / s)`, and
`chi(df, Inf)`, the improper sd^-(df + 1), is `invchi(df, 0)`. A half-t
of scale A on the sd puts (k / q)^2 at F(df, 1), q = k.scale / A, which is
a half-Cauchy of scale q on k at df 1 and no half-t on k at any other df:
so `halfcauchy()` goes on either and `halft()` on the sd alone (dec-B1143).
Each sweep draws the scale of a chi prior given k, then k given that scale
([half-cauchy-leaf-prior.md](../plans/half-cauchy-leaf-prior.md)); nothing
but k is kept.

No default uses a half-Cauchy or a half-t. In the study of the count
default (dec-B1086) `halfcauchy()` against `chi(1.5, 2)` had 50 to 71
percent less error in the expected counts where the predictors explain
nothing, 36 percent with very scattered counts. Where they explain a little
its 95 percent intervals covered 91 percent at 100 rows, against 97, and
0.5 percent of its fits passed every convergence check at the default
length, against 9. Only the half-Cauchy has been compared with `chi()`; no
half-t has.

A named sd is sugar over k (dec-B416; [leaf-scale-rules.md](leaf-scale-rules.md)). k.scale is the data's
under every spelling, and the engine holds the named sd and states it as k against that scale: `sd = x` runs
as k fixed at k.scale / x, and a prior of scale c on the sd as the same prior on k at scale k.scale / c
(`invchi(df, c)` as k ~ chi(df, k.scale / c)), started at k.scale / c, so the
chain starts at the named spread; `invchi(df, 0)` names no scale and runs as chi(df, Inf). The binary default
and the k spellings reach the engine as written. The dbartsModel keeps its encoding of a named sd - the slot
`prior.scale` at twice the sd (NA under a k-named prior) beside a reference k of 2 - which the bridge divides
back to the sd, exactly.

A named sd is absolute. The engine restates it wherever the response transform moves
([`Chain::translateNamedSd`](../../src/bartcore/chain.hpp)): a fixed k and the scale of k's prior are rewritten
against the new k.scale, through R and through the flat C entries alike, while a k moves with the data. A
drawn k is state and is never restated, so a drawn sd's current value lags with the leaves at a re-anchor
until its next draw (dec-B417). A `$setLeafPrior` write into a drawn prior keeps each chain's spread
in force at the call, from a fixed or a drawn prior in either spelling
(dec-B356, dec-B369, dec-B392, dec-B393): no prior moves k.scale, so k is not touched and the new prior acts
from the next draw of k; a fixed k or sd stated sets the spread as written. `setModel` keeps a drawn k the
same way. The reader reports in the terms the prior was named in: `prior.sd`,
the sd distribution in force while k is drawn, and k relative to the data's
scale, reported as `k.scale` ([`reportLeafPrior`](../../R/dbarts.R)); a fit named by an sd
hyperprior carries draws of the sd in place of k. The two-forest and
multinomial models have their own calibration maps and refuse a named
sd rather than drop it, as does a hurdle fit, whose two parts are on
different scales.
