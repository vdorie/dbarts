# Discrete Bayesian Additive Regression Trees Sampler Specification

Resolves the `control`/`model`/`data` triple and family token that
describe a sampler, without constructing one. Intended for packages that
embed dbarts - in particular `LinkingTo: dbarts` packages that build a
sampler in R from the returned pieces and hold its handle for the C API
in `dbarts.h` - and that supply their own design matrix.

## Usage

``` r
dbartsSpec(
    data, control = dbarts::dbartsControl(),
    power = 2, base = 0.95, split.probs = NULL, leaf.prior = normal,
    proposal.probs = c(
        birth_death = 0.6, swap = 0, change = 0.4, perturb = 0,
        rule_gibbs = 0, birth = 0.5),
    monotone = NULL, interactions = NULL, blocks = NULL,
    variance = NULL,
    forests = NULL, n.trees = NULL,
    sigest = NULL, seed = NULL,
    family = c("auto", "gaussian", "student", "probit", "logistic", "aft",
               "multinomial", "ordinal", "nbinom"),
    weights.type = NULL,
    survival = NULL, active = NULL, tree.prior = NULL,
    parentEnv = parent.frame(), ...)
```

## Arguments

- data:

  A `dbartsData` object, as built by
  [`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md).
  Unlike
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md), this
  function does no response ingestion of its own: the response must
  already be materialized. A data object carrying an \\n \times K\\
  `counts` matrix resolves to `family = "multinomial"` even from
  `"auto"` - the slot IS the declaration - and is refused under any
  other family. Where `family = "auto"` resolves, the family is reported
  in a one-line message when `control` was built with `verbose = TRUE`;
  this function has no `verbose` argument of its own.

- control, power, base, split.probs, tree.prior, leaf.prior,
  proposal.probs, monotone, interactions, blocks, variance, forests,
  n.trees, sigest, seed, family, weights.type, ...:

  As in [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md)
  (except that `proposal.probs`, the control's setting, is still
  accepted here as it is at
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md): it is
  used, with a deprecation warning, is refused beside a `control` whose
  own call named it, and does not reach a forest that states its own),
  including the frozen `proposal.probs` mixture - all five structural
  probabilities zero, which proposes no structure and draws only the
  leaf values, `sigma` and the family's latents. The prior arguments are
  evaluated in dbarts's own prior vocabulary, so bare expressions such
  as `normal(k = chi(1.25, Inf))` resolve regardless of what the caller
  has attached; so do the forest constructors inside `monotone`,
  `interactions`, `blocks`, `variance` and `forests`, evaluated in
  `parentEnv` (see
  [`dbartsForests`](https://vdorie.github.io/dbarts/reference/dbartsForests.md)).
  The residual prior rides `family` here as everywhere
  (`family = gaussian(sigma = chisq(df, quant))`); the 0.9-x spellings
  `resid.prior`, `sigma` and `node.prior` were never arguments of this
  function and are refused by name, naming
  `family = gaussian(sigma = )`, `sigest` and `leaf.prior` respectively.
  A [`forest`](https://vdorie.github.io/dbarts/reference/forest.md)'s
  `basis` is read against `data` as
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) reads
  one beside a data object: a name is read from the frame the object
  keeps, or from the columns it holds, its predictors and response and a
  sampler's bases by the text each was written as, and otherwise where
  [`forest()`](https://vdorie.github.io/dbarts/reference/forest.md) was
  called; a value has one entry for each row the object was handed,
  before its `subset` and `na.action`, and is cut with them. The list
  states the forests in full: what the data object held is replaced, a
  forest keeping a held basis by writing it as it was written, with its
  recorded scale, and no list, or a list of one forest with no basis,
  gives one forest. `family`'s eight-token vocabulary is narrower than
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md)'s by
  design - multinomial's K-forest engine and `hurdle.lognormal`'s
  two-sampler composition build through
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md), never
  through this construct-only bypass; the wider set lives there.

- survival:

  For `family = "aft"` only: a vector of per-observation status codes, 1
  for an observed event and 0 for a right-censored observation, with the
  response holding log event/censoring times.
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) reads
  this off a `Surv` or two-column response; a caller supplying log-times
  directly supplies it here. `NULL` for every other family.

- active:

  Rows to switch off from the start: 0 or 1 for each row of `data`, 0
  switching the row off, with the meaning and checks of the sampler's
  `setActiveRows`. A row that is off stays in the data but not in the
  likelihood. The starting sigma is estimated from the rows that are on,
  and a sampler built from the list reads its other starting values from
  those rows too
  ([`dbartsSampler-class`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)).
  `NULL` keeps the mask `data` already carry, as a sampler's data do. A
  vector replaces that mask, and all ones switches every row on. A
  number given as `sigest` is used as it is. Where the rows that are on
  hold fewer than two distinct values of the response, a gaussian,
  Student-t, aft or negative binomial fit uses every row instead, with a
  warning. Where a `linear` leaf, or a forest on a numeric column that
  states no `sd`, also has to use every row, `new("dbartsSampler", ...)`
  warns again for those numbers.

- parentEnv:

  The environment in which the prior and forest constructor arguments
  are evaluated; defaults to the caller's frame, which is almost always
  what is wanted. Pass explicitly when forwarding arguments from another
  function.

## Details

[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) does two
separable things: it ingests a formula or a pair of matrices into a
`dbartsData`, and it then resolves that data into a full sampler
specification - choosing the response family, coding the response,
applying the family's weight policy, estimating a starting `sigma`,
parsing the priors, and recording on the model and data the
monotonicity, interaction and block constraints, the forests and a
variance forest, the residual degrees of freedom, and the survival
status.
[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)
exposes the first half. This function exposes the second, and returns
the pieces rather than a sampler.

Both entry points call the same resolution on the `dbartsData` they end
up with, so a sampler built from this function's output draws the same
samples as the equivalent
[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) call
given the SAME data object. The two can still resolve a given family
differently, because
[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) performs
its own response ingestion first - coding a factor response into a count
matrix, for instance - while this function does none: a call this
function refuses for the raw response
[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) can
still accept, by ingesting it into the shape this function requires.

### Use with the C API

The `family` element of the returned list names the family the sampler
is built with, and the `dbarts_family` value `dbarts_sampler_getInfo`
reports for it (`"gaussian"` names `DBARTS_FAMILY_GAUSSIAN`, and so on).
`"auto"` asks this function to dispatch on the shape of the response,
which is correct for `"gaussian"`, `"probit"`, and `"ordinal"` - each is
inferable from the response coding or from an attribute - but is *wrong*
for `"aft"` and `"logistic"`, which are indistinguishable by shape from
`"gaussian"` and `"probit"` respectively, and for `"nbinom"`, which is
never inferred (a count vector resolves to `"gaussian"`). Name the
family and the question does not arise.

### Differences from dbarts()

`sigest` defaults to `NULL`, which like `"auto"` estimates the starting
sigma from the data's response, as
[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) does: a
starting estimate or response scale a sampler wrote into the data object
is not read, since a new fit is a new model (use the sampler's `copy()`
for the same model again). A number states it, and `"dense"` or
`"sparse"` names the routine. An explicit `NA` for `sigest` is a missing
value and is refused. Cut points are taken from `control` only when the
data does not already carry resolved per-column counts.

Families that require ingestion this function does not perform are
unavailable: `"hazard"` needs person-period expansion, and
`"hurdle.lognormal"` describes more than one sampler. `"multinomial"` is
in this function's own vocabulary, but only for a `data` object whose
response is already an \\n \times K\\ `counts` matrix (see `data` above,
and
[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)'s
`counts` argument); given a factor-coded or plain numeric response
instead, it is refused with a message naming the counts route, even
though [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md)
accepts the same factor by coding it into that shape first.

## Value

A list with components

- control:

  a `dbartsControl`, holding the run settings; its `n.trees`,
  `useQuantiles` and `binary` are copies of the model's and the data's,
  which a sampler built from the list writes on it.

- model:

  a `dbartsModel`, carrying the parsed priors, each forest's record and
  the variance forest's, the category count, the shape setting, the
  hazard periods, the resolved `weights.type` (never `NA`), and any
  monotone, interaction, block, and residual-degrees-of-freedom
  attributes.

- data:

  a `dbartsData`, with the response coded, `sigma` resolved, and the
  censoring status and quantile rule recorded. Its weights slot holds
  the fit's weights, a `"probit"`, `"ordinal"` or `"nbinom"` fit's 0/1
  weights among them, as given, so
  `new("dbartsSampler", spec$control, spec$model, spec$data)` makes the
  sampler `dbarts` makes: the response's scale, a count fit's center, a
  `linear` leaf's covariate centers and scales and a numeric forest's
  default `sd` are read over the rows the weights keep, and the two are
  [`identical()`](https://rdrr.io/r/base/identical.html) in the stored
  state and every array `run()` returns from the same seed. A mask given
  as `active` is carried on the data and composes with the weights, a
  row being in when its weight is positive and the mask keeps it. In a
  binary fit the response of a row that is out is taken as 0 where it is
  neither 0 nor 1; give the row its response with `$setResponse` before
  a sampler made from the list takes it in. Where the rows the weights
  and the mask keep hold fewer than two distinct values of the response
  in a gaussian, Student-t, aft or negative binomial fit, and a `linear`
  leaf or a forest on a numeric column that states no `sd` takes numbers
  from those rows too, that route warns twice, here for the response's
  scale and center and at creation for those and the leaf's or the
  column's numbers, where `dbarts` warns once.

- family:

  the resolved family token, never `"auto"`.

## See also

[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md),
[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md),
[`dbartsControl`](https://vdorie.github.io/dbarts/reference/dbartsControl.md),
[`dbartsPriors`](https://vdorie.github.io/dbarts/reference/dbartsPriors.md)

## Examples

``` r
f <- function(x) {
    10 * sin(pi * x[,1] * x[,2]) + 20 * (x[,3] - 0.5)^2 +
      10 * x[,4] + 5 * x[,5]
}

set.seed(99)
sigma <- 1.0
n     <- 100

x  <- matrix(runif(n * 10), n, 10)
Ey <- f(x)
y  <- rnorm(n, Ey, sigma)

data <- dbartsData(x, y)
control <- dbartsControl(n.chains = 1L, n.samples = 20L, n.burn = 10L, updateState = FALSE)

## an ordinary specification, then the sampler it describes
spec <- dbartsSpec(data, control = control, n.trees = 25L)
spec$family
#> [1] "gaussian"

sampler <- new("dbartsSampler", spec$control, spec$model, spec$data)
samples <- sampler$run()

## additive-only fit, monotone in the fourth predictor
constrained <- dbartsSpec(data, control = control,
                          interactions = interactions(max.order = 1L),
                          monotone = c(rep(0, 3), 1, rep(0, 6)), n.trees = 25L)
constrained$model@interaction.max.order
#> [1] 1
```
