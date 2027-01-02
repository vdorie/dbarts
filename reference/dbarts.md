# Discrete Bayesian Additive Regression Trees Sampler

Creates a sampler object for a given problem which fits a Bayesian
Additive Regression Trees model. Internally stores state in such a way
as to be mutable.

## Usage

``` r
dbarts(
    formula, data, test, subset, weights, offset, offset.test = offset,
    verbose = FALSE, n.samples = 800L,
    power = 2, base = 0.95, split.probs = NULL, leaf.prior = normal,
    monotone = NULL,
    interactions = NULL,
    blocks = NULL,
    variance = NULL,
    forests = NULL, n.trees = NULL,
    control = dbarts::dbartsControl(), sigest = NULL, seed = NULL,
    factors = c("categorical", "indicators"),
    n.cuts = NULL, useQuantiles = NULL,
    family = c("auto", "gaussian", "student", "probit", "logistic", "aft",
               "multinomial", "ordinal",
               "nbinom", "hazard", "hazard.probit", "hazard.logistic"),
    weights.type = NULL,
    na.action = dbarts::na.keepPredictors,
    sigma = NULL, node.prior = NULL, tree.prior = NULL, ...)
```

## Arguments

- formula:

  An object of class [`formula`](https://rdrr.io/r/stats/formula.html)
  following an analogous model description syntax as
  [`lm`](https://rdrr.io/r/stats/lm.html). As in `lm`, an
  [`offset()`](https://rdrr.io/r/stats/offset.html) term is added to
  `offset` and is evaluated on `test` (see `offset.test`), and a
  data-dependent term such as
  [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html) or
  [`scale()`](https://rdrr.io/r/base/scale.html) is rebuilt on `test`
  and on `predict`'s `newdata` from the training values, as
  [`predict.lm`](https://rdrr.io/r/stats/predict.lm.html) rebuilds it.
  Any other term whose value in a row depends on the other rows, such as
  `cut(x, 4)`, `rank(x)` or `I(x - mean(x))`, is fitted but has no value
  for new rows, which would be given other values than the training rows
  were: `predict` and `test` stop and name it. To predict, add it to
  `data` as a column and fit again, or, for a center and scale, use
  `scale(x)`. To find such terms, each term is computed again on two
  parts of the rows; that finds most of them, not every one. Nor has a
  term a value for new rows that takes one for each training row from
  somewhere else, such as `rates$v` or `with(rates, v)`.
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) warns of
  both kinds before a fit that keeps its trees. For a variable of the
  formula that is not a column of `data`, see `newdata` in
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md). A
  function you wrote may be used in a term, `bmi(weight, height)`, or in
  `offset`: the values it returns are the column that the trees split
  on, and it is run again on new rows. What it reads from elsewhere,
  such as a variable of the workspace, has to be there then, in a new
  session too. A fit stores its terms, and the `offset` expression, with
  the functions and constants that they use and without the environment
  they were written in. A function that was made inside another function
  brings that function's variables with it, which can make a saved fit
  large. For backwards compatibility, can also be the
  [`bartBT`](https://vdorie.github.io/dbarts/reference/bartBT.md) matrix
  `x.train`, whose integer and logical values are taken as numbers, as
  in a data frame, including a sparse `Matrix::dgCMatrix` (any other
  sparse `Matrix` class, or a `sparseVector` as one column, is converted
  to one, and a dense `Matrix` is taken as a plain matrix): its columns
  enter as ordinal predictors, sufficiently sparse columns are stored in
  a compact rank-bitmap layout instead of being expanded, and the
  predictor-mutation surface accepts both whole-matrix replacement,
  `setPredictor(x)`, and the column-granular
  `setPredictor(x, column = j)`, which replaces a sparse column whole; a
  replaced sparse-backed column stays sparse, storing only the
  replacement's nonzeros, and a replacement's sparse columns are never
  expanded. A sparse column cannot be replaced a few rows at a time;
  replace the whole column. `setData` takes sparse and dense predictors
  alike. A `leaf.prior = linear()` leaf takes a sparse column as its
  covariate, in training and in test rows, with the fit of the same
  values stored dense. A sparse or data-frame test set stays resident
  (rank-bitmap or dense per column, the same rule as training) rather
  than densifying at ingestion - a test set of any other sparse `Matrix`
  class, such as a `dgTMatrix`, as the `dgCMatrix` it holds - and
  `predict` and `getTrees(newdata = )` route its rows through the trees
  off that storage rather than densifying it either. A data frame may
  mix ordinary columns with
  [`Matrix::sparseVector`](https://rdrr.io/pkg/Matrix/man/sparseVector.html)
  or `dgCMatrix` columns (assign them into the frame; they do not
  survive `data.frame(...)` or
  [`I()`](https://rdrr.io/r/base/AsIs.html)): sparse columns behave as
  in an all-sparse design, while dense columns keep categorical splits.
  A
  [`sparseFactor`](https://vdorie.github.io/dbarts/reference/sparseFactor.md)
  column is accepted here (the x/y, data-frame path) exactly as the
  other sparse columns are; a `formula` object accepts one too, named
  like any other column (including through `.`), since `dbartsData`
  lifts it out of `data` ahead of `model.frame` (which cannot carry it)
  and puts it back afterward, at the place the formula gives it. See
  [`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)
  for the full data-frame-to-predictor mapping.

- data:

  An optional data frame, list, or environment containing predictors to
  be used with the model. For backwards compatibility, can also be the
  [`bartBT`](https://vdorie.github.io/dbarts/reference/bartBT.md) vector
  `y.train`. The response, however supplied, is checked for
  near-degeneracy at double precision and warns when too few distinct
  values remain to fit against. A one-column character matrix given as
  the response is read as its vector of labels, so the vector's rules
  apply to it.

- test:

  An optional matrix or data frame with the same number of predictors as
  `data`, or `formula` in backwards compatibility mode. If column names
  are present, a matching algorithm is used; when both are named,
  `test`'s names must cover `data`'s (an error otherwise), and a data
  frame `test` may carry other columns, which are ignored, as for a
  formula fit (a matrix keeps its exact width); an unnamed `test` is
  read in the order of `data`'s columns, with no message, and a named
  `test` given to an unnamed `data` is matched by position with a
  warning. For the training rows with some variables changed, write
  [`at`](https://vdorie.github.io/dbarts/reference/at.md), as in
  `test = at(z = 1 - z)`; the test rows then follow the training rows
  when those change. With a formula, `test` is an ordinary argument: a
  name in it is a variable where the call is made. Where there is none
  of that name, or it is a function, it is looked for in `data` and
  beside the formula.

- subset:

  An optional vector specifying a subset of observations to be used in
  the fitting process. Each argument that holds rows, the first
  argument, `data`, `test`, `subset`, `weights` and `offset`, is
  evaluated once for a fit, the first argument before `data`. The terms
  of a formula, `offset`, and `weights` that call no function of your
  own, are computed again on two parts of the rows, to find those that
  new rows could not have. So an expression that draws its rows, as
  `data = d[sample(nrow(d)), ]`, `subset = sample(n, 100)` or the pair
  `dbarts(x[i <- sample(n, 100), ], y[i])`, gives the response, the
  predictors, the weights, the offset and every forest's basis the same
  rows.

- weights:

  An optional vector of weights to be used in the fitting process. For a
  gaussian response, BART fits a model with observations \\y \mid x \sim
  N(f(x), \sigma^2 / w)\\, where \\f(x)\\ is the unknown function; under
  `weights.type = "frequency"` a row of weight \\w\\ is instead \\w\\
  identical observations (see that item). Binary responses differ: a
  `"probit"` model does not support a weighted likelihood (a weighted
  probit has no tractable latent-variable form), except that weights
  identically 1 are treated as absent. A `"probit"` or `"ordinal"` fit
  does accept weights that are all 0 and 1, as does an `"nbinom"` fit:
  those name the rows in the data set rather than a precision, are held
  in the data object's weights slot and compose with the sampler's
  active-row mask, a row being in when its weight is 1 and the mask
  keeps it; a 0 row leaves the likelihood but keeps its leaf occupancy,
  its latent and its fitted value. For `"nbinom"` the leaf prior's
  center, the log of the total count over the total exposure, is taken
  over the rows in, each counted its weight's number of times, as a
  gaussian or Student-t fit's response transform is taken over the rows
  of positive weight (an `"aft"` fit takes no weights, so every row is
  in when it is created). A `"logistic"`, `"nbinom"` or `"multinomial"`
  model differs again: it treats them as observation counts, a count of
  0 leaving the row out of the likelihood as on every family, and
  requires whole numbers except under `"logistic"`, where a fractional
  count raises the row's likelihood to that power (its Polya-Gamma
  latent for a count \\w\\ takes at most about \\w\\ unit draws, so a
  sweep's time can grow with the total count); an `"nbinom"` exposure
  belongs in the offset, not in a weight. A weight of 0 takes an
  observation out of the likelihood and out of the residual degrees of
  freedom but not out of the design: the row still occupies a leaf,
  which the trees may split around, and still receives a fitted value,
  so the fit is close to the fit on the remaining rows without being
  that fit (see the `weights` item of
  [`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md);
  `subset` drops rows). The response of a binary model must be 0 or 1 in
  a row of weight 0 too, since the sampler's weights can change. With no
  family named, a response of 0s and 1s on the rows of positive weight
  is binary. A row of weight 0 takes no part in the response's scale,
  which the leaf prior is stated against, in the center of a count fit's
  leaf prior, or in the default sd of a forest in a model of several
  forests: they are taken over the rows of positive weight when the
  sampler is created. The step is at 0 and not at a small weight, and
  weights or a mask set after creation leave the numbers creation set,
  so the three ways to leave a row out - weights or a mask at creation,
  weights or a mask set later, and `subset` - differ by when the row
  left. Where rows are out and the rows in hold fewer than two distinct
  values of the response, every row is used instead, under a warning of
  class `dbartsScaleFallbackWarning`.

- offset:

  An optional vector specifying an offset from 0 for the relationship
  between the underlying function, \\f(x)\\, and the response \\y\\.
  Useful for both response families, though the two apply it
  differently. For a gaussian response, \\y = f(x) + \mathrm{offset} +
  \epsilon\\: the offset is netted out of \\y\\ before BART's internal
  range-scaling (see ‘Details’), so it acts as a fixed component of the
  mean rather than a free parameter. For binary responses it enters the
  link directly: a `"probit"` fit assumes \\P(Y = 1 \mid X = x) =
  \Phi(f(x) + \mathrm{offset})\\, where \\\Phi\\ is the standard normal
  cumulative distribution function, and a `"logistic"` fit the analogous
  model on the logistic link. One number, or one value for each row. A
  matrix of one column, as [`scale`](https://rdrr.io/r/base/scale.html)
  returns, or of one row with a value for each row of the data, as
  `t(b) %*% t(x)` is, is read as a vector, for `offset.test` and
  `weights` as well. Any other matrix is an error, but for the one
  column for each category that a multinomial fit takes. An offset, a
  response or weights may be a matrix of the Matrix package, which is
  read as the ordinary matrix is; a formula takes one as none of its
  variables or [`offset()`](https://rdrr.io/r/stats/offset.html) terms.

- offset.test:

  The equivalent of `offset` for test observations. By default the
  expression `offset` was given as is evaluated on `test`, as
  [`predict.lm`](https://rdrr.io/r/stats/predict.lm.html) evaluates it
  on new data: a single number applies to every row, and an expression
  in columns of the data reads `test`'s. A vector that is not a column
  of the data, `d$o` included, holds one value for each training row and
  says nothing of other rows, however many there are, so a call with a
  `test` then stops and asks for `offset.test`: give the values for the
  test rows, or write `offset.test = offset` where they are the training
  rows. An expression whose value in a row depends on the other rows,
  such as `x - mean(x)`, is the training rows' alone too.
  `offset.test = NULL` is no test offset. Given explicitly, it is a
  single number or one value per row of `test`, any other length
  refused, and a bare name is looked up in `test`, then in `data`, then
  where the call is made. A formula's
  [`offset()`](https://rdrr.io/r/stats/offset.html) terms are evaluated
  on `test`, which must then be a data frame carrying their variables,
  and added to it.

- verbose:

  A logical determining if additional output is printed to the console,
  including the one-line message `family = "auto"` prints naming the
  family it resolves to (a message of class `dbartsAutoFamilyMessage`,
  which [`suppressMessages`](https://rdrr.io/r/base/message.html) or a
  calling handler can mute on its own). See
  [`dbartsControl`](https://vdorie.github.io/dbarts/reference/dbartsControl.md).

- n.samples:

  A non-negative integer (`0` accepted) setting the default number of
  posterior samples to be returned for each run of the sampler. Can be
  overriden at run-time. See
  [`dbartsControl`](https://vdorie.github.io/dbarts/reference/dbartsControl.md)'s
  `n.samples` item for the full contract.

- power, base:

  Real numbers setting the tree prior's probability that a node at a
  given depth splits, \\base / (1 + depth)^{power}\\, as in
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md). In a
  model of several forests they are the tree prior of the forest with no
  `basis`, and a forest states its own on the forest, as
  `forest(x1, power = 3)`; stating one on both the function and that
  forest is refused, as for `n.trees`. See `forests`. A written `NULL`
  is refused, saying to leave the argument out for its default.

- split.probs:

  Prior probabilities that each predictor is chosen for a splitting
  rule: `NULL` (the default) for equal probabilities, a numeric vector,
  named or one per model-matrix column, `num.vars`, which stands for the
  number of predictors (`1 / num.vars`), or `dart()` from
  [`dbartsPriors`](https://vdorie.github.io/dbarts/reference/dbartsPriors.md),
  which runs DART (Linero 2018). A named vector reads by column or term
  name, `.default` giving the rest, and is refused when it leaves a
  column with no value, a single named value included. A column of split
  probability zero is never split on, just as one a forest's `vars`
  leaves out is never split on. A column with one value in every row is
  never chosen. A model of several forests, and
  `family = "multinomial"`, take a uniform vector and refuse any other,
  or `dart()`, by name. The mean forest's alone: a variance forest takes
  none.

- leaf.prior:

  An expression of the form `normal` or `normal(k)` that sets the prior
  used on the leaf values, or a prior object built with
  [`dbartsPriors`](https://vdorie.github.io/dbarts/reference/dbartsPriors.md).
  `linear(columns, k)` instead fits each leaf with an intercept plus a
  linear term in the designated continuous predictor columns (character
  names or numeric indices into the model matrix), standardized
  internally, all coefficients sharing the `normal(k)` prior. Each
  covariate is centered and scaled by its mean and standard deviation
  over the rows in the likelihood when the sampler is created, those of
  positive weight, each counting in full, or over every row, under one
  warning, where fewer than two are in (subjects, for a hazard fit,
  however many periods they span) or where the response's scale is read
  from every row because the rows in hold fewer than two distinct values
  of it; the numbers are held from then on. A covariate those rows hold
  at one value, or observe at none, a constant column among them, is
  refused, since no scale can be taken from it. One whose values there
  have a spread about their center under 64 times machine precision of
  their size (`||z - center|| < 64 * .Machine$double.eps * ||z||`), such
  as 0.3 beside `0.1 * 3`, is read as one value, here and wherever a
  setter derives the center and scale again. A covariate holding an
  infinite value, or values its scale cannot standardize, one whose
  distance from the center divided by the scale overflows a double, is
  refused wherever its values or its center and scale are installed: at
  creation, in `setData` and `setPredictor` (see
  [`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md))
  and in an
  [`xbart`](https://vdorie.github.io/dbarts/reference/xbart.md) fold;
  `NA` is a missing value and is taken. A prediction at an infinite
  value, or at one far enough out that its standardized value overflows,
  is `NaN`. Values meant to be equal are fixed only by dropping the
  column; values that truly differ but sit at a large offset, a time in
  seconds since 1970 varying by under about a tenth of a millisecond
  say, are fixed by recomputing the column from its source about an
  origin near its values, since subtracting a constant from the stored
  values restores no digit they have lost; unordered factor columns
  cannot be designated. An ordered factor may be designated, and enters
  as its level codes, which treats its levels as equally spaced, as the
  linear contrast [`lm`](https://rdrr.io/r/stats/lm.html) gives an
  ordered factor does; the fit centers a leaf covariate, so the number
  the first level takes does not matter, only the spacing; levels spaced
  otherwise need a numeric column holding their scores.
  [`xbart`](https://vdorie.github.io/dbarts/reference/xbart.md) accepts
  the same specification through its own `leaf.prior` argument. See
  “Response scaling” below for how `k` interacts with the response's
  internal scaling. In a model of several forests it is the leaf prior
  of the forest with no `basis` stating no `sd`, taken as one forest
  takes it; see `forests`. A forest states its own size as
  `forest(x1 + x2, sd = 2)`, in the response's units as `normal(sd = )`
  is, and where every forest with no `basis` does a `k` or `sd` here is
  refused by name at creation, whatever its value, the default's
  included, as `n.trees` and `power` are; `$setLeafPrior` on the live
  sampler takes a write equal to what is in force. The one forest of a
  model of one forest states its size either way, `forest(sd = )` being
  this prior's `normal(sd = )`, and not at both. A written `NULL` is
  refused, saying to leave the argument out for its default.

- monotone:

  Optional per-predictor monotonicity constraints (monotone BART;
  Chipman, George, McCulloch, and Shively 2022). The forest is
  constrained so that the fitted function is monotone increasing or
  decreasing in each named predictor. Supply a
  [`monotone`](https://vdorie.github.io/dbarts/reference/monotone.md)
  specification, `monotone(directions, prior = )`, or its `directions`
  alone, shorthand for the default prior, `"joint"`: a named vector
  selecting predictors by model-matrix column name, each element
  `"increasing"` or `1`, `"decreasing"` or `-1`, or `0` for
  unconstrained - matching is case-sensitive; an unnamed vector of
  length equal to the number of columns assigns directions positionally.
  Only numeric and ordered columns are eligible - a direction on a
  categorical (unordered factor) predictor is an error. A constraint
  forces birth/death-only tree proposals (a `control` naming a
  non-default `proposal.probs` is then an error) and a fixed leaf scale,
  `k = 2` unless another number is given (a `k` or `sd` hyperprior is an
  error); linear leaves are not supported under the constraint. `NULL`
  (the default) or an all-zero vector fits the ordinary unconstrained
  model. The constructor resolves by bare name inside this argument,
  whatever the caller has attached, and a bare name the caller has bound
  to a value is that value; see
  [`dbartsForests`](https://vdorie.github.io/dbarts/reference/dbartsForests.md).

- interactions:

  Optional interaction constraints, built with
  [`interactions`](https://vdorie.github.io/dbarts/reference/interactions.md):
  `interactions(max.order = 2)` caps the number of distinct predictors
  that may appear together on any single root-to-leaf path,
  `interactions(forbid = list(c("a", "b")))` bars named predictors from
  ever sharing a path, and
  `interactions(groups = list(c("a", "b"), "c"))` confines interactions
  to declared groups (named predictors may co-occur only with their
  group-mates). The three may be combined. Named or indexed predictors
  resolve against the model matrix at fit time, where an unknown name,
  an empty group, a `max.order` below 1, or a reference to a dropped
  column is an error. `NULL` (the default) fits the ordinary
  unconstrained model. The constructor resolves by bare name inside this
  argument, whatever the caller has attached, and a bare name the caller
  has bound to a value is that value; see
  [`dbartsForests`](https://vdorie.github.io/dbarts/reference/dbartsForests.md).
  In a model of several forests it constrains the forest with no
  `basis`; see `forests`.

- blocks:

  Optional block-additive constraint, built with
  [`blocks`](https://vdorie.github.io/dbarts/reference/blocks.md):
  `blocks(groups = list(c("a", "b"), "c"))` confines each whole tree to
  one declared group of predictors, so the ensemble is exactly a sum of
  per-group functions (a functional-ANOVA / grouped-GAMI decomposition).
  Unlike `interactions(groups = )`, which is a per-path allow-list, this
  is a static per-tree mask, so the groups must form a total, disjoint
  partition of the predictors - every predictor named exactly once.
  `trees.per.group` optionally fixes how many trees each group gets;
  otherwise the trees are spread as evenly as possible. Validated at fit
  time (an unpartitioned or doubly-named predictor, or a
  `trees.per.group` that does not sum to `n.trees`, is an error). `NULL`
  (the default) fits the ordinary model. May be combined with
  `interactions`. See
  [`blocks`](https://vdorie.github.io/dbarts/reference/blocks.md). The
  constructor resolves by bare name inside this argument, whatever the
  caller has attached, and a bare name the caller has bound to a value
  is that value; see
  [`dbartsForests`](https://vdorie.github.io/dbarts/reference/dbartsForests.md).
  In a model of several forests it constrains the forest with no
  `basis`; see `forests`.

- variance:

  Optional heteroscedastic variance forest (HBART; Pratola, Chipman,
  George, and McCulloch 2020). When supplied, a second ensemble models
  the residual variance surface \\s^2(x)\\ as a product of
  scaled-inverse-chi-squared (multiplicative) leaves, so \\y_i =
  f(x_i) + s(x_i)\epsilon_i\\, coupled to the mean forest through the
  per-observation precision. `variance` is either the plain selector
  naming which predictors drive the variance - a character or integer
  column selector, `TRUE` for every predictor, a one-sided formula
  (`~ x1 + x2`) read exactly as
  [`varianceForest()`](https://vdorie.github.io/dbarts/reference/varianceForest.md)
  reads its first argument (terms matched to the fit's predictors, the
  dot and transformed terms taken, `*`, `:` and
  [`I()`](https://rdrr.io/r/base/AsIs.html) terms refused), or `NULL`
  (the default) or `FALSE` for the ordinary homoscedastic fit, as do an
  empty selection (`character(0)`, `integer(0)`, `logical(0)`) and the
  formula `~ 1`, which name no predictor (`varianceForest(~ 1)` and
  `~ 0` are refused) - or a
  [`varianceForest`](https://vdorie.github.io/dbarts/reference/varianceForest.md)
  object, which additionally sets the variance forest's own tree count
  (default `40`) and tree-structure prior (default the mean forest's
  `base` and `power`); a `varianceForest` with no `vars` reads every
  predictor, matching `TRUE`. Gaussian and `"aft"` (survival) responses
  and constant leaves only (a `linear()` leaf prior,
  [`dbartsPriors`](https://vdorie.github.io/dbarts/reference/dbartsPriors.md),
  is refused by name); monotone constraints and the latent families
  (`"probit"`, `"logistic"`, `"ordinal"`, `"nbinom"`), which route their
  own precisions through the channel the variance forest divides into,
  are not supported. Under `"aft"` the model is \\\log T = f(x) +
  s(x)\epsilon\\, so the dispersion of log survival time varies with
  \\x\\ and each right-censored observation's latent log-time is redrawn
  at its own \\s(x_i)\\; the survival curves of
  [`predict`](https://vdorie.github.io/dbarts/reference/bartBT.md)`(type = "survival")`
  then divide by that surface rather than a scalar. `family = student()`
  residuals are also refused together with `variance`. The prior on
  \\s^2(x)\\ is split from the residual prior
  (`family = gaussian(sigma = )`, or `aft(sigma = )`), whose default,
  `chisq(3, 0.9)`, was chosen for constant noise;
  [`varianceForest`](https://vdorie.github.io/dbarts/reference/varianceForest.md)
  says where it comes from and what it assumes about how far the noise
  differs between rows. With two or more variance trees the split
  matches the prior mean of \\\sigma^2\\, which is finite only above
  `df` 2, so a `chisq()` residual prior of `df` 2 or below is refused
  there, at creation and by `setModel`; a variance forest of one tree
  takes the residual prior itself, at any `df`. The fit gains posterior
  draws `s.train`/`s.test` of \\s(x)\\, and `predict` attaches an `"s"`
  attribute with \\s(x)\\ at new predictors, of the shape of the values
  it returns. \\s(x)\\ is the fit's residual scale wherever one is
  reported or drawn at: `extract(type = "loglik")` scores at
  \\s(x_i)/\sqrt{w_i}\\, `type = "ppd"` draws its noise there, and
  [`summary.bart`](https://vdorie.github.io/dbarts/reference/summary.bart.md)
  summarizes `mean.s` in place of `sigma`; `extract` and `predict`
  return it as `type = "sigma"`. Such a fit carries no `sigma` or
  `first.sigma`, and the sampler's `getSigmas()` returns `NULL`: the
  engine holds the scalar fixed, so it carries no posterior content. The
  constructor resolves by bare name inside this argument, whatever the
  caller has attached, and a bare name the caller has bound to a value
  is that value; see
  [`dbartsForests`](https://vdorie.github.io/dbarts/reference/dbartsForests.md).

- forests:

  Optional list of
  [`forest`](https://vdorie.github.io/dbarts/reference/forest.md)
  specifications, or a single
  [`forest()`](https://vdorie.github.io/dbarts/reference/forest.md) for
  a list of one, declaring the ensembles the mean is a weighted sum of,
  instead of the single ensemble `NULL` (the default) fits. Each forest
  carries its own tree count, structure prior, leaf scale, column
  restriction, `interactions`/`blocks` constraints and, where it states
  them, `proposal.probs`, `n.perturb.cuts` and `treeShift`; a forest
  given a `basis` enters the mean multiplied by the amplitudes on that
  basis's columns. Any number of forests may be declared, each carrying
  a basis of one numeric column or of two levels (see
  [`forest`](https://vdorie.github.io/dbarts/reference/forest.md)'s
  `basis` item); the two-forest case with a two-level factor basis has
  the shape of the Bayesian causal forest \\y = a \mu(x) + b_z \tau(x) +
  \epsilon\\: a prognostic forest \\\mu\\ over every predictor and a
  modulating forest \\\tau\\ over the columns its `vars` allows, \\a\\
  being 1 unless \\\mu\\ states `amplitude = student(1)`. Any number of
  forests may have no `basis`, at any place in the list; one that states
  no `sd` takes this function's leaf prior as a single forest does, held
  at 1, and two or more of them share it as one prior total, each an
  equal part of its variance (see
  [`forest`](https://vdorie.github.io/dbarts/reference/forest.md)'s
  Details), which is where `leaf.prior`, a `k` prior and a non-default
  `k` are taken beside other forests. A forest's default tree count and
  tree prior go by whether it has a `basis`: a forest with none takes
  this function's `n.trees`, `power` and `base`, several stating no
  count splitting `n.trees` among them as
  [`blocks`](https://vdorie.github.io/dbarts/reference/blocks.md) does,
  and a forest with one takes 50 trees under `base = 0.25, power = 3`,
  wherever each stands. Where every forest has a `basis`, a stated
  `n.trees` and a named `power`, `base`, `leaf.prior`, `interactions` or
  `blocks` have no forest to belong to and are refused, the default's
  own value included; state them on a forest. Where only some forests
  have a basis, a `power` or `base` stated here and on every forest with
  none is refused as one thing given twice; beside two or more forests
  with no basis, `interactions` and `blocks` are refused here and stated
  on a forest. A single declared forest carrying a basis is refused: for
  varying coefficients declare an intercept forest plus one basis forest
  per covariate,
  `forests = list(forest(), forest(basis = z1), forest(basis = z2))`, or
  use one forest with `linear()` leaves. A `basis` is written as the
  right-hand side of a model formula, without the tilde, and read as
  [`lm`](https://rdrr.io/r/stats/lm.html) reads one: a name of a column
  of the data is that column, `+` separates columns, and anything that
  names no column is what it was where
  [`forest()`](https://vdorie.github.io/dbarts/reference/forest.md) was
  called; a single string, `basis = "z"`, names column `z`; see
  [`forest`](https://vdorie.github.io/dbarts/reference/forest.md)'s
  `basis` item. The data a name is read from first are `data`, the
  matrix `formula` at the matrix interface, by its column names, and
  beside a `dbartsData` object what that object holds: the frame it
  keeps, or the columns it holds, its predictors and response and the
  bases of a sampler's data by the text each was written as. A basis
  handed over as a value has one entry for each row of the data handed
  over, before `subset` and the `na.action`, and is cut with them; one
  of the kept length where rows were dropped is refused. Every forest
  has a label, fixed when the sampler is created: the name its place in
  the list has,
  `forests = list(prognostic = forest(), treatment = forest(basis = factor(z)))`;
  without one the text of its basis, `"factor(z)"`; and without that,
  for a forest with no basis or with one handed over as a value,
  `forest<i>` by its position. Two names alike are refused, as is a name
  of the form `forest<i>` at another position, and a basis text that
  repeats an earlier label takes a suffix, `dose`, `dose.1`. The labels
  are `attr(fit, "forest.labels")` on a
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) fit, and
  `$setForest` and the sampler's readers select a forest by them or by
  its position. Gaussian, `"probit"` and `"logistic"` responses: under a
  latent family the forests combine into the index rather than into the
  mean, on the link's own fixed scale, so every forest's `sd` is stated
  in units of the latent index, `sigma` is pinned and there is no
  response transform to re-anchor. `"aft"`, `"ordinal"` and `"nbinom"`
  are refused at creation, each naming what it is missing. The
  `control`'s `proposal.probs` mixture reaches every forest of the
  declaration that states none of its own, the frozen mixture included:
  an all-zero mixture holds those forests' tree structures, and their
  leaf values move with the per-forest amplitudes, `sigma` and the
  family's latents. The result is an ordinary `dbartsSampler`;
  per-forest fits and the per-forest amplitudes are read off the sampler
  rather than from the run's combined `train` channel. The columns of
  each basis are held as columns of the sampler's data,
  `(basis.<label>)` in `model.frame(sampler$data)`, each forest under
  its label, its coefficients named as `lm` would name them, on the rows
  `subset` and the `na.action` keep, and survive a sampler's
  re-creation. Beside any data, a sampler's data included, the list
  states the forests in full, as
  [`dbartsSpec`](https://vdorie.github.io/dbarts/reference/dbartsSpec.md)
  reads it: a forest declaring no basis has none, a list of forests with
  no basis gives that many plain forests, and no list gives one forest;
  a forest keeps a basis a sampler's data hold by writing it as it was
  written, `forest(basis = factor(z))`, and keeps with it the scale
  recorded when the sampler was first created. In a hazard fit a basis
  has one value per subject, cut by `subset` and the `na.action` and
  repeated over the subject's periods. Options a two-forest model does
  not read - `monotone`, `variance`, a non-uniform `split.probs` (a
  vector or `dart()`), a linear leaf prior, a `k` hyperprior or
  non-default `k` where no forests share a total, Student-t residuals,
  `storage = "single"`, per-column cut counts, and a `test` set beside a
  `basis` given as values, which has none at the test rows - are refused
  at creation rather than ignored, as is any declaration the engine
  cannot honor. The constructors `forest`, `interactions` and `blocks`
  resolve by bare name inside this argument, whatever the caller has
  attached, and a bare name the caller has bound to a value is that
  value; see
  [`dbartsForests`](https://vdorie.github.io/dbarts/reference/dbartsForests.md).

- n.trees:

  The number of trees of the forest with no `basis`; `NULL`, the
  default, leaves it to the forest's own `n.trees` and otherwise takes
  75 trees. Given beside a forest with no `basis` that states its own,
  or where every forest has a `basis`, it is refused by name. See
  ‘Number of Trees’ in
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) on
  choosing it.

- n.cuts, useQuantiles:

  The maximum number of cut points per predictor and whether to place
  them at the predictors' quantiles. `n.cuts` is one number for every
  column, one per column, or named, as `split.probs` is, by column or
  term name with `.default` for the rest; see
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md). `NULL`,
  the default, takes what a
  [`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)
  object given as `formula` holds, and otherwise 100 and uniformly
  spaced. A value given beside a data object that carries a grid derives
  the grid again.

- control:

  An object inheriting from `dbartsControl`, created by the
  [`dbartsControl`](https://vdorie.github.io/dbarts/reference/dbartsControl.md)
  function, holding the run settings. The tree count, the cut count and
  the quantile rule are not its settings: state them as `n.trees`,
  `n.cuts` and `useQuantiles` (or on a
  [`forest`](https://vdorie.github.io/dbarts/reference/forest.md)),
  since a value written on a control is read only with a warning, once
  per session, and is removed in dbarts 1.1-0. A control taken from a
  fitted sampler carries its run settings and nothing else into this
  fit; a count or rule it carries that differs from what this call takes
  draws a warning, on every call, saying it is not used.

- sigest:

  A positive numeric estimate of the residual standard deviation
  supplied at creation, or one of `"auto"`, `"dense"` and `"sparse"`,
  naming how one is made: each gives the residual standard deviation of
  the linear regression of the response on the predictors and on each
  forest's basis (a factor's as the indicator of its second level),
  factors entering as indicator columns whatever the trees are given,
  and, where that regression leaves no residual degrees of freedom,
  counting each row once, not as often as its weight, under weights read
  as counts, the standard deviation of the response, less its offset
  where one is given, over the observations of positive weight, weighted
  as the regression is (`summary(lm(y ~ 1, weights = weights))$sigma`,
  `sd(y)` at unit weights; for weights read as counts, the standard
  deviation of the rows written out, or `sd(y)` over the observations of
  positive weight where the counts total at most 1, up to the rounding
  of their sum), which a line under `verbose` says, with no warning (the
  `summary` of a
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) fit says
  it too). `"auto"` is `lm`'s own routine (`"dense"`) for a matrix or a
  data frame and an exact sparse one (`"sparse"`) where the caller
  supplied a sparse-stored column. `NULL` (the default) is `"auto"`; an
  explicit `NA` is a missing value and is refused. Given a data object
  in place of a formula, including a sampler's `data`, a new fit
  calibrates from that data's response: the response's scale and this
  estimate are derived from it, not read from records the sampler wrote,
  unless `sigest` states a number;
  [`dbartsSpec`](https://vdorie.github.io/dbarts/reference/dbartsSpec.md)
  reads a data object the same way, and a sampler's `copy()` is the way
  to the same model again. Spelled the same way on
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md),
  [`bartBT`](https://vdorie.github.io/dbarts/reference/bartBT.md) and
  [`xbart`](https://vdorie.github.io/dbarts/reference/xbart.md); the
  sampler's own `setSigma`, which sets the parameter rather than an
  estimate of it, is a different thing and keeps its own name.
  `"sparse"` needs the Matrix package. It agrees with `lm` to rounding
  except on nearly dependent columns (a near-copy of another column, a
  tiny spread beside a large mean), where it may drop a column `lm`
  keeps, and on several complete sets of a caller's own one-hot columns
  in some millions of weighted rows, where it may keep one `lm` drops;
  its last digit follows the BLAS library and its thread count, so a
  seeded fit reproduces at a fixed BLAS and thread count; and it reads a
  [`sparseFactor`](https://vdorie.github.io/dbarts/reference/sparseFactor.md),
  not a caller's own one-hot columns, as a factor. Pass `"sparse"` for a
  data frame with a factor of thousands of levels, and `"dense"` for
  `lm`'s handling of nearly dependent columns or for a sparse fit's
  draws to match its dense twin's. No size turns the estimate off:
  `"sparse"` factors a square matrix as wide as the columns left beside
  the widest factor and can fail to allocate it, `"dense"` holds rows
  times columns doubles, and neither can be interrupted once it has
  begun, so a `verbose` fit first prints what it is about to compute.
  For an expensive estimate pass a number instead: `sd(y)`, which is too
  high where there is linear signal; the residual standard deviation of
  a regression on a random subset of the rows; or the root of the
  cross-validated error of a lasso
  (`sqrt(min(glmnet::cv.glmnet(x, y)$cvm))`) for a wide or sparse `x`.
  It is the estimate a `chisq` residual prior's quantile is calibrated
  against, so it stands beside
  `family = gaussian(sigma = chisq(df, quant))` and has nothing to
  calibrate beside `family = gaussian(sigma = fixed(value))`, which
  fixes the residual scale outright: no estimate is made there, by any
  rule, the fit reports the square root of `value` as its `sigest`, and
  a number that differs from it is refused. An estimate that equals that
  square root (to within a few units in the last place) is accepted with
  a message saying it has no effect, as 0.9-34 ran it; that is an error
  from dbarts 1.1-0.

- na.action:

  A function that filters incomplete rows, as
  [`lm`](https://rdrr.io/r/stats/lm.html) takes one. The default
  [`na.keepPredictors`](https://vdorie.github.io/dbarts/reference/na.keepPredictors.md)
  drops rows with a missing RESPONSE and keeps rows with missing
  predictors, which every split rule routes by a learned direction;
  [`na.omit`](https://rdrr.io/r/stats/na.fail.html),
  [`na.exclude`](https://rdrr.io/r/stats/na.fail.html),
  [`na.fail`](https://rdrr.io/r/stats/na.fail.html) and
  [`na.pass`](https://rdrr.io/r/stats/na.fail.html) keep their usual
  meaning, and under `na.pass` a missing response is an error; `NULL`
  applies no action, as in `lm`, on the formula and matrix interfaces
  alike, so a missing response is an error. A row whose `weights` or
  `offset` is missing is dropped by `na.omit` and `na.exclude` as one
  with a missing predictor is, on the matrix interface as on the formula
  one; the package's and R's other actions leave it to the refusal of
  that argument, and a function of your own may fill it in or drop its
  row. See
  [`na.keepPredictors`](https://vdorie.github.io/dbarts/reference/na.keepPredictors.md).

- ...:

  Not used for new code: the channel that lets a retired argument
  spelling (`resid.prior`, which now rides `family` - the residual prior
  as `family = gaussian(sigma = )`, which is its one home, so writing it
  both ways is refused where the two disagree; see
  [`dbartsFamilies`](https://vdorie.github.io/dbarts/reference/dbartsFamilies.md);
  and `proposal.probs`, which now rides `control`, built with
  `dbartsControl(proposal.probs = )`) reach a message naming its
  successor instead of R's own “unused argument” error. Any other name
  is refused. Removed in dbarts 1.1-0.

- sigma:

  The 0.9-x spelling of `sigest`, accepted for one release with a
  once-per-session warning and removed in dbarts 1.1-0. Supplying both
  is an error.

- node.prior:

  The 0.9-x spelling of `leaf.prior`, accepted for one release with a
  once-per-session warning and removed in dbarts 1.1-0. Supplying both
  is an error.

- tree.prior:

  The 0.9-x spelling of the tree prior, accepted for one release with a
  once-per-session warning (class `dbartsDeprecatedWarning`) and removed
  in dbarts 1.1-0. The value is used, as the plain arguments it states:
  `tree.prior = cgm(power = 3)` is `power = 3`, `cgm(3, 0.5)` is
  `power = 3, base = 0.5`, and `dart(a = 1)` is
  `split.probs = dart(a = 1)`; a prior object, such as one saved by
  0.9-34, states its `power` and `base`, and its split probabilities
  where they are not uniform. Given beside `power`, `base` or
  `split.probs` it is an error. `NULL` states nothing.

- seed:

  Optional integer seed for the random number generator, a convenience
  mirror of `dbartsControl(seed = )`. `NULL` (the default) means not
  given here: it leaves `control`'s own seed in force, seeded or not; an
  `NA` is a missing value, as in
  [`set.seed`](https://rdrr.io/r/base/Random.html), and is refused. A
  single finite number overrides the seed in `control`.
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) and
  [`xbart`](https://vdorie.github.io/dbarts/reference/xbart.md) accept
  the same argument and resolve it identically. See the Reproducibility
  section of [bart](https://vdorie.github.io/dbarts/reference/bart.md).

- factors:

  How factor columns in a data frame enter the model. The default
  `"categorical"` keeps each unordered factor as a single predictor
  whose splits send a subset of its levels (at most 65535) down each
  branch, and keeps each ordered factor as a single predictor split at a
  threshold on its level codes, its candidate thresholds the midpoints
  between consecutive declared levels (at most 65534 levels, one fewer
  than an unordered factor, and `n.cuts` does not apply); level tables
  are retained so that test data are coded identically. A factor's level
  count, ordered or not, is the declared level table, not the levels the
  training rows happen to take, so test and replacement data may hold a
  level that no training row has. The fit is the one without that level;
  see ‘Details’ in
  [`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md).
  A text column has only the values of the rows fitted, those `subset`
  and `na.action` keep, and test data with any other value are refused.
  `"indicators"` expands each factor into binary indicator columns, as
  previous versions always did and as
  [`bartBT`](https://vdorie.github.io/dbarts/reference/bartBT.md) still
  does; its training levels are kept too, so a test factor is matched to
  them by label, as in [`lm`](https://rdrr.io/r/stats/lm.html), and a
  level with no training rows, which has no indicator column, is refused
  by name. Subset splits let a single split separate any grouping of a
  factor's levels, where indicator columns need a chain of splits to do
  the same, and they give a factor the prior split probability of one
  predictor rather than one per level.

- family:

  The response model. `"auto"` fits gaussian models to continuous
  responses and probit models to those coded 0/1, as always; a `Surv`
  response is fit as `"aft"`, and an n x K matrix (K \>= 3) of
  non-negative whole numbers on the matrix interface as `"multinomial"`
  (a formula with a `cbind` left-hand side is refused here, naming
  `bart`; a two-column matrix, or a data object carrying two count
  columns, is refused, naming the readings, successes and failures under
  `family = binomial` and (time, status); three or more count columns
  are multinomial). A two-level factor (its second level the success, as
  [`glm`](https://rdrr.io/r/stats/glm.html) reads it) or logical
  response is also detected and fit as probit, while a two-value
  character response is refused, as its sort order, which depends on the
  locale, would otherwise pick the success: the message gives the
  [`factor()`](https://rdrr.io/r/base/factor.html) call that says which
  value it is. Every resolution of `"auto"` is reported in a one-line
  message naming the family fit (printed only under `verbose = TRUE`),
  while an unordered factor (or character) response with three or more
  levels is an error directing to
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md)'s
  `family = "multinomial"`. An explicit family that a factor response
  cannot support (e.g. `"gaussian"`) is also an error rather than a
  silent fit of the integer level codes. `"gaussian"` forces a
  continuous fit even for a 0/1 numeric response; `"probit"` and
  `"logistic"` require a 0/1 response (one holding a single class is
  fitted with one warning saying so, the prior alone then driving the
  fitted probabilities toward 0 or 1) and fit latent-variable models,
  with fits and predictions on the latent scale. `"logistic"` uses
  Polya-Gamma augmentation, and also takes a binomial response, an n x 2
  matrix of successes and failures, or `cbind(successes, failures)` on a
  formula, as [`glm`](https://rdrr.io/r/stats/glm.html) does: a row's
  trials are its row sum, a row of no trials enters no likelihood and is
  still fitted, and a weight counts the row that many times (see
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md)). Base R
  family objects map as [`glm`](https://rdrr.io/r/stats/glm.html) takes
  them (`binomial` is the logit link, so `family = binomial` is
  `"logistic"`, not probit) and the rest are refused; see
  [`dbartsFamilies`](https://vdorie.github.io/dbarts/reference/dbartsFamilies.md).

  `"aft"` fits an accelerated failure time (log-normal) survival model:
  the response is a `Surv` object (from the survival package) or a
  two-column `(time, status)` matrix or data frame (status 1 an event, 0
  right-censored; logical status also works, factor status does not),
  and
  [`predict`](https://vdorie.github.io/dbarts/reference/bartBT.md)`(type = "survival")`
  on a [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) fit
  gives survival-probability draws. Fits and predictions are on the
  log-time scale (\\E\[\log T \mid x\]\\), not the time scale. A `Surv`
  response selects `"aft"` automatically when `family` is `"auto"`; an
  explicitly conflicting family (e.g. `"gaussian"`) with a `Surv`
  response is an error. A `Surv`-like object carrying no `type`
  attribute is treated as right-censored; `type`s other than `"right"`
  are rejected. The response may also be a `Surv` left-hand side on
  `formula` (e.g. `Surv(time, status) ~ .`); both interfaces honor
  `subset`. Case weights are not supported. See `weights` for how the
  families differ in their support for weights.

  `"multinomial"` fits an unordered K-category response by a softmax of
  \\K\\ forests, one per category, with the interleaved one-vs-rest
  Polya-Gamma augmentation. The response is an \\n \times K\\ matrix of
  non-negative integer counts, each at most 2147483647 - column \\k\\
  holding category \\k\\'s successes, with trials \\n_i = \sum_k y\_{ik}
  \ge 0\\ (a row's draws can take longer the more trials it has) - or,
  the single-trial special case, a factor or character vector (a numeric
  or logical one is refused, as
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) refuses
  it: a number names no category), which is one-hot expanded to exactly
  that matrix with every trial 1. Column names on the matrix, or the
  levels of a factor, label the categories. A data frame of numeric
  columns is read as its matrix, and a one-column character matrix as
  its vector of labels; a wider character matrix, or a data frame with a
  column that is not numeric, is refused, as
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) refuses
  it. Under `family = "auto"` a matrix of three or more columns of
  non-negative whole numbers is read as this model, but a
  three-or-more-level factor is not - it is an error directing here,
  since an unordered categorical response is equally a candidate for
  several models. The response rides
  [`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)'s
  `counts` argument, and the response the sampler holds is the derived
  trials vector, the count matrix's row sums; a data object built from a
  factor or character response,
  `dbarts(dbartsData(x, f), family = "multinomial")`, is read as the
  one-hot matrix of its levels, as the factor given directly is; the
  per-category shift is an \\n \times K\\ matrix `offset` (entering the
  values before the softmax), never a flat one, which the blend is
  invariant to and which is therefore refused. Fits and predictions are
  the \\K\\ category probabilities, summing to one across the second
  dimension. A row with no trial contributes nothing to the likelihood
  and still receives fitted probabilities, as `glm` fits a row of zero
  prior weight; the first such row a sampler takes in a session warns.
  Like probit there is no residual scale to draw, and weights are whole
  counts of identical rows. The sampler is an ordinary
  [`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  whose response and per-category offsets are mutable through
  `$setResponse`, which takes the count matrix, `$setData`, whose data
  carry it, the number of rows free, `$setWeights`, `$setCategoryOffset`
  and `$setCategoryTestOffset`; see
  [`dbartsSampler-class`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  for what the softmax refuses and why. `monotone`, a non-uniform
  `split.probs` (a vector or `dart()`), a linear leaf prior, a `k`
  hyperprior, a named `prior.scale`, `variance` and `storage = "single"`
  are refused at creation rather than dropped, and the response uses the
  matrix (`x.train`/`y.train`) interface or a data object.

  `"ordinal"` fits an ordered categorical response by a cumulative
  probit: a latent \\z = f(x) + \epsilon\\, \\\epsilon \sim N(0, 1)\\,
  is cut at ordered thresholds \\\gamma_1 = 0 \< \gamma_2 \< \ldots \<
  \gamma\_{K-1}\\ into the \\K\\ ordered categories, the free thresholds
  sampled by a marginal Metropolis update with the latents integrated
  out. The response should be an ordered factor
  ([`is.ordered`](https://rdrr.io/r/base/factor.html)), whose level
  order defines the category order; under `family = "auto"` an ordered
  factor with three or more levels is detected and fit as ordinal,
  reporting the choice in a one-line message (a two-level ordered factor
  is binary and resolves to probit). `family = "ordinal"` given
  explicitly also accepts an unordered factor - with a message that the
  category order is taken from the level order - and a numeric response,
  whose ordered levels are `sort(unique(y))`. A character response is
  refused whatever its number of values, as text has no order; the
  message writes the [`factor()`](https://rdrr.io/r/base/factor.html)
  call to make it ordered. Like probit, the latent scale is fixed at 1,
  fits are on the latent scale, and weights are not supported. `bart`
  reports ordinal fits as \\n \times K\\ category probabilities; see
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md).

  `"nbinom"` fits a non-negative integer (count) response by a
  negative-binomial model on a log link with the Polya-Gamma
  augmentation: the forest fits the log mean \\\eta = f(x) + c + o\\ and
  \\y \sim \mathrm{NB}(\mathrm{size} = r, \mathrm{mu} = e^{\eta})\\, so
  the offset enters the mean multiplicatively as a log-exposure; \\c\\,
  the log of the total count over the total exposure, is a data
  transform that centers the leaf prior, and fits carry it. The response
  must be a non-negative integer (the time a fit takes can grow with its
  counts), and `"nbinom"` is never inferred - a count carries no
  unambiguous class, so it must be requested explicitly. The shape `r`
  is estimated by default (see `shape`); like probit, there is no
  residual scale, fits are on the log-mean scale, and `weights` are
  observation counts, non-negative whole numbers, a weight of 0 or 1
  marking a row out of or in the likelihood (exposure belongs in the
  offset). `bart` reports mean counts; see
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md).

  `"hazard"` and `"hazard.logistic"` fit a discrete-time survival hazard
  model by person-period expansion (`"hazard.probit"` is an accepted
  alias for `"hazard"`). The response is the same `Surv` object or
  two-column `(time, status)` the `"aft"` family takes, but each subject
  observed to time \\t_i\\ is expanded into its at-risk rows (one per
  period \\k = 1, \ldots, t_i\\), each carrying the subject's
  covariates, an ordinal period column appended last, and the binary
  indicator \\y\_{ik} = \mathrm{status}\_i \cdot 1\\k = t_i\\\\; the
  discrete hazard is then \\h(k \mid x) = g(f(x, k) + o)\\ for the
  chosen binary link \\g\\ (probit for `"hazard"`, logistic for
  `"hazard.logistic"`), and the fit IS an ordinary
  `"probit"`/`"logistic"` fit on the expanded rows - it adds no engine
  code. The time grid is the sorted distinct observed times of the
  subjects in the likelihood, those of positive weight, by default;
  `hazard(breaks = )` replaces it with a given number of quantile bins
  or with explicit interval boundaries (see
  [`dbartsFamilies`](https://vdorie.github.io/dbarts/reference/dbartsFamilies.md)).
  The offset is on the link scale and replicates per subject; weights
  replicate and follow the chosen binary family's policy. A `Surv`
  response requires the family to be requested explicitly (`"auto"`
  selects `"aft"`), on either interface - a `Surv` left-hand side on
  `formula` works too, and both interfaces honor `subset` (applied
  before the person-period expansion). A hazard fit whose person-period
  response holds one class, every subject censored or every subject's
  event in its first period, is fitted, with one warning saying so; the
  prior alone then drives the hazards toward 0 or 1, and the survival
  curves sit where the prior puts them. Survival curves come from
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md)'s fit by
  `type = "survival"` of
  [`predict`](https://vdorie.github.io/dbarts/reference/bartBT.md) and
  [`extract`](https://vdorie.github.io/dbarts/reference/bartBT.md),
  which requires `keepTrees` unless reading a stored `test` set (below);
  `bart` reports the fit with its `$periods` grid, and its `$family`
  records the binary link. Both interfaces accept a `test` set,
  person-period-expanded on the SAME period grid as training (no event
  time - every subject expands to every period);
  `extract(type = "survival", sample = "test")` then reads its hazards
  straight off the fit with no `keepTrees` needed.

  `"hurdle.lognormal"` fits a semicontinuous two-part (hurdle) model for
  a non-negative response with exact zeros: a zero-part probit fit of
  \\z = 1\\y \> 0\\\\ over all n observations, glued at report time to a
  lognormal positive-part fit - an ordinary gaussian fit of \\\log y\\ -
  over the subset \\\\i : y_i \> 0\\\\; the two parts share no
  parameters and are composed from two ordinary fits at independently
  derived seeds, so no engine code is added and a shared
  variable-selection prior across the parts is not available. `y.train`
  must be non-negative and finite and must carry at least one exact zero
  and one positive value. By default, predictions report the natural
  (response) scale via posterior-predictive Monte Carlo, \\E\[y \mid x\]
  = P(y \> 0 \mid x)\\e^{f(x) + \sigma^2 / 2}\\, using the positive
  part's single \\\sigma\\ per draw (the positive part is always
  homoscedastic); see
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) for the
  full `type` options (`"prob"`, `"link"`/`"log"`, the bimodal `"ppd"`).
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) takes a
  formula, `test`, `subset`, `offset` and `weights` of 0 and 1 on this
  family; see there. `dbarts()` does not fit this family: it composes
  two samplers, which only
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) builds, so
  requesting it here is an error directing to
  [`bart()`](https://vdorie.github.io/dbarts/reference/bart.md).

- weights.type:

  How `weights` are read. Under `"precision"` a weight scales a row's
  residual variance, \\y \mid x \sim N(f(x), \sigma^2 / w)\\, as
  [`lm`](https://rdrr.io/r/stats/lm.html) reads weights. Under
  `"frequency"` a row of weight \\w\\ stands for \\w\\ identical
  observations, so the posterior is the one for the data with each row
  written out \\w\\ times, a real \\w\\ raising the row's likelihood to
  that power; a weight of 0 is a row out of the likelihood under either.
  `NULL` (the default) is each family's own reading, which the sampler
  records: precision where there is a residual scale, and frequency
  everywhere else, where a weight counts identical observations or, on
  the families with a latent no weight can scale, marks a row in or out
  of the likelihood at 0 and 1:

  |  |  |  |  |
  |----|----|----|----|
  | **family** | **NULL reads** | **`"precision"`** | **`"frequency"`** |
  | gaussian, `student`, a variance forest | precision | taken, real \\w \ge 0\\ | taken, real \\w \ge 0\\ |
  | logistic, hazard.logistic | frequency, counts | refused | real \\w \ge 0\\ |
  | nbinom, multinomial | frequency, counts | refused | whole \\w \ge 0\\ |
  | probit, hazard, hazard.probit, ordinal | frequency, membership | refused | 0 and 1 only |
  | aft | precision, no weights | no weights | refused |

  Under `"frequency"` on a gaussian-type fit, the starting sigma
  (`sigest`) is the residual sd of the regression on the rows written
  out, its degrees of freedom the total weight less the regression's
  rank, a total within rounding of the rank leaving none, the sd
  stand-in a weighted one (unweighted where the counts total at most 1);
  the residual scale's posterior counts \\w\\ observations at a row; a
  row's predictive draw is one observation at sd \\\sigma\\; its
  log-likelihood is \\w\\ times one observation's; and `predict` takes
  weights of 1 and 0 only. Under Student-t, a row's latent precision
  (`$getLatents()`) is the composite of its \\w\\ copies'. A frequency
  weight is data, not a design weight: weights rescaled to sum to 1
  leave \\\sigma\\ one observation's worth of data, survey or
  inverse-probability weights are not counts, and \\w\\ copies of a
  continuous response are exact ties, which the fit reads as nearly
  noiseless data. A 0/1 response's weight is always a count of identical
  rows. The reading is fixed when the sampler is created: `$setModel`
  cannot change it, and `$setWeights`, `$setData` and `predict` read new
  weights under it.

## Details

A sampler in which every predictor holds one value is created, unlike a
[`bart`](https://vdorie.github.io/dbarts/reference/bart.md) fit, which
refuses one: its trees have no cut point until `$setPredictor` gives a
column values that differ.

“Discrete sampler” refers to that `dbarts` is implemented using
ReferenceClasses, so that there exists a mutable object constructed in
C++ that is largely obscured from R. The `dbarts` function is the
primary way of creating a
[`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md),
for which a variety of methods exist.

### Data frame ingestion

Data frame input is stored columnar: no \\n \times p\\ predictor matrix
is retained. Code that previously reached into the sampler's stored data
expecting a plain matrix should call
[`model.frame`](https://vdorie.github.io/dbarts/reference/model.frame.dbartsData.md)`(sampler$data)`,
which returns the predictors as given, a factor as a factor. See
[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)
for the column-type mapping (numeric, factor, sparse, and
[`sparseFactor`](https://vdorie.github.io/dbarts/reference/sparseFactor.md)).

### Test offset after creation

The default of `offset.test` gives the test offset its first value only,
and so does `offset.test = offset`. From then on the two offsets are
separate: the sampler's `setOffset` method changes the offset of the
training rows, and `setTestOffset` or `setTestPredictorAndOffset` that
of the test rows. The exception is test rows made by
[`at`](https://vdorie.github.io/dbarts/reference/at.md) from the
training rows, which take each change of the training rows' offset. In
dbarts 0.9-x `setOffset` changed both where the test offset had been
taken from `offset`; the first `setOffset` call of a session that would
have done so warns that the test rows keep theirs (class
`dbartsTestOffsetKeptWarning`).

`setTestPredictor` takes predictors only and never works out an offset
from the call that made the sampler, a single number included. If a
sampler has no test offset, new test rows have none either, and their
draws leave the offset out. If the training rows have a nonzero offset,
the next `run` that makes test draws after new test rows were set says
so before it draws, and so does `predict` of a sampler where
`offset.test` is left out (class `dbartsTestOffsetMissingWarning`), once
for each sampler between them. It says nothing if the test rows have
been given an offset by then, or if `NULL` was given as the test offset.
New test rows that replace the same number of rows keep their offset.

### Response scaling

Continuous responses are range-scaled internally: `y` (net of `offset`)
is mapped to \\\[-0.5, 0.5\]\\ by its observed minimum and maximum, the
convention of the entire BART software lineage (BayesTree, BART,
bartMachine), which is what lets `k` (see `leaf.prior` above) and its
defaults transfer across packages and papers. The known caveat is
outlier sensitivity: extreme `y` values stretch the range and compress
the effective leaf prior for everything else; the published workaround
is to log-transform or winsorize such values before fitting, or to let
`k` adapt via the `chi` hyperprior
([`dbartsPriors`](https://vdorie.github.io/dbarts/reference/dbartsPriors.md)).
The scale is fixed when the sampler is created; the sampler's
`setResponse`, `setOffset`, `setWeights` and `setActiveRows` methods
only re-anchor it when called with `updateScale = TRUE`, intended for
burn-in only, since re-anchoring mid-run makes fits across iterations no
longer comparable, and `setResponseRange` states a range in place of the
response's (see
[dbartsSampler-class](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)).

### Naming the leaf prior by k or sd

Because the leaf prior's `k` is relative to the range of the response
the sampler was CONSTRUCTED on, an R program that drives the sampler
between sweeps – feeding it latents, residuals, or offsets from an outer
model – inherits whatever spread its construction vector happened to
imply. `leaf.prior = normal(sd = )` names the spread instead, on the
family's scale (response units for a continuous response; see
[`dbartsPriors`](https://vdorie.github.io/dbarts/reference/dbartsPriors.md)
for the table): the prior standard deviation of the forest total's leaf
parameter, a number or a hyperprior on it. The prior mean is the
response transform's shift (`(max(y) + min(y)) / 2`, net of `offset`,
for a continuous response; 0 for the latent-scale families). `k` and
`sd` are exclusive. Unset, nothing changes.

The named `sd` is the sd of the normal prior on the leaf model's own
parameter. It equals the prior standard deviation of \\f(x)\\ at every
\\x\\ for the constant leaf only; under the other leaf models the prior
of \\f(x)\\ is x-dependent and `sd` bounds it in a leaf-model-specific
direction. Under a `linear` leaf prior it is a LOWER bound, attained at
the standardized covariate origin, with \\sd(f(x))\\ equal to `sd` times
\\\sqrt{1 + \\z(x)\\^2}\\ for \\z\\ the internally standardized leaf
covariates (a missing value maps to \\z_j = 0\\, and a constant column
contributes 0); the prior mean is exact. Under a `monotone` constraint
it is the sd of an unbounded leaf value
([`dbartsPriors`](https://vdorie.github.io/dbarts/reference/dbartsPriors.md)
states the construction) and a LOWER bound in the interior – the
realized standard deviation runs a few per cent to about 20% above it –
and the prior mean is NOT the prior mean of \\f(x)\\: the constrained
marginal is skew, with an x-dependent mean that tracks the constraint
direction and spans several prior standard deviations along the
constrained axis (see `monotone` above).

A named `sd` is absolute. It is applied at creation and re-derived at
every `setModel` against the response transform then in force, and the
sampler restates it after every channel that re-anchors the transform
(`setResponse`, `setOffset`, `setWeights` or `setActiveRows` with
`updateScale = TRUE`, `setResponseRange` and `setData`), so a fixed `sd`
means the same spread throughout, and a prior on it the same prior;
`setLeafPrior` changes it, and the restatement then uses the latest
write. The current value of a drawn `sd` is the sampler's `k`, which a
re-anchor leaves, so it lags until its next draw (see
[`dbartsSampler-class`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)).
A `k`, relative to the data, moves with the transform instead.
Two-forest (`forests`) and multinomial models take their forests' leaf
scales from their own calibration maps and refuse a named `sd` rather
than drop it; a forest of the first states its own, in the response's
units (see
[`forest`](https://vdorie.github.io/dbarts/reference/forest.md)).

## Value

A reference object of
[`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md).

## See also

[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md),
[`sparseFactor`](https://vdorie.github.io/dbarts/reference/sparseFactor.md)

## References

Chipman, H.A., George, E.I., McCulloch, R.E., and Shively, T.S. (2022)
mBART: multidimensional monotone BART. *Bayesian Analysis*, **17**(2),
515–544.

Pratola, M.T., Chipman, H.A., George, E.I., and McCulloch, R.E. (2020)
Heteroscedastic BART via multiplicative regression trees. *Journal of
Computational and Graphical Statistics*, **29**(2), 405–417.

Twala, B.E.T.H., Jones, M.C., and Hand, D.J. (2008) Good methods for
coping with missing data in decision trees. *Pattern Recognition
Letters*, **29**(7), 950–956.

## Examples

``` r
set.seed(8)
n <- 100L
x <- matrix(runif(n * 3L), n, 3L)
y <- 2 * x[, 1L] - x[, 2L] + rnorm(n, 0, 0.2)

control <- dbartsControl(n.chains = 1L, n.threads = 1L, n.burn = 0L,
                         n.samples = 1L, updateState = FALSE)

## The sampler is created once and then run repeatedly, so that BART can act
## as a conditional model inside a larger Gibbs/Metropolis-Hastings sampler.
sampler <- dbarts(y ~ x, control = control, n.trees = 25L)
samples <- sampler$run(numBurnIn = 50L, numSamples = 1L)
str(samples$train)
#>  num [1:100, 1] 0.1336 0.5095 1.3589 0.8058 -0.0318 ...

## an outer step revises the response; the sampler picks it up on the next
## run() without being rebuilt. The prior scale set at creation stays locked
## unless updateScale = TRUE is passed (burn-in only).
sampler$setResponse(y + rnorm(n, 0, 0.05))
samples <- sampler$run()

## priors are given as expressions in dbarts's own vocabulary
sampler <- dbarts(y ~ x, control = control,
                  power = 1.5,
                  leaf.prior = normal(k = chi(1.5, 2)),
                  family = gaussian(sigma = chisq(df = 5)), n.trees = 25L)

## an additive fit that is monotone increasing in the first predictor
sampler <- dbarts(y ~ x, control = control,
                  interactions = interactions(max.order = 1L),
                  monotone = c(1, 0, 0), n.trees = 25L)
samples <- sampler$run(numBurnIn = 20L, numSamples = 5L)

## a non-gaussian family: counts by negative binomial, offset a log-exposure
counts <- rnbinom(n, size = 4, mu = exp(0.5 * x[, 1L]) * 4)
sampler <- dbarts(x, counts, family = "nbinom", control = control, n.trees = 25L)
samples <- sampler$run(numBurnIn = 20L, numSamples = 5L)
```
