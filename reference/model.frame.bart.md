# The Data and Formula of a Fit

Get the data, the terms and the formula of a fit made by
[`bart`](https://vdorie.github.io/dbarts/reference/bart.md),
[`bartBT`](https://vdorie.github.io/dbarts/reference/bartBT.md) or
[`rbart_vi`](https://vdorie.github.io/dbarts/reference/rbart.md), as
from an [`lm`](https://rdrr.io/r/stats/lm.html) fit.

## Usage

``` r
# S3 method for class 'bart'
model.frame(formula, ...)
# S3 method for class 'bart'
terms(x, ...)
# S3 method for class 'bart'
formula(x, ...)
# S3 method for class 'bart'
model.matrix(object, ...)
```

## Arguments

- formula, x, object:

  A fit, of any family. The methods are the same for every class of fit:
  `"bart"`, `"bartMultinomial"`, `"bartOrdinal"`, `"bartNegbin"`,
  `"bartHurdle"` and `"rbart"`.

- ...:

  For `model.frame` and `model.matrix`, other `data`, a `subset` of the
  rows as a vector, or an `na.action` (see Details); `weights` and
  `offset` are refused. For `model.matrix`, also `contrasts.arg`.
  Otherwise not used.

## Details

A fit does not keep a copy of its data. If it kept its sampler
(`keepSampler`, or `keepTrees`), the data are the sampler's. Otherwise
they are read again from the fit's call, as `update` reads it: in the
place the function is called from. So

- if the data have changed since the fit, the changed data are shown;

- if they are gone, or the fit was made with `keepCall = FALSE`, the
  functions stop and say so;

- if the call draws random numbers for its data, such as
  `subset = runif(n) > 0.5`, they stop, since the rows of the fit cannot
  be drawn again.

Reading the call again makes a small sampler and runs nothing. It leaves
the random number stream as it was.

`model.frame` has the rows the fit used, after `subset` and `na.action`,
with the names the data give them. The response is first, then the
predictors as the data have them, then `(weights)` and `(offset)`. It
differs from the frame of an `lm` fit in these ways:

- `(offset)` is the sum of the `offset` argument and any
  [`offset()`](https://rdrr.io/r/stats/offset.html) terms, which have no
  columns of their own.

- Integers are given as numbers.

- A factor keeps every level it was declared with, where `lm` drops one
  that no row has. `model.matrix` then has a column of zeros for that
  level.

- With `factors = "indicators"`, which `bartBT` and `rbart_vi` always
  use, a predictor with one value is left out.

- A fit made from a matrix has it as one column `x`, beside a response
  `y`. One made from a data frame has that data frame's columns, and the
  response is `y.1` if one of them is named `y`. Columns that share a
  name are told apart, as `a` and `a.1`, and one with no name is `V` and
  a number. If one of them is named `(weights)` or `(offset)`, the fit's
  own is `(weights).1` or `(offset).1`, and
  [`model.weights`](https://rdrr.io/r/stats/model.extract.html) or
  [`model.offset`](https://rdrr.io/r/stats/model.extract.html) returns
  the predictor.

- A discrete-time hazard fit has one row for each subject and period,
  the rows [`nobs`](https://rdrr.io/r/stats/nobs.html) counts, with the
  event as the response and a column `period`.

- A fit of several forests also has a column for each forest with a
  `basis`, named after it, as `(basis.z)` for `basis = z`.

- The `(offset)` of a `"hurdle.lognormal"` fit is that of the positive
  part.

- The groups of an `rbart_vi` fit are not in the frame. They are
  `fit$group.by`.

Given `data`, `subset` or `na.action`, `model.frame` and `model.matrix`
make a new frame from the fit's terms, as they do for an `lm` fit, and
so `lm(fit, newdata)` works unless there is a sparse column, which `lm`
cannot read. The rest is read from the fit's call: its `weights`,
`offset` and `subset`, and its data if no `data` are given. With `data`,
a variable of the formula, its response among them, of the `weights` or
of the `offset` that is not a column of the fit's data and has a value
for each of its rows must be a column of `data`, or the call stops, as
[`predict`](https://vdorie.github.io/dbarts/reference/bartBT.md) does.
Missing values are treated as they were at the fit: `bart` keeps a row
with a missing predictor and drops one with a missing response, `bartBT`
and `rbart_vi` drop both, and an `na.action` in the fit's call is used
again; `predict` does not use it, so a function of your own that fills
in values or drops rows can make the two differ, and one given to
[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)
is not kept, so `bart`'s rule is used in its place. An `na.action` given
here is used instead: with `na.pass` every row stays, as `predict` gives
a value for each, whether or not it has a response. `lm(fit, newdata)`
stops at a missing predictor that the fit would keep; add
`na.action = na.omit`. A predictor that was sparse in the fit's data is
sparse in the new frame, however `data` has it, and any other is an
ordinary column. This needs a fit made from a formula that kept its
call, with no
[`forest()`](https://vdorie.github.io/dbarts/reference/forest.md) that
has a `basis`. A `subset` or `na.action` without `data` stops for a fit
made from a data object. For a discrete-time hazard fit the new frame
has one row for each subject, as the data do, and no column `period`.

`terms` are those of the model frame, and `model.matrix` is made from
the two, with [`contrasts`](https://rdrr.io/r/stats/contrasts.html) as
`lm` has them. It is not the matrix the trees split on, which keeps a
factor whole or has a column for each level. It writes a sparse column
out in full.

`formula` is the formula the fit was called with,
[`forest()`](https://vdorie.github.io/dbarts/reference/forest.md) terms
included, and with `.` replaced by the variables it stood for unless
there is a
[`forest()`](https://vdorie.github.io/dbarts/reference/forest.md) term.
Without a sampler it needs the data only to replace a `.`. If the call
names a formula, as `bart(f, d)` does, and `f` has changed since, a fit
that kept its sampler still gives its own formula. A fit with several
forests, or with settings inside
[`forest()`](https://vdorie.github.io/dbarts/reference/forest.md), stops
instead where the call cannot give that formula again: `f` has changed
or is gone, the data are gone, the call draws random numbers for them,
or the fit was made with `keepCall = FALSE`. `update` changes the same
formula, so it needs a fit made from a formula. For a fit made from a
matrix or a data object, `formula` is that of the model frame, `y ~ x`
for a matrix.

## Value

`model.frame` gives a data frame, `terms` its
[`terms.object`](https://rdrr.io/r/stats/terms.object.html), `formula` a
formula and `model.matrix` a matrix.

## See also

[`model.frame.dbartsData`](https://vdorie.github.io/dbarts/reference/model.frame.dbartsData.md)
for the data of a sampler or a data object.

## Examples

``` r
d <- data.frame(x1 = runif(50), x2 = runif(50), g = gl(2, 25))
d$y <- d$x1 + rnorm(50)

fit <- bart(y ~ . - x2, d, n.trees = 5, n.samples = 10, n.burn = 10,
            n.chains = 1, n.threads = 1, verbose = FALSE)
formula(fit)
#> y ~ x1 + g
#> <environment: 0x557a4ee18928>
head(model.frame(fit))
#>             y          x1 g
#> 1  0.07141219 0.467115116 1
#> 2  0.10552511 0.008128455 1
#> 3  0.48938005 0.727767005 1
#> 4  0.30476152 0.716589479 1
#> 5 -1.38979168 0.187426371 1
#> 6 -0.15120882 0.646067277 1
head(model.matrix(fit))
#>   (Intercept)          x1 g2
#> 1           1 0.467115116  0
#> 2           1 0.008128455  0
#> 3           1 0.727767005  0
#> 4           1 0.716589479  0
#> 5           1 0.187426371  0
#> 6           1 0.646067277  0
```
