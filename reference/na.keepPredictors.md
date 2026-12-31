# Drop Rows With A Missing Response, Keep Missing Predictors

The `na.action` that
[`bart`](https://vdorie.github.io/dbarts/reference/bart.md),
[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) and
[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)
default to. It drops the rows whose *response* is missing and keeps the
rows whose predictors are.

## Usage

``` r
na.keepPredictors(object, ...)
```

## Arguments

- object:

  A model frame, as
  [`model.frame`](https://rdrr.io/r/stats/model.frame.html) hands its
  `na.action`; the response is the column the frame's `terms` attribute
  names, and a frame with no response loses no rows.

- ...:

  Ignored, for compatibility with the other `na.action` functions.

## Details

BART routes a missing predictor value down a learned side of each split
rule (“Missingness Incorporated in Attributes”), so an incomplete row is
data rather than a hole and dropping it discards information the model
can use. A missing response, on the other hand, is nothing to fit. This
function is that distinction:
[`na.omit`](https://rdrr.io/r/stats/na.fail.html) would drop both.
rpart's `na.rpart` is the behavioral precedent.

The dropped rows are recorded exactly as
[`na.exclude`](https://rdrr.io/r/stats/na.fail.html) records them - a
named integer vector of class `"exclude"` - so the training fits pad
back to the caller's own row count through
[`naresid`](https://rdrr.io/r/stats/nafns.html): `fitted`, `residuals`
and `yhat.train.mean` on the fit are as long as the data, `NA` where a
row was dropped, while `yhat.train` and `extract` hold the kept rows
only.

The base functions keep their usual meaning on these entry points:
[`na.omit`](https://rdrr.io/r/stats/na.fail.html) drops any row with a
missing value anywhere and pads nothing,
[`na.exclude`](https://rdrr.io/r/stats/na.fail.html) drops the same rows
and pads, [`na.fail`](https://rdrr.io/r/stats/na.fail.html) refuses any
missing value, and [`na.pass`](https://rdrr.io/r/stats/na.fail.html)
keeps every row - after which a missing response is an error, since
there is nothing to fit it against.

On the matrix (`x.train`, `y.train`) interface these functions mean what
they mean with a formula.

A function of your own is called once, and what it returns is fitted, as
in [`lm`](https://rdrr.io/r/stats/lm.html): it may fill in or change
values, and drop, sort or repeat rows. With a formula it is given the
model frame. On the matrix interface it is given a data frame of the
response, `y`, each predictor in a column under its own name, and
`(weights)` and `(offset)` where there are any. It must return those
columns. The results are in the order of the rows returned.
`na.action(fit)` is a record of the rows it left out, made from the row
names or, where those were lost, from the function's own record, as
`na.omit` leaves one; with neither it is `NULL`.

Something the function is not given, such as a forest's `basis` given as
a vector or an `offset` given as a list, is matched to the rows returned
by their row names. So the function should keep the row names, not put
them back on rows it has sorted or left out, leave rows out with
`na.omit`, and not repeat rows. Row names set anew as text, as
`rownames(d) <- seq(1, nrow(d), 1)` sets them, are read as the names of
the data's rows. If the rows were numbered again with whole numbers, as
`rownames(d) <- NULL` does, they are taken to be the ones that the
function's record leaves, or all of them if none is gone, in the order
of the data, if every value in them that was not missing is unchanged.
Otherwise, or if a row is repeated, the call stops.

A forest's `basis` that names a predictor the function changed uses the
values it returned.

A sparse predictor is given to a function of your own as an ordinary
column, and a sparse matrix as an ordinary matrix, with every zero
written out. What it returns is fitted, and is stored sparse again
unless it now has few zeros. The copy is 8 MB a column at 1,000,000
rows, so 400 MB for 500 columns at 100,000 rows, and 80 GB for 10,000
columns at 1,000,000 rows. While it runs, the call needs two to four
times the memory of the copy. The default and the functions of R named
above never make it.

## At Prediction

Every `predict` method on a fit
([`predict.bart`](https://vdorie.github.io/dbarts/reference/bartBT.md),
[`bart`](https://vdorie.github.io/dbarts/reference/bart.md)'s four own
classes and
[`rbart_vi`](https://vdorie.github.io/dbarts/reference/rbart.md)'s)
takes an `na.action` for `newdata`, defaulting to this function; `NULL`
applies no action, which on new data gives the default's result, and
`getOption("na.action")` is never consulted.

A missing value in `newdata` is *routable* when its column can hold
missing values: it had them in training or, on a sampler, has been given
them since (see
[`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)).
Every split rule on that column then holds a side for them, and the row
predicts like any other. On a column that has never held one no rule
holds a side, so the value is *unroutable*. Only the default and
[`na.pass`](https://rdrr.io/r/stats/na.fail.html) look at this:

- `na.keepPredictors` predicts every routable row and refuses an
  unroutable one, naming its columns;

- `na.pass` predicts every routable row and returns `NA` for an
  unroutable one;

- [`na.omit`](https://rdrr.io/r/stats/na.fail.html) drops every row with
  a missing value;

- [`na.exclude`](https://rdrr.io/r/stats/na.fail.html) drops the same
  rows and pads them back as `NA`, so the result stays aligned with
  `newdata`, as the fit-time record does
  ([`predict.lm`](https://rdrr.io/r/stats/predict.lm.html) instead
  treats it as `na.omit` on new data);

- [`na.fail`](https://rdrr.io/r/stats/na.fail.html) refuses any missing
  value, naming its columns.

A function of your own is called once, and what it returns is predicted,
as in [`predict.lm`](https://rdrr.io/r/stats/predict.lm.html): it may
fill in or change values, and leave out or sort rows. It is given a data
frame of the variables of the model, as the model has them: under
`y ~ log(x)` a column `log(x)`, and no `x`. For a fit from a matrix
these are the columns of `newdata`. Beside them are those that have a
value for each row of the formula's
[`offset()`](https://rdrr.io/r/stats/offset.html) terms, by name;
`(offset)`, the rest of the offset, or `(offset.zero)` and
`(offset.positive)` for the two parts of a hurdle fit; `(weights)`;
`(trials)`, for the predictive draws of a binomial or multinomial fit;
and `(group.by)` of an `rbart_vi` fit. It must return those columns. The
results are in the order of the rows returned, and rows it leaves out
with `na.exclude` are `NA`. What it leaves missing then meets the
default's refusal. With no `newdata` it is given the `offset` and
`weights` alone, and is called only where one has a missing value.

The result carries `newdata`'s row names and no `"na.action"` attribute.
When no row survives, or `newdata` has none, the result has the usual
draw dimensions and zero rows (`NA` rows under `na.exclude` and
`na.pass`), and R's random number stream is left as it was.

A per-row `offset`, `weights` or `bases` must match `newdata`'s rows and
loses the rows `na.action` drops; a single value passes through
unaffected. A missing value in a per-row `offset` or `weights` (an
`n x K` category shift counts as one, on a multinomial fit) marks its
row incomplete exactly as an unroutable predictor does, and every
`na.action` above governs it the same way: the default and `na.fail`
refuse it by name, `na.pass` returns `NA` for it, and
`na.omit`/`na.exclude` drop it (`na.exclude` padding it back). On a
binomial fit given no `weights`, a predictive draw's missing success or
failure count in `newdata`'s response columns marks its row the same
way, unless the columns miss a count in every row and so are read as
absent (see the `family` item of
[`bart`](https://vdorie.github.io/dbarts/reference/bart.md)). A missing
value in a single (length-one) `offset` or `weights` is always an error,
whatever `na.action` is, since there is then no row for it to mark. A
missing value in `bases` never marks its row: on a row that is
incomplete for its predictors, its `offset` or its `weights`, which the
`na.action` drops or returns `NA` for, it is passed by, and on any other
row it is an error, whatever `na.action` is.

With no `newdata`, `predict` answers the training rows, which have no
predictor to route, and a missing value in a per-row `offset` or
`weights` marks its row incomplete in the same way: every `na.action`
above governs it as it does at `newdata`, the default and `na.fail`
refusing it, `na.pass` returning the row with `NA` draws, and `na.omit`
and `na.exclude` dropping it, `na.exclude` padding it back. Only the
rows `na.action` keeps are read and drawn, as at `newdata`, so under one
seed a posterior predictive draw is that of the call at `newdata` with
the same action, and with the rows dropped it is that of the call on the
rows kept (except for a multinomial fit on a matrix of counts, whose own
rows draw a count vector each where `newdata` draws one category), and a
single missing value is always an error. `extract(type = "survival")`
takes an `offset` and an `na.action` too, for the fit's own subjects,
and works in the same way. The sampler's own `predict`, `predictForests`
and `getTrees` methods take no `na.action`, keep the default, and check
no per-row `offset.test` for a missing value at all: an `NA` there
reaches the engine unrouted.

## Value

`object` with the missing-response rows removed, carrying an
`"na.action"` attribute of class `"exclude"` naming them; or `object`
unchanged when no response value is missing.

## See also

[`na.omit`](https://rdrr.io/r/stats/na.fail.html),
[`na.exclude`](https://rdrr.io/r/stats/na.fail.html),
[`naresid`](https://rdrr.io/r/stats/nafns.html),
[`bart`](https://vdorie.github.io/dbarts/reference/bart.md),
[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)

## Examples

``` r
df <- data.frame(y = c(1, NA, 3, 4), x = c(1, 2, NA, 4))

# the response row goes, the predictor row stays
model.frame(y ~ x, df, na.action = na.keepPredictors)
#>   y  x
#> 1 1  1
#> 3 3 NA
#> 4 4  4

# and the fit's training values pad back to the data's own length
fit <- bart(
  y ~ x, df,
  n.samples = 20L, n.burn = 20L, n.chains = 1L, verbose = FALSE
)
length(fitted(fit)) == nrow(df)
#> [1] TRUE
```
