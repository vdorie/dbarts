# Test Rows That Are Other Rows with Some Variables Changed

Asks for results at the rows of a fit with one or more variables
changed, without building those rows. Give it to `predict` as `newdata`,
to [`bart`](https://vdorie.github.io/dbarts/reference/bart.md),
[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) or
[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)
as `test`, or to a
[`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)'s
`setTestPredictor`, `setTestPredictorAndOffset`, `predict` or
`samplePriorPredictive`.

## Usage

``` r
at(..., data = NULL)

# S3 method for class 'dbartsAt'
print(x, ...)
```

## Arguments

- ...:

  For `at`, the changes, each written as `variable = value`, where
  `value` is an expression in the variables of the rows, as in
  `z = 1 - z`. A list gives several settings, as in `z = list(0, 1)`.
  Not used by `print`.

- data:

  The rows to change, in any form that the function given the result
  takes rows in. `NULL`, the default, means the rows of the fit or the
  sampler itself: those it was made from, after `subset` and
  `na.action`. Write the name in full; a shorter one is taken as a
  variable to change.

- x:

  The result of `at`.

## Details

A result for `at(...)` has the values that the same call gives for the
rows built by hand. For a fit to a data frame `d`,
`predict(fit, at(z = list(0, 1)))` has the values of

    predict(fit, rbind(transform(d, z = 0), transform(d, z = 1)))

with one more dimension, the last, for the settings. A setting is one
way to change every row. Values that a fit computed from a column, such
as `log(x)`, and that a setting leaves alone are the fit's own, so the
two can differ in the last digits.

### Values

A value is worked out in the rows, and gives one number or label for all
rows or one for each row. A factor is set by a label, as in `g = "b"`.
The changes are made in the order written, and each sees those before
it, so `at(z = 0, x = x * z)` sets `x` to 0. A computed column of the
data follows only if it is changed too: where the data have a column
`zx` that holds `z * x`, write `at(z = list(0, 1), zx = z * x)`. A term
of the formula, such as `log(x)` or an
[`offset()`](https://rdrr.io/r/stats/offset.html), follows by itself.

A list gives one setting for each element: `z = list(0, 1)`,
`x = as.list(quantile(x, 1:19 / 20))` or
`dose = list(observed = dose, more = 1.1 * dose)`. Several lists are
crossed, and the first varies fastest. A vector such as `z = c(0, 1)` is
one value for each row, so it is an error unless there are as many rows.

### Labels

The settings are labeled by the names of the list, so the quantiles
above are `"5%"` to `"95%"`, and otherwise by their values, `"0"` and
`"1"`. Crossed lists give labels such as `"x1 = 0.2, x2 = 3"`. With no
list there is one setting, labeled by what was written, such as
`"z = 1 - z"`. Two settings of a variable may not have one label; name
the elements of the list to tell them apart.

### Names in a value

A name in a value is a column of the rows if there is one. Any other
name keeps the value it had when `at` was called, so changing that
variable later changes nothing, and a variable that did not exist then
is an error when the rows are used.

A column comes before a variable of yours with its name, even a column
that the fit does not use. If the data have a column `shift`,
`at(x = x + shift)` means that column, whatever your own `shift` is. If
the fit did not use that column, it is an error. Give your variable a
name that is not in the data:

    by <- 0.5
    at(x = x + by)

A fit or a sampler keeps its test rows and does not keep a function you
wrote yourself, so there a value may call only functions of packages.
Work out the values first and use them, or give the `at` to `predict`,
which takes any function.

### What cannot be changed

It is an error to set a variable that the fit does not use in its
predictors, offset or weights, the response, or the `period` of a
discrete-time hazard fit. A fit to a matrix whose columns have no names
has no variable to set. A hazard model's rows under `at` are each
subject's at every period, with the values of the subject's first row: a
predictor that changes from period to period, as rows given to `setData`
may hold, is read from the first alone.

These take rows but not `at`: `bartBT`, the `newdata` of
[`pdbart`](https://vdorie.github.io/dbarts/reference/pdbart.md) and
`pd2bart`, and a sampler's `predictForests` and `getTrees`. Nor do
[`xbart`](https://vdorie.github.io/dbarts/reference/xbart.md), the
arguments that hold the data to fit, or a sampler's `setPredictor` and
`setData`.

### Variables that a value may use

The rows are the fit's own, as they were when it was fit, whatever has
become of the data since: a value may use any variable that the fit's
formula, offset or weights read, `x` in `log(x)` too. It is an error to
use a column that the fit did not read, as in `at(x = other)`; give the
rows as `data`.

### Missing values

A row with a missing value in a setting is treated as `predict` treats
such a new row, by its `na.action`, and in that setting alone. With
`na.action = na.pass`, `at(x = list(1, NA))` gives numbers in the first
setting and, if `x` had no missing values in training, `NA` in the
second. It is an error if the `na.action` would leave rows out, as
`na.omit` does, since every setting has the same rows.

### Offsets and weights

An offset written in terms of columns, and weights so written, are
worked out again on the changed rows, as `predict` does for new rows.
Other values, one for each training row, stay with their rows. An
expression that depends on the other rows, such as
`log(e) - mean(log(e))`, has such values too: when `at` sets a variable
in it, it is an error unless you give an `offset`, and for weights the
draws of `type = "ppd"` are at weight 1, with a warning. With `data`
they belong to other rows, and an offset has to be given. The groups of
an [`rbart_vi`](https://vdorie.github.io/dbarts/reference/rbart.md) fit
are then read from `data` too, or given as `group.by`.

An `offset`, `offset.test` or `weights` given along with `at` is one
number, one for each row that is changed, the same in every setting, or
one for each row and setting, as a matrix or with the rows of the first
setting first. The offset of a multinomial fit has a column for each
category, and one row for each row that is changed.

### Shape of the result

The settings are always the last dimension of a fit's result, and are
kept when there is one setting:

|                              |                                      |
|------------------------------|--------------------------------------|
| `predict`, `extract`         | draws x rows x settings              |
| with `combineChains = FALSE` | chains x draws x rows x settings     |
| with `ci.level`              | rows x 3 x settings                  |
| `fitted`                     | rows x settings                      |
| probabilities of categories  | draws x rows x categories x settings |
| `type = "survival"`          | draws x times x rows x settings      |

The elements of a fit that hold test results, `yhat.test` and the
others, have it too, as do `offset.test` and `weights.test`. Element
`at.test` of a fit says how they are laid out.

A sampler's `run()$test` and `predict` give rows x settings x samples,
and a last dimension for the chains if there are several. Its
`samplePriorPredictive` gives draws x rows x settings.

### In a sampler

Without `data`, the test rows of a
[`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
follow its training rows. After `setPredictor` or
`updatePredictorPerObservationJointly` they are the new training rows
with the changes made. A value is worked out again only when a column it
uses has changed. With `data` they stay as they are. `setData` replaces
the test rows with those of the new data object, or with none if it has
none.

If a value cannot be worked out from new predictors, `setPredictor`
stops and changes nothing. In a sampler of `y ~ log(x) + z`, new values
of `log(x)` do not say what `x` is, so with `at(x = 2 * x)` as its test
rows a change of `log(x)` stops, and a change of `z` does not; give such
rows with `data` to change both. A data frame with new values of `x` has
the same effect, even if a term such as `x > 2` stays the same. With
`forceUpdate = "partial"`, and in
`updatePredictorPerObservationJointly`, only some rows may take their
new values, and an expression that gives an error at those that did so
leaves the predictors changed and the sampler with no test rows. The
error says so.

Unless an `offset.test` is given, each test row has the offset of its
training row, and follows it when `setOffset`, or compiled code, gives
the training rows another. If the offset uses a variable that is
changed, as in `y ~ x + offset(5 * z)` with `at(z = 1)`, the difference
that the change makes is added, so the offset given to `setOffset` is
that of the training rows as they are. After `setPredictor` the
difference is worked out from the new predictors, while the offset of
the training rows stays as it is until `setOffset` changes it. The
offset for each category of a multinomial model, which
`setCategoryOffset` changes, is followed too. `setTestOffset` gives the
test rows an offset of their own, which then stays. So does the offset
of rows given with `data`, and that of a hazard model, whose test rows
are not its training rows. New predictors can change the number of
settings, as with `at(z = as.list(unique(z)))`. An offset that stays is
then used for the new settings if it is the same in every setting, and
otherwise `setPredictor` stops.

Their weights are the training rows' own when they are made, and stay as
they are when the predictors change, unless the number of settings does:
they are then the training rows' own again, but for a hazard model,
whose test rows are not its training rows. `setTestPredictor` with a
`column` is an error; give a new `at`.

### Cost

The result has a number for each draw, row and setting: 1,000 draws at
1,000 rows and 20 settings take 160 MB. The changed rows are built, one
copy of the rows for each setting, before the results are computed. A
fit or a sampler that has `at` as its test rows computes results for all
of them at every draw that it keeps. For averages over many settings,
use fewer rows or settings at a time, or
[`pdbart`](https://vdorie.github.io/dbarts/reference/pdbart.md), which
averages as it goes.

## Value

An object of class `"dbartsAt"`, which holds what was written and the
values of the names in it that may not be columns. Nothing is worked out
until it is used, so one object can be used with several fits, and can
be saved.

`print` shows the call, and returns its argument invisibly.

## See also

[`bart`](https://vdorie.github.io/dbarts/reference/bart.md) and
[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md), whose
`test` takes one;
[`pdbart`](https://vdorie.github.io/dbarts/reference/pdbart.md) for
partial dependence plots

## Examples

``` r
## the effect of a treatment z on every row
set.seed(0)
n <- 80
d <- data.frame(x = runif(n), z = rbinom(n, 1, 0.5))
d$y <- d$x + d$z * (d$x > 0.5) + rnorm(n, 0, 0.2)

fit <- bart(y ~ x + z, d, keepTrees = TRUE, n.trees = 25L, n.samples = 50L,
            n.burn = 50L, n.chains = 2L, n.threads = 1L, verbose = FALSE)

p <- predict(fit, at(z = list(control = 0, treated = 1)))
dim(p)
#> [1] 100  80   2
effect <- p[, , "treated"] - p[, , "control"]

## its average over the rows, for each draw, and an interval
quantile(rowMeans(effect), c(0.05, 0.5, 0.95))
#>        5%       50%       95% 
#> 0.4089672 0.4816502 0.5349614 

## a dose curve: the average prediction at each value of x, with an interval.
## Average over the rows within each draw first, then summarize the draws.
dose <- seq(0.1, 0.9, by = 0.2)
grid <- predict(fit, at(x = as.list(dose)))
curve <- apply(grid, c(1, 3), mean)
bands <- apply(curve, 2, quantile, c(0.05, 0.5, 0.95))
matplot(dose, t(bands), type = "l", lty = c(2, 1, 2), col = 1,
        xlab = "x", ylab = "average prediction")


## the other value of z for each row, worked out as the model is fit
flipped <- bart(y ~ x + z, d, test = at(z = 1 - z), n.trees = 25L,
                n.samples = 50L, n.burn = 50L, n.chains = 2L,
                n.threads = 1L, verbose = FALSE)
str(flipped$yhat.test)
#>  num [1:100, 1:80, 1] 1.01 0.869 0.937 0.921 0.899 ...
#>  - attr(*, "dimnames")=List of 3
#>   ..$ : NULL
#>   ..$ : chr [1:80] "1" "2" "3" "4" ...
#>   ..$ : chr "z = 1 - z"
```
