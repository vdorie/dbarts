# The Columns New Rows Need For A Formula

A formula can use variables that are not columns of the data.
`newdataVars` says which columns new rows need before each of its terms
can be evaluated on them. It is for the authors of a `predict` method.

## Usage

``` r
newdataVars(formula, data = NULL, env = environment(formula))
```

## Arguments

- formula:

  A formula, or the [`terms`](https://rdrr.io/r/stats/terms.html) of a
  model frame. Its variables are read as
  [`model.frame`](https://rdrr.io/r/stats/model.frame.html) reads them,
  and the response is left out. Or a named list of expressions, such as
  `list(offset = quote(log(n)))`, for arguments that are not part of the
  formula.

- data:

  The data of the fit: a data frame, a list, an environment, or `NULL`
  for none.

- env:

  The environment for what is not in `data`. It must be given with a
  list of expressions.

## Details

One number, or a table that a column looks up, is kept from the fit, and
new rows do not need it. A variable with a value for each training row
is asked for: new rows need a column of its name. So is one that the
code reads without naming it, as `get("v")` does.

Some values belong to the training rows and to no variable that a column
could replace, as those of `rates$v` and `x + rep(0:1, each = 50)` do.
Such a term is `held`: it cannot be evaluated on new rows.

A term can also name a value of the global environment or an option, as
`globalenv()$k` and `getOption("digits")` do. Such a term is held only
if that value has a value for each training row. One that uses them in
another way, such as `with(globalenv(), k)`, is always held.

Check `columns` against the names of the new rows before evaluating a
term. A column that is missing could otherwise be found in `env`, with
the training rows' values. A column of the new rows is read before a
value kept from the fit, as it is by
[`predict.lm`](https://rdrr.io/r/stats/predict.lm.html).

A term is judged by what it does on the training rows. In
`ifelse(is.na(x), v, x)` a `v` from outside `data` is never used if no
training row has a missing `x`. If `v` is one number or a table, its
value is kept. If it has a value for each training row, it is not in
`columns` but in `unread`, and new rows that use it get an error that
asks for a column `v`. The same holds for a list, an environment or
another object with a value for each training row anywhere in it, even
if the term uses something else of it, as `coef(fit)[1]` does of a model
fit. Make what you use a variable of its own: `slope <- coef(fit)[1]`.

Some cases cannot be told apart from a table, and new rows can then get
the training rows' values without an error. They are terms that no
training row makes use such values, for example:

- a vector longer than the training data that has their values in it, as
  `vv[seq_along(x)]` with `vv <- c(v, v)`;

- their values split or put in another shape, as `split(v, g)` and
  `matrix(v, 30)` do;

- a variable that a function you wrote uses only on some rows. Make it
  an argument of the function.

To judge a term it is evaluated several times: on all the training rows
but one, on the training rows in another order, and with half of the
values from outside `data` set to `NA`. The random number stream is put
back each time. A function that you wrote is called too, so it must
allow this, and anything else it does, such as counting its calls, is
done again.

A saved `env` takes the variables of the function that called
`newdataVars` with it, because its parent does, and they can be large.
To leave them out, use `parent.env(needs$env) <- topenv()` on the result
`needs`, unless the terms call functions defined there.

## Value

A list:

- columns:

  A list with an element for each variable, named as
  [`model.frame`](https://rdrr.io/r/stats/model.frame.html) names its
  columns: the names of the columns that new rows need for it. For a
  held variable, its own name.

- outside:

  The names in `columns` that are not in `data`, without those of held
  variables. It is empty if `data` is `NULL`.

- held:

  The names of the variables whose values belong to the training rows,
  or that could not be evaluated.

- unread:

  The names of variables with a value for each training row that no
  training row used, if a column could replace them. Some new rows may
  need them, so pass on those that are columns of the new rows.

- env:

  The environment to evaluate the terms in on new rows. It holds the
  values kept from the fit, and its parent is `env`.

## See also

[`model.frame`](https://rdrr.io/r/stats/model.frame.html),
[`all.vars`](https://rdrr.io/r/base/allnames.html),
[`makepredictcall`](https://rdrr.io/r/stats/makepredictcall.html)

## Examples

``` r
data <- data.frame(y = rnorm(6), x = 1:6, g = rep(1:3, 2))
v <- rnorm(6)
k <- 2
sizes <- c(10, 20, 40)

needs <- newdataVars(y ~ I(x * k) + sizes[g] + log(abs(v)), data)
needs$columns
#> $`I(x * k)`
#> [1] "x"
#> 
#> $`sizes[g]`
#> [1] "g"
#> 
#> $`log(abs(v))`
#> [1] "v"
#> 
needs$outside
#> [1] "v"

# evaluate a term on new rows, once they have its columns
newdata <- data.frame(x = 7:8, g = c(3, 1))
term <- quote(sizes[g])
setdiff(needs$columns[["sizes[g]"]], names(newdata))
#> character(0)
eval(term, newdata, needs$env)
#> [1] 40 10

# a predict method passes on the columns that all new rows need, and those that some may
needs <- newdataVars(~ ifelse(is.na(x), v, x), data)
newdata <- data.frame(x = c(7, NA), v = 1:2, other = 0)
used <- c(unlist(needs$columns), needs$unread)
newdata[intersect(names(newdata), used)]
#>    x v
#> 1  7 1
#> 2 NA 2

# an offset given as an expression
newdataVars(list(offset = quote(v / 2)), data, environment())$columns
#> $offset
#> [1] "v"
#> 
```
