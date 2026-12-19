# The Data of a dbartsData Object

Read the model's variables and the number of rows of a
[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)
object.

## Usage

``` r
# S3 method for class 'dbartsData'
model.frame(formula, ...)
# S3 method for class 'dbartsData'
nobs(object, ...)
```

## Arguments

- formula, object:

  A
  [`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)
  object.

- ...:

  Not used.

## Details

`model.frame` returns the model's variables over the rows in, after
`subset` and the `na.action`, as `model.frame` of an `lm` fit does: the
response first, factors as factors, the weights in a `(weights)` column
and the offsets in the [`offset()`](https://rdrr.io/r/stats/offset.html)
and `(offset)` columns, with a terms record, so that
[`model.response`](https://rdrr.io/r/stats/model.extract.html),
[`model.weights`](https://rdrr.io/r/stats/model.extract.html) and
[`model.offset`](https://rdrr.io/r/stats/model.extract.html) read them.
Its `"na.action"` attribute is the object's. On an object that keeps its
frame it is made from the frame, a
[`poly()`](https://rdrr.io/r/stats/poly.html) term with its
coefficients; a sparse column (a `sparseVector`,
[`sparseFactor`](https://vdorie.github.io/dbarts/reference/sparseFactor.md)
or `dgCMatrix`) comes back as stored, at the rows in, and is never made
dense, so the frame holds classes a frame for `lm` could not.

A sampler's data hold the frame its `set*` methods write, one column to
each of the response as the sampler runs on it, each predictor, the
weights, the offset and, for a count or survival response, the counts or
the status; `model.frame(sampler$data)` returns it as `lm` would, a
matrix term such as `poly(x, 2)` whole, an unnamed matrix unnamed, the
matrix interface's matrix as a column `x` beside `y`, an aft fit's
response a `Surv`, and a hazard fit's the person-period rows, its events
in the column the `Surv()` call names as its status and `period` last.
The offset is the sum of the formula's
[`offset()`](https://rdrr.io/r/stats/offset.html) terms and the `offset`
argument, in `(offset)`.

On an object with no frame (`keep.data = FALSE`, or the matrix
interface) it is decoded from the block where that is exact: the
response is returned in its recorded type and levels (a factor, a
logical, a character vector, a `Surv` response where the object holds
its time and status, the count matrix for a multinomial one) and named
as the formula wrote it (`log(price)`, and `y` where no formula did), a
factor predictor as a factor over its declared levels, a matrix term
such as `poly(x, 2)` or `scale(x)` as one matrix column again, named as
the formula wrote it, with the column names the term gave (an unnamed
matrix stays unnamed, as in the frame `lm` gives), and a column the
block holds sparse as a sparse vector, sparse factor or sparse matrix.
The columns come in the formula's order, those the block holds sparse
after the others, and a column no term of the formula names (a hazard
sampler's `period`) after them. The block holds no more than the values,
so a rejoined matrix has none of the attributes
[`poly()`](https://rdrr.io/r/stats/poly.html) or
[`scale()`](https://rdrr.io/r/base/scale.html) give it (their class,
coefficients and centers); the terms record carries them in its
`predvars`, as `lm`'s does. That record is the formula's, each sparse
column listed as a term after the others, so that `lm` on the frame
stops at it as it does on the frame a formula and data give; with no
formula (the matrix interface) the frame of an object has none and
`model.response` does not read it: its first column is the response. A
sampler's data and an object built from an environment hold the frame,
and where no formula made it they give it the terms of the response on
the other columns (`y ~ x` for a matrix, and for a data frame given to
the matrix interface `y` on that frame's own columns), so that
`model.response` reads it.

`nobs` counts the rows in with a positive weight, as the build counted
them, evaluating nothing again, as `nobs` of a fit and of an `lm` fit
do; rows of weight 0 stay in the object, and a BART fit holds them in
its trees.

## Value

A data frame, and a number.

## See also

[`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md)
