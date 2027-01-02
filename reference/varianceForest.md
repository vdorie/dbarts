# Variance Forest Specification for Heteroscedastic BART

Build the specification of the heteroscedastic variance forest (HBART;
Pratola, Chipman, George, and McCulloch 2020). Pass the result as the
`variance` argument of
[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md),
[`dbartsSpec`](https://vdorie.github.io/dbarts/reference/dbartsSpec.md),
or [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) - the
same argument that already accepts the plain selector (`NULL`/`FALSE`
for none, `TRUE`/a one-sided formula/a character or integer column
selector for the predictors driving the variance). This constructor is
the other accepted type of that one argument, adding the variance
forest's own tree count and structure prior alongside the column
selection.

The constructor is not exported: it resolves by bare name inside the
arguments that take it, and elsewhere is written
`dbartsForests$varianceForest(...)`; see
[`dbartsForests`](https://vdorie.github.io/dbarts/reference/dbartsForests.md).

## Usage

``` r
varianceForest(
    vars = NULL, n.trees = NULL, base = NULL, power = NULL,
    proposal.probs = NULL, n.perturb.cuts = NULL)
```

## Arguments

- vars:

  Which predictors drive the variance surface, written as
  [`forest`](https://vdorie.github.io/dbarts/reference/forest.md)'s
  `vars` is: bare terms (`x1 + x2`), a one-sided formula in place or
  held in a variable (`~ x1 + x2`, the tilde accepted and never
  required), or a character or integer column selector (a bare factor
  term name expands to its indicator columns). `NULL` (the default)
  reads *every* predictor - the object's own “unrestricted” reading,
  distinct from `variance = NULL`, which declares no variance forest at
  all.

- n.trees:

  The number of variance trees. `NULL` (the default) takes the variance
  forest's own default of `40`, the same value `variance = TRUE` and the
  other plain-selector forms use. Two or more trees need a `chisq()`
  residual prior with `df` above 2: each tree's prior is calibrated to
  the residual prior's mean of \\\sigma^2\\, which is infinite at `df` 2
  or below. One tree takes the residual prior itself, at any `df`. A
  `fixed()` residual prior is refused with any number of trees: it holds
  one noise level for every row.

- base, power:

  The variance forest's tree-structure prior. `NULL` (the default)
  inherits the mean forest's `base` and `power`, those of the fitting
  function or the lone mean forest's own.

- proposal.probs, n.perturb.cuts:

  The variance forest's proposal mixture and perturb window, as
  [`dbartsControl`](https://vdorie.github.io/dbarts/reference/dbartsControl.md)
  describes each. Each one stated here governs the variance forest and
  each one left out takes the control's: `$setControl` changes it only
  where none is stated here, and one stated here is changed by
  `$setVarianceForest`, not by `$setControl`. A stated `proposal.probs`
  is a whole mixture, filled against the package defaults as
  [`dbartsControl()`](https://vdorie.github.io/dbarts/reference/dbartsControl.md)'s
  is. `n =` and `p =` each abbreviate more than one argument, so write
  `n.trees` and `power` in full.

## Details

A second ensemble models the residual variance surface \\s^2(x)\\ as a
product of scaled-inverse-chi-squared (multiplicative) leaves, so \\y_i
= f(x_i) + s(x_i)\epsilon_i\\, coupled to the mean forest through the
per-observation precision. Gaussian and `"aft"` (survival) responses and
constant leaves only - the latent families route their own precisions
through the same channel; monotone constraints are not supported. Under
`"aft"` the surface is the dispersion of log survival time, and a
right-censored observation's latent log-time is redrawn at its own
\\s(x_i)\\. Every value is validated when a sampler is built.

**The prior on the noise, and where it comes from.** The model and the
form of its prior are HBART's (Pratola and others 2020): a prior for one
residual variance is split over the variance trees, so that their
product has the same prior mean. The prior that is split is the residual
prior of the family, `gaussian(sigma = chisq(df = 3, quant = 0.9))`
unless you say otherwise (`aft(sigma = )` under `"aft"`). Those two
numbers are the defaults of Chipman, George, and McCulloch (2010) for
*constant* noise, carried over here; they were not derived for noise
that varies. HBART's authors use `df = 10` in their examples, and center
the prior on the standard deviation of the response.

With a variance forest `df` also says how far the prior lets the noise
move, both as a whole and from row to row. At the default of 40 trees,
the prior puts a row's \\s(x)\\ within a factor of 2.8 of its center
with probability 0.95 at `df = 3`, and within a factor of 1.6 at
`df = 10`. The center, the prior median of \\s(x)\\, is 0.58 times
`sigest` at `df = 3` and 0.74 times at `df = 10`, both with
`quant = 0.9`. In our simulations a `df` of about 8, with `quant` chosen
to keep the center or to raise it to `sigest`, estimated the noise
better than 3 where the noise was constant. Where it varied strongly it
did worse, and its intervals for \\s(x)\\ were too narrow. If you expect
the noise to be nearly constant, you may want a larger value, such as
`family = gaussian(sigma = chisq(10, 0.9))`, or
`aft(sigma = chisq(10, 0.9))` under `"aft"`; we have not tested that
one. The default may change in a later version; write the prior out
where a result must not move with it.

## Value

A `dbartsVarianceForest` specification object, resolved when a sampler
is built.

## References

Chipman, H.A., George, E.I., and McCulloch, R.E. (2010) BART: Bayesian
additive regression trees. *The Annals of Applied Statistics*, **4**(1),
266–298.

Pratola, M.T., Chipman, H.A., George, E.I., and McCulloch, R.E. (2020)
Heteroscedastic BART via multiplicative regression trees. *Journal of
Computational and Graphical Statistics*, **29**(2), 405–417.

## See also

[`dbartsForests`](https://vdorie.github.io/dbarts/reference/dbartsForests.md),
[`dbartsPriors`](https://vdorie.github.io/dbarts/reference/dbartsPriors.md),
[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md),
[`dbartsSpec`](https://vdorie.github.io/dbarts/reference/dbartsSpec.md),
[`bart`](https://vdorie.github.io/dbarts/reference/bart.md)

## Examples

``` r
set.seed(0)
n <- 200L
x <- matrix(runif(n * 2), n, 2, dimnames = list(NULL, c("x1", "x2")))
s <- ifelse(x[, 1] > 0.5, 0.3, 1.2)
y <- 2 * x[, 1] + s * rnorm(n)

## every predictor drives the variance, 20 variance trees
fit <- bart(x, y,
             variance = varianceForest(n.trees = 20L),
             n.trees = 25L, n.samples = 20L, n.burn = 20L,
             n.chains = 1L, verbose = FALSE)

## restricted to x1, with its own tree-structure prior
fit.restricted <- bart(x, y,
                        variance = varianceForest(vars = ~x1, n.trees = 20L,
                                                  base = 0.9, power = 1.5),
                        n.trees = 25L, n.samples = 20L, n.burn = 20L,
                        n.chains = 1L, verbose = FALSE)

dbartsForests$varianceForest(vars = ~x1, n.trees = 20L, base = 0.9, power = 1.5)
#> dbarts variance forest specification
#>   vars           = x1
#>   n.trees        = 20L
#>   base           = 0.9
#>   power          = 1.5
#>   proposal.probs = <control's>
#>   n.perturb.cuts = <control's>
```
