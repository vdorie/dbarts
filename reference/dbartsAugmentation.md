# Augmentation Draws For A Composed Sampler

The per-observation data augmentation a non-gaussian
[`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
runs inside each sweep, callable from R under R's own random number
stream. `dbartsDrawLatents` draws the augmentation variable at a
supplied fit - the quantity
[`getLatents`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
reports for that family - and `dbartsWorkingResponse` turns a drawn
latent into the response the outer sampler regresses on. Neither touches
a sampler: an outer sampler writing its own Gibbs step around BART, or
around anything else, need not reimplement the family's augmentation.

## Usage

``` r
dbartsDrawLatents(family, fit, y, weights = NULL, offset = NULL, sigma = NULL,
                  shape = NULL, thresholds = NULL, df = NULL)

dbartsWorkingResponse(family, latent, y, weights = NULL, offset = NULL,
                      shape = NULL)
```

## Arguments

- family:

  One of `"probit"`, `"logistic"`, `"ordinal"`, `"aft"`, `"nbinom"` or
  `"student"`, matched by
  [`match.arg`](https://rdrr.io/r/base/match.arg.html); there is no
  default. `"student"` is the Student-t residual distribution
  (`family = student()` in
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md)), a
  gaussian response under a scale mixture.

- fit:

  A numeric vector of each observation's location *without* the offset -
  \\f(x_i)\\, what
  [`getFitsWithoutOffset`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  reports, or however the outer sampler computes it. Its length sets
  \\n\\.

- latent:

  A numeric vector of length \\n\\ of drawn latents, as
  `dbartsDrawLatents` returns; positive for `"logistic"` and `"nbinom"`,
  whose latents are precisions, or 0 at a row of weight 0.

- y:

  The response, of length \\n\\, constrained exactly as the sampler
  constrains it: 0 or 1 for `"probit"` and `"logistic"`, an integer
  category index in \\\[1, K\]\\ for `"ordinal"`, a non-negative integer
  count for `"nbinom"`. For `"aft"` it is the log observed (censoring)
  time, the bound the drawn log survival time is truncated below at;
  `"student"` constrains nothing.

- weights:

  `"logistic"` only, refused by name elsewhere: observation counts, not
  negative and no larger than \\10^6\\. They may be fractional, as a
  logistic sampler's may: a row of weight \\w\\ draws its latent from
  \\PG(w, \psi)\\. A weight of 0 takes the row out. `dbartsDrawLatents`
  gives it a latent of 0 and uses no random number for it.
  `dbartsWorkingResponse` gives it minus its offset, or 0 without one.

- offset:

  A numeric vector of length \\n\\ added to `fit` to form the linear
  predictor, or `NULL` for none. It, and every other value for each row,
  may be a matrix of one column or one row.

- sigma:

  `"aft"` and `"student"` only: the residual standard deviation, in
  response units.

- shape:

  `"nbinom"` only, and required there: the current shape \\r\\, a
  positive whole number no larger than \\10^6\\, as
  [`getShape`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  reports it. An `"nbinom"` location is a log mean, so the Polya-Gamma
  draw reads the log-odds \\\psi_i = f_i + o_i - \log r\\.

- thresholds:

  `"ordinal"` only, and required there: the \\K - 1\\ strictly
  increasing category boundaries in force.

- df:

  `"student"` only, and required there: the degrees of freedom \\\nu\\.

## Details

**The offset convention.** `fit` is the location *without* the offset,
the engine's own convention at every augmentation site, and the linear
predictor is formed internally as `fit + offset`. The two arguments are
therefore not interchangeable, and the pair of functions is what tells
them apart: `dbartsDrawLatents(fit = f, offset = o)` and
`dbartsDrawLatents(fit = f + o, offset = NULL)` draw from the same
distribution and agree, while `dbartsWorkingResponse` *differs* between
the two, the working response being stated in units the offset has been
taken out of. Pass the offset as `offset` to both.

**Why two functions.** For `"probit"`, `"ordinal"` and `"aft"` the
latent is a LOCATION and the working response is that location less the
offset. For `"logistic"` and `"nbinom"` it is a PRECISION - the
Polya-Gamma \\\omega_i\\ - and what the outer sampler regresses on is
\\w_i (y_i - 1/2) / \omega_i - o_i\\ and \\(y_i - r) / (2 \omega_i) +
\log r - o_i\\ respectively, under per-row precision weights
\\\omega_i\\. For `"student"` the latent is the scale-mixing
\\\lambda_i\\, which weights the row rather than entering the response,
so the working response is the gaussian one. An outer sampler that
regresses on the latent itself is fitting a different model, which is
the composition defect these functions exist to prevent.

**Random numbers.** The draws come from R's own stream, through a
generator created and destroyed within the call:
[`set.seed`](https://rdrr.io/r/base/Random.html) reproduces them, they
advance the stream, and they compose with any other R draw. `"logistic"`
and `"nbinom"` take one number from the stream, whatever its
[`RNGkind`](https://rdrr.io/r/base/Random.html), as the seed of a
generator of their own, and draw each latent as a sampler draws one
afresh. In rare cases rounding error leaves such a draw undecided; it is
then made again, and a warning gives the number of these. The draws
never touch a sampler's chain generator, which is seeded separately and
never advances R's stream. That stream is *not* thread safe, so these
functions must not be called from a worker thread; call them on the main
thread and hand the result to the workers.

## Value

A numeric vector of length \\n\\. `dbartsDrawLatents` carries a
`"quantity"` attribute of `"location"` (`"probit"`, `"ordinal"`,
`"aft"`) or `"precision"` (`"logistic"`, `"nbinom"`, `"student"`),
matching what
[`getLatents`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
reports for that family. For `"logistic"` and `"nbinom"`, a row whose
Polya-Gamma log-odds is not finite, as when `fit + offset` overflows,
gets a latent of `NaN`, or 0 where its weight is 0.

## See also

[`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md),
whose `getLatents`, `getFitsWithoutOffset` and `getShape` methods report
the same quantities from inside a running sampler.

## Examples

``` r
set.seed(99)
f <- rnorm(50L)
o <- rep(0.25, 50L)
y <- rbinom(50L, 1L, pnorm(f + o))

# one Albert-Chib step: the truncated-normal latent at the current fit, then
# the response the outer sampler regresses on
z <- dbartsDrawLatents("probit", fit = f, y = y, offset = o)
attr(z, "quantity")
#> [1] "location"
head(dbartsWorkingResponse("probit", latent = z, y = y, offset = o))
#> [1]  0.3553914 -0.4324456 -1.3783459  0.6824471  0.3779343 -0.6559072

# logistic draws a PRECISION, so its working response is a quotient, not the
# latent shifted
w <- dbartsDrawLatents("logistic", fit = f, y = y, offset = o)
head(dbartsWorkingResponse("logistic", latent = w, y = y, offset = o))
#> [1]  5.5978413 -2.3038998 -0.9423015  2.1995079  2.7684670 -3.3050673
```
