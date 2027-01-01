# dbarts as a Component

A `dbartsSampler` is a mutable object that runs one sweep at a time, so
BART can be a conditional model inside a larger Gibbs or
Metropolis-Hastings scheme rather than the whole of it. Seven recipes
follow. The first six are complete, runnable outer samplers; each
answers the same three questions, which are the ones a composition gets
wrong:

- **which channel** the outer block writes – response, offset, weights,
  sigma, or a predictor column;
- **which fit** the outer block reads back, since the six reporting
  methods do not report the same quantity
  ([`?dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md),
  “Reading the fit”);
- **whose prior** is in force, since a swapped response does not
  re-anchor the leaf prior the sampler was built with.

`?dbarts-embedding` is the reference page for the channels and the
reads; this vignette is the worked set. Recipes 1 through 6 are each
also a cell in the package’s test suite, because a composition that runs
to completion can still be sampling the wrong posterior. The seventh
recipe is different in kind: it drives
[`bart()`](https://vdorie.github.io/dbarts/reference/bart.md) itself
through a compiled per-draw callback rather than a `dbartsSampler` loop,
and is not evaluated here, since it needs a C++ compiler and packages
`dbarts` does not depend on.

Throughout, `run(0L, 1L)` advances the sampler exactly one sweep, and
every recipe builds its sampler the same way:

``` r

n <- 200L
nBurn <- 100L
nDraws <- 100L
nTrees <- 25L

# a single seeded chain that serializes no state on a per-sweep mutation
recipeControl <- function(seed) {
  dbartsControl(n.chains = 1L, n.threads = 1L,
                updateState = FALSE, seed = seed)
}
```

## 1. Data augmentation written in R

A binary response is fit by drawing a per-observation latent and
regressing on it. `dbarts` will do this internally with
`family = "probit"`, but an outer sampler that needs the latent for its
own blocks – a selection equation, a shared factor – can run the
Albert-Chib step itself with `dbartsDrawLatents` and
`dbartsWorkingResponse` over an ordinary gaussian sampler.

Two details make it correct rather than merely runnable. The sampler’s
residual standard deviation is pinned at 1 with
`family = gaussian(sigma = fixed(1))`, because the augmented model has
no free residual scale. And the leaf prior is stated with
`setLeafPrior`, because a gaussian sampler built on a cold-start vector
would otherwise inherit its prior scale from that vector’s range – an
accident of the starting values, not a modeling choice.

``` r

set.seed(101L)
x <- matrix(runif(n * 3L), n, 3L)
fTrue <- 2 * (x[, 1L] - 0.5) + sin(2 * pi * x[, 2L])
o <- rep(0.25, n)
y <- rbinom(n, 1L, pnorm(fTrue + o))
control <- recipeControl(31L)

# the outer sampler: a gaussian sampler on the working response, sigma pinned
# at 1. The leaf prior's center is the midrange of the response it is built on
# (read it back with getLeafPrior()$prior.mean), so it is built on 2 * y - 1,
# midrange 0, the center a native probit sampler uses
outer <- dbarts(x, 2 * y - 1, control = control, n.trees = nTrees,
                family = gaussian(sigma = fixed(1)))
outer$setLeafPrior(normal(sd = 1))

composed <- matrix(0, n, nDraws)
for (i in seq_len(nBurn + nDraws)) {
  # the fit WITHOUT the offset is what the augmentation conditions on; both
  # helpers form the linear predictor themselves as fit + offset
  z <- dbartsDrawLatents("probit", outer$getFitsWithoutOffset(), y, offset = o)
  outer$setResponse(dbartsWorkingResponse("probit", z, y, offset = o))
  outer$run(0L, 1L)
  if (i > nBurn) composed[, i - nBurn] <- outer$getFitsWithoutOffset()
}

# a native probit sampler, given the SAME leaf prior, targets the same posterior
native <- dbarts(x, y, offset = o, family = "probit", control = control,
                 n.trees = nTrees,
                 leaf.prior = normal(sd = 1))
nativeFit <- rowMeans(native$run(nBurn, nDraws)$train) - o
c(agreement = cor(rowMeans(composed), nativeFit),
  signal = cor(rowMeans(composed), fTrue))
```

    ## agreement    signal 
    ## 0.9920678 0.9211132

Agreement, not identity: these are two chains of one posterior, so they
differ by Monte Carlo error. The package’s tests state the tolerance.

## 2. An outer block on the offset channel

The offset is the channel for anything additive that another block owns.
Here the model is partially linear,
$`y_i = f(x_i) + \alpha w_i + \epsilon_i`$: BART holds $`f`$, a
conjugate normal block holds $`\alpha`$, and each writes its own
contribution into the other’s conditioning through `setOffset`.

The **seeding contract** is the whole of the correctness argument. The
offset in force during a sweep must be the value the outer block
currently holds, so the sampler is created with the initial offset
installed and `setOffset` is called before `run`, never after. A sampler
run once against a stale offset has drawn $`f`$ from the wrong
conditional, and nothing later reports it.

``` r

alphaTrue <- 1.25
tau <- 2

set.seed(11L)
x <- matrix(runif(n * 3L), n, 3L)
w <- rnorm(n)
fTrue <- 3 * (x[, 1L] - 0.5)^2 + sin(2 * pi * x[, 2L])
y <- rnorm(n, fTrue + alphaTrue * w, 0.5)

alpha <- 0
control <- recipeControl(8L)
# created WITH the offset the loop's first sweep will run against
sampler <- dbarts(x, y, offset = alpha * w, control = control, n.trees = nTrees)

keepAlpha <- rep(NA_real_, nDraws)
for (i in seq_len(nBurn + nDraws)) {
  sampler$setOffset(alpha * w)              # install, then sweep
  sampler$run(0L, 1L)
  f <- as.numeric(sampler$getFitsWithoutOffset())
  sigma <- as.numeric(sampler$getSigmas())
  v <- 1 / (sum(w * w) / sigma^2 + 1 / tau^2)
  alpha <- rnorm(1L, v * sum(w * (y - f)) / sigma^2, sqrt(v))
  if (i > nBurn) keepAlpha[i - nBurn] <- alpha
}

c(mean = mean(keepAlpha), sd = sd(keepAlpha), truth = alphaTrue)
```

    ##       mean         sd      truth 
    ## 1.24816649 0.03742728 1.25000000

### Checking the composition

Recovering the truth on one data set is not evidence that a sampler
targets its posterior. `dbartsValidateComposition` runs simulation-based
calibration over the same one-sweep step: it draws $`\theta_0`$ from the
prior, simulates data at it, starts the chain there, and ranks each
functional’s value at $`\theta_0`$ among the retained draws. Uniform
ranks are what a correct kernel produces.

Stating the prior draw here means drawing $`f`$ from BART’s own prior,
which `sampleTreesFromPrior` and `sampleLeafParametersFromPrior` do on
the sampler itself. The problem is deliberately small, since every
replication runs a full chain.

``` r

nSbc <- 60L
sigma0 <- 1
tauSbc <- 1

set.seed(4L)
xSbc <- matrix(runif(nSbc * 2L), nSbc, 2L)
wSbc <- rnorm(nSbc)
sbcControl <- dbartsControl(n.chains = 1L, n.threads = 1L,
                            updateState = FALSE)

# the response the sampler is BUILT on fixes the response transform, and the
# leaf prior is then stated outright, so every replication shares one prior
newSampler <- function() {
  s <- dbarts(xSbc, seq(-3, 3, length.out = nSbc), control = sbcControl,
              n.trees = 10L,
              family = gaussian(sigma = fixed(sigma0^2)))
  s$setLeafPrior(normal(sd = 1))
  s
}

drawPrior <- function() {
  s <- newSampler()
  s$sampleTreesFromPrior()
  s$sampleLeafParametersFromPrior()
  list(sampler = s, f = as.numeric(s$getFitsWithoutOffset()),
       alpha = rnorm(1L, 0, tauSbc))
}
simulateData <- function(theta0)
  rnorm(nSbc, theta0$f + theta0$alpha * wSbc, sigma0)
initState <- function(theta0, data) {
  theta0$sampler$setResponse(data)
  list(sampler = theta0$sampler, y = data, f = theta0$f, alpha = theta0$alpha)
}
step <- function(state) {
  state$sampler$setOffset(state$alpha * wSbc)
  state$sampler$run(0L, 1L)
  state$f <- as.numeric(state$sampler$getFitsWithoutOffset())
  v <- 1 / (sum(wSbc * wSbc) / sigma0^2 + 1 / tauSbc^2)
  state$alpha <- rnorm(1L, v * sum(wSbc * (state$y - state$f)) / sigma0^2,
                       sqrt(v))
  state
}
functionals <- function(state) c(alpha = state$alpha, f.mean = mean(state$f))

dbartsValidateComposition(drawPrior, simulateData, initState, step,
                          functionals, n.replications = 40L, n.draws = 50L,
                          n.thin = 5L, n.burn = 20L, seed = 12L)
```

    ## 
    ## Call:
    ## dbartsValidateComposition(drawPrior = drawPrior, simulate = simulateData, 
    ##     init = initState, step = step, functionals = functionals, 
    ##     n.replications = 40L, n.draws = 50L, n.thin = 5L, n.burn = 20L, 
    ##     seed = 12L)
    ## 
    ## 40 replications, 50 draws each (thin 5, burn 20)
    ## band alpha 0.05 over 2 functional(s) is 0.025; uniform mean rank 25.0
    ## 
    ##  functional mean.rank ecdf.diff  band chisq.p  ks.p verdict
    ##       alpha      24.4    0.0897 0.223   0.886 0.859    PASS
    ##      f.mean      23.3    0.1040 0.223   0.395 0.601    PASS

Reporting `v * sum(wSbc * (state$y - state$f)) / sigma0^2` in place of
the draw – the defect this diagnostic exists to catch – flags `alpha`
here, and is a test cell of its own.

## 3. Several forests, one prior budget

An additive decomposition $`f(x) = \sum_{k=1}^K g_k(x)`$ over $`K`$
samplers is ordinary backfitting: each sampler regresses on the partial
residual through `setResponse`. What does not come for free is the
prior. Each sampler was built on the full response, so each carries a
leaf prior sized for the *whole* of $`f`$; their sum then has
$`\sqrt{K}`$ times the prior standard deviation a single sampler would
have, and nothing warns about it.

`setLeafPrior(normal(sd = base / sqrt(K)))` restates each forest’s share
of one budget. The prior’s center is inherited the same way: each
sampler’s leaf prior is centered at the midrange of the response it was
built on (`getLeafPrior()$prior.mean`), so the composed prior is
centered at $`K`$ times that midrange, not at the response’s. Build each
sampler on `y - (K - 1) / K * mean(range(y))`, which leaves the range
alone and puts each center at $`1/K`$ of the response’s, to center the
sum where a single sampler’s would be; `setResponse` does not move it.
The check below draws from the composed prior directly –
`sampleTreesFromPrior` acts on the engine, so it sees what
`setLeafPrior` wrote – and compares it with a single sampler’s.

``` r

K <- 2L

set.seed(21L)
x <- matrix(runif(n * 4L), n, 4L)
colnames(x) <- paste0("x", 1:4)
fTrue <- 2 * sin(pi * x[, 1L]) + x[, 2L] + 3 * (x[, 3L] - 0.5)^2 - 2 * x[, 4L]
y <- rnorm(n, fTrue, 0.5)

control <- recipeControl(5L)
blocks <- list(x[, 1:2, drop = FALSE], x[, 3:4, drop = FALSE])
samplers <- lapply(blocks, function(xb) dbarts(xb, y, control = control, n.trees = nTrees))

base <- samplers[[1L]]$getLeafPrior()$k.scale / samplers[[1L]]$getK()[1L]
for (s in samplers) s$setLeafPrior(normal(sd = base / sqrt(K)))

# the composed prior on the TOTAL, against a single sampler's
priorSd <- function(samplers) {
  draws <- replicate(200L, {
    total <- 0
    for (s in samplers) {
      s$sampleTreesFromPrior()
      s$sampleLeafParametersFromPrior()
      total <- total + as.numeric(s$getFitsWithoutOffset())
    }
    total
  })
  mean(apply(draws, 1L, sd))
}
single <- dbarts(x, y, control = control, n.trees = nTrees)
c(composed = priorSd(samplers), single = priorSd(list(single)))
```

    ## composed   single 
    ## 1.389901 1.329918

``` r

fits <- rep(list(rep(0, n)), K)
total <- matrix(0, n, nDraws)
for (i in seq_len(nBurn + nDraws)) {
  for (k in seq_len(K)) {
    samplers[[k]]$setResponse(y - Reduce(`+`, fits[-k]))
    samplers[[k]]$run(0L, 1L)
    fits[[k]] <- as.numeric(samplers[[k]]$getFitsWithoutOffset())
  }
  if (i > nBurn) total[, i - nBurn] <- Reduce(`+`, fits)
}
c(composed = cor(rowMeans(total), fTrue),
  single = cor(rowMeans(single$run(nBurn, nDraws)$train), fTrue))
```

    ##  composed    single 
    ## 0.9663320 0.9599416

`setResponse` leaves the response transform where creation put it
(`updateScale = FALSE`, the default), which is what makes a per-sweep
swap coherent: every sweep’s partial residual is read on one scale.
Where the response at creation is a poor guide to that scale,
`$setResponseRange(c(lower, upper))` states it.

This is the case where every forest enters the response with a
multiplier of one.
[`vignette("gibbs_sampler_mixture_model", package = "dbarts")`](https://vdorie.github.io/dbarts/articles/gibbs_sampler_mixture_model.md)
carries the general form, where forest $`f`$ enters through a known
per-observation $`m_{f,i}`$, along with its measured price and what it
costs to reach the same posterior a `forests =` sampler targets.

## 4. A latent predictor shared by two samplers

When the quantity being sampled is a *predictor* rather than a response
– a latent ability, a propensity, an unobserved dose – it moves through
`updatePredictorPerObservationJointly`, which installs each observation
in every sampler or in none. An observation is declined when its new
value would empty a leaf in any tree of any sampler.

Score each proposal *before* installing it, with `predict` while the
trees are held: row $`i`$’s fit depends on row $`i`$’s predictors alone,
so the per-row ratio factorizes. Decide accept or reject per row, then
install only the accepted rows. The returned mask is **part of the
Metropolis accept decision, not a diagnostic**: a row is declined when
it is the only row in a leaf of some tree, so moving it would empty that
leaf. An empty leaf has zero prior, so the decline is the correct
outcome and counts as a rejection. The random-walk proposal is
symmetric, so the ratio needs no proposal correction. Keeping the outer
sampler’s copy equal to what the samplers hold means taking the mask,
not the proposal. Nothing is reverted. Scoring `sB` with its latent
integrated out, as `pnorm(fB)` does below, is exact: the accepted
`theta` reaches `sB`’s next sweep, which draws its probit latents under
it before its trees, so no tree ever fits a latent drawn before the
change.

``` r

set.seed(404L)
nJ <- 80L
thetaTrue <- rnorm(nJ)
d1 <- data.frame(theta = thetaTrue, u = runif(nJ))
d1$y <- 1.5 * thetaTrue + rnorm(nJ, 0, 0.3)
d2 <- data.frame(v = runif(nJ), theta = thetaTrue)
d2$y <- rbinom(nJ, 1L, pnorm(thetaTrue))

control <- recipeControl(44L)
sA <- dbarts(y ~ theta + u, d1, control = control, n.trees = nTrees, power = 0.5)
sB <- dbarts(y ~ v + theta, d2, family = "probit", control = control,
             n.trees = nTrees,
             power = 0.5)
invisible(sA$run(0L, 20L))
invisible(sB$run(0L, 20L))

# per-observation log likelihood of a latent theta, scored with the trees held
# fixed; nothing is installed
logLik <- function(theta) {
  fA <- as.numeric(sA$predict(transform(d1[c("theta", "u")], theta = theta)))
  fB <- as.numeric(sB$predict(transform(d2[c("v", "theta")], theta = theta)))
  dnorm(d1$y, fA, as.numeric(sA$getSigmas()), log = TRUE) +
    ifelse(d2$y == 1, pnorm(fB, log.p = TRUE), pnorm(-fB, log.p = TRUE)) +
    dnorm(theta, 0, 1, log = TRUE)
}

current <- model.frame(sA$data)$theta
proposal <- current + rnorm(nJ, 0, 0.5)
wanted <- log(runif(nJ)) < logLik(proposal) - logLik(current)
# install only the wanted rows; a declined install is a rejection
installed <- wanted
installed[wanted] <- updatePredictorPerObservationJointly(
  list(sA, sB), ifelse(wanted, proposal, current), column = "theta"
)[wanted]
theta <- ifelse(installed, proposal, current)

c(wanted = sum(wanted), accepted = sum(installed), n = nJ)
```

    ##   wanted accepted        n 
    ##       69       68       80

## 5. An outer sampler that owns sigma

`family = gaussian(sigma = fixed(value))` holds the residual variance at
`value` and suppresses the sampler’s own draw, which is exactly what an
outer sampler wants when sigma is drawn elsewhere – from a hierarchical
prior, jointly with another outcome, or from a scale shared across
several samplers. `setSigma` then writes it, and it stays written.

``` r

set.seed(505L)
x <- matrix(runif(n * 3L), n, 3L)
fTrue <- 2 * (x[, 1L] - 0.5) + sin(2 * pi * x[, 2L])
y <- rnorm(n, fTrue, 0.75)

sigma <- 1
control <- recipeControl(55L)
sampler <- dbarts(x, y, control = control, n.trees = nTrees,
                  family = gaussian(sigma = fixed(sigma^2)))

keepSigma <- rep(NA_real_, nDraws)
for (i in seq_len(nBurn + nDraws)) {
  sampler$setSigma(sigma)                   # the sampler will not redraw it
  sampler$run(0L, 1L)
  f <- as.numeric(sampler$getFitsWithoutOffset())
  sigma <- sqrt(sum((y - f)^2) / rchisq(1L, n))
  if (i > nBurn) keepSigma[i - nBurn] <- sigma
}

c(mean = mean(keepSigma), truth = 0.75)
```

    ##      mean     truth 
    ## 0.6818119 0.7500000

The channel exists only where the model has a residual scale to own. A
family that fixes it by definition refuses the write rather than
accepting it and quietly rescaling every leaf posterior:

``` r

probit <- dbarts(x, rbinom(n, 1L, 0.5), family = "probit", control = control, n.trees = nTrees)
probit$setSigma(1)
```

    ## Error:
    ## ! $setSigma: this response family fixes the residual standard deviation by definition; only gaussian and aft samplers carry a sigma to set

## 6. Reading the fit an incremental scheme needs

The last recipe is about a read, not a write. The code driving the
sampler one sweep at a time conditions on $`f(x_i)`$, and
`$getFitsWithoutOffset()` is the method that reports it. `run()$train`
reports the same location with the installed offset folded in. For
probit, ordinal and aft, `$getLatents()` reports a location on that same
offset-inclusive scale, $`z = f(x) + o + e`$. Differencing the last two
is the trap: `getLatents() - run()$train` is the residual $`e`$, which
carries none of the offset’s signal, so an outer block that owns the
offset and regresses it on the offset’s own covariate recovers a
coefficient shrunk toward zero; it regresses
`z - getFitsWithoutOffset()` instead. The precision latents (logistic,
nbinom, Student-t) carry no location and no offset, and
`dbartsWorkingResponse` turns any latent into the offset-free working
response.

``` r

gammaTrue <- 1.5

set.seed(314L)
x <- matrix(runif(n * 3L), n, 3L)
v <- rnorm(n)
fTrue <- 2 * (x[, 1L] - 0.5) + sin(2 * pi * x[, 2L])
y <- rbinom(n, 1L, pnorm(fTrue + gammaTrue * v))

gamma <- 0
control <- recipeControl(20L)
sampler <- dbarts(x, y, offset = gamma * v, family = "probit",
                  control = control, n.trees = nTrees)

keepGamma <- rep(NA_real_, nDraws)
for (i in seq_len(nBurn + nDraws)) {
  offset <- gamma * v
  sampler$setOffset(offset)
  train <- as.numeric(sampler$run(0L, 1L)$train)
  z <- as.numeric(sampler$getLatents())
  f <- as.numeric(sampler$getFitsWithoutOffset())
  # z - f, NOT z - train: the training channel carries the offset already
  vv <- 1 / (sum(v * v) + 1 / 4)
  gamma <- rnorm(1L, vv * sum(v * (z - f)), sqrt(vv))
  if (i > nBurn) keepGamma[i - nBurn] <- gamma
}

c(mean = mean(keepGamma), truth = gammaTrue,
  shortfall = max(abs((z - train) - ((z - f) - offset))))
```

    ##         mean        truth    shortfall 
    ## 1.457299e+00 1.500000e+00 4.440892e-16

After the run, `z` and `f` are a joint draw: `z` is the value the trees
that produced `f` were drawn from. The last column is zero by
construction, which is the point: `z - train` and `z - f` differ by the
installed offset exactly. Substituting `train` for `f` above pulls the
posterior mean of $`\gamma`$ from 1.46 to about 0.28, roughly seventeen
oracle standard errors below the truth, on a run that reports no error
at all.

## 7. A per-draw callback that never returns the array

Every recipe above drives a `dbartsSampler` from R, one sweep at a time.
This one drives
[`bart()`](https://vdorie.github.io/dbarts/reference/bart.md) itself.
`callback` takes a *compiled* function that
[`bart()`](https://vdorie.github.io/dbarts/reference/bart.md) calls at
every kept draw of every chain, on the thread that runs the chain, and
that writes a few numbers of its own for the draw. The fit keeps those
numbers as `fit$callback`, so a summary of each draw is taken as the
draw is made, instead of from the `n` x `S` x `C` array of fitted values
[`bart()`](https://vdorie.github.io/dbarts/reference/bart.md) would
otherwise build only to have the caller reduce it afterward. The code
below needs a C++ compiler and the `RcppXPtrUtils` package, so it does
not run as part of building this vignette;
[`?bart`](https://vdorie.github.io/dbarts/reference/bart.md)’s
`callback` entry documents the contract in full.

The task: the posterior of the sample average of the fit,
$`\bar f = n^{-1} \sum_i f(x_i)`$, over `x`/`y` as in the recipes above,
without holding the training draws at all.

``` r

meanFit <- RcppXPtrUtils::cppXPtr(
  "int meanFit(const dbarts_draw& draw, dbarts_draw_result& result) {
    double sum = 0.0;
    for (std::size_t i = 0; i < draw.numObservations; ++i)
      sum += draw.train[i];
    result.values[0] = sum / static_cast<double>(draw.numObservations);
    return 0;
  }",
  depends = "dbarts",
  includes = "#include <dbarts/dbarts.h>"
)

fit <- bart(x, y, callback = meanFit, n.callback.values = 1L,
            callback.channels = "train")
c(mean = mean(fit$callback), quantile(fit$callback, c(0.025, 0.975)))
```

`cppXPtr()` compiles the function and returns an external pointer to it,
recording the function’s types as text, which
[`bart()`](https://vdorie.github.io/dbarts/reference/bart.md) checks
against the form it calls before it builds anything. `cppXPtr()` reads
the signature from the text, so the code must start with it, written as
above with nothing before it, not even a comment, and with no `*`, no
`noexcept` and no default values. A helper function or an `#include`
line goes in `includes =`: a helper written first would become the
pointer’s function. `draw` holds the draw: its chain and draw numbers,
its sizes, and the arrays `callback.channels` names, here the training
fits alone, an `n` x 1 array on this model. `result.values` points to
this draw’s `n.callback.values` numbers, which `fit$callback` lays out
as `yhat.train` lays out its draws: one row per draw, the chains
stacked.

Three rules make this correct rather than merely running. The function
must not use R at all: no R objects, no allocation through R, no
printing, no errors through R, no random numbers. With more than one
thread it runs on threads other than R’s, where none of those is safe.
Calls for different chains run at once, so anything they share must be
safe to use from several threads; each call’s `result.values` is its
own, so this callback shares nothing. And the return value is a stop
switch: 0 continues, while a negative value, or a C++ exception that
escapes, stops every chain and makes
[`bart()`](https://vdorie.github.io/dbarts/reference/bart.md) raise an
error naming the chain and the draw. A function that crashes takes the R
session with it, with nothing to `tryCatch`.

Supplying `callback` defaults `keepFits` to `FALSE`, so this fit returns
no `yhat.train` at all: `fit$callback` is its only per-draw record of
the fit. Passing `keepFits = TRUE` alongside `callback` keeps the array
too, at the memory cost the callback exists to avoid. A pointer from
`cppXPtr()` is valid only in the session that made it, so make it in the
session that fits. A package that builds its own callbacks makes the
pointer with `dbarts_makeFitCallbackPointer()` from `dbarts/dbarts.h`
instead, which can also hand the function a context of its own.

## Where to look next

`?dbarts-embedding` collects the channels, the reads and the rules the
recipes above apply.
[`?dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
documents each method, including which quantity each reporting method
returns;
[`?dbartsAugmentation`](https://vdorie.github.io/dbarts/reference/dbartsAugmentation.md)
documents the two augmentation helpers;
[`?dbartsValidateComposition`](https://vdorie.github.io/dbarts/reference/dbartsValidateComposition.md)
documents the calibration check; and
[`?bart`](https://vdorie.github.io/dbarts/reference/bart.md)’s
`callback` and `keepFits` entries document recipe 7’s contract,
including the crash and lost-fitted-value warnings the recipe states in
prose.
