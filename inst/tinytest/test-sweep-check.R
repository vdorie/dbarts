# A sweep that leaves a chain's fitted values, sigma, fitted variances or the
# statistic k is drawn from not finite stops the fit with a classed error that
# names the chain, the sweep and the quantity, raised with the call the user
# made. The natural routes reach it through huge offsets; the test hook places
# a report at a chosen chain and sweep, once.

armSweepCheck <- function(quantity, chain = 1L, sweep = 1, grow = FALSE) {
  invisible(.Call(
    dbarts:::C_dbarts_bartcore_setSweepCheckHook,
    quantity,
    chain,
    sweep,
    grow
  ))
}
caughtBy <- function(call) {
  tryCatch(
    {
      eval(call, parent.frame())
      NULL
    },
    error = identity
  )
}
# "" for a fit that runs to the end, so its expectation fails and not the file
messageOf <- function(call) c(caughtBy(call)$message, "")[1L]

set.seed(20261213L)
n <- 60L
x <- matrix(runif(n * 3L), n, 3L)
colnames(x) <- c("x1", "x2", "x3")
y <- x[, 1L] + 0.5 * sin(4 * x[, 2L]) + rnorm(n, 0, 0.3)
yBinary <- rbinom(n, 1L, 0.5)
d <- data.frame(x, y = y, yBinary = yBinary, z = rbinom(n, 1L, 0.5))
d$yOrdinal <- factor(sample(1:3, n, TRUE), ordered = TRUE)
d$yCategory <- factor(sample(c("a", "b", "c"), n, TRUE))
d$yCount <- rpois(n, 3)
yTimes <- cbind(exp(y), rbinom(n, 1L, 0.7))

# the natural routes: each stops with its quantity's message, the class, the
# fields and the bart() call as written
natural <- list(
  "fitted values" = quote(bart(
    x,
    yBinary,
    family = "probit",
    offset = rep(1.7e308, n),
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    verbose = FALSE
  )),
  "sigma" = quote(bart(
    y ~ x1 + x2,
    d,
    offset = rep(1e300, n),
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    verbose = FALSE
  ))
)
# leaf values that are finite but whose squares, summed for k's draw,
# overflow: offsets just past the square root of the largest double and far
# past it. Each case stops on every seed. A probit latent at a row whose
# response is 0 lies below 0, so the first sweep's leaves take about the
# offset. A logistic latent at such log-odds carries little weight: under k's
# default prior its leaves grow only as k shrinks, so when the fit stops
# depends on the seed; a very small scale in k's prior gives them that size by
# the second sweep. At an offset of 1e154 either family's fit may run on.
for (offset in c(1e155, 1e300)) {
  for (family in c("probit", "logistic")) {
    call <- bquote(bart(
      x,
      yBinary,
      family = .(family),
      offset = rep(.(offset), n),
      n.trees = 5L,
      n.samples = 20L,
      n.burn = 20L,
      n.chains = 1L,
      verbose = FALSE
    ))
    if (family == "logistic") {
      call$k <- quote(chi(1.5, 1e-160))
    }
    natural[[paste("leaf values", family, offset)]] <- call
  }
}
for (name in names(natural)) {
  call <- natural[[name]]
  caught <- caughtBy(call)
  quantity <- sub(" (probit|logistic).*$", "", name)
  expect_inherits(caught, "dbartsNonFiniteSweepError", info = name)
  if (!inherits(caught, "dbartsNonFiniteSweepError")) {
    next
  }
  expect_identical(conditionCall(caught), call, info = name)
  expect_identical(caught$quantity, quantity, info = name)
  expect_identical(caught$chain, 1L, info = name)
  expect_false(caught$grow, info = name)
  expect_true(
    startsWith(conditionMessage(caught), "the fit stopped at chain 1, sweep "),
    info = name
  )
}
expect_true(grepl(
  paste0(
    "sigma is no longer finite (k = 2, fixed). A very large response or ",
    "offset can cause this. So can a very small k."
  ),
  messageOf(natural[["sigma"]]),
  fixed = TRUE
))
expect_true(grepl(
  "k cannot be drawn, because the leaf values are too large or are not ",
  messageOf(natural[["leaf values probit 1e+300"]]),
  fixed = TRUE
))
expect_true(endsWith(
  messageOf(natural[["leaf values probit 1e+300"]]),
  "So can a very small scale in k's prior. There can be other causes."
))

# the variance surface, whose fitted values fail first, and a grow sweep
caught <- caughtBy(quote(bart(
  y ~ x1 + x2,
  d,
  variance = TRUE,
  offset = rep(1e300, n),
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  verbose = FALSE
)))
expect_inherits(caught, "dbartsNonFiniteSweepError")
growCall <- quote(bart(
  x,
  yBinary,
  family = "probit",
  offset = rep(1.7e308, n),
  n.grow.sweeps = 2L,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  verbose = FALSE
))
caught <- caughtBy(growCall)
expect_identical(conditionCall(caught), growCall)
expect_true(caught$grow)
expect_identical(caught$sweep, 1)
expect_true(startsWith(
  conditionMessage(caught),
  "the fit stopped at chain 1, grow sweep 1: the fitted values"
))

# fits whose values stay finite run to the end
runs <- list(
  quote(bart(
    x,
    yBinary,
    family = "probit",
    offset = rep(1e150, n),
    n.trees = 5L,
    n.samples = 20L,
    n.burn = 20L,
    n.chains = 1L,
    verbose = FALSE
  )),
  quote(bart(
    x,
    y,
    k = 1e-300,
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    verbose = FALSE
  )),
  quote(bart(
    x,
    y,
    k = chi(1.5, 1e-160),
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    verbose = FALSE
  )),
  quote(bart(
    x,
    y * 1e300,
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    verbose = FALSE
  )),
  quote(bart(
    yOrdinal ~ x1 + x2,
    d,
    family = "ordinal",
    offset = rep(1e300, n),
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    verbose = FALSE
  ))
)
for (call in runs) {
  expect_null(caughtBy(call), info = deparse1(call))
}

# values that overflow only as a draw reports them: fits near the largest
# double plus an offset of 1e308 on alternate rows, whose forests' totals stay
# finite, stop, within the burn-in, which stores nothing; a variance surface
# stops once the response's scale squared overflows, from a response scaled by
# about 1e155
set.seed(2L)
yHuge <- 1.7e308 * runif(n, 0.9, 1)
offsetCall <- quote(bart(
  x,
  yHuge,
  offset = rep(c(1e308, 0), length.out = n),
  n.trees = 75L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  verbose = FALSE
))
caught <- caughtBy(offsetCall)
expect_inherits(caught, "dbartsNonFiniteSweepError")
expect_identical(caught$call, offsetCall)
expect_identical(caught$quantity, "fitted values")
sampler <- dbarts(
  x,
  yHuge,
  offset = rep(c(1e308, 0), length.out = n),
  n.trees = 75L,
  control = dbartsControl(n.chains = 1L, n.threads = 1L, updateState = FALSE)
)
caught <- tryCatch(sampler$run(5L, 5L), error = identity)
expect_inherits(caught, "dbartsNonFiniteSweepError")
expect_true(caught$sweep <= 5)
varianceCall <- quote(bart(
  x,
  y * 1e160,
  variance = TRUE,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  verbose = FALSE
))
caught <- caughtBy(varianceCall)
expect_inherits(caught, "dbartsNonFiniteSweepError")
expect_identical(caught$quantity, "fitted variances")
expect_true(startsWith(
  format(caught$message),
  "the fit stopped at chain 1, sweep 1: the fitted variances are no longer"
))
expect_null(caughtBy(quote(bart(
  x,
  y * 1e150,
  variance = TRUE,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  verbose = FALSE
))))
rm(yHuge, offsetCall, varianceCall, sampler)

# through the hook, each family and leaf type: the report it places, at chain
# 1 and sweep 3, under a k that is drawn
fits <- list(
  gaussian = quote(bart(y ~ x1 + x2, d, k = chi(1.5, 2))),
  probit = quote(bart(yBinary ~ x1 + x2, d, family = "probit")),
  logistic = quote(bart(yBinary ~ x1 + x2, d, family = "logistic")),
  aft = quote(bart(x, yTimes, family = "aft", k = chi(1.5, 2))),
  ordinal = quote(bart(yOrdinal ~ x1 + x2, d, family = "ordinal")),
  nbinom = quote(bart(yCount ~ x1 + x2, d, family = "nbinom")),
  multinomial = quote(bart(yCategory ~ x1 + x2, d, family = "multinomial")),
  bcf = quote(bart(y ~ x1 + forest(x1 + x2, basis = ~z), d)),
  variance = quote(bart(y ~ x1 + x2, d, variance = TRUE, k = chi(1.5, 2))),
  monotone = quote(bart(y ~ x1 + x2, d, monotone = c(x1 = 1))),
  linear = quote(bart(
    y ~ x1 + x2,
    d,
    leaf.prior = linear(columns = "x1", k = chi(1.5, 2))
  )),
  gp = quote(bart(y ~ x1 + x2, d, leaf.prior = gp("x1", k = chi(1.5, 2))))
)
quantities <- list(
  gaussian = c("fitted values", "sigma", "leaf values"),
  aft = c("fitted values", "sigma", "leaf values"),
  variance = c("fitted values", "fitted variances", "leaf values"),
  monotone = "fitted values",
  probit = c("fitted values", "leaf values"),
  logistic = c("fitted values", "leaf values"),
  linear = c("fitted values", "leaf values", "linear leaves"),
  gp = c("fitted values", "leaf values")
)
small <- list(
  n.trees = 5L,
  n.samples = 3L,
  n.burn = 2L,
  n.chains = 1L,
  verbose = FALSE
)
for (name in names(fits)) {
  call <- as.call(c(as.list(fits[[name]]), small))
  armed <- quantities[[name]]
  if (is.null(armed)) {
    armed <- "fitted values"
  }
  for (quantity in armed) {
    info <- paste(name, quantity)
    armSweepCheck(quantity, 1L, 3)
    caught <- caughtBy(call)
    armSweepCheck(NULL)
    expect_inherits(caught, "dbartsNonFiniteSweepError", info = info)
    expect_identical(caught$quantity, quantity, info = info)
    expect_identical(caught$sweep, 3, info = info)
    expect_identical(conditionCall(caught), call, info = info)
    expect_true(
      startsWith(
        conditionMessage(caught),
        "the fit stopped at chain 1, sweep 3"
      ),
      info = info
    )
  }
}

# chain 2 of two, on two threads
twoChains <- quote(bart(
  y ~ x1 + x2,
  d,
  n.trees = 5L,
  n.samples = 20L,
  n.burn = 5L,
  n.chains = 2L,
  n.threads = 2L,
  verbose = FALSE
))
armSweepCheck("sigma", 2L, 7)
caught <- caughtBy(twoChains)
armSweepCheck(NULL)
expect_identical(caught$chain, 2L)
expect_true(startsWith(
  conditionMessage(caught),
  "the fit stopped at chain 2, sweep 7: sigma is no longer finite"
))

# the check comes before a sweep's draw is shown: with five burn-in sweeps, a
# report at sweep 8 leaves the callback two kept draws
counter <- .Call(dbarts:::C_dbarts_testFitCallback, "count")
armSweepCheck("fitted values", 1L, 8)
caught <- caughtBy(quote(bart(
  y ~ x1 + x2,
  d,
  n.trees = 5L,
  n.samples = 10L,
  n.burn = 5L,
  n.chains = 1L,
  verbose = FALSE,
  callback = counter,
  n.callback.values = 1L
)))
armSweepCheck(NULL)
expect_inherits(caught, "dbartsNonFiniteSweepError")
expect_identical(attr(counter, "count"), 2)
expect_true(grepl("chain 1, sweep 8:", conditionMessage(caught)))

# a sampler's own run() and growFromRoot() show their calls; xbart and rbart_vi
# show theirs; none shows the internal run function
sampler <- dbarts(
  y ~ x1 + x2,
  d,
  n.trees = 5L,
  control = dbartsControl(n.chains = 1L, n.threads = 1L, updateState = FALSE)
)
armSweepCheck("fitted values", 1L, 2)
caught <- tryCatch(sampler$run(0L, 4L), error = identity)
armSweepCheck(NULL)
expect_identical(conditionCall(caught), quote(sampler$run(0L, 4L)))
expect_identical(caught$sweep, 2)
# the sampler holds what its last sweep drew and runs on
after <- sampler$run(0L, 2L)
expect_true(all(is.finite(after$sigma)))
sampler$storeState()
expect_true(is.list(sampler$state))

armSweepCheck("fitted values", 1L, 2, grow = TRUE)
caught <- tryCatch(sampler$growFromRoot(3L), error = identity)
armSweepCheck(NULL)
expect_identical(conditionCall(caught), quote(sampler$growFromRoot(3L)))
expect_true(caught$grow)

xbartCall <- quote(xbart(
  y ~ x1 + x2,
  d,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = c(5L, 5L),
  n.reps = 1L,
  n.threads = 1L,
  k = 2
))
armSweepCheck("fitted values", 1L, 3)
caught <- caughtBy(xbartCall)
armSweepCheck(NULL)
expect_inherits(caught, "dbartsNonFiniteSweepError")
expect_identical(conditionCall(caught), xbartCall)

# the port's deprecation warning is pinned in test-rbart-port.R
onceState <- dbarts:::onceWarnState
onceState[["tombstone.rbart_vi"]] <- TRUE
rm(onceState)
group <- rep(1:5, length.out = n)
rbartCall <- quote(rbart_vi(
  y ~ x1 + x2,
  d,
  group.by = group,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
))
armSweepCheck("fitted values", 1L, 3)
caught <- caughtBy(rbartCall)
armSweepCheck(NULL)
expect_inherits(caught, "dbartsNonFiniteSweepError")
expect_identical(conditionCall(caught), rbartCall)

# each chain is a one-chain fit: a later chain's stop names its own number, in
# the message and the condition, on the serial path (the hook armed as the
# second of three chains starts) and for a condition handed back by a worker
started <- new.env()
started$n <- 0L
trace(
  "rbart_vi_fit",
  bquote({
    counter <- .(started)
    counter$n <- counter$n + 1L
    if (counter$n == 2L) {
      .Call(C_dbarts_bartcore_setSweepCheckHook, "sigma", 1L, 3, FALSE)
    }
  }),
  where = asNamespace("dbarts"),
  print = FALSE
)
rbartCalls <- quote(rbart_vi(
  y ~ x1 + x2,
  d,
  group.by = group,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 3L,
  n.threads = 1L,
  verbose = FALSE
))
caught <- caughtBy(rbartCalls)
untrace("rbart_vi_fit", where = asNamespace("dbarts"))
armSweepCheck(NULL)
expect_inherits(caught, "dbartsNonFiniteSweepError")
expect_identical(caught$chain, 2L)
expect_true(startsWith(
  conditionMessage(caught),
  "the fit stopped at chain 2, sweep 3: sigma is no longer finite"
))
expect_identical(conditionCall(caught), rbartCalls)
handedBack <- dbarts:::rbartViNameChain(
  structure(
    class = c("dbartsNonFiniteSweepError", "error", "condition"),
    list(message = "the fit stopped at chain 1, sweep 3: x", chain = 1L)
  ),
  3L
)
expect_identical(handedBack$chain, 3L)
expect_identical(handedBack$message, "the fit stopped at chain 3, sweep 3: x")
other <- simpleError("chain 1, other")
expect_identical(dbarts:::rbartViNameChain(other, 3L), other)

# bartBT, pdbart and pd2bart show their own calls, not the fit inside them
wrappers <- list(
  quote(bartBT(x, y, ntree = 5L, ndpost = 5L, nskip = 5L, verbose = FALSE)),
  quote(pdbart(
    x,
    y,
    xind = 1L,
    pl = FALSE,
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    verbose = FALSE
  )),
  quote(pd2bart(
    x,
    y,
    xind = 1:2,
    pl = FALSE,
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    verbose = FALSE
  ))
)
for (call in wrappers) {
  info <- as.character(call[[1L]])
  armSweepCheck("fitted values", 1L, 3)
  caught <- caughtBy(call)
  armSweepCheck(NULL)
  expect_inherits(caught, "dbartsNonFiniteSweepError", info = info)
  expect_identical(conditionCall(caught), call, info = info)
}

armSweepCheck(NULL)
rm(sampler, after, caught, counter, wrappers, call, info)

# ---- a k that grew without bound warns once per sampler ----

improper <- dbartsPriors$normal(dbartsPriors$chi(1.5, Inf))
proper <- dbartsPriors$normal(dbartsPriors$chi(1.5, 2))
countDivergence <- function(expr) {
  seen <- list()
  value <- withCallingHandlers(
    expr,
    dbartsKDivergenceWarning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  list(
    value = value,
    warnings = seen,
    messages = vapply(seen, conditionMessage, ""),
    chains = lapply(seen, function(w) w$report$chains)
  )
}
flatControl <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  updateState = FALSE,
  n.samples = 2L
)
# a sampler whose chain 2 holds k = Inf, under the k prior given
infiniteInChain2 <- function(prior) {
  sampler <- dbarts(
    y ~ x1 + x2,
    d,
    n.trees = 5L,
    leaf.prior = prior,
    control = flatControl
  )
  invisible(sampler$run(0L, 1L))
  sampler$storeState()
  state <- sampler$state
  state[[2L]]$forests[[1L]]$k <- Inf
  expect_true(sampler$setState(state))
  sampler
}

sampler <- infiniteInChain2(improper)
runs <- countDivergence({
  sampler$run(0L, 2L)
  sampler$run(0L, 2L)
  sampler$run(0L, 2L)
})
expect_true(all(vapply(
  runs$warnings,
  inherits,
  TRUE,
  "dbartsKDivergenceWarning"
)))
expect_identical(
  runs$messages,
  paste0(
    "k grew without bound in chain 2, so its trees add nothing to the fit. ",
    "k's prior, chi(1.5, Inf), is improper; give it a finite scale, such as ",
    "chi(1.5, 2)."
  )
)
expect_identical(runs$chains, list(2L))
# a burn-in-only run, which keeps no draw, warns as well
burnOnly <- countDivergence(infiniteInChain2(improper)$run(2L, 0L))
expect_identical(burnOnly$chains, list(2L))

# a run under another k prior re-arms it; a prior equal to the one in force
# does not
sampler$setLeafPrior(proper)
again <- countDivergence({
  sampler$run(0L, 1L)
  sampler$setLeafPrior(improper)
  sampler$storeState()
  state <- sampler$state
  state[[1L]]$forests[[1L]]$k <- Inf
  state[[2L]]$forests[[1L]]$k <- Inf
  sampler$setState(state)
  sampler$run(0L, 2L)
  sampler$setLeafPrior(improper)
  sampler$run(0L, 2L)
})
expect_identical(
  startsWith(
    again$messages,
    "k grew without bound, so the trees add nothing to the fit."
  ),
  TRUE
)

# no warning under a finite scale from the same state or under a fixed k = Inf
# (a monotone forest takes no k prior to draw from)
for (prior in list(proper, dbartsPriors$normal(Inf))) {
  quiet <- countDivergence(infiniteInChain2(prior)$run(0L, 3L))
  expect_identical(length(quiet$warnings), 0L)
}
# bart() from a donor holding k = Inf warns once across its burn-in and kept
# runs
donor <- infiniteInChain2(improper)
fit <- countDivergence(bart(
  y ~ x1 + x2,
  d,
  k = chi(1.5, Inf),
  warm.start = donor,
  n.trees = 5L,
  n.chains = 2L,
  n.threads = 1L,
  n.burn = 3L,
  n.samples = 3L,
  verbose = FALSE
))
expect_identical(fit$chains, list(2L))

# three chains of four name each, in one sentence
fourChains <- dbarts(
  y ~ x1 + x2,
  d,
  n.trees = 5L,
  leaf.prior = improper,
  control = dbartsControl(
    n.chains = 4L,
    n.threads = 1L,
    updateState = FALSE,
    n.samples = 2L
  )
)
invisible(fourChains$run(0L, 1L))
fourChains$storeState()
state <- fourChains$state
for (chain in 1:3) {
  state[[chain]]$forests[[1L]]$k <- Inf
}
expect_true(fourChains$setState(state))
three <- countDivergence(fourChains$run(0L, 2L))
expect_identical(
  three$messages,
  paste0(
    "k grew without bound in chains 1, 2 and 3, so their trees add nothing ",
    "to the fit. k's prior, chi(1.5, Inf), is improper; give it a finite ",
    "scale, such as chi(1.5, 2)."
  )
)
expect_identical(three$chains, list(1:3))

# a negative binomial fit, whose kept draws run one at a time, and xbart
# warn once each; one tree and no signal take k to infinity
set.seed(3L)
counts <- data.frame(y = rpois(n, 3), x1 = runif(n))
nbinomFit <- countDivergence(bart(
  y ~ x1,
  counts,
  family = "nbinom",
  k = chi(1.5, Inf),
  n.trees = 1L,
  n.samples = 1500L,
  n.burn = 1500L,
  n.chains = 1L,
  verbose = FALSE
))
expect_identical(length(nbinomFit$warnings), 1L)
set.seed(3L)
noise <- data.frame(y = rnorm(n), x1 = runif(n))
xbartFit <- countDivergence(xbart(
  y ~ x1,
  noise,
  k = list(dbartsPriors$chi(1.5, Inf)),
  n.trees = 1L,
  n.samples = 1500L,
  n.burn = c(1500L, 1500L),
  n.reps = 1L,
  n.test = 2L,
  n.threads = 1L,
  verbose = FALSE
))
expect_identical(length(xbartFit$warnings), 1L)

# rbart_vi with one tree and no signal under an improper k prior: k grows
# until every leaf is 0, and the fit, a run of one draw at each of its steps,
# warns once
set.seed(3L)
noise <- data.frame(y = rnorm(n), x1 = runif(n))
rbartFit <- countDivergence(rbart_vi(
  y ~ x1,
  noise,
  group.by = group,
  k = dbartsPriors$chi(1.5, Inf),
  n.trees = 1L,
  n.samples = 1500L,
  n.burn = 1500L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
))
expect_identical(length(rbartFit$warnings), 1L)

rm(
  sampler,
  runs,
  burnOnly,
  again,
  quiet,
  donor,
  fit,
  fourChains,
  state,
  chain,
  three,
  counts,
  nbinomFit,
  xbartFit,
  rbartFit,
  noise
)
