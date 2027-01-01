# A run's draws reach a fit without a second copy: the bridge writes each value's
# draws side by side, in the shape and under the names a fit stores them, as
# the sampler makes them. This file pins that those arrays are the ones $run
# returns, turned, and that a fit's channel is held once, and the same of a
# fit's predictions beside $predict's. The turning stays in R for rbart_vi, and
# there it is pinned to what it always returned, at one extra array rather than
# two. The set-up's copies are pinned here too.
#
# The old expressions are re-declared here rather than compared against
# recorded draws, which would hold only on the build and instruction set they
# were recorded on while packaging is value-neutral on any build.

# The packaging pair exactly as it stood before the copies came out.
oldConvert <- function(samples, n.chains, combineChains) {
  d <- dim(samples)
  if (is.null(d)) {
    samples
  } else if (!combineChains) {
    if (length(d) == 2L) t(samples) else aperm(samples, c(3L, 2L, 1L))
  } else if (length(d) == 2L) {
    if (n.chains <= 1L) t(samples) else as.vector(samples)
  } else {
    res <- t(matrix(samples, d[1L], prod(d[-1L])))
    if (!is.null(dimnames(samples))) {
      colnames(res) <- dimnames(samples)[[1L]]
    }
    res
  }
}
oldChannelMeans <- function(samples) {
  apply(samples, length(dim(samples)), mean)
}
# channelMeans() sums once, where mean() corrects its sum by a second pass, so
# the two may differ in the last digits
expect_means <- function(current, target) {
  expect_equal(current, target, tolerance = 1e-13)
}

# One prediction channel in the engine's own layout, through both settings of
# combineChains: the returned array must be what the old pair produced, and
# the posterior mean taken from it equal but for rounding.
checkChannel <- function(raw, n.chains) {
  for (combine in c(TRUE, FALSE)) {
    old <- oldConvert(raw, n.chains, combine)
    new <- dbarts:::convertSamplesFromDbartsToBart(raw, n.chains, combine)
    expect_identical(new, old)
    expect_means(dbarts:::channelMeans(new), oldChannelMeans(old))
  }
}

# the shapes packaging feeds it: one chain (2-D) and several (3-D), and a
# channel carrying names on its parameter margin, which only the combined
# branch threads through
set.seed(17L)
checkChannel(array(rnorm(7L * 5L), c(7L, 5L)), 1L)
checkChannel(array(rnorm(7L * 5L * 3L), c(7L, 5L, 3L)), 3L)
named <- array(rnorm(7L * 5L * 3L), c(7L, 5L, 3L))
dimnames(named) <- list(paste0("obs", seq_len(7L)), NULL, NULL)
checkChannel(named, 3L)

# and the same two expressions on real run channels, gaussian and binary,
# at the chain counts the front door reaches
set.seed(31L)
n <- 100L
p <- 4L
x <- matrix(rnorm(n * p), n, p)
x.test <- matrix(rnorm(20L * p), 20L, p)
y <- 2 * x[, 1L] - x[, 2L] + x[, 3L] * x[, 4L] + rnorm(n)
z <- as.integer(y > 0)

for (case in list(
  list(response = y, n.chains = 2L),
  list(response = z, n.chains = 3L)
)) {
  control <- dbarts::dbartsControl(
    n.samples = 12L,
    n.burn = 5L,
    n.chains = case$n.chains,
    n.threads = 1L,
    verbose = FALSE,
    updateState = FALSE
  )
  sampler <- dbarts::dbarts(
    response ~ x,
    data.frame(response = case$response, x = I(x)),
    test = data.frame(x = I(x.test)),
    control = control,
    n.trees = 10L
  )
  sampler$sampleTreesFromPrior(updateState = FALSE)
  samples <- sampler$run(5L, 12L)
  checkChannel(samples$train, case$n.chains)
  checkChannel(samples$test, case$n.chains)
}

# --- a run in a fit's layout ---
# Two samplers alike but for the layout: every channel of the one is the
# other's turned, whatever the chains, the draws (a chain writes out up to 16
# at a time, and fewer on a short run) and the setting of combineChains, and
# named by the data.
frame <- data.frame(
  y = y,
  x,
  z = rep(0:1, length.out = n),
  row.names = paste0("row", seq_len(n))
)
frame.test <- frame[seq_len(3L), ]
layoutSampler <- function(formula, n.chains, ...) {
  dbarts::dbarts(
    formula,
    frame,
    control = dbarts::dbartsControl(
      n.chains = n.chains,
      n.threads = min(n.chains, 2L),
      verbose = FALSE,
      updateState = FALSE
    ),
    n.trees = 5L,
    seed = 12L,
    ...
  )
}
turned <- function(channel, n.chains, combineChains) {
  dims <- if (is.null(dim(channel))) length(channel) else dim(channel)
  if (n.chains == 1L) {
    dims <- c(dims, 1L)
  }
  chains <- length(dims)
  draws <- chains - 1L
  values <- seq_len(draws - 1L)
  lead <- if (combineChains) c(draws, chains) else c(chains, draws)
  result <- aperm(array(channel, dims), c(lead, values))
  kept <- if (combineChains) {
    prod(dims[lead])
  } else if (n.chains == 1L && length(values) < 2L) {
    # one chain has a margin of its own only where the values have two
    dims[draws]
  } else {
    dims[lead]
  }
  if (length(kept) + length(values) == 1L) {
    as.vector(result)
  } else {
    array(result, c(kept, dims[values]))
  }
}
cases <- list(
  plain = list(formula = y ~ X1 + X2, test = frame.test),
  scales = list(formula = y ~ X1 + X2, test = frame.test, variance = ~X2),
  forests = list(formula = y ~ forest(X1 + X2) + forest(X2 + X3, basis = z))
)
for (case in cases) {
  for (n.chains in c(1L, 3L)) {
    for (n.draws in c(1L, 9L, 150L)) {
      raw <- do.call(layoutSampler, c(case, n.chains = n.chains))$run(
        2L,
        n.draws
      )
      for (combineChains in c(TRUE, FALSE)) {
        sampler <- do.call(layoutSampler, c(case, n.chains = n.chains))
        layout <- dbarts:::fitLayout(sampler, combineChains)
        fit <- dbarts:::bartcoreSamplerRun(sampler, 2L, n.draws, NULL, layout)
        renamed <- c(variance = "s.train", varianceTest = "s.test")
        expected <- names(raw)
        expected[expected %in% names(renamed)] <-
          renamed[expected[expected %in% names(renamed)]]
        expect_identical(names(fit), expected)
        for (i in seq_along(raw)) {
          channel <- raw[[i]]
          if (is.null(channel)) {
            expect_null(fit[[i]])
            next
          }
          if (names(raw)[i] %in% names(renamed)) {
            channel <- sqrt(channel)
          } else if (names(raw)[i] == "forestFits") {
            channel <- channel * sampler$getLeafPrior(1L)$response.scale
          }
          expect_identical(
            unname(fit[[i]]),
            turned(channel, n.chains, combineChains)
          )
        }
        last <- function(channel, from = 0L) {
          dimnames(channel)[[length(dim(channel)) - from]]
        }
        several <- as.integer(length(dim(raw$varcount)) - (n.chains > 1L) > 2L)
        expect_identical(last(fit$train), rownames(frame))
        expect_identical(
          last(fit$varcount, several),
          colnames(dbarts:::dataPredictors(sampler$data))
        )
        if (several == 1L) {
          expect_identical(last(fit$varcount), c("forest1", "z"))
          expect_identical(last(fit$forestFits), c("forest1", "z"))
          expect_identical(last(fit$forestFits, 1L), rownames(frame))
        } else {
          expect_identical(last(fit$test), rownames(frame.test))
        }
      }
    }
  }
}

# A run stopped part way, by an interrupt or by an error on one chain, raises
# what stopped it, its partly written arrays dropped, and the sampler runs on.
stoppedSampler <- layoutSampler(y ~ X1 + X2, 2L, test = frame.test)
stoppedLayout <- dbarts:::fitLayout(stoppedSampler, TRUE)
interruptAfter <- function(polls) {
  invisible(.Call(
    dbarts:::C_dbarts_bartcore_setMonotoneCountHooks,
    NA_real_,
    FALSE,
    polls
  ))
}
interruptAfter(2L)
stopped <- tryCatch(
  dbarts:::bartcoreSamplerRun(
    stoppedSampler,
    0L,
    100000L,
    layout = stoppedLayout
  ),
  interrupt = function(condition) "interrupted",
  finally = interruptAfter(0L)
)
expect_identical(stopped, "interrupted")
expect_error(
  dbarts:::bartcoreSamplerRun(
    stoppedSampler,
    0L,
    20L,
    list(
      pointer = .Call(dbarts:::C_dbarts_testFitCallback, "negative"),
      count = 1L,
      channels = "train"
    ),
    stoppedLayout
  ),
  "the compiled callback returned -1 at chain"
)
after <- dbarts:::bartcoreSamplerRun(
  stoppedSampler,
  0L,
  20L,
  layout = stoppedLayout
)
expect_identical(dim(after$train), c(40L, n))
expect_false(anyNA(after$train))

# More merged draws than one margin counts, 2^31 of them here, are refused before
# anything is allocated.
expect_error(
  dbarts:::bartcoreSamplerRun(
    stoppedSampler,
    0L,
    1073741824L,
    layout = stoppedLayout
  ),
  "too many draws to merge the chains; use 'combineChains = FALSE'",
  fixed = TRUE
)

# --- what each kind of fit stores ---
fitOf <- function(FUN, ...) {
  suppressWarnings(suppressMessages(FUN(
    ...,
    n.trees = 5L,
    n.burn = 2L,
    n.samples = 5L,
    n.threads = 1L,
    verbose = FALSE
  )))
}
frame$category <- ordered(rep_len(c("a", "b", "c"), n))
frame$count <- rep_len(0:4, n)

# one ordinal chain has a margin of its own where the chains are not combined,
# and the counts of splits are integers in every fit
for (combineChains in c(TRUE, FALSE)) {
  fit <- fitOf(
    dbarts::bart,
    category ~ X1 + X2,
    frame,
    family = "ordinal",
    n.chains = 1L,
    combineChains = combineChains
  )
  expect_identical(
    dim(fit$yhat.train),
    c(if (!combineChains) 1L, 5L, n, 3L)
  )
  expect_identical(typeof(fit$varcount), "integer")
}
fit <- fitOf(
  dbarts::bart,
  count ~ X1 + X2,
  frame,
  family = "nbinom",
  n.chains = 2L
)
expect_identical(typeof(fit$varcount), "integer")

# a variance forest's test draws have the test rows' names
fit <- fitOf(
  dbarts::rbart_vi,
  y ~ X1 + X2,
  frame,
  group.by = rep_len(1:4, n),
  n.chains = 2L
)
expect_identical(typeof(fit$varcount), "integer")
fit <- fitOf(
  dbarts::bart,
  y ~ X1 + X2,
  frame,
  test = frame.test,
  variance = ~X2,
  n.chains = 1L
)
expect_identical(colnames(fit$s.test), rownames(frame.test))

# --- a fit's predictions ---
# predict() returns the draws $predict does, turned and on the scale asked for:
# a probability of a binary fit, a standard deviation of a variance forest, and
# a forest's own fits on the response's scale.
frame$binary <- as.integer(frame$y > 0)
frame$kind <- factor(frame$category, ordered = FALSE)
turnedDraws <- function(draws, n.chains, combineChains) {
  dims <- dim(draws)
  if (n.chains == 1L) {
    dims <- c(dims, 1L)
  }
  chains <- length(dims)
  values <- seq_len(chains - 2L)
  lead <- if (combineChains) c(chains - 1L, chains) else c(chains, chains - 1L)
  array(
    aperm(array(draws, dims), c(lead, values)),
    c(if (combineChains) prod(dims[lead]) else dims[lead], dims[values])
  )
}
linear <- dbarts::dbartsPriors$linear(c("X1", "X2"))
predictions <- list(
  list(args = list(y ~ X1 + X2), type = "bart", scale = identity),
  list(
    args = list(y ~ X1 + X2 + X3, leaf.prior = linear),
    type = "ev",
    scale = identity
  ),
  list(
    args = list(binary ~ X1 + X2, family = "probit"),
    type = "ev",
    scale = pnorm
  ),
  list(
    args = list(binary ~ X1 + X2, family = "logistic"),
    type = "ev",
    scale = plogis
  ),
  list(
    args = list(kind ~ X1 + X2, family = "multinomial"),
    type = "ev",
    scale = identity
  ),
  list(args = list(y ~ X1 + X2, variance = ~X2), type = "ev", scale = identity),
  list(
    args = list(y ~ forest(X1 + X2) + forest(X2 + X3, basis = z)),
    type = "forest"
  )
)
for (case in predictions) {
  for (n.chains in c(1L, 3L)) {
    fit <- suppressMessages(do.call(
      dbarts::bart,
      c(
        case$args,
        list(
          data = frame,
          n.chains = n.chains,
          n.trees = 5L,
          n.burn = 2L,
          n.samples = 20L,
          n.threads = 1L,
          keepTrees = TRUE,
          verbose = FALSE
        )
      )
    ))
    if (case$type == "forest") {
      unit <- fit$fit$getLeafPrior(1L)$response.scale
      raw <- fit$fit$predictForests(frame.test) * unit
    } else {
      raw <- fit$fit$predict(frame.test)
      s <- if (is.list(raw)) sqrt(raw$variance)
      raw <- case$scale(if (is.list(raw)) raw$mean else raw)
    }
    for (combineChains in c(TRUE, FALSE)) {
      result <- predict(
        fit,
        frame.test,
        type = case$type,
        combineChains = combineChains
      )
      rowMargin <- length(dim(result)) -
        (length(dim(raw)) - (n.chains > 1L)) +
        2L
      expect_identical(dimnames(result)[[rowMargin]], rownames(frame.test))
      expect_identical(
        array(result, dim(result)),
        turnedDraws(raw, n.chains, combineChains)
      )
      if (!is.null(attr(result, "s"))) {
        expect_identical(
          unname(attr(result, "s")),
          turnedDraws(s, n.chains, combineChains)
        )
      }
    }
  }
}

# The heap's high-water mark over a run and its packaging: the one array of
# draws, with half of one as the margin.
maxUsedMiB <- function() gc()[2L, "max used"] * 8 / 1048576
sampler <- layoutSampler(
  y ~ X1 + X2,
  1L,
  test = frame[rep_len(seq_len(n), 10000L), ]
)
control <- sampler$control
control@n.burn <- 0L
control@n.samples <- 60L
drawsMiB <- 8 * 10000 * 60 / 1048576
usedMiB <- gc(reset = TRUE)[2L, "used"] * 8 / 1048576
burn <- dbarts:::runWithBurnIn(sampler, control, FALSE)
fit <- dbarts:::packageBartResults(sampler, burn$samples, NULL, NULL, FALSE)
expect_true(maxUsedMiB() - usedMiB < 1.5 * drawsMiB)
expect_identical(dim(fit$yhat.test), c(60L, 10000L))
rm(sampler, burn, fit)

# and over a prediction
fit <- fitOf(
  dbarts::bart,
  y ~ X1 + X2,
  frame,
  n.chains = 3L,
  keepTrees = TRUE
)
new <- data.matrix(frame[rep_len(seq_len(n), 40000L), c("X1", "X2")])
drawsMiB <- 8 * 40000 * 15 / 1048576
usedMiB <- gc(reset = TRUE)[2L, "used"] * 8 / 1048576
result <- predict(fit, new)
expect_true(maxUsedMiB() - usedMiB < 1.5 * drawsMiB)
expect_identical(dim(result), c(15L, 40000L))
rm(fit, new, result)

# The same mark over a fit's set-up. A matrix kept whole is held as it was
# passed, its column names no reason to copy it: what else ingestion takes is
# about half a matrix's memory here, and a copy would take one more. The
# regression behind the starting sigma puts no copy of the design on the heap.
named <- matrix(runif(20000L * 20L), 20000L)
colnames(named) <- paste0("x", seq_len(20L))
response <- named[, 1L] + named[, 2L]^2
namedMiB <- 8 * length(named) / 1048576
invisible(dbarts::dbartsData(named[1:50, ], response[1:50]))
usedMiB <- gc(reset = TRUE)[2L, "used"] * 8 / 1048576
data <- dbarts::dbartsData(named, response)
expect_true(maxUsedMiB() - usedMiB < namedMiB)
expect_identical(dbarts:::dataPredictors(data)[], named)
usedMiB <- gc(reset = TRUE)[2L, "used"] * 8 / 1048576
sigma <- dbarts:::estimateStartingSigma(data)
expect_true(maxUsedMiB() - usedMiB < 0.5 * namedMiB)
expect_equal(sigma, summary(lm(response ~ named))$sigma, tolerance = 1e-12)
# nor does the look for an infinite predictor before it copy a column, which the
# mark would miss, since the collector can take one column's copy before the next
allocations <- tempfile()
if (capabilities("profmem")) {
  Rprofmem(allocations, threshold = 8 * nrow(named) / 2)
  expect_identical(
    dbarts:::nonFinitePredictorNames(dbarts:::dataPredictors(data)),
    character(0L)
  )
  Rprofmem(NULL)
  expect_identical(length(grep("^[0-9]", readLines(allocations))), 0L)
}
rm(data, named)

# The allocation count of the turning in R: the old pair's extra copy is
# visible in the same mark.
raw <- array(rnorm(300000L), c(10000L, 10L, 3L))
arrayMiB <- 8 * length(raw) / 1048576
invisible(gc(reset = TRUE))
oldCombined <- oldConvert(raw, 3L, TRUE)
oldPeak <- maxUsedMiB()
rm(oldCombined)
invisible(gc(reset = TRUE))
newCombined <- dbarts:::convertSamplesFromDbartsToBart(raw, 3L, TRUE)
newPeak <- maxUsedMiB()
expect_true(newPeak < oldPeak - 0.5 * arrayMiB)

# and the reduction, which used to permute the whole channel again
invisible(gc(reset = TRUE))
oldMeans <- oldChannelMeans(newCombined)
oldMeanPeak <- maxUsedMiB()
invisible(gc(reset = TRUE))
newMeans <- dbarts:::channelMeans(newCombined)
newMeanPeak <- maxUsedMiB()
expect_means(newMeans, oldMeans)
expect_true(newMeanPeak < oldMeanPeak - 0.5 * arrayMiB)

# --- the same reduction at the summary generics and at a partial-dependence
# replay ---
# Those sites called apply() over the kept axes, so apply() is the reference
# here too. Two shapes the packaging channels never reach: a category-widened
# channel, whose observation margin is next-to-last and whose category margin
# is last (two kept axes), and a predict() replay, whose observations are the
# FIRST margin and whose draws are the trailing ones.
applyMeans <- function(x, trailing) {
  d <- dim(x)
  apply(x, seq.int(length(d) - trailing + 1L, length(d)), mean)
}
reduced <- list(
  list(x = matrix(rnorm(40L * 7L), 40L, 7L), trailing = 1L),
  list(x = array(rnorm(20L * 3L * 5L), c(20L, 3L, 5L)), trailing = 1L),
  list(x = array(rnorm(20L * 3L * 5L), c(20L, 3L, 5L)), trailing = 2L),
  list(x = array(rnorm(11L * 4L * 6L * 3L), c(11L, 4L, 6L, 3L)), trailing = 2L),
  list(x = array(rnorm(9L * 1L * 4L), c(9L, 1L, 4L)), trailing = 1L)
)
for (case in reduced) {
  expect_means(
    dbarts:::channelMeans(case$x, case$trailing),
    applyMeans(case$x, case$trailing)
  )
}
# and with names on the kept margins, which apply() carries through
named <- array(rnorm(6L * 4L * 3L), c(6L, 4L, 3L))
dimnames(named) <- list(NULL, paste0("o", 1:4), c("a", "b", "c"))
expect_means(dbarts:::channelMeans(named, 1L), applyMeans(named, 1L))
expect_means(dbarts:::channelMeans(named, 2L), applyMeans(named, 2L))

# the partial-dependence helper, against the expression it replaced
oldDrawMeans <- function(pred, n.chains) {
  if (n.chains > 1L) {
    as.vector(apply(pred, c(2L, 3L), mean))
  } else {
    apply(pred, 2L, mean)
  }
}
predOne <- matrix(rnorm(50L * 8L), 50L, 8L)
predMany <- array(rnorm(50L * 8L * 3L), c(50L, 8L, 3L))
expect_means(
  dbarts:::pdbart.drawMeans(predOne, 50L),
  cbind(oldDrawMeans(predOne, 1L))
)
expect_means(
  dbarts:::pdbart.drawMeans(predMany, 50L),
  cbind(oldDrawMeans(predMany, 3L))
)
# the same rows at two settings, the first 25 and the others
expect_means(
  dbarts:::pdbart.drawMeans(predMany, 25L),
  cbind(
    oldDrawMeans(predMany[1:25, , ], 3L),
    oldDrawMeans(predMany[26:50, , ], 3L)
  )
)

# the allocation, on the shape apply() permutes hardest: a three-margin
# channel reduced over its last
wide <- array(rnorm(200000L), c(10000L, 5L, 4L))
wideMiB <- 8 * length(wide) / 1048576
invisible(gc(reset = TRUE))
oldWide <- applyMeans(wide, 1L)
oldWidePeak <- maxUsedMiB()
invisible(gc(reset = TRUE))
newWide <- dbarts:::channelMeans(wide, 1L)
newWidePeak <- maxUsedMiB()
expect_means(newWide, oldWide)
expect_true(newWidePeak < oldWidePeak - 0.5 * wideMiB)
