# Counts of any size are taken: a logistic weight or a number of trials, a
# negative binomial count, a multinomial row's total, and their products with the
# weights. So is a negative binomial shape that is held; one that is drawn ends
# at 1e15. The draws themselves are held to their distribution in tests/cpp
# (test_pgdraw.cpp, test_pgrows.cpp).

set.seed(5309L, sample.kind = "Rejection")
n <- 20L
x <- matrix(runif(n), n)
y <- as.double(rbinom(n, 1L, 0.5))
counts <- as.double(rpois(n, 3))
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 17L
)
samplerOf <- function(response, family, ...) {
  dbarts(x, response, family = family, control = control, n.trees = 5L, ...)
}
runs <- function(sampler) all(is.finite(sampler$run(0L, 1L)$train))

# --- trials, and weights times them ---
trialCounts <- cbind(rep(3L, n), rep(4L, n))
trialCounts[1:2, ] <- 1000000L
binomial <- samplerOf(trialCounts, "logistic")
first <- NULL
expect_silent(first <- binomial$run(1L, 1L))
expect_true(all(is.finite(first$train)))
# two rows of 2 million trials at even odds hold their leaves there
expect_equal(first$train[1L], 0, tolerance = 0.5)
expect_true(runs(samplerOf(
  matrix(500L, n, 2L),
  "logistic",
  weights = replace(rep(1, n), 1:2, 2000)
)))

# --- logistic weights: creation, $setWeights, $setData ---
large <- replace(rep(1, n), c(which(y == 0)[1L], which(y == 1)[1L]), 2e6)
weighted <- samplerOf(y, "logistic", weights = large)
expect_true(runs(weighted))
weighted$setWeights(rep(1, n))
weighted$setWeights(large)
expect_true(runs(weighted))
weighted$setData(dbartsData(x, y, weights = large))
expect_identical(model.weights(model.frame(weighted$data)), large)
expect_true(runs(weighted))

# --- negative binomial counts, at creation, $setResponse and $setData ---
largeCounts <- replace(counts, 1:2, c(2e6, 1e12))
nbinomial <- samplerOf(largeCounts, "nbinom")
expect_true(runs(nbinomial))
nbinomial$setResponse(counts)
nbinomial$setResponse(largeCounts)
expect_true(runs(nbinomial))
nbinomial$setData(dbartsData(x, largeCounts, weights = rep(2, n)))
expect_true(runs(nbinomial))

# --- a shape held ---
heldAt <- function(shape) {
  samplerOf(counts, dbartsFamilies$nbinom(shape = shape))
}
# past about 1e6 the fit is the Poisson one, and does not move with the shape
poissonLike <- heldAt(1e18)
fits <- poissonLike$run(20L, 5L)$train
for (shape in c(1e100, 1e300)) {
  fixed <- heldAt(shape)
  expect_identical(fixed$getShape(), shape)
  expect_equal(fixed$run(20L, 5L)$train, fits, tolerance = 1e-6)
}
model <- fixed$model
model@family.spec@settings$shape <- Inf
expect_error(
  fixed$setModel(model),
  "$setModel: the negative binomial 'shape' must be finite",
  fixed = TRUE
)
expect_identical(fixed$getShape(), 1e300)

# a drawn shape ends at 1e15, and a stored state takes one up to it
drawn <- dbarts(
  x,
  counts,
  family = "nbinom",
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = TRUE,
    seed = 17L
  ),
  n.trees = 5L
)
invisible(drawn$run(5L, 1L))
state <- drawn$state
state[[1L]]$shape <- 1e15
drawn$setState(state)
expect_equal(drawn$getShape(), 1e15)
state[[1L]]$shape <- 2e15
expect_error(drawn$setState(state), "not consistent with this sampler")

# --- multinomial totals, past an integer too, and their weights ---
multinomialCounts <- function(first) {
  table <- matrix(1L, n, 3L)
  table[1L, ] <- as.integer(first)
  table
}
# one count is held as an integer
expect_error(
  samplerOf(rbind(c(3e9, 1, 1), matrix(1, n - 1L, 3L)), "multinomial"),
  "whole numbers of at most 2147483647",
  fixed = TRUE
)
expect_true(runs(samplerOf(
  multinomialCounts(c(1e4, 1e4, 1e4)),
  "multinomial",
  weights = replace(rep(1, n), 1L, 100)
)))
past <- multinomialCounts(c(2e9, 2e9, 1))
multinomial <- samplerOf(multinomialCounts(c(1, 1, 1)), "multinomial")
multinomial$setResponse(past)
expect_identical(dbarts:::dataCounts(multinomial$data), past)
expect_true(runs(multinomial))
# counts drawn for a total past an integer keep the total
probabilities <- array(c(0.2, 0.3, 0.5), c(1L, 1L, 3L))
simulated <- dbarts:::multinomialCountPpdFromProbs(probabilities, 4e9 + 1)
expect_equal(sum(simulated), 4e9 + 1)
expect_equal(as.vector(simulated) / 4e9, c(0.2, 0.3, 0.5), tolerance = 1e-3)
expect_identical(
  typeof(dbarts:::multinomialCountPpdFromProbs(probabilities, 40)),
  "integer"
)

# --- the augmentation helpers ---
latent <- dbartsDrawLatents("logistic", 0, 1, weights = 5e6)
# b / 4 and b / 24 are the mean and variance at log-odds of 0
expect_true(abs(latent[1L] - 1.25e6) < 5 * sqrt(5e6 / 24))
expect_true(all(
  dbartsDrawLatents("nbinom", c(1, 1), c(2, 3e9), shape = 1e-3) > 0
))
expect_equal(
  as.double(dbartsWorkingResponse("logistic", 2.5e11, 1, weights = 1e12)),
  2
)

# --- an interrupt in the middle of a sweep stops it ---
interruptedAt <- function(polls, expr) {
  setHooks <- function(interruptAfterPolls) {
    .Call(
      dbarts:::C_dbarts_bartcore_setMonotoneCountHooks,
      NA_real_,
      FALSE,
      as.integer(interruptAfterPolls)
    )
  }
  setHooks(polls)
  on.exit(setHooks(0L))
  tryCatch(
    {
      expr
      FALSE
    },
    interrupt = function(cond) TRUE
  )
}
# one sweep of these by Polya-Gamma latents, which rows this large take under a
# test setting alone, is most of a second, and a run asks again 0.1 seconds after
# its start
polyaGammaAlone <- function(sampler) {
  dbarts:::setGammaRowTestSettings(sampler, leastTotal = Inf)
  sampler
}
polyaGammaAlone(binomial)
longer <- trialCounts
longer[1L, ] <- 10000000L
binomial$setResponse(longer)
before <- binomial$getFitsWithoutOffset()
expect_true(interruptedAt(2L, binomial$run(1L, 1L)))
expect_identical(binomial$getFitsWithoutOffset(), before)
binomial$setResponse(trialCounts)
expect_true(runs(binomial))
grown <- polyaGammaAlone(samplerOf(longer, "logistic"))
expect_true(interruptedAt(2L, grown$growFromRoot(1L)))
polyaGammaAlone(multinomial)
expect_true(interruptedAt(2L, multinomial$run(0L, 1L)))
multinomial$setResponse(past)
expect_true(interruptedAt(2L, multinomial$growFromRoot(1L)))
expect_true(interruptedAt(
  2L,
  dbartsDrawLatents("logistic", 0, 1, weights = 2e7)
))

# --- a bad row is refused whether or not a fold trains on it: every rule on the
# rows, at the fold's own entry, which holds the last row out ---
heldX <- matrix(runif(60L), 60L)
heldY <- rep(c(0, 1), 30L)
lastRow <- function(value) replace(rep(1, 60L), 60L, value)
heldFold <- function(family, response, ...) {
  full <- dbarts(
    heldX,
    response,
    family = family,
    control = control,
    n.trees = 2L
  )
  data <- dbarts:::engineData(full$data)
  bad <- list(...)
  for (slot in names(bad)) {
    attr(data, slot) <- bad[[slot]]
  }
  dbarts:::bartcoreSamplerFromHandle(
    dbarts:::bartcoreDataHandle(full$control, full$data),
    full$control,
    full$model,
    data,
    1:59,
    60L,
    family = dbarts:::bridgeFamily(full$control, full$model)
  )
}
heldLevels <- factor(rep(1:3, 20L), ordered = TRUE)
heldFolds <- list(
  list("probit", heldY, list(y = c(heldY[-60L], 2)), "coded 0 or 1"),
  list("logistic", heldY, list(y = c(heldY[-60L], NaN)), "coded 0 or 1"),
  list(
    "ordinal",
    heldLevels,
    list(y = c(rep(1:3, length.out = 59L), 4)),
    "integer category index"
  ),
  list("nbinom", heldY, list(y = c(heldY[-60L], -1)), "non-negative integer"),
  list("probit", heldY, list(weights = lastRow(0.5)), "other than 0 and 1"),
  list("gaussian", heldX[, 1L], list(weights = lastRow(-1)), "non-negative")
)
for (case in heldFolds) {
  expect_error(
    do.call(heldFold, c(case[1:2], case[[3L]])),
    case[[4L]],
    fixed = TRUE,
    info = paste(case[[1L]], case[[4L]])
  )
}
expect_silent(heldFold("probit", heldY))
rm(
  heldX,
  heldY,
  heldLevels,
  heldFolds,
  heldFold,
  lastRow,
  case
)
