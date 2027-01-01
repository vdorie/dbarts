# A state stored before a forced setPredictor can route no row of the new
# predictors to some of its leaves. setState declines it and leaves the
# sampler alone; with forceUpdate = TRUE it installs it, as a reload and a
# same-grid warm start do, merging those leaves into their parents
# exactly as the forced update merged them, as 0.9-34's restore did.
source(
  system.file("common", "stateContinuation.R", package = "dbarts"),
  local = TRUE
)
source(
  system.file("common", "runUntil.R", package = "dbarts"),
  local = TRUE
)
source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(71)
n <- 120L
x <- matrix(runif(n * 2L), n, 2L)
y <- 4 * (x[, 1L] > 0.5) + x[, 2L] + rnorm(n, sd = 0.2)
z <- rbinom(n, 1L, 0.5)
labels <- factor(sample(0:2, n, replace = TRUE))
# the extremes stay, so the cut grid does not move; the interior collapses
xNew <- x
interior <- x[, 1L] > min(x[, 1L]) & x[, 1L] < max(x[, 1L])
xNew[interior, 1L] <- 0.5

control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 3L,
  keepTrees = TRUE,
  updateState = FALSE,
  seed = 17L
)
# the merged leaf values, which statesAgree leaves out
treeValues <- function(state) {
  lapply(state, function(chain) lapply(chain$forests, `[[`, "tree.values"))
}
noEmptyLeaf <- function(sampler) {
  trees <- sampler$getTrees()
  !any(trees$var == -1L & trees$n == 0L)
}

# at trees the collapsed column empties a leaf of
runUntilEmptied <- function(sampler) {
  invisible(sampler$run(40L, 3L))
  # nolint next: object_usage_linter. tinytest attaches expect_* at run time.
  expect_true(runUntil(sampler, function() {
    identical(sampler$copy()$setPredictor(xNew, forceUpdate = FALSE), FALSE)
  }))
}

checkStaleRestore <- function(make, info) {
  sampler <- make(x)
  runUntilEmptied(sampler)
  sampler$storeState()
  stale <- sampler$state
  sampler$setPredictor(xNew, forceUpdate = TRUE)

  # a reload re-creates over the new predictors from the stale state, and a
  # copy of the live sampler takes its chain, which the forced update merged
  duplicate <- sampler$copy()
  reloaded <- reloadOf(sampler)

  sampler$storeState()
  forced <- sampler$state
  expect_false(
    statesAgree(forced, stale, expect = FALSE),
    info = paste(info, "the forced update merged a leaf")
  )
  # declined, the trees left the forced update's; installed when forced
  expect_silent(status <- sampler$setState(stale))
  expect_identical(status, FALSE, info = info)
  sampler$storeState()
  expect_identical(sampler$state, forced, info = info)
  expect_silent(status <- sampler$setState(stale, forceUpdate = TRUE))
  expect_null(status, info = info)
  sampler$storeState()
  statesAgree(sampler$state, forced)
  expect_identical(treeValues(sampler$state), treeValues(forced), info = info)
  for (route in list(duplicate, reloaded)) {
    route$storeState()
    statesAgree(route$state, forced)
    expect_identical(treeValues(route$state), treeValues(forced), info = info)
  }
  for (route in list(sampler, duplicate, reloaded)) {
    result <- route$run(0L, 3L)
    expect_true(all(is.finite(result$train)), info = info)
    expect_true(noEmptyLeaf(route), info = info)
  }
}

checkStaleRestore(
  function(x) dbarts(x, y, control = control, n.trees = 20L),
  "gaussian:"
)
checkStaleRestore(
  function(x) {
    dbarts(x, labels, family = "multinomial", control = control, n.trees = 20L)
  },
  "multinomial:"
)
checkStaleRestore(
  function(x) {
    dbarts(
      x,
      y,
      forests = list(
        forest(sd = 2 * sd(y), amplitude = dbartsPriors$student(1)),
        forest(basis = ~ factor(z))
      ),
      control = control,
      n.trees = 20L
    )
  },
  "bcf:"
)

# a restore with every leaf occupied merges nothing: it reinstalls the stored
# trees as they were, and says so
exact <- dbarts(x, y, control = control, n.trees = 20L)
runUntilEmptied(exact)
exact$storeState()
held <- exact$state
invisible(exact$run(0L, 3L))
expect_identical(
  withVisible(exact$setState(held)),
  list(value = TRUE, visible = TRUE)
)
exact$storeState()
statesAgree(exact$state, held)

# undoing a predictor change: against the changed predictor the state would
# have to merge, so it is declined; with the old predictor put back first it
# is the stored state again
exact$setPredictor(xNew, forceUpdate = TRUE)
expect_identical(
  withVisible(exact$setState(held)),
  list(value = FALSE, visible = TRUE)
)
exact$setPredictor(x, forceUpdate = TRUE)
expect_true(exact$setState(held))
exact$storeState()
statesAgree(exact$state, held)
expect_identical(treeValues(exact$state), treeValues(held))
# copy() has no value to carry: a merge on the way in raises nothing
exact$setPredictor(xNew, forceUpdate = TRUE)
expect_silent(exactCopy <- exact$copy())
expect_true(all(is.finite(exactCopy$run(0L, 1L)$train)))

# a merge weighs a subtree's leaves under the state's own latents, not the
# destination's: a sampler whose latents moved after the forced update and a
# reload starting cold restore the same stale state to the same trees, leaf
# values and next draws. Whether a seed's stale trees leave a leaf with no
# rows, and whether a merged subtree's leaf weights differ, are
# draw-dependent, so each family runs over several seeds, most of which merge
yCount <- rpois(n, exp(x[, 1L] + x[, 2L]))
yLarge <- rpois(n, 1000 * exp(x[, 1L] + x[, 2L]))
makeLatentSampler <- function(name, seed) {
  control <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 3L,
    updateState = FALSE,
    seed = seed
  )
  switch(
    name,
    gaussian = dbarts(x, y, control = control, n.trees = 20L),
    variance = dbarts(
      x,
      y,
      variance = varianceForest(n.trees = 10L),
      control = control,
      n.trees = 20L
    ),
    logistic = dbarts(
      x,
      as.integer(y > 2.5),
      family = binomial(link = "logit"),
      control = control,
      n.trees = 20L
    ),
    nbinom = dbarts(
      x,
      yCount,
      family = "nbinom",
      control = control,
      n.trees = 20L
    ),
    nbinom.large = dbarts(
      x,
      yLarge,
      family = "nbinom",
      control = control,
      n.trees = 20L
    ),
    nbinom.linear = dbarts(
      x,
      yLarge,
      family = "nbinom",
      leaf.prior = linear(2L),
      control = control,
      n.trees = 20L
    ),
    forests.large = dbarts(
      x,
      cbind(yLarge, 2 * yLarge),
      family = "binomial",
      forests = list(forest(), forest(basis = ~ factor(z))),
      control = control,
      n.trees = 20L
    ),
    multinomial.large = dbarts(
      x,
      cbind(yLarge, 2 * yLarge, 500),
      family = "multinomial",
      control = control,
      n.trees = 20L
    ),
    student = dbarts(
      x,
      y,
      family = student(df = 5),
      control = control,
      n.trees = 20L
    )
  )
}
for (name in c("logistic", "nbinom", "student")) {
  numDeclined <- 0L
  for (seed in 1:6) {
    info <- paste(name, seed)
    moved <- makeLatentSampler(name, seed)
    invisible(moved$run(40L, 3L))
    moved$storeState()
    stale <- moved$state
    moved$setPredictor(xNew, forceUpdate = TRUE)
    invisible(moved$run(0L, 5L))
    cold <- reloadOf(moved)
    # declined only where the stale trees leave a leaf with no rows
    numDeclined <- numDeclined + !moved$setState(stale)
    expect_null(moved$setState(stale, forceUpdate = TRUE), info = info)
    moved$storeState()
    cold$storeState()
    statesAgree(moved$state, cold$state)
    expect_identical(
      treeValues(moved$state),
      treeValues(cold$state),
      info = info
    )
    expect_identical(moved$run(0L, 3L), cold$run(0L, 3L), info = info)
  }
  expect_true(numDeclined >= 4L, info = name)
}

# where the rows have large counts no state holds what the last sweep weighed
# them by, and yet a sampler and its copy are forced to the same trees
for (name in c("nbinom.large", "forests.large", "multinomial.large")) {
  for (seed in 1:6) {
    sampler <- makeLatentSampler(name, seed)
    invisible(sampler$run(40L, 3L))
    copied <- sampler$copy()
    for (s in list(sampler, copied)) {
      s$setPredictor(xNew, forceUpdate = TRUE)
      s$storeState()
    }
    statesAgree(sampler$state, copied$state)
    expect_equal(treeValues(sampler$state), treeValues(copied$state))
  }
}

# new data over a narrower range leave some splits no place on the new grid, and
# the leaves beneath are merged by the weights of the rows they had: alike in a
# sampler and its copy, which has not been run
xNarrow <- x
xNarrow[, 1L] <- 0.45 + 0.05 * x[, 1L]
newData <- list(
  gaussian = dbartsData(xNarrow, y),
  variance = dbartsData(xNarrow, y),
  student = dbartsData(xNarrow, y),
  logistic = dbartsData(xNarrow, as.double(y > 2.5)),
  nbinom = dbartsData(xNarrow, yCount),
  nbinom.large = dbartsData(xNarrow, yLarge),
  nbinom.linear = dbartsData(xNarrow, yLarge),
  multinomial.large = dbartsData(
    xNarrow,
    counts = cbind(yLarge, 2 * yLarge, 500)
  )
)
numLeaves <- function(sampler) {
  sum(sapply(sampler$state[[1L]]$forests, function(f) sum(f$tree.vars == -1L)))
}
for (name in names(newData)) {
  numMerged <- 0L
  for (seed in 1:6) {
    info <- paste("setData:", name, seed)
    sampler <- makeLatentSampler(name, seed)
    invisible(sampler$run(40L, 3L))
    copied <- sampler$copy()
    sampler$storeState()
    before <- numLeaves(sampler)
    for (s in list(sampler, copied)) {
      s$setData(newData[[name]])
      s$storeState()
    }
    numMerged <- numMerged + (numLeaves(sampler) < before)
    statesAgree(sampler$state, copied$state)
    expect_identical(
      treeValues(sampler$state),
      treeValues(copied$state),
      info = info
    )
    expect_identical(sampler$run(0L, 3L), copied$run(0L, 3L), info = info)
  }
  expect_true(numMerged >= 4L, info = name)
}

# a warm start whose donor leaves a leaf with no rows is declined as it
# stands; forced, the destination's trees are merged, so it carries no empty
# leaf, and it restores and copies itself
donor <- dbarts(x, y, control = control, n.trees = 20L)
invisible(donor$run(40L, 3L))
donor$storeState()
destination <- dbarts(xNew, y, control = control, n.trees = 20L)
expect_identical(destination$installTrees(donor), FALSE)
expect_null(destination$installTrees(donor, forceUpdate = TRUE))
invisible(destination$run(0L, 1L))
expect_true(noEmptyLeaf(destination))
destination$storeState()
expect_silent(status <- destination$setState(destination$state))
expect_true(status)
destinationCopy <- destination$copy()
expect_true(all(is.finite(destinationCopy$run(0L, 3L)$train)))
