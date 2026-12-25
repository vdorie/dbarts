# A warm start from a donor's SAVED sample installs that sample's own scale
# surface, not the donor's final one: the mean and variance saved buffers are
# index-aligned, so sample k names one (mean forest, scale surface) pair.
# There is no behavioral readout of a LIVE
# variance surface - predict replays the saved slots, which a warm start leaves
# untouched - so the pin is on the state's variance blocks, sliced out of the
# donor's own saved block by hand rather than by the code under test.

set.seed(37, sample.kind = "Rejection")

n <- 300L
xHet <- cbind(runif(n), runif(n))
sHet <- ifelse(xHet[, 1L] < 0.5, 0.3, 1.3)
yHet <- 2 * xHet[, 2L] + sHet * rnorm(n)

nSamples <- 4L
nVarianceTrees <- 5L
hetControl <- function(keepTrees) {
  dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = nSamples,
    keepTrees = keepTrees,
    updateState = FALSE
  )
}
hetSampler <- function(keepTrees, x = xHet) {
  dbarts(
    x,
    yHet,
    control = hetControl(keepTrees),
    variance = varianceForest(n.trees = nVarianceTrees),
    n.trees = 10L
  )
}

donor <- hetSampler(TRUE)
donorSamples <- donor$run(60L, nSamples)
donor$storeState()
donorState <- donor$state

# the flat blocks are tree-major and the saved buffer is slot-major, so slot
# `slot`'s trees are entries slot * nVarianceTrees + 1:nVarianceTrees; `sizes`
# gives each tree's node count and `values` holds eight bytes per node
savedSlice <- function(state, slot, numTrees) {
  sizes <- state[[1L]][["variance.saved.sizes"]]
  trees <- slot * numTrees + seq_len(numTrees)
  ends <- cumsum(sizes)
  starts <- ends - sizes + 1L
  nodes <- unlist(lapply(trees, function(t) starts[t]:ends[t]))
  bytes <- unlist(lapply(nodes, function(i) ((i - 1L) * 8L + 1L):(i * 8L)))
  list(
    vars = state[[1L]][["variance.saved.vars"]][nodes],
    values = state[[1L]][["variance.saved.values"]][bytes],
    sizes = sizes[trees],
    flags = state[[1L]][["variance.saved.flags"]][nodes]
  )
}
liveVariance <- function(state) {
  list(
    vars = state[[1L]][["variance.vars"]],
    values = state[[1L]][["variance.values"]],
    sizes = state[[1L]][["variance.sizes"]],
    flags = state[[1L]][["variance.flags"]]
  )
}

## ---- slot k's mean forest arrives with slot k's own scale surface ----
# sample 3 of 4, so the pin separates the named slot from the donor's final
# sweep, whose saved trees are its live ones
k <- 3L
expected <- savedSlice(donorState, k - 1L, nVarianceTrees)
# non-vacuity: the named sample's surface is not the donor's current one, and
# the state does carry the saved channel at all
expect_false(is.null(donorState[[1L]][["variance.saved.vars"]]))
expect_false(identical(expected, liveVariance(donorState)))

dest <- hetSampler(FALSE)
dest$installTrees(donor, samples = k)
expect_identical(liveVariance(dest$state), expected)

# the two halves come from ONE sample: the mean forest reproduces the donor's
# fit at the same k
expect_equal(as.vector(dest$predict(xHet)$mean), donorSamples$train[, k])

## ---- a live-sourced start is unchanged ----
liveDonor <- hetSampler(FALSE)
invisible(liveDonor$run(60L, nSamples))
liveDonor$storeState()
liveDest <- hetSampler(FALSE)
liveDest$installTrees(liveDonor)
expect_identical(liveVariance(liveDest$state), liveVariance(liveDonor$state))

## ---- and a hand-edited one reaching that same arm is refused ----
# The variance forest models s^2(x) as a PRODUCT of per-tree leaf factors, and
# a rebuild scatters each factor straight into a divisor, so a non-positive
# leaf is a broken model rather than a bad number. Both state entries hold a
# donor to that: the install above shows the fixture is otherwise legitimate,
# so the refusals below are about the poisoned leaf alone.
poisonedState <- liveDonor$state
leafNode <- which(poisonedState[[1L]][["variance.vars"]] < 0L)[1L]
expect_false(is.na(leafNode))
poisonedState[[1L]][["variance.values"]][
  ((leafNode - 1L) * 8L + 1L):(leafNode * 8L)
] <- writeBin(-2.5, raw())
poisonDest <- hetSampler(FALSE)
expect_error(
  poisonDest$setState(poisonedState),
  "state is not consistent with this sampler"
)
expect_error(
  poisonDest$installTrees(poisonedState),
  "scale leaf is not positive"
)
# and one that is not finite, in both forms
poisonedState[[1L]][["variance.values"]][
  ((leafNode - 1L) * 8L + 1L):(leafNode * 8L)
] <- writeBin(Inf, raw())
expect_error(
  poisonDest$setState(poisonedState),
  "state is not consistent with this sampler"
)
for (force in c(FALSE, TRUE)) {
  expect_error(
    poisonDest$installTrees(poisonedState, forceUpdate = force),
    "scale leaf is not positive and finite"
  )
}
expect_true(all(is.finite(poisonDest$run(0L, 3L)$sigma)))

## ---- the pooled-categorical mask channel rides the same slice ----
# a variance tree splitting on a >63-level column keeps its rule's words in a
# side channel, so the mask block must be sliced with the trees. Pinned at slot
# 0, where the expected value is a PREFIX of the saved mask block: a general
# slot would force this test to re-derive the engine's per-tree mask-word count
# (pooled split nodes x words per column), duplicating engine logic in an
# oracle.
set.seed(23, sample.kind = "Rejection")
nWide <- 400L
wideData <- data.frame(
  g = factor(sample(80L, nWide, replace = TRUE)),
  z = runif(nWide)
)
# the SCALE rides the wide factor, so the variance trees split on it
wideSd <- ifelse(as.integer(wideData$g) < 40L, 0.25, 1.4)
wideData$y <- wideData$z + wideSd * rnorm(nWide)
nWideSamples <- 12L
wideSampler <- function(keepTrees) {
  dbarts(
    y ~ g + z,
    wideData,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.samples = nWideSamples,
      # draws far enough apart that the first's rules are not the last's
      n.thin = 20L,
      keepTrees = keepTrees,
      updateState = FALSE
    ),
    variance = varianceForest(n.trees = nVarianceTrees),
    n.trees = 10L
  )
}
wideDonor <- wideSampler(TRUE)
invisible(wideDonor$run(60L, nWideSamples))
wideDonor$storeState()
wideDest <- wideSampler(FALSE)
wideDest$installTrees(wideDonor, samples = 1L)
wideMasks <- wideDest$state[[1L]][["variance.masks"]]
# non-vacuity: some variance tree does split on the wide column, and slot 0's
# words are not the donor's live ones
expect_true(length(wideMasks) > 0L)
expect_false(identical(wideMasks, wideDonor$state[[1L]][["variance.masks"]]))
expect_identical(
  wideMasks,
  wideDonor$state[[1L]][["variance.saved.masks"]][seq_along(wideMasks)]
)

## ---- refusals, each leaving the destination usable ----
# a donor state carrying no saved variance surface at all: the mean forests name
# a slot the scale surface cannot supply, so the install is refused rather than
# falling back to the live surface
strippedState <- donorState
for (block in c("vars", "values", "sizes", "flags")) {
  strippedState[[1L]][[paste0("variance.saved.", block)]] <- NULL
}
expect_error(
  dest$installTrees(strippedState, samples = 2L),
  "saved variance buffer"
)

# a state whose LIVE variance block is shorter than the saved buffer's stride:
# a bound-only check would accept it at a high slot and slice ACROSS two
# sweeps' trees, handing the install a correctly sized mixture
splicedState <- donorState
liveSizes <- splicedState[[1L]][["variance.sizes"]]
keptTrees <- seq_len(nVarianceTrees - 2L)
liveEnds <- cumsum(liveSizes)
keptNodes <- seq_len(liveEnds[length(keptTrees)])
splicedState[[1L]][["variance.sizes"]] <- liveSizes[keptTrees]
splicedState[[1L]][["variance.vars"]] <-
  splicedState[[1L]][["variance.vars"]][keptNodes]
splicedState[[1L]][["variance.values"]] <-
  splicedState[[1L]][["variance.values"]][seq_len(8L * length(keptNodes))]
splicedState[[1L]][["variance.flags"]] <-
  splicedState[[1L]][["variance.flags"]][keptNodes]
expect_error(
  dest$installTrees(splicedState, samples = nSamples),
  "saved variance buffer"
)

# the destination is still the sampler it was before either refusal
expect_identical(liveVariance(dest$state), expected)
expect_true(all(is.finite(dest$run(0L, 3L)$sigma)))

## ---- a saved slot the destination's rows no longer support ----
# a donor that kept sweeps can hold a slot whose region is empty against the
# destination's rows: declined as it stands. Forced, the variance install
# merges a scale leaf no row reaches into its parent, as a forced
# setPredictor does, so no installed leaf reports a scale the data never
# supported and the sampler restores itself.
strandDest <- hetSampler(FALSE)
strandDest$setPredictor(rep(0.97, n), 1L, forceUpdate = TRUE)
expect_identical(strandDest$installTrees(donor, samples = 1L), FALSE)
expect_silent(strandDest$installTrees(donor, samples = 1L, forceUpdate = TRUE))
strandDest$storeState()
# the merge itself: on the same grid an unmerged slot would install verbatim,
# node for node, so fewer live nodes than the slot carried is the merge
slotSizes <- donor$state[[1L]][["variance.saved.sizes"]][
  seq_len(nVarianceTrees)
]
expect_true(
  sum(strandDest$state[[1L]][["variance.sizes"]]) < sum(slotSizes)
)
expect_silent(status <- strandDest$setState(strandDest$state))
expect_true(status)
expect_true(all(is.finite(strandDest$run(0L, 3L)$sigma)))

## ---- setState is held to the column mask installTrees is ----
# A `variance = <subset>` forest may split only on its own columns:
# splitVariableLogProbability prices a rule against an availability menu that
# drops the rest, so a tree carrying a forbidden split is mis-scored for as
# long as it lives. Neither entry admits one: installTrees and setState both
# decline it or, forced, collapse the split.
restrictedSampler <- function() {
  dbarts(
    xHet,
    yHet,
    control = hetControl(FALSE),
    variance = varianceForest(vars = 2L, n.trees = nVarianceTrees),
    n.trees = 10L
  )
}
maskDonor <- hetSampler(FALSE)
invisible(maskDonor$run(60L, 0L))
maskDonor$storeState()
maskRecipient <- restrictedSampler()
invisible(maskRecipient$run(60L, 0L))
maskRecipient$storeState()
# non-vacuity: the donor really does split on the column the recipient forbids,
# and the recipient's own variance trees never do
expect_true(any(maskDonor$state[[1L]][["variance.vars"]] == 1L))
expect_false(any(maskRecipient$state[[1L]][["variance.vars"]] == 1L))

maskBefore <- maskRecipient$state
# a state holding such a tree is declined, not refused
expect_identical(maskRecipient$setState(maskDonor$state), FALSE)
# and so is the same donor as a warm start
expect_identical(maskRecipient$installTrees(maskDonor), FALSE)
# transactional: both judge before they mutate, so the recipient is the
# sampler it was, and still runs
maskRecipient$storeState()
expect_identical(maskRecipient$state, maskBefore)
expect_true(all(is.finite(maskRecipient$run(0L, 3L)$variance)))
# forced, the state goes in with every forbidden variance split collapsed
expect_null(maskRecipient$setState(maskDonor$state, forceUpdate = TRUE))
maskRecipient$storeState()
expect_false(any(maskRecipient$state[[1L]][["variance.vars"]] == 1L))
expect_true(all(is.finite(maskRecipient$run(0L, 3L)$variance)))
# and so does the donor as a forced warm start
expect_null(maskRecipient$installTrees(maskDonor, forceUpdate = TRUE))
expect_false(any(maskRecipient$state[[1L]][["variance.vars"]] == 1L))
expect_true(all(is.finite(maskRecipient$run(0L, 3L)$variance)))

# ---- and a compliant state still round trips ----
# the recipient's own state is inside the mask, so the gate is a no-op and the
# restore reproduces it exactly
maskRecipient$storeState()
maskSaved <- maskRecipient$state
maskRestored <- restrictedSampler()
maskRestored$setState(maskSaved)
maskRestored$storeState()
expect_identical(maskRestored$state, maskSaved)
maskRestoredRun <- maskRestored$run(0L, 3L)
expect_true(all(is.finite(maskRestoredRun$variance)))
expect_true(all(maskRestoredRun$variance > 0))
