# The combined-output location-count seam and the multi-forest mutation
# guard. The location count is 1 for every model today, so the recorded
# train/test fits keep their single-location shape; this
# file is the shape guard the bitwise anchors do not provide (equivalence reads
# only summaries and never the train shape). It also pins the mutation guard
# that closes a latent BCF hazard: a whole-data mutation would leave each
# forest's basis at the rows it was installed at, and a whole-model mutation
# reprices forest 0 only.

source(
  system.file("common", "runUntil.R", package = "dbarts"),
  local = TRUE
)

set.seed(2718)
n <- 120L
p <- 4L
x <- matrix(runif(n * p), n, p)
f <- 3 * sin(pi * x[, 1L]) + 2 * x[, 2L]
y <- f + rnorm(n)
nTest <- 15L
x.test <- matrix(runif(nTest * p), nTest, p)

# --- single-chain train/test fits keep the L = 1 shape (n x numSamples), with
# no dimnames attached ---
control.one <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)
sampler.one <- dbarts(x, y, test = x.test, control = control.one, n.trees = 40L)
bc.one <- sampler.one
numSamples <- 30L
result.one <- bc.one$run(50L, numSamples)

expect_equal(dim(result.one$train), c(n, numSamples))
expect_equal(dim(result.one$test), c(nTest, numSamples))
expect_null(dimnames(result.one$train))
expect_null(dimnames(result.one$test))

# --- multi-chain fits gain the trailing chain dimension only
# (n x numSamples x numChains); still no location dimension and no dimnames ---
numChains <- 2L
control.many <- dbartsControl(
  n.chains = numChains,
  n.threads = numChains,
  updateState = FALSE
)
sampler.many <- dbarts(
  x,
  y,
  test = x.test,
  control = control.many,
  n.trees = 40L
)
bc.many <- sampler.many
result.many <- bc.many$run(50L, numSamples)

expect_equal(dim(result.many$train), c(n, numSamples, numChains))
expect_equal(dim(result.many$test), c(nTest, numSamples, numChains))
expect_null(dimnames(result.many$train))
expect_null(dimnames(result.many$test))

# --- multi-forest mutation guard. setData is refused outright on a BCF
# (two-forest) sampler, whose bases are held at the rows they were installed
# at, as is setModel; a multinomial sampler takes it with its counts
# (test-multinomial-setdata.R). setResponse is a whole-data
# mutation that is opt-in rather than refused: BCF's combiner re-derives every
# per-forest residual from y each sweep and the gaussian response re-maps y
# through the pinned transform, so at updateScale = FALSE the swap leaves
# nothing stale. updateScale = TRUE would move the transform while both leaf
# calibrations stayed stated against the old one, and NA is not FALSE, so both
# are still refused; so is a coupling that does not opt in (multinomial, whose
# setResponse is an empty override). Every transactional predictor path is
# ACCEPTED: the whole-matrix and column ones revalidate every forest, and the
# per-observation sessions guard every forest's trees that the column can move.
# The FORCE paths refresh every forest and stay supported (the bartCause
# propensity swap, test-bcf.R).
# setForestBasis, the supported multi-forest data swap, stays allowed ---
set.seed(11)
z <- rbinom(n, 1L, 0.5)
y.bcf <- f + z * (1 + 2 * x[, 3L]) + rnorm(n, sd = 0.2)
sampler.bcf.host <- dbarts(x, y.bcf, control = control.one, n.trees = 40L)
bc.bcf <- dbarts(
  x,
  y.bcf,
  forests = list(forest(), forest(basis = ~ factor(z), n.trees = 20L)),
  control = control.one,
  n.trees = 40L
)

# refused for memory safety too, not only staleness: the combiner's per-forest
# basis is a copy sized to the n it was installed at, and setData has no
# channel to resize it in the same call. Refused R-side (refuseAmplitudeMutation),
# before the bridge's own generic "multi-forest" wording is reached.
expect_error(
  bc.bcf$setData(bc.bcf$data),
  "carries forest amplitudes"
)
expect_silent(bc.bcf$setResponse(y.bcf + 1))
expect_error(
  bc.bcf$setResponse(y.bcf + 1, updateScale = TRUE),
  "carries forest amplitudes"
)
# updateScale = NA is neither TRUE nor FALSE, and is refused as such before
# either refusal above
expect_error(
  bc.bcf$setResponse(y.bcf + 1, updateScale = NA),
  "'updateScale' must be TRUE or FALSE"
)
# the case weights ride the same opt-in: Chain::setWeights is a pointer swap
# plus a positive-weight recount, BCF re-derives every per-forest response and
# precision from y and w each sweep, and the leaf calibration both forests are
# stated against is unweighted - so there is nothing stale and no scale to pin
expect_silent(bc.bcf$setWeights(runif(n, 0.5, 1.5)))
result.weights <- bc.bcf$run(0L, 5L)
expect_true(all(is.finite(result.weights$train)))
# zero weights drop rows from the likelihood, so the swap must re-count the
# positive ones rather than carry the build count over
w.zero <- runif(n, 0.5, 1.5)
w.zero[seq_len(10L)] <- 0
expect_silent(bc.bcf$setWeights(w.zero))
expect_true(all(is.finite(bc.bcf$run(0L, 5L)$train)))
bc.bcf$setWeights(rep(1, n))
# a model of one forest is another structure; the sampler's own takes a route
# that never writes forest 0's leaf scale from the prior alone, which would
# discard BCF's calibrated mu leaf scale
expect_error(
  bc.bcf$setModel(sampler.bcf.host$model),
  "cannot change the number of forests"
)
before <- bc.bcf$getLeafPrior()
expect_silent(bc.bcf$setModel(bc.bcf$model))
expect_identical(bc.bcf$getLeafPrior(), before)

# transactional (non-force) predictor updates are ACCEPTED: the two-phase
# revalidation loops every forest, so a whole-matrix or column proposal
# installs only if no leaf of any tree of either forest would empty, and rolls
# the whole change back otherwise. Re-installing the current values cannot
# empty a leaf, so both accept; a run afterwards must stay finite, which is
# the assertion that every forest really was re-routed rather than left
# against stale codes
expect_true(bc.bcf$setPredictor(x, forceUpdate = FALSE))
expect_true(bc.bcf$setPredictor(x[, 1L], 1L))
expect_true(all(is.finite(bc.bcf$run(0L, 5L)$train)))
# a proposal that WOULD empty a leaf rolls back and reports FALSE rather than
# erroring - the veto, not a refusal. Collapsing a column onto two values of
# the existing grid empties leaves in every tree that splits on it
expect_false(
  bc.bcf$setPredictor(
    ifelse(seq_len(n) %% 2L == 0L, 0.25, 0.75),
    1L
  )
)
# the per-observation session is accepted too: its cell guard caches every
# forest, pruned to the trees the column can move, so a row installs only if it
# empties no leaf anywhere. Re-installing the column's own values moves
# nothing, so every row installs; the two-level collapse declines the rows that
# would empty a leaf - the per-row rollback - and the run stays finite
expect_true(all(
  bc.bcf$setPredictor(x[, 1L], 1L, forceUpdate = "partial")
))
expect_true(any(
  !bc.bcf$setPredictor(
    ifelse(seq_len(n) %% 2L == 0L, 0.25, 0.75),
    1L,
    forceUpdate = "partial"
  )
))
expect_true(all(is.finite(bc.bcf$run(0L, 5L)$train)))
# ... and the force path refreshes every forest and stays supported
expect_silent(bc.bcf$setPredictor(x + 0, forceUpdate = TRUE))

# setOffset rides the same conduit as setResponse under a different pointer
# (setOffset(yBuild - yNew, FALSE) re-maps through the pinned transform exactly
# as setResponse(yNew, FALSE) does), so it carries the same two conditions:
# permitted at FALSE, refused at TRUE and at NA. NULL clears the offset, which
# never moves the transform
expect_silent(bc.bcf$setOffset(rep(0.1, n)))
expect_error(
  bc.bcf$setOffset(rep(0.1, n), updateScale = TRUE),
  "carries forest amplitudes"
)
# and updateScale = NA is refused as for setResponse above
expect_error(
  bc.bcf$setOffset(rep(0.1, n), updateScale = NA),
  "'updateScale' must be TRUE or FALSE"
)
expect_silent(bc.bcf$setOffset(NULL))

# setForestBasis is still allowed and a subsequent run stays sane
z.new <- rbinom(n, 1L, 0.5)
bc.bcf$setForestBasis(2L, factor(z.new))
result.bcf <- bc.bcf$run(0L, 5L)
expect_equal(dim(result.bcf$train), c(n, 5L))
expect_true(all(is.finite(result.bcf$train)))

# the weight swap is not merely permitted, it lands the same sampler: under
# a fixed residual prior (which removes the creation-time sigest, the one
# quantity a post-creation swap cannot reproduce - and cannot on a
# single-forest sampler either), building with w2 and building with w1 then
# swapping in w2 agree BITWISE on every channel the coupling exposes
w1 <- runif(n, 0.5, 1.5)
w2 <- runif(n, 0.5, 1.5)

bcfWeightArm <- function(build, swap) {
  set.seed(505)
  bc <- dbarts(
    x,
    y.bcf,
    weights = build,
    family = gaussian(sigma = fixed(1)),
    forests = list(forest(), forest(basis = ~ factor(z), n.trees = 20L)),
    control = control.one,
    n.trees = 40L
  )
  if (!is.null(swap)) {
    bc$setWeights(swap)
  }
  res <- bc$run(20L, 10L)
  bc$storeState()
  list(
    train = res$train,
    varcount = res$varcount,
    glue = bc$getForestAmplitudes(),
    mu = bc$getForestFits(1L),
    tau = bc$getForestFits(2L),
    fit.scale = bc$state[[1L]]$fit.scale
  )
}

arm.build <- bcfWeightArm(w2, NULL)
arm.swap <- bcfWeightArm(w1, w2)
arm.keep <- bcfWeightArm(w1, NULL)

expect_identical(arm.swap$train, arm.build$train)
expect_identical(arm.swap$varcount, arm.build$varcount)
expect_identical(arm.swap$glue, arm.build$glue)
expect_identical(arm.swap$mu, arm.build$mu)
expect_identical(arm.swap$tau, arm.build$tau)
# sanity: the two weightings are not the same posterior, so the arms above are
# not agreeing because the weights are inert
expect_false(isTRUE(all.equal(arm.keep$train, arm.build$train)))
# and the swap never moves the response transform - rescale() is unweighted, so
# there is no scale for setWeights to pin
expect_identical(arm.swap$fit.scale, arm.keep$fit.scale)

# a multi-forest coupling that does not opt in stays refused at every
# updateScale: multinomial's setResponse is an empty override, and its response
# is the borrowed count matrix a flat double vector cannot express. The refusal
# NAMES that matrix rather than reporting a response fixed at creation, which
# it no longer is - the counts have their own mutation entry
# (test-multinomial-counts-mutation.R). The hint is conditioned on the counts
# capability, not on the forest count, so BCF above keeps the generic wording,
# and the guard is shared with the flat C API, so both surfaces say this.
set.seed(23)
labels <- sample(0L:2L, n, replace = TRUE)
# the host carries test data so the test-offset refusal below is reached on a
# sampler that HAS a test channel to corrupt
# named (unlike x elsewhere in this file): updatePredictorPerObservationJointly
# resolves its shared column by name across samplers, even for the
# single-sampler case exercised below. x.test is named to match, so as not to
# trigger the position-matched-by-name warning a named x against an unnamed
# test matrix would otherwise raise.
x.mn <- x
colnames(x.mn) <- paste0("x", seq_len(p))
x.test.mn <- x.test
colnames(x.test.mn) <- colnames(x.mn)
bc.mn <- dbarts(
  x.mn,
  factor(labels),
  family = "multinomial",
  test = x.test.mn,
  control = control.one,
  n.trees = 40L
)
# these four are refused R-side (refuseCountsMutation), before the bridge's
# generic wording is reached
expect_error(
  bc.mn$setResponse(as.double(labels)),
  "n x K count matrix"
)
expect_error(
  bc.mn$setResponse(as.double(labels), updateScale = TRUE),
  "n x K count matrix"
)
# a flat offset points exactly along the softmax's null direction (a common
# per-observation shift), so it has no semantics here at any updateScale - and
# the refusal names the channel that does (test-multinomial-category-offset.R)
expect_error(
  bc.mn$setOffset(rep(0.5, n)),
  "null direction"
)
expect_error(
  bc.mn$setOffset(rep(0.5, n), updateScale = TRUE),
  "null direction"
)
expect_error(
  bc.mn$setOffset(rep(0.5, n), updateScale = NA),
  "null direction"
)
# case weights are whole observation counts, at creation and after it: each
# is that many Polya-Gamma draws, so a fractional one has no meaning
# (test-multinomial-setdata.R takes whole ones)
expect_error(
  bc.mn$setWeights(runif(n, 0.5, 1.5)),
  "non-negative whole numbers"
)
# the basis column is defined only as the contrast the amplitudes form
# b_{z_i} against; the capability probe catches a K-forest multinomial that a
# forest count would not
expect_error(
  bc.mn$setForestBasis(2L, cbind(0.5, 0.5)),
  "carry no amplitudes"
)
# a FLAT test offset is added AFTER the K forests are blended, so it would move
# the reported probabilities off the simplex, and before the blend a common
# per-observation shift is the softmax's own null direction; refused
# post-creation exactly as the multinomial constructor refuses one, and the
# refusal names the per-category matrix entry that does carry a test shift
# (test-multinomial-test-offset.R). The generic multi-forest wording is
# conditioned on the counts capability, so BCF keeps it.
expect_error(
  bc.mn$setTestOffset(rep(0.5, nTest)),
  "category test offset channel"
)

# --- the multinomial predictor-mutation surface, one entry at a time: the
# whole-matrix/column entries install under revalidateAllChains, which loops
# every category forest, and the per-observation sessions install under a
# cell guard that caches every forest pruned to the trees the column can move.
# The forced entries and setCutPoints refresh every category forest
# throughout. ---
expect_true(bc.mn$setPredictor(x, forceUpdate = FALSE))
expect_true(
  bc.mn$setPredictor(x[, 1L], 1L, forceUpdate = FALSE)
)
expect_true(all(is.finite(bc.mn$run(0L, 5L)$train)))
expect_true(all(
  bc.mn$setPredictor(x[, 1L], 1L, forceUpdate = "partial")
))
expect_true(any(
  !bc.mn$setPredictor(
    ifelse(seq_len(n) %% 2L == 0L, 0.25, 0.75),
    1L,
    forceUpdate = "partial"
  )
))
expect_true(all(is.finite(bc.mn$run(0L, 5L)$train)))
# the joint session installs in every sampler or none; a single-element list is
# the smallest case that reaches the same guard, and it installs rather than
# refusing. A row whose move would empty a leaf stays out, so at the first sweep
# that takes every row
expect_true(runUntil(
  bc.mn,
  function() {
    all(updatePredictorPerObservationJointly(list(bc.mn), x[, 1L], 1L))
  },
  sweeps = 20L
))
expect_silent(bc.mn$setPredictor(x, forceUpdate = TRUE))
expect_silent(
  bc.mn$setPredictor(x[, 1L], 1L, forceUpdate = TRUE)
)
# setCutPoints carries no transactional guard at all: it refreshes every forest
# unconditionally, pruning whatever the coarsened grid orphans
expect_silent(bc.mn$setCutPoints(list(c(1 / 3, 2 / 3)), 1L))
expect_true(all(is.finite(bc.mn$run(0L, 5L)$train)))

# the same guard is inert on a single-forest sampler: these mutations still
# work, including setOffset at updateScale = TRUE (a warmup rescale)
expect_silent(bc.one$setResponse(y + 1))
expect_silent(bc.one$setWeights(runif(n, 0.5, 1.5)))
expect_silent(bc.one$setOffset(rep(0.2, n)))
expect_silent(
  bc.one$setOffset(rep(0.2, n), updateScale = TRUE)
)
expect_silent(bc.one$setModel(sampler.one$model))
expect_true(bc.one$setPredictor(x + 0, forceUpdate = FALSE))

# --- the per-forest variable-count query. On a single-forest sampler the
# reported forest is forest 1, so the current-state query equals the recorded
# varcount channel of a length-1 run: with n.thin = 1 the run leaves the trees
# at the recorded sample's state (no sweep past the last storeSample). The
# recorded channel is per-sample and the query is live, so they coincide only
# right after such a run. ---
one.sample <- bc.one$run(0L, 1L)
vc.one <- bc.one$getForestVariableCounts(1L)
expect_equal(dim(vc.one), c(p, 1L))
expect_true(is.integer(vc.one))
expect_equal(vc.one[, 1L], one.sample$varcount[, 1L])
# an out-of-range forest index errors, as for the forest-fits query
expect_error(
  bc.one$getForestVariableCounts(2L),
  "out of range"
)
