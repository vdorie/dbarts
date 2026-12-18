# The PUBLIC multinomial surface: dbarts(family = "multinomial") builds a
# real, runnable
# K-forest softmax sampler; the response and both category offsets ride the
# data object, so a re-created or reloaded sampler carries them; and every
# channel the softmax gives no meaning to is refused by a message naming the
# capability rather than a C entry point.
#
# Fixtures use genuinely varying predictor columns throughout: a constant
# column is NOT inert on this engine (it shifts the tree prior), so it can
# never stand in for "a column that does not split".

set.seed(303)
n <- 120L
p <- 4L
K <- 3L
x <- matrix(rnorm(n * p), n, p)
colnames(x) <- paste0("x", seq_len(p))
nTest <- 9L
x.test <- matrix(rnorm(nTest * p), nTest, p)
colnames(x.test) <- colnames(x)

eta <- cbind(0.9 * x[, 1L], -0.6 * x[, 2L], 0.4 * x[, 3L])
prob <- exp(eta) / rowSums(exp(eta))
labels <- factor(
  apply(prob, 1L, function(row) sample.int(K, 1L, prob = row)),
  levels = seq_len(K),
  labels = c("low", "mid", "high")
)
oneHot <- matrix(0L, n, K, dimnames = list(NULL, levels(labels)))
oneHot[cbind(seq_len(n), as.integer(labels))] <- 1L

control <- dbartsControl(
  n.chains = 1L,
  n.samples = 8L,
  n.burn = 0L,
  updateState = FALSE,
  verbose = FALSE
)

# --- creation from a factor response ----------------------------------------
# a K >= 3 factor is the single-trial special case: one-hot counts, every trial
# 1, and the levels carried on the count matrix's own column names
sampler <- dbarts(
  x,
  labels,
  test = x.test,
  family = "multinomial",
  control = control,
  n.trees = 25L
)
expect_inherits(sampler, "dbartsSampler")
expect_identical(sampler$model@family, "multinomial")
expect_false(sampler$control@binary)
expect_identical(dbarts:::dataCounts(sampler$data), oneHot)
expect_identical(colnames(dbarts:::dataCounts(sampler$data)), levels(labels))
# G1a: y is the TRIALS vector, so every length(data@y) reader stays meaningful
expect_identical(dbarts:::dataResponse(sampler$data), rep(1.0, n))
expect_identical(length(dbarts:::dataResponse(sampler$data)), n)
expect_null(dbarts:::dataCategoryOffset(sampler$data))
expect_null(sampler$data@offset.category.test)

# --- family gate 1: the degeneracy warning skips a count-carrying object -----
# a single-trial response has an identically constant trials vector, which the
# precision-degeneracy ratio reads as a degenerate response on every such fit
degenerateWarnings <- character(0L)
withCallingHandlers(
  dbartsData(x, counts = oneHot),
  warning = function(w) {
    degenerateWarnings <<- c(degenerateWarnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_identical(length(degenerateWarnings), 0L)
# and the check still bites on the same vector WITHOUT the counts, which is
# what makes the bypass a bypass rather than a deletion
plainWarnings <- character(0L)
withCallingHandlers(
  dbartsData(x, rep(1.0, n)),
  warning = function(w) {
    plainWarnings <<- c(plainWarnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_identical(length(plainWarnings), 1L)
expect_true(grepl("indistinguishable", plainWarnings[1L], fixed = TRUE))

# --- family gate 2: no degenerate starting sigma ------------------------------
# the plain fit of the same constant response installs sigma at the
# host-independent floor (estimateSigmaFromLinearModel, R/utility.R); the
# multinomial one is a fixed-unit-scale family and installs none at all
expect_true(is.na(sampler$data@sigma))
plainSigma <- suppressWarnings(dbarts(x, rep(1.0, n)))$data@sigma
expect_false(is.na(plainSigma))
expect_true(plainSigma > 0)
# tolerance = 0: the default relative tolerance would call a host's raw
# rounding noise (~1e-15) "equal to" this floor (~1.5e-11) too, since both
# are tiny; only an exact comparison pins the floor itself
expect_equal(plainSigma, 2^16 * .Machine$double.eps, tolerance = 0)

# --- it runs, and reports K softmax probabilities ---------------------------
samples <- sampler$run(6L, 8L)
expect_identical(dim(samples$train), c(n, K, 8L))
expect_equal(apply(samples$train[,, 1L], 1L, sum), rep(1.0, n))
expect_identical(dim(samples$test), c(nTest, K, 8L))
expect_true(all(samples$train > 0 & samples$train < 1))

# forest = NULL stacks the K per-category forests with the forest margin
# between the rows and the chains, on this K-forest softmax sampler
forestFitsAll <- sampler$getForestFits()
expect_equal(dim(forestFitsAll), c(n, K, 1L))
for (k in seq_len(K)) {
  expect_equal(c(forestFitsAll[, k, ]), c(sampler$getForestFits(k)))
}

# --- a grouped-count response ------------------------------------------------
set.seed(11)
grouped <- matrix(rpois(n * K, 2), n, K)
grouped[rowSums(grouped) == 0L, 1L] <- 1L
groupedSampler <- dbarts(
  x,
  grouped,
  family = "multinomial",
  control = control,
  n.trees = 25L
)
expect_identical(
  dbarts:::dataResponse(groupedSampler$data),
  as.double(rowSums(grouped))
)
expect_identical(
  storage.mode(dbarts:::dataCounts(groupedSampler$data)),
  "integer"
)
expect_identical(dim(groupedSampler$run(4L, 8L)$train), c(n, K, 8L))

# --- dbartsSpec reaches the same family through the data object -------------
# a counts-carrying data object IS the declaration, so "auto" resolves to it
specData <- dbartsData(x, counts = oneHot)
spec <- dbartsSpec(specData, control = control, n.trees = 25L)
expect_identical(spec$family, "multinomial")
expect_identical(
  dbartsSpec(
    specData,
    control = control,
    family = "multinomial",
    n.trees = 25L
  )$family,
  "multinomial"
)

# --- the response slots are constrained --------------------------------------
expect_error(
  dbartsData(x, counts = oneHot[, 1L, drop = FALSE]),
  "at least two categories"
)
expect_error(dbartsData(x, counts = oneHot - 1L), "non-negative")
expect_error(dbartsData(x, counts = oneHot + 0.5), "whole numbers")
# rows with no trial are accepted; dbartsData alone does not warn
expect_silent(dbartsData(x, counts = matrix(0L, n, K)))
expect_error(
  dbartsData(x, counts = oneHot[-1L, , drop = FALSE]),
  "same number of rows"
)
expect_error(
  dbartsData(x, counts = oneHot, offset = matrix(0.0, n, K + 1L)),
  "'offset' must have one column per category"
)
expect_error(
  dbartsData(x, counts = oneHot, offset = matrix(Inf, n, K)),
  "finite"
)
expect_error(
  dbartsData(x, offset = matrix(0.0, n, K)),
  "only family = \"multinomial\" accepts"
)
expect_error(
  dbartsData(x, counts = oneHot, offset.test = matrix(0.0, nTest, K)),
  "'offset.test' must be null when 'test' is null"
)
# every shape refusal names the argument as typed, never the slot it lands in
expect_error(
  dbartsData(x, counts = oneHot, test = x.test, offset.test = rep(0.0, nTest)),
  "requires an n x K matrix \"offset.test\""
)
# a counts-carrying object fits only the family whose response it is
expect_error(
  dbartsSpec(specData, control = control, family = "gaussian", n.trees = 25L),
  "only family \"multinomial\" fits"
)
expect_error(
  dbarts(
    x,
    labels[seq_len(n)],
    family = "multinomial",
    control = control,
    weights = runif(n, 0.5, 1.5),
    n.trees = 25L
  ),
  "multinomial weights are observation counts and must be non-negative whole numbers",
  fixed = TRUE
)
# and the token needs a response to name
expect_error(
  dbartsSpec(
    dbartsData(x, rnorm(n)),
    control = control,
    family = "multinomial",
    n.trees = 25L
  ),
  "needs a factor or an n x K count matrix as the response"
)
# a formula LHS carries no count matrix
formulaFrame <- data.frame(y = labels, x1 = x[, 1L], x2 = x[, 2L])
expect_error(
  dbarts(
    y ~ x1 + x2,
    formulaFrame,
    family = "multinomial",
    control = control,
    n.trees = 25L
  ),
  "matrix interface"
)

# --- compositions the K-forest factory does not build are named -------------
expect_error(
  dbarts(
    x,
    labels,
    family = "multinomial",
    control = control,
    monotone = c(1, 0, 0, 0),
    n.trees = 25L
  ),
  "does not support 'monotone'"
)
expect_error(
  dbarts(
    x,
    labels,
    family = "multinomial",
    control = control,
    split.probs = dart,
    n.trees = 25L
  ),
  "does not support 'split.probs' (a vector that is not uniform, or dart())",
  fixed = TRUE
)
expect_error(
  dbarts(
    x,
    labels,
    family = "multinomial",
    control = control,
    leaf.prior = normal(chi(1.25)),
    n.trees = 25L
  ),
  "does not support a 'k' hyperprior"
)
expect_error(
  dbarts(
    x,
    labels,
    family = "multinomial",
    control = control,
    variance = TRUE,
    n.trees = 25L
  ),
  "requires family = \"gaussian\""
)

# --- the refusal matrix ------------------------------------------------------
# every refusal names the CAPABILITY and, where one exists, the channel that
# serves the caller instead - never a C entry point, which R cannot call.
# $setData and $setWeights are taken (test-multinomial-setdata.R)
expect_error(sampler$setResponse(rep(1.0, n)), "n x K count matrix")
expect_error(sampler$setResponse(rep(1.0, n)), "n x K count matrix")
expect_error(sampler$setOffset(rep(0.1, n)), "\\$setCategoryOffset")
expect_error(sampler$setOffset(rep(0.1, n)), "null direction")
expect_error(sampler$setSigma(1.0), "no residual scale")
expect_silent(sampler$setModel(sampler$model))
# a fixed k is the one spread it restates, on every category forest; the
# write back to the default leaves the draws below as they were
sampler$setLeafPrior(normal(k = 3))
expect_true(all(sampler$getK() == 3))
sampler$setLeafPrior(normal())
expect_error(sampler$setLeafPrior(normal(sd = 1)), "softmax calibration map")
expect_error(sampler$setForestWeights(1L, rep(1.0, n)), "log-sum-exp")
expect_error(sampler$setForestBasis(1L, rep(1.0, n)), "carry no amplitudes")
expect_error(sampler$getFitsWithoutOffset(), "softmax probabilities")
# the three channels whose refusal is R-canonical - raised before the .Call, so
# the caller is told which R method serves them - name no C entry point. The
# rest are the bridge's own backstops and keep its caller-name prefix, which is
# the shared-guard convention, not a leak.
multinomialRefusals <- vapply(
  list(
    function() sampler$setResponse(rep(1.0, n)),
    function() sampler$setOffset(rep(0.1, n)),
    function() sampler$setSigma(1.0)
  ),
  function(call) {
    tryCatch(
      {
        call()
        ""
      },
      error = conditionMessage
    )
  },
  ""
)
expect_false(any(grepl("bartcore_", multinomialRefusals, fixed = TRUE)))
# a written decline, not an omission: the PG omegas are interleaved
# one-vs-rest augmentation variables refreshed against a moving margin, so
# nothing marginally meaningful is read here
expect_null(sampler$getLatents())

# --- the channels that stay open --------------------------------------------
expect_silent(sampler$setPredictor(x))
expect_silent(sampler$setPredictor(x[, 2L] + 0.05, 2L))
expect_silent(sampler$setCutPoints(sort(unique(x[, 3L]))[c(10L, 40L, 70L)], 3L))
expect_silent(sampler$setTestPredictor(x.test))
expect_silent(sampler$setActiveRows(rep(1.0, n)))
expect_silent(sampler$setActiveRows(NULL))
# a flat test offset is refused for the train-side reason, naming the matrix
expect_error(sampler$setTestOffset(rep(0.1, nTest)), "category test offset")

# --- the three response channels --------------------------------------------
set.seed(41)
swapped <- matrix(0L, n, K, dimnames = list(NULL, levels(labels)))
swapped[cbind(seq_len(n), sample.int(K, n, replace = TRUE))] <- 1L
sampler$setResponse(swapped)
expect_identical(dbarts:::dataCounts(sampler$data), swapped)
expect_identical(
  dbarts:::dataResponse(sampler$data),
  as.double(rowSums(swapped))
)
expect_identical(dim(sampler$run(0L, 4L)$train), c(n, K, 4L))
# n and K are fixed at creation
expect_error(sampler$setResponse(swapped[, seq_len(2L)]), "3 categories")
expect_error(
  sampler$setResponse(swapped[-1L, , drop = FALSE]),
  "same number of rows"
)
# a rejected matrix leaves the sampler untouched
expect_error(sampler$setResponse(swapped - 1L), "non-negative")
expect_identical(dbarts:::dataCounts(sampler$data), swapped)

categoryOffset <- matrix(rnorm(n * K, 0, 0.3), n, K)
sampler$setCategoryOffset(categoryOffset)
expect_identical(dbarts:::dataCategoryOffset(sampler$data), categoryOffset)
categoryTestOffset <- matrix(rnorm(nTest * K, 0, 0.3), nTest, K)
sampler$setCategoryTestOffset(categoryTestOffset)
expect_identical(sampler$data@offset.category.test, categoryTestOffset)
expect_error(sampler$setCategoryOffset(matrix(0.0, n, K + 1L)), "3 categories")
expect_error(sampler$setCategoryOffset(matrix(NA_real_, n, K)), "finite")
sampler$setCategoryOffset(NULL)
expect_null(dbarts:::dataCategoryOffset(sampler$data))
sampler$setCategoryTestOffset(NULL)
expect_null(sampler$data@offset.category.test)

# the category offsets are the softmax's own, refused by name elsewhere, and a
# count matrix is a response of the wrong length there
plain <- dbarts(x, rnorm(n), control = control, n.trees = 25L)
expect_error(plain$setResponse(oneHot), "y must be of length equal to")
expect_error(
  plain$setCategoryOffset(matrix(0.0, n, K)),
  "carries no count response"
)
expect_error(
  plain$setCategoryTestOffset(matrix(0.0, nTest, K)),
  "carries no count response"
)

# --- the K-matrix predict arm ------------------------------------------------
predictions <- sampler$predict(x.test)
expect_identical(dim(predictions)[1:2], c(nTest, K))
expect_equal(apply(predictions[,, 1L], 1L, sum), rep(1.0, nTest))
# an all-zero per-category matrix is the offset-free surface, exactly
expect_identical(sampler$predict(x.test, matrix(0.0, nTest, K)), predictions)
# a scalar broadcasts across the whole matrix, which the softmax absorbs
expect_equal(sampler$predict(x.test, 0.25), predictions)
# a flat vector is the softmax's null direction and stays refused
expect_error(
  sampler$predict(x.test, rep(0.25, nTest)),
  "must be a per-category matrix"
)
expect_error(sampler$predict(x.test, rep(0.25, nTest)), "3 categories")
expect_error(
  sampler$predict(x.test, matrix(0.0, nTest, K + 1L)),
  "3 categories"
)

# --- the single-location entry points refuse a count-carrying data object ----
# every channel bart() reports for another family and xbart() reports - the
# chain/sample reshaping, the sigma vector, the losses - is written against ONE
# location per observation, and a K-location fit would be reshaped and scored
# without a word. The refusal is at the entry, not at a family branch: family =
# "auto" resolves counts to multinomial during spec resolution, so no branch
# keyed on the token sees it. bart() alone fits such an object, as a
# multinomial fit, under "multinomial" and under "auto" at 3 or more columns.
countsData <- dbartsData(x, counts = oneHot)
for (token in c("gaussian", "probit")) {
  expect_error(
    bart(
      countsData,
      family = token,
      n.samples = 4L,
      n.burn = 2L,
      n.chains = 1L,
      n.trees = 10L,
      verbose = FALSE
    ),
    "cannot fit a data object of counts"
  )
}
expect_error(
  bart(
    countsData,
    family = "gaussian",
    n.samples = 4L,
    n.burn = 2L,
    n.chains = 1L,
    n.trees = 10L,
    verbose = FALSE
  ),
  "use family = \"multinomial\""
)
for (token in c("multinomial", "auto")) {
  expect_true(inherits(
    bart(
      countsData,
      family = token,
      n.samples = 4L,
      n.burn = 2L,
      n.chains = 1L,
      n.trees = 10L,
      n.threads = 1L,
      verbose = FALSE
    ),
    "bartMultinomial"
  ))
}
expect_error(
  xbart(
    countsData,
    n.samples = 4L,
    n.burn = c(2L, 1L),
    n.reps = 1L,
    n.trees = 10L,
    n.threads = 1L,
    verbose = FALSE
  ),
  "cannot fit a data object of counts"
)
# bart(), the frozen shim, reaches the same dispatch through dbartsData's
# passthrough branch and is gated at its own entry too
expect_error(
  bartBT(countsData, ndpost = 4L, nskip = 2L, ntree = 10L, verbose = FALSE),
  "cannot fit a data object of counts"
)
# an ordinary data object is untouched by the gate
expect_silent(invisible(bart(
  x,
  rnorm(n),
  n.samples = 4L,
  n.burn = 2L,
  n.chains = 1L,
  n.trees = 10L,
  verbose = FALSE
)))

# --- 'counts' is a response, and a formula already names one -----------------
# refused at BOTH layers: dbarts() at its own entry, and dbartsData(), which
# owns response ingestion. The model frame has already applied 'subset' by the
# time a formula response exists, so a count matrix at the caller's full row
# count could not be aligned to the kept rows the way 'weights' is
countsFrame <- data.frame(y = rnorm(n), x1 = x[, 1L], x2 = x[, 2L])
expect_error(
  dbartsData(y ~ x1 + x2, countsFrame, counts = oneHot),
  "cannot be given with a formula"
)
expect_error(
  dbartsData(
    y ~ x1 + x2,
    countsFrame,
    counts = oneHot,
    offset = 0.0
  ),
  "cannot be given with a formula"
)
# the matrix paths carry 'subset' through to the counts, as documented
subsetRows <- seq_len(40L)
subsetData <- dbartsData(x, counts = oneHot, subset = subsetRows)
expect_identical(nrow(subsetData@counts), 40L)
expect_identical(subsetData@counts, oneHot[subsetRows, , drop = FALSE])
expect_identical(subsetData@y, as.double(rowSums(oneHot[subsetRows, ])))
subsetOffset <- matrix(rnorm(n * K), n, K)
subsetOffsetData <- dbartsData(
  x,
  counts = oneHot,
  subset = subsetRows,
  offset = subsetOffset
)
expect_identical(
  subsetOffsetData@offset.category,
  subsetOffset[subsetRows, , drop = FALSE]
)

# --- an NA test offset on the flat predict path is refused -------------------
# NULL is the one way to say "no offset"; an NA is a missing value, whether
# alone or against one row or many
oneRow <- x[1L, , drop = FALSE]
expect_error(plain$predict(oneRow, NA_real_), "use NULL for no offset")
expect_error(plain$predict(x.test, NA_real_), "use NULL for no offset")
expect_identical(plain$predict(oneRow, NULL), plain$predict(oneRow))

# --- state round trip: STRUCTURAL, not bitwise -------------------------------
# omega is a per-sweep latent redrawn against whatever margins the restored
# forests present, so the restored chain reconstructs the MODEL - the trees and
# their leaf parameters - rather than the draw stream
roundTrip <- dbarts(
  x,
  labels,
  test = x.test,
  family = "multinomial",
  control = control,
  n.trees = 25L
)
invisible(roundTrip$run(6L, 8L))
roundTrip$setCategoryOffset(categoryOffset)
roundTrip$setCategoryTestOffset(categoryTestOffset)
roundTrip$storeState()
savedState <- roundTrip$state
savedPredictions <- roundTrip$predict(x.test, matrix(0.0, nTest, K))

serialized <- tempfile(fileext = ".rds")
saveRDS(roundTrip, serialized)
restored <- readRDS(serialized)
# the three slots are DATA and ride the object, so re-creation reads them where
# creation did - there is no reapply step to forget
expect_identical(
  dbarts:::dataCounts(restored$data),
  dbarts:::dataCounts(roundTrip$data)
)
expect_identical(dbarts:::dataCategoryOffset(restored$data), categoryOffset)
expect_identical(restored$data@offset.category.test, categoryTestOffset)
expect_identical(
  dbarts:::dataResponse(restored$data),
  dbarts:::dataResponse(roundTrip$data)
)
# and the re-created engine replays the same saved forests
expect_identical(
  restored$predict(x.test, matrix(0.0, nTest, K)),
  savedPredictions
)
restored$storeState()
source(
  system.file("common", "stateContinuation.R", package = "dbarts"),
  local = TRUE
)
statesAgree(restored$state, savedState)
# a resident category offset makes an unnamed predict a refusal rather than a
# silent report of the offset-free surface
expect_error(restored$predict(x.test), "cannot be inferred")
unlink(serialized)

# --- copy() carries the response ---------------------------------------------
duplicate <- roundTrip$copy()
expect_identical(
  dbarts:::dataCounts(duplicate$data),
  dbarts:::dataCounts(roundTrip$data)
)
expect_identical(dbarts:::dataCategoryOffset(duplicate$data), categoryOffset)
expect_error(duplicate$setResponse(rep(1.0, n)), "n x K count matrix")
expect_identical(dim(duplicate$run(0L, 4L)$train), c(n, K, 4L))

rm(sampler, groupedSampler, roundTrip, restored, duplicate, plain)

# --- bart() fits a pre-built data object, a factor or counts ---------------
# the same model as the matrix interface at the same seed: draws, class,
# labels, and what test rows, a category offset, weights, a subset and missing
# predictors in the object do
fitArgs <- list(
  n.samples = 6L,
  n.burn = 3L,
  n.chains = 1L,
  n.trees = 10L,
  n.threads = 1L,
  verbose = FALSE,
  keepTrees = TRUE,
  seed = 17L
)
fitBart <- function(...) {
  suppressMessages(do.call(bart, c(list(...), fitArgs)))
}
sameFit <- function(a, b, offset = NULL) {
  expect_true(inherits(a, "bartMultinomial"))
  expect_identical(class(a), class(b))
  expect_identical(names(a), names(b))
  expect_identical(a$yhat.train, b$yhat.train)
  expect_identical(a$yhat.test, b$yhat.test)
  expect_identical(a$levels, b$levels)
  expect_equal(a$y, b$y, check.attributes = FALSE)
  expect_identical(is.factor(a$y), is.factor(b$y))
  expect_identical(fitted(a), fitted(b))
  expect_identical(extract(a), extract(b))
  expect_identical(
    predict(a, x, offset = offset),
    predict(b, x, offset = offset)
  )
}
sameFit(
  fitBart(dbartsData(x, labels), family = "multinomial"),
  fitBart(x, labels, family = "multinomial")
)
sameFit(
  fitBart(dbartsData(x, counts = oneHot), family = "multinomial"),
  fitBart(x, oneHot, family = "multinomial")
)
# an unnamed count matrix keeps its positional categories
sameFit(
  fitBart(dbartsData(x, counts = unname(oneHot)), family = "multinomial"),
  fitBart(x, unname(oneHot), family = "multinomial")
)
frame <- data.frame(x, labels = labels)
sameFit(
  fitBart(dbartsData(labels ~ ., frame), family = "multinomial"),
  fitBart(labels ~ ., frame, family = "multinomial")
)
# test rows, weights and a subset carried in the object
sameFit(
  fitBart(dbartsData(x, labels, test = x.test), family = "multinomial"),
  fitBart(x, labels, test = x.test, family = "multinomial")
)
weights2 <- rep(2, n)
sameFit(
  fitBart(dbartsData(x, labels, weights = weights2), family = "multinomial"),
  fitBart(x, labels, weights = weights2, family = "multinomial")
)
sameFit(
  fitBart(dbartsData(x, labels, subset = 1:80), family = "multinomial"),
  fitBart(x[1:80, ], labels[1:80], family = "multinomial")
)
# a category offset and a test offset in a counts object
offsetCat <- matrix(rep(c(0, 0.3, 0.8), each = n), n, K)
colnames(offsetCat) <- levels(labels)
offsetTest <- offsetCat[seq_len(nTest), ]
sameFit(
  fitBart(
    dbartsData(
      x,
      counts = oneHot,
      offset = offsetCat,
      test = x.test,
      offset.test = offsetTest
    ),
    family = "multinomial"
  ),
  fitBart(
    x,
    oneHot,
    offset = offsetCat,
    test = x.test,
    offset.test = offsetTest,
    family = "multinomial"
  ),
  offset = offsetCat
)
# rows a predictor's missing value drops
xMissing <- x
xMissing[4L, 2L] <- NA
for (action in list(na.omit, na.exclude)) {
  sameFit(
    fitBart(
      dbartsData(xMissing, labels, na.action = action),
      family = "multinomial"
    ),
    fitBart(xMissing, labels, na.action = action, family = "multinomial")
  )
}
# a flat offset in the object is refused, as dbarts() refuses it
expect_error(
  fitBart(dbartsData(x, labels, offset = rep(0.1, n)), family = "multinomial"),
  "requires an n x K matrix \"offset\""
)
expect_error(
  fitBart(
    dbartsData(x, labels, test = x.test, offset.test = rep(0.1, nTest)),
    family = "multinomial"
  ),
  "requires an n x K matrix \"offset.test\""
)
# fractional weights are refused as on the matrix interface
expect_error(
  fitBart(
    dbartsData(x, labels, weights = rep(1.5, n)),
    family = "multinomial"
  ),
  "observation counts"
)
# a response of numbers names no category
expect_error(
  fitBart(dbartsData(x, rnorm(n)), family = "multinomial"),
  "requires a factor (or character) response",
  fixed = TRUE
)
# an argument written beside the object is ignored with the word every family
# gives, and a subset, refused for this family, is refused
expect_warning(
  fitBart(dbartsData(x, labels), test = x.test, family = "multinomial"),
  "remaining arguments are ignored: 'test'"
)
expect_warning(
  fitBart(dbartsData(x, labels), offset = offsetCat, family = "multinomial"),
  "remaining arguments are ignored: 'offset'"
)
expect_error(
  fitBart(dbartsData(x, labels), subset = 1:20, family = "multinomial"),
  "does not support 'subset'"
)

# a sampler's own data, which holds a factor as single-trial counts, is read
# back as the factor, explicitly and under auto
samplerFactor <- dbarts(
  x,
  labels,
  family = "multinomial",
  control = control,
  n.trees = 10L
)
for (token in c("multinomial", "auto")) {
  sameFit(
    fitBart(samplerFactor$data, family = token),
    fitBart(x, labels, family = "multinomial")
  )
}
# counts objects with a missing predictor, rows dropped by na.action
for (action in list(na.omit, na.exclude)) {
  sameFit(
    fitBart(
      dbartsData(xMissing, counts = oneHot, na.action = action),
      family = "multinomial"
    ),
    fitBart(xMissing, oneHot, na.action = action, family = "multinomial")
  )
}
