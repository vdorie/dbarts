# A count response is replaced as its formula writes it (dec-B628): on a
# binomial sampler $setResponse takes the n x 2 successes and failures, or a
# vector of successes against the trials held, and $setData takes new data
# whose counts state both, the number of rows free; on a multinomial sampler
# $setResponse takes the n x K counts and refuses a vector. A binomial sampler
# is built from a data object whose counts slot is written by hand, as the
# fitting functions do not yet take such a response.

set.seed(20261108L)
n <- 20L
x <- matrix(runif(2L * n), n, 2L, dimnames = list(NULL, c("x1", "x2")))
control <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  n.burn = 0L,
  updateState = FALSE,
  seed = 3L
)
binaryOf <- function(x) {
  dbarts::dbarts(
    x,
    as.double(seq_len(nrow(x)) %% 2L),
    family = "logistic",
    control = control,
    n.trees = 5L
  )
}
binary <- binaryOf(x)
withCounts <- function(data, counts) {
  data <- dbarts:::engineData(data)
  storage.mode(counts) <- "integer"
  data@counts <- counts
  data@y <- as.double(rowSums(counts))
  data
}
binomialOf <- function(data) {
  new("dbartsSampler", binary$control, binary$model, data)
}
drawsOf <- function(sampler) sampler$run(0L, 20L)$train

trials <- as.integer(1L + (seq_len(n) %% 4L))
successes <- as.integer(rbinom(n, trials, plogis(2 * x[, 1L] - 1)))
counts <- cbind(successes, trials - successes)
newSuccesses <- as.integer(rbinom(n, trials, 0.5))
newCounts <- cbind(newSuccesses, trials - newSuccesses)

# ---- $setResponse on a binomial sampler ---------------------------------------

# the two columns: the next sweep draws the latents under the new counts
# before the trees read them, so the sampler draws what one built on them
# draws, the latents in force at the call standing until then
fresh <- binomialOf(withCounts(binary$data, newCounts))
swapped <- binomialOf(withCounts(binary$data, counts))
before <- swapped$getLatents()
swapped$setResponse(newCounts)
expect_identical(swapped$getLatents(), before)
expect_identical(
  unname(dbarts:::dataCounts(swapped$data)),
  unname(dbarts:::dataCounts(fresh$data))
)
expect_identical(
  dbarts:::dataResponse(swapped$data),
  as.double(trials)
)
expect_identical(drawsOf(swapped), drawsOf(fresh))

# new trials too
moreTrials <- cbind(successes + 2L, trials - successes + 1L)
fresh <- binomialOf(withCounts(binary$data, moreTrials))
swapped <- binomialOf(withCounts(binary$data, counts))
swapped$setResponse(moreTrials)
expect_identical(
  dbarts:::dataResponse(swapped$data),
  as.double(rowSums(moreTrials))
)
expect_identical(drawsOf(swapped), drawsOf(fresh))

# a vector gives the successes, each row's trials held
fresh <- binomialOf(withCounts(binary$data, newCounts))
swapped <- binomialOf(withCounts(binary$data, counts))
swapped$setResponse(newSuccesses)
expect_identical(unname(dbarts:::dataCounts(swapped$data)), unname(newCounts))
expect_identical(drawsOf(swapped), drawsOf(fresh))

# the counts keep the sampler's column names, whatever names the new
# response carries, a vector carrying none
named <- binomialOf(withCounts(
  binary$data,
  cbind(successes = successes, failures = trials - successes)
))
for (response in list(
  unname(newCounts),
  cbind(a = newSuccesses, b = trials - newSuccesses),
  successes
)) {
  named$setResponse(response)
  expect_identical(
    colnames(dbarts:::dataCounts(named$data)),
    c("successes", "failures")
  )
}

# updateState stores the state after the swap, as on every other door
stored <- binomialOf(withCounts(binary$data, counts))
invisible(stored$run(0L, 3L))
stored$setResponse(newCounts, updateState = FALSE)
expect_null(stored$state)
stored$setResponse(counts, updateState = TRUE)
expect_false(is.null(stored$state))

# a swap after sweeps draws nothing and moves the fit
swapped <- binomialOf(withCounts(binary$data, counts))
startDraws <- drawsOf(swapped)
before <- swapped$getLatents()
swapped$setResponse(trials)
expect_identical(swapped$getLatents(), before)
expect_true(mean(drawsOf(swapped)) > mean(startDraws))

# the refusals
swapped <- binomialOf(withCounts(binary$data, counts))
expect_error(
  swapped$setResponse(replace(successes, c(2L, 7L), trials[c(2L, 7L)] + 1L)),
  paste0(
    "$setResponse: a vector gives a binomial sampler's successes, each row's ",
    "trials held; row(s) 2, 7 hold more successes than trials"
  ),
  fixed = TRUE
)
expect_error(
  swapped$setResponse(successes[-1L]),
  "$setResponse: a binomial sampler's successes must be numeric, one per row (20)",
  fixed = TRUE
)
expect_error(
  swapped$setResponse(cbind(counts, 0L)),
  "$setResponse: a binomial sampler's response is an n x 2 matrix of successes and failures, n = 20",
  fixed = TRUE
)
expect_error(
  swapped$setResponse(replace(counts, 4L, -1L)),
  paste0(
    "$setResponse: a binomial response's successes and failures must be ",
    "non-negative whole numbers; row(s) 4"
  ),
  fixed = TRUE
)
expect_error(
  swapped$setResponse(replace(successes, 3L, 0.5)),
  "non-negative whole numbers; row(s) 3",
  fixed = TRUE
)
expect_error(
  swapped$setResponse(replace(successes, 5L, NA)),
  "non-negative whole numbers; row(s) 5",
  fixed = TRUE
)
expect_error(
  swapped$setResponse(successes, status = rep(1, n)),
  "$setResponse: 'status' is an aft (survival) sampler's censoring structure; a count sampler takes none",
  fixed = TRUE
)
# a refusal leaves the response as it was
expect_identical(unname(dbarts:::dataCounts(swapped$data)), unname(counts))

# ---- $setData on a binomial sampler -------------------------------------------

# new rows and their counts: the sampler draws what one built on the new data
# draws, the number of rows free
m <- 30L
xNew <- matrix(runif(2L * m), m, 2L, dimnames = list(NULL, c("x1", "x2")))
trialsNew <- as.integer(1L + (seq_len(m) %% 3L))
successesNew <- as.integer(rbinom(m, trialsNew, plogis(xNew[, 2L])))
newData <- withCounts(
  binaryOf(xNew)$data,
  cbind(successesNew, trialsNew - successesNew)
)
fresh <- binomialOf(newData)
replaced <- binomialOf(withCounts(binary$data, counts))
replaced$setData(newData)
expect_identical(dim(dbarts:::dataCounts(replaced$data)), c(m, 2L))
expect_identical(drawsOf(replaced), drawsOf(fresh))

# the refusals: data that state no counts, and counts on a binary sampler
replaced <- binomialOf(withCounts(binary$data, counts))
expect_error(
  replaced$setData(binaryOf(xNew)$data),
  paste0(
    "$setData: a binomial sampler's data carry its response as the n x 2 ",
    "counts of successes and failures, which 'newData' does not"
  ),
  fixed = TRUE
)
negative <- newData
negative@counts[3L, 2L] <- -1L
expect_error(
  replaced$setData(negative),
  "$setData: a binomial response's successes and failures must be",
  fixed = TRUE
)
plain <- binaryOf(x)
expect_error(
  plain$setData(withCounts(binary$data, counts)),
  paste0(
    "$setData: 'newData' carries counts of successes and failures, which a ",
    "sampler created on a binary response does not take; make a new sampler"
  ),
  fixed = TRUE
)

# a binomial setData reads a linear leaf's covariates at each row's trials,
# a row of no trials out, as a sampler built on the new data reads them
linearOf <- function(x) {
  dbarts::dbarts(
    x,
    as.double(seq_len(nrow(x)) %% 2L),
    family = "logistic",
    control = control,
    n.trees = 5L,
    leaf.prior = dbarts::dbartsPriors$linear("x1")
  )
}
unrecorded <- function(data) {
  data@standardization <- NULL
  data
}
linearTrials <- as.integer((seq_len(36L) %% 3L) * (seq_len(36L) <= 30L))
xLinear <- matrix(
  runif(72L),
  36L,
  2L,
  dimnames = list(NULL, c("x1", "x2"))
)
xLinear[, 1L] <- xLinear[, 1L] * (1 + 4 * (seq_len(36L) > 30L))
linearSuccesses <- as.integer(rbinom(36L, linearTrials, 0.5))
linearData <- withCounts(
  unrecorded(linearOf(xLinear)$data),
  cbind(linearSuccesses, linearTrials - linearSuccesses)
)
linear <- linearOf(x)
linearBinomial <- function(data) {
  suppressWarnings(new("dbartsSampler", linear$control, linear$model, data))
}
linearFresh <- linearBinomial(linearData)
linearSwapped <- linearBinomial(withCounts(unrecorded(linear$data), counts))
invisible(linearSwapped$run(0L, 3L))
suppressWarnings(
  linearSwapped$setData(linearData, updateStandardization = TRUE)
)
trialCenter <- sum(linearTrials * xLinear[, 1L]) / sum(linearTrials)
expect_equal(
  unname(unlist(linearSwapped$data@standardization)),
  c(
    trialCenter,
    sqrt(
      sum(linearTrials * (xLinear[, 1L] - trialCenter)^2) /
        (sum(linearTrials) - 1)
    )
  )
)
expect_identical(
  linearSwapped$data@standardization,
  linearFresh$data@standardization
)

# the cap holds at setData: a weight times a row's trials above one million
overCap <- newData
overCap@counts[1L, ] <- c(300000L, 300000L)
overCap@y[1L] <- 600000
overCap@weights <- c(2, rep(1, m - 1L))
expect_error(
  binomialOf(withCounts(binary$data, counts))$setData(overCap),
  paste0(
    "$setData: family \"logistic\" requires 'weights' times the trials no ",
    "larger than 1000000"
  ),
  fixed = TRUE
)

# ---- two count columns under family = "auto" ------------------------------------

# a data object carrying exactly two count columns is refused, naming both
# readings, as the matrix and formula doors refuse the same pair; three or
# more stay multinomial, and a stated family is taken
pairData <- dbarts::dbartsData(x, counts = cbind(k = 1:n %% 4L, f = 3L))
for (autoFamily in list(NULL, "auto")) {
  args <- c(
    list(pairData, control = control, n.trees = 5L),
    if (!is.null(autoFamily)) list(family = autoFamily)
  )
  expect_error(
    do.call(dbarts::dbarts, args),
    "family = \"auto\" leaves ambiguous - successes and failures need family = binomial; per-category counts need family = \"multinomial\"",
    fixed = TRUE
  )
}
expect_inherits(
  dbarts::dbarts(
    pairData,
    family = "multinomial",
    control = control,
    n.trees = 5L
  ),
  "dbartsSampler"
)
expect_inherits(
  dbarts::dbarts(
    pairData,
    family = binomial,
    control = control,
    n.trees = 5L
  ),
  "dbartsSampler"
)
expect_identical(
  dbarts::dbarts(
    dbarts::dbartsData(x, counts = cbind(1:n %% 4L, 3L, 2L)),
    control = control,
    n.trees = 5L
  )$model@family,
  "multinomial"
)

# ---- $setResponse on a multinomial sampler ------------------------------------

# the n x K counts, against a sampler built on them (the parity arms of
# test-multinomial-counts-mutation.R go further); a vector is refused
categoryCounts <- matrix(rpois(3L * n, 2), n, 3L)
storage.mode(categoryCounts) <- "integer"
otherCounts <- matrix(rpois(3L * n, 2), n, 3L)
storage.mode(otherCounts) <- "integer"
multinomialOf <- function(counts) {
  dbarts::dbarts(
    dbarts::dbartsData(x, counts = counts),
    family = "multinomial",
    control = control,
    n.trees = 5L
  )
}
fresh <- multinomialOf(otherCounts)
multinomial <- multinomialOf(categoryCounts)
multinomial$setResponse(otherCounts)
expect_identical(
  dbarts:::dataCounts(multinomial$data),
  dbarts:::dataCounts(fresh$data)
)
expect_identical(
  dbarts:::dataResponse(multinomial$data),
  dbarts:::dataResponse(fresh$data)
)
expect_identical(drawsOf(multinomial), drawsOf(fresh))
expect_error(
  multinomial$setResponse(as.double(otherCounts[, 1L])),
  paste0(
    "$setResponse: a multinomial sampler's response is the n x K count ",
    "matrix; a vector cannot say how each row's trials split among the ",
    "categories"
  ),
  fixed = TRUE
)
expect_error(
  multinomial$setCounts(otherCounts),
  "setCounts"
)
# the columns of a count matrix are matched to the categories by name where it
# names them all, so a reordered matrix never relabels a category
namedBy <- function(counts, names) {
  colnames(counts) <- names
  counts
}
categories <- c("p", "q", "r")
namedSampler <- function() multinomialOf(namedBy(categoryCounts, categories))
current <- function(sampler) dbarts:::dataCounts(sampler$data)
# in any order: the columns are put back in the sampler's order
reordered <- namedSampler()
reordered$setResponse(namedBy(otherCounts, categories)[, c("r", "p", "q")])
expect_identical(current(reordered), namedBy(otherCounts, categories))
expect_identical(colnames(current(reordered)), categories)
inOrder <- namedSampler()
inOrder$setResponse(namedBy(otherCounts, categories))
expect_identical(current(reordered), current(inOrder))
expect_identical(drawsOf(reordered), drawsOf(inOrder))
# a data frame names its columns, and is matched the same way
frameSampler <- namedSampler()
frameSampler$setResponse(as.data.frame(namedBy(otherCounts, categories))[c(
  2L,
  3L,
  1L
)])
expect_identical(current(frameSampler), namedBy(otherCounts, categories))
# a name the sampler lacks is refused by name, the sampler as it was
refused <- namedSampler()
expect_error(
  refused$setResponse(namedBy(otherCounts, c("p", "q", "z"))),
  "'counts' has the categories 'z' that the sampler lacks; its categories are 'p', 'q', 'r'",
  fixed = TRUE
)
expect_identical(current(refused), namedBy(categoryCounts, categories))
# no names: by position, the sampler's names written back
unnamed <- namedSampler()
unnamed$setResponse(otherCounts)
expect_identical(current(unnamed), namedBy(otherCounts, categories))
# a sampler with no names takes the matrix's
bare <- multinomialOf(categoryCounts)
expect_null(colnames(current(bare)))
bare$setResponse(namedBy(otherCounts, c("b", "a", "c")))
expect_identical(
  current(bare),
  namedBy(otherCounts, c("b", "a", "c"))
)
# some names, a repeated name, an empty one or an NA: refused, whatever the
# sampler holds
badNames <- list(
  c("p", "q", ""),
  c("p", "q", NA),
  c("p", "p", "q"),
  c(NA, NA, NA)
)
for (target in list(namedSampler(), multinomialOf(categoryCounts))) {
  for (names in badNames) {
    expect_error(
      target$setResponse(namedBy(otherCounts, names)),
      "'counts' must name all 3 columns with distinct category names, or none",
      fixed = TRUE,
      info = paste(names, collapse = ",")
    )
  }
}
# a sampler holding partial or repeated names (a hand-built data object): the
# matrix must carry its names in its places, or none
handBuilt <- multinomialOf(namedBy(categoryCounts, c("p", "p", "q")))
expect_error(
  handBuilt$setResponse(namedBy(otherCounts, c("q", "p", "p"))),
  "'counts' must carry the sampler's category names in their places, or none",
  fixed = TRUE
)
handBuilt$setResponse(namedBy(otherCounts, c("p", "p", "q")))
expect_identical(
  current(handBuilt),
  namedBy(otherCounts, c("p", "p", "q"))
)
handBuilt$setResponse(otherCounts)
expect_identical(
  current(handBuilt),
  namedBy(otherCounts, c("p", "p", "q"))
)
partial <- multinomialOf(namedBy(categoryCounts, c("p", "", "q")))
expect_error(
  partial$setResponse(namedBy(otherCounts, c("q", "p", "r"))),
  "'counts' must carry the sampler's category names in their places, or none",
  fixed = TRUE
)
partial$setResponse(namedBy(otherCounts, c("p", "", "q")))
expect_identical(current(partial), namedBy(otherCounts, c("p", "", "q")))
rm(partial)
# the category count is asked first
expect_error(
  namedSampler()$setResponse(namedBy(otherCounts[, 1:2], c("p", "q"))),
  "'counts' must have 3 categories",
  fixed = TRUE
)
rm(
  namedBy,
  categories,
  namedSampler,
  current,
  reordered,
  inOrder,
  frameSampler,
  refused,
  unnamed,
  bare,
  badNames,
  target,
  names,
  handBuilt
)
# updateScale is checked as on every other sampler, though a count response
# has no scale to take
for (updateScale in list("yes", NA)) {
  expect_error(
    multinomial$setResponse(otherCounts, updateScale = updateScale),
    "'updateScale' must be TRUE or FALSE",
    fixed = TRUE
  )
  expect_error(
    plain$setResponse(rep(0, n), updateScale = updateScale),
    "'updateScale' must be TRUE or FALSE",
    fixed = TRUE
  )
}

rm(
  n,
  x,
  control,
  binaryOf,
  binary,
  withCounts,
  binomialOf,
  drawsOf,
  trials,
  successes,
  counts,
  newSuccesses,
  newCounts,
  fresh,
  swapped,
  before,
  moreTrials,
  startDraws,
  m,
  xNew,
  trialsNew,
  successesNew,
  newData,
  replaced,
  negative,
  plain,
  categoryCounts,
  otherCounts,
  multinomialOf,
  multinomial,
  named,
  response,
  stored,
  linearOf,
  unrecorded,
  linearTrials,
  xLinear,
  linearSuccesses,
  linearData,
  linear,
  linearBinomial,
  linearFresh,
  linearSwapped,
  trialCenter,
  overCap,
  updateScale
)
