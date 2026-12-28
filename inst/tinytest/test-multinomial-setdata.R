# $setData on a multinomial sampler: the rows, and their number, change; the
# count matrix, or a factor of one trial per row, rides the data object,
# matched to the sampler's categories by name with both category offsets; the
# trees are kept, live splits move with a derived grid and the saved draws
# predict what they predicted. What the softmax cannot take is refused before
# anything moves.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(2026)
K <- 3L
p <- 3L
categories <- c("low", "mid", "high")
rowsOf <- function(n) {
  x <- matrix(runif(n * p), n, p, dimnames = list(NULL, paste0("x", 1:p)))
  eta <- cbind(2 * x[, 1L], 2 * x[, 2L] - 1, 0)
  prob <- exp(eta) / rowSums(exp(eta))
  trials <- sample.int(3L, n, replace = TRUE)
  counts <- t(vapply(
    seq_len(n),
    function(i) tabulate(sample.int(K, trials[i], TRUE, prob[i, ]), K),
    integer(K)
  ))
  dimnames(counts) <- list(NULL, categories)
  # not symmetric in the categories, and varying by row
  offset <- outer(seq_len(n) %% 5 / 10, c(0, 0.3, 1.2), "+")
  list(x = x, counts = counts, offset = offset)
}
d1 <- rowsOf(60L)
d2 <- rowsOf(45L)
x.test <- matrix(runif(12L * p), 12L, p, dimnames = list(NULL, colnames(d1$x)))
offset.test <- outer(seq_len(12L) %% 4 / 10, c(0.5, 0, -0.4), "+")
labels <- factor(
  categories[max.col(d1$counts, ties.method = "first")],
  levels = categories
)
# a missing value the new rows do not hold, so the twin needs the flags
d1$x[5L, 2L] <- NA

control <- dbartsControl(
  n.chains = 1L,
  n.samples = 6L,
  n.burn = 0L,
  n.threads = 1L,
  keepTrees = TRUE,
  updateState = FALSE,
  verbose = FALSE,
  seed = 11L
)
fromFactor <- function() {
  dbarts(d1$x, labels, family = "multinomial", control = control, n.trees = 8L)
}
data2 <- dbartsData(
  d2$x,
  counts = d2$counts,
  offset = d2$offset,
  test = x.test,
  offset.test = offset.test
)

# --- the twin: created on the new data object, given the state -------------
a <- fromFactor()
invisible(a$run(4L, 6L))
a$setData(data2)
a$storeState()
b <- new("dbartsSampler", a$control, a$model, a$data)
b$setState(a$state)
expect_identical(a$run(), b$run())

# --- the record ---------------------------------------------------------------
expect_identical(dim(a$run(0L, 3L)$train), c(45L, K, 3L))
expect_identical(dim(a$run(0L, 3L)$test), c(12L, K, 3L))
expect_identical(dbarts:::dataCounts(a$data), d2$counts)
expect_identical(
  dbarts:::dataResponse(a$data),
  as.double(rowSums(d2$counts))
)
expect_false(a$data@counts.as.factor)
expect_identical(dbarts:::dataCategoryOffset(a$data), d2$offset)
expect_identical(dim(a$predict(x.test, offset.test)), c(12L, K, 6L))
s <- fromFactor()
invisible(s$run(0L, 2L))
s$setData(s$data)
expect_true(s$data@counts.as.factor)

# --- column order: counts named in another order, with both offsets --------
permuted <- c(3L, 1L, 2L)
# dbartsData() lines the offsets up with the counts' own columns
dataPermuted <- dbartsData(
  d2$x,
  counts = d2$counts[, permuted],
  offset = d2$offset[, permuted],
  test = x.test,
  offset.test = offset.test[, permuted]
)
ordered <- fromFactor()
reordered <- fromFactor()
invisible(ordered$run(2L, 2L))
invisible(reordered$run(2L, 2L))
ordered$setData(data2)
reordered$setData(dataPermuted)
expect_identical(
  dbarts:::dataCounts(reordered$data),
  dbarts:::dataCounts(ordered$data)
)
expect_identical(reordered$run(), ordered$run())

# --- the saved draws, across another n and a grid that moves splits ---------
s <- fromFactor()
invisible(s$run(4L, 6L))
before <- s$predict(x.test, offset.test)
gridBefore <- s$data@cutPoints
s$setData(dbartsData(d2$x^2, counts = d2$counts))
expect_false(identical(s$data@cutPoints, gridBefore))
expect_identical(s$predict(x.test, offset.test), before)

# --- the same data back --------------------------------------------------------
s$storeState()
kept <- s$state
s$setData(s$data)
s$storeState()
expect_identical(s$state, kept)
expect_identical(s$predict(x.test, offset.test), before)

# --- a cleared category test offset leaves the test rows open ---------------
s <- dbarts(data2, family = "multinomial", control = control, n.trees = 8L)
s$setData(dbartsData(d1$x[-5L, ], counts = d1$counts[-5L, ], test = x.test))
expect_null(s$data@offset.category.test)
expect_null(dbarts:::dataCategoryOffset(s$data))
expect_silent(s$setTestPredictor(x.test[1:7, ]))
expect_identical(dim(s$run(0L, 2L)$test), c(7L, K, 2L))

# --- a save and load re-creates the new data --------------------------------
s <- fromFactor()
invisible(s$run(0L, 2L))
s$setData(data2)
s$storeState()
restored <- reloadOf(s)
expect_identical(dbarts:::dataCounts(restored$data), d2$counts)
expect_identical(dbarts:::dataCategoryOffset(restored$data), d2$offset)
expect_identical(restored$data@offset.category.test, offset.test)
expect_identical(
  restored$predict(x.test, offset.test),
  s$predict(x.test, offset.test)
)

# --- refusals, each before anything moves -------------------------------------
s <- fromFactor()
invisible(s$run(0L, 2L))
s$storeState()
stateBefore <- s$state
dataBefore <- s$data
refusedUntouched <- function(call, pattern) {
  message <- tryCatch(
    {
      call()
      ""
    },
    error = conditionMessage
  )
  expect_true(grepl(pattern, message, fixed = TRUE), info = message)
  expect_false(grepl("cannot fit", message, fixed = TRUE))
  s$storeState()
  expect_identical(s$state, stateBefore)
  expect_identical(s$data, dataBefore)
}
refusedUntouched(
  function() s$setData(dbartsData(d2$x, rowSums(d2$counts))),
  "which 'newData' does not; build it with dbartsData(x, counts = )"
)
# a logical names no category
refusedUntouched(
  function() s$setData(dbartsData(d2$x, labels[1:45] == labels[1L])),
  "which 'newData' does not; build it with dbartsData(x, counts = )"
)
# a label the sampler lacks is named
refusedUntouched(
  function() {
    s$setData(dbartsData(d2$x, factor(c(rep("low", 43L), "none", "mid"))))
  },
  "$setData: the response has the labels 'none' that the sampler lacks"
)
# a sampler built from an unnamed count matrix has no labels to match
unnamedCounts <- unname(d1$counts)
unnamedSampler <- dbarts(
  dbartsData(d1$x, counts = unnamedCounts),
  family = "multinomial",
  control = control,
  n.trees = 8L
)
unnamedSampler$storeState()
unnamedStateBefore <- unnamedSampler$state
unnamedDataBefore <- unnamedSampler$data
expect_error(
  unnamedSampler$setData(dbartsData(d2$x, factor(rep(categories, 15L)))),
  "records no category names",
  fixed = TRUE
)
unnamedSampler$storeState()
expect_identical(unnamedSampler$state, unnamedStateBefore)
expect_identical(unnamedSampler$data, unnamedDataBefore)
refusedUntouched(
  function() s$setData(dbartsData(d2$x, counts = d2$counts[, 1:2])),
  "$setData: 'counts' must have 3 categories"
)
renamed <- d2$counts
colnames(renamed)[2L] <- "middle"
refusedUntouched(
  function() s$setData(dbartsData(d2$x, counts = renamed)),
  "'middle'"
)
refusedUntouched(
  function() {
    s$setData(dbartsData(d2$x, counts = d2$counts, weights = rep(1.5, 45L)))
  },
  "whole numbers"
)
# one fractional weight among whole ones, checked on every row
refusedUntouched(
  function() {
    s$setData(dbartsData(
      d2$x,
      counts = d2$counts,
      weights = c(rep(1, 44L), 1.5)
    ))
  },
  "whole numbers"
)
# the cap reads the new rows' totals, not the old ones
heavy <- d2$counts
heavy[1L, ] <- c(600000L, 0L, 0L)
refusedUntouched(
  function() {
    s$setData(dbartsData(d2$x, counts = heavy, weights = rep(2, 45L)))
  },
  "row totals no larger than 1000000"
)
# a flat offset written into the slot, past dbartsData()'s own refusal
flat <- dbartsData(d2$x, counts = d2$counts)
flat@offset <- rnorm(45L)
refusedUntouched(
  function() s$setData(flat),
  "do not support a flat offset"
)
# a J < K matrix past the R checks is refused at the bridge, at both doors
short <- dbarts:::engineData(s$data)
short@counts <- short@counts[, 1:2]
refusedUntouched(
  function() {
    .Call(
      dbarts:::C_dbarts_bartcore_setData,
      s$getPointer(),
      short,
      "derive",
      "derive",
      "derive",
      NULL,
      NULL
    )
  },
  "$setData: multinomial counts must be an integer matrix of 60 observations"
)
refusedUntouched(
  function() {
    .Call(
      dbarts:::C_dbarts_bartcore_setCounts,
      s$getPointer(),
      d1$counts[, 1:2]
    )
  },
  "$setResponse: multinomial counts must be an integer matrix of 60"
)

# --- a factor data object, at both doors --------------------------------------
oneHot <- function(f) {
  counts <- vapply(
    categories,
    function(l) as.integer(f == l),
    integer(length(f))
  )
  dimnames(counts) <- list(NULL, categories)
  counts
}
# labels listed in another order than the sampler's categories, matched by name
labels2 <- factor(
  categories[max.col(d2$counts, ties.method = "first")],
  levels = rev(categories)
)
byLabel <- fromFactor()
byCount <- fromFactor()
invisible(byLabel$run(2L, 2L))
invisible(byCount$run(2L, 2L))
byLabel$setData(dbartsData(d2$x, labels2))
byCount$setData(dbartsData(d2$x, counts = oneHot(labels2)))
expect_identical(dbarts:::dataCounts(byLabel$data), oneHot(labels2))
expect_identical(dbarts:::dataResponse(byLabel$data), rep(1, 45L))
expect_true(byLabel$data@counts.as.factor)
expect_identical(byLabel$run(), byCount$run())
# a character response is labels too
byLabel$setData(dbartsData(d2$x, as.character(labels2)))
expect_identical(dbarts:::dataCounts(byLabel$data), oneHot(labels2))
# creation from a factor data object: its levels are the categories, and it
# builds the sampler the factor handed to dbarts() directly builds
viaData <- dbarts(
  dbartsData(d1$x, labels),
  family = "multinomial",
  control = control,
  n.trees = 8L
)
direct <- fromFactor()
expect_identical(
  dbarts:::dataCounts(viaData$data),
  dbarts:::dataCounts(direct$data)
)
expect_identical(viaData$data, direct$data)
expect_true(viaData$data@counts.as.factor)
expect_identical(viaData$run(), direct$run())
expect_identical(
  colnames(
    dbarts:::dataCounts(
      dbarts(
        dbartsData(d1$x, factor(labels, levels = rev(categories))),
        family = "multinomial",
        control = control,
        n.trees = 8L
      )$data
    )
  ),
  rev(categories)
)
# predictive draws are categories at both doors, as a factor response's are,
# and count vectors from a count matrix
for (sampler in list(viaData, byLabel)) {
  draws <- sampler$samplePriorPredictive(
    x.test = x.test,
    n.samples = 3L,
    type = "ppd"
  )
  expect_identical(dim(draws), c(3L, 12L))
  expect_true(all(draws %in% seq_len(K)))
}
expect_identical(
  dim(byCount$samplePriorPredictive(
    x.test = x.test,
    n.samples = 3L,
    type = "ppd"
  )),
  c(3L, 12L, K)
)
expect_error(
  dbarts(
    dbartsData(d1$x, factor(rep("low", 60L))),
    family = "multinomial",
    control = control,
    n.trees = 8L
  ),
  "requires a response with at least 2 levels"
)

# --- zero-trial rows warn once --------------------------------------------------
onceKeys <- dbarts:::onceWarnState
spent <- onceKeys[["multinomialZeroTrials"]]
onceKeys[["multinomialZeroTrials"]] <- NULL
emptied <- d2$counts
emptied[1:2, ] <- 0L
seen <- character()
withCallingHandlers(
  {
    s$setData(dbartsData(d2$x, counts = emptied))
    s$setData(dbartsData(d2$x, counts = emptied))
  },
  warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_identical(length(seen), 1L)
expect_true(grepl("zero trials (2 of 45)", seen, fixed = TRUE))
onceKeys[["multinomialZeroTrials"]] <- spent

# --- $setWeights: whole counts --------------------------------------------------
s <- fromFactor()
invisible(s$run(0L, 2L))
weights <- rep(c(1, 2, 3), 20L)
s$setWeights(weights)
expect_identical(model.frame(s$data)[["(weights)"]], weights)
expect_identical(dim(s$run(0L, 2L)$train), c(60L, K, 2L))
s$setWeights(weights, updateScale = TRUE)
expect_identical(model.frame(s$data)[["(weights)"]], weights)
# all ones are taken and run as a sampler with no weights; unit weights draw
# the same whether dropped or installed, so this pins only that they are taken
ones <- fromFactor()
none <- fromFactor()
ones$setWeights(rep(1, 60L))
expect_identical(ones$run(), none$run())
expect_error(s$setWeights(rep(1.5, 60L)), "whole numbers")
expect_error(
  s$setWeights(rep(.Machine$integer.max, 60L)),
  "row totals no larger than"
)
expect_identical(model.frame(s$data)[["(weights)"]], weights)

rm(a, b, s, ordered, reordered, restored, ones, none, byLabel, byCount)
rm(viaData, direct, sampler, draws)
