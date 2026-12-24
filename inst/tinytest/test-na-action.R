# The na.action surface (dec-B108): the front door takes a standard
# na.action whose default drops rows with a missing RESPONSE and keeps rows
# with missing predictors, on the formula path and on the matrix (x, y)
# pair alike; na.omit, na.exclude, na.fail and na.pass keep their base
# meaning; and what an "exclude"-class record dropped pads back through
# stats::naresid, so fitted() and residuals() are at the caller's own
# length.

set.seed(311L)
n <- 120L
x1 <- runif(n)
x2 <- runif(n)
y <- 2 * x1 + x2 + rnorm(n, 0, 0.25)

missingResponse <- c(4L, 17L, 98L)
missingPredictor <- c(9L, 42L)
y[missingResponse] <- NA_real_
x1[missingPredictor] <- NA_real_

df <- data.frame(x1 = x1, x2 = x2, y = y)
xMat <- cbind(x1 = x1, x2 = x2)

quick <- list(
  n.trees = 10L,
  n.samples = 15L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
fitFormula <- function(...) {
  do.call(dbarts::bart, c(list(y ~ x1 + x2, df), quick, list(...)))
}
fitMatrix <- function(...) {
  do.call(dbarts::bart, c(list(xMat, y), quick, list(...)))
}

kept <- n - length(missingResponse)
complete <- n - length(missingResponse) - length(missingPredictor)

# --- the default, on both paths --------------------------------------------

# the package default is exported and documented, and is the formal's own
# default on all three entry points
expect_true("na.keepPredictors" %in% getNamespaceExports("dbarts"))
for (entry in list(dbarts::bart, dbarts::dbarts, dbarts::dbartsData)) {
  expect_true("na.action" %in% names(formals(entry)))
  expect_identical(
    deparse(formals(entry)[["na.action"]]),
    "dbarts::na.keepPredictors"
  )
}
# 'missing' is retired outright: no formal, and no tombstone to reach
for (entry in list(
  dbarts::bart,
  dbarts::dbarts,
  dbarts::dbartsData,
  dbarts::xbart
)) {
  expect_false("missing" %in% names(formals(entry)))
}
expect_false(
  "missing" %in%
    vapply(
      dbarts:::dbartsTombstones,
      function(e) e$name,
      character(1L)
    )
)

dataFormula <- dbarts::dbartsData(y ~ x1 + x2, df, keep.data = FALSE)
dataMatrix <- dbarts::dbartsData(xMat, y)
for (data in list(dataFormula, dataMatrix)) {
  expect_equal(length(data@y), kept)
  expect_equal(nrow(data@x), kept)
  # the missing predictors that survived are still there to be routed
  expect_true(anyNA(data@x[, "x1"]))
  expect_inherits(data@na.action, "exclude")
  expect_equal(
    unclass(data@na.action),
    missingResponse,
    check.attributes = FALSE
  )
}
# the two paths keep the same rows
expect_equal(unname(dataFormula@y), unname(dataMatrix@y))

# --- the base functions keep their base meaning ----------------------------

for (build in list(
  function(...) dbarts::dbartsData(y ~ x1 + x2, df, ..., keep.data = FALSE),
  function(...) dbarts::dbartsData(xMat, y, ...)
)) {
  expect_equal(length(build(na.action = na.omit)@y), complete)
  expect_equal(length(build(na.action = na.exclude)@y), complete)
  expect_error(build(na.action = na.fail), "missing values")
  # na.pass keeps every row, and the response completeness check then
  # refuses the missing response, exactly as before this argument existed
  expect_error(build(na.action = na.pass), "response contains missing values")
  # na.omit records what it dropped, but its record pads nothing
  expect_inherits(build(na.action = na.omit)@na.action, "omit")
  expect_inherits(build(na.action = na.exclude)@na.action, "exclude")
}

# a complete data set loses no row and records nothing, under any of them
dfComplete <- data.frame(x1 = runif(n), x2 = x2, y = runif(n))
for (action in list(na.keepPredictors, na.omit, na.exclude, na.fail, na.pass)) {
  data <- dbarts::dbartsData(
    y ~ x1 + x2,
    dfComplete,
    na.action = action,
    keep.data = FALSE
  )
  expect_equal(length(data@y), n)
  expect_null(data@na.action)
}

# --- padding ---------------------------------------------------------------

# the default and na.exclude pad the training fits back to the caller's own
# row count; na.omit does not, which is na.omit's own contract
fitDefault <- fitFormula()
expect_equal(length(fitDefault$y), kept)
expect_equal(length(fitted(fitDefault)), n)
expect_equal(length(residuals(fitDefault)), n)
expect_true(all(is.na(fitted(fitDefault)[missingResponse])))
expect_false(any(is.na(fitted(fitDefault)[-missingResponse])))
expect_equal(length(fitDefault$yhat.train.mean), n)
# the test side never lost a row, so it never pads
fitTest <- fitFormula(test = df)
expect_equal(length(fitted(fitTest, sample = "test")), n)
# an interval keeps the padded row count too
expect_equal(nrow(fitted(fitDefault, ci.level = 0.9)), n)

fitOmit <- fitFormula(na.action = na.omit)
expect_equal(length(fitted(fitOmit)), complete)
fitExclude <- fitFormula(na.action = na.exclude)
expect_equal(length(fitted(fitExclude)), n)
expect_true(all(is.na(fitted(fitExclude)[sort(c(
  missingResponse,
  missingPredictor
))])))

# the matrix path pads identically
fitMatrixDefault <- fitMatrix()
expect_equal(length(fitted(fitMatrixDefault)), n)

# --- the shape a saved-fit consumer reads ----------------------------------

# insight's case: a data frame carrying NA in the response, fit at the
# default, whose fitted() is as long as the data
insightFrame <- data.frame(y = y, x1 = x1, x2 = x2)
insightFit <- do.call(
  dbarts::bart,
  c(list(y ~ x1 + x2, insightFrame), quick)
)
expect_equal(length(fitted(insightFit)), nrow(insightFrame))
expect_equal(length(insightFit$na.action), length(missingResponse))

# --- the legacy door -------------------------------------------------------

# bartBT keeps 0.9-34's row rule, na.omit, and takes no na.action of its own
expect_false("na.action" %in% names(formals(dbarts::bartBT)))
fitLegacy <- dbarts::bartBT(
  xMat,
  y,
  ndpost = 15L,
  nskip = 5L,
  ntree = 10L,
  nchain = 1L,
  nthread = 1L,
  verbose = FALSE
)
expect_equal(length(fitLegacy$y), complete)
expect_equal(length(fitted(fitLegacy)), complete)

# --- na.keepPredictors itself ----------------------------------------------

# a model frame with no response loses no row, whatever is missing in it
frameNoResponse <- stats::model.frame(
  ~ x1 + x2,
  df,
  na.action = dbarts::na.keepPredictors
)
expect_equal(nrow(frameNoResponse), n)
expect_null(attr(frameNoResponse, "na.action"))

# --- an amplitude basis follows the rows the na.action dropped -------------

# a forests = declaration's basis is validated against the caller's own row
# count and then restricted to whatever rows the fit kept, exactly as it is
# restricted by 'subset'; the na.action's drop is the same kind of
# restriction, on both interfaces and with no 'subset' in sight.
nBasis <- 40L
set.seed(88L)
aBasis <- runif(nBasis)
zBasis <- rbinom(nBasis, 1L, 0.5)
yBasis <- aBasis + zBasis * (1 + aBasis) + rnorm(nBasis, sd = 0.2)
droppedRow <- 7L
yBasis[droppedRow] <- NA_real_
dBasis <- data.frame(y = yBasis, a = aBasis, z = zBasis)
basisMatrix <- unname(cbind(1 - zBasis, zBasis))
basisFactor <- factor(zBasis)
keptBasis <- nBasis - 1L

basisControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 4L,
  n.burn = 2L,
  updateState = FALSE,
  seed = 7L
)

# formula path, no subset
formulaBasis <- dbarts::dbarts(
  y ~ a,
  dBasis,
  forests = list(forest(), forest(basis = ~z)),
  control = basisControl,
  n.trees = 5L
)
expect_equal(
  length(unname(model.response(model.frame(formulaBasis$data)))),
  keptBasis
)
expect_equal(nrow(dbarts:::dataBases(formulaBasis$data)[[2L]]), keptBasis)
expect_equal(
  dbarts:::dataBases(formulaBasis$data)[[2L]][, 1L],
  zBasis[-droppedRow]
)

# formula path, a factor basis at the caller's own row count
formulaBasisMatrix <- dbarts::dbarts(
  y ~ a,
  dBasis,
  forests = list(forest(), forest(basis = basisFactor)),
  control = basisControl,
  n.trees = 5L
)
expect_equal(nrow(dbarts:::dataBases(formulaBasisMatrix$data)[[2L]]), keptBasis)
expect_equal(
  unname(dbarts:::dataBases(formulaBasisMatrix$data)[[2L]]),
  unname(basisMatrix[-droppedRow, , drop = FALSE])
)
expect_identical(
  colnames(dbarts:::dataBases(formulaBasisMatrix$data)[[2L]]),
  colnames(stats::model.matrix(~ 0 + basisFactor))
)

# matrix path, the basis cut as the rows are
matrixBasis <- dbarts::dbarts(
  cbind(a = aBasis),
  yBasis,
  forests = list(forest(), forest(basis = basisFactor)),
  control = basisControl,
  n.trees = 5L
)$data
matrixBasis <- dbarts:::engineData(matrixBasis)
expect_equal(length(matrixBasis@y), keptBasis)
expect_equal(nrow(matrixBasis@x), keptBasis)
expect_equal(
  unname(matrixBasis@bases[[2L]]),
  unname(basisMatrix[-droppedRow, , drop = FALSE])
)

# and na.omit, which drops a further row for the missing predictor
aWithNA <- aBasis
aWithNA[13L] <- NA_real_
matrixBasisOmit <- dbarts::dbarts(
  dbarts::dbartsData(cbind(a = aWithNA), yBasis, na.action = na.omit),
  forests = list(forest(), forest(basis = basisFactor)),
  control = basisControl,
  n.trees = 5L
)$data
matrixBasisOmit <- dbarts:::engineData(matrixBasisOmit)
expect_equal(length(matrixBasisOmit@y), nBasis - 2L)
expect_equal(
  unname(matrixBasisOmit@bases[[2L]]),
  unname(basisMatrix[-sort(c(droppedRow, 13L)), , drop = FALSE])
)

# --- every row complete: the row selection is skipped, not run on an
# all-TRUE mask ---
# Nothing missing anywhere and na.pass over a missing predictor are the two
# ways every row survives the na.action. In both the selection is a copy of
# x, y, the weights and the offset that changes none of them, and x is the
# largest allocation ingestion makes; what reaches the data object must be
# exactly what the copying selection produced.
nCC <- 50000L
pCC <- 20L
xCC <- matrix(rep_len(c(0.1, 0.4, 0.7, 0.9), nCC * pCC), nCC, pCC)
colnames(xCC) <- paste0("v", seq_len(pCC))
yCC <- rep_len(c(0.1, 0.5, 0.9), nCC)
wCC <- rep_len(c(0.5, 1.5), nCC)
oCC <- rep_len(c(-0.1, 0.2), nCC)

dataCC <- dbarts::dbartsData(xCC, yCC, weights = wCC, offset = oCC)
expect_identical(dataCC@x, xCC)
expect_identical(dataCC@y, yCC)
expect_identical(dataCC@weights, wCC)
expect_identical(dataCC@offset, oCC)

xCCPass <- xCC
xCCPass[3L, 1L] <- NA_real_
dataCCPass <- dbarts::dbartsData(
  xCCPass,
  yCC,
  weights = wCC,
  offset = oCC,
  na.action = na.pass
)
expect_identical(dataCCPass@x, xCCPass)
expect_identical(dataCCPass@y, yCC)
expect_identical(dataCCPass@weights, wCC)
expect_identical(dataCCPass@offset, oCC)

# and the selection still runs when it has a row to drop
yCCMissing <- yCC
yCCMissing[5L] <- NA_real_
dataCCOmit <- dbarts::dbartsData(
  xCC,
  yCCMissing,
  weights = wCC,
  offset = oCC
)
expect_identical(dataCCOmit@x, xCC[-5L, , drop = FALSE])
expect_identical(dataCCOmit@y, yCC[-5L])
expect_identical(dataCCOmit@weights, wCC[-5L])
expect_identical(dataCCOmit@offset, oCC[-5L])

# the skip itself, in the heap high-water mark: the copy is one whole x, and
# ingestion's remaining transients are well under a second one
maxUsedMiB <- function() gc()[2L, "max used"] * 8 / 1048576
arrayMiB <- 8 * length(xCC) / 1048576
invisible(dbarts::dbartsData(xCC, yCC))
invisible(gc(reset = TRUE))
baseMiB <- maxUsedMiB()
invisible(gc(reset = TRUE))
dataCCPeak <- dbarts::dbartsData(xCC, yCC)
peakMiB <- maxUsedMiB()
expect_true(peakMiB - baseMiB < 2 * arrayMiB)

# ---- row names on the matrix route ----
# the na.action reads the rows by position, so a missing row name, which a
# logical subset holding NA writes, is no obstacle: 29 of 30 rows fit, as on
# the formula route
set.seed(312L)
xNamed <- matrix(runif(30L), dimnames = list(paste0("r", 1:30), "x"))
yNamed <- xNamed[, 1L] + rnorm(30L, 0, 0.25)
subsetNA <- c(TRUE, NA, rep(TRUE, 28L))
expect_identical(
  length(dbarts::dbartsData(xNamed, yNamed, subset = subsetNA)@y),
  29L
)
expect_identical(
  length(
    dbarts::dbartsData(
      y ~ x,
      data.frame(xNamed, y = yNamed),
      subset = subsetNA,
      keep.data = FALSE
    )@y
  ),
  29L
)
fitNamed <- do.call(
  dbarts::bart,
  c(list(xNamed, yNamed, subset = subsetNA), quick)
)
expect_identical(ncol(fitNamed$yhat.train), 29L)

# a row name that is itself missing, beside a missing response
xOneNA <- xNamed
rownames(xOneNA)[3L] <- NA
yOneNA <- yNamed
yOneNA[5L] <- NA
expect_identical(length(dbarts::dbartsData(xOneNA, yOneNA)@y), 29L)
fitOneNA <- do.call(dbarts::bart, c(list(xOneNA, yOneNA), quick))
expect_identical(ncol(fitOneNA$yhat.train), 29L)

rm(xNamed, yNamed, subsetNA, fitNamed, xOneNA, yOneNA, fitOneNA)

# ---- an integer subset holding NA ----
# read as lm reads it: the row the NA pads is dropped by the na.action and
# padded back under na.exclude, on the formula and matrix routes alike; an
# index past the data is still refused
set.seed(313L)
dSub <- data.frame(p = runif(20L), q = runif(20L))
dSub$y <- dSub$p + rnorm(20L, 0, 0.25)
xSub <- as.matrix(dSub[c("p", "q")])
iNA <- c(1:6, NA, 9:14)
expect_identical(nobs(lm(y ~ p + q, dSub, subset = iNA)), 12L)
expect_identical(
  length(
    dbarts::dbartsData(y ~ p + q, dSub, subset = iNA, keep.data = FALSE)@y
  ),
  12L
)
expect_identical(length(dbarts::dbartsData(xSub, dSub$y, subset = iNA)@y), 12L)
fitSub <- function(...) {
  do.call(dbarts::bart, c(list(...), quick, list(seed = 5L)))
}
for (route in list(list(y ~ p + q, dSub), list(xSub, dSub$y))) {
  withNA <- do.call(fitSub, c(route, list(subset = iNA)))
  without <- do.call(fitSub, c(route, list(subset = iNA[!is.na(iNA)])))
  expect_identical(withNA$yhat.train, without$yhat.train)
  excluded <- do.call(
    fitSub,
    c(route, list(subset = iNA, na.action = na.exclude))
  )
  expect_identical(length(fitted(excluded)), 13L)
  expect_true(is.na(fitted(excluded)[7L]))
  expect_error(
    do.call(fitSub, c(route, list(subset = c(1:6, 21L)))),
    pattern = "'subset' selects rows outside the data, which has 20 rows",
    fixed = TRUE
  )
}

rm(dSub, xSub, iNA, fitSub, route, withNA, without, excluded)

# na.action = NULL applies no action on both routes, as lm and model.frame
# read it: a missing response stops, where the formula route once fell back to
# the option's na.omit
for (route in list(
  list(df, "formula"),
  list(xMat, "matrix")
)) {
  args <- c(
    if (route[[2L]] == "formula") {
      list(y ~ x1 + x2, df)
    } else {
      list(route[[1L]], y)
    },
    quick,
    list(na.action = NULL)
  )
  expect_error(do.call(bart, args), "response contains missing values")
}
completeFrame <- df[-missingResponse, ]
expect_identical(
  length(
    do.call(
      bart,
      c(list(y ~ x1 + x2, completeFrame), quick, list(na.action = NULL))
    )$y
  ),
  n - length(missingResponse)
)
rm(route, args, completeFrame)

# --- xbart takes the same na.action, after its other formals ---
expect_identical(
  deparse(formals(dbarts::xbart)[["na.action"]]),
  "dbarts::na.keepPredictors"
)
xbartFormals <- names(formals(dbarts::xbart))
expect_identical(
  xbartFormals[(length(xbartFormals) - 2L):length(xbartFormals)],
  c("sigma", "na.action", "...")
)
xbartAt <- function(...) {
  dbarts::xbart(
    y ~ x1 + x2,
    ...,
    method = "k-fold",
    n.test = 5,
    n.reps = 1L,
    n.samples = 6L,
    n.burn = c(5L, 3L),
    n.trees = 5L,
    n.threads = 1L,
    seed = 17L
  )
}
# the default is the rule it was, rows with a missing predictor kept
expect_identical(
  xbartAt(df),
  xbartAt(df, na.action = dbarts::na.keepPredictors)
)
# na.omit tunes on the complete rows, as the fit does, as does cutting the
# frame beforehand
expect_identical(
  xbartAt(df, na.action = na.omit),
  xbartAt(df[complete.cases(df), ])
)
expect_false(identical(xbartAt(df, na.action = na.omit), xbartAt(df)))
expect_error(xbartAt(df, na.action = na.fail), "missing values")

# ---- a function of the caller's ----
# lm fits the values an na.action returns, and so does every formula fit here;
# the function meets the variables of the model and no column of bart's own
seenBy <- NULL
fillEvery <- function(object, ...) {
  seenBy <<- names(object)
  object[] <- lapply(object, function(column) {
    column[is.na(column)] <- mean(column, na.rm = TRUE)
    column * 1
  })
  object
}
filled <- data.frame(lapply(df, function(column) {
  ifelse(is.na(column), mean(column, na.rm = TRUE), column)
}))
sameDraws <- function(a, b) expect_identical(a$yhat.train, b$yhat.train)
sameDraws(
  fitFormula(na.action = fillEvery, seed = 5L),
  do.call(
    dbarts::bart,
    c(list(y ~ x1 + x2, filled), quick, list(seed = 5L))
  )
)
expect_identical(seenBy, c("y", "x1", "x2"))
expect_identical(xbartAt(df, na.action = fillEvery), xbartAt(filled))
expect_equal(
  model.frame(dbarts::dbarts(y ~ x1 + x2, df, na.action = fillEvery)$data)$y,
  filled$y
)
# a data object fits them too, and so do its later fits
object <- dbarts::dbartsData(y ~ x1 + x2, df, na.action = fillEvery)
expect_null(object@rows)
sameDraws(
  do.call(dbarts::bart, c(list(object), quick, list(seed = 5L))),
  do.call(
    dbarts::bart,
    c(list(dbarts::dbartsData(y ~ x1 + x2, filled)), quick, list(seed = 5L))
  )
)
dfKinds <- transform(df, kind = factor(rep(c("a", "b", "c"), n / 3)))
fillNumbers <- function(object, ...) {
  number <- vapply(object, is.numeric, NA)
  object[number] <- fillEvery(object[number])
  object
}
fitKinds <- function(data, ...) {
  do.call(
    dbarts::bart,
    c(list(kind ~ x1 + x2, data), quick, list(seed = 5L, ...))
  )
}
sameDraws(
  fitKinds(dfKinds, na.action = fillNumbers),
  fitKinds(transform(dfKinds, x1 = filled$x1))
)

# the rows a function keeps, in the order it gives them, are the data object's,
# whatever names it leaves them
completeRows <- which(complete.cases(df))
rowsOf <- function(na.action, ...) {
  dbarts::dbartsData(y ~ x1 + x2, df, na.action = na.action, ...)@rows
}
expect_identical(
  rowsOf(function(object, ...) object[complete.cases(object), ]),
  completeRows
)
renamed <- function(object) {
  rownames(object) <- NULL
  object
}
expect_identical(
  rowsOf(function(object, ...) renamed(object[complete.cases(object), ])),
  completeRows
)
expect_identical(
  rowsOf(function(object, ...) {
    renamed(na.omit(object)[rev(seq_along(completeRows)), ])
  }),
  rev(completeRows)
)
standard <- function(object) {
  object[] <- lapply(object, function(v) (v - mean(v)) / sd(v))
  object
}
renumbered <- function(object) {
  rownames(object) <- as.character(seq_len(nrow(object)))
  object
}
# with one predictor that is the second, by which this function sorts
expect_error(
  dbarts::dbartsData(y ~ x1, df, na.action = function(object, ...) {
    object <- na.omit(object)
    renamed(object[order(object[[2L]]), ])
  }),
  "cannot tell which rows 'na.action' returned"
)
# a fill that reads every column reads the row numbers the second time
byLm <- function(object, ...) {
  object <- renamed(object[!is.na(object$y), ])
  holes <- is.na(object$x1)
  fitted <- lm(x1 ~ ., replace(object, is.na(object), 0), subset = !holes)
  object$x1[holes] <- predict(
    fitted,
    replace(object, is.na(object), 0)[holes, ]
  )
  object
}
expect_identical(rowsOf(byLm), which(!is.na(df$y)))
# one that changes a value and sets the names again leaves the numbers
expect_identical(
  rowsOf(function(object, ...) {
    renamed(transform(na.omit(object), y = exp(y)))
  }),
  completeRows
)
# names a function keeps say the rows, whatever they are and whatever it does to
# the values, the row numbers with them; where it finds rows by their names, it
# finds others, or none, the second time
lagged <- function(object, ...) {
  object[-1L] <- lapply(object[-1L], function(v) c(NA, v[-length(v)]))
  object[-1L, ]
}
standardComplete <- function(object, ...) standard(na.omit(object))
without <- function(object, ...) {
  standard(object[!rownames(object) %in% c("5", "9"), ])
}
ours <- data.frame(y = sin(1:20), x1 = cos(1:20), x2 = sqrt(1:20))
rowsOfOurs <- function(na.action, data = ours) {
  dbarts::dbartsData(y ~ x1 + x2, data, na.action = na.action)@rows
}
expect_identical(rowsOfOurs(lagged), 2:20)
expect_identical(
  rowsOfOurs(standardComplete, transform(ours, x1 = replace(x1, 19:20, NA))),
  1:18
)
expect_identical(rowsOfOurs(without), (1:20)[-c(5L, 9L)])
expect_identical(
  rowsOfOurs(function(object, ...) standard(object[c("7", "3", "12"), ])),
  c(7L, 3L, 12L)
)
# as they do where it sets the names again, by the numbers under the given names
expect_identical(
  rowsOfOurs(function(object, ...) {
    renamed(object[!rownames(object) %in% c("5", "9"), ])
  }),
  (1:20)[-c(5L, 9L)]
)
# names put back on rows that were sorted are not those of the rows
putBack <- function(object, ...) {
  sorted <- object[order(object$x1), ]
  rownames(sorted) <- rownames(object)
  sorted
}
expect_identical(rowsOfOurs(putBack), order(ours$x1))
expect_equal(
  model.frame(dbarts::dbartsData(ours[-1L], ours$y, na.action = putBack)),
  model.frame(dbarts::dbartsData(ours[-1L], ours$y))
)
# a function that sorts by the names keeps them, though ours sort another way,
# and whatever it then does to the values
dates <- ours
row.names(dates) <- as.character(as.Date("2024-01-01") + 0:19)
expect_identical(
  rowsOfOurs(
    function(object, ...) lagged(object[order(rownames(object)), ]),
    dates
  ),
  2:20
)
expect_identical(
  rowsOfOurs(
    function(object, ...) {
      standard(object[order(as.integer(rownames(object))), ])
    },
    ours[20:1, ]
  ),
  20:1
)
# names that it sets again are not to be trusted, though they are given ones:
# the numbers tell, or nothing does
expect_error(
  rowsOfOurs(function(object, ...) renumbered(without(object))),
  "cannot tell which rows 'na.action' returned"
)
rNamed <- ours
row.names(rNamed) <- paste0("r", 1:20)
named <- function(change) {
  function(object, ...) {
    object <- change(object[order(object$x1), ])
    rownames(object) <- paste0("r", seq_len(nrow(object)))
    object
  }
}
expect_identical(
  rowsOfOurs(named(function(object) transform(object, y = exp(y))), rNamed),
  order(ours$x1)
)
expect_error(
  rowsOfOurs(named(standard), rNamed),
  "cannot tell which rows 'na.action' returned"
)
# the values of the call under the given names are those to compare
expect_identical(
  rowsOfOurs(function(object, ...) {
    object <- object[!rownames(object) %in% c("5", "9"), ]
    renamed(transform(object, y = exp(y)))
  }),
  (1:20)[-c(5L, 9L)]
)
# numbered last but one, and not as ranks are; and by na.omit's own rows
for (case in list(
  list(
    function(object) renamed(object[order(object[[2L]]), ]),
    completeRows[order(df$x1[completeRows])]
  ),
  list(function(object) replace(object, TRUE, lapply(object, rank)), NULL),
  list(function(object) with(object, data.frame(y, x1, x2)), NULL)
)) {
  expect_identical(
    rowsOf(function(object, ...) case[[1L]](na.omit(object))),
    if (is.null(case[[2L]])) completeRows else case[[2L]]
  )
}
# the names a function leaves as they are stand, also where they are "1" to "n"
expect_null(
  dbarts::dbartsData(
    y ~ x1 + x2,
    renamed(df[completeRows, ]),
    na.action = function(object, ...) standard(na.omit(object))
  )@rows
)
# rows that nothing tells stop
for (unknown in list(
  function(object) renamed(standard(object)),
  function(object) renamed(standard(object[order(object$y), ])),
  function(object) renumbered(standard(object)),
  # every column, the row numbers too, shifted or mirrored
  function(object) {
    renamed(replace(object, TRUE, lapply(object, `+`, 1))[-nrow(object), ])
  },
  function(object) {
    renamed(replace(
      object,
      TRUE,
      lapply(object, function(v) {
        max(v) + min(v) - v
      })
    ))
  },
  function(object) rbind(object, object)
)) {
  expect_error(
    rowsOf(function(object, ...) unknown(na.omit(object))),
    "cannot tell which rows 'na.action' returned"
  )
}
# by the last column, wherever the function finds it
byHalf <- function(object, ...) {
  do.call(rbind, split(object, object[[ncol(object)]] > 0.5))
}
expect_identical(rowsOf(byHalf, subset = completeRows), {
  completeRows[order(x2[completeRows] > 0.5)]
})
# a filled row that equals another is not taken for it
few <- data.frame(y = c(1, 1, 2, 3), x1 = c(0, NA, 1, 0), x2 = c(1, 1, 0, 1))
expect_null(
  dbarts::dbartsData(y ~ x1 + x2, few, na.action = function(object, ...) {
    as.data.frame(lapply(object, function(v) replace(v, is.na(v), 0)))
  })@rows
)
expect_identical(
  rowsOf(
    function(object, ...) object[complete.cases(object), ],
    subset = 100:11
  ),
  (100:11)[100:11 %in% completeRows]
)
# one that draws its values draws once
drawing <- function(object, ...) {
  object <- object[!is.na(object$y), ]
  holes <- is.na(object$x1)
  object$x1[holes] <- runif(sum(holes))
  object
}
set.seed(8L)
drawn <- model.frame(dbarts::dbartsData(y ~ x1 + x2, df, na.action = drawing))
after <- runif(1L)
set.seed(8L)
expect_equal(drawn$x1[is.na(df$x1[!is.na(df$y)])], runif(2L))
expect_identical(after, runif(1L))

# a column returned as another class is fitted as that class, where lm reads a
# numeric column returned as a factor by its codes
halves <- function(object, ...) {
  object$x1 <- factor(
    ifelse(is.na(object$x1), "none", ifelse(object$x1 > 0.5, "high", "low"))
  )
  object[!is.na(object$y), ]
}
inHalves <- halves(df[c("y", "x1", "x2")])
asHalves <- fitFormula(na.action = halves, seed = 5L, keepTrees = TRUE)
byHand <- do.call(
  dbarts::bart,
  c(list(y ~ x1 + x2, inHalves), quick, list(seed = 5L, keepTrees = TRUE))
)
sameDraws(asHalves, byHand)
expect_identical(
  unname(predict(asHalves, inHalves[1:9, ])),
  unname(predict(byHand, inHalves[1:9, ]))
)
halvesKinds <- transform(dfKinds, x1 = halves(transform(df, y = 0))$x1)
sameDraws(
  fitKinds(dfKinds, na.action = function(object, ...) {
    object$x1 <- halvesKinds$x1
    object
  }),
  fitKinds(halvesKinds)
)
# a factor's levels are the ones returned, and it may come back as text
dfLevels <- transform(
  df,
  y = filled$y,
  x1 = factor(dfKinds$kind, c("d", "c", "b", "a"))
)
for (to in list(droplevels, as.character)) {
  sameDraws(
    do.call(
      dbarts::bart,
      c(
        list(y ~ x1 + x2, dfLevels),
        quick,
        list(seed = 5L, na.action = function(object, ...) {
          object$x1 <- to(object$x1)
          object
        })
      )
    ),
    do.call(
      dbarts::bart,
      c(
        list(y ~ x1 + x2, transform(dfLevels, x1 = to(x1))),
        quick,
        list(seed = 5L)
      )
    )
  )
}

# on the matrix interface it is given the response, each predictor, the weights
# and the offset, and the fit uses what it returns
own <- function(x, y, ..., seed = 5L) {
  do.call(dbarts::bart, c(list(x, y, ...), quick, list(seed = seed)))
}
halve <- function(object, ...) {
  for (j in seq_along(object)) {
    if (is.numeric(object[[j]])) {
      object[[j]][is.na(object[[j]])] <- 0.5
    }
  }
  object
}
xWhole <- cbind(a = ppoints(40L), b = rep_len(c(0.2, 0.9, 0.4), 40L))
yWhole <- xWhole[, 1L] + rep_len(c(0.1, -0.2, 0.15, 0), 40L)
xHoled <- replace(xWhole, 3L, NA)
yHoled <- replace(yWhole, 7L, NA)
seenBy <- NULL
invisible(own(
  data.frame(xHoled, y = 1, row.names = paste0("r", 1:40)),
  yHoled,
  weights = yHoled^2,
  offset = yWhole,
  subset = 2:30,
  na.action = function(object, ...) {
    seenBy <<- object
    halve(object)
  }
))
expect_identical(
  names(seenBy),
  c("y", "a", "b", "y.1", "(weights)", "(offset)")
)
expect_identical(row.names(seenBy), paste0("r", 2:30))
expect_identical(unname(model.response(seenBy)), yHoled[2:30])

toFactor <- function(object, ...) {
  object$a <- factor(ifelse(is.na(object$a), "none", object$a > 0.5))
  object
}
toMatrix <- function(object, ...) {
  object <- halve(object)
  object$a <- cbind(p = object$a, q = object$a^2)
  object
}
xFilled <- replace(xWhole, 3L, 0.5)
yFilled <- replace(yWhole, 7L, 0.5)
frameOf <- function(x) data.frame(x, kind = rep_len(c("u", "v", "w"), 40L))
for (case in list(
  list(halve, list(xHoled, yHoled), list(xFilled, yFilled)),
  list(halve, list(unname(xHoled), yWhole), list(unname(xFilled), yWhole)),
  list(halve, list(xHoled[, 1L], yWhole), list(xFilled[, 1L], yWhole)),
  list(halve, list(frameOf(xHoled), yHoled), list(frameOf(xFilled), yFilled)),
  list(
    halve,
    list(xHoled, yWhole, weights = yHoled^2, offset = yHoled),
    list(
      xFilled,
      yWhole,
      weights = replace(yWhole^2, 7L, 0.5),
      offset = yFilled
    )
  ),
  # one function for both copies of a row
  list(
    halve,
    list(xHoled, yHoled, subset = c(1:30, 1:9)),
    list(xFilled, yFilled, subset = c(1:30, 1:9))
  ),
  # by name, by class and by shape
  list(
    function(object, ...) transform(object, a = ifelse(is.na(a), 0.5, a)),
    list(xHoled, yWhole),
    list(xFilled, yWhole)
  ),
  list(
    toFactor,
    list(xHoled, yWhole),
    list(toFactor(data.frame(xHoled)), yWhole)
  ),
  list(
    toMatrix,
    list(xHoled, yWhole),
    list(toMatrix(data.frame(xHoled)), yWhole)
  )
)) {
  sameDraws(
    do.call(own, c(case[[2L]], na.action = case[[1L]])),
    do.call(own, case[[3L]])
  )
}
# a name that is blank, or one the frame has for something else, is no other's
for (name in list(NA, "", "(weights)", "(offset)", "y")) {
  named <- function(x) {
    colnames(x)[1L] <- name
    x
  }
  sameDraws(
    own(named(xHoled), yHoled, na.action = halve),
    own(named(xFilled), yFilled)
  )
}
# levels in another order are the function's
turned <- function(object, ...) {
  object$kind <- factor(object$kind, levels = c("w", "u", "v"))
  object
}
kinds <- transform(frameOf(xWhole), kind = factor(kind))
expect_identical(
  model.frame(dbarts::dbartsData(kinds, yWhole, na.action = turned))$kind,
  turned(kinds)$kind
)
# a response still missing in a row that was kept is refused
expect_error(
  own(xWhole, replace(yWhole, 7:8, NA), na.action = function(object, ...) {
    object[-7L, ]
  }),
  "response contains missing values"
)
# a basis takes the values of the column it names
basisFit <- function(...) {
  sampler <- dbarts::dbarts(
    ...,
    forests = list(forest(), forest(basis = "a")),
    control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L),
    seed = 1L
  )
  sampler$run(2L, 3L)$train
}
expect_identical(
  basisFit(xHoled, yWhole, na.action = halve),
  basisFit(xFilled, yWhole)
)
tuned <- function(x, ...) {
  dbarts::xbart(
    x,
    yWhole,
    ...,
    n.trees = 5L,
    n.samples = 4L,
    n.burn = c(3L, 1L),
    n.reps = 1L,
    n.threads = 1L,
    seed = 1L
  )
}
expect_identical(tuned(xHoled, na.action = halve), tuned(xFilled))
sampled <- model.frame(dbarts::dbarts(xHoled, yHoled, na.action = halve)$data)
expect_equal(unname(model.response(sampled)), yFilled)
# a row's missing values are counted as they are with a formula
twoMissing <- replace(xHoled, c(9L, 49L), NA)
for (x in list(twoMissing, as.data.frame(twoMissing))) {
  expect_identical(
    dbarts::dbartsData(x, yWhole, na.action = function(object, ...) {
      object[rowSums(is.na(object)) < 2L, ]
    })@rows,
    seq_len(40L)[-9L]
  )
}
# a sparse predictor is shown by its missing rows, and takes no value
if (requireNamespace("Matrix", quietly = TRUE)) {
  sparse <- methods::as(Matrix::Matrix(xHoled, sparse = TRUE), "CsparseMatrix")
  holding <- data.frame(b = replace(xWhole[, 2L], 5L, NA))
  holding$s <- methods::as(sparse[, 1L, drop = FALSE], "sparseVector")
  for (case in list(list(sparse, "x"), list(holding, "s"))) {
    expect_error(
      own(case[[1L]], yWhole, na.action = halve),
      paste0("changed values of '", case[[2L]], "', which is sparse")
    )
  }
  sameDraws(
    own(sparse, yHoled, na.action = function(object, ...) {
      object$y <- halve(object["y"])$y
      object[!is.na(object$x), ]
    }),
    own(sparse[-3L, ], yFilled[-3L])
  )
}
# rows that 'subset' repeats or pads have one place in x and y
for (case in list(
  list(c(1:30, 1:9), function(object, ...) {
    object$a[is.na(object$a)] <- c(0.1, 0.2)
    object
  }),
  list(c(1:9, NA), halve)
)) {
  expect_error(
    own(xHoled, yWhole, subset = case[[1L]], na.action = case[[2L]]),
    "'subset' repeats rows or has missing values"
  )
}
holed <- list(x = xHoled, y = yHoled)
handFilled <- list(x = replace(xWhole, 3L, 0.5), y = replace(yWhole, 7L, 0.5))
sameDraws(
  own(y ~ x, holed, na.action = halve),
  own(y ~ x, handFilled)
)
# the columns are taken by name
sameDraws(
  own(y ~ x, holed, na.action = function(object, ...) halve(object)[2:1]),
  own(y ~ x, handFilled)
)
sameDraws(own(xWhole, yWhole, na.action = halve), own(xWhole, yWhole))
# the rows are the ones the function kept, with a record or without, under
# names set again or not
gone <- c(3L, 7L)
unnamed <- function(object) {
  row.names(object) <- NULL
  object
}
complete <- function(object, ...) object[complete.cases(object), ]
later <- function(object, ...) unnamed(complete(object)[-(1:5), ])
renamed <- function(object, ...) {
  object <- later(object)
  attr(object, "row.names") <- as.character(seq_len(nrow(object)))
  object
}
for (drops in list(
  function(object, ...) na.omit(object),
  complete,
  function(object, ...) unnamed(na.omit(object)),
  function(object, ...) unnamed(complete(object)),
  function(object, ...) as.data.frame(lapply(complete(object), `*`, 1)),
  function(object, ...) complete(object)[38:1, ]
)) {
  sameDraws(
    own(xHoled, yHoled, na.action = drops),
    own(xWhole[-gone, ], yWhole[-gone])
  )
}
# row names that are numbers may be the data's own or set again as text
pulledIn <- function(object) {
  object[] <- lapply(object, function(v) {
    pmin(pmax(v, sort(v)[3L]), sort(v)[36L])
  })
  object
}
numberNamed <- data.frame(xHoled, y = yHoled, row.names = c(21:40, 1:20))
numberFilled <- data.frame(
  xWhole,
  y = yWhole,
  row.names = row.names(numberNamed)
)[-gone, ]
for (case in list(
  list(
    function(object, ...) {
      row.names(object) <- as.character(1:40)
      complete(object)
    },
    numberFilled
  ),
  list(
    function(object, ...) as.data.frame(as.matrix(complete(unnamed(object)))),
    numberFilled
  ),
  list(
    function(object, ...) {
      object <- complete(object)
      standard(object[order(object$y), ])
    },
    standard(numberFilled)
  ),
  list(
    function(object, ...) pulledIn(complete(object)),
    pulledIn(numberFilled)
  )
)) {
  sameDraws(
    own(numberNamed[1:2], numberNamed$y, na.action = case[[1L]]),
    own(case[[2L]][1:2], case[[2L]]$y)
  )
}
# the record is na.omit's
for (drops in list("na.omit", complete, renamed)) {
  expect_identical(
    own(xWhole, replace(yWhole, 1:7, NA), na.action = drops)$na.action[1:5],
    own(xWhole, replace(yWhole, 1:7, NA), na.action = na.omit)$na.action[1:5]
  )
}
lastMissing <- replace(yWhole, 38L, NA)
for (drops in list(later, renamed)) {
  sameDraws(
    own(xWhole, lastMissing, na.action = drops),
    own(xWhole[-c(1:5, 38L), ], yWhole[-c(1:5, 38L)])
  )
}
expect_error(
  own(xWhole, yHoled, na.action = function(object, ...) {
    complete(object)[c(1L, 1:20), ]
  }),
  "cannot tell which rows"
)
expect_error(
  own(xWhole, yHoled, na.action = function(object, ...) object[0L, ]),
  "dropped every row"
)
expect_error(
  own(xWhole, yHoled, na.action = function(object, ...) {
    transform(object, d = 1)
  }),
  "must return the columns it is given, 'y', 'a', 'b', and no others"
)

# every family fits the values and records the rows dropped where the function
# does not, so what the fit holds is cut with them
kindOf <- rep_len(c("p", "q", "r"), 40L)
countsOf <- cbind(p = rep_len(1:4, 40L), q = rep_len(3:1, 40L), r = 2L)
timesOf <- cbind(rep_len(1:5, 40L), rep_len(c(1, 1, 0), 40L))
shift <- cbind(sin(1:40), cos(1:40), 0)
colnames(shift) <- c("p", "q", "r")
cutRows <- function(v) if (length(dim(v)) == 2L) v[-gone, ] else v[-gone]
xTwo <- replace(xWhole, c(gone, 51L), NA)
xOne <- replace(xWhole, 51L, 0.5)
fillB <- function(object, ...) {
  object$b[is.na(object$b)] <- 0.5
  object[!is.na(object$a), ]
}
for (case in list(
  list(timesOf, family = "aft"),
  list(
    data.frame(time = timesOf[, 1L], status = timesOf[, 2L] > 0),
    family = "aft"
  ),
  list(timesOf, family = "hazard"),
  list(countsOf, family = "multinomial"),
  list(countsOf, family = "multinomial", offset = shift),
  list(factor(kindOf), family = "multinomial"),
  list(factor(kindOf), family = "multinomial", offset = shift),
  list(countsOf[, 1:2], family = "binomial"),
  list(ifelse(yWhole > 0.5, yWhole, 0), family = "hurdle.lognormal")
)) {
  for (drops in list(fillB, function(object, ...) unnamed(fillB(object)))) {
    ours <- do.call(
      own,
      c(list(xTwo), case, na.action = drops, keepTrees = TRUE)
    )
    rowsCut <- case
    rowsCut[names(rowsCut) != "family"] <- lapply(
      rowsCut[names(rowsCut) != "family"],
      cutRows
    )
    alone <- do.call(own, c(list(xOne[-gone, ]), rowsCut, keepTrees = TRUE))
    # a hazard fit's new rows hold the period too
    newRows <- xWhole[1:4, ]
    if (case$family == "hazard") {
      newRows <- cbind(period = 1, newRows)
    }
    shifts <- if (!is.null(case$offset)) list(offset = shift[1:4, ])
    set.seed(3L)
    theirs <- do.call(predict, c(list(alone, newRows), shifts))
    set.seed(3L)
    expect_equal(do.call(predict, c(list(ours, newRows), shifts)), theirs)
    expect_equal(unname(ours$y), unname(alone$y))
    expect_equal(nobs(ours), nobs(alone))
    expect_equal(unname(fitted(ours)), unname(fitted(alone)))
    expect_equal(unname(residuals(ours)), unname(residuals(alone)))
  }
}
sameDraws(
  own(
    xWhole,
    countsOf,
    family = "multinomial",
    offset = replace(shift, 9L, NA),
    na.action = halve
  ),
  own(
    xWhole,
    countsOf,
    family = "multinomial",
    offset = replace(shift, 9L, 0.5)
  )
)
# the periods of a subject are its own rows: a function is not asked of them
expect_equal(
  own(xTwo, timesOf, family = "hazard", na.action = later)$yhat.train,
  own(
    xWhole[-c(1:7, 11L), ],
    timesOf[-c(1:7, 11L), ],
    family = "hazard"
  )$yhat.train
)

# bart's multinomial formula takes the values and the rows alike
kinds <- data.frame(xHoled, kind = kindOf, w = rep_len(1:2, 40L))
kinds$kind[7L] <- NA
toP <- function(object, ...) {
  object$kind[is.na(object$kind)] <- "p"
  object
}
multinomialOf <- function(...) own(kind ~ a + b, ..., family = "multinomial")
sameDraws(multinomialOf(kinds, na.action = toP), multinomialOf(toP(kinds)))
for (after in list(na.omit, complete, function(object) {
  unnamed(complete(object))
})) {
  ours <- multinomialOf(
    kinds,
    na.action = function(object, ...) after(toP(object)),
    weights = quote(w),
    offset = shift,
    subset = 2:35
  )
  alone <- multinomialOf(
    toP(kinds)[c(2L, 4:35), ],
    weights = quote(w),
    offset = shift[c(2L, 4:35), ]
  )
  sameDraws(ours, alone)
  expect_equal(unname(ours$y), unname(alone$y))
  expect_equal(unname(residuals(ours)), unname(residuals(alone)))
}
# the row numbers name the rows where the function set the names again
mixed <- c(seq(2L, 40L, 2L), seq(39L, 1L, -2L))
relabeled <- function(object, ...) {
  row.names(object) <- NULL
  complete(object)
}
mixedKinds <- data.frame(xWhole, kind = kindOf)[mixed, ]
mixedKinds$kind[c(4L, 9L)] <- NA
for (filled in list(FALSE, TRUE)) {
  frame <- mixedKinds
  if (filled) {
    frame$a[6L] <- NA
  }
  ours <- multinomialOf(frame, na.action = function(object, ...) {
    object$a[is.na(object$a)] <- 0.5
    relabeled(object)
  })
  frame$a[is.na(frame$a)] <- 0.5
  alone <- multinomialOf(frame[-c(4L, 9L), ])
  sameDraws(ours, alone)
  expect_equal(unname(ours$y), unname(alone$y))
}
# as a reversed frame does on the matrix interface
sameDraws(
  own(xHoled, yHoled, na.action = function(object, ...) {
    relabeled(object[40:1, ])
  }),
  own(xWhole[-gone, ], yWhole[-gone])
)
# na.exclude's record pads the residuals
padded <- function(object, ...) na.exclude(object)
for (fit in list(
  own(xHoled, factor(kindOf), family = "multinomial", na.action = padded),
  own(
    kind ~ a + b,
    data.frame(xHoled, kind = kindOf),
    family = "multinomial",
    na.action = padded
  )
)) {
  expect_equal(unname(which(is.na(residuals(fit)[, 1L]))), 3L)
}
# a term that keeps its training values is coded with them on new rows; scale()
# comes back to the last digit there, as poly() does not
scaled <- own(
  kind ~ scale(a),
  data.frame(xWhole, kind = kindOf),
  family = "multinomial",
  keepTrees = TRUE
)
expect_equal(
  unname(predict(scaled, data.frame(xWhole[1:5, ]))),
  unname(scaled$yhat.train[, 1:5, ])
)

# the function is called once where its rows hold what the rows of their names
# held, or all of them in place, but for missing values; the second
# call is on the same random numbers and leaves the stream as the first did
calls <- 0L
counted <- function(action) {
  function(object, ...) {
    calls <<- calls + 1L
    action(object)
  }
}
callsOf <- function(action, data = holed, formula = y ~ x) {
  calls <<- 0L
  own(formula, data, na.action = counted(action))
  calls
}
narrow <- function(object) {
  stopifnot(ncol(object) == 2L)
  object
}
expect_equal(callsOf(na.omit), 1L)
squared <- function(object) transform(halve(object), y = y^2)
worded <- data.frame(xHoled, y = yHoled, row.names = paste0("r", 1:40))
expect_equal(callsOf(halve), 1L)
expect_equal(callsOf(function(object) unnamed(halve(object))), 1L)
expect_equal(callsOf(squared, worded, y ~ a + b), 3L)
expect_equal(callsOf(function(object) unnamed(complete(object))), 2L)
calls <- 0L
invisible(own(xHoled, yHoled, na.action = counted(complete)))
expect_equal(calls, 1L)
coarse <- data.frame(y = rep(0:1, 20L) + 0.5, x = rep(1:4, each = 10L))
someRows <- function(object, ...) unnamed(object[sample(nrow(object), 30L), ])
set.seed(4L)
expect_equal(callsOf(someRows, coarse), 2L)
after <- runif(1L)
set.seed(4L)
rowsDrawn <- sample(40L, 30L)
expect_identical(after, runif(1L))
set.seed(4L)
expect_identical(
  dbarts::dbartsData(
    y ~ x,
    coarse,
    na.action = someRows,
    keep.data = FALSE
  )@rows,
  rowsDrawn
)
expect_error(
  own(y ~ x, holed, na.action = function(object, ...) {
    unnamed(complete(halve(narrow(object)))[-1L, ])
  }),
  "cannot tell which rows"
)
set.seed(4L)
row.names(coarse) <- paste0("r", 1:40)
invisible(own(y ~ x, coarse, na.action = function(object, ...) {
  object <- narrow(object)
  object$x <- runif(40L)
  object
}))
after <- runif(1L)
set.seed(4L)
rowsDrawn <- runif(40L)
expect_identical(after, runif(1L))
