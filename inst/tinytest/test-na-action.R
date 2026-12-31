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

# it is called once, and what it returns is fitted: the rows and the values of
# lm's own model frame, in the order returned, whether they came back sorted,
# repeated, dropped, changed or under other names
renamed <- function(object) {
  rownames(object) <- NULL
  object
}
standard <- function(object) {
  object[] <- lapply(object, function(v) (v - mean(v)) / sd(v))
  object
}
complete <- function(object) object[complete.cases(object), ]
rebuiltFill <- function(object) {
  object <- lapply(object, function(v) {
    replace(v, is.na(v), mean(v, na.rm = TRUE))
  })
  as.data.frame(object, optional = TRUE)
}
returns <- list(
  dropped = complete,
  recorded = stats::na.omit,
  filled = fillEvery,
  rebuilt = function(object) rebuiltFill(object),
  sorted = function(object) object[order(object$x2), ],
  "sorted, unnamed" = function(object) renamed(object[order(object$x2), ]),
  changed = function(object) standard(complete(object)),
  "changed, unnamed" = function(object) renamed(standard(complete(object))),
  half = function(object) object[sample(nrow(object), nrow(object) %/% 2L), ],
  repeated = function(object) complete(object)[c(1L, 1:50, 7L), ],
  "repeated, unnamed" = function(object) {
    renamed(complete(object)[c(1L, 1:50, 7L), ])
  },
  twice = function(object) rbind(complete(object), complete(object)),
  lagged = function(object) {
    object[-1L] <- lapply(object[-1L], function(v) c(NA, v[-length(v)]))
    complete(object)
  },
  # names put back on sorted rows are believed
  "put back" = function(object) {
    sorted <- object[order(object$x2), ]
    rownames(sorted) <- rownames(object)
    sorted
  }
)
calls <- 0L
counted <- function(action) {
  function(object, ...) {
    calls <<- calls + 1L
    action(object)
  }
}
valuesOf <- function(frame) lapply(unname(as.list(frame)), as.vector)
# a response missing in a row that is kept is refused, by lm too
holed <- transform(df, y = filled$y, x2 = replace(x2, 90:92, NA))
beside <- transform(holed, w = seq_len(n) / n, o = sin(seq_len(n)))
for (name in names(returns)) {
  action <- counted(returns[[name]])
  asLm <- function(...) {
    set.seed(3L)
    stats::model.frame(y ~ x1 + x2, beside, ..., na.action = action)
  }
  doors <- list(
    formula = function() {
      dbarts::dbartsData(
        y ~ x1 + x2,
        beside,
        weights = w,
        offset = o,
        na.action = action
      )
    },
    matrix = function() {
      dbarts::dbartsData(
        as.matrix(beside[c("x1", "x2")]),
        beside$y,
        weights = beside$w,
        offset = beside$o,
        na.action = action
      )
    },
    frame = function() {
      dbarts::dbartsData(
        beside[c("x1", "x2")],
        beside$y,
        weights = beside$w,
        offset = beside$o,
        na.action = action
      )
    }
  )
  # lm's weights must not be negative
  if (startsWith(name, "changed")) {
    inner <- returns[[name]]
    action <- counted(function(object) {
      object <- inner(object)
      object[["(weights)"]] <- abs(object[["(weights)"]])
      object
    })
  }
  theirs <- asLm(weights = w, offset = o)
  for (door in names(doors)) {
    info <- paste(name, door)
    calls <- 0L
    set.seed(3L)
    ours <- doors[[door]]()
    expect_equal(calls, 1L, info = info)
    frame <- model.frame(ours)
    expect_equal(valuesOf(frame), valuesOf(theirs), info = info)
    if (!is.null(attr(theirs, "na.action"))) {
      expect_identical(
        attr(frame, "na.action"),
        attr(theirs, "na.action"),
        info = info
      )
    }
    if (door == "formula") {
      expect_identical(rownames(frame), rownames(theirs), info = info)
    }
  }
}

# every function that takes one calls it once, for every family
once <- function(expr) {
  calls <<- 0L
  force(expr)
  expect_equal(
    calls,
    1L,
    info = paste(deparse(substitute(expr)), collapse = "")
  )
}
twoKinds <- transform(filled, kind = rep_len(c("a", "b", "c"), n))
twoKinds$x1[c(3L, 9L)] <- NA
action <- counted(function(object) renamed(complete(object)))
of <- function(...) {
  invisible(do.call(dbarts::bart, c(list(...), quick, na.action = action)))
}
positive <- pmax(twoKinds$y - median(twoKinds$y), 0)
once(of(y ~ x1 + x2, twoKinds))
once(of(twoKinds[c("x1", "x2")], twoKinds$y))
once(of(kind ~ x1 + x2, twoKinds))
once(of(twoKinds[c("x1", "x2")], factor(twoKinds$kind)))
once(of(positive ~ x1 + x2, twoKinds, family = "hurdle.lognormal"))
once(of(twoKinds[c("x1", "x2")], positive, family = "hurdle.lognormal"))
times <- cbind(rep_len(1:3, n), 1)
once(of(twoKinds[c("x1", "x2")], times, family = "hazard"))
once(of(twoKinds[c("x1", "x2")], times, family = "aft"))
once(dbarts::dbarts(y ~ x1 + x2, twoKinds, na.action = action))
once(xbartAt(twoKinds, na.action = action))

# the rows of the data that a fit's rows are: those of the names kept, or that
# the function's record leaves where no value changed, and else not told
rowsOf <- function(na.action, ...) {
  data <- dbarts::dbartsData(y ~ x1 + x2, holed, na.action = na.action, ...)
  expect_equal(data@rows.total, if (is.null(data@rows)) NULL else n)
  data@rows
}
completeRows <- which(complete.cases(holed))
asAction <- function(change) function(object, ...) change(object)
expect_identical(rowsOf(asAction(complete)), completeRows)
expect_identical(
  rowsOf(asAction(function(object) standard(complete(object)))),
  completeRows
)
expect_identical(rowsOf(asAction(returns$sorted)), order(holed$x2))
expect_identical(rowsOf(asAction(complete), subset = 100:11), {
  (100:11)[100:11 %in% completeRows]
})
untold <- c(
  list(rebuiltFill),
  returns[c("sorted, unnamed", "changed, unnamed", "repeated", "twice")]
)
for (i in seq_along(untold)) {
  expect_true(all(is.na(rowsOf(asAction(untold[[i]])))), info = i)
}

# the row names make the record of the rows left out, or the function's own does,
# and with neither there is none
recordOf <- function(change) {
  dbarts::dbartsData(y ~ x1 + x2, holed, na.action = asAction(change))@na.action
}
expect_identical(recordOf(stats::na.omit), recordOf(complete))
expect_inherits(recordOf(complete), "omit")
expect_null(recordOf(returns[["changed, unnamed"]]))
expect_null(recordOf(returns$repeated))

# a new count of the rows as text is the names of the first ones; a record of the
# function's own is read where no name is left, if it is of as many rows as are
# gone
asText <- function(object) {
  rownames(object) <- as.character(seq_len(nrow(object)))
  object
}
recorded <- function(object, rows) {
  structure(object, na.action = structure(rows, class = "omit"))
}
backwards <- function(object) object[rev(seq_len(nrow(object))), ]
outRows <- setdiff(seq_len(n), completeRows)
placed <- list(
  "recorded, unnamed" = list(
    function(object) renamed(na.omit(object)),
    completeRows
  ),
  "recorded, as text" = list(
    function(object) asText(na.omit(object)),
    seq_along(completeRows)
  ),
  "wrong record, named" = list(
    function(object) recorded(complete(object), seq_along(outRows)),
    completeRows
  ),
  "recorded, more gone" = list(
    function(object) na.omit(object)[5:20, ],
    completeRows[5:20]
  ),
  "recorded, backwards" = list(
    function(object) backwards(na.omit(object)),
    rev(completeRows)
  ),
  "recorded, changed" = list(
    function(object) standard(na.omit(object)),
    completeRows
  ),
  "as text" = list(
    function(object) asText(complete(object)),
    seq_along(completeRows)
  ),
  "recorded, backwards, as text" = list(
    function(object) asText(backwards(na.omit(object))),
    seq_along(completeRows)
  ),
  "sorted, as text" = list(
    function(object) asText(object[order(object$x2)[-(1:3)], ]),
    seq_len(n - 3L)
  )
)
for (name in names(placed)) {
  change <- asAction(placed[[name]][[1L]])
  rows <- placed[[name]][[2L]]
  left <- setdiff(seq_len(n), rows)
  expect_identical(rowsOf(change), rows, info = name)
  expect_identical(
    recordOf(change),
    structure(left, names = rownames(holed)[left], class = "omit"),
    info = name
  )
}

# where a record is all that tells and a value is not where it was, the rows may be
# in another order: they are not told, while the record is the fit's
sortedAnew <- function(object) {
  object <- na.omit(object)
  renamed(object[order(object$x2), ])
}
for (change in list(
  sortedAnew,
  function(object) renamed(standard(na.omit(object)))
)) {
  expect_true(all(is.na(rowsOf(asAction(change)))))
  expect_identical(recordOf(change), recordOf(complete))
}

# what the function is not given is cut by the rows, where something tells them,
# and stops where nothing does
cannotTell <- paste(
  "cannot tell which rows 'na.action' returned;",
  "it should keep the row names"
)
dose <- seq_len(n) / n
shifts <- list(zero = dose, positive = dose / 2)
isPositive <- replace(positive, !complete.cases(holed), 1)
basisOf <- function(...) {
  sampler <- dbarts::dbarts(
    ...,
    forests = list(forest(), forest(basis = dose)),
    control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L)
  )
  as.double(dbarts:::dataBases(sampler$data)[[2L]])
}
zeroOf <- function(...) {
  fit <- do.call(
    dbarts::bart,
    c(
      list(...),
      quick,
      list(family = "hurdle.lognormal", offset = shifts, keepSampler = TRUE)
    )
  )
  as.double(dbarts:::dataOffset(fit$zero$fit$data))
}
holedFrame <- data.frame(y = isPositive, holed[c("x1", "x2")])
doors <- list(
  function(action) basisOf(y ~ x1 + x2, holed, na.action = action),
  function(action) basisOf(holed[c("x1", "x2")], holed$y, na.action = action),
  function(action) zeroOf(y ~ x1 + x2, holedFrame, na.action = action),
  function(action) zeroOf(holed[c("x1", "x2")], isPositive, na.action = action)
)
for (i in seq_along(doors)) {
  told <- function(change, rows) {
    expect_equal(doors[[i]](counted(change)), dose[rows], info = i)
  }
  told(returns$sorted, order(holed$x2))
  told(function(object) object[c(9:2, 30:60), ], c(9:2, 30:60))
  told(placed[["as text"]][[1L]], seq_along(completeRows))
  told(placed[["recorded, unnamed"]][[1L]], completeRows)
  # with no row gone and no value changed the rows are in their places
  told(renamed, seq_len(n))
  # nor where only missing values are filled in
  told(rebuiltFill, seq_len(n))
  # with na.omit's record of more rows than are left
  told(
    function(object) head(stats::na.omit(object), 30L),
    head(which(complete.cases(holed)), 30L)
  )
  for (change in list(
    function(object) rebuiltFill(object[order(object$x2), ]),
    function(object) standard(rebuiltFill(object)),
    function(object) renamed(na.omit(object)[-1L, ]),
    sortedAnew,
    returns[["sorted, unnamed"]],
    returns$repeated
  )) {
    expect_error(
      doors[[i]](asAction(change)),
      cannotTell,
      fixed = TRUE,
      info = i
    )
  }
}
# a function that changes values and leaves out the last rows keeps names that
# run from 1, and is believed as any other is
lastGone <- transform(
  holed,
  x1 = replace(filled$x1, n - 0:4, NA),
  x2 = filled$x2
)
for (door in list(
  function(action) basisOf(y ~ x1 + x2, lastGone, na.action = action),
  function(action) {
    basisOf(lastGone[c("x1", "x2")], lastGone$y, na.action = action)
  }
)) {
  for (drops in list(complete, na.omit)) {
    expect_equal(
      door(function(object) standard(drops(object))),
      dose[seq_len(n - 5L)]
    )
  }
}
# a basis on a predictor the function returned needs no rows; on anything else
# beside it, it does, and beside a data object as well
unnamed <- returns[["sorted, unnamed"]]
other <- dose
basisBy <- function(basis, ...) {
  sampler <- dbarts::dbarts(
    ...,
    forests = list(forest(), forest(basis = basis)),
    control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L)
  )
  as.double(dbarts:::dataBases(sampler$data)[[2L]])
}
spare <- transform(filled, spare = dose)
object <- dbarts::dbartsData(y ~ x1 + x2, spare, na.action = asAction(unnamed))
for (case in list(
  list(object),
  list(filled[c("x1", "x2")], filled$y, na.action = asAction(unnamed))
)) {
  by <- function(basis) do.call(basisBy, c(list(basis), case))
  expect_equal(by("x1"), filled$x1[order(filled$x2)])
  expect_error(by(quote(x1 * other)), cannotTell, fixed = TRUE)
  expect_error(by(dose), cannotTell, fixed = TRUE)
}
expect_error(basisBy("spare", object), cannotTell, fixed = TRUE)
# a K-column offset travels with the rows as a matrix, and is cut by them as a
# data frame
kindShift <- cbind(a = dose, b = 0, c = -dose)
shiftOf <- function(offset, change) {
  fit <- do.call(
    dbarts::bart,
    c(
      list(factor(kind) ~ x1 + x2, twoKinds, offset = offset),
      quick,
      list(na.action = asAction(change), keepSampler = TRUE)
    )
  )
  unname(dbarts:::dataCategoryOffset(fit$fit$data)[, 1L])
}
bothWays <- c(completeOf = "sorted, unnamed", repeats = "repeated")
for (name in bothWays) {
  change <- returns[[name]]
  numbered <- change(transform(twoKinds, at = seq_len(n)))$at
  expect_equal(shiftOf(kindShift, change), dose[numbered], info = name)
  expect_error(
    shiftOf(as.data.frame(kindShift), change),
    cannotTell,
    fixed = TRUE,
    info = name
  )
}
expect_equal(
  shiftOf(as.data.frame(kindShift), returns$sorted),
  dose[order(twoKinds$x2)]
)

# after rows came back sorted, repeated or without names, what the fit gives is
# that of the rows returned
for (name in c("sorted", "repeated", "sorted, unnamed", "changed, unnamed")) {
  change <- returns[[name]]
  returned <- change(filled)
  both <- lapply(
    list(
      list(y ~ x1 + x2, filled, na.action = asAction(change)),
      list(y ~ x1 + x2, returned)
    ),
    function(args) {
      do.call(dbarts::bart, c(args, quick, seed = 5L, keepTrees = TRUE))
    }
  )
  sameDraws(both[[1L]], both[[2L]])
  for (get in list(
    fitted,
    residuals,
    nobs,
    function(fit) fit$y,
    function(fit) {
      dbarts::extract(fit)
    },
    function(fit) predict(fit, filled[1:5, ])
  )) {
    expect_equal(get(both[[1L]]), get(both[[2L]]), info = name)
  }
}
# and na.exclude's record pads, whatever the order of the rows
padding <- function(object, ...) {
  object <- na.exclude(object)
  object[rev(seq_len(nrow(object))), ]
}
padFrame <- holed
row.names(padFrame) <- paste0("r", seq_len(n))
padded <- do.call(
  dbarts::bart,
  c(list(y ~ x1 + x2, padFrame, na.action = padding), quick)
)
paddedLm <- lm(y ~ x1 + x2, padFrame, na.action = padding)
expect_identical(is.na(residuals(padded)), is.na(residuals(paddedLm)))
expect_identical(names(residuals(padded)), names(residuals(paddedLm)))
# where the function then dropped or repeated rows, lm cannot pad: the names
# tell the rows left out, or none are padded
for (case in list(list(5:80, n), list(c(1L, 1:20), 21L))) {
  shorter <- do.call(
    dbarts::bart,
    c(
      list(y ~ x1 + x2, padFrame, na.action = function(object, ...) {
        na.exclude(object)[case[[1L]], ]
      }),
      quick
    )
  )
  values <- residuals(shorter)
  expect_equal(length(values), case[[2L]])
  if (length(values) == n) {
    expect_identical(
      names(values)[!is.na(values)],
      row.names(na.omit(padFrame))[5:80]
    )
  }
}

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
# a sparse predictor, or a sparse matrix of them, is given with every value
# written out, so a function makes of it what it makes of the same call's with
# the predictors dense, and refuses what it refuses there
if (requireNamespace("Matrix", quietly = TRUE)) {
  asSparse <- function(x) {
    methods::as(
      methods::as(Matrix::Matrix(x, sparse = TRUE), "CsparseMatrix"),
      "generalMatrix"
    )
  }
  returns <- function(rows, names = TRUE) {
    function(object, ...) {
      object <- halve(object)[rows, ]
      if (!names) {
        row.names(object) <- NULL
      }
      object
    }
  }
  holed <- replace(xWhole[, 2L], 5L, NA)
  holding <- data.frame(b = holed, s = xHoled[, 1L])
  sparseHolding <- holding["b"]
  sparseHolding$s <- methods::as(xHoled[, 1L], "sparseVector")
  whole <- NULL
  for (case in list(
    list(xHoled, asSparse(xHoled)),
    list(xHoled[, 1L, drop = FALSE], asSparse(xHoled[, 1L, drop = FALSE])),
    list(holding, sparseHolding)
  )) {
    for (action in list(
      halve,
      returns(40:1),
      returns(40:1, FALSE),
      returns(c(1L, 1:20, 2L)),
      function(object, ...) {
        whole <<- object
        object$a <- object$s <- NULL
        object
      }
    )) {
      outcomes <- lapply(case, function(x) {
        tryCatch(
          own(x, yHoled, na.action = action, sigest = 1)$yhat.train,
          error = conditionMessage
        )
      })
      expect_identical(outcomes[[2L]], outcomes[[1L]])
    }
  }
  expect_identical(whole$b, holding$b)
  expect_identical(whole$s, holding$s)
}
# rows that 'subset' repeats or pads are given and returned as they are
sameDraws(
  own(xHoled, yWhole, subset = c(1:30, 1:9), na.action = function(object, ...) {
    object$a[is.na(object$a)] <- c(0.1, 0.2)
    object
  }),
  own(replace(xWhole[c(1:30, 1:9), ], c(3L, 33L), c(0.1, 0.2)), {
    yWhole[c(1:30, 1:9)]
  })
)
sameDraws(
  own(xHoled, yWhole, subset = c(1:9, NA), na.action = halve),
  own(rbind(xFilled[1:9, ], 0.5), c(yWhole[1:9], 0.5))
)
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
  function(object, ...) as.data.frame(lapply(complete(object), `*`, 1))
)) {
  sameDraws(
    own(xHoled, yHoled, na.action = drops),
    own(xWhole[-gone, ], yWhole[-gone])
  )
}
sameDraws(
  own(xHoled, yHoled, na.action = function(object, ...) {
    complete(object)[38:1, ]
  }),
  own(xWhole[-gone, ][38:1, ], yWhole[-gone][38:1])
)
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
numbered <- function(object) {
  row.names(object) <- as.character(1:40)[-gone]
  object
}
for (case in list(
  list(
    function(object, ...) {
      row.names(object) <- as.character(1:40)
      complete(object)
    },
    numbered(numberFilled)
  ),
  list(
    function(object, ...) as.data.frame(as.matrix(complete(unnamed(object)))),
    numbered(numberFilled)
  ),
  list(
    function(object, ...) {
      object <- complete(object)
      standard(object[order(object$y), ])
    },
    standard(numberFilled[order(numberFilled$y), ])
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
# the record is na.omit's, made from the row names where the function left none
for (drops in list("na.omit", complete)) {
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
sameDraws(
  own(xWhole, yHoled, na.action = function(object, ...) {
    complete(object)[c(1L, 1:20), ]
  }),
  own(xWhole[c(1L, 1:6, 8:21), ], yWhole[c(1L, 1:6, 8:21)])
)
expect_error(
  own(xWhole, yHoled, na.action = function(object, ...) object[0L, ]),
  "dropped every row"
)
expect_error(
  own(xWhole, yHoled, na.action = function(object, ...) {
    transform(object, d = 1)
  }),
  "must return the columns it is given, but it added 'd'"
)
expect_error(
  own(xWhole, yHoled, na.action = function(object, ...) as.matrix(object)),
  "must return a data frame, but it returned an object of class \"matrix\""
)

# na.exclude's record pads also where the names were lost
unnamedPadding <- function(object, ...) {
  object <- na.exclude(object)
  row.names(object) <- NULL
  object
}
expect_equal(
  which(is.na(residuals(own(xWhole, yHoled, na.action = unnamedPadding)))),
  which(is.na(yHoled))
)
# a matrix's row names go with its rows
expect_identical(
  names(fitted(own(
    structure(xWhole, dimnames = list(paste0("r", 1:40), c("a", "b"))),
    yHoled,
    na.action = complete
  ))),
  paste0("r", which(!is.na(yHoled)))
)
# one offset for every row is no column of what the function is given, and
# weights of another length are refused as they are without one
sameDraws(
  own(xWhole, yHoled, offset = 0.5, na.action = complete),
  own(xWhole, yHoled, offset = 0.5)
)
expect_error(
  own(xWhole, yHoled, weights = 1:7, na.action = complete),
  "'weights' must have the same length as 'y'"
)
# rows all kept in their order are recorded as no rows
expect_null(dbarts::dbartsData(xWhole, yWhole, na.action = complete)@rows)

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
# whatever names the rows have
sameValues <- function(a, b) {
  expect_identical(unname(a$yhat.train), unname(b$yhat.train))
}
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
  sameValues(ours, alone)
  expect_equal(unname(ours$y), unname(alone$y))
  expect_equal(unname(residuals(ours)), unname(residuals(alone)))
}
# rows whose names the function set again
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
  sameValues(ours, alone)
  expect_equal(unname(ours$y), unname(alone$y))
}
# as in a reversed frame on the matrix interface
sameValues(
  own(xHoled, yHoled, na.action = function(object, ...) {
    relabeled(object[40:1, ])
  }),
  own(xWhole[-gone, ][38:1, ], yWhole[-gone][38:1])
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
# an offset by category goes with the rows, in a data frame as in a matrix
byKind <- cbind(ppoints(40L), 0, -1)
colnames(byKind) <- levels(factor(kindOf))
sameDraws(
  own(
    xHoled,
    factor(kindOf),
    family = "multinomial",
    offset = as.data.frame(byKind),
    na.action = padded
  ),
  own(
    xHoled,
    factor(kindOf),
    family = "multinomial",
    offset = byKind,
    na.action = na.exclude
  )
)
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

# what a caller's own na.action is not given goes with the rows it returned,
# also beside 'subset': a basis by the names
set.seed(11)
rowData <- data.frame(x1 = rnorm(60L), x2 = runif(60L))
rowData$y <- rnorm(60L)
rowData$x1[c(4L, 22L, 41L)] <- NA
beside <- rowData$x2 * 7
chosen <- c(50:12, 8L, 5L, 3L)
rowActions <- list(
  dropped = function(o) o[!is.na(o$x1), ],
  sorted = function(o) o[order(o$x2), ],
  changed = function(o) {
    o <- o[order(o$x2), ]
    o$x1[is.na(o$x1)] <- 0
    o[-(1:3), ]
  }
)
quiet <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
basisOf <- function(..., basis) {
  sampler <- dbarts::dbarts(
    ...,
    forests = list(forest(), forest(basis = basis)),
    control = quiet
  )
  as.double(dbarts:::dataBases(sampler$data)[[2L]])
}
periodsOf <- cbind(rep(1:3, 20L), 1)
for (action in rowActions) {
  returned <- action(rowData[chosen, ])
  from <- match(returned$x2, rowData$x2)
  expect_equal(
    basisOf(
      rowData[c("x1", "x2")],
      rowData$y,
      subset = chosen,
      na.action = action,
      basis = beside
    ),
    beside[from]
  )
  expect_equal(
    basisOf(
      rowData[c("x1", "x2")],
      periodsOf,
      family = "hazard",
      subset = chosen,
      na.action = function(o) action(cbind(o["y"], o[c("x1", "x2")])),
      basis = beside
    ),
    rep(beside[from], periodsOf[from, 1L])
  )
}
# a basis that names a predictor reads what was returned for it, on a formula,
# a matrix and a data object alike; any other variable goes by the rows
rescaled <- function(o) {
  o <- o[!is.na(o$x1), ]
  o <- o[order(o$x2), ]
  o$x2 <- 10 - 5 * o$x2
  o
}
unnamedRescaled <- function(o) {
  o <- rescaled(o)
  row.names(o) <- NULL
  o
}
returned <- rescaled(rowData)
from <- match(returned$y, rowData$y)
rowData$other <- beside
for (action in list(rescaled, unnamedRescaled)) {
  for (basis in list("x2", ~x2)) {
    expect_equal(
      basisOf(y ~ x1 + x2, rowData, na.action = action, basis = basis),
      returned$x2
    )
    expect_equal(
      basisOf(
        rowData[c("x1", "x2")],
        rowData$y,
        na.action = action,
        basis = basis
      ),
      returned$x2
    )
  }
  ofTerm <- dbarts::dbarts(
    y ~ forest(x1 + x2) + forest(x1, basis = x2),
    rowData,
    na.action = action,
    control = quiet
  )
  expect_equal(
    as.double(dbarts:::dataBases(ofTerm$data)[[2L]]),
    returned$x2
  )
}
expect_equal(
  basisOf(y ~ x1 + x2, rowData, na.action = rescaled, basis = ~ I(x2 * other)),
  returned$x2 * beside[from]
)
expect_equal(
  basisOf(
    y ~ x1 + x2,
    list2env(rowData, new.env()),
    na.action = rescaled,
    basis = ~ I(x2 * other)
  ),
  returned$x2 * beside[from]
)
expect_error(
  basisOf(
    y ~ x1 + x2,
    rowData,
    na.action = unnamedRescaled,
    basis = ~ I(x2 * other)
  ),
  "it should keep the row names, leave rows out with na.omit(), and not repeat",
  fixed = TRUE
)
# code computed across rows reads every row where the function changed none of
# the column, as with na.omit, and otherwise the rows it returned
dropOnly <- function(o) o[!is.na(o$x1), ]
inOrder <- function(o) {
  o <- dropOnly(o)
  o[order(o$x1), ]
}
rescaledSpread <- function(o) {
  o <- inOrder(o)
  o$x2 <- 10 - 5 * o$x2
  o
}
threePeriods <- cbind(rep(1:3, 20L), 1)
for (case in list(
  list(dropOnly, function(o, r) scale(o$x2)[match(r$y, o$y)]),
  list(inOrder, function(o, r) scale(o$x2)[match(r$y, o$y)]),
  list(rescaledSpread, function(o, r) as.vector(scale(r$x2)))
)) {
  returned <- case[[1L]](rowData)
  expected <- case[[2L]](rowData, returned)
  subjects <- match(returned$y, rowData$y)
  expect_equal(
    basisOf(
      y ~ x1 + x2,
      rowData,
      na.action = case[[1L]],
      basis = ~ scale(x2)
    ),
    expected
  )
  expect_equal(
    basisOf(
      rowData[c("x1", "x2")],
      rowData$y,
      na.action = case[[1L]],
      basis = ~ scale(x2)
    ),
    expected
  )
  expect_equal(
    basisOf(
      rowData[c("x1", "x2")],
      threePeriods,
      family = "hazard",
      na.action = case[[1L]],
      basis = ~ scale(x2)
    ),
    rep(expected, threePeriods[subjects, 1L])
  )
}
expect_equal(
  basisOf(
    y ~ x1 + x2,
    rowData,
    na.action = rescaledSpread,
    basis = ~ poly(x2, 1)
  ),
  as.vector(stats::poly(rescaledSpread(rowData)$x2, 1))
)
# one filled in is a value of the basis too, and one made a matrix is none
fillFirst <- function(o) {
  o$x1[is.na(o$x1)] <- 1
  o
}
expect_equal(
  basisOf(y ~ x1 + x2, rowData, na.action = fillFirst, basis = ~x1),
  replace(rowData$x1, is.na(rowData$x1), 1)
)
expect_error(
  basisOf(
    y ~ x1 + x2,
    rowData,
    na.action = function(o) {
      o$x2 <- scale(o$x2)
      o
    },
    basis = ~x2
  ),
  "cannot read 'x2' as 'na.action' returned it, a matrix"
)
withMatrix <- rowData[c("x1", "y")]
withMatrix$m <- cbind(a = rowData$x2, b = beside)
expect_equal(
  basisOf(y ~ x1 + m, withMatrix, na.action = dropOnly, basis = ~ I(m[, 1])),
  dropOnly(rowData)$x2
)
expect_error(
  basisOf(
    y ~ x1 + m,
    withMatrix,
    na.action = function(o) {
      o$m <- 2 * o$m
      dropOnly(o)
    },
    basis = ~ I(m[, 1])
  ),
  "cannot read 'm' as 'na.action' returned it, a matrix"
)
twoLevels <- rowData
twoLevels$late <- twoLevels$x2 > 0.5
expect_equal(
  basisOf(y ~ x1 + late, twoLevels, na.action = fillFirst, basis = ~late),
  basisOf(y ~ x1 + late, fillFirst(twoLevels), basis = ~late)
)
# one written as a predictor is, log(x2), is what was returned under that name,
# with the row names or without them
for (named in c(TRUE, FALSE)) {
  cubed <- function(o) {
    o <- dropOnly(o)
    o[["log(x2)"]] <- o[["log(x2)"]]^3
    if (!named) {
      row.names(o) <- NULL
    }
    o
  }
  expect_equal(
    basisOf(
      y ~ x1 + log(x2),
      rowData,
      na.action = cubed,
      basis = ~ log(x2)
    ),
    log(dropOnly(rowData)$x2)^3
  )
}
# and not changed by a change to x2, a predictor beside it
expect_equal(
  basisOf(
    y ~ x1 + x2 + log(x2),
    rowData,
    na.action = function(o) {
      o$x2 <- o$x2^3
      dropOnly(o)
    },
    basis = ~ log(x2)
  ),
  log(dropOnly(rowData)$x2)
)
# as is a factor of which only the order of the levels changed
twoLevels$group <- factor(ifelse(twoLevels$late, "b", "a"))
reversed <- function(o) {
  o$group <- factor(o$group, levels = c("b", "a"))
  fillFirst(o)
}
expect_equal(
  basisOf(y ~ x1 + group, twoLevels, na.action = reversed, basis = ~group),
  basisOf(y ~ x1 + group, reversed(twoLevels), basis = ~group)
)
# numbers of another type have not changed
twoLevels$count <- seq_len(60L)
expect_equal(
  basisOf(
    y ~ x1 + count,
    twoLevels,
    na.action = function(o) {
      o$count <- as.double(o$count)
      dropOnly(o)
    },
    basis = ~ scale(count)
  ),
  as.vector(scale(1:60))[!is.na(rowData$x1)]
)
# copies of a row that 'subset' made and the function told apart
apart <- function(o) {
  o <- fillFirst(o)
  o$x2 <- o$x2 + seq_len(nrow(o))
  o
}
expect_equal(
  basisOf(
    y ~ x1 + x2,
    rowData,
    subset = c(1:30, 1:9),
    na.action = apart,
    basis = ~x2
  ),
  apart(rowData[c(1:30, 1:9), ])$x2
)
expect_error(
  basisOf(
    y ~ x1 + x2,
    rowData,
    subset = c(1:30, 1:9),
    na.action = apart,
    basis = ~ I(x2 * other)
  ),
  "cannot tell which rows 'na.action' returned"
)
# a row taken twice is given the name "1.1", and where the data have a row of that
# name the copy is taken for it: names are believed, and the help says not to
# repeat rows
copies <- rowData[c(1L, 1:59), c("x1", "x2", "y")]
copies$x1 <- beside
expect_equal(row.names(copies)[1:3], c("1", "1.1", "2"))
expect_equal(
  basisOf(
    y ~ x1 + x2,
    transform(copies, x2 = seq_along(x2)),
    na.action = function(o) o[c(1L, 1L, 3:60), ],
    basis = beside
  ),
  beside
)
expect_equal(
  basisOf(
    y ~ x1 + x2,
    transform(copies, x2 = seq_along(x2)),
    na.action = function(o) o[60:1, ],
    basis = beside
  ),
  rev(beside)
)
# the record of a function's own na.exclude pads the periods of a hazard fit
hazardFit <- function(
  action,
  x = rowData[c("x1", "x2")],
  y = cbind(rep(1:4, 15L), rep(c(1, 1, 0), 20L))
) {
  fit <- dbarts::bart(
    x,
    y,
    family = "hazard",
    na.action = action,
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 1L,
    verbose = FALSE
  )
  list(fitted(fit), fit$na.action)
}
expect_equal(
  hazardFit(function(o) stats::na.exclude(o)),
  hazardFit(stats::na.exclude)
)
# which can have dropped more rows than its record, na.omit's, says
expect_equal(
  hazardFit(function(o) head(stats::na.omit(o), 20L))[[1L]],
  hazardFit(function(o) head(complete(o), 20L))[[1L]]
)
# and the rows are named and counted as on a formula where the names were lost
# or the record is of more rows than the function was given
if (requireNamespace("survival", quietly = TRUE)) {
  subjects <- rowData[c("x1", "x2")]
  subjects$time <- survival::Surv(rep(1:4, 15L), rep(c(1, 1, 0), 20L))
  for (action in list(
    function(o) {
      o <- stats::na.exclude(o)
      row.names(o) <- NULL
      o
    },
    function(o) stats::na.omit(o[rep(seq_len(nrow(o)), 2L), ])
  )) {
    expect_silent(
      onMatrix <- hazardFit(action, subjects[c("x1", "x2")], subjects$time)
    )
    onFormula <- hazardFit(action, time ~ x1 + x2, subjects)
    expect_identical(names(onMatrix[[1L]]), names(onFormula[[1L]]))
    expect_equal(onMatrix, onFormula)
  }
}
# a name such as "2.1" is a row's own where the row "2" is not there
ownName <- rowData
row.names(ownName)[2:3] <- c("2", "2.1")
ownName[2L, c("x1", "y")] <- NA
expect_identical(
  names(
    dbarts::dbartsData(y ~ x1, ownName, na.action = function(o) {
      o <- complete(o)
      o$x1 <- 2 * o$x1
      o
    })@na.action
  ),
  c("2", "4", "22", "41")
)
# a function is called as lm calls it, whatever attributes it has
calledFrom <- NULL
marked <- structure(
  function(o) {
    calledFrom <<- parent.frame()
    fillFirst(o)
  },
  taken = "mine"
)
for (data in list(rowData, NULL)) {
  calledFrom <- NULL
  made <- if (is.null(data)) {
    dbarts::dbartsData(rowData[c("x1", "x2")], rowData$y, na.action = marked)
  } else {
    dbarts::dbartsData(y ~ x1 + x2, data, na.action = marked)
  }
  expect_identical(calledFrom, globalenv())
  expect_equal(
    model.frame(made)$x1,
    replace(rowData$x1, is.na(rowData$x1), 1)
  )
}
if (requireNamespace("Matrix", quietly = TRUE)) {
  numbers <- ifelse(rowData$x2 > 0.5, 100 + 1:60, 0)
  numbers[c(5L, 20L)] <- NA
  wide <- cbind(p = numbers, q = (1:60) * (rowData$x2 < 0.5))
  rowData$s <- methods::as(numbers, "sparseVector")
  rowData$S <- methods::as(
    Matrix::Matrix(wide, sparse = TRUE),
    "CsparseMatrix"
  )
  predictorsOf <- function(...) {
    object <- dbarts:::resolveDataObject(dbarts::dbartsData(...))
    unname(as.matrix(dbarts:::dataPredictors(object)))
  }
  for (action in rowActions) {
    from <- match(action(rowData[chosen, ])$x2, rowData$x2)
    for (name in c("s", "S")) {
      expected <- if (name == "s") as.matrix(numbers) else unname(wide)
      expected <- expected[from, , drop = FALSE]
      ofFrame <- predictorsOf(
        rowData[c("x1", "x2", name)],
        rowData$y,
        subset = chosen,
        na.action = action
      )
      ofFormula <- predictorsOf(
        stats::reformulate(c("x1", "x2", name), "y"),
        rowData,
        subset = chosen,
        na.action = action
      )
      expect_equal(ofFrame[, -(1:2), drop = FALSE], expected, info = name)
      expect_equal(ofFormula[, -(1:2), drop = FALSE], expected, info = name)
    }
  }
  # a function has the values of the formula's variables where the formula has
  # them, and what it makes of them is fitted
  dense <- rowData[c("x1", "x2", "y")]
  dense$s <- numbers
  dense$k <- factor(ifelse(rowData$x2 < 0.2, "b", "a"))
  dense$k[9L] <- NA
  sparse <- dense
  sparse$s <- rowData$s
  sparse$k <- dbarts::sparseFactor(dense$k)
  given <- NULL
  impute <- function(v) {
    replace(v, is.na(v), sample(v[!is.na(v)], sum(is.na(v)), TRUE))
  }
  unnamed <- function(o) {
    row.names(o) <- NULL
    o
  }
  actions <- list(
    impute = function(o) {
      given <<- o
      o[] <- lapply(o, impute)
      o
    },
    permuted = function(o) unnamed(o[order(o$x2), ]),
    zeroed = function(o) {
      o$s <- replace(o$s, is.na(o$s) | o$s < 130, 0)
      unnamed(o[!is.na(o$k), ])
    },
    centered = function(o) {
      o$s <- o$s - mean(o$s, na.rm = TRUE)
      o$k <- factor(o$k, c("b", "a"))
      o[sample(60L, 60L, TRUE), ]
    },
    recast = function(o) {
      o$s <- cut(o$s, c(-1, 1, 130, 200))
      o$k <- as.integer(o$k)
      o
    },
    widened = function(o) {
      o$s <- cbind(u = o$s, v = 1)
      o
    },
    dropped = function(o) {
      o$s <- NULL
      o
    }
  )
  for (name in names(actions)) {
    for (door in list(
      function(data, ...) predictorsOf(y ~ x1 + s + x2 + k, data, ...),
      function(data, ...) {
        predictorsOf(data[c("x1", "s", "x2", "k")], data$y, ...)
      }
    )) {
      for (rows in list(1:60, c(NA, 50:3))) {
        outcomes <- lapply(list(dense, sparse), function(data) {
          set.seed(3)
          tryCatch(
            door(data, subset = rows, na.action = actions[[name]]),
            error = conditionMessage
          )
        })
        expect_identical(outcomes[[2L]], outcomes[[1L]], info = name)
      }
    }
  }
  stats::model.frame(y ~ x1 + s + x2 + k, dense, na.action = actions$impute)
  asLm <- given
  invisible(dbarts::dbartsData(
    y ~ x1 + s + x2 + k,
    sparse,
    na.action = actions$impute
  ))
  expect_identical(unclass(given)[1:5], unclass(asLm)[1:5])

  # it is stored sparse again where that takes less memory: below two thirds
  # of the values stored, or half of a factor's
  storedSparse <- function(x, ...) {
    object <- dbarts::dbartsData(x, rowData$y, ...)
    x <- dbarts:::dataPredictors(dbarts:::resolveDataObject(object))
    if (is.matrix(x)) rep_len(FALSE, ncol(x)) else x$map < 0L
  }
  few <- replace(numeric(60L), 1:6, NA)
  many <- replace(rep_len(c(0, 0, 2, 3, 0), 60L), 1L, NA)
  fill <- function(with) {
    function(o) {
      o[] <- lapply(o, function(v) replace(v, is.na(v), with))
      o
    }
  }
  columns <- data.frame(x1 = rowData$x2)
  columns$few <- methods::as(few, "sparseVector")
  columns$many <- methods::as(many, "sparseVector")
  shifted <- function(o) {
    o$few <- o$few + 1
    o$many <- pmax(o$many, 1)
    o
  }
  half <- function(o) o[c(1:8, 40:60), ]
  expect_identical(
    storedSparse(columns, na.action = fill(1)),
    c(FALSE, TRUE, TRUE)
  )
  expect_identical(
    storedSparse(columns, na.action = half),
    c(FALSE, TRUE, TRUE)
  )
  expect_identical(
    storedSparse(columns, na.action = shifted),
    c(FALSE, FALSE, FALSE)
  )
  holding <- function(stored) {
    function(o) {
      o$few <- rep(c(1, 0), c(stored, 60L - stored))
      o
    }
  }
  expect_true(storedSparse(columns, na.action = holding(39L))[2L])
  expect_false(storedSparse(columns, na.action = holding(40L))[2L])
  leveled <- data.frame(x1 = rowData$x2)
  leveled$f <- sparseFactor(
    factor(rep(c("a", "b"), c(50L, 10L))),
    reference = "a"
  )
  taking <- function(stored) {
    function(o) {
      o$f <- factor(rep(c("b", "a"), c(stored, 60L - stored)), c("a", "b"))
      o
    }
  }
  expect_true(storedSparse(leveled, na.action = taking(29L))[2L])
  expect_false(storedSparse(leveled, na.action = taking(30L))[2L])

  # which way it is stored moves the last digits of a fit alone
  y <- rowData$y
  asked <- function(data, action) {
    fit <- dbarts::bart(
      y ~ s + x1,
      data,
      na.action = action,
      n.trees = 10L,
      n.samples = 10L,
      n.burn = 5L,
      n.chains = 1L,
      n.threads = 1L,
      seed = 4L,
      verbose = FALSE
    )
    fit$yhat.train
  }
  own <- function(o) o[stats::complete.cases(o), ]
  for (stored in c(9L, 18L, 36L, 54L)) {
    ordinary <- data.frame(y = y, s = 0, x1 = seq_len(60L))
    ordinary$s[seq(1L, by = 7L, length.out = stored) %% 60L + 1L] <- 2 +
      seq_len(stored)
    ordinary$x1[3L] <- NA
    held <- ordinary
    held$s <- methods::as(ordinary$s, "sparseVector")
    expect_equal(asked(held, own), asked(ordinary, own), tolerance = 1e-9)
    expect_equal(
      asked(held, own),
      asked(held, stats::na.omit),
      tolerance = 1e-9
    )
  }
  block <- asSparse(cbind(few, few))
  held <- function(...) {
    object <- dbarts::dbartsData(block, rowData$y, ...)
    dbarts:::dataPredictors(dbarts:::resolveDataObject(object))
  }
  expect_true(inherits(held(na.action = fill(1)), "dgCMatrix"))
  expect_true(is.matrix(held(na.action = function(o) {
    o[-1L] <- lapply(o[-1L], function(v) replace(v, is.na(v) | v == 0, 1))
    o
  })))

  # nothing is written out for a function that only drops rows
  count <- quote(
    assign("written", globalenv()$written + 1L, globalenv())
  )
  assign("written", 0L, globalenv())
  for (name in c("denseColumn", "callNaAction")) {
    suppressMessages(trace(
      name,
      count,
      print = FALSE,
      where = asNamespace("dbarts")
    ))
  }
  complete <- transform(rowData["y"], x1 = 1:60)
  complete$s <- methods::as(replace(numbers, c(5L, 20L), 0), "sparseVector")
  for (action in list(
    dbarts::na.keepPredictors,
    stats::na.omit,
    stats::na.exclude,
    stats::na.pass,
    stats::na.fail,
    "na.omit",
    NULL
  )) {
    invisible(predictorsOf(y ~ x1 + s, complete, na.action = action))
    invisible(predictorsOf(complete[-1L], complete$y, na.action = action))
    invisible(predictorsOf(
      asSparse(cbind(complete$x1, 0)),
      complete$y,
      na.action = action
    ))
  }
  expect_identical(globalenv()$written, 0L)
  invisible(predictorsOf(y ~ x1 + s, complete, na.action = identity))
  expect_true(globalenv()$written > 0L)
  for (name in c("denseColumn", "callNaAction")) {
    suppressMessages(untrace(name, where = asNamespace("dbarts")))
  }
  rm(written, envir = globalenv())
}
