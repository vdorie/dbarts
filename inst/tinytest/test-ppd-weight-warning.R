# Predictive draws at rows that hold no weights, on a weighted fit, say they
# assume weight 1: test rows through extract() and fitted(), new data through
# predict(). Nothing is said at the fit, at "ev" or the other types, for an
# unweighted fit, or at training rows.

weightOne <- "predictive draws at rows with no weights assume weight 1"
columnOf <- function(where) {
  paste0(weightOne, "; add the column 'w' to '", where, "'")
}

set.seed(20261210)
n <- 60L
dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), w = runif(n, 1, 3))
dat$y <- dat$x1 + rnorm(n)
testNoW <- dat[1:8, c("x1", "x2")]
testWithW <- dat[1:8, c("x1", "x2", "w")]

fitWith <- function(...) {
  dbarts::bart(
    y ~ x1 + x2,
    dat,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.trees = 5L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE,
    ...
  )
}

# a weights column the test frame lacks: silent at the fit, named at "ppd"
expect_silent(fitColumn <- fitWith(test = testNoW, weights = w))
expect_null(fitColumn$weights.test)
expect_silent(extract(fitColumn, "ev", "test"))
expect_silent(extract(fitColumn, "bart", "test"))
expect_warning(
  extract(fitColumn, "ppd", "test"),
  columnOf("test"),
  fixed = TRUE
)
expect_warning(
  fitted(fitColumn, "ppd", "test"),
  columnOf("test"),
  fixed = TRUE
)
expect_silent(fitted(fitColumn, "ev", "test"))
# training rows are never told
expect_silent(extract(fitColumn, "ppd", "train"))
expect_silent(fitted(fitColumn, "ppd", "train"))
expect_silent(predict(fitColumn, type = "ppd"))
# new data: the column named where newdata lacks it, silent where it holds it
expect_warning(
  predict(fitColumn, testNoW, type = "ppd"),
  columnOf("newdata"),
  fixed = TRUE
)
expect_silent(predict(fitColumn, testNoW, type = "ev"))
expect_silent(predict(fitColumn, testWithW, type = "ppd"))
expect_silent(predict(fitColumn, testNoW, type = "ppd", weights = rep(1, 8L)))

# the test frame holds the column: nothing to say
expect_silent(fitHeld <- fitWith(test = testWithW, weights = w))
expect_silent(extract(fitHeld, "ppd", "test"))
expect_silent(fitted(fitHeld, "ppd", "test"))

# weights with no name to ask for read at no rows but the training rows', and the
# warning says that they are theirs
alone <- function(written) {
  paste0(
    weightOne,
    "; the fit's '",
    written,
    "' has values for the training rows alone"
  )
}
expect_silent(fitVector <- fitWith(test = testNoW, weights = dat$w))
expect_warning(
  extract(fitVector, "ppd", "test"),
  weightOne,
  fixed = TRUE
)
expect_identical(
  tryCatch(
    extract(fitVector, "ppd", "test"),
    warning = function(w) conditionMessage(w)
  ),
  alone("dat$w")
)
# as are those that go by the other rows
expect_warning(
  predict(fitWith(weights = w / mean(w)), testWithW, type = "ppd"),
  alone("w/mean(w)"),
  fixed = TRUE
)
expect_identical(
  tryCatch(
    predict(fitVector, testWithW, type = "ppd"),
    warning = function(w) conditionMessage(w)
  ),
  paste0(alone("dat$w"), ", so give predict 'weights'")
)
expect_silent(extract(fitVector, "ev", "test"))
expect_silent(extract(fitVector, "ppd", "train"))

# a matrix interface reads no test weights either, and says nothing at the fit
expect_silent(
  fitMatrix <- dbarts::bart(
    as.matrix(dat[, c("x1", "x2")]),
    dat$y,
    test = as.matrix(testNoW),
    weights = dat$w,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.trees = 5L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE
  )
)
expect_identical(
  tryCatch(
    extract(fitMatrix, "ppd", "test"),
    warning = function(w) conditionMessage(w)
  ),
  weightOne
)

# an unweighted fit has nothing to assume
expect_silent(fitPlain <- fitWith(test = testNoW))
expect_silent(extract(fitPlain, "ppd", "test"))
expect_silent(fitted(fitPlain, "ppd", "test"))
expect_silent(predict(fitPlain, testNoW, type = "ppd"))

# a weights expression of several columns the test frame lacks is not named,
# the fit not recording which of them the frame held
dat$v <- dat$w + 1
expect_silent(
  fitTwo <- dbarts::bart(
    y ~ x1 + x2,
    dat,
    test = testNoW,
    weights = w * v,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.trees = 5L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE
  )
)
expect_identical(
  tryCatch(
    extract(fitTwo, "ppd", "test"),
    warning = function(w) conditionMessage(w)
  ),
  weightOne
)
expect_identical(
  tryCatch(
    predict(fitTwo, testNoW, type = "ppd"),
    warning = function(w) conditionMessage(w)
  ),
  paste0(weightOne, "; add the columns 'w', 'v' to 'newdata'")
)
# newdata holding some of the columns is told only of the rest
expect_identical(
  tryCatch(
    predict(fitTwo, cbind(testNoW, w = dat$w[1:8]), type = "ppd"),
    warning = function(w) conditionMessage(w)
  ),
  paste0(weightOne, "; add the column 'v' to 'newdata'")
)
expect_silent(predict(
  fitTwo,
  cbind(testNoW, dat[1:8, c("w", "v")]),
  type = "ppd"
))

# a fit kept without its trees names the column too
expect_silent(
  fitLean <- dbarts::bart(
    y ~ x1 + x2,
    dat,
    test = testNoW,
    weights = w,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.trees = 5L,
    n.threads = 1L,
    verbose = FALSE
  )
)
expect_warning(
  extract(fitLean, "ppd", "test"),
  columnOf("test"),
  fixed = TRUE
)

# a weight that only marks rows in or out (probit, ordinal, nbinom) leaves a
# row's predictive draw as it is, so nothing is assumed and nothing is said
dat$count <- rpois(n, 3)
dat$mask <- rep(c(1, 1, 1, 0), length.out = n)
dat$cls <- factor(sample(1:3, n, TRUE), ordered = TRUE)
dat$bin <- as.integer(dat$y > 0)
maskedFit <- function(response, family) {
  dbarts::bart(
    stats::reformulate(c("x1", "x2"), response),
    dat,
    test = testNoW,
    weights = mask,
    family = family,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.trees = 5L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE
  )
}
for (spec in list(
  c("count", "nbinom"),
  c("cls", "ordinal"),
  c("bin", "probit")
)) {
  masked <- maskedFit(spec[1L], spec[2L])
  expect_silent(extract(masked, "ppd", "test"), info = spec[2L])
  expect_silent(predict(masked, testNoW, type = "ppd"), info = spec[2L])
}
expect_silent(fitted(masked, "ppd", "test"))

rm(masked, maskedFit, spec)
# a binary rbart fit and a hurdle read weights as membership too, a continuous
# rbart fit as a precision
dat$grp <- rep_len(1:4, n)
dat$pos <- ifelse(dat$mask == 0, 0, exp(dat$y / 2))
testGrp <- cbind(testNoW, grp = dat$grp[1:8])
rbartFit <- function(response, weightsName) {
  suppressWarnings(dbarts::rbart_vi(
    stats::reformulate(c("x1", "x2"), response),
    dat,
    group.by = grp,
    test = testGrp,
    group.by.test = grp,
    weights = dat[[weightsName]],
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.trees = 5L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE
  ))
}
rbartBinary <- rbartFit("bin", "mask")
expect_silent(extract(rbartBinary, "ppd", "test"))
expect_silent(fitted(rbartBinary, "ppd", "test"))
rbartContinuous <- rbartFit("y", "w")
expect_identical(
  tryCatch(
    extract(rbartContinuous, "ppd", "test"),
    warning = function(w) conditionMessage(w)
  ),
  alone("dat[[weightsName]]")
)
# a continuous rbart fit reads its weights column at test and new rows as
# bart's do, so a frame holding it is silent and one lacking it is told
rbartColumn <- suppressWarnings(dbarts::rbart_vi(
  y ~ x1 + x2,
  dat,
  group.by = grp,
  test = cbind(testGrp, w = dat$w[1:8]),
  group.by.test = grp,
  weights = w,
  n.samples = 6L,
  n.burn = 3L,
  n.chains = 1L,
  n.trees = 5L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
))
expect_silent(extract(rbartColumn, "ppd", "test"))
expect_identical(
  tryCatch(
    predict(rbartColumn, testGrp, dat$grp[1:8], type = "ppd"),
    warning = function(w) conditionMessage(w)
  ),
  paste0(weightOne, "; add the column 'w' to 'newdata'")
)

hurdleFit <- dbarts::bart(
  pos ~ x1 + x2,
  dat,
  test = testNoW,
  weights = mask,
  family = "hurdle.lognormal",
  n.samples = 6L,
  n.burn = 3L,
  n.chains = 1L,
  n.trees = 5L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_silent(extract(hurdleFit, "ppd", "test"))
expect_silent(fitted(hurdleFit, "ppd", "test"))
expect_silent(predict(hurdleFit, testNoW, type = "ppd"))

# a draw that does not read a row's weight as a precision has nothing to
# assume: frequency weights (a count of copies), a logistic fit (a count of
# trials) and a multinomial fit are silent, a gaussian fit with precision
# weights and a Student-t fit are not
dat$cnt <- rep_len(1:3, n)
dat$cls3 <- factor(rep_len(c("a", "b", "c"), n))
fitFrequency <- dbarts::bart(
  y ~ x1 + x2,
  dat,
  test = testNoW,
  weights = cnt,
  weights.type = "frequency",
  n.samples = 6L,
  n.burn = 3L,
  n.chains = 1L,
  n.trees = 5L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_silent(extract(fitFrequency, "ppd", "test"))
expect_silent(predict(fitFrequency, testNoW, type = "ppd"))
fitLogistic <- dbarts::bart(
  bin ~ x1 + x2,
  dat,
  test = testNoW,
  weights = cnt,
  family = "logistic",
  n.samples = 6L,
  n.burn = 3L,
  n.chains = 1L,
  n.trees = 5L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_silent(extract(fitLogistic, "ppd", "test"))
expect_silent(predict(fitLogistic, testNoW, type = "ppd"))
fitSoftmax <- dbarts::bart(
  cls3 ~ x1 + x2,
  dat,
  test = testNoW,
  weights = cnt,
  family = "multinomial",
  n.samples = 6L,
  n.burn = 3L,
  n.chains = 1L,
  n.trees = 5L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_silent(extract(fitSoftmax, "ppd", "test"))
expect_silent(predict(fitSoftmax, testNoW, type = "ppd"))
fitStudent <- dbarts::bart(
  y ~ x1 + x2,
  dat,
  test = testNoW,
  weights = w,
  family = "student",
  n.samples = 6L,
  n.burn = 3L,
  n.chains = 1L,
  n.trees = 5L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_warning(
  extract(fitStudent, "ppd", "test"),
  columnOf("test"),
  fixed = TRUE
)

rm(
  rbartColumn,
  fitFrequency,
  fitLogistic,
  fitSoftmax,
  fitStudent,
  rbartBinary,
  rbartContinuous,
  rbartFit,
  hurdleFit,
  testGrp,
  fitColumn,
  fitHeld,
  fitVector,
  fitMatrix,
  fitPlain,
  fitTwo,
  fitLean,
  weightOne,
  columnOf
)
