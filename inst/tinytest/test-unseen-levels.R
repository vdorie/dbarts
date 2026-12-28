# One refusal for test values at a factor level the training data never
# had, on every door that codes a factor against the training levels: it
# names the factor, at most five levels and a count of the rest (a factor
# with thousands of unseen levels once ran the message past R's length limit
# and was cut mid-list), and says what to do. The remedy named is the one
# each door can take: a training factor that declares the level fits and
# predicts at it where factors are kept whole, and does not under indicators,
# where a level no training row takes has no column.

set.seed(5210L)
nUL <- 80L
seenUL <- paste0("L", 1:5)
dUL <- data.frame(
  f = factor(sample(seenUL, nUL, TRUE), levels = seenUL),
  z = rnorm(nUL)
)
dUL$y <- rnorm(nUL)

# a test frame with one seen level and the given unseen ones
testUL <- function(unseen) {
  data.frame(f = factor(c("L1", unseen)), z = 0)
}
fewUL <- function(count) paste0("new", seq_len(count))

fitUL <- list(
  n.trees = 5L,
  n.samples = 6L,
  n.burn = 4L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
formulaFitUL <- function(data, ...) {
  do.call(
    bart,
    c(list(y ~ f + z, data), fitUL, list(...))
  )
}
btFitUL <- function(data, test) {
  suppressWarnings(bartBT(
    x.train = data["f"],
    y.train = data$y,
    x.test = test["f"],
    ndpost = 6L,
    nskip = 4L,
    ntree = 5L,
    nchain = 1L,
    verbose = FALSE
  ))
}

remedyWhole <- paste0(
  "refit with a training factor that declares %s, ",
  "factor(x, levels = c(levels(as.factor(x)), extra))"
)
oneWhole <- paste0(
  "factor 'f' in 'newdata' has a level not present in the training data: ",
  "'new1'. Recode it to a training level, drop the rows that take it, or ",
  sprintf(remedyWhole, "it")
)
oneIndicators <- paste0(
  "factor 'f' in 'newdata' has a level not present in the training data: ",
  "'new1'. Recode it to a training level or drop the rows that take it"
)
manyWhole <- paste0(
  "factor 'f' in 'newdata' has levels not present in the training data: ",
  "'new1', 'new2', 'new3', 'new4', 'new5' and 9995 more. Recode them to ",
  "training levels, drop the rows that take them, or ",
  sprintf(remedyWhole, "them")
)
manyIndicators <- paste0(
  "factor 'f' in 'newdata' has levels not present in the training data: ",
  "'new1', 'new2', 'new3', 'new4', 'new5' and 9995 more. Recode them to ",
  "training levels or drop the rows that take them"
)

# the same where the rows were given as another argument
givenAs <- function(message, argument) {
  sub("'newdata'", paste0("'", argument, "'"), message, fixed = TRUE)
}

messageOf <- function(expr) {
  tryCatch(
    {
      force(expr)
      NA_character_
    },
    error = function(e) conditionMessage(e)
  )
}

oneNew <- testUL(fewUL(1L))
manyNew <- testUL(fewUL(10000L))

# --- the formula door and predict, factors kept whole ---
expect_identical(
  messageOf(formulaFitUL(dUL, test = oneNew)),
  givenAs(oneWhole, "test")
)
expect_identical(
  messageOf(formulaFitUL(dUL, test = manyNew)),
  givenAs(manyWhole, "test")
)
fitWhole <- formulaFitUL(dUL, keepTrees = TRUE)
expect_identical(messageOf(predict(fitWhole, oneNew)), oneWhole)
expect_identical(messageOf(predict(fitWhole, manyNew)), manyWhole)
# the message is short however many levels there are
expect_true(nchar(manyWhole) < 400L)

# --- the names given: all of up to five, then a count of the rest ---
expect_identical(
  messageOf(predict(fitWhole, testUL(fewUL(2L)))),
  paste0(
    "factor 'f' in 'newdata' has levels not present in the training data: ",
    "'new1' and 'new2'. Recode them to training levels, drop the rows that ",
    "take them, or ",
    sprintf(remedyWhole, "them")
  )
)
expect_true(grepl(
  "'new1', 'new2', 'new3', 'new4' and 'new5'. Recode",
  messageOf(predict(fitWhole, testUL(fewUL(5L)))),
  fixed = TRUE
))
expect_true(grepl(
  "'new1', 'new2', 'new3', 'new4', 'new5' and 1 more. Recode",
  messageOf(predict(fitWhole, testUL(fewUL(6L)))),
  fixed = TRUE
))
# a character column, and a value missing beside the unseen one
charNew <- oneNew
charNew$f <- as.character(charNew$f)
charNew$f[1L] <- NA
expect_identical(messageOf(predict(fitWhole, charNew)), oneWhole)

# --- the remedy named works where it is named: a training factor declaring
# the levels fits, and predicts at them ---
declaredUL <- dUL
declaredUL$f <- factor(as.character(dUL$f), levels = c(seenUL, fewUL(3L)))
declaredNew <- testUL(fewUL(3L))
fitDeclared <- formulaFitUL(declaredUL, test = declaredNew, keepTrees = TRUE)
expect_identical(dim(fitDeclared$yhat.test), c(6L, 4L))
expect_true(all(is.finite(predict(fitDeclared, declaredNew))))
declaredSampler <- dbarts(
  y ~ f + z,
  declaredUL,
  control = dbartsControl(
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  n.trees = 5L
)
expect_silent(declaredSampler$setTestPredictor(declaredNew))
# on a sampler without the levels, setTestPredictor is refused the same way
plainSampler <- dbarts(
  y ~ f + z,
  dUL,
  control = dbartsControl(
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  n.trees = 5L
)
expect_identical(
  messageOf(plainSampler$setTestPredictor(oneNew)),
  givenAs(oneWhole, "x.test")
)
# a declared level no row takes is a level of the factor, not an unseen one
expect_identical(
  dim(predict(fitDeclared, testUL(c("L2", "new2")))),
  c(6L, 3L)
)

# --- indicators: the same declared factor is refused, so recoding or
# dropping rows is what is named, and a declared level says why ---
expect_identical(
  messageOf(formulaFitUL(dUL, test = oneNew, factors = "indicators")),
  givenAs(oneIndicators, "test")
)
fitIndicators <- formulaFitUL(dUL, keepTrees = TRUE, factors = "indicators")
expect_identical(messageOf(predict(fitIndicators, oneNew)), oneIndicators)
expect_identical(messageOf(predict(fitIndicators, manyNew)), manyIndicators)
fitIndicatorsDeclared <- formulaFitUL(
  declaredUL,
  keepTrees = TRUE,
  factors = "indicators"
)
expect_identical(
  messageOf(predict(fitIndicatorsDeclared, oneNew)),
  paste0(
    oneIndicators,
    " (a declared level that no training row takes has no indicator ",
    "column)"
  )
)
# a level some training row takes predicts
expect_identical(dim(predict(fitIndicatorsDeclared, testUL("L2"))), c(6L, 2L))

# --- the BayesTree door, which is always indicators ---
expect_identical(
  messageOf(btFitUL(dUL, oneNew)),
  givenAs(oneIndicators, "test")
)
expect_identical(
  messageOf(btFitUL(dUL, manyNew)),
  givenAs(manyIndicators, "test")
)
expect_identical(
  messageOf(suppressWarnings(bart(
    x.train = dUL["f"],
    y.train = dUL$y,
    x.test = manyNew["f"],
    ndpost = 6L,
    nskip = 4L,
    ntree = 5L,
    verbose = FALSE
  ))),
  givenAs(manyIndicators, "test")
)
fitBT <- suppressWarnings(bartBT(
  x.train = dUL["f"],
  y.train = dUL$y,
  ndpost = 6L,
  nskip = 4L,
  ntree = 5L,
  nchain = 1L,
  verbose = FALSE,
  keeptrees = TRUE
))
expect_identical(messageOf(predict(fitBT, oneNew["f"])), oneIndicators)
expect_identical(messageOf(predict(fitBT, manyNew["f"])), manyIndicators)
# a level the training factor declares and no row takes is refused too
expect_identical(
  messageOf(btFitUL(declaredUL, oneNew)),
  paste0(
    givenAs(oneIndicators, "test"),
    " (a declared level that no training row takes has no indicator ",
    "column)"
  )
)

# --- a sparse factor column and a container, coded over the training levels ---
trainSparse <- data.frame(f = sparseFactor(dUL$f, reference = "L1"), z = dUL$z)
fitSparse <- do.call(
  bart,
  c(list(trainSparse, dUL$y), fitUL, list(keepTrees = TRUE))
)
unseenSparse <- function(count) {
  labels <- c("L1", "L2", fewUL(count))
  data.frame(
    f = sparseFactor(
      factor(labels, levels = c("L1", "L2", fewUL(count))),
      reference = "L1"
    ),
    z = 0
  )
}
expect_identical(
  messageOf(predict(fitSparse, unseenSparse(1L))),
  oneWhole
)
expect_identical(
  messageOf(predict(fitSparse, unseenSparse(8L))),
  paste0(
    "factor 'f' in 'newdata' has levels not present in the training data: ",
    "'new1', 'new2', 'new3', 'new4', 'new5' and 3 more. Recode them to ",
    "training levels, drop the rows that take them, or ",
    sprintf(remedyWhole, "them")
  )
)
# an unseen reference that a row takes
takenReference <- data.frame(
  f = sparseFactor(
    "L2",
    levels = c("new1", "L1", "L2"),
    reference = "new1",
    i = 1L,
    length = 2L
  ),
  z = c(0, 0)
)
expect_identical(messageOf(predict(fitSparse, takenReference)), oneWhole)

# a container built elsewhere carries its own level table
trainMixed <- data.frame(f = dUL$f)
trainMixed$sv <- Matrix::sparseVector(
  x = runif(10L),
  i = sample(nUL, 10L),
  length = nUL
)
fitMixed <- do.call(
  bart,
  c(list(trainMixed, dUL$y), fitUL, list(keepTrees = TRUE))
)
frameMixed <- function(labels) {
  frame <- data.frame(f = factor(labels))
  frame$sv <- Matrix::sparseVector(x = 0.5, i = 2L, length = length(labels))
  dbartsData(frame, rnorm(length(labels)))@x
}
expect_identical(
  messageOf(predict(fitMixed, frameMixed(c("L1", "new1", "L2")))),
  oneWhole
)

# a sparse factor column inside the container: stored labels, and a reference
# that rows take
sparseContainerUL <- function(labels, levels, reference) {
  frame <- data.frame(
    f = sparseFactor(factor(labels, levels = levels), reference = reference)
  )
  frame$sv <- Matrix::sparseVector(x = 0.5, i = 2L, length = length(labels))
  dbartsData(frame, rnorm(length(labels)))@x
}
expect_identical(
  messageOf(predict(
    fitMixed,
    sparseContainerUL(
      c("L1", "new1", "L2", "new2"),
      c("L1", "L2", "new1", "new2"),
      "L1"
    )
  )),
  paste0(
    "factor 'f' in 'newdata' has levels not present in the training data: ",
    "'new1' and 'new2'. Recode them to training levels, drop the rows that ",
    "take them, or ",
    sprintf(remedyWhole, "them")
  )
)
expect_identical(
  messageOf(predict(
    fitMixed,
    sparseContainerUL(c("L1", "new1", "L2"), c("new1", "L1", "L2"), "new1")
  )),
  oneWhole
)

# --- lists of labels elsewhere are bounded the same way ---
tooMany <- dbarts:::quotedLevelList(fewUL(7L))
expect_identical(
  tooMany,
  "'new1', 'new2', 'new3', 'new4', 'new5' and 2 more"
)
expect_identical(
  dbarts:::quotedLevelList(c("a", "b", "a")),
  "'a' and 'b'"
)
expect_error(
  pdbart(
    fitWhole,
    xind = "f",
    levs = list(f = fewUL(7L)),
    pl = FALSE
  ),
  pattern = "names levels not present in training: 'new1', 'new2', 'new3', 'new4', 'new5' and 2 more"
)

# a sampler's setPredictor and setData name the labels it never had, bounded,
# and the ways out that fit a sampler (no refit)
labelsUL <- paste0("x", 1:8)
samplerRemedy <- paste0(
  " not among its training levels. Recode %s to levels the sampler has, or ",
  "create the sampler from a factor that declares %s"
)
expect_identical(
  messageOf(plainSampler$setPredictor(rep_len(labelsUL, nUL), 1L)),
  paste0(
    "column 'f' has labels 'x1', 'x2', 'x3', 'x4', 'x5' and 3 more",
    sprintf(samplerRemedy, "them", "them")
  )
)
expect_identical(
  messageOf(plainSampler$setPredictor(rep_len("x1", nUL), 1L)),
  paste0(
    "column 'f' has label 'x1'",
    sprintf(samplerRemedy, "it", "it")
  )
)
swapUL <- data.frame(
  f = factor(rep_len(c(seenUL, labelsUL), nUL)),
  z = dUL$z
)
swapUL$y <- dUL$y
expect_identical(
  messageOf(plainSampler$setData(dbartsData(y ~ f + z, swapUL))),
  paste0(
    "$setData: column 'f' has labels 'x1', 'x2', 'x3', 'x4', 'x5' and 3 more",
    sprintf(samplerRemedy, "them", "them")
  )
)
# the way out named works: a sampler made from a factor that declares the
# labels takes them
declaredLabels <- dUL
declaredLabels$f <- factor(
  as.character(dUL$f),
  levels = c(seenUL, labelsUL)
)
declaredLabelsSampler <- dbarts(
  y ~ f + z,
  declaredLabels,
  control = dbartsControl(
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  n.trees = 5L
)
expect_silent(declaredLabelsSampler$setPredictor(rep_len(labelsUL, nUL), 1L))
expect_silent(declaredLabelsSampler$setData(dbartsData(
  y ~ f + z,
  swapUL
)))

# setTestPredictor on one column is refused as a whole test table is
testSamplerUL <- dbarts(
  y ~ f + z,
  dUL,
  test = data.frame(f = factor(c("L1", "L2")), z = c(0, 0)),
  control = dbartsControl(
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  n.trees = 5L
)
expect_identical(
  messageOf(testSamplerUL$setTestPredictor(c("L1", "new1"), 1L)),
  givenAs(oneWhole, "x.test")
)
expect_identical(
  messageOf(testSamplerUL$setTestPredictor(
    c("L1", paste0("new", 1:10000)),
    1L
  )),
  givenAs(manyWhole, "x.test")
)

# a hand-built indicator design, whose test factor has fewer levels than the
# training factor's, lists the test levels the same way
lengthsUL <- paste0("m", 1:8)
designUL <- data.frame(
  a = rnorm(nUL),
  f = factor(sample(lengthsUL, nUL, TRUE), levels = lengthsUL)
)
fitDesign <- suppressWarnings(bartBT(
  makeModelMatrixFromDataFrame(designUL),
  dUL$y,
  ndpost = 6L,
  nskip = 4L,
  ntree = 5L,
  verbose = FALSE,
  keeptrees = TRUE
))
expect_identical(
  messageOf(predict(
    fitDesign,
    data.frame(a = rnorm(7L), f = factor(lengthsUL[1:7]))
  )),
  paste0(
    "'newdata' factor 'f' does not match training's indicator columns ",
    "('newdata' levels: 'm1', 'm2', 'm3', 'm4', 'm5' and 2 more); give the test factor ",
    "the training levels, factor(x, levels = ...), or fit with factors = ",
    "\"categorical\""
  )
)

# --- the remedy named is right as written, for a factor column and for a
# character one: levels(x) alone is NULL for text, and the rows would all
# become missing ---
remedyText <- regmatches(
  oneWhole,
  regexpr("factor\\(x, levels = .*\\)$", oneWhole)
)
expect_identical(
  remedyText,
  "factor(x, levels = c(levels(as.factor(x)), extra))"
)
for (kind in c("character", "factor")) {
  declaredColumn <- if (kind == "character") {
    as.character(dUL$f)
  } else {
    factor(dUL$f, levels = rev(seenUL))
  }
  declaredFrame <- dUL
  declaredFrame$f <- eval(
    parse(text = remedyText)[[1L]],
    list(x = declaredColumn, extra = fewUL(2L))
  )
  expect_false(anyNA(declaredFrame$f), info = kind)
  expect_identical(
    levels(declaredFrame$f),
    c(levels(as.factor(declaredColumn)), fewUL(2L)),
    info = kind
  )
  declaredFit <- formulaFitUL(declaredFrame, test = testUL(fewUL(2L)))
  expect_identical(dim(declaredFit$yhat.test), c(6L, 3L), info = kind)
}

# --- a long label is cut, so five of them cannot run the message past the
# limit and take the remedy with it ---
longNew <- testUL(paste0(strrep("a", 3000L), 1:5))
longMessage <- messageOf(predict(fitWhole, longNew))
expect_true(nchar(longMessage) < 1000L)
expect_true(startsWith(
  longMessage,
  paste0(
    "factor 'f' in 'newdata' has levels not present in the training data: '",
    strrep("a", 37L),
    "...', '"
  )
))
expect_true(endsWith(
  longMessage,
  "factor(x, levels = c(levels(as.factor(x)), extra))"
))
expect_identical(
  dbarts:::quotedLevelList(strrep("b", 40L)),
  paste0("'", strrep("b", 40L), "'")
)
expect_identical(
  dbarts:::quotedLevelList(strrep("b", 41L)),
  paste0("'", strrep("b", 37L), "...'")
)

# --- a missing level is listed as R prints one, not as the text "NA" ---
naNew <- data.frame(
  f = factor(c("L1", NA, "new1", "NA"), exclude = NULL),
  z = 0
)
expect_identical(
  messageOf(predict(fitWhole, naNew)),
  paste0(
    "factor 'f' in 'newdata' has levels not present in the training data: ",
    "<NA>, 'new1' and 'NA'. Recode them to training levels, drop the rows ",
    "that take them, or ",
    sprintf(remedyWhole, "them")
  )
)
expect_true(grepl(
  "has a level not present in the training data: <NA>. Recode it",
  messageOf(predict(
    fitWhole,
    data.frame(f = factor(c("L1", NA), exclude = NULL), z = 0)
  )),
  fixed = TRUE
))

# --- the level lists of a forest's basis are bounded the same way ---
expect_error(
  dbarts(
    y ~ z,
    data.frame(z = dUL$z, y = dUL$y),
    forests = list(
      forest(),
      forest(basis = factor(rep_len(paste0("b", 1:8), nUL)))
    ),
    control = dbartsControl(
      n.samples = 6L,
      n.burn = 4L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ),
    n.trees = 5L
  ),
  pattern = "has a basis of 8 levels ('b1', 'b2', 'b3', 'b4', 'b5' and 3 more)",
  fixed = TRUE
)

# ---- a factor's NA level at the test doors and at setPredictor ----
# a level is matched to a level, so a fit on an addNA() factor reads its own
# NA level at predict, as a test set and through setTestPredictor, as
# setData does; at setPredictor a missing label is a missing value and never
# that level, and the string "NA" is a label like any other
set.seed(97L)
naLevel <- data.frame(
  x = runif(40L),
  f = addNA(factor(sample(c("a", "b", NA), 40L, TRUE)))
)
naLevel$y <- naLevel$x + as.integer(naLevel$f) + rnorm(40L, 0, 0.3)
expect_true(anyNA(levels(naLevel$f)))
fitNALevel <- function(test = NULL) {
  bart(
    y ~ x + f,
    naLevel,
    test = test,
    n.trees = 10L,
    n.burn = 10L,
    n.samples = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 6L,
    keepTrees = TRUE,
    verbose = FALSE
  )
}
fit.na <- fitNALevel()
expect_equal(
  unname(colMeans(predict(fit.na, naLevel))),
  unname(fitted(fit.na)),
  tolerance = 1e-12
)
viaTest <- fitNALevel(test = naLevel)$yhat.test
expect_equal(unname(viaTest), unname(fit.na$yhat.train), tolerance = 1e-12)
sampler.na <- fit.na$fit$copy(TRUE)
sampler.na$setTestPredictor(naLevel)
expect_identical(
  sampler.na$data@x.test[, "f"],
  dbarts:::dataPredictors(sampler.na$data)[, "f"]
)
# the indicators route matches its level table the same way
fit.naInd <- bart(
  y ~ x + f,
  naLevel,
  factors = "indicators",
  n.trees = 10L,
  n.burn = 10L,
  n.samples = 10L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 6L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_equal(
  unname(colMeans(predict(fit.naInd, naLevel))),
  unname(fitted(fit.naInd)),
  tolerance = 1e-12
)

# at setPredictor a missing label is the missing value, not the NA level
labels.na <- as.character(naLevel$f)
labels.na[is.na(labels.na)] <- "a"
labels.na[2L] <- NA
sampler.na <- dbarts(
  y ~ x + f,
  naLevel,
  control = dbartsControl(n.chains = 1L, n.threads = 1L, updateState = FALSE)
)
expect_true(sampler.na$setPredictor(labels.na, column = "f"))
codes.na <- dbarts:::dataPredictorMatrix(sampler.na$data)[, "f"]
naLevelCode <- match(NA, levels(naLevel$f)) - 1L
expect_true(is.na(codes.na[2L]))
expect_false(any(codes.na == naLevelCode, na.rm = TRUE))
# a factor's own NA level is that level
expect_true(sampler.na$setPredictor(naLevel$f, column = "f"))
expect_identical(
  dbarts:::dataPredictorMatrix(sampler.na$data)[, "f"],
  as.double(as.integer(naLevel$f) - 1L)
)
# the string "NA" is a label, and this column never saw it
withString <- naLevel
withString$f <- as.character(withString$f)
withString$f[is.na(withString$f)] <- "NA"
expect_error(
  predict(fit.na, withString),
  pattern = "level not present in the training data: 'NA'",
  fixed = TRUE
)
labels.na[2L] <- "NA"
expect_error(sampler.na$setPredictor(labels.na, column = "f"), pattern = "'NA'")

rm(
  naLevel,
  fitNALevel,
  fit.na,
  viaTest,
  sampler.na,
  fit.naInd,
  labels.na,
  codes.na,
  naLevelCode,
  withString
)
