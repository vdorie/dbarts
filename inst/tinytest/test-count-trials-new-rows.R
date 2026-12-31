# The trials of a count fit's new rows, at predict and at a fit-time test
# frame: read from the response expression wherever they do not depend on a
# count the rows lack (dec-B734), on a multinomial count fit as on a binomial
# one (dec-B741).

quietly <- function(expr) suppressWarnings(suppressMessages(expr))
refusal <- function(expr) {
  tryCatch(
    {
      quietly(expr)
      NA_character_
    },
    error = conditionMessage
  )
}
fitArgs <- list(
  keepTrees = TRUE,
  n.samples = 200L,
  n.burn = 100L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 14L
)
fitCounts <- function(...) quietly(do.call(dbarts::bart, c(list(...), fitArgs)))
missingCounts <- function(columns) {
  paste0(
    "the response columns ",
    columns,
    " have missing values; use na.action = na.pass to return NA for them, ",
    "or na.omit to drop them, or state the trials in 'weights'"
  )
}

set.seed(13L)
nRows <- 120L
rowsData <- data.frame(x1 = runif(nRows), n = 10L)
rowsData$k <- rbinom(nRows, rowsData$n, 0.75)
futureRows <- data.frame(x1 = c(0.2, 0.5, 0.8), n = c(40L, 50L, 60L))
futureTrials <- c(40, 50, 60)

# --- binomial: cbind(k, n - k) draws at n where k is absent or missing ---
totalFit <- fitCounts(
  cbind(k, n - k) ~ x1,
  rowsData,
  family = binomial,
  test = futureRows
)
expect_identical(totalFit$trials.test, futureTrials)
set.seed(15L)
atTotals <- predict(totalFit, futureRows, type = "ppd")
expect_true(all(atTotals == round(atTotals)))
expect_true(all(apply(atTotals, 2L, max) <= futureTrials))
# the fit's own share lies up to 0.08 from 0.75 at these rows, by the seed; the
# rows' trials misread as the data's 10 would put it 0.56 or more away
expect_true(all(abs(colMeans(atTotals) / futureTrials - 0.75) < 0.12))
# the draws of rows whose k is given, the totals being the same; a k missing
# at some rows reads n there, with no refusal
for (k in list(c(1L, 2L, 3L), c(1L, NA, 3L))) {
  set.seed(15L)
  expect_identical(
    predict(totalFit, transform(futureRows, k = k), type = "ppd"),
    atTotals
  )
}
# the test frame's rows likewise
set.seed(16L)
testDraws <- dbarts::extract(totalFit, type = "ppd", sample = "test")
expect_true(all(apply(testDraws, 2L, max) <= futureTrials))
expect_true(all(abs(colMeans(testDraws) / futureTrials - 0.75) < 0.12))
# n missing at a row leaves its trials unknown, refused by default with
# na.action's remedies, naming no column the rows lack, and n missing
# everywhere is read as absent
expect_identical(
  refusal(predict(
    totalFit,
    transform(futureRows, n = c(40L, NA, 60L)),
    type = "ppd"
  )),
  paste0(
    "the response column 'n' has missing values; use na.action = na.pass to ",
    "return NA for them, or na.omit to drop them, or state the trials in ",
    "'weights'"
  )
)
set.seed(15L)
expect_true(all(
  predict(totalFit, futureRows["x1"], type = "ppd") %in% c(0, 1)
))
# a column that is not a count is refused before arithmetic on it can warn
expect_identical(
  tryCatch(
    predict(totalFit, transform(futureRows, n = factor(n)), type = "ppd"),
    warning = function(w) paste("warning:", conditionMessage(w)),
    error = conditionMessage
  ),
  "'newdata': a binomial response's successes and failures must be numeric"
)
# a total implied by the expression is held to what a count is
expect_identical(
  refusal(predict(
    totalFit,
    transform(futureRows, n = c(40, 50.5, 60)),
    type = "ppd"
  )),
  paste0(
    "'newdata': a binomial response's successes and failures must be ",
    "non-negative whole numbers; row(s) 2"
  )
)

# the expression is probed in four rounds, at values no two variables share,
# so a total that moves with the gap between two unknown variables is not
# read as constant
probes <- dbarts:::countProbeValues(3L)
expect_identical(dim(probes), c(4L, 3L))
expect_identical(anyDuplicated(as.vector(probes)), 0L)
rowsData$g <- 2L
rowsData$h <- 2L
gapFit <- fitCounts(cbind(k, n - k + g - h) ~ x1, rowsData, family = binomial)
set.seed(15L)
expect_true(all(predict(gapFit, futureRows, type = "ppd") %in% c(0, 1)))

# cbind(k, f) without k stays one trial, and k missing at some rows is
# refused, a total that moves with k being unknown
rowsData$f <- rowsData$n - rowsData$k
pairFit <- fitCounts(cbind(k, f) ~ x1, rowsData, family = binomial)
set.seed(15L)
expect_true(all(
  predict(pairFit, transform(futureRows, f = 7L), type = "ppd") %in% c(0, 1)
))
expect_identical(
  refusal(predict(
    pairFit,
    transform(futureRows, k = c(1L, NA, 3L), f = 7L),
    type = "ppd"
  )),
  missingCounts("'k' and 'f'")
)

# --- multinomial count fits: each new row draws at its row total ---
probs <- c(0.2, 0.3, 0.5)
counts <- t(vapply(
  rowsData$n,
  function(size) as.double(stats::rmultinom(1L, size, probs)),
  numeric(3L)
))
rowsData[c("a", "b", "c")] <- counts
countRows <- data.frame(
  x1 = futureRows$x1,
  a = c(10L, 20L, 0L),
  b = c(10L, 5L, 0L),
  c = c(20L, 25L, 0L)
)
countTrials <- c(40, 50, 0)
countFit <- fitCounts(
  cbind(a, b, c) ~ x1,
  rowsData,
  family = "multinomial",
  test = countRows
)
expect_identical(countFit$trials.test, countTrials)
set.seed(15L)
drawn <- predict(countFit, countRows, type = "ppd")
expect_identical(dim(drawn), c(200L, 3L, 3L))
expect_true(all(apply(drawn, 1L, rowSums) == countTrials))
# the fit's own shares lie up to 0.06 from these, by the seed
expect_true(all(
  abs(apply(drawn[, 1:2, ], 3L, sum) / sum(countTrials) / 200 - probs) < 0.09
))
set.seed(16L)
testDrawn <- dbarts::extract(countFit, type = "ppd", sample = "test")
expect_true(all(apply(testDrawn, 1L, rowSums) == countTrials))
# stated weights win, and new rows without the counts draw one trial each, as
# does a fit on the matrix route, which records no expression
set.seed(15L)
expect_true(all(
  apply(predict(countFit, countRows, type = "ppd", weights = 2), 1L, rowSums) ==
    2
))
set.seed(15L)
expect_true(all(
  apply(predict(countFit, countRows["x1"], type = "ppd"), 1L, rowSums) == 1
))
matrixFit <- fitCounts(
  rowsData["x1"],
  counts,
  family = "multinomial"
)
expect_null(matrixFit$trials.response)
set.seed(15L)
expect_true(all(
  apply(predict(matrixFit, countRows["x1"], type = "ppd"), 1L, rowSums) == 1
))
# a count missing at a row is refused by default with na.action's remedies,
# and na.pass leaves the row's draws NA
gapRows <- transform(countRows, b = c(10L, NA, 0L))
expect_identical(
  refusal(predict(countFit, gapRows, type = "ppd")),
  missingCounts("'a', 'b' and 'c'")
)
set.seed(15L)
passed <- predict(countFit, gapRows, type = "ppd", na.action = na.pass)
expect_true(all(is.na(passed[, 2L, ])))
expect_true(all(apply(passed[, -2L, ], 1L, rowSums) == countTrials[-2L]))
# the test frame's weights only hold rows out, the trials being its counts
# (dec-B690)
weightedFit <- quietly(dbarts::bart(
  cbind(a, b, c) ~ x1,
  transform(rowsData, w = 1),
  family = "multinomial",
  test = transform(countRows, w = c(0, 1, 3)),
  weights = w,
  n.samples = 20L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 14L
))
expect_identical(weightedFit$trials.test, countTrials)
set.seed(16L)
weightedDrawn <- dbarts::extract(weightedFit, type = "ppd", sample = "test")
expect_true(all(is.na(weightedDrawn[, 1L, ])))
expect_true(all(apply(weightedDrawn[, -1L, ], 1L, rowSums) == c(50, 0)))
# a test frame with a count missing at a row is refused before the run
expect_identical(
  refusal(dbarts::bart(
    cbind(a, b, c) ~ x1,
    rowsData,
    family = "multinomial",
    test = gapRows,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )),
  paste0(
    "'test': the response columns 'a', 'b' and 'c' have missing values; ",
    "fill them, or drop those rows from 'test', or fit with keepTrees = TRUE ",
    "and call predict(fit, newdata, na.action = na.pass), which gives NA for ",
    "them only with type = \"ppd\""
  )
)
