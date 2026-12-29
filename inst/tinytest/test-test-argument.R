# 'test' is read as an ordinary argument; where that finds nothing, or a
# function, it is looked for in the data and beside the formula. A name in
# 'offset.test' is a column of 'test' or of the data, then the caller's variable,
# then one beside the formula.

rows <- function(n) data.frame(x = seq_len(n) / n)
train <- rows(50L)
train$y <- train$x + rep(c(-0.1, 0.1), 25L)

numRows <- dbarts:::dataNumTestRows
doors <- list(
  dbartsData = function(formula, data, test) {
    numRows(dbarts::dbartsData(formula, data, test = test))
  },
  dbarts = function(formula, data, test) {
    numRows(dbarts::dbarts(formula, data, test = test, n.trees = 2L)$data)
  },
  bart = function(formula, data, test) {
    fit <- dbarts::bart(
      formula,
      data,
      test = test,
      n.trees = 2L,
      n.samples = 2L,
      n.burn = 0L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    )
    if (is.null(fit$yhat.test)) 0L else ncol(fit$yhat.test)
  }
)

# `fit` is the door called as a person would, `place` stands for the workspace
checkDoor <- function(fit, place, info) {
  from <- function(formula, data) fit(formula, data, test = test)
  own <- function(formula, data, test) fit(formula, data, test = test)
  piece <- function(formula, data, k) fit(formula, data, test = data[k, ])
  environment(from) <- environment(own) <- environment(piece) <- place
  place$fit <- fit
  formula <- y ~ x
  environment(formula) <- place
  beside <- local({
    test <- rows(5L)
    y ~ x
  })
  inData <- list(x = train$x, y = train$y, test = rows(4L))
  withScore <- cbind(train, test = 0)

  # nothing of that name where the call is made; a value in the data is taken
  # as one of its columns
  expect_error(from(formula, inData), "50, 4", info = info)
  expect_error(from(formula, train), "'test' not found", info = info)
  expect_equal(from(beside, train), 5L, info = info)
  expect_equal(piece(formula, train, 1:3), 3L, info = info)
  expect_equal(own(formula, train, train[1:3, ]), 3L, info = info)
  # one in the workspace is what a call made there says, and a helper's own
  # argument is the helper's, a NULL included
  place$test <- rows(7L)
  expect_equal(from(formula, train), 7L, info = info)
  expect_equal(own(formula, train, train[1:3, ]), 3L, info = info)
  expect_equal(own(formula, train, NULL), 0L, info = info)
  expect_error(from(formula, inData), "50, 4", info = info)
  expect_equal(from(beside, train), 7L, info = info)
  expect_equal(from(formula, withScore), 7L, info = info)
  # a function is no value
  place$test <- function(x) x
  expect_equal(from(beside, train), 5L, info = info)
}
for (door in names(doors)) {
  checkDoor(doors[[door]], new.env(parent = globalenv()), door)
}

local({
  offset.test <- c(7, 7, 7)
  shift <- 7
  formula <- y ~ x
  own <- function(offset.test, shift, test = rows(3L)) {
    list(
      dbarts::dbartsData(formula, train, test, offset.test = offset.test),
      dbarts::dbartsData(formula, train, test, offset.test = x + shift)
    )
  }
  read <- lapply(own(c(1, 2, 3), 1), methods::slot, "offset.test")
  expect_equal(read, list(c(1, 2, 3), rows(3L)$x + 1))
  # a column of 'test' comes before either
  held <- cbind(rows(3L), offset.test = 0, shift = 0)
  read <- lapply(own(c(1, 2, 3), 1, held), methods::slot, "offset.test")
  expect_equal(read, list(c(0, 0, 0), rows(3L)$x))
})
