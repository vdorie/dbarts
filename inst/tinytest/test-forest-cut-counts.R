# Several forests take one n.cuts per column. The check: a fit whose caps differ
# draws what a fit on columns already cut to those cut points draws, under one
# cap for every column.

forest <- dbarts::dbartsForests$forest

set.seed(4)
n <- 400L
x <- cbind(x1 = runif(n), x2 = runif(n), x3 = sample(c(1, 2, 3), n, TRUE))
z <- rbinom(n, 1L, 0.5)
y <- sin(3 * x[, 1L]) +
  x[, 2L] +
  0.5 * x[, 3L] +
  z * x[, 1L] +
  rnorm(n, sd = 0.3)
caps <- c(5L, 20L, 20L)

# each value's interval among the column's cut points
precut <- function(values, cuts) {
  result <- sapply(seq_along(cuts), function(j) {
    findInterval(values[, j], cuts[[j]], left.open = TRUE)
  })
  dimnames(result) <- dimnames(values)
  result
}

categories <- factor(sample(c("a", "b", "c"), n, TRUE))

# forests = NULL is the multinomial model, whose forests are its categories
make <- function(values, n.cuts, forests) {
  args <- list(
    values,
    if (is.null(forests)) categories else y,
    n.cuts = n.cuts,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 10L,
      updateState = FALSE,
      keepTrees = TRUE,
      seed = 11L
    )
  )
  if (is.null(forests)) {
    args$family <- "multinomial"
  } else {
    args$forests <- forests
    args$n.trees <- 20L
    args$sigest <- 1
  }
  do.call(dbarts, args)
}
forestSets <- list(
  bases = list(forest(), forest(basis = ~ factor(z))),
  shared = list(forest(), forest(), forest()),
  multinomial = NULL
)

for (name in names(forestSets)) {
  uneven <- make(x, caps, forestSets[[name]])
  cuts <- uneven$data@cutPoints
  # the third column has fewer distinct values than its cap
  expect_equal(unname(lengths(cuts)), c(5L, 20L, 2L), info = name)
  columns <- precut(x, cuts)
  even <- make(columns, 100L, forestSets[[name]])
  expect_equal(unname(lengths(even$data@cutPoints)), c(5L, 20L, 2L))

  expect_identical(
    uneven$run(5L, 10L)$train,
    even$run(5L, 10L)$train,
    info = name
  )
  newx <- x[1:20, ]
  # a multinomial sampler has one prediction per category, not per forest
  if (name == "multinomial") {
    expect_identical(
      uneven$predict(newx),
      even$predict(precut(newx, cuts)),
      info = name
    )
  } else {
    expect_identical(
      uneven$predictForests(newx),
      even$predictForests(precut(newx, cuts)),
      info = name
    )
  }

  # a grid set by hand: every other point of the second column, and the same
  # places among the already cut values
  uneven$setCutPoints(cuts[[2L]][seq(2L, 20L, 2L)], 2L)
  even$setCutPoints(seq(2L, 20L, 2L) - 0.5, 2L)
  expect_identical(
    uneven$run(0L, 10L)$train,
    even$run(0L, 10L)$train,
    info = name
  )

  # the state holds the trees on their own grids
  uneven$storeState()
  even$storeState()
  unevenCopy <- uneven$copy()
  evenCopy <- even$copy()
  expect_equal(unname(lengths(unevenCopy$data@cutPoints)), c(5L, 10L, 2L))
  expect_identical(
    unevenCopy$run(0L, 10L)$train,
    evenCopy$run(0L, 10L)$train,
    info = name
  )

  # new values for one column: its grid is derived again at its own cap
  values <- runif(n, 0, 2)
  uneven$setPredictor(
    values,
    2L,
    forceUpdate = TRUE,
    updateCutPoints = "position"
  )
  grid <- uneven$data@cutPoints[[2L]]
  expect_equal(length(grid), 20L, info = name)
  even$setPredictor(
    findInterval(values, grid, left.open = TRUE),
    2L,
    forceUpdate = TRUE,
    updateCutPoints = "position"
  )
  expect_identical(
    uneven$run(0L, 10L)$train,
    even$run(0L, 10L)$train,
    info = name
  )
}
