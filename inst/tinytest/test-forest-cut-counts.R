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

make <- function(values, n.cuts, forests) {
  dbarts(
    values,
    y,
    forests = forests,
    n.cuts = n.cuts,
    n.trees = 20L,
    sigest = 1,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 10L,
      updateState = FALSE,
      keepTrees = TRUE,
      seed = 11L
    )
  )
}

forestSets <- list(
  bases = list(forest(), forest(basis = ~ factor(z))),
  shared = list(forest(), forest(), forest())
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
  expect_identical(
    uneven$predictForests(newx),
    even$predictForests(precut(newx, cuts)),
    info = name
  )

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
}
