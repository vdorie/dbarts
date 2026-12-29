# The bridge takes nbinom and multinomial weights as counts, of any size: a row
# of count w is w identical rows. The entries are reached directly here.

set.seed(20261107L)
n <- 20L
x <- matrix(runif(2L * n), n, 2L, dimnames = list(NULL, c("x1", "x2")))
y <- as.double(rpois(n, 3))
control <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  n.burn = 0L,
  updateState = FALSE,
  seed = 3L
)
counts <- dbarts::dbarts(
  x,
  y,
  family = "nbinom",
  control = control,
  n.trees = 5L
)
create <- function(model, data, family) {
  .Call(
    dbarts:::C_dbarts_bartcore_create,
    counts$control,
    model,
    data,
    family,
    NULL,
    NULL
  )
}
# a refusal where a creation is taken fails its expectation rather than the
# file
created <- function(model, data, family) {
  tryCatch(
    inherits(create(model, data, family), "externalptr"),
    error = function(e) FALSE
  )
}
withCounts <- function(y, weights) {
  data <- dbarts:::engineData(counts$data)
  data@y <- y
  data@weights <- weights
  data
}
large <- replace(y, 1L, 3e9)
twice <- replace(rep(1, n), 1L, 2)
expect_true(
  created(counts$model, withCounts(large, twice), "nbinom"),
  info = "nbinom: y of three billion at a count of 2 is taken"
)
expect_error(
  create(counts$model, withCounts(y, replace(rep(1, n), 2L, 0.5)), "nbinom"),
  "nbinom weights are observation counts and must be non-negative whole numbers",
  fixed = TRUE,
  info = "nbinom: a fractional count is refused"
)

setWeights <- function(sampler, weights) {
  .Call(
    dbarts:::C_dbarts_bartcore_setWeights,
    sampler$getPointer(),
    as.double(weights),
    FALSE,
    FALSE,
    NULL
  )
}
setWeights(counts, replace(twice, 3L, 0))
expect_true(
  all(is.finite(counts$run(0L, 5L)$train)),
  info = "nbinom: a sampler holding counts, one of them 0, runs"
)

# $setData swaps y and the weights together; the R method refuses counts
# until the fitting functions take them, so the entry is reached directly
setData <- function(sampler, data) {
  .Call(
    dbarts:::C_dbarts_bartcore_setData,
    sampler$getPointer(),
    data,
    "none",
    "keep",
    "keep",
    NULL,
    NULL
  )
}
swapped <- dbarts::dbarts(
  x,
  y,
  family = "nbinom",
  control = control,
  n.trees = 5L
)
setData(swapped, withCounts(large, twice))
expect_true(
  all(is.finite(swapped$run(0L, 5L)$train)),
  info = "nbinom: $setData to y of three billion at a count of 2 runs"
)

# a $setModel shape install moves r under counts already installed
specOf <- function(family) {
  fit <- dbarts::dbarts(
    x,
    y,
    family = family,
    control = control,
    n.trees = 5L
  )
  fit$model@family.spec
}
modelWith <- function(sampler, family) {
  model <- sampler$model
  model@family.spec <- specOf(family)
  model
}
shaped <- dbarts::dbarts(
  x,
  y,
  family = dbarts::dbartsFamilies$nbinom(shape = 1),
  control = control,
  n.trees = 5L
)
setWeights(shaped, twice)
shaped$setModel(modelWith(shaped, dbarts::dbartsFamilies$nbinom(shape = 6e5)))
expect_equal(
  shaped$getShape(),
  6e5,
  info = "nbinom: $setModel to a fixed r of 600,000 at a count of 2 is taken"
)

# multinomial: the counts slot's row totals times the weights
# every row has a trial, so no zero-trial warning
y3 <- matrix(rpois(3L * n, 1), n, 3L) + rep(c(1L, 0L, 0L), each = n)
storage.mode(y3) <- "integer"
categories <- dbarts::dbarts(
  x,
  y3,
  family = "multinomial",
  control = control,
  n.trees = 5L
)
withRows <- function(weights, rowTotal = NULL) {
  data <- dbarts:::engineData(categories$data)
  if (!is.null(rowTotal)) {
    data@counts[1L, ] <- c(rowTotal, 0L, 0L)
  }
  data@weights <- weights
  data
}
expect_true(
  created(categories$model, withRows(twice, 600000L), "multinomial"),
  info = "multinomial: a row total of 600,000 at a count of 2 is taken"
)
expect_error(
  create(categories$model, withRows(replace(rep(1, n), 2L, -1)), "multinomial"),
  "multinomial weights are observation counts and must be non-negative whole numbers",
  fixed = TRUE,
  info = "multinomial: a negative count is refused"
)
setWeights(categories, replace(twice, 3L, 0))
expect_true(
  all(is.finite(categories$run(0L, 5L)$train)),
  info = "multinomial: a sampler holding counts, one of them 0, runs"
)
