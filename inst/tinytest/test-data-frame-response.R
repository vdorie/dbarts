# A data frame given as the response is read one way on every family: its
# numeric matrix (one column its vector, two columns the pair, K columns
# counts), at creation and at the setters; a frame with a column that is not
# numeric is refused, advising the vector.

set.seed(404L)
n <- 30L
x <- matrix(rnorm(2L * n), n, 2L, dimnames = list(NULL, c("x1", "x2")))
y <- rnorm(n)
k <- rbinom(n, 5L, 0.5)
pair <- data.frame(k = k, f = 5L - k)
counts3 <- as.data.frame(t(rmultinom(n, 4L, c(0.3, 0.3, 0.4))))
ctl <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  n.burn = 0L,
  updateState = FALSE,
  seed = 3L
)
make <- function(response, ...) {
  dbarts::dbarts(x, response, control = ctl, n.trees = 5L, ...)
}
draws <- function(s) s$run(0L, 5L)$train

# one column: the vector, bit for bit, at both front doors and the data object
expect_identical(
  draws(make(data.frame(y = y))),
  draws(make(y))
)
expect_identical(
  dbarts::dbartsData(x, data.frame(y = y))@y,
  dbarts::dbartsData(x, y)@y
)
fitOf <- function(response, ...) {
  dbarts::bart(
    x,
    response,
    n.trees = 5L,
    n.samples = 10L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE,
    ...
  )
}
expect_identical(
  fitOf(data.frame(y = y))$yhat.train,
  fitOf(y)$yhat.train
)

# two columns: the binomial's pair; under gaussian the two-column words
expect_identical(
  draws(make(pair, family = binomial)),
  draws(make(as.matrix(pair), family = binomial))
)
expect_identical(
  fitOf(pair, family = binomial)$yhat.train,
  fitOf(as.matrix(pair), family = binomial)$yhat.train
)
expect_error(
  make(data.frame(a = y, b = y), family = "gaussian"),
  "a data frame of 2 columns"
)
expect_error(fitOf(data.frame(a = y, b = y)), "leaves ambiguous")

# K columns: counts, under "auto" as under family = "multinomial"
expect_identical(
  draws(make(counts3, family = "multinomial")),
  draws(make(as.matrix(counts3), family = "multinomial"))
)
expect_identical(
  make(counts3)$model@family,
  "multinomial"
)

# a frame with a column that is not numeric is refused, naming the column and
# the vector
mixed <- data.frame(y = y, z = rep(c("a", "b"), length.out = n))
refusal <- "a column that is not numeric ('z'); give the response as a vector, d$y or d[[1]]"
expect_error(make(mixed), refusal, fixed = TRUE)
expect_error(fitOf(mixed), refusal, fixed = TRUE)
expect_error(dbarts::dbartsData(x, mixed), refusal, fixed = TRUE)
expect_error(
  make(data.frame(y = factor(rep(0:1, length.out = n)))),
  "'y'); give the response as a vector",
  fixed = TRUE
)

# the setters
s <- make(y)
y2 <- rnorm(n)
s$setResponse(data.frame(y = y2))
expect_identical(unname(model.frame(s$data)[[1L]]), y2)
expect_error(s$setResponse(mixed), refusal, fixed = TRUE)
expect_error(
  s$setResponse(data.frame(a = y, b = y)),
  "data frame of 2 columns, and this sampler.s response is one column"
)
sb <- make(pair, family = binomial)
sb$setResponse(data.frame(k = 5L - k, f = k))
expect_equal(unname(dbarts:::dataCounts(sb$data)[, 1L]), as.double(5L - k))

# xbart and bartBT read the frame as they read its column
xbartOf <- function(response) {
  dbarts::xbart(
    x,
    response,
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.reps = 2L,
    n.test = 3L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  )
}
expect_identical(xbartOf(data.frame(y = y)), xbartOf(y))
expect_error(xbartOf(mixed), refusal, fixed = TRUE)

# a frame given to $setResponse of a one-column sampler says what to give
local({
  set.seed(1L)
  n <- 30L
  x <- matrix(rnorm(n * 2L), n)
  ctl <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 5L,
    n.burn = 0L,
    updateState = FALSE,
    seed = 1L
  )
  frame <- data.frame(a = rexp(n), b = rbinom(n, 1L, 0.7))
  aft <- dbarts(
    x,
    as.matrix(frame),
    family = "aft",
    control = ctl,
    n.trees = 5L
  )
  # an aft sampler reads a (time, status) frame as creation does
  aft$setResponse(data.frame(a = frame$a * 2, b = 1 - frame$b))
  expect_identical(
    dbarts:::dataResponse(aft$data),
    log(frame$a * 2)
  )
  expect_identical(dbarts:::dataStatus(aft$data), as.double(1 - frame$b))
  expect_error(
    aft$setResponse(cbind(frame, c = frame$b)),
    "an aft sampler's response is a Surv, a two-column (time, status) matrix",
    fixed = TRUE
  )
  gauss <- dbarts(x, rnorm(n), control = ctl, n.trees = 5L)
  expect_error(gauss$setResponse(frame), "data frame of 2 columns.*d\\$y")
  expect_error(
    dbarts(
      x,
      data.frame(a = rnorm(n), b = rnorm(n)),
      control = ctl,
      n.trees = 5L
    ),
    "a data frame of 2 columns, which family"
  )
})
