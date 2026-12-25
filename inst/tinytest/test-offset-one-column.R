# a matrix of one column, as scale(x) returns, and a one-dimensional array are
# read as their vector wherever an offset for each row is given, as in lm; a
# data frame and a matrix of more columns are not

n <- 40L
set.seed(11)
d <- data.frame(a = rnorm(n), b = rnorm(n), w = rnorm(n))
d$y <- d$a + d$w + rnorm(n)
x <- as.matrix(d[c("a", "b")])
binary <- as.integer(d$y > 0)
g <- rep_len(1:4, n)
w <- as.vector(scale(d$w))
offsets <- list(scale(d$w), array(w, n))

settings <- list(
  n.trees = 4L,
  n.samples = 3L,
  n.burn = 2L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 5L
)
bart <- function(...) do.call(dbarts::bart, c(list(...), settings))
rbart <- function(...) {
  suppressWarnings(
    do.call(dbarts::rbart_vi, c(list(...), settings, n.thin = 1L)),
    classes = "dbartsDeprecatedWarning"
  )
}
sampler <- function(...) {
  dbarts::dbarts(
    ...,
    n.trees = 4L,
    control = dbarts::dbartsControl(
      n.samples = 3L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE,
      updateState = FALSE
    )
  )
}
dataOffsets <- function(data) {
  list(dbarts:::dataOffset(data), data@offset.test)
}

# each door as a function of the offset, returning what the fit made of it
doors <- list(
  bart = function(o) bart(x, d$y, offset = o)$yhat.train,
  bart.formula = function(o) bart(y ~ a + b, d, offset = o)$yhat.train,
  bart.test = function(o) {
    bart(x, d$y, x, offset = w, offset.test = o)$yhat.test
  },
  bart.formula.test = function(o) {
    bart(y ~ a + b, d, d, offset = w, offset.test = o)$yhat.test
  },
  bart.hazard = function(o) {
    fit <- bart(
      x,
      cbind(rep_len(1:3, n), 1),
      x,
      family = "hazard",
      offset = o,
      offset.test = o
    )
    fit[c("yhat.train", "yhat.test")]
  },
  bart.hurdle = function(o) {
    fit <- bart(
      x,
      pmax(d$y, 0),
      x,
      family = "hurdle.lognormal",
      offset = list(zero = o, positive = o),
      offset.test = list(zero = o, positive = o)
    )
    fit[c("yhat.train", "yhat.test")]
  },
  bartBT = function(o) {
    set.seed(3)
    dbarts::bartBT(
      x,
      binary,
      binaryOffset = o,
      ntree = 4L,
      ndpost = 3L,
      nskip = 2L,
      verbose = FALSE
    )$yhat.train
  },
  rbart_vi = function(o) {
    fit <- rbart(
      y ~ a + b,
      d,
      d,
      group.by = g,
      group.by.test = g,
      offset = o,
      offset.test = o
    )
    fit[c("yhat.train", "yhat.test")]
  },
  dbarts = function(o) {
    dataOffsets(sampler(x, d$y, x, offset = o, offset.test = o)$data)
  },
  dbartsData = function(o) {
    dataOffsets(dbarts::dbartsData(
      x,
      d$y,
      x,
      subset = 1:20,
      offset = o,
      offset.test = o,
      keep.data = FALSE
    ))
  },
  dbartsData.formula = function(o) {
    dataOffsets(dbarts::dbartsData(
      y ~ a + b,
      d,
      d,
      subset = 1:20,
      offset = o,
      offset.test = o,
      keep.data = FALSE
    ))
  },
  setOffset = function(o) {
    s <- sampler(x, d$y)
    s$setOffset(o)
    dbarts:::dataOffset(s$data)
  },
  setTestOffset = function(o) {
    s <- sampler(x, d$y, x)
    s$setTestOffset(o)
    s$data@offset.test
  },
  setTestPredictorAndOffset = function(o) {
    s <- sampler(x, d$y)
    s$setTestPredictorAndOffset(x, o)
    s$data@offset.test
  }
)
message <- "must be a numeric vector|must be numeric|one value or one per row"
for (name in names(doors)) {
  door <- doors[[name]]
  given <- door(w)
  for (o in offsets) {
    expect_identical(door(o), given, info = name)
  }
  # as many values as rows in all, so that the count alone would take them
  expect_error(door(matrix(w, n / 2L)), message, info = name)
  expect_error(door(cbind(w, w)), message, info = name)
  expect_error(
    door(data.frame(w)),
    paste0(message, "|cannot construct test offset"),
    info = name
  )
}

# a matrix of one row is refused, with what to do
aRow <- "a 1 x [0-9]+ matrix was supplied; use as.vector\\(\\) to make it a vector$"
for (name in setdiff(names(doors), "hazard")) {
  expect_error(doors[[name]](t(w)), aRow, info = name)
}
s <- sampler(x, d$y)
s$run(1L, 2L)
several <- "must be a numeric vector of length n or a single number; a "
expect_error(s$predict(x, matrix(w, n / 2L)), several)
expect_error(s$predict(x, t(w)), aRow)

# a logical column is taken where a logical vector is, and refused elsewhere
# for its type
flag <- w > 0
s$setOffset(flag)
kept <- model.offset(model.frame(s$data))
s$setOffset(as.matrix(flag))
expect_identical(model.offset(model.frame(s$data)), kept)
expect_identical(s$predict(x, as.matrix(flag)), s$predict(x, flag))
expect_error(dbartsData(x, d$y, offset = as.matrix(flag)), "must be numeric")

# a multinomial fit's offset has a column for each category, and one column is
# one category's
expect_error(
  dbartsData(
    x,
    counts = matrix(1L, n, 3L),
    offset = as.matrix(w)
  ),
  "must have one column per category \\(K = 3\\); a 40 x 1 matrix was supplied"
)

# what the fit kept of it is a vector
kept <- doors$dbartsData(offsets[[2L]])
expect_identical(kept, list(w[1:20], w))

# the formula's own offset() term is added to it in predict
fit <- bart(y ~ a + b + offset(w), d, keepTrees = TRUE)
expect_identical(
  predict(fit, d, offset = offsets[[1L]]),
  predict(fit, d, offset = w)
)

# a binomial's two columns of counts take one, and a multinomial fit still
# needs a column for each category
counts <- cbind(rep_len(1:3, n), 2L)
expect_identical(
  bart(x, counts, family = "logistic", offset = offsets[[1L]])$yhat.train,
  bart(x, counts, family = "logistic", offset = w)$yhat.train
)
expect_error(
  dbarts::dbartsData(x, counts = cbind(counts, 1L), offset = offsets[[1L]]),
  "one column per category"
)
expect_error(
  bart(x, factor(rep_len(1:3, n)), offset = offsets[[1L]]),
  "3 categories"
)
expect_error(
  sampler(x, counts, family = "multinomial", offset = offsets[[1L]]),
  "one column per category"
)
