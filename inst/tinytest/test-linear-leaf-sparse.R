# A linear leaf takes a covariate however its column is stored, and storage
# changes no result: every way a covariate's values reach the leaf gives the
# draws of the same values in a plain matrix, bit for bit. Sparse columns are
# held as codes (a density threshold of 0) and as rank bitmaps (1).

if (!requireNamespace("Matrix", quietly = TRUE)) {
  exit_file("Matrix not available")
}

n <- 200L
rowsOf <- function(seed) {
  set.seed(seed)
  # level "c" is rare enough that its indicator is stored sparse, "b" is not;
  # v is mostly zero, with missing values
  rows <- data.frame(
    x = rnorm(n),
    g = factor(sample(rep(c("a", "b", "c"), c(90L, 90L, 20L)))),
    v = ifelse(runif(n) < 0.15, round(rnorm(n), 2), 0)
  )
  rows$v[c(3L, 50L)] <- NA
  rows$y <- rows$x *
    (1 + 2 * (rows$g == "c")) +
    ifelse(is.na(rows$v), 0, rows$v) +
    rnorm(n, 0, 0.3)
  rows
}
plain <- function(rows) {
  cbind(
    x = rows$x,
    g.a = as.double(rows$g == "a"),
    g.b = as.double(rows$g == "b"),
    g.c = as.double(rows$g == "c"),
    v = rows$v
  )
}
# the same predictors, in the two ways a covariate comes to be stored sparse:
# by the package, a rare level or a column of a data frame, and by the user
storages <- list(
  frame = function(rows) {
    result <- rows[c("x", "g")]
    result$v <- methods::as(rows$v, "sparseVector")
    result
  },
  dgCMatrix = function(rows) {
    methods::as(Matrix::Matrix(plain(rows), sparse = TRUE), "dgCMatrix")
  }
)
covariates <- c("g.c", "x", "v")
before <- rowsOf(1L)
after <- rowsOf(2L)
tested <- rowsOf(3L)[1:40, ]

samplerOn <- function(x, test, threshold, ...) {
  dbarts(
    x,
    before$y,
    test = test,
    leaf.prior = linear(covariates),
    factors = "indicators",
    # the estimate from a sparse design differs in its last bit
    sigest = 1,
    n.trees = 10L,
    control = dbartsControl(
      n.chains = 2L,
      n.threads = 1L,
      n.samples = 5L,
      seed = 11L,
      updateState = FALSE,
      sparseDensityThreshold = threshold
    ),
    ...
  )
}
draws <- function(sampler) {
  sampler$run(5L, 5L)[c("train", "test", "sigma", "varcount")]
}

for (storage in names(storages)) {
  stored <- storages[[storage]]
  for (threshold in 0:1) {
    held <- samplerOn(stored(before), stored(tested), threshold)
    twin <- samplerOn(plain(before), plain(tested), threshold)
    expect_true(all(vapply(
      c(4L, 5L),
      dbarts:::predictorColumnIsSparseBacked,
      NA,
      x = dbarts:::dataPredictors(held$data)
    )))
    same <- function(what, ...) {
      expect_identical(
        draws(held),
        draws(twin),
        info = paste(what, storage, threshold)
      )
    }
    same("creation, with test rows")

    # new rows, in either storage, and the rows of the sampler
    expect_identical(
      held$predict(stored(tested)),
      twin$predict(plain(tested))
    )
    expect_identical(held$predict(plain(tested)), twin$predict(plain(tested)))
    expect_identical(twin$predict(stored(tested)), twin$predict(plain(tested)))
    expect_identical(
      held$getTrees(newdata = stored(tested)),
      twin$getTrees(newdata = plain(tested))
    )

    # test rows of the other storage
    held$setTestPredictor(plain(after))
    twin$setTestPredictor(stored(after))
    same("test rows of the other storage")
    held$setTestPredictor(stored(tested))
    twin$setTestPredictor(plain(tested))
    same("sparse test rows")
    shift <- seq_len(n) / n
    held$setTestPredictorAndOffset(stored(after), shift)
    twin$setTestPredictorAndOffset(plain(after), shift)
    same("sparse test rows and their offset")

    # a copy, and a sampler saved and read back
    held <- held$copy()
    twin <- twin$copy()
    same("a copy")
    for (sampler in list(held, twin)) {
      sampler$storeState()
    }
    held <- unserialize(serialize(held, NULL))
    twin <- unserialize(serialize(twin, NULL))
    same("read back")

    # one covariate, then every predictor, with and without what is derived
    # from them
    rare <- as.double(after$g == "c")
    for (derive in c(FALSE, TRUE)) {
      for (sampler in list(held, twin)) {
        sampler$setPredictor(
          rare,
          "g.c",
          forceUpdate = TRUE,
          updateStandardization = derive
        )
      }
      same("one covariate")
      held$setPredictor(
        stored(after),
        forceUpdate = TRUE,
        updateCutPoints = if (derive) "position" else "none",
        updateStandardization = derive
      )
      twin$setPredictor(
        plain(after),
        forceUpdate = TRUE,
        updateCutPoints = if (derive) "position" else "none",
        updateStandardization = derive
      )
      same("every predictor")
      rare <- as.double(before$g == "c")
    }
    # an update that empties a leaf is refused, and the covariate's old values
    # stand
    expect_false(held$setPredictor(rep(0, n), "x"))
    expect_false(twin$setPredictor(rep(0, n), "x"))
    same("a refused update")
    full <- rep(1, n)
    expect_false(held$setPredictor(full, "g.c"))
    expect_false(twin$setPredictor(full, "g.c"))
    same("a refused update of the sparse covariate")

    # some rows of a covariate that is dense, beside those that are not. The
    # rows that took their values are the same ones
    if (storage == "frame") {
      rows <- before$x
      rows[1:50] <- after$x[1:50]
      took <- lapply(list(held, twin), function(sampler) {
        sampler$setPredictor(rows, "x", forceUpdate = "partial")
      })
      expect_true(any(took[[1L]]))
      expect_identical(took[[1L]], took[[2L]])
      same("some rows of a covariate")
    }

    # the center and scale taken again from the rows in
    active <- rep(c(1, 1, 0), length.out = n)
    for (sampler in list(held, twin)) {
      sampler$setActiveRows(active, updateStandardization = TRUE)
    }
    same("rows left out")

    held$setData(dbartsData(
      stored(before),
      before$y,
      stored(tested),
      factors = "indicators"
    ))
    twin$setData(dbartsData(plain(before), before$y, plain(tested)))
    same("new data")
    # and new data in the other storage
    held$setData(dbartsData(plain(after), after$y, plain(tested)))
    twin$setData(dbartsData(
      stored(after),
      after$y,
      stored(tested),
      factors = "indicators"
    ))
    same("new data in the other storage")
  }
}

# at() on a fit, whose test rows are the training rows with the factor changed
fitOf <- function(...) {
  bart(
    ...,
    leaf.prior = linear(c("g.c", "x")),
    sigest = 1,
    n.trees = 10L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 2L,
    n.threads = 1L,
    keepTrees = TRUE,
    seed = 5L,
    verbose = FALSE
  )
}
frame <- before[c("x", "g", "y")]
design <- plain(before)[, c("x", "g.a", "g.b", "g.c")]
levelsSet <- at(g = list("a", "c"))
fit <- fitOf(y ~ x + g, data = frame, factors = "indicators", test = levelsSet)
twin <- fitOf(
  design,
  before$y,
  test = at(
    g.a = list(1, 0),
    g.b = 0,
    g.c = 1 - g.a
  )
)
expect_identical(as.vector(fit$yhat.train), as.vector(twin$yhat.train))
expect_identical(as.vector(fit$yhat.test), as.vector(twin$yhat.test))
expect_equal(
  as.vector(predict(fit, levelsSet)),
  as.vector(fit$yhat.test),
  tolerance = 1e-12
)

# folds of a cross-validation, each read from the one store
lossOf <- function(...) {
  xbart(
    ...,
    leaf.prior = linear(c("g.c", "x")),
    n.samples = 10L,
    n.burn = c(5L, 3L),
    n.reps = 2L,
    n.trees = 5L,
    k = c(1, 2),
    method = "k-fold",
    n.test = 4L,
    n.threads = 1L,
    seed = 4L,
    sigest = 1
  )
}
expect_identical(
  lossOf(y ~ x + g, frame, factors = "indicators"),
  lossOf(design, before$y)
)

# an infinite value is refused by its row, wherever it is stored, and before a
# starting sigma is estimated from it
infinite <- before
infinite$v[7L] <- Inf
for (stored in c(plain, storages$dgCMatrix)) {
  expect_error(
    samplerOn(stored(infinite), NULL, 1),
    pattern = "\"v\" holds an infinite value (row 7)",
    fixed = TRUE
  )
  expect_error(
    dbarts(stored(infinite), before$y, leaf.prior = linear("v")),
    pattern = "\"v\" holds an infinite value (row 7)",
    fixed = TRUE
  )
}
