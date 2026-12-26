# A model of several forests and a multinomial one take sparse predictors, at
# creation and at every door that a sampler of dense predictors has. The draws
# are those of the same values held dense, bit for bit, with each sparse column
# stored as codes (a density threshold of 0) or as a rank bitmap (1).

suppressMessages(library(Matrix))

set.seed(31)
n <- 120L
sparseValues <- function(n) {
  x <- matrix(round(runif(4L * n), 2), n, 4L)
  for (j in 1:3) {
    x[runif(n) > c(0.15, 0.2, 0.5)[j], j] <- 0
  }
  colnames(x) <- paste0("x", 1:4)
  x
}
asSparse <- function(x) {
  methods::as(Matrix::Matrix(x, sparse = TRUE), "dgCMatrix")
}
x <- sparseValues(n)
x.other <- sparseValues(n)
x.new <- sparseValues(15L)
y <- 3 * (x[, 1L] > 0) - 2 * (x[, 2L] > 0) + 2 * x[, 3L] + rnorm(n, 0, 0.3)
dose <- runif(n)
label <- factor(c("a", "b", "c")[1L + (y > 0.2) + (y > 1.5)])
counts <- cbind(a = rpois(n, 1), b = rpois(n, 1 + 2 * (x[, 1L] > 0)), c = 1)
mask <- rep(c(1, 1, 0, 1), length.out = n)

control <- function(threshold, n.threads = 1L) {
  dbartsControl(
    n.chains = 2L,
    n.threads = n.threads,
    n.samples = 5L,
    seed = 9L,
    verbose = FALSE,
    updateState = FALSE,
    keepTrees = TRUE,
    sparseDensityThreshold = threshold
  )
}
models <- list(
  forests = function(x, ...) {
    dbarts(
      x,
      y,
      forests = list(
        dbartsForests$forest(),
        dbartsForests$forest(basis = dose, vars = c("x1", "x3"))
      ),
      sigest = 0.5,
      n.trees = 6L,
      control = control(...)
    )
  },
  label = function(x, ...) {
    dbarts(
      x,
      label,
      family = "multinomial",
      n.trees = 6L,
      control = control(...)
    )
  },
  counts = function(x, ...) {
    dbarts(
      x,
      counts,
      family = "multinomial",
      n.trees = 6L,
      control = control(...)
    )
  }
)
draws <- function(sampler) {
  sampler$run(2L, 5L)[c("train", "test", "sigma", "varcount")]
}
# what a sampler gives at rows of its own choosing, forest by forest where it
# has no one fit there
atRows <- function(sampler, x) {
  if (identical(sampler$model@family, "multinomial")) {
    sampler$predict(x)
  } else {
    sampler$predictForests(x)
  }
}

# each takes a sampler that has run, how predictors are held, and what makes
# another such sampler
doors <- list(
  run = function(s, as, make) NULL,
  predict = function(s, as, make) list(atRows(s, as(x.new)), atRows(s, x.new)),
  getTrees = function(s, as, make) {
    list(s$getTrees(), s$getTrees(current = TRUE))
  },
  setPredictor = function(s, as, make) {
    s$setPredictor(as(x.other), forceUpdate = TRUE)
  },
  setPredictor.tried = function(s, as, make) s$setPredictor(as(x.other)),
  setPredictor.column = function(s, as, make) {
    s$setPredictor(x.other[, 1L], "x1", forceUpdate = TRUE)
  },
  setPredictor.position = function(s, as, make) {
    s$setPredictor(
      as(x.other),
      forceUpdate = TRUE,
      updateCutPoints = "position"
    )
  },
  setPredictor.value = function(s, as, make) {
    s$setPredictor(as(x.other), forceUpdate = TRUE, updateCutPoints = "value")
  },
  setCutPoints = function(s, as, make) {
    s$setCutPoints(list(c(0.2, 0.5, 0.8)), "x1")
    NULL
  },
  setActiveRows = function(s, as, make) {
    s$setActiveRows(mask)
    masked <- draws(s)
    s$setActiveRows(NULL)
    masked
  },
  copy = function(s, as, make) {
    s$storeState()
    draws(s$copy())
  },
  setState = function(s, as, make) {
    s$storeState()
    other <- make()
    other$setState(s$state)
    draws(other)
  },
  reload = function(s, as, make) {
    s$storeState()
    other <- unserialize(serialize(s, NULL))
    list(atRows(other, x.new), draws(other))
  }
)
for (model in names(models)) {
  through <- function(door, as, ...) {
    make <- function() models[[model]](as(x), ...)
    sampler <- make()
    first <- draws(sampler)
    result <- doors[[door]](sampler, as, make)
    list(first, result, draws(sampler))
  }
  for (door in names(doors)) {
    info <- paste(model, door)
    dense <- through(door, identity, 0)
    expect_identical(through(door, asSparse, 0), dense, info = info)
    expect_identical(through(door, asSparse, 1), dense, info = info)
  }
  # the predictors are held as they were given, and the trees split on them
  sampler <- models[[model]](asSparse(x), 1)
  expect_true(
    dbarts:::predictorSourceIsSparse(dbarts:::dataPredictors(sampler$data)),
    info = model
  )
  expect_true(all(apply(draws(sampler)$varcount, 1L, sum) > 0), info = model)
  # two threads draw what one does
  expect_identical(
    draws(models[[model]](asSparse(x), 1, 2L)),
    draws(models[[model]](asSparse(x), 1)),
    info = model
  )
}

# a multinomial sampler's test rows may be sparse too, at creation and after
for (threshold in c(0, 1)) {
  tested <- function(as) {
    sampler <- dbarts(
      as(x),
      label,
      test = as(x.new),
      family = "multinomial",
      n.trees = 6L,
      control = control(threshold)
    )
    first <- draws(sampler)
    sampler$setTestPredictor(as(x.other))
    list(first, draws(sampler))
  }
  dense <- tested(identity)
  expect_identical(dim(dense[[1L]]$test)[1L], 15L)
  expect_identical(tested(asSparse), dense)
}

# a sampler of several forests has no $setData, for sparse predictors as for
# dense ones
sampler <- models$forests(asSparse(x), 1)
expect_error(
  sampler$setData(sampler$data),
  "setData does not support a sampler that carries forest amplitudes",
  fixed = TRUE
)

# a data frame's sparse columns, a sparse factor among them, beside dense ones
# and with values missing
group <- factor(sample(c("u", "v", "w"), n, TRUE, c(0.8, 0.1, 0.1)))
missing <- x[, 1L]
missing[c(4L, 40L)] <- NA
frame <- data.frame(x4 = x[, 4L], x3 = x[, 3L])
denseFrame <- sparseFrame <- frame
denseFrame$x1 <- missing
denseFrame$group <- group
sparseFrame$x1 <- methods::as(missing, "sparseVector")
sparseFrame$group <- sparseFactor(group)
for (model in names(models)) {
  expect_identical(
    draws(models[[model]](sparseFrame, 0)),
    draws(models[[model]](denseFrame, 0)),
    info = model
  )
}

# the saved trees of a single forest count the training rows too, those the
# predictors hold now
treesOf <- function(frame, threshold) {
  sampler <- dbarts(
    frame,
    y,
    sigest = 0.5,
    n.trees = 6L,
    control = control(threshold)
  )
  sampler$run(2L, 5L)
  before <- sampler$getTrees()
  sampler$setPredictor(x.other[, 1L], "x1", forceUpdate = TRUE)
  list(before, sampler$getTrees())
}
dense <- treesOf(denseFrame, 0)
expect_true(all(dense[[1L]]$n[dense[[1L]]$var == -1L] > 0L))
expect_false(identical(dense[[1L]]$n, dense[[2L]]$n))
for (threshold in c(0, 1)) {
  expect_identical(treesOf(sparseFrame, threshold), dense)
}

# a factor of many levels, expanded to indicators, is held as a sparse block
# that no caller asked for
old <- options(dbarts.sparseIndicators = "dense")
wide <- data.frame(
  x4 = x[, 4L],
  group = factor(rep_len(sprintf("l%03d", 1:105), n))
)
indicators <- function(...) {
  sampler <- dbarts(
    wide,
    ...,
    factors = "indicators",
    n.trees = 6L,
    control = control(0)
  )
  list(
    dbarts:::predictorSourceIsSparse(dbarts:::dataPredictors(sampler$data)),
    draws(sampler)
  )
}
fits <- list(
  function() indicators(label, family = "multinomial"),
  function() {
    indicators(
      y,
      forests = list(
        dbartsForests$forest(),
        dbartsForests$forest(basis = dose)
      ),
      sigest = 0.5
    )
  }
)
dense <- lapply(fits, function(fit) fit())
options(old)
for (i in seq_along(fits)) {
  sparse <- fits[[i]]()
  expect_identical(c(dense[[i]][[1L]], sparse[[1L]]), c(FALSE, TRUE))
  expect_identical(sparse[[2L]], dense[[i]][[2L]])
}

# a multinomial formula reads a data frame's sparse columns as every other
# formula fit does: rows cut by 'subset' and dropped by 'na.action', a
# caller's own included, test rows and predict among them
response <- label
response[c(7L, 40L)] <- NA
denseFrame$response <- sparseFrame$response <- response
ownAction <- function(object, ...) {
  object[stats::complete.cases(object), , drop = FALSE]
}
arguments <- list(
  list(),
  list(subset = quote(x4 > 0.2)),
  list(na.action = stats::na.omit),
  list(na.action = stats::na.exclude, subset = 2:90),
  list(na.action = ownAction)
)
for (extra in arguments) {
  fit <- function(data) {
    suppressMessages(do.call(
      bart,
      c(
        list(
          response ~ x4 + x1 + group,
          data,
          test = data[50:58, ],
          family = "multinomial",
          n.trees = 6L,
          n.samples = 5L,
          n.burn = 2L,
          n.chains = 1L,
          n.threads = 1L,
          keepTrees = TRUE,
          seed = 5L,
          verbose = FALSE,
          control = dbartsControl(sparseDensityThreshold = 0)
        ),
        extra
      )
    ))
  }
  info <- paste(names(extra), collapse = " ")
  dense <- fit(denseFrame)
  sparse <- fit(sparseFrame)
  for (part in c("yhat.train", "yhat.test", "varcount", "na.action")) {
    expect_identical(sparse[[part]], dense[[part]], info = paste(info, part))
  }
  expect_identical(fitted(sparse), fitted(dense), info = info)
  expect_identical(
    predict(sparse, sparseFrame[10:20, ]),
    predict(dense, denseFrame[10:20, ]),
    info = info
  )
}
# a caller's own na.action is given a sparse column with every value written
# out, and the fit is that of the same call with the column dense, whatever the
# function does with it
fillIn <- function(columns) {
  function(object, ...) {
    for (name in columns) {
      column <- object[[name]]
      first <- if (is.factor(column)) levels(column)[1L] else 0
      object[[name]][is.na(column)] <- first
    }
    object
  }
}
denseFrame$y <- sparseFrame$y <- y
denseFrame$label <- sparseFrame$label <- label
denseFrame$x4[c(3L, 9L)] <- sparseFrame$x4[c(3L, 9L)] <- NA
sparseFrame$both <- sparseFrame$group
sparseFrame$both[2L] <- NA
denseFrame$both <- replace(denseFrame$group, 2L, NA)
unnamedRows <- function(object) {
  rownames(object) <- NULL
  object
}
for (response in c("y", "label")) {
  fit <- function(terms, data, action, sigest = NULL) {
    bart(
      stats::reformulate(terms, response),
      data,
      na.action = action,
      n.trees = 3L,
      n.samples = 3L,
      n.burn = 0L,
      n.chains = 1L,
      n.threads = 1L,
      seed = 5L,
      verbose = FALSE,
      sigest = sigest,
      control = dbartsControl(sparseDensityThreshold = 0)
    )$yhat.train
  }
  terms <- c("x4", "x1", "group")
  seen <- NULL
  # the starting sigma is given, since a sparse column's is by a regression
  # that agrees with the dense column's only up to rounding; a multinomial fit
  # has none
  sigest <- if (response == "y") 0.5
  expect_identical(
    fit(
      terms,
      sparseFrame,
      function(object, ...) {
        seen <<- object
        fillIn("x4")(object)
      },
      sigest = sigest
    ),
    fit(terms, denseFrame, fillIn("x4"), sigest = sigest),
    info = response
  )
  expect_identical(
    lapply(seen, identity),
    lapply(denseFrame[c(response, terms)], identity),
    info = response
  )
  alike <- function(terms, action) {
    expect_equal(
      fit(terms, sparseFrame, action),
      fit(terms, denseFrame, action),
      info = paste(response, deparse1(action))
    )
  }
  # rows sorted, repeated and dropped, and without names
  complete <- nrow(stats::na.omit(denseFrame[c(response, terms)]))
  for (rows in list(complete:1, c(1L, 1:50, 7L), 11:30)) {
    for (after in list(identity, unnamedRows)) {
      action <- function(object, ...) after(stats::na.omit(object)[rows, ])
      alike(terms, action)
    }
  }
  alike(terms, fillIn("x4"))
  alike(terms, fillIn(c("x4", "x1")))
  alike(c("x1", "both"), fillIn("both"))
  alike("x1", function(object, ...) transform(object, x1 = x1 * 2))
  # one value filled in, with the names kept or not
  withOwn <- function(value, after) {
    function(object, ...) {
      after(transform(object, x1 = replace(x1, is.na(x1), value)))
    }
  }
  for (after in list(identity, unnamedRows)) {
    alike(c("x4", "x1"), withOwn(5, after))
  }
  fillOne <- function(object, ...) {
    object$x1[which(is.na(object$x1))[1L]] <- 5
    object[-5L, ]
  }
  alike(c("x4", "x1"), fillOne)
}

# beside a sparse column a dense offset() term is still the offset, and a
# sparse column the formula does not name is no predictor
held <- dbarts(y ~ x1 + offset(x3), sparseFrame, control = control(0))$data
expect_equal(dbarts:::dataOffset(held), sparseFrame$x3)
expect_identical(colnames(dbarts:::dataPredictors(held)), "x1")
fit <- bart(
  label ~ x4 + group,
  sparseFrame,
  n.trees = 3L,
  n.samples = 2L,
  n.burn = 0L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
expect_identical(dimnames(fit$varcount)[[2L]], c("x4", "group"))
# predictors that are all sparse are predictors
expect_inherits(
  bart(
    response ~ x1 + group,
    sparseFrame,
    n.trees = 3L,
    n.samples = 2L,
    n.burn = 0L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  "bartMultinomial"
)
expect_error(
  bart(response ~ log(x1) + x4, sparseFrame, family = "multinomial"),
  "a sparse column must be its own term",
  fixed = TRUE
)
expect_error(
  bart(response ~ x1 + x4, as.list(sparseFrame), family = "multinomial"),
  "sparse predictors must be specified through the x/y interface",
  fixed = TRUE
)
