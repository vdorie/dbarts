# a matrix of one column, as scale(x) returns, a matrix of one row, as
# t(b) %*% t(Z) is, and a one-dimensional array are read as their vector wherever
# a value for each row is given; a matrix of any other shape and a data frame are
# not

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

# a matrix of one row that holds a value for each row is its vector too, as
# t(b) %*% t(Z) is; one of another length is refused
several <- "must be a numeric vector of length n or a single number; a "
aRow <- paste0(several, "1 x [0-9]+ matrix was supplied$")
for (name in names(doors)) {
  door <- doors[[name]]
  expect_identical(door(t(w)), door(w), info = name)
  expect_error(door(t(w[-1L])), paste0(aRow, "|", message), info = name)
}
s <- sampler(x, d$y)
s$run(1L, 2L)
expect_error(s$predict(x, matrix(w, n / 2L)), several)
expect_error(s$predict(x, t(w[-1L])), aRow)
expect_identical(s$predict(x, t(w)), s$predict(x, w))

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
expect_error(
  bart(x, factor(rep_len(1:3, n)), offset = t(w)),
  "same number of rows"
)
expect_error(
  sampler(x, counts, family = "multinomial", offset = t(w)),
  "one column per category"
)
# its offset of one test row is one row of the categories, as many as they are
shifted <- function(offset, rows = 1L) {
  bart(
    x,
    factor(rep_len(1:3, n)),
    x[rows, , drop = FALSE],
    offset.test = offset
  )$yhat.test
}
expect_equal(
  as.vector(shifted(t(1:3))),
  as.vector(shifted(rbind(1:3, 0), 1:2)[, 1L, ])
)

# with one row, one column and one row are the same matrix, and a matrix of one
# row and several columns is not a value for it
s <- sampler(x, d$y, x[1L, , drop = FALSE])
s$setTestOffset(matrix(2))
expect_identical(s$data@offset.test, 2)
expect_error(s$setTestOffset(t(1:2)), "a 1 x 2 matrix was supplied")
expect_error(s$setOffset(array(w, c(2L, 2L, n / 4L))), "a 2 x 2 x 10 array")

# predict at new rows and at the fit's own, for the fits that keep their draws
# apart, and survival curves
keep <- function(...) bart(..., keepTrees = TRUE)
event <- rep_len(c(1, 1, 0), n)
fits <- list(
  gaussian = keep(x, d$y),
  forests = keep(y ~ a + forest(b, basis = w), d),
  nbinom = keep(x, rep_len(0:4, n), family = "nbinom"),
  ordinal = keep(x, rep_len(1:3, n), family = "ordinal"),
  hurdle = keep(x, pmax(d$y, 0), family = "hurdle.lognormal"),
  hazard = keep(x, cbind(rep_len(1:3, n), event), x, family = "hazard"),
  aft = keep(x, cbind(exp(d$y), event), x, family = "aft")
)
answers <- list(
  newdata = function(fit, o) {
    data <- if (inherits(fit, "bartHurdle")) x else d
    if (is.null(fit$periods)) predict(fit, data, offset = o)
  },
  training = function(fit, o) predict(fit, offset = o),
  holed = function(fit, o) {
    predict(fit, offset = replace(o, 3L, NA), na.action = na.omit)
  }
)
survivals <- list(
  function(fit, o) predict(fit, type = "survival", times = 1:2, offset = o),
  function(fit, o) predict(fit, x, type = "survival", times = 1:2, offset = o),
  function(fit, o) {
    extract(fit, type = "survival", times = 1:2, offset = o, sample = "test")
  }
)
for (name in names(fits)) {
  survival <- name %in% c("hazard", "aft")
  for (answer in if (survival) survivals else answers) {
    given <- answer(fits[[name]], w)
    expect_identical(answer(fits[[name]], t(w)), given, info = name)
    expect_error(
      answer(fits[[name]], matrix(w, 2L)),
      paste0(several, "2 x 20 matrix"),
      info = name
    )
  }
}

# a response is read alike when a sampler is made, whole numbers and labels
# included, which a matrix of as many columns would make counts of categories
xbarted <- function(...) {
  dbarts::xbart(
    ...,
    n.trees = 4L,
    n.samples = 3L,
    n.burn = c(2L, 1L),
    n.reps = 1L,
    n.threads = 1L,
    seed = 1L
  )
}
legacy <- function(...) {
  dbarts::bartBT(
    ...,
    ntree = 4L,
    ndpost = 3L,
    nskip = 2L,
    verbose = FALSE,
    seed = 1L
  )
}
half <- function(o) o[1:20, ]
responseDoors <- list(
  bart = function(y, ...) bart(x, y, ...)$yhat.train,
  bartBT = function(y) legacy(x, y)$yhat.train,
  xbart = function(y) xbarted(x, y),
  dbarts = function(y) as.vector(dbarts:::dataResponse(sampler(x, y)$data)),
  dbartsData = function(y) dbarts::dbartsData(x, y)@y,
  na.action = function(y) {
    dbarts:::dataResponse(sampler(x, y, na.action = half)$data)
  }
)
for (name in names(responseDoors)) {
  door <- responseDoors[[name]]
  for (y in list(d$y, binary)) {
    expect_identical(door(t(y)), door(y), info = name)
    for (shape in list(matrix(y, 2L), t(y[-1L]))) {
      expect_error(
        door(shape),
        "an n x (20|39) matrix|same number of rows|same number of observations",
        info = name
      )
    }
  }
}
labels <- rep_len(c("u", "v", "w"), n)
for (family in c("auto", "multinomial")) {
  expect_identical(
    responseDoors$bart(t(labels), family = family),
    responseDoors$bart(labels, family = family)
  )
}
# counts of the categories of one row are its counts, not three rows' values
expect_equal(
  unname(dbarts::dbartsData(x[1L, , drop = FALSE], counts = t(1:3))@counts),
  t(1:3)
)
# what a function of the caller's own is given beside the predictors
expect_identical(
  dbarts:::dataOffset(sampler(x, d$y, offset = t(w), na.action = half)$data),
  w[1:20]
)

# $setResponse and $setWeights take both and stop on any other matrix, which
# holds as many values as rows without a value for each
s <- sampler(x, d$y)
trials <- sampler(cbind(binary, 1L) ~ x, family = "logistic")
setters <- list(
  response = function(v) {
    s$setResponse(v)
    dbarts:::dataResponse(s$data)
  },
  weights = function(v) {
    s$setWeights(abs(v))
    dbarts:::dataWeights(s$data)
  }
)
for (name in names(setters)) {
  set <- setters[[name]]
  given <- set(w)
  expect_identical(set(t(w)), given, info = name)
  expect_identical(set(as.matrix(w)), given, info = name)
  for (shape in list(matrix(w, 2L), t(w[-1L]))) {
    expect_error(
      set(shape),
      paste0(
        if (name == "response") "'y'" else "'weights'",
        " must be a numeric vector of length n; a ",
        paste(dim(shape), collapse = " x "),
        " matrix was supplied"
      ),
      info = name
    )
  }
}
for (shape in list(t(1L - binary), as.matrix(1L - binary))) {
  trials$setResponse(1L - binary)
  given <- dbarts:::dataCounts(trials$data)
  trials$setResponse(binary)
  trials$setResponse(shape)
  expect_identical(dbarts:::dataCounts(trials$data), given)
}

# case weights are read alike when a fit or a sampler is made, by either
# interface and in every family that reads them, and a forest's own weights are
heavy <- rep_len(c(1, 2, 3, 4, 0.5), n)
weightOf <- function(object) dbarts:::dataWeights(object$data)
kinds <- factor(rep_len(1:3, n))
weightDoors <- list(
  dbartsData = function(v) dbarts::dbartsData(x, d$y, weights = v)@weights,
  dbarts = function(v) weightOf(sampler(x, d$y, weights = v)),
  dbartsSubset = function(v) {
    weightOf(sampler(x, d$y, weights = v, subset = n:3))
  },
  dbartsFormula = function(v) {
    weightOf(sampler(y ~ a, d, weights = v, subset = n:3))
  },
  dbartsNoData = function(v) weightOf(sampler(d$y ~ x, weights = v)),
  bart = function(v) bart(x, d$y, weights = v)$yhat.train,
  bartFormula = function(v) bart(y ~ a, d, weights = v)$yhat.train,
  na.action = function(v) {
    weightOf(sampler(x, d$y, weights = v, na.action = half))
  },
  multinomial = function(v) bart(x, kinds, weights = v * 2)$yhat.train,
  multinomialFormula = function(v) {
    bart(kinds ~ a, d, weights = v * 2, family = "multinomial")$yhat.train
  },
  hurdle = function(v) {
    bart(
      x,
      pmax(d$y, 0),
      weights = (v > 2) + 0,
      family = "hurdle.lognormal"
    )$weights
  },
  hazard = function(v) {
    bart(
      x,
      cbind(rep_len(1:3, n), 1),
      weights = (v > 2) + 0,
      family = "hazard"
    )$yhat.train
  },
  bartBT = function(v) legacy(x, d$y, weights = v)$yhat.train,
  bartBTFormula = function(v) legacy(y ~ a, d, weights = v)$yhat.train,
  xbart = function(v) xbarted(x, d$y, weights = v),
  xbartFormula = function(v) xbarted(y ~ a, d, weights = v),
  rbart_vi = function(v) rbart(y ~ a, d, weights = v, group.by = g)$yhat.train,
  setForestWeights = function(v) {
    set.seed(2)
    s <- sampler(x, d$y, forests = list(forest(), forest(basis = w)))
    s$setForestWeights(2L, v)
    s$run(1L, 2L)$train
  }
)
for (name in names(weightDoors)) {
  door <- weightDoors[[name]]
  given <- door(heavy)
  expect_false(identical(door(rev(heavy)), given), info = name)
  expect_identical(door(as.matrix(heavy)), given, info = name)
  expect_identical(door(t(heavy)), given, info = name)
  for (shape in list(matrix(heavy, 2L), t(heavy[-1L]))) {
    expect_error(
      door(shape),
      paste0(
        "'weights' must be a numeric vector of length n",
        if (name != "setForestWeights") " or a single number",
        "; a ",
        paste(dim(shape), collapse = " x "),
        " matrix was supplied"
      ),
      info = name
    )
  }
}

# a matrix of the Matrix package is read as the ordinary one is; Z %*% b, a random
# effect's share of the fit, is one where Z is sparse
if (requireNamespace("Matrix", quietly = TRUE)) {
  Z <- Matrix::sparse.model.matrix(~ 0 + factor(g))
  effect <- c(-1, 0.5, 2, 0)
  product <- Z %*% effect
  u <- effect[g]
  expect_true(isS4(product))
  shapes <- function(v) {
    list(
      Matrix::Matrix(v, ncol = 1L, sparse = FALSE),
      Matrix::Matrix(v, ncol = 1L, sparse = TRUE),
      Matrix::Matrix(v, nrow = 1L, sparse = FALSE),
      methods::as(v, "sparseVector")
    )
  }
  everyDoor <- c(doors, setters, responseDoors)
  for (name in names(everyDoor)) {
    door <- everyDoor[[name]]
    given <- door(u)
    for (shape in c(product, shapes(u))) {
      expect_identical(door(shape), given, info = name)
    }
  }
  for (name in names(weightDoors)) {
    given <- weightDoors[[name]](heavy)
    for (shape in shapes(heavy)) {
      expect_identical(weightDoors[[name]](shape), given, info = name)
    }
  }
  for (name in names(fits)) {
    survival <- name %in% c("hazard", "aft")
    for (answer in if (survival) survivals else answers) {
      given <- answer(fits[[name]], u)
      for (shape in c(product, shapes(u))) {
        expect_identical(answer(fits[[name]], shape), given, info = name)
      }
    }
  }
  expect_error(
    s$setOffset(Matrix::Matrix(w, 2L)),
    paste0(several, "2 x 20 matrix was supplied")
  )
  # a category offset too
  shift <- unname(cbind(u, 0, w))
  held <- function(o) bart(x, kinds, offset = o, offset.test = o, test = x)
  given <- held(shift)
  expect_identical(
    held(Matrix::Matrix(shift))[c("yhat.train", "yhat.test")],
    given[c("yhat.train", "yhat.test")]
  )

  # a value of several columns is read at every door too, and so is what the
  # other families take as a response
  counted <- outer(rep_len(1:3, n), 1:3, "==") * 2
  successes <- cbind(rep_len(0:2, n), 2)
  pair <- cbind(exp(d$y), binary)
  periods <- cbind(rep_len(1:3, n), event)
  softmax <- bart(x, kinds, offset = shift, keepTrees = TRUE)
  category <- function(...) sampler(x, kinds, x, family = "multinomial", ...)
  wide <- list(
    predict = list(shift, function(v) predict(softmax, x, offset = v)),
    training = list(shift, function(v) predict(softmax, offset = v)),
    setCategoryOffset = list(shift, function(v) {
      s <- category()
      s$setCategoryOffset(v)
      s$data@offset.category
    }),
    setCategoryTestOffset = list(shift, function(v) {
      s <- category()
      s$setCategoryTestOffset(v)
      s$data@offset.category.test
    }),
    bart = list(counted, function(v) {
      bart(x, v, family = "multinomial")$yhat.train
    }),
    auto = list(counted, function(v) bart(x, v)$yhat.train),
    dbarts = list(counted, function(v) {
      dbarts:::dataCounts(sampler(x, v, family = "multinomial")$data)
    }),
    dbartsData = list(counted, function(v) {
      dbarts::dbartsData(x, counts = v)@counts
    }),
    setResponse = list(counted, function(v) {
      s <- category()
      s$setResponse(v)
      dbarts:::dataCounts(s$data)
    }),
    aft = list(pair, function(v) bart(x, v, family = "aft")$yhat.train),
    setResponseAft = list(pair, function(v) {
      set.seed(3)
      s <- sampler(x, cbind(exp(-d$y), 1), family = "aft")
      s$setResponse(v)
      s$run(1L, 2L)$train
    }),
    hazard = list(periods, function(v) {
      bart(x, v, family = "hazard")$yhat.train
    }),
    binomial = list(successes, function(v) {
      bart(x, v, family = "binomial")$yhat.train
    })
  )
  for (name in names(wide)) {
    value <- unname(wide[[name]][[1L]])
    door <- wide[[name]][[2L]]
    given <- door(value)
    for (sparse in c(FALSE, TRUE)) {
      expect_identical(
        door(Matrix::Matrix(value, sparse = sparse)),
        given,
        info = name
      )
    }
  }
  weighted <- function(fit, rows = NULL) {
    function(v) {
      set.seed(3)
      if (is.null(rows)) {
        predict(fit, weights = v, type = "ppd")
      } else {
        predict(fit, rows, weights = v, type = "ppd")
      }
    }
  }
  plain <- bart(x, d$y, keepTrees = TRUE)
  narrow <- list(
    dbartsData = list(d$y, function(v) dbarts::dbartsData(x, v)@y),
    hurdle = list(pmax(d$y, 0), function(v) {
      bart(x, v, family = "hurdle.lognormal")$sigma
    }),
    predictWeights = list(heavy, weighted(plain, x)),
    trainingWeights = list(heavy, weighted(plain))
  )
  for (name in names(narrow)) {
    door <- narrow[[name]][[2L]]
    given <- door(narrow[[name]][[1L]])
    for (shape in shapes(narrow[[name]][[1L]])) {
      expect_identical(door(shape), given, info = name)
    }
  }
  expect_identical(weighted(plain, x)(t(heavy)), weighted(plain, x)(heavy))
  expect_error(
    sampler(x, Matrix::Matrix(pair), family = "gaussian"),
    "matrix"
  )
}
