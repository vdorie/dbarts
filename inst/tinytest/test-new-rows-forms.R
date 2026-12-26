# the weights and the offset of new rows are read as a fit reads its own: a
# matrix of one column or one row, an array of one dimension and a vector or a
# matrix of the Matrix package give what the plain vector gives, in a data frame
# and in a plain list of columns, whether the fit finds them in the new rows or
# they are given to predict

if (!requireNamespace("Matrix", quietly = TRUE)) {
  exit_file("Matrix not available")
}

n <- 30L
m <- 7L
set.seed(5)
d <- data.frame(a = rnorm(n), b = rnorm(n), w = rep_len(1:3, n) / 2)
d$o <- rnorm(n)
d$y <- d$a + d$o + rnorm(n)
d$binary <- as.integer(d$y > 0)
d$zero <- as.integer(rep_len(c(1, 1, 0), n))
d$count <- rpois(n, 2)
d$ordered <- factor(rep_len(1:3, n), ordered = TRUE)
d$category <- factor(rep_len(letters[1:3], n))
new <- list(
  a = rnorm(m),
  b = rnorm(m),
  w = c(0, 1:6) / 2,
  zero = rep_len(c(1, 0), m),
  o = rnorm(m)
)
g <- rep_len(1:3, n)
gNew <- rep_len(1:3, m)

forms <- list(
  column = function(v) matrix(v, ncol = 1L),
  row = function(v) matrix(v, nrow = 1L),
  array = function(v) array(v, length(v)),
  Matrix = function(v) Matrix::Matrix(v, ncol = 1L),
  sparse = function(v) Matrix::Matrix(v, ncol = 1L, sparse = TRUE),
  sparseVector = function(v) methods::as(v, "sparseVector")
)

fitted <- function(..., door = dbarts::bart) {
  extra <- if (identical(door, dbarts::rbart_vi)) list(n.thin = 1L)
  suppressWarnings(
    do.call(
      door,
      c(
        list(...),
        extra,
        list(
          n.trees = 5L,
          n.samples = 4L,
          n.burn = 2L,
          n.chains = 1L,
          n.threads = 1L,
          keepTrees = TRUE,
          verbose = FALSE,
          seed = 3L
        )
      )
    ),
    classes = "dbartsDeprecatedWarning"
  )
}
# the predictions and the messages that came with them
predicted <- function(fit, newdata, ...) {
  if (inherits(fit, "rbart")) {
    predictor <- function(...) predict(fit, newdata, group.by = gNew, ...)
  } else {
    predictor <- function(...) predict(fit, newdata, ...)
  }
  said <- NULL
  set.seed(8)
  draws <- withCallingHandlers(predictor(...), warning = function(w) {
    said <<- c(said, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  # a data frame's rows have names, a list's none
  list(unname(draws), said)
}
# the new rows as a data frame, for a column one can hold, and as a list
holders <- function(rows, name, value) {
  asList <- rows
  asList[[name]] <- value
  held <- list(list = asList)
  if (NROW(value) == m) {
    frame <- as.data.frame(rows)
    frame[[name]] <- value
    held$frame <- frame
  }
  held
}

# ---- weights the fit read from a column ---------------------------------------

fits <- list(
  gaussian = fitted(y ~ a + b, d, weights = quote(w)),
  binary = fitted(binary ~ a + b, d, weights = quote(zero)),
  nbinom = fitted(count ~ a + b, d, weights = quote(zero), family = "nbinom"),
  ordinal = fitted(
    ordered ~ a + b,
    d,
    weights = quote(zero),
    family = "ordinal"
  ),
  multinomial = fitted(
    category ~ a + b,
    d,
    weights = quote(zero),
    family = "multinomial"
  ),
  hurdle = fitted(
    pmax(y, 0) ~ a + b,
    d,
    weights = quote(zero),
    family = "hurdle.lognormal"
  ),
  rbart = fitted(
    y ~ a + b,
    d,
    group.by = g,
    weights = quote(w),
    door = dbarts::rbart_vi
  )
)
for (name in names(fits)) {
  fit <- fits[[name]]
  column <- if (name %in% c("gaussian", "rbart")) "w" else "zero"
  plain <- predicted(fit, as.data.frame(new), type = "ppd")
  # the column is read: a weight of 0 gives a row of NA
  expect_true(anyNA(plain[[1L]]), info = name)
  expect_null(plain[[2L]], info = name)
  expect_identical(predicted(fit, new, type = "ppd"), plain, info = name)
  for (form in names(forms)) {
    rows <- holders(new, column, forms[[form]](new[[column]]))
    for (holder in names(rows)) {
      expect_identical(
        predicted(fit, rows[[holder]], type = "ppd"),
        plain,
        info = paste(name, form, holder)
      )
    }
  }
}
# a fit made from each form reads new rows as the plain fit does
plain <- predicted(fits$gaussian, new, type = "ppd")
for (form in names(forms)) {
  # a data frame holds no matrix of one row, and a plain list given to a fit no
  # value of the Matrix package
  own <- if (form == "row") as.list(d) else d
  own$w <- forms[[form]](d$w)
  expect_identical(
    predicted(fitted(y ~ a + b, own, weights = quote(w)), new, type = "ppd"),
    plain,
    info = form
  )
}
own <- as.list(d)
own$o <- matrix(d$o, 1L)
expect_identical(
  predicted(fitted(y ~ a + b, own, offset = quote(o)), new),
  predicted(fitted(y ~ a + b, d, offset = quote(o)), new)
)

# ---- an offset the fit read from a column -------------------------------------

fits <- list(
  argument = fitted(y ~ a + b, d, offset = quote(o)),
  term = fitted(y ~ a + b + offset(o), d),
  hurdle = fitted(
    pmax(y, 0) ~ a + b,
    d,
    offset = quote(o),
    family = "hurdle.lognormal"
  ),
  rbart = fitted(
    y ~ a + b + offset(o),
    d,
    group.by = g,
    door = dbarts::rbart_vi
  )
)
for (name in names(fits)) {
  fit <- fits[[name]]
  plain <- predicted(fit, as.data.frame(new))
  expect_identical(predicted(fit, new), plain, info = name)
  for (form in names(forms)) {
    rows <- holders(new, "o", forms[[form]](new$o))
    for (holder in names(rows)) {
      expect_identical(
        predicted(fit, rows[[holder]]),
        plain,
        info = paste(name, form, holder)
      )
    }
  }
}

# ---- weights and an offset given to predict -----------------------------------

fits <- list(
  bart = fitted(y ~ a + b, d),
  rbart = fitted(y ~ a + b, d, group.by = g, door = dbarts::rbart_vi)
)
for (name in names(fits)) {
  fit <- fits[[name]]
  plain <- predicted(fit, new, offset = new$o, weights = new$w, type = "ppd")
  for (form in names(forms)) {
    for (rows in list(new, as.data.frame(new), cbind(a = new$a, b = new$b))) {
      expect_identical(
        predicted(
          fit,
          rows,
          offset = forms[[form]](new$o),
          weights = forms[[form]](new$w),
          type = "ppd"
        ),
        plain,
        info = paste(name, form, class(rows)[1L])
      )
    }
  }
}
# a list's rows are its columns' and not their number
expect_error(
  predict(fits$bart, new, offset = matrix(1:5, 1L)),
  "'offset' must be a numeric vector"
)

# ---- one reader of the test offset --------------------------------------------

sampler <- fits$bart$fit
x <- cbind(a = new$a, b = new$b)
readers <- list(
  predict = function(o) sampler$predict(x, o),
  setTestOffset = function(o) {
    sampler$setTestPredictor(x)
    sampler$setTestOffset(o)
    sampler$data@offset.test
  },
  setTestPredictorAndOffset = function(o) {
    sampler$setTestPredictorAndOffset(x, o)
    sampler$data@offset.test
  }
)
for (name in names(readers)) {
  reader <- readers[[name]]
  expect_identical(reader(2), reader(rep(2, m)), info = name)
  for (form in names(forms)) {
    expect_identical(
      reader(forms[[form]](new$o)),
      reader(new$o),
      info = paste(name, form)
    )
  }
  expect_error(
    reader(1:3),
    "'offset.test' must have the same number of rows as 'x.test'",
    info = name
  )
  expect_error(reader(c(NA, new$o[-1L])), "missing values", info = name)
  expect_error(reader(x), "'offset.test' must be a numeric vector", info = name)
}
sampler$setTestPredictor(NULL)
expect_error(sampler$setTestOffset(1), "test matrix is NULL")
expect_null(sampler$setTestOffset(NULL))
