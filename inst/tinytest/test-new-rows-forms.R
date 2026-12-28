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
  MatrixRow = function(v) Matrix::Matrix(v, nrow = 1L),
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
# the new rows as a data frame, for a column one can hold, and as a list, with
# the column in every place, the first among them, which shows no row count
holders <- function(rows, name, value) {
  asList <- rows
  asList[[name]] <- value
  held <- lapply(seq_along(rows), function(place) {
    append(asList[names(rows) != name], asList[name], place - 1L)
  })
  names(held) <- paste("list", seq_along(rows))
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
# a matrix, one of the Matrix package and a vector with names, which are to have
# the fit's columns and no other
read <- new[c("a", "b", "w", "o")]
fit <- fitted(y ~ a + b + w + o, d, weights = quote(w), offset = quote(o))
plain <- predicted(fit, read, type = "ppd")
expect_true(anyNA(plain[[1L]]))
for (rows in list(
  do.call(cbind, read),
  Matrix::Matrix(do.call(cbind, read)),
  methods::as(
    Matrix::Matrix(do.call(cbind, read), sparse = TRUE),
    "CsparseMatrix"
  )
)) {
  expect_identical(
    predicted(fit, rows, type = "ppd"),
    plain,
    info = class(rows)
  )
}
# one row, one of them the row of weight 0
for (i in 1:2) {
  one <- predicted(fit, as.data.frame(read)[i, ], type = "ppd")
  expect_identical(anyNA(one[[1L]]), i == 1L)
  expect_null(one[[2L]])
  for (rows in list(
    lapply(read, `[`, i),
    sapply(read, `[`, i),
    do.call(cbind, read)[i, , drop = FALSE],
    lapply(read, function(v) matrix(v[i])),
    lapply(read, function(v) Matrix::Matrix(v[i]))
  )) {
    expect_identical(predicted(fit, rows, type = "ppd"), one)
  }
}
# a value a fit does not take as weights is refused, in place of a draw that is
# said to have none
unfit <- list(
  "must be a numeric vector of length n; a 7 x 2 matrix" = cbind(new$w, new$w),
  "must be numeric" = as.character(new$w),
  "must be numeric" = factor(new$w),
  "must be numeric" = new$w > 0
)
for (i in seq_along(unfit)) {
  for (rows in holders(new, "w", unfit[[i]])) {
    expect_error(
      predict(fits$gaussian, rows, type = "ppd"),
      paste0("weights column in 'newdata'.*", names(unfit)[i])
    )
  }
}
inverse <- fitted(y ~ a + b, d, weights = quote(1 / w))
expect_error(
  predict(inverse, holders(new, "w", as.character(new$w))$frame, type = "ppd"),
  paste(
    "the weights read from 'newdata' \\(1/w\\) could not be evaluated:",
    "non-numeric argument .*; state the weights in 'weights'"
  )
)
# a fit made from each form reads new rows as the plain fit does
plain <- predicted(fits$gaussian, new, type = "ppd")
for (form in names(forms)) {
  # a data frame holds no matrix of one row, and a plain list given to a fit no
  # value of the Matrix package
  if (form == "MatrixRow") {
    next
  }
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

# what a fit refuses as an offset is refused in the new rows
for (name in names(fits)) {
  for (value in list(factor(new$o), as.character(new$o))) {
    for (rows in holders(new, "o", value)) {
      expect_error(
        predicted(fits[[name]], rows),
        "'offset' must be numeric",
        info = name
      )
    }
  }
}
expect_error(
  predict(fits$argument, holders(new, "o", cbind(new$o, 1))$frame),
  "'offset' must be a numeric vector of length n or a single number; a 7 x 2"
)

# ---- predictors ---------------------------------------------------------------

fits <- list(
  formula = fitted(y ~ a + b, d),
  term = fitted(y ~ poly(a, 2) + b, d),
  frame = fitted(d[c("a", "b")], d$y),
  matrix = fitted(as.matrix(d[c("a", "b")]), d$y),
  rbart = fitted(y ~ a + b, d, group.by = g, door = dbarts::rbart_vi)
)
for (name in names(fits)) {
  plain <- predicted(fits[[name]], as.data.frame(new[1:2]))
  for (form in names(forms)) {
    for (column in c("a", "b")) {
      rows <- holders(new[1:2], column, forms[[form]](new[[column]]))
      rows$both <- lapply(new[1:2], forms[[form]])
      if (name == "term" && form == "column" && column == "a") {
        # poly() itself refuses a matrix of one column, as in lm
        rows$frame <- NULL
      }
      for (holder in names(rows)) {
        expect_equal(
          predicted(fits[[name]], rows[[holder]]),
          plain,
          info = paste(name, form, column, holder)
        )
      }
    }
  }
}
# a list holds a matrix that is one term of the fit
wide <- d
wide$X <- cbind(d$a, d$b)
fit <- fitted(y ~ X + w, wide)
rows <- list(X = cbind(new$a, new$b), w = new$w)
frame <- data.frame(w = new$w)
frame$X <- rows$X
expect_identical(predicted(fit, rows), predicted(fit, frame))
expect_identical(predicted(fit, rows[2:1]), predicted(fit, frame))
# a matrix of one column and a vector stand for one another, in fit and new rows
for (names in list(NULL, "q")) {
  wide$X <- matrix(d$a, ncol = 1L, dimnames = list(NULL, names))
  frame$X <- matrix(new$a, ncol = 1L, dimnames = list(NULL, names))
  vectors <- data.frame(X = new$a, w = new$w)
  fits$shape <- fitted(y ~ X + w, wide)
  plain <- predicted(fits$shape, frame)
  for (rows in list(as.list(frame), vectors, as.list(vectors))) {
    expect_identical(predicted(fits$shape, rows), plain)
  }
  indexed <- fitted(y ~ X[, 1] + w, wide)
  expect_silent(predict(indexed, frame))
}
# and so do the sparse forms, whichever the fit holds
few <- rep_len(c(0, 0, 1, 2), n)
for (held in c("sparse", "sparseVector")) {
  wide$X <- forms[[held]](few)
  fit <- fitted(y ~ X + w, wide)
  plain <- predicted(fit, data.frame(X = few[1:m], w = new$w))
  for (form in names(forms)) {
    rows <- holders(list(X = few[1:m], w = new$w), "X", forms[[form]](few[1:m]))
    for (holder in names(rows)) {
      expect_equal(
        predicted(fit, rows[[holder]]),
        plain,
        info = paste(held, form, holder)
      )
    }
  }
}
# and one value for every row, as in data.frame()
expect_identical(
  predicted(fits$formula, list(a = 1, b = new$b)),
  predicted(fits$formula, data.frame(a = 1, b = new$b))
)

# ---- the trials of a count response -------------------------------------------

d$trials <- rep_len(1:3, n)
d$k <- rep_len(c(0, 1, 1, 2), n)
d$k <- pmin(d$k, d$trials)
d$j <- d$trials - d$k
counts <- c(new[1:2], list(trials = rep_len(c(5, 40), m), k = rep(0, m)))
counts$j <- counts$trials
fits <- list(
  binomial = function(...) {
    fitted(cbind(k, trials - k) ~ a + b, d, family = "binomial", ...)
  },
  multinomial = function(...) {
    fitted(cbind(k, j, 1) ~ a + b, d, family = "multinomial", ...)
  }
)
drawn <- function(fit) {
  set.seed(8)
  unname(extract(fit, "ppd", sample = "test"))
}
for (name in names(fits)) {
  fit <- fits[[name]]()
  frame <- as.data.frame(counts)
  plain <- predicted(fit, frame, type = "ppd")
  expect_true(max(plain[[1L]]) > 5, info = name)
  tested <- fits[[name]](test = frame)
  expect_true(max(drawn(tested)) > 5, info = name)
  for (form in names(forms)) {
    for (column in if (name == "binomial") c("trials", "k") else c("j", "k")) {
      rows <- holders(counts, column, forms[[form]](counts[[column]]))
      for (holder in names(rows)) {
        expect_identical(
          predicted(fit, rows[[holder]], type = "ppd"),
          plain,
          info = paste(name, form, column, holder)
        )
      }
    }
    for (rows in rows[c("list 1", "frame")]) {
      if (!is.null(rows)) {
        expect_identical(
          drawn(fits[[name]](test = rows)),
          drawn(tested),
          info = paste(name, form)
        )
      }
    }
  }
}
counted <- fitted(
  cbind(k, trials - k) ~ a + b + trials + k,
  d,
  family = "binomial"
)
rows <- counts[c("a", "b", "trials", "k")]
expect_identical(
  predicted(counted, do.call(cbind, rows), type = "ppd"),
  predicted(counted, as.data.frame(rows), type = "ppd")
)
expect_error(
  predict(
    fits$binomial(),
    holders(counts, "k", cbind(counts$k, 0))$frame,
    type = "ppd"
  ),
  "the response 'cbind(k, trials - k)' does not give 2 columns of counts",
  fixed = TRUE
)

# ---- the weights and the offset of test rows -----------------------------------

plain <- fitted(
  category ~ a + b,
  d,
  weights = quote(zero),
  family = "multinomial",
  test = as.data.frame(new)
)
shifted <- fitted(y ~ a + b, d, offset = quote(o), test = as.data.frame(new))
expect_true(anyNA(drawn(plain)))
for (form in names(forms)) {
  for (rows in holders(new, "zero", forms[[form]](new$zero))) {
    fit <- fitted(
      category ~ a + b,
      d,
      weights = quote(zero),
      family = "multinomial",
      test = rows
    )
    expect_identical(drawn(fit), drawn(plain), info = form)
  }
  for (rows in holders(new, "o", forms[[form]](new$o))) {
    fit <- fitted(y ~ a + b, d, offset = quote(o), test = rows)
    expect_identical(
      unname(fit$yhat.test),
      unname(shifted$yhat.test),
      info = form
    )
  }
}
expect_error(
  fitted(
    category ~ a + b,
    d,
    weights = quote(zero),
    family = "multinomial",
    test = holders(new, "zero", as.character(new$zero))$frame
  ),
  "weights column in 'test' must be numeric"
)

# every family reads the weights of test rows by one rule: text is refused, and
# an expression without a value for each test row gives none, with a warning at
# the draws that read them
textual <- as.data.frame(new)
textual$w <- letters[1:m]
textual$zero <- letters[1:m]
kinds <- list(
  gaussian = quote(y),
  binary = quote(binary),
  nbinom = quote(count),
  ordinal = quote(ordered),
  multinomial = quote(category)
)
for (name in names(kinds)) {
  family <- if (name %in% c("nbinom", "ordinal", "multinomial")) name
  formula <- eval(call("~", kinds[[name]], quote(a + b)))
  given <- list(formula, d, test = textual)
  given$family <- family
  for (weights in list(quote(zero), quote(zero + 0))) {
    expect_error(
      do.call(fitted, c(given, list(weights = weights)), quote = TRUE),
      "weights.* numeric|numeric.* operator",
      info = name
    )
  }
  given$test <- as.data.frame(new)
  fit <- do.call(
    fitted,
    c(given, list(weights = quote(zero[1:30]))),
    quote = TRUE
  )
  expect_null(fit$weights.test, info = name)
  said <- NULL
  withCallingHandlers(
    expect_false(anyNA(extract(fit, "ppd", sample = "test")), info = name),
    warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  # the column is there, so the warning does not ask for it
  expect_identical(
    said,
    if (name == "gaussian") {
      paste(
        "predictive draws at rows with no weights assume weight 1; the fit's",
        "'zero[1:30]' has values for the training rows alone"
      )
    },
    info = name
  )
  # predict says how to give them
  if (name == "gaussian") {
    expect_warning(
      predict(fit, given$test, type = "ppd"),
      "'zero\\[1:30\\]' has values for the training rows alone, so give predict"
    )
  }
  expect_silent(predict(fit, given$test, type = "ppd", weights = rep(1, m)))
}

# test rows and new rows get the same weights, also where they are as many as the
# fit's: those of the training rows are no other rows'
others <- d[n:1, ]
rates <- list(v = d$w)
v <- d$w
twice <- function(x) 2 * x
half <- n / 2
own <- list(twice = twice, v = v, double = 2)
# weights that a function looks up or works out
byTable <- function(x) c(1, 4, 9)[2 * x]
byLongTable <- function(x) {
  table <- data.frame(at = (1:40) / 4, weight = 40:1)
  table$weight[match(x, table$at)]
}
bySwitch <- function(x) {
  vapply(as.character(x), switch, 0, "0.5" = 1, "1" = 4, 9, USE.NAMES = FALSE)
}
byCuts <- function(x) c(1, 2, 3)[cut(x, c(0, 0.75, 1.25, 2))]
byQuantile <- function(x, y) x + findInterval(y, stats::qnorm((1:9) / 10))
model <- stats::glm(binary ~ a, stats::binomial, d)
byModel <- function(a) {
  stats::predict(model, data.frame(a = a), type = "response")
}
weightsOf <- list(
  list(quote(d$w), NULL),
  list(quote(rates$v), NULL),
  list(quote(v[1:n]), NULL),
  list(quote(rep(1, n)), NULL),
  list(quote(get("v")), quote(v)),
  list(quote(v), quote(v)),
  list(quote(twice(w)), quote(2 * w)),
  list(quote(twice(v)), quote(2 * v)),
  list(quote(twice(d$w)), NULL),
  list(quote(sapply(w, function(z) twice(z))), quote(2 * w)),
  list(quote(sapply(w, twice)), quote(2 * w)),
  list(quote((function(z) twice(z) * 3)(w)), quote(6 * w)),
  list(quote(own$twice(w)), quote(2 * w)),
  list(quote(byTable(w)), quote(c(1, 4, 9)[2 * w])),
  list(quote(byLongTable(w)), quote(41 - 4 * w)),
  list(quote(bySwitch(w)), quote(c(1, 4, 9)[2 * w])),
  list(quote(byCuts(w)), quote(c(1, 2, 3)[2 * w])),
  list(
    quote(byQuantile(w, a)),
    quote(w + findInterval(a, qnorm((1:9) / 10)))
  ),
  list(quote(byModel(a)), quote(plogis(drop(cbind(1, a) %*% coef(model))))),
  list(quote(cumsum(twice(w))), quote(2 * cumsum(w))),
  list(quote(twice(w) * own$double / mean(d$w)), quote(4 * w / mean(d$w))),
  list(quote(twice(w) * v[1:n]), NULL),
  list(quote(twice(w) * own$v), NULL),
  list(quote(twice(w) * rates$v), NULL),
  list(quote(twice(w) * rep(1:2, each = half)), NULL),
  list(quote(w / sum(d$w)), quote(w / sum(d$w)))
)
for (weights in weightsOf) {
  for (rows in list(others, cbind(others, v = 1:n))) {
    info <- deparse1(weights[[1L]])
    known <- all(intersect(all.vars(weights[[2L]]), "v") %in% names(rows))
    wanted <- if (known) eval(weights[[2L]], rows)
    fit <- fitted(y ~ a + b, d, weights = weights[[1L]], test = rows)
    expect_equal(fit$weights.test, wanted, info = info)
    expect_equal(dbarts:::newdataWeightsColumn(fit, rows), wanted, info = info)
    if (is.null(wanted)) {
      said <- if (is.null(weights[[2L]])) {
        paste0("the fit's '", info, "' has values for the training rows alone")
      } else {
        "add the column 'v' to"
      }
      for (draws in list(
        quote(extract(fit, "ppd", sample = "test")),
        quote(predict(fit, rows, type = "ppd"))
      )) {
        expect_warning(eval(draws), said, fixed = TRUE, info = info)
      }
    }
  }
}

# beside a column, a variable with a value for each training row is asked for
fit <- fitted(y ~ a + b, d, weights = quote(twice(w) * v))
expect_warning(predict(fit, others, type = "ppd"), "add the column 'v' to")
expect_silent(predict(fit, cbind(others, v = 1), type = "ppd"))

# a table that a column looks up may have as many values as the data have rows
units <- transform(d, id = n:1)
perUnit <- seq_len(n) / 10
sizes <- data.frame(id = units$id, r = perUnit)
rows <- units[c(4, 9, 2), ]
for (weights in list(
  quote(twice(perUnit[id])),
  quote(twice(w) * sizes$r[match(id, sizes$id)]),
  quote(twice(w) * sizes[match(id, sizes$id), "r"]),
  quote(twice(w) * (1 + id %in% perUnit))
)) {
  fit <- fitted(y ~ a + b, units, weights = weights, test = rows)
  wanted <- eval(weights, rows)
  info <- deparse1(weights)
  expect_equal(fit$weights.test, wanted, info = info)
  expect_equal(dbarts:::newdataWeightsColumn(fit, rows), wanted, info = info)
  expect_silent(extract(fit, "ppd", sample = "test"), info = info)
  expect_silent(predict(fit, rows, type = "ppd"), info = info)
}
# given whole to a function it could be the rows' own values
joined <- function(id, sizes) sizes$r[match(id, sizes$id)]
fit <- fitted(y ~ a + b, units, weights = quote(joined(id, sizes)))
expect_warning(predict(fit, rows, type = "ppd"), "so give predict 'weights'")
lookUp <- function(id, values) values[id]
fit <- fitted(y ~ a + b, units, weights = quote(lookUp(id, perUnit)))
expect_warning(
  predict(fit, rows, type = "ppd"),
  "add the column 'perUnit' to 'newdata', or, for a lookup table, give predict"
)

# What a function reads inside itself is not looked at: one that hides values of
# the training rows gives these to other rows, with no message. This is meant.
hidden <- function(x) x * v
fit <- fitted(y ~ a + b, d, weights = quote(hidden(w)), test = others)
expect_equal(fit$weights.test, others$w * d$w)
expect_silent(predict(fit, others, type = "ppd"))
expect_equal(dbarts:::newdataWeightsColumn(fit, others), others$w * d$w)

# it is run once for the fit and once for each set of other rows, where it may
# draw random numbers
runs <- 0
counted <- function(x) {
  runs <<- runs + 1
  x + stats::runif(length(x))
}
fit <- fitted(y ~ a + b, d, weights = quote(counted(w)))
expect_identical(runs, 1)
set.seed(4)
expect_silent(predict(fit, others[1:7, ], type = "ppd"))
expect_identical(runs, 2)
set.seed(4)
wanted <- others$w[1:7] + stats::runif(7)
set.seed(4)
expect_equal(dbarts:::newdataWeightsColumn(fit, others[1:7, ]), wanted)

# an error in it, or another number of values, stops and says what to do
checked <- function(x) if (any(x > 1.5)) stop("no rate above 1.5") else x
rows <- transform(others[1:3, ], w = 2)
fit <- fitted(y ~ a + b, d, weights = quote(checked(w)))
shorter <- fitted(y ~ a + b, d, weights = quote(hidden(w)))
for (case in list(
  list(
    quote(fitted(y ~ a + b, d, weights = quote(checked(w)), test = rows)),
    "the test weights (checked(w)) could not be evaluated: no rate above 1.5;",
    "leave 'test' out and give predict() 'weights' for those rows"
  ),
  list(
    quote(predict(fit, rows, type = "ppd")),
    "the weights read from 'newdata' (checked(w)) could not be evaluated: no",
    "rate above 1.5; state the weights in 'weights'"
  ),
  list(
    quote(fitted(y ~ a + b, d, weights = quote(hidden(w)), test = rows)),
    "the test weights (hidden(w)) must have one value for each row;",
    "leave 'test' out and give predict() 'weights' for those rows"
  ),
  list(
    quote(predict(shorter, rows, type = "ppd")),
    "the weights read from 'newdata' (hidden(w)) must have one value for each",
    "row; state the weights in 'weights'"
  )
)) {
  expect_error(eval(case[[1L]]), paste(case[[2L]], case[[3L]]), fixed = TRUE)
}
expect_silent(predict(fit, rows, type = "ppd", weights = 1))

# weights passed through a wrapper's dots are read as the direct call reads them,
# where the variables are local to the wrapper's caller
wrap <- function(data, ...) {
  dbarts::bart(
    y ~ a + b,
    data,
    ...,
    n.trees = 5L,
    n.samples = 4L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE,
    seed = 3L
  )
}
local({
  z <- d$w
  double <- function(x) 2 * x
  rows <- others
  rows$z <- rows$w + 1
  bare <- d[c("a", "b", "y")]
  cases <- list(
    "a variable outside the data" = list(quote(z), bare, rows$z),
    "a column of the data" = list(quote(w), d, rows$w),
    "a function of a variable outside" = list(
      quote(double(z)),
      bare,
      2 * rows$z
    ),
    "a function of a column" = list(quote(double(w)), d, 2 * rows$w)
  )
  for (info in names(cases)) {
    expr <- cases[[info]][[1L]]
    data <- cases[[info]][[2L]]
    wanted <- cases[[info]][[3L]]
    for (call in list(
      bquote(wrap(data, weights = .(expr), test = rows)),
      bquote((function(...) wrap(...))(data, weights = .(expr), test = rows))
    )) {
      expect_silent(fit <- eval(call))
      expect_equal(fit$weights.test, wanted, info = info)
      expect_silent(predict(fit, rows, type = "ppd"))
      expect_equal(
        dbarts:::newdataWeightsColumn(fit, rows),
        wanted,
        info = info
      )
    }
    # the object's frame finds them again
    expect_silent(
      object <- eval(bquote(
        (function(...) dbarts::dbartsData(y ~ a + b, data, ...))(
          weights = .(expr)
        )
      ))
    )
    expect_equal(
      model.frame(object)[["(weights)"]],
      eval(expr, data),
      info = info
    )
  }
  # a value handed over has no expression to read, and the warning says so
  fit <- do.call(wrap, list(bare, weights = z))
  expect_warning(
    predict(fit, rows, type = "ppd"),
    "the fit's weights have values for the training rows alone",
    fixed = TRUE
  )
})

# a fit from a data object takes each of the weights and the offset with the
# values it was first read with, whatever the formula or the other one calls the
# same name
sampled <- function(x, ...) {
  dbarts::bart(
    x,
    ...,
    n.trees = 5L,
    n.samples = 4L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 3L
  )
}
held <- function(formula, data, ...) dbarts::dbartsData(formula, data, ...)
local({
  bare <- d[c("a", "b", "y")]
  # formulas made where the caller's variables are not in sight, the first two
  # with a 'k' of their own, the second with an 'o'
  apart <- function(code) {
    eval(substitute(code), new.env(parent = globalenv()))
  }
  shared <- apart({
    k <- 1
    y ~ a + I(b * k)
  })
  others <- apart({
    k <- 1
    o <- c(rep(c(0.5, 1, 1.5), 10))
    y ~ a + b
  })
  plain <- apart(y ~ a + b)
  z <- d$w
  k <- 2
  same <- function(object, formula, ...) {
    wanted <- sampled(dbarts::dbartsData(formula, bare, ...))
    fit <- sampled(object)
    expect_equal(fit$weights, wanted$weights)
    expect_equal(fit$yhat.train, wanted$yhat.train)
    frame <- model.frame(object)
    expected <- model.frame(dbarts::dbartsData(formula, bare, ...))
    for (name in c("(weights)", "(offset)")) {
      expect_equal(frame[[name]], expected[[name]])
    }
  }
  same(held(shared, bare, weights = z + k), shared, weights = d$w + 2)
  same(held(shared, bare, offset = z * k), shared, offset = d$w * 2)
  same(
    held(others, bare, weights = z * k, offset = o * k),
    others,
    weights = d$w * 2,
    offset = rep(c(0.5, 1, 1.5), 10)
  )
  # an offset alone, by a name that only the caller has
  same(held(plain, bare, offset = z), plain, offset = d$w)
})

# a multinomial fit reads them where they were written too, and a call evaluated
# away from where it was made has no expression left to read
local({
  z <- rep_len(1:3, n)
  classes <- d[c("a", "b")]
  classes$y <- factor(rep_len(c("p", "q", "r"), n))
  rows <- others
  rows$z <- rev(z)
  expect_silent(fit <- wrap(classes, weights = z, test = rows))
  expect_equal(fit$weights.test, rows$z)
  expect_silent(predict(fit, rows, type = "ppd"))
  expect_equal(dbarts:::newdataWeightsColumn(fit, rows), rows$z)

  elsewhere <- list2env(list(z = z), parent = globalenv())
  fit <- do.call(
    wrap,
    list(d[c("a", "b", "y")], weights = quote(z)),
    envir = elsewhere
  )
  expect_equal(fit$weights, z)
  expect_warning(
    predict(fit, rows, type = "ppd"),
    "the fit's weights have values for the training rows alone",
    fixed = TRUE
  )
})

# ---- rows of other shapes ------------------------------------------------------

unnamed <- as.data.frame(new[1:2])
names(unnamed) <- NULL
expect_error(
  predict(fitted(as.matrix(d[c("a", "b")]), d$y), unnamed),
  "'newdata' has no columns 'a' and 'b', which the model needs"
)
expect_error(
  predict(fitted(y ~ a + b, d), unnamed),
  "has no columns 'a' and 'b', which the model needs"
)
d$two <- factor(rep_len(c("p", "q"), n))
expect_error(
  predict(
    fitted(y ~ a + two, d, factors = "indicators"),
    data.frame(a = new$a, two = 1)
  ),
  "column 'two' is categorical; give its values in 'newdata' as a factor"
)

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
