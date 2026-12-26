# a predictor stored sparse keeps the place the formula gives it, so that a fit
# is the one of the same column stored as an ordinary one: with one seed the
# draws agree to rounding, and to the bit where the starting sigma is given and
# the engine holds every column in full, and what is reported by column has the
# formula's order

if (!requireNamespace("Matrix", quietly = TRUE)) {
  exit_file("Matrix not available")
}

n <- 90L
set.seed(17)
s <- ifelse(runif(n) < 0.1, round(rnorm(n), 2), 0)
half <- ifelse(runif(n) < 0.4, runif(n), 0)
f <- factor(ifelse(runif(n) < 0.85, "r", sample(c("p", "q"), n, TRUE)))
d <- data.frame(
  s = s,
  x1 = rnorm(n),
  f = f,
  x2 = runif(n),
  `half full` = half,
  g = gl(3L, 30L, labels = c("u", "v", "w")),
  check.names = FALSE
)
d$y <- d$x1 + 2 * s + half + rnorm(n, 0, 0.3)
d$pair <- cbind(p = s, q = half)
d$time <- rep_len(1:3, n)
d$event <- rep_len(c(1L, 0L, 1L, 1L), n)
sparse <- d
sparse$s <- methods::as(s, "sparseVector")
sparse$`half full` <- methods::as(half, "sparseVector")
sparse$f <- sparseFactor(f, reference = "r")
sparse$pair <- Matrix::Matrix(d$pair, sparse = TRUE)
sparse$pair <- methods::as(sparse$pair, "CsparseMatrix")
new <- c(4L, 50L, 9L, 88L)
# other rows, some with a missing value, the first 29 with a response
unlike <- d[30:1, ]
unlike$x1[4L] <- NA
unlike$f[8L] <- NA
unlike$s[6L] <- NA
unlike[30L, c("y", "g", "time", "event")] <- NA
unlikeSparse <- unlike
unlikeSparse$s <- methods::as(unlike$s, "sparseVector")
unlikeSparse$`half full` <- methods::as(unlike$`half full`, "sparseVector")
unlikeSparse$f <- sparseFactor(unlike$f, reference = "r")
unlikeSparse$pair <- Matrix::Matrix(unlike$pair, sparse = TRUE)

settings <- list(
  n.trees = 10L,
  n.samples = 10L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE,
  seed = 5L
)
fitted <- function(formula, data, ..., door = dbarts::bart) {
  extra <- if (identical(door, dbarts::rbart_vi)) list(n.thin = 1L)
  suppressWarnings(
    suppressMessages(do.call(
      door,
      c(list(formula, data, ...), settings, extra)
    )),
    classes = "dbartsDeprecatedWarning"
  )
}
# a frame's columns as ordinary ones, their names within a matrix left out
ordinary <- function(frame) {
  lapply(as.list(frame), function(column) {
    column <- dbarts:::denseColumn(column)
    if (is.matrix(column)) unname(unclass(column)) else as.vector(column)
  })
}
channels <- c(
  "yhat.train",
  "yhat.test",
  "prob.train",
  "sigma",
  "forestFits",
  "glue"
)

plain <- list(
  y ~ s + x1 + x2,
  y ~ x1 + x2 + s,
  y ~ x1 + f + s + poly(x2, 2) + `half full` + log(x2),
  y ~ x1 + pair + x2,
  y ~ . - time - event - pair,
  y ~ s + offset(x2) + x1 + f - 1,
  y ~ s
)
cases <- c(
  lapply(plain, function(formula) list(formula, test = TRUE)),
  list(
    # by column, in the order of the formula
    list(plain[[1L]], n.cuts = c(3L, 50L, 7L)),
    list(plain[[1L]], split.probs = c(0.5, 0.2, 0.3)),
    list(plain[[1L]], split.probs = c(x2 = 0.5, s = 0.3, .default = 1)),
    list(plain[[1L]], monotone = c(1, 0, -1)),
    list(plain[[1L]], factors = "indicators", test = TRUE),
    list(plain[[1L]], subset = seq(1L, n, 2L)),
    list(plain[[1L]], variance = TRUE),
    list(y ~ forest(s + x1) + forest(x2 + `half full`, basis = x1)),
    list(survival::Surv(time, event) ~ s + x1 + f, family = "hazard"),
    list(g ~ s + x1 + f + x2, family = "multinomial", test = TRUE),
    list(pmax(y, 0) ~ s + x1 + x2, family = "hurdle.lognormal"),
    list(plain[[1L]], group.by = rep_len(1:6, n), door = dbarts::rbart_vi)
  )
)
if (!requireNamespace("survival", quietly = TRUE)) {
  cases <- Filter(function(case) !identical(case$family, "hazard"), cases)
}
# how many rows predictions are for, which are draws by rows by any classes
rowsOf <- function(p) if (length(dim(p)) > 1L) dim(p)[2L] else length(p)
for (case in cases) {
  info <- deparse1(case)
  of <- function(data) {
    case <- case
    if (isTRUE(case$test)) {
      case$test <- data[new, ]
    }
    do.call(fitted, append(case, list(data), 1L))
  }
  theirs <- of(d)
  own <- of(sparse)
  part <- function(fit) if (inherits(fit, "bartHurdle")) fit$zero else fit
  for (channel in channels) {
    expect_equal(
      part(own)[[channel]],
      part(theirs)[[channel]],
      tolerance = 1e-9,
      info = paste(info, channel)
    )
  }
  expect_identical(part(own)$varcount, part(theirs)$varcount, info = info)
  if (!identical(case$family, "hazard")) {
    ask <- function(fit, data) {
      if (inherits(fit, "rbart")) {
        predict(fit, data[new, ], group.by = case$group.by[new])
      } else {
        predict(fit, data[new, ])
      }
    }
    for (data in list(d, sparse)) {
      expect_equal(
        ask(own, data),
        ask(theirs, d),
        tolerance = 1e-9,
        info = info
      )
    }
  } else {
    expect_equal(
      survivalProbabilities(own, newdata = sparse[new, ]),
      survivalProbabilities(theirs, newdata = d[new, ]),
      tolerance = 1e-9
    )
  }

  # the frame, its terms and the formula
  frame <- model.frame(own)
  expect_identical(names(frame), names(model.frame(theirs)), info = info)
  expect_equal(
    ordinary(frame),
    ordinary(model.frame(theirs)),
    info = info
  )
  expect_identical(
    attr(terms(own), "term.labels"),
    attr(terms(theirs), "term.labels"),
    info = info
  )
  expect_identical(
    names(attr(terms(own), "dataClasses")),
    names(attr(terms(theirs), "dataClasses")),
    info = info
  )
  expect_identical(format(formula(own)), format(formula(theirs)), info = info)
  held <- intersect(names(frame), c("s", "f", "half full", "pair"))
  expect_true(all(vapply(frame[held], isS4, NA)), info = info)

  # the same of other data, which have a row for each that predict() gives,
  # however either stores its columns
  if (grepl("basis", info)) {
    next
  }
  for (more in list(
    list(),
    list(na.action = stats::na.omit),
    list(na.action = stats::na.pass, subset = c(5L, 1:3, NA))
  )) {
    read <- function(fit, data) {
      do.call(model.frame, c(list(fit), list(data = data), more))
    }
    expected <- read(theirs, unlike)
    for (data in list(unlikeSparse, unlike)) {
      frame <- read(own, data)
      expect_true(all(vapply(frame[held], isS4, NA)), info = info)
      expect_identical(row.names(frame), row.names(expected), info = info)
      expect_identical(
        attr(frame, "na.action"),
        attr(expected, "na.action"),
        info = info
      )
      # as in an lm frame, one that '-' takes out of '.' stays in theirs
      expect_equal(
        ordinary(frame),
        ordinary(expected[names(frame)]),
        info = info
      )
      if (!"." %in% all.vars(case[[1L]])) {
        expect_identical(names(frame), names(expected), info = info)
        expect_identical(
          attr(terms(frame), "variables"),
          attr(terms(expected), "variables"),
          info = info
        )
        expect_equal(
          attr(terms(frame), "offset"),
          attr(terms(expected), "offset"),
          info = info
        )
      }
    }
    # a column that was ordinary in the fit is so here
    written <- read(theirs, unlikeSparse)
    attr(written, "terms") <- attr(expected, "terms") <- NULL
    expect_identical(written, expected, info = info)
    if (length(more) == 0L && !inherits(own, "rbart")) {
      # a subset in the fit's call is used again, as lm's is
      if (!identical(case$family, "hazard") && is.null(case$subset)) {
        expect_identical(
          nrow(frame),

          rowsOf(predict(
            own,
            unlikeSparse[1:29, ],
            na.action = stats::na.pass
          )),
          info = info
        )
      }
      expect_equal(
        unname(model.matrix(own, data = unlikeSparse)),
        unname(model.matrix(theirs, data = unlike)),
        check.attributes = FALSE,
        info = info
      )
    }
  }
}

# what a fit's own na.action does is done to other data too
filled <- function(object, ...) {
  levels(object$f) <- c(levels(object$f), "none")
  object$f[is.na(object$f)] <- "none"
  object[stats::complete.cases(object), ]
}
both <- lapply(list(unlike, unlikeSparse), function(data) {
  model.frame(fitted(y ~ x1 + f + s, data, na.action = filled), data = data)
})
expect_identical(ordinary(both[[2L]]), ordinary(both[[1L]]))
expect_true(isS4(both[[2L]]$f))
expect_identical(levels(both[[2L]]$f), c("p", "q", "r", "none"))
expect_identical(attr(both[[2L]], "na.action"), attr(both[[1L]], "na.action"))

# a sparseFactor on the fit's levels and reference; a column of another kind, or
# none, or a level that the fit did not have
own <- fitted(y ~ s + f, sparse)
fewer <- sparse
fewer$f <- sparseFactor(rep(c("q", "p"), n / 2), reference = "q")
frame <- model.frame(own, data = fewer)
expect_identical(frame$f@levels, sparse$f@levels)
expect_identical(frame$f@reference, "r")
expect_identical(as.character(frame$f), rep(c("q", "p"), n / 2))
fewer$f <- rep(c("r", "new"), n / 2)
expect_error(
  model.frame(own, data = fewer),
  "factor 'f' has levels the fit did not have: 'new'"
)
fewer <- transform(d, s = letters[1:3])
expect_error(
  model.frame(own, data = fewer),
  "'s' in 'data' must hold numbers, as in the fit's data"
)
expect_error(
  model.frame(own, data = d[c("y", "f")]),
  "'data' has no column 's'"
)

# a fit from a fit's own frame is that fit to the bit
for (formula in plain[c(1:2, 4:5, 7L)]) {
  own <- fitted(formula, sparse)
  frame <- model.frame(own)
  again <- list(
    fitted(y ~ ., frame),
    fitted(formula(own), frame),
    fitted(frame[-1L], frame$y)
  )
  for (fit in again) {
    for (channel in c("yhat.train", "sigma", "varcount")) {
      expect_identical(
        unname(fit[[channel]]),
        unname(own[[channel]]),
        info = deparse1(formula)
      )
    }
  }
}

# to the bit where the engine holds the sparse columns in full, one code a row,
# and no regression over them gives the starting sigma
inFull <- function(formula, data) {
  fitted(
    formula,
    data,
    sigest = 1,
    control = dbartsControl(sparseDensityThreshold = 0)
  )
}
for (formula in plain) {
  own <- inFull(formula, sparse)
  theirs <- inFull(formula, d)
  for (channel in c("yhat.train", "sigma", "varcount")) {
    expect_identical(
      own[[channel]],
      theirs[[channel]],
      info = paste(deparse1(formula), channel)
    )
  }
}

# a call that names its formula, which has changed since: the formula is rebuilt
named <- y ~ x1 + s + offset(x2) + f + x2
own <- fitted(quote(named), sparse)
named <- y ~ x1
expect_identical(format(formula(own)), "y ~ x1 + s + f + x2 + offset(x2)")
# a predictor the indicators drop leaves the others where they are
constant <- sparse
constant$one <- 1
named <- y ~ x1 + one + s + x2
own <- fitted(quote(named), constant, factors = "indicators")
named <- y ~ x1
expect_identical(format(formula(own)), "y ~ x1 + one + s + x2")

# a sampler's columns by number
sampler <- function(data) {
  dbarts(
    y ~ x1 + s + x2,
    data,
    sigest = 1,
    control = dbartsControl(
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE,
      sparseDensityThreshold = 0,
      seed = 2L
    )
  )
}
runs <- lapply(list(d, sparse), function(data) {
  sampler <- suppressWarnings(
    sampler(data),
    classes = "dbartsDeprecatedWarning"
  )
  sampler$run(5L, 1L)
  sampler$setPredictor(rev(s), 2L, forceUpdate = TRUE)
  sampler$setCutPoints(c(-0.5, 0, 0.5), 3L)
  list(sampler$run(0L, 5L)$train, sampler$getTrees()$var)
})
expect_identical(runs[[2L]], runs[[1L]])
