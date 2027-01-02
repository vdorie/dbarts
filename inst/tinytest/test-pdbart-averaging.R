# pdbart's and pd2bart's scale (type), the rows they average over (newdata,
# n.average.rows, average.weights), and variables of the data in a formula
# fit.

source(
  system.file("common", "captureWarnings.R", package = "dbarts"),
  local = TRUE
)

fitSmall <- function(...) {
  dbarts::bart(
    ...,
    n.trees = 5L,
    n.samples = 10L,
    n.burn = 5L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 3L,
    keepTrees = TRUE,
    verbose = FALSE
  )
}
# the per-draw mean of predict over rows with 'values' set
rowMeanAt <- function(fit, rows, values, ...) {
  for (name in names(values)) {
    if (is.matrix(rows)) {
      rows[, name] <- values[[name]]
      next
    }
    rows[[name]] <- if (is.factor(rows[[name]])) {
      factor(values[[name]], levels = levels(rows[[name]]))
    } else {
      values[[name]]
    }
  }
  rowMeans(predict(fit, rows, ...))
}

set.seed(11)
n <- 60L
df <- data.frame(
  a = runif(n, 1, 3),
  b = rnorm(n),
  f = factor(sample(c("u", "v", "w"), n, TRUE))
)
df$y <- log(df$a) + df$b^2 + as.integer(df$f) + rnorm(n, sd = 0.3)
df$yBinary <- as.numeric(df$y > median(df$y))
df$count <- rpois(n, exp(0.5 * df$b))
df$semi <- ifelse(df$b > 0, exp(df$a / 2 + rnorm(n, sd = 0.2)), 0)
x <- as.matrix(df[, c("a", "b")])

# --- type ---
# "auto" is the link scale on every family but hurdle, and the mean response
# there; each value is the row mean of predict at that type
autoTypes <- list(
  gaussian = list(fitSmall(y ~ a + b, df), "bart"),
  student = list(fitSmall(y ~ a + b, df, family = student(3)), "bart"),
  probit = list(fitSmall(yBinary ~ a + b, df), "bart"),
  logistic = list(fitSmall(yBinary ~ a + b, df, family = "logistic"), "bart"),
  nbinom = list(fitSmall(count ~ a + b, df, family = "nbinom"), "bart"),
  hurdle = list(fitSmall(x, df$semi, family = "hurdle.lognormal"), "ev")
)
for (family in names(autoTypes)) {
  fit <- autoTypes[[family]][[1L]]
  pd <- dbarts::pdbart(fit, xind = "a", levs = list(c(1.5, 2.5)), pl = FALSE)
  expect_identical(pd$type, autoTypes[[family]][[2L]], info = family)
  expect_equal(
    pd$fd[[1L]][, 2L],
    rowMeanAt(
      fit,
      if (family == "hurdle") x else df,
      list(a = 2.5),
      type = pd$type
    ),
    info = family
  )
}
# the probability is averaged per row: transform, then average
probitFit <- autoTypes$probit[[1L]]
pdEv <- dbarts::pdbart(
  probitFit,
  xind = "a",
  levs = list(2),
  type = "ev",
  pl = FALSE
)
expect_identical(pdEv$type, "ev")
expect_equal(pdEv$fd[[1L]][, 1L], rowMeanAt(probitFit, df, list(a = 2)))
pdLink <- dbarts::pdbart(
  probitFit,
  xind = "a",
  levs = list(2),
  type = "link",
  pl = FALSE
)
expect_identical(pdLink$type, "bart")
expect_true(max(abs(pdEv$fd[[1L]] - pnorm(pdLink$fd[[1L]]))) > 1e-3)
# the hurdle's parts, and its result: the two samplers, no copied draws
hurdleFit <- autoTypes$hurdle[[1L]]
pdProb <- dbarts::pdbart(
  hurdleFit,
  xind = "a",
  levs = list(2),
  type = "prob",
  pl = FALSE
)
expect_equal(
  pdProb$fd[[1L]][, 1L],
  rowMeanAt(hurdleFit, x, list(a = 2), type = "prob")
)
expect_identical(names(pdProb$fit), c("zero", "positive"))
expect_null(pdProb$yhat.train)
expect_false(
  "fit" %in%
    names(dbarts::pdbart(
      hurdleFit,
      xind = "a",
      levs = list(2),
      keepSampler = FALSE,
      pl = FALSE
    ))
)
# and a negative-binomial fit's mean count
negbinFit <- autoTypes$nbinom[[1L]]
pdCount <- dbarts::pd2bart(
  negbinFit,
  xind = c("a", "b"),
  levs = list(2, 0),
  type = "ev",
  pl = FALSE
)
expect_equal(
  pdCount$fd[, 1L],
  rowMeanAt(negbinFit, df, list(a = 2, b = 0), type = "ev")
)
# the posterior predictive is drawn per row and averaged
pdPpd <- dbarts::pdbart(
  autoTypes$gaussian[[1L]],
  xind = "a",
  levs = list(2),
  type = "ppd",
  pl = FALSE
)
expect_identical(pdPpd$type, "ppd")
expect_equal(dim(pdPpd$fd[[1L]]), c(20L, 1L))

# "sigma" on a fit with a variance forest, and refused elsewhere
heteroFit <- fitSmall(y ~ a + b, df, variance = TRUE)
pdSigma <- dbarts::pdbart(
  heteroFit,
  xind = "a",
  levs = list(2),
  type = "sigma",
  pl = FALSE
)
expect_equal(
  pdSigma$fd[[1L]][, 1L],
  rowMeanAt(heteroFit, df, list(a = 2), type = "sigma")
)
gaussianFit <- autoTypes$gaussian[[1L]]
expect_error(
  dbarts::pdbart(gaussianFit, type = "sigma", pl = FALSE),
  "variance forest"
)
expect_error(
  dbarts::pdbart(gaussianFit, type = "prob", pl = FALSE),
  "does not take type = \"prob\""
)
expect_error(
  dbarts::pdbart(negbinFit, type = "sigma", pl = FALSE),
  "does not take type = \"sigma\""
)
expect_error(
  dbarts::pdbart(gaussianFit, type = "forest", pl = FALSE),
  "type = \"forest\""
)
# refused before anything is fit
expect_error(
  dbarts::pdbart(x, df$y, type = "evv", n.trees = -1L, pl = FALSE),
  "'type' must be one of"
)
# a sampler takes the link scale only
expect_error(
  dbarts::pdbart(gaussianFit$fit, type = "ev", pl = FALSE),
  "takes only type = \"bart\""
)
expect_error(
  dbarts::pdbart(gaussianFit$fit, newdata = df, pl = FALSE),
  "take a fit"
)
# a variable with no value to be set to has no curve
expect_identical(
  dim(
    dbarts::pdbart(
      gaussianFit,
      xind = c("a", "b"),
      levs = list(numeric(), 0),
      pl = FALSE
    )$fd[[1L]]
  ),
  c(20L, 0L)
)
# the rows, and the settings, are taken in pieces where the draws at all of them
# would be many: the averages are the same however few a piece has
averagesAt <- function(
  fit,
  rows,
  bound,
  weights = NULL,
  offset = NULL,
  type = "bart",
  grids = list(
    list(keys = "a", values = list(c(1.5, 2, 2.5))),
    list(keys = c("a", "b"), values = list(c(1.2, 2), c(-1, 1)))
  )
) {
  isSampler <- inherits(fit, "dbartsSampler")
  dbarts:::pdbart.draws(
    list(
      fit = fit,
      sampler = if (isSampler) fit else fit$fit,
      isSampler = isSampler,
      hazard = FALSE,
      survival = FALSE,
      type = type,
      frame = list(
        rows = rows,
        source = rows,
        weights = weights,
        index = seq_len(n),
        offset = offset
      )
    ),
    grids,
    bound
  )$fd
}
shift <- df$b / 3
matrixFit <- fitSmall(x, df$y, offset = shift)
rowWeights <- seq_len(n) / sum(seq_len(n))
ownRows <- dbarts:::pdbart.base(gaussianFit, FALSE, "pdbart")
byHand <- cbind(
  rowMeanAt(gaussianFit, df, list(a = 1.5)),
  rowMeanAt(gaussianFit, df, list(a = 2)),
  rowMeanAt(gaussianFit, df, list(a = 2.5)),
  rowMeanAt(gaussianFit, df, list(a = 1.2, b = -1)),
  rowMeanAt(gaussianFit, df, list(a = 2, b = 1)),
  deparse.level = 0L
)
# an offset that reads a column beside the training rows' values follows it
a <- df$a
mixedFit <- fitSmall(x, df$y, offset = a * shift)
# a sampler whose forest has a basis of a variable that is no predictor
basisFit <- fitSmall(y ~ forest(a + b) + forest(a, basis = count), df)
# 20 draws at 3 settings of 60 rows: pieces of 7 rows at all of them, of 2 rows
# at 2, and of 1 at 1
for (bound in c(420, 100, 1)) {
  expect_equal(averagesAt(gaussianFit, df, bound), byHand)
  expect_equal(averagesAt(gaussianFit, ownRows, bound), byHand)
  expect_equal(
    averagesAt(gaussianFit, df, bound, rowWeights),
    averagesAt(gaussianFit, ownRows, 5e6, rowWeights)
  )
  expect_equal(
    averagesAt(matrixFit, x, bound, offset = shift)[, 2L],
    rowMeanAt(matrixFit, x, list(a = 2), offset = shift)
  )
  expect_equal(
    averagesAt(matrixFit$fit, x, bound)[, 2L],
    rowMeanAt(matrixFit, x, list(a = 2), offset = shift)
  )
  expect_equal(
    averagesAt(mixedFit, x, bound, offset = a * shift)[, 1:3],
    cbind(
      rowMeanAt(mixedFit, x, list(a = 1.5), offset = 1.5 * shift),
      rowMeanAt(mixedFit, x, list(a = 2), offset = 2 * shift),
      rowMeanAt(mixedFit, x, list(a = 2.5), offset = 2.5 * shift),
      deparse.level = 0L
    )
  )
  expect_equal(
    averagesAt(basisFit$fit, x, bound)[, 2L],
    rowMeanAt(basisFit, df, list(a = 2))
  )
}
# predictive draws too: what they have beside the mean response is noise, of each
# row and setting by itself, and the same at the same seed
grids <- list(list(keys = "a", values = list(seq(1, 3, length.out = 50L))))
for (bound in c(5e6, 420, 100)) {
  for (weights in list(rep(1 / n, n), rowWeights)) {
    draw <- function(type) {
      set.seed(4)
      averagesAt(gaussianFit, df, bound, weights, type = type, grids = grids)
    }
    drawn <- draw("ppd")
    expect_identical(draw("ppd"), drawn)
    noise <- drawn - draw("ev")
    noise <- noise / (gaussianFit$sigma * sqrt(sum(weights^2)))
    expect_true(abs(mean(noise)) < 0.1)
    expect_true(abs(sd(noise) - 1) < 0.1)
    expect_true(sd(rowMeans(noise)) < 0.25)
  }
}
rm(grids, weights, draw, drawn, noise)
# the trials of new rows are those of all the rows together, whichever a piece
# has: where some are not known the call stops, as predict does
set.seed(12)
tried <- data.frame(a = df$a, m = rep(4:8, length.out = n))
tried$s <- rbinom(n, tried$m, plogis(df$b))
fit <- fitSmall(cbind(s, m - s) ~ a, tried, family = "logistic")
unknown <- tried
unknown[31:60, c("m", "s")] <- NA
grids <- list(list(keys = "a", values = list(c(1.5, 2, 2.5))))
for (bound in c(5e6, 420, 100)) {
  expect_error(
    averagesAt(fit, unknown, bound, type = "ppd", grids = grids),
    "'s' and 'm' have missing values"
  )
}
# and they follow the variable set
fit <- fitSmall(cbind(s, m - s) ~ a + m, tried, family = "logistic")
unknown <- tried[c("a", "m")]
grids <- list(list(keys = "m", values = list(c(1, 1000))))
for (bound in c(5e6, 420)) {
  draws <- averagesAt(fit, unknown, bound, type = "ppd", grids = grids)
  means <- averagesAt(fit, unknown, bound, type = "ev", grids = grids)
  expect_true(all(draws[, 1L] <= 1))
  expect_true(all(abs(draws[, 2L] / 1000 - means[, 2L]) < 0.02))
}
rm(tried, fit, unknown, grids, draws, means)
# that a weighted fit's rows are drawn with no weights is said once
weightedFit <- fitSmall(y ~ a + b, df, weights = rep(1:2, n / 2))
expect_equal(
  length(captureWarnings(dbarts::pdbart(
    weightedFit,
    xind = c("a", "b"),
    levs = list(c(1.5, 2.5), c(-1, 1)),
    type = "ppd",
    pl = FALSE
  ))),
  1L
)
# and any other warning comes as it is raised, with its call
gaps <- transform(df, a = replace(a, 1:3, -1))
gapsFit <- suppressWarnings(fitSmall(y ~ log(a) + b, gaps))
warned <- captureWarnings(dbarts::pdbart(
  gapsFit,
  xind = "a",
  levs = list(c(-1, 2)),
  pl = FALSE
))
expect_true(length(warned) > 0L)
expect_identical(conditionCall(warned[[1L]]), quote(log(a)))
rm(weightedFit, gaps, gapsFit, warned)
# and with the rows drawn of the fit's own, each of which has its own value of
# what is outside the data: all of them give the average over the whole fit
mixedCurves <- function(...) {
  arguments <- list(
    mixedFit,
    xind = c("a", "b"),
    levs = list(c(1.5, 2.5), c(-1, 1)),
    pl = FALSE,
    ...
  )
  set.seed(6)
  one <- do.call(dbarts::pdbart, arguments)$fd
  set.seed(6)
  c(one, list(do.call(dbarts::pd2bart, arguments)$fd))
}
mixedByHand <- function(rows) {
  at <- function(...) {
    set <- list(...)
    a <- if (is.null(set$a)) x[rows, "a"] else set$a
    rowMeanAt(mixedFit, x[rows, ], set, offset = a * shift[rows])
  }
  list(
    cbind(at(a = 1.5), at(a = 2.5)),
    cbind(at(b = -1), at(b = 1)),
    cbind(
      at(a = 1.5, b = -1),
      at(a = 2.5, b = -1),
      at(a = 1.5, b = 1),
      at(a = 2.5, b = 1)
    )
  )
}
expect_equal(mixedCurves(), mixedByHand(seq_len(n)))
expect_equal(mixedCurves(n.average.rows = n), mixedByHand(seq_len(n)))
set.seed(6)
drawn <- sort(sample.int(n, 20L))
expect_equal(mixedCurves(n.average.rows = 20L), mixedByHand(drawn))
rm(mixedCurves, mixedByHand, drawn)
# and of a fit that dropped rows, whose values outside the data are for every
# row that it was given
someRows <- setdiff(seq_len(n), c(4L, 31L, 32L))
keptRows <- list(all = seq_len(n), missing = someRows, subset = 11:50)
mixedResponses <- list(gaussian = df$y, hurdle.lognormal = df$semi)
fitKept <- function(family, rows, offset, ...) {
  kept <- keptRows[[rows]]
  response <- mixedResponses[[family]]
  arguments <- list(x, response, family = family, offset = offset, ...)
  if (rows == "missing") {
    arguments[[2L]][-kept] <- NA
  } else if (rows == "subset") {
    arguments$subset <- kept
  }
  settings <- as.list(body(fitSmall)[[2L]])[-(1:2)]
  do.call(dbarts::bart, c(arguments, settings))
}
curveOf <- function(fit, key = "a", values = c(1.5, 2.5), ...) {
  dbarts::pdbart(fit, xind = key, levs = list(values), pl = FALSE, ...)$fd[[1L]]
}
for (family in names(mixedResponses)) {
  for (rows in names(keptRows)) {
    kept <- keptRows[[rows]]
    fit <- fitKept(family, rows, quote(a * shift))
    at <- function(a) {
      offset <- a * shift[kept]
      rowMeanAt(fit, x[kept, ], list(a = a), offset = offset, type = "ev")
    }
    expect_equal(
      curveOf(fit),
      cbind(at(1.5), at(2.5)),
      info = paste(family, rows)
    )
  }
}
# each part of a hurdle fit has an offset of its own to follow
fit <- fitKept("hurdle.lognormal", "all", quote(list(zero = a * shift)))
at <- function(a) {
  offset <- list(zero = a * shift)
  rowMeanAt(fit, x, list(a = a), offset = offset, type = "prob")
}
expect_equal(curveOf(fit, type = "prob"), cbind(at(1.5), at(2.5)))
# so does one whose values are for the training rows however it is given others,
# which has none to go by once rows are dropped
byShift <- list(v = shift)
fit <- fitKept("gaussian", "all", quote(a * byShift$v))
at <- function(a) rowMeanAt(fit, x, list(a = a), offset = a * shift)
expect_equal(curveOf(fit), cbind(at(1.5), at(2.5)))
fit <- fitKept("gaussian", "subset", quote(a * byShift$v))
expect_error(curveOf(fit), "'a * byShift$v', which cannot be", fixed = TRUE)
expect_equal(
  curveOf(fit, "b", 1),
  cbind(rowMeanAt(fit, x[11:50, ], list(b = 1), offset = (a * shift)[11:50]))
)
# an 'na.action' of the user's own leaves the offset as it was written, for
# pdbart and for predict
ownAction <- function(object, ...) stats::na.omit(object)
own <- fitKept("gaussian", "missing", quote(a * shift), na.action = ownAction)
at <- function(a) {
  rowMeanAt(own, x[someRows, ], list(a = a), offset = a * shift[someRows])
}
expect_equal(curveOf(own), cbind(at(1.5), at(2.5)))
own <- fitKept("gaussian", "missing", quote(a), na.action = ownAction)
fit <- fitKept("gaussian", "missing", quote(a))
at <- rowMeanAt(fit, x[someRows, ], list(a = 2))
expect_equal(rowMeanAt(own, x[someRows, ], list(a = 2)), at)
expect_equal(rowMeans(predict(own, dbarts::at(a = 2))), at)
expect_equal(curveOf(own, values = 2)[, 1L], at)
# and where it fills in or moves a variable that the offset does not read
missingB <- replace(x, cbind(7L, 2L), NA)
ownAction <- function(object, ...) {
  object$b[is.na(object$b)] <- 0
  object
}
own <- fitSmall(missingB, df$y, offset = a, na.action = ownAction)
fit <- fitSmall(replace(x, cbind(7L, 2L), 0), df$y, offset = a)
new <- cbind(a = c(1, 2), b = 0)
expect_equal(predict(own, new), predict(fit, new))
expect_equal(
  predict(own, dbarts::at(a = 2)),
  predict(fit, dbarts::at(a = 2))
)
# not by transform(), which on R 4.2 renames the offset's column
ownAction <- function(object, ...) {
  object$b <- object$b - 2
  object
}
own <- fitKept("gaussian", "all", quote(a), na.action = ownAction)
fit <- fitSmall(cbind(a = a, b = x[, "b"] - 2), df$y, offset = a)
expect_equal(predict(own, new), predict(fit, new))
# a row that it filled in does not tell: its offset is not that of the value put
# there, and is once the variable is set
fills <- function(with) {
  function(object, ...) {
    for (name in names(object)) {
      gap <- is.na(object[[name]])
      if (any(gap)) {
        object[[name]][gap] <- with(object[[name]][!gap])
      }
    }
    object
  }
}
a[c(3L, 9L)] <- NA
gaps <- data.frame(y = df$y, a = a, b = df$b)
filled <- as.matrix(fills(mean)(gaps)[c("a", "b")])
offsets <- replace(log(a), c(3L, 9L), mean(log(a), na.rm = TRUE))
for (own in list(
  fitSmall(y ~ a + b, gaps, offset = log(a), na.action = fills(mean)),
  fitSmall(as.matrix(gaps[-1L]), df$y, offset = log(a), na.action = fills(mean))
)) {
  byHand <- function(rows, offset) {
    t(matrix(own$fit$predict(rows, rep_len(offset, nrow(rows))), nrow(rows)))
  }
  isHand <- function(draws, hand) {
    expect_equal(as.vector(draws), as.vector(hand))
  }
  isHand(predict(own, as.data.frame(new)), byHand(new, log(c(1, 2))))
  hand <- byHand(cbind(a = 2, b = df$b), log(2))
  isHand(predict(own, dbarts::at(a = 2)), hand)
  isHand(curveOf(own, values = 2), rowMeans(hand))
  hand <- byHand(cbind(a = filled[, "a"], b = 1), offsets)
  isHand(predict(own, dbarts::at(b = 1)), hand)
  isHand(curveOf(own, "b", 1), rowMeans(hand))
}
# so in every family, from a formula and a matrix, with rows left out before or
# after one filled in, which the record of the filled rows is put to in turn
given <- list(
  gaussian = list(response = df$y, type = "ev"),
  hurdle.lognormal = list(response = df$semi, type = "ev")
)
if (requireNamespace("survival", quietly = TRUE)) {
  given$hazard <- list(
    response = survival::Surv(rep_len(1:3, n), rep_len(c(1, 1, 0, 1), n)),
    type = "survival",
    times = 2
  )
}
settings <- list(a = list(a = 2), b = list(b = 1), both = list(a = 2, b = 1))
changed <- function(rows, values) {
  rows[, names(values)] <- rep(unlist(values), each = nrow(rows))
  rows
}
for (family in names(given)) {
  asked <- given[[family]][-1L]
  response <- given[[family]]$response
  drawsAt <- function(fit, ...) {
    draws <- do.call(predict, c(list(fit, ...), asked))
    matrix(draws, ncol = dim(draws)[length(dim(draws))])
  }
  curve <- function(...) {
    do.call(curveOf, c(list(...), asked[names(asked) == "times"]))
  }
  gaps$y <- response
  for (left in list(integer(), 1:2, 50:55)) {
    kept <- setdiff(seq_len(n), left)
    action <- function(object, ...) fills(mean)(object)[kept, , drop = FALSE]
    fitFilled <- function(...) {
      fitSmall(..., family = family, na.action = action)
    }
    rows <- filled[kept, ]
    # the same draws, with an offset that every prediction is given
    fit <- fitSmall(
      rows,
      if (is.matrix(response)) response[kept, ] else response[kept],
      family = family,
      offset = offsets[kept]
    )
    offsetAt <- function(key) if (key == "b") offsets[kept] else log(2)
    for (form in c("formula", "matrix")) {
      info <- paste(family, form, length(left))
      isHand <- function(draws, hand) {
        expect_equal(as.vector(draws), as.vector(hand), info = info)
      }
      own <- if (form == "formula") {
        fitFilled(y ~ a + b, gaps, offset = log(a))
      } else {
        fitFilled(as.matrix(gaps[c("a", "b")]), response, offset = log(a))
      }
      for (key in names(settings)) {
        set <- settings[[key]]
        hand <- drawsAt(fit, changed(rows, set), offset = offsetAt(key))
        isHand(drawsAt(own, do.call(dbarts::at, set)), hand)
        if (key == "both") {
          next
        }
        isHand(curve(own, key, set[[1L]]), rowMeans(hand))
        weights <- rep_len(0:1, length(kept))
        isHand(
          curve(own, key, set[[1L]], average.weights = weights),
          rowMeans(hand[, weights == 1])
        )
        # rows of the user's own have none filled in
        others <- changed(cbind(a = c(1, 1.5, 3), b = c(-1, 0, 1)), set)
        hand <- drawsAt(fit, others, offset = log(others[, "a"]))
        isHand(
          curve(own, key, set[[1L]], newdata = as.data.frame(others)),
          rowMeans(hand)
        )
      }
    }
  }
}
# and of a test set that is the rows changed, of rows left out or put in another
# order by 'subset'
for (family in setdiff(names(given), "hurdle.lognormal")) {
  response <- given[[family]]$response
  gaps$y <- response
  for (chosen in list(seq_len(n), 50:2)) {
    left <- if (length(chosen) == n) 1:2 else integer()
    action <- function(object, ...) {
      object <- fills(mean)(object)
      object[setdiff(seq_len(nrow(object)), left), , drop = FALSE]
    }
    fitFilled <- function(...) {
      fitSmall(
        ...,
        family = family,
        subset = chosen,
        na.action = action,
        test = dbarts::at(a = 2)
      )
    }
    rows <- data.frame(a = a, b = df$b, offset = log(a))[chosen, ]
    kept <- setdiff(seq_along(chosen), left)
    rows <- as.matrix(fills(mean)(rows))[kept, ]
    fit <- fitSmall(
      rows[, 1:2],
      if (is.matrix(response)) {
        response[chosen[kept], ]
      } else {
        response[chosen[kept]]
      },
      family = family,
      offset = rows[, "offset"],
      test = changed(rows[, 1:2], list(a = 2)),
      offset.test = rep_len(log(2), nrow(rows))
    )
    info <- paste(family, length(chosen))
    for (own in list(
      fitFilled(y ~ a + b, gaps, offset = log(a)),
      fitFilled(as.matrix(gaps[c("a", "b")]), response, offset = log(a))
    )) {
      draws <- as.vector(own$yhat.test)
      expect_equal(draws, as.vector(fit$yhat.test), info = info)
    }
  }
}
gaps$y <- df$y
# and with every row filled in none does
gaps$a[1:30] <- NA
gaps$b[31:60] <- NA
own <- fitSmall(
  y ~ a + b,
  gaps,
  offset = ifelse(is.na(a), 0, a) + ifelse(is.na(b), 0, b),
  na.action = fills(function(v) 0)
)
expect_error(predict(own, as.data.frame(new)), "one value for each training")
a <- df$a
# but not where it no longer gives the fit's offset: each row then has its own
ownAction <- function(object, ...) {
  object$a <- object$a - 2
  object
}
moved <- cbind(a = a - 2, b = x[, "b"])
for (own in list(
  fitKept("gaussian", "all", quote(a), na.action = ownAction),
  fitSmall(y ~ a + b, df, offset = a, na.action = ownAction),
  fitSmall(moved, df$y, offset = a)
)) {
  expect_error(
    predict(own, as.data.frame(moved)),
    "one value for each training"
  )
  expect_error(predict(own, dbarts::at(a = 2)), "give an 'offset'")
  expect_equal(
    curveOf(own, "b", 1)[, 1L],
    rowMeanAt(own, as.data.frame(moved), list(b = 1), offset = a)
  )
}
expect_error(curveOf(own), "cannot be evaluated again")
# so in the zero part of a hurdle fit, whose offset is read beside the data
for (moves in c(TRUE, FALSE)) {
  own <- dbarts::bart(
    semi ~ a + b,
    df,
    family = "hurdle.lognormal",
    offset = list(zero = a),
    na.action = if (moves) ownAction else function(object, ...) object,
    n.trees = 5L,
    n.samples = 10L,
    n.burn = 5L,
    n.chains = 2L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE
  )
  new <- data.frame(a = c(1, 2), b = 0)
  given <- if (moves) list(zero = new$a)
  link <- own$zero$fit$predict(as.matrix(new), new$a)
  expect_equal(
    unname(predict(own, new, offset = given, type = "prob")),
    t(pnorm(matrix(link, 2L)))
  )
  if (moves) {
    expect_error(predict(own, new), "the zero part's offset")
  }
}
# a sampler left with no offset adds 0
fit <- fitKept("gaussian", "all", quote(a * shift))
fit$fit$setOffset(NULL)
expect_equal(
  curveOf(fit, "b", 1)[, 1L],
  rowMeanAt(fit, x, list(b = 1), offset = 0)
)
expect_error(
  curveOf(fit),
  "set 'a' in rows of your own and give predict()",
  fixed = TRUE
)
# it adds 0 to the grid of pd2bart too, where every row had one offset
level <- rep_len(0.7, n)
fit <- fitKept("gaussian", "all", quote(level))
fit$fit$setOffset(NULL)
pd <- dbarts::pd2bart(fit, xind = c("a", "b"), levs = list(1:2, 0), pl = FALSE)
expect_equal(pd$fd, unname(predict(fit, cbind(a = 1:2, b = 0), offset = 0)))
# the rows of a data frame are held as numbers, and not the labels it reads
f <- df$f
fit <- fitSmall(df[c("a", "f")], df$y, offset = (f == "u") * shift)
expect_error(curveOf(fit, "f", "v"), "cannot be evaluated again")
rm(someRows, keptRows, mixedResponses, fitKept, curveOf, rows, kept, at)
rm(byShift, f, own, ownAction, missingB, new, moved, moves, level, given, link)
rm(fills, gaps, filled, offsets, isHand, hand)
rm(asked, response, fitFilled, drawsAt, curve, settings, changed, left)
rm(action, offsetAt, form, info, key, set, weights, others, chosen, draws)
rm(a, mixedFit, basisFit)
rm(averagesAt, shift, matrixFit, rowWeights, ownRows, bound, byHand)
rm(autoTypes, family, fit, pd, pdEv, pdLink, pdProb, pdCount, pdPpd)
rm(heteroFit, pdSigma, hurdleFit)

# --- the plot labels, by scale and family ---
label <- function(
  type,
  family,
  call = quote(bart(formula = y ~ a, data = df))
) {
  dbarts:::pdScaleLabel(list(type = type, family = family, bartcall = call))
}
expect_identical(label("bart", "gaussian"), "y")
expect_identical(label("bart", "probit"), "probit scale")
expect_identical(label("ev", "probit"), "probability")
expect_identical(label("ev", "hurdle.lognormal"), "mean response")
expect_identical(
  label("bart", "gaussian", quote(bart(formula = x, data = yy))),
  "yy"
)
expect_identical(label(NULL, NULL), "partial-dependence")
pdLabeled <- dbarts::pd2bart(
  gaussianFit,
  xind = c("a", "b"),
  pl = FALSE
)
psFile <- tempfile(fileext = ".ps")
postscript(psFile)
plot(pdLabeled)
plot(pdLabeled, main = "mine")
dev.off()
psLines <- readLines(psFile, warn = FALSE)
expect_equal(length(grep("(Median, y)", psLines, fixed = TRUE)), 1L)
expect_equal(length(grep("(mine)", psLines, fixed = TRUE)), 1L)
unlink(psFile)
rm(label, pdLabeled, psFile, psLines)

# --- variables of the data in a formula fit ---
# xind names a variable; every term built from it moves with it
termFit <- fitSmall(y ~ log(a) + poly(a, 2) + b, df)
pdTerms <- dbarts::pdbart(termFit, xind = "a", pl = FALSE)
expect_equal(
  pdTerms$levs[[1L]],
  quantile(df$a, c(0.05, seq(0.1, 0.9, 0.1), 0.95)),
  check.attributes = FALSE
)
expect_identical(pdTerms$xlbs, "a")
expect_equal(
  pdTerms$fd[[1L]][, 3L],
  rowMeanAt(termFit, df, list(a = pdTerms$levs[[1L]][3L]))
)
expect_error(
  dbarts::pdbart(termFit, xind = 1L, pl = FALSE),
  "names variables of the data"
)
expect_error(
  dbarts::pdbart(termFit, xind = "log(a)", pl = FALSE),
  "unrecognized variables"
)
# a factor variable, by level
factorFit <- fitSmall(y ~ a + f, df)
pdFactor <- dbarts::pdbart(factorFit, xind = "f", pl = FALSE)
expect_identical(pdFactor$levs[[1L]], c("u", "v", "w"))
expect_equal(
  pdFactor$fd[[1L]][, 2L],
  rowMeanAt(factorFit, df, list(f = "v"))
)
# an offset expression in the varied variable is rebuilt with it
offsetFit <- fitSmall(y ~ a + b, df, offset = log(a))
pdOffset <- dbarts::pdbart(offsetFit, xind = "a", levs = list(2), pl = FALSE)
expect_equal(
  pdOffset$fd[[1L]][, 1L],
  rowMeanAt(offsetFit, df, list(a = 2))
)
expect_equal(
  pdOffset$fd[[1L]][, 1L],
  as.vector(colMeans(offsetFit$fit$predict(cbind(a = 2, b = df$b)))) + log(2)
)
# a fit passed in has its rows, and with them a variable that it computes
# something of, with its call or without
expect_identical(pdTerms$fd, dbarts::pdbart(termFit, xind = "a", pl = FALSE)$fd)
noCallFit <- fitSmall(y ~ a + b, df, keepCall = FALSE)
expect_equal(
  dbarts::pdbart(noCallFit, xind = "a", pl = FALSE)$fd,
  dbarts::pdbart(fitSmall(y ~ a + b, df), xind = "a", pl = FALSE)$fd
)
noCallFit <- fitSmall(y ~ exp(a) + b, df, keepCall = FALSE)
expect_equal(
  dbarts::pdbart(noCallFit, xind = "a", pl = FALSE)$fd,
  dbarts::pdbart(noCallFit, xind = "a", newdata = df, pl = FALSE)$fd
)
# rows dropped for a missing response are not averaged
dfMissing <- df[1:50, ]
dfMissing$y[c(2, 9, 17, 30, 44)] <- NA
missingFit <- fitSmall(y ~ a + b, dfMissing)
pdMissing <- dbarts::pdbart(missingFit, xind = "a", levs = list(2), pl = FALSE)
expect_equal(
  pdMissing$fd[[1L]][, 1L],
  rowMeanAt(missingFit, dfMissing[!is.na(dfMissing$y), ], list(a = 2))
)
# and a data call reads the data it was given
pdData <- dbarts::pdbart(
  y ~ log(a) + poly(a, 2) + b,
  df,
  xind = "a",
  n.trees = 5L,
  n.samples = 10L,
  n.burn = 5L,
  n.chains = 2L,
  n.threads = 1L,
  seed = 3L,
  verbose = FALSE,
  pl = FALSE
)
expect_identical(pdData$fd, pdTerms$fd)
rm(termFit, pdTerms, factorFit, pdFactor, offsetFit, pdOffset, noCallFit)
rm(dfMissing, missingFit, pdMissing, pdData)

# --- newdata ---
# a subgroup's rows, with its grid
subgroup <- df[df$f == "u", ]
pdGroup <- dbarts::pdbart(
  gaussianFit,
  xind = "a",
  newdata = subgroup,
  pl = FALSE
)
expect_equal(
  pdGroup$levs[[1L]],
  quantile(subgroup$a, c(0.05, seq(0.1, 0.9, 0.1), 0.95)),
  check.attributes = FALSE
)
expect_equal(
  pdGroup$fd[[1L]][, 4L],
  rowMeanAt(gaussianFit, subgroup, list(a = pdGroup$levs[[1L]][4L]))
)
# a plain list of columns is the data frame it holds, in either function and
# where a fit was made from a matrix
asList <- as.list(subgroup)
asList$b <- matrix(asList$b, 1L)
expect_identical(
  dbarts::pdbart(gaussianFit, xind = "a", newdata = asList, pl = FALSE)[
    c("levs", "fd")
  ],
  pdGroup[c("levs", "fd")]
)
matrixFit <- fitSmall(as.matrix(df[c("a", "b")]), df$y)
for (fit in list(gaussianFit, matrixFit)) {
  pairs <- lapply(
    list(subgroup[c("a", "b")], asList[c("b", "a")]),
    function(x) {
      dbarts::pd2bart(
        fit,
        xind = c("a", "b"),
        levs = list(c(0, 1), c(0, 1)),
        newdata = x,
        pl = FALSE
      )[c("levs", "fd")]
    }
  )
  # a data frame's row names show in its curves
  expect_equal(pairs[[2L]], pairs[[1L]], check.attributes = FALSE)
}
# a factor shows every level the fit knows, whatever the subgroup holds
factorFit <- fitSmall(y ~ a + f, df)
pdLevels <- dbarts::pdbart(
  factorFit,
  xind = "f",
  newdata = subgroup,
  pl = FALSE
)
expect_identical(pdLevels$levs[[1L]], c("u", "v", "w"))
# an unseen level in the rows is refused, as predict refuses it
unseen <- subgroup
unseen$f <- factor(c("zz", as.character(unseen$f[-1L])))
expect_error(
  dbarts::pdbart(factorFit, xind = "a", newdata = unseen, pl = FALSE),
  "has a level not present in the training data: 'zz'"
)
# a missing predictor is kept, on a fit that learned a route for it
dfNA <- df
dfNA$b[c(4L, 20L, 33L)] <- NA
naFit <- fitSmall(y ~ a + b, dfNA)
withMissing <- dfNA[dfNA$f == "u", ]
withMissing$b[1:2] <- NA
pdKept <- dbarts::pdbart(
  naFit,
  xind = "a",
  levs = list(2),
  newdata = withMissing,
  pl = FALSE
)
expect_false(anyNA(pdKept$fd[[1L]]))
expect_equal(
  pdKept$fd[[1L]][, 1L],
  rowMeanAt(naFit, withMissing, list(a = 2))
)
# a plain-vector offset cannot be evaluated on other rows
offsetValues <- rnorm(n)
vectorFit <- fitSmall(x, df$y, offset = offsetValues)
expect_error(
  dbarts::pdbart(vectorFit, newdata = x[1:10, ], pl = FALSE),
  "write the offset as a column of the data"
)
expect_error(
  dbarts::pdbart(gaussianFit, newdata = df, n.average.rows = 5L, pl = FALSE),
  "cannot be given with 'newdata'"
)
rm(subgroup, pdGroup, pdLevels, unseen, dfNA, naFit, withMissing, pdKept)

# --- n.average.rows and average.weights ---
# a subsample is reproducible and is the rows it drew
set.seed(5)
pdSample <- dbarts::pdbart(
  gaussianFit,
  xind = "a",
  levs = list(2),
  n.average.rows = 12L,
  pl = FALSE
)
set.seed(5)
sampled <- sort(sample.int(n, 12L))
expect_equal(
  pdSample$fd,
  dbarts::pdbart(
    gaussianFit,
    xind = "a",
    levs = list(2),
    newdata = df[sampled, ],
    pl = FALSE
  )$fd
)
expect_error(
  dbarts::pdbart(gaussianFit, n.average.rows = 0, pl = FALSE),
  "'n.average.rows' must be a positive whole number"
)
# weights: a weighted mean, unchanged by scale
weights <- runif(n)
pdWeighted <- dbarts::pdbart(
  gaussianFit,
  xind = "a",
  levs = list(2),
  average.weights = weights,
  pl = FALSE
)
atTwo <- df
atTwo$a <- 2
expect_equal(
  pdWeighted$fd[[1L]][, 1L],
  drop(predict(gaussianFit, atTwo) %*% weights) / sum(weights)
)
expect_equal(
  pdWeighted$fd,
  dbarts::pdbart(
    gaussianFit,
    xind = "a",
    levs = list(2),
    average.weights = 10 * weights,
    pl = FALSE
  )$fd
)
for (bad in list(
  weights[-1L],
  replace(weights, 1L, -1),
  replace(weights, 1L, NA)
)) {
  expect_error(
    dbarts::pdbart(gaussianFit, average.weights = bad, pl = FALSE),
    "'average.weights'"
  )
}
expect_error(
  dbarts::pdbart(gaussianFit, average.weights = numeric(n), pl = FALSE),
  "must not all be zero"
)
# an entry for a row the fit gives weight 0 is ignored
fitWeights <- rep_len(c(1, 0, 2), n)
zeroFit <- dbarts::bart(
  y ~ a + b,
  df,
  weights = fitWeights,
  n.trees = 5L,
  n.samples = 10L,
  n.burn = 5L,
  n.chains = 2L,
  n.threads = 1L,
  seed = 3L,
  keepTrees = TRUE,
  verbose = FALSE
)
pdZero <- function(w) {
  dbarts::pdbart(
    zeroFit,
    xind = "a",
    levs = list(2),
    average.weights = w,
    pl = FALSE
  )$fd
}
expect_equal(pdZero(weights), pdZero(replace(weights, fitWeights == 0, 50)))
# weights with a subsample: the sampled rows keep theirs, renormalized
set.seed(9)
pdBoth <- dbarts::pdbart(
  gaussianFit,
  xind = "a",
  levs = list(2),
  n.average.rows = 15L,
  average.weights = weights,
  pl = FALSE
)
set.seed(9)
sampled <- sort(sample.int(n, 15L))
expect_equal(
  pdBoth$fd[[1L]][, 1L],
  drop(predict(gaussianFit, atTwo[sampled, ]) %*% weights[sampled]) /
    sum(weights[sampled])
)
# weights on newdata's rows are normalized too
newWeights <- runif(20L)
expect_equal(
  dbarts::pdbart(
    gaussianFit,
    xind = "a",
    levs = list(2),
    newdata = df[1:20, ],
    average.weights = newWeights,
    pl = FALSE
  )$fd[[1L]][, 1L],
  drop(predict(gaussianFit, atTwo[1:20, ]) %*% newWeights) / sum(newWeights)
)
# a subsample is drawn only from rows with a positive weight
sparseWeights <- replace(weights, seq_len(n) %% 2L == 0L, 0)
set.seed(13)
pdSparse <- dbarts::pdbart(
  gaussianFit,
  xind = "a",
  levs = list(2),
  n.average.rows = 8L,
  average.weights = sparseWeights,
  pl = FALSE
)
set.seed(13)
positive <- which(sparseWeights > 0)
sampled <- positive[sort(sample.int(length(positive), 8L))]
expect_equal(
  pdSparse$fd[[1L]][, 1L],
  drop(predict(gaussianFit, atTwo[sampled, ]) %*% sparseWeights[sampled]) /
    sum(sparseWeights[sampled])
)
rm(newWeights, sparseWeights, pdSparse, positive)

# offsets under a subsample: an expression is evaluated on the rows, a plain
# vector gives each row its own value
expressionFit <- fitSmall(y ~ a + b, df, offset = b / 2)
set.seed(4)
pdExpression <- dbarts::pdbart(
  expressionFit,
  xind = "a",
  levs = list(2),
  n.average.rows = 10L,
  pl = FALSE
)
set.seed(4)
sampled <- sort(sample.int(n, 10L))
expect_equal(
  pdExpression$fd[[1L]][, 1L],
  rowMeans(predict(expressionFit, atTwo[sampled, ]))
)
set.seed(4)
pdVector <- dbarts::pdbart(
  vectorFit,
  xind = 1L,
  levs = list(2),
  n.average.rows = 10L,
  pl = FALSE
)
xAtTwo <- x
xAtTwo[, 1L] <- 2
expect_equal(
  pdVector$fd[[1L]][, 1L],
  rowMeans(predict(
    vectorFit,
    xAtTwo[sampled, ],
    offset = offsetValues[sampled]
  ))
)
expect_equal(
  pdVector$fd[[1L]][, 1L],
  as.vector(colMeans(vectorFit$fit$predict(xAtTwo[sampled, ]))) +
    mean(offsetValues[sampled])
)
rm(pdSample, sampled, weights, pdWeighted, atTwo, bad, fitWeights, zeroFit)
rm(pdZero, pdBoth, expressionFit, pdExpression, pdVector, xAtTwo)
rm(offsetValues, vectorFit)

# --- pd2bart's two-predictor shortcut ---
# it ignores the subsample and the weights, saying so
warnings.shortcut <- captureWarnings(
  pdShort <- dbarts::pd2bart(
    gaussianFit,
    levs = list(2, 0),
    average.weights = runif(n),
    pl = FALSE
  )
)
expect_equal(length(warnings.shortcut), 1L)
expect_true(grepl(
  "'average.weights'",
  conditionMessage(warnings.shortcut[[1L]])
))
expect_equal(
  pdShort$fd[, 1L],
  rowMeanAt(gaussianFit, df, list(a = 2, b = 0))
)
# while newdata still gives the grid, silently, and serves a fit kept
# without its call
subgroup <- df[df$f == "v", ]
warnings.grid <- captureWarnings(
  pdGrid <- dbarts::pd2bart(gaussianFit, newdata = subgroup, pl = FALSE)
)
expect_equal(length(warnings.grid), 0L)
expect_equal(
  pdGrid$levs[[1L]],
  quantile(subgroup$a, c(0.05, seq(0.1, 0.9, 0.1), 0.95)),
  check.attributes = FALSE
)
noCallFit <- fitSmall(y ~ a + b, df, keepCall = FALSE)
pdNoCall <- dbarts::pd2bart(
  noCallFit,
  levs = list(2, 0),
  newdata = subgroup,
  pl = FALSE
)
expect_equal(
  pdNoCall$fd[, 1L],
  rowMeanAt(noCallFit, subgroup, list(a = 2, b = 0))
)
rm(subgroup, warnings.grid, pdGrid, noCallFit, pdNoCall)
# but a posterior predictive draw takes the general route, averaging each
# row's own draw
set.seed(2)
pdDraw <- dbarts::pd2bart(
  gaussianFit,
  levs = list(2, 0),
  type = "ppd",
  pl = FALSE
)
set.seed(2)
expect_equal(
  pdDraw$fd[, 1L],
  rowMeanAt(gaussianFit, df, list(a = 2, b = 0), type = "ppd")
)
rm(warnings.shortcut, pdShort, pdDraw)

# --- a formula fit with no data argument ---
# its rows are those it holds, wherever its variables are now
aa <- df$a
bb <- df$b
yy <- df$y
envFit <- fitSmall(yy ~ aa + bb)
pdEnv <- dbarts::pdbart(envFit, xind = "aa", levs = list(2), pl = FALSE)
expect_equal(
  pdEnv$fd[[1L]][, 1L],
  rowMeans(predict(envFit, data.frame(aa = 2, bb = bb)))
)
localFit <- (function() {
  aaa <- df$a
  yyy <- df$y
  fitSmall(yyy ~ aaa)
})()
expect_equal(
  dbarts::pdbart(localFit, levs = list(2), pl = FALSE)$fd[[1L]][, 1L],
  rowMeans(predict(localFit, data.frame(aaa = rep(2, nrow(df)))))
)
rm(aa, bb, yy, envFit, pdEnv, localFit)

# --- refusals and aliases ---
# a type the family does not take is refused before anything is fit
expect_error(
  dbarts::pdbart(x, df$y, type = "prob", n.trees = -1L, pl = FALSE),
  "on this fit does not take type = \"prob\""
)
expect_error(
  dbarts::pdbart(
    x,
    df$count,
    family = "nbinom",
    type = "sigma",
    n.trees = -1L,
    pl = FALSE
  ),
  "does not take type = \"sigma\""
)
# a hurdle fit takes predict's "log"
hurdleLog <- dbarts::pdbart(
  fitSmall(x, df$semi, family = "hurdle.lognormal"),
  xind = "a",
  levs = list(2),
  type = "log",
  pl = FALSE
)
expect_identical(hurdleLog$type, "bart")
# a variable only in the offset is not a predictor
offsetOnlyFit <- fitSmall(y ~ a + offset(log(b + 5)), df)
expect_error(
  dbarts::pdbart(offsetOnlyFit, xind = "b", pl = FALSE),
  "only through its offset"
)
rm(hurdleLog, offsetOnlyFit)

rm(fitSmall, rowMeanAt, n, df, x, probitFit, negbinFit, gaussianFit)
rm(factorFit)
