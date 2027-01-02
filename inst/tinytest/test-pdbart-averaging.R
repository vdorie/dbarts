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
# an offset that reads a variable of the data beside other values follows it; the
# same of a matrix fit, which has the same draws, is given by hand
a <- df$a
mixedFit <- fitSmall(y ~ a + b, df, offset = a * shift)
mixedRows <- dbarts:::pdbart.base(mixedFit, FALSE, "pdbart")
heldFit <- fitSmall(x, df$y, offset = a * shift)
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
    averagesAt(mixedFit, mixedRows, bound)[, 1:3],
    cbind(
      rowMeanAt(heldFit, x, list(a = 1.5), offset = 1.5 * shift),
      rowMeanAt(heldFit, x, list(a = 2), offset = 2 * shift),
      rowMeanAt(heldFit, x, list(a = 2.5), offset = 2.5 * shift),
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
    rowMeanAt(heldFit, x[rows, ], set, offset = a * shift[rows])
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
# an offset that reads the variable set is worked out at its value, in a fit that
# dropped rows too, whose values outside the data are for every row it was given;
# a matrix fit's is not of its columns, whatever their names, and is asked for
someRows <- setdiff(seq_len(n), c(4L, 31L, 32L))
keptRows <- list(all = seq_len(n), missing = someRows, subset = 11:50)
mixedResponses <- list(gaussian = "y", hurdle.lognormal = "semi")
dropping <- list(
  default = dbarts::na.keepPredictors,
  own = function(object, ...) stats::na.omit(object)
)
fitKept <- function(family, rows, offset, form, ...) {
  kept <- keptRows[[rows]]
  response <- mixedResponses[[family]]
  given <- df
  if (family != "gaussian") {
    # a hurdle fit keeps no value of a variable outside the data
    given$shift <- shift
  }
  if (rows == "missing") {
    given[[response]][-kept] <- NA
  }
  arguments <- if (form == "formula") {
    list(stats::reformulate(c("a", "b"), response), given)
  } else {
    list(as.matrix(given[c("a", "b")]), given[[response]])
  }
  arguments <- c(arguments, list(family = family, offset = offset, ...))
  if (rows == "subset") {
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
    for (action in dropping) {
      kept <- keptRows[[rows]]
      info <- paste(family, rows)
      follows <- fitKept(
        family,
        rows,
        quote(a * shift),
        "formula",
        na.action = action
      )
      asks <- fitKept(
        family,
        rows,
        quote(a * shift),
        "matrix",
        na.action = action
      )
      at <- function(fit, values, offset) {
        rowMeanAt(fit, x[kept, ], values, offset = offset, type = "ev")
      }
      byHand <- cbind(
        at(asks, list(a = 1.5), 1.5 * shift[kept]),
        at(asks, list(a = 2.5), 2.5 * shift[kept])
      )
      expect_equal(curveOf(follows), byHand, info = info)
      byHand <- cbind(at(asks, list(b = 1), (a * shift)[kept]))
      expect_equal(curveOf(follows, "b", 1), byHand, info = info)
      expect_equal(curveOf(asks, "b", 1), byHand, info = info)
      expect_error(
        curveOf(asks),
        "set 'a' in rows of your own and give predict()",
        fixed = TRUE,
        info = info
      )
      expect_error(predict(asks, x), "'a * shift', which has", fixed = TRUE)
      expect_error(predict(asks, dbarts::at(a = 2)), "give an 'offset'")
      expect_equal(
        rowMeans(predict(asks, dbarts::at(a = 2), offset = 1)),
        at(asks, list(a = 2), 1),
        info = info
      )
    }
  }
}
for (test in list(x, dbarts::at(a = 2))) {
  expect_error(fitSmall(x, df$y, test, offset = a), "give .*offset")
  expect_error(fitSmall(df[c("a", "b")], df$y, test, offset = a), "offset")
}
# as it is of each part of a hurdle fit
fit <- fitKept(
  "hurdle.lognormal",
  "all",
  quote(list(zero = a * shift)),
  "matrix"
)
expect_error(curveOf(fit, type = "prob"), "cannot be evaluated again")
expect_error(predict(fit, x), "the zero part's offset")
expect_error(predict(fit, dbarts::at(a = 2)), "give an 'offset'")
expect_equal(
  curveOf(fit, "b", 1, type = "prob")[, 1L],
  rowMeanAt(fit, x, list(b = 1), offset = list(zero = a * shift), type = "prob")
)
# one number is every row's, and no column of the new rows
k <- 2
fit <- fitSmall(df[c("a", "b")], df$y, offset = k)
new <- data.frame(a = c(1, 2), b = 0, k = 5)
byHand <- t(matrix(fit$fit$predict(as.matrix(new[1:2]), 2), 2L))
expect_equal(unname(predict(fit, new)), byHand)
byHand <- rowMeanAt(fit, df[c("a", "b")], list(b = 0))
expect_equal(curveOf(fit, "b", 0)[, 1L], byHand)
# an offset whose values are for the training rows however it is given others
byShift <- list(v = shift)
fit <- fitKept("gaussian", "subset", quote(a * byShift$v), "formula")
expect_error(curveOf(fit), "'a * byShift$v', which has", fixed = TRUE)
byHand <- fitKept("gaussian", "subset", quote(a * shift), "matrix")
at <- rowMeanAt(byHand, x[11:50, ], list(b = 1), offset = (a * shift)[11:50])
expect_equal(curveOf(fit, "b", 1)[, 1L], at)
# the offset is worked out as it was written, as lm does, whatever the
# 'na.action' made of its variables
ownActions <- list(
  cap = function(object, ...) transform(object, a = pmin(a, 2)),
  center = function(object, ...) transform(object, a = a - 2),
  fill = function(object, ...) {
    object[] <- lapply(object, function(v) {
      replace(v, is.na(v), mean(v, na.rm = TRUE))
    })
    object
  }
)
for (name in names(ownActions)) {
  given <- df
  if (name == "fill") {
    given$a[c(3L, 9L)] <- NA
  }
  given$semi <- exp(given$y / 4) * (df$b > 0)
  new <- data.frame(a = c(1, 2), b = 0)
  own <- fitSmall(
    y ~ a + b,
    given,
    offset = log(a),
    na.action = ownActions[[name]]
  )
  expect_equal(
    unname(predict(own, new)),
    t(matrix(own$fit$predict(as.matrix(new), log(1:2)), 2L)),
    info = name
  )
  if (name == "fill") {
    next
  }
  # not through the dots, where a list is its numbers
  own <- dbarts::bart(
    semi ~ a + b,
    given,
    family = "hurdle.lognormal",
    offset = list(zero = log(a)),
    na.action = ownActions[[name]],
    n.trees = 5L,
    n.samples = 10L,
    n.burn = 5L,
    n.chains = 2L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE
  )
  link <- own$zero$fit$predict(as.matrix(new), log(1:2))
  expect_equal(
    unname(predict(own, new, type = "prob")),
    t(pnorm(matrix(link, 2L))),
    info = name
  )
}
rm(someRows, keptRows, mixedResponses, dropping, fitKept, curveOf, rows)
rm(action, kept, info, follows, asks, at, test, k, new, byShift, ownActions)
rm(name, given, own, link)
rm(a, mixedFit, mixedRows, heldFit, basisFit)
rm(averagesAt, shift, matrixFit, rowWeights, ownRows, bound, byHand)
rm(autoTypes, family, fit, pd, pdEv, pdLink, pdProb, pdCount, pdPpd)
rm(heteroFit, pdSigma, hurdleFit)

# --- a sampler's offset follows a variable that it reads, as with at() ---
dg <- data.frame(y = df$y, a = df$a, b = df$b)
dg$g <- factor(rep_len(c("u", "v", "w"), n))
shift <- 1 + df$b / 3
control <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.burn = 5L,
  n.samples = 10L,
  verbose = FALSE,
  keepTrees = TRUE
)
ranSampler <- function(formula, ..., with = control) {
  set.seed(5)
  sampler <- dbarts::dbarts(formula, dg, ..., control = with, n.trees = 5L)
  sampler$run()
  sampler
}
drawsOf <- function(sampler, key, value) {
  levs <- list(value)
  dbarts::pdbart(sampler, xind = key, levs = levs, pl = FALSE)$fd[[1L]][, 1L]
}
# the mean over the rows of the trees at 'rows', and the offset given by hand
handOf <- function(sampler, rows, offset) {
  trees <- sampler$predict(rows, offset.test = 0)
  unname(colMeans(trees + offset))
}
sampler <- ranSampler(y ~ a + b + g, offset = a * shift)
atA <- transform(dg, a = 1.5)
byHand <- handOf(sampler, atA, 1.5 * shift)
expect_equal(drawsOf(sampler, "a", 1.5), byHand)
byHand <- handOf(sampler, transform(dg, b = 0), dg$a * shift)
expect_equal(drawsOf(sampler, "b", 0), byHand)
pd <- dbarts::pd2bart(
  sampler,
  xind = c("a", "b"),
  levs = list(c(1.5, 2), 0),
  pl = FALSE
)
byHand <- handOf(sampler, transform(dg, a = 1.5, b = 0), 1.5 * shift)
expect_equal(pd$fd[, 1L], byHand)
# one set later stays, with what the variable changes in the written one
sampler$setOffset(2 * shift)
byHand <- handOf(sampler, atA, 2 * shift + (1.5 - dg$a) * shift)
expect_equal(drawsOf(sampler, "a", 1.5), byHand)
# a factor by its label, and of the rows averaged over alone
sampler <- ranSampler(y ~ a + b + g, offset = ifelse(g == "v", 3, b))
atG <- replace(dg, "g", list(factor(rep("v", n), levels(dg$g))))
expect_equal(drawsOf(sampler, "g", "v"), handOf(sampler, atG, 3))
atG$g[] <- "u"
invisible(sampler$setActiveRows(rep(c(1, 0), c(40L, n - 40L))))
trees <- sampler$predict(atG, offset.test = 0)[1:40, ]
expect_equal(drawsOf(sampler, "g", "u"), colMeans(trees + dg$b[1:40]))
# an offset() term
sampler <- ranSampler(y ~ a + b + offset(2 * a))
expect_equal(drawsOf(sampler, "a", 1.5), handOf(sampler, atA, 3))
# of a sampler that keeps no trees, whose rows are test rows while it runs
control@keepTrees <- FALSE
sampler <- ranSampler(y ~ a + b, offset = a * shift)
invisible(sampler$setTestPredictorAndOffset(atA, 1.5 * shift))
byHand <- colMeans(sampler$run(0L, 10L)$test)
sampler <- ranSampler(y ~ a + b, offset = a * shift)
expect_equal(suppressWarnings(drawsOf(sampler, "a", 1.5)), byHand)
# one given with a matrix is for its rows, and log(a) does not say what a is
a <- dg$a
set.seed(5)
sampler <- dbarts::dbarts(x, dg$y, offset = a * shift, control = control)
expect_error(drawsOf(sampler, "a", 1.5), "cannot be evaluated again")
sampler <- ranSampler(y ~ log(a) + b, offset = a * shift)
expect_error(drawsOf(sampler, "log(a)", 0), "but the offset uses 'a' itself")
rm(dg, shift, control, ranSampler, drawsOf, handOf, sampler, atA, byHand, pd)
rm(atG, trees, a)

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
  "fit with a formula and the offset as a column of 'data'"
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
# and so does an offset that reads a variable, though every row now has the same:
# each row moves by its own change
atBoth <- transform(df, a = 2, b = 0)
moves <- 2 * (2 - df$a)
surfaceOf <- function(object, ...) {
  levs <- list(2, 0)
  drop(dbarts::pd2bart(object, levs = levs, pl = FALSE, ...)$fd)
}
written <- list(
  quote(fitSmall(y ~ a + b, df, offset = 2 * a)),
  quote(fitSmall(y ~ a + b + offset(2 * a), df))
)
for (call in written) {
  fit <- eval(call)
  fit$fit$setOffset(rep(0, n))
  trees <- fit$fit$predict(atBoth, offset.test = 0)
  byHand <- as.double(apply(trees + moves, 2:3, mean))
  expect_equal(as.double(surfaceOf(fit)), byHand)
  expect_equal(as.double(surfaceOf(fit$fit)), byHand)
}
fit <- dbarts::bart(
  semi ~ a + b,
  df,
  family = "hurdle.lognormal",
  offset = list(zero = 2 * a),
  n.trees = 5L,
  n.samples = 10L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
fit$zero$fit$setOffset(rep(0, n))
trees <- fit$zero$fit$predict(atBoth, offset.test = 0)
expect_equal(
  as.double(surfaceOf(fit, type = "prob")),
  unname(colMeans(pnorm(trees + moves)))
)
rm(atBoth, moves, surfaceOf, written, call, fit, trees, byHand)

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
