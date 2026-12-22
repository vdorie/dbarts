# A new fit made from a data object, one that came out of a sampler included,
# calibrates its response-based priors from that data's response: the
# response's scale and sigma's starting estimate, unless the caller states
# sigest. A new fit is a new model; copy() is the same model again.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(20261111L)
n <- 80L
d <- data.frame(x = rnorm(n), z = rnorm(n))
d$y <- d$x + 0.3 * rnorm(n)
ctl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  n.burn = 3L,
  updateState = FALSE,
  verbose = FALSE
)
draws <- function(sampler) sampler$run(3L, 5L)$train
newFit <- function(...) dbarts(..., n.trees = 5L, control = ctl, seed = 3L)

s <- newFit(y ~ x, d, sigest = 0.37)
expect_identical(s$data@sigma, 0.37)
s$setResponse(10 * d$y)
# the sampler holds the scale it was made with and its own sigma record
expect_identical(s$data@sigma, 0.37)

fresh <- newFit(y ~ x, transform(d, y = 10 * y))
freshDraws <- draws(fresh)
expect_true(fresh$data@sigma != 0.37)

# dbarts and dbartsSpec start from the fresh fit's range and sigest
fromData <- newFit(s$data)
expect_identical(fromData$data@sigma, fresh$data@sigma)
expect_identical(
  dbarts:::dataResponseRange(fromData$data),
  dbarts:::dataResponseRange(fresh$data)
)
expect_identical(draws(fromData), freshDraws)
spec <- dbartsSpec(s$data, ctl, n.trees = 5L, seed = 3L)
expect_identical(spec$data@sigma, fresh$data@sigma)
expect_identical(
  draws(new("dbartsSampler", spec$control, spec$model, spec$data)),
  freshDraws
)
# bart starts from the same
bartFit <- function(data, ...) {
  bart(
    data,
    ...,
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 3L,
    keepTrees = TRUE
  )
}
expect_identical(
  bartFit(s$data)$sigest,
  bartFit(dbartsData(y ~ x, transform(d, y = 10 * y)))$sigest
)
expect_identical(
  bartFit(s$data)$yhat.train,
  bartFit(dbartsData(y ~ x, transform(d, y = 10 * y)))$yhat.train
)

# a stated sigest wins, a rule and "auto" estimate
expect_identical(newFit(s$data, sigest = 0.5)$data@sigma, 0.5)
expect_identical(bartFit(s$data, sigest = 0.5)$sigest, 0.5)
expect_identical(
  dbartsSpec(s$data, ctl, sigest = 0.5)$data@sigma,
  0.5
)
for (rule in list("auto", "dense", NULL)) {
  expect_identical(newFit(s$data, sigest = rule)$data@sigma, fresh$data@sigma)
  expect_identical(
    dbartsSpec(s$data, ctl, sigest = rule)$data@sigma,
    fresh$data@sigma
  )
}

# copy() is the same model again
copied <- s$copy()
expect_identical(copied$data@sigma, 0.37)

# a plain data object is estimated as before
plain <- dbartsData(y ~ x, d)
expect_identical(
  newFit(plain)$data@sigma,
  newFit(y ~ x, d)$data@sigma
)

# a sampler of several forests carries a calibration map of the response's
# scale (anchor and unit); a new fit from its data derives it from the
# response given, as a fresh fit does
forest <- dbartsForests$forest
severalOn <- function(data, ...) {
  dbarts(
    data,
    ...,
    forests = list(forest(), forest(basis = z)),
    n.trees = 5L,
    control = ctl,
    seed = 3L
  )
}
several <- severalOn(y ~ x, d)
expect_false(is.null(several$data@forest.calibration))
several$setResponse(10 * d$y)
freshSeveral <- severalOn(y ~ x, transform(d, y = 10 * y))
expect_false(
  identical(
    several$data@forest.calibration,
    freshSeveral$data@forest.calibration
  )
)
renewed <- severalOn(several$data)
expect_identical(
  renewed$data@forest.calibration,
  freshSeveral$data@forest.calibration
)
expect_identical(draws(renewed), draws(freshSeveral))

# --- rows switched off --------------------------------------------------------
# the data of a sampler with rows switched off carry the mask, and a new fit
# made from them starts sigma from the rows in, as a fit with those rows at
# weight 0 does and as a fit to the rows in alone does. The rows out are far
# noisier, so every row's estimate is another number.

set.seed(20261219L)
n <- 60L
m <- data.frame(x = rnorm(n), z = rnorm(n), t = rnorm(n), g = gl(4L, 15L))
m$y <- m$x + rnorm(n, sd = rep(c(0.5, 3), c(40L, 20L)))
m$off <- m$z / 3
m$w <- rep(c(1, 2, 3), 20L)
m$mask <- rep(c(1, 0), c(40L, 20L))
rowsIn <- m$mask == 1
small <- list(
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 3L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
# the data of a sampler made by 'door' with the rows of 'mask' 0 switched off
maskedData <- function(..., mask = m$mask) {
  s <- newFit(...)
  s$setActiveRows(mask)
  s$data
}
sigmaOf <- function(...) newFit(...)$data@sigma
# a call's value, with the text of every warning it raised and whether each is
# the one for too little in the likelihood to read a scale from
heard <- function(expr) {
  said <- character()
  fallback <- logical()
  value <- withCallingHandlers(expr, warning = function(w) {
    said <<- c(said, conditionMessage(w))
    fallback <<- c(fallback, inherits(w, "dbartsScaleFallbackWarning"))
    invokeRestart("muffleWarning")
  })
  list(value = value, said = said, fallback = fallback)
}

masked <- maskedData(y ~ x + z, m)
every <- sigmaOf(y ~ x + z, m)
atZero <- sigmaOf(y ~ x + z, m, weights = mask)
expect_equal(
  atZero,
  summary(lm(y ~ x + z, m, subset = rowsIn))$sigma,
  tolerance = 1e-12
)
expect_true(every > 1.5 * atZero)

# every function that makes a new fit from the data
expect_identical(sigmaOf(masked), atZero)
expect_identical(dbartsSpec(masked, ctl, n.trees = 5L)$data@sigma, atZero)
expect_identical(do.call(bart, c(list(masked), small))$sigest, atZero)
group <- rep(1:6, each = 10L)
mixed <- suppressWarnings(do.call(
  rbart_vi,
  c(list(masked, group.by = group), small)
))
expect_identical(mixed$sigest, atZero)
# a hurdle fit's positive part, whose data keep the mask of its own rows
m$h <- ifelse(m$z > 0.5, 0, exp(m$y))
hurdleSigma <- function(...) {
  fit <- suppressWarnings(
    do.call(bart, c(list(...), small, list(family = "hurdle.lognormal")))
  )
  fit$positive$sigest
}
m$hw <- m$mask
expect_identical(
  hurdleSigma(maskedData(h ~ x + z, m)),
  hurdleSigma(dbartsData(h ~ x + z, m, weights = hw))
)

# either routine of the regression, and a factor predictor beside an offset
for (rule in c("dense", "sparse")) {
  expect_identical(
    sigmaOf(masked, sigest = rule),
    sigmaOf(y ~ x + z, m, weights = mask, sigest = rule),
    info = rule
  )
}
expect_identical(
  sigmaOf(maskedData(y ~ x + g, m, offset = off)),
  sigmaOf(y ~ x + g, m, weights = mask, offset = off)
)

# fewer than two distinct values of the response in: every row, under one
# warning that counts the rows in. Two rows in leave no residual degrees of
# freedom, and their sd stands in
none <- rep(0, n)
single <- replace(none, 3L, 1)
for (mask in list(none, single)) {
  made <- heard(newFit(maskedData(y ~ x + z, m, mask = mask)))
  expect_identical(made$value$data@sigma, every)
  expect_identical(dbarts:::dataResponseRange(made$value$data), range(m$y))
  expect_identical(made$fallback, TRUE)
  expect_true(any(grepl(
    paste0(sum(mask), " of 60 observations? (is|are) in it.*starting sigma"),
    made$said
  )))
  # the weights go with the mask: every row is read alike
  weighted <- heard(newFit(maskedData(
    y ~ x + z,
    m,
    weights = w,
    mask = mask
  )))
  expect_identical(weighted$value$data@sigma, every)
}
tied <- m
tied$y[4L] <- tied$y[3L]
made <- heard(newFit(
  maskedData(y ~ x + z, tied, mask = replace(single, 4L, 1))
))
expect_identical(made$value$data@sigma, sigmaOf(y ~ x + z, tied))
expect_identical(made$fallback, TRUE)
pair <- heard(newFit(
  maskedData(y ~ x + z, m, mask = replace(single, 4L, 1))
))
expect_equal(pair$value$data@sigma, sd(m$y[3:4]), tolerance = 1e-12)
expect_identical(pair$said, character())

# the caller's own number stands, and so does a fixed residual scale
expect_identical(sigmaOf(masked, sigest = 2.5), 2.5)
expect_identical(
  do.call(bart, c(list(masked), small, list(sigest = 2.5)))$sigest,
  2.5
)
expect_identical(sigmaOf(masked, family = gaussian(sigma = fixed(4))), 2)

# a sampler keeps the estimate it was made with, whatever rows go out after
keeps <- newFit(y ~ x + z, m)
keeps$setActiveRows(m$mask, updateScale = TRUE)
expect_identical(keeps$data@sigma, every)
keeps$setData(keeps$data, updateScale = TRUE)
expect_identical(dbarts:::dataActive(keeps$data), m$mask)
expect_identical(keeps$data@sigma, every)

# a mask that keeps every row is no mask
expect_identical(
  draws(newFit(maskedData(y ~ x + z, m, mask = rep(1, n)))),
  draws(newFit(y ~ x + z, m))
)

# --- every number under a mask ------------------------------------------------
# a fit made from masked data is the fit made with the same rows at weight 0:
# in each number creation reads from the data and in every draw

numbersOf <- function(sampler) {
  data <- sampler$data
  prior <- sampler$getLeafPrior()
  list(
    sigma = data@sigma,
    range = dbarts:::dataResponseRange(data),
    calibration = dbarts:::dataForestCalibration(data),
    basis = dbarts:::dataBasisScale(data),
    leaf = data@standardization,
    prior = prior,
    cuts = dbarts:::dataCutPoints(data),
    # the engine's own, a leaf's lengthscale among them
    engine = .Call(
      dbarts:::C_dbarts_bartcore_derivedRecords,
      sampler$getPointer(),
      FALSE
    )
  )
}
# The data of a sampler with rows switched off, and the same data with those
# rows at weight 0; the numbers that sampler wrote of its predictors are
# dropped, so that the new fit reads its own.
twoWays <- function(data, w = rep(1, n)) {
  data@standardization <- NULL
  data@basis.scale <- NULL
  zero <- dbarts:::withoutMask(data)
  dbarts:::dataWeights(zero) <- w * dbarts:::dataActive(data)
  list(mask = data, zero = zero)
}
expectSameFit <- function(ways, ..., info) {
  made <- newFit(ways$mask, ...)
  atZero <- newFit(ways$zero, ...)
  madeNumbers <- numbersOf(made)
  zeroNumbers <- numbersOf(atZero)
  for (what in names(zeroNumbers)) {
    expect_identical(
      madeNumbers[[what]],
      zeroNumbers[[what]],
      info = paste0(info, ": ", what)
    )
  }
  expect_identical(draws(made), draws(atZero), info = paste0(info, ": draws"))
  invisible(list(made = made, numbers = madeNumbers))
}
m$count <- rep(c(1, 2, 4, 30), c(15L, 15L, 10L, 20L)) + rep(0:1, 30L)
m$b <- rep(0:1, 30L)
m$two <- gl(2L, 1L, n)
m$o <- factor(rep(1:3, 20L), ordered = TRUE)
# the rows out hold the extremes of every column read
m$y[41:42] <- c(-40, 40)
m$t[41:42] <- c(-30, 30)
m$x[43:44] <- c(-20, 20)
ways <- twoWays(maskedData(y ~ x + z, m))

gaussianFit <- expectSameFit(ways, info = "gaussian")
expect_identical(gaussianFit$numbers$range, range(m$y[rowsIn]))
everyFit <- newFit(y ~ x + z, m)
expect_identical(dbarts:::dataResponseRange(everyFit$data), range(m$y))
# the cut points span every row either way
expect_identical(gaussianFit$numbers$cuts, numbersOf(everyFit)$cuts)
expectSameFit(ways, leaf.prior = normal(sd = 0.4), info = "named sd")
expectSameFit(
  ways,
  variance = varianceForest(n.trees = 3L),
  info = "variance forest"
)
expectSameFit(ways, family = student(4), info = "student")
expectSameFit(ways, family = student(), info = "student, df drawn")
expectSameFit(
  twoWays(maskedData(y ~ x + z, m, weights = w), m$w),
  info = "precision weights"
)
expectSameFit(
  twoWays(
    maskedData(y ~ x + z, m, weights = w, weights.type = "frequency"),
    m$w
  ),
  weights.type = "frequency",
  info = "frequency weights"
)
expectSameFit(
  twoWays(maskedData(y ~ x + z, m, offset = off)),
  info = "offset"
)

# several forests: the anchor, a stated sd's unit and the basis's scale
basisFit <- expectSameFit(
  ways,
  forests = list(forest(), forest(basis = m$t)),
  info = "numeric basis"
)
expect_equal(
  basisFit$numbers$basis[[2L]],
  sd(m$t[rowsIn]),
  tolerance = 1e-12
)
unitFit <- expectSameFit(
  ways,
  forests = list(forest(sd = 0.5), forest(basis = m$t, sd = 0.3)),
  info = "stated sds"
)
expect_equal(
  unitFit$numbers$calibration[["unit"]] /
    newFit(
      y ~ x + z,
      m,
      subset = rowsIn,
      forests = list(forest(sd = 0.5), forest(basis = t, sd = 0.3))
    )$data@forest.calibration[["unit"]],
  1,
  tolerance = 1e-12
)
expectSameFit(
  ways,
  forests = list(forest(), forest(basis = m$two)),
  info = "factor basis"
)

# a linear or gp leaf's covariate
leafFit <- expectSameFit(ways, leaf.prior = linear("x"), info = "linear leaf")
expect_equal(
  unlist(leafFit$numbers$leaf[[1L]], use.names = FALSE),
  c(mean(m$x[rowsIn]), sd(m$x[rowsIn])),
  tolerance = 1e-12
)
expectSameFit(ways, leaf.prior = gp("x"), info = "gp leaf")

# a count fit's center, and the families that read no scale off the response
countWays <- twoWays(maskedData(count ~ x + z, m, family = "nbinom"))
countFit <- expectSameFit(countWays, family = "nbinom", info = "nbinom")
expect_equal(
  countFit$numbers$range[1L],
  log(mean(m$count[rowsIn])),
  tolerance = 1e-12
)
binaryWays <- twoWays(maskedData(b ~ x + z, m, family = "probit"))
for (family in c("probit", "logistic")) {
  expectSameFit(binaryWays, family = family, info = family)
  expectSameFit(
    binaryWays,
    family = family,
    forests = list(forest(), forest(basis = m$t)),
    info = paste(family, "numeric basis")
  )
  expectSameFit(
    binaryWays,
    family = family,
    leaf.prior = linear("x"),
    info = paste(family, "linear leaf")
  )
}
expectSameFit(
  twoWays(maskedData(o ~ x + z, m, family = "ordinal")),
  family = "ordinal",
  info = "ordinal"
)

# a survival fit takes no weights: with every time an event it is the
# gaussian fit of the log times, and a censored row kept counts at its time
handFit <- function(spec) {
  new("dbartsSampler", spec$control, spec$model, spec$data)
}
# the data as a sampler's own hold them once rows are switched off
withMask <- function(data, mask) {
  dbarts:::`dataActive<-`(data, value = mask)
}
survivalFit <- function(
  status,
  ...,
  data = m,
  mask = m$mask,
  offset = NULL
) {
  x <- as.matrix(data[c("x", "z")])
  s <- newFit(x, cbind(exp(data$y), status), family = "aft", offset = offset)
  s$setActiveRows(mask)
  dbartsSpec(
    s$data,
    ctl,
    n.trees = 5L,
    seed = 3L,
    family = "aft",
    survival = status,
    ...
  )
}
events <- handFit(survivalFit(rep(1, n)))
logTime <- log(exp(m$y))
atZeroTime <- newFit(
  as.matrix(m[c("x", "z")]),
  logTime,
  weights = m$mask
)
expect_identical(
  numbersOf(events)[c("sigma", "range", "prior", "cuts")],
  numbersOf(atZeroTime)[c("sigma", "range", "prior", "cuts")]
)
expect_identical(draws(events), draws(atZeroTime))
censored <- handFit(survivalFit(rep(c(1, 1, 0), 20L)))
expect_identical(
  dbarts:::dataResponseRange(censored$data),
  range(logTime[rowsIn])
)

# --- the same by hand -----------------------------------------------------------
# made with every row in and then told the mask, with updateScale = TRUE, the
# sampler is the one a masked creation makes. The call restates sigma's start
# from the range of every row to that of the rows in, which can round in the last
# digit; both ranges here are powers of two, so that nothing rounds
byHand <- function(spec) {
  mask <- dbarts:::dataActive(spec$data)
  spec$data <- dbarts:::withoutMask(spec$data)
  s <- handFit(spec)
  s$setActiveRows(mask, updateScale = TRUE)
  s
}
specOf <- function(...) dbartsSpec(..., ctl, n.trees = 5L, seed = 3L)
plain <- m
plain$x <- rnorm(n)
plain$y <- pmax(pmin(plain$x + plain$z / 2, 1.9), -1.9)
plain$y[c(1:2, 41:42)] <- c(-2, 2, -8, 8)
plainMask <- maskedData(y ~ x + z, plain)
specs <- list(
  gaussian = specOf(plainMask),
  student = specOf(plainMask, family = student(4)),
  aft = survivalFit(rep(c(1, 1, 0), 20L), data = plain),
  nbinom = specOf(
    maskedData(count ~ x + z, m, family = "nbinom"),
    family = "nbinom"
  )
)
for (family in names(specs)) {
  made <- handFit(specs[[family]])
  hand <- byHand(specs[[family]])
  expect_identical(
    dbarts:::dataResponseRange(made$data),
    dbarts:::dataResponseRange(hand$data),
    info = family
  )
  expect_identical(draws(made), draws(hand), info = family)
}

# --- held afterward ------------------------------------------------------------
# a copy, a reload, a state put back and the sampler's own data keep the
# numbers, whether the mask came at creation or later. A sampler masked later
# holds every row's numbers, and what is made of its data for a copy or a draw
# from its prior does not read them again over the rows kept
later <- newFit(y ~ x + z, m, leaf.prior = linear("x"))
later$setActiveRows(m$mask)
laterBasis <- newFit(y ~ x + z, m, forests = list(forest(), forest(basis = t)))
laterBasis$setActiveRows(m$mask)
holders <- list(
  creation = newFit(ways$mask, leaf.prior = linear("x")),
  later = later,
  creationBasis = basisFit$made,
  laterBasis = laterBasis
)
for (label in names(holders)) {
  s <- holders[[label]]
  held <- numbersOf(s)
  expect_identical(numbersOf(s$copy()), held, info = paste(label, "copy"))
  s$storeState()
  stored <- s$state
  reloaded <- reloadOf(s)
  invisible(reloaded$getPointer())
  expect_identical(numbersOf(reloaded), held, info = paste(label, "reload"))
  s$setState(stored)
  expect_identical(numbersOf(s), held, info = paste(label, "setState"))
  # a sampler of several forests takes no new data
  if (length(s$model@forests) < 2L) {
    s$setData(s$data)
    expect_identical(numbersOf(s), held, info = paste(label, "setData"))
  }
}
expect_identical(
  dbarts:::dataResponseRange(later$data),
  dbarts:::dataResponseRange(everyFit$data)
)
expect_identical(
  numbersOf(dbarts:::samplerFromOwnData(
    later$control,
    later$model,
    later$data
  )),
  numbersOf(later)
)
expect_null(dbarts:::dataActive(
  dbarts:::samplerFromOwnData(later$control, later$model, later$data)$data
))

# --- too little to read under a mask ---------------------------------------------
# each number comes from every row, under one warning that names them all
oneRowFit <- function(...) {
  heard(newFit(twoWays(maskedData(y ~ x + z, m, mask = single))$mask, ...))
}
leafFallback <- oneRowFit(leaf.prior = linear("x"))
expect_equal(
  unlist(
    leafFallback$value$data@standardization[[1L]],
    use.names = FALSE
  ),
  c(mean(m$x), sd(m$x)),
  tolerance = 1e-12
)
expect_identical(leafFallback$fallback, TRUE)
expect_true(grepl(
  "response's scale, .*starting sigma and the center and scale of \"x\"",
  leafFallback$said
))
basisFallback <- oneRowFit(forests = list(forest(), forest(basis = m$t)))
expect_equal(
  dbarts:::dataBasisScale(basisFallback$value$data)[[2L]],
  sd(m$t),
  tolerance = 1e-12
)
expect_identical(basisFallback$fallback, TRUE)
expect_true(grepl(
  "\\(1 of 60 observations is in it\\).*starting sigma and the scale of forest",
  basisFallback$said
))
countFallback <- heard(newFit(
  maskedData(count ~ x + z, m, family = "nbinom", mask = single),
  family = "nbinom"
))
expect_equal(
  dbarts:::dataResponseRange(countFallback$value$data)[1L],
  log(mean(m$count)),
  tolerance = 1e-12
)
expect_identical(countFallback$fallback, TRUE)
for (mask in list(none, single)) {
  fallback <- heard(handFit(survivalFit(rep(1, n), mask = mask)))
  expect_equal(
    fallback$value$data@sigma,
    everyFit$data@sigma,
    tolerance = 1e-12
  )
  expect_identical(
    dbarts:::dataResponseRange(fallback$value$data),
    range(logTime)
  )
  expect_identical(fallback$fallback, TRUE)
  expect_true(grepl("the prior's center and the starting sigma", fallback$said))
}
# the two log times kept are one value less their offsets: a leaf's covariate
# is read from every row with the response
shifted <- m
shifted$y[3:4] <- c(0, 1)
shiftedFit <- suppressWarnings(handFit(survivalFit(
  rep(1, n),
  leaf.prior = linear("x"),
  data = shifted,
  mask = replace(single, 4L, 1),
  offset = rep(0:1, 30L)
)))
expect_equal(
  unlist(shiftedFit$data@standardization[[1L]], use.names = FALSE),
  c(mean(m$x), sd(m$x)),
  tolerance = 1e-12
)
# a mask given to dbartsSpec() is counted there, once, whatever else it reads
for (arguments in list(
  list(),
  list(leaf.prior = dbartsPriors$linear("x")),
  list(
    forests = list(dbartsForests$forest(), dbartsForests$forest(basis = m$t))
  )
)) {
  data <- dbartsData(y ~ x + z, m)
  spec <- heard(do.call(specOf, c(list(data, active = single), arguments)))
  expect_identical(spec$fallback, TRUE)
  expect_true(grepl("the response's scale", spec$said))
  made <- heard(handFit(spec$value))
  expect_identical(dbarts:::dataResponseRange(made$value$data), range(m$y))
}
# and once where the weights had left too few as well
few <- heard(specOf(
  dbartsData(y ~ x + z, m, weights = single),
  active = single
))
expect_identical(few$fallback, TRUE)
expect_identical(length(few$said), 1L)
expect_identical(heard(handFit(few$value))$said, character())

# --- a mask given to dbartsSpec() -------------------------------------------------
# it is the sampler's own from then on, so a later call reads the rows it keeps
spec <- specOf(
  dbartsData(y ~ x + z, m),
  leaf.prior = dbartsPriors$linear("x"),
  active = m$mask
)
handed <- handFit(spec)
moved <- m$x^2
handed$setPredictor(moved, "x", updateStandardization = TRUE)
expect_equal(
  unlist(handed$data@standardization[[1L]], use.names = FALSE),
  c(mean(moved[rowsIn]), sd(moved[rowsIn])),
  tolerance = 1e-12
)
expect_identical(handed$data@sigma, spec$data@sigma)

# in each family the sampler holds the mask. A scale the data record is used and
# not read again, whether the mask is theirs or handed, and nothing is said of
# it; numbers they do not record are read, and the text names those alone
fromRecord <- function(s, data = s$data) {
  heard(new("dbartsSampler", s$control, s$model, data))
}
recorded <- list(
  gaussian = newFit(y ~ x + z, m, leaf.prior = linear("x")),
  nbinom = newFit(count ~ x + z, m, family = "nbinom"),
  aft = newFit(
    as.matrix(m[c("x", "z")]),
    cbind(exp(m$y), 1),
    family = "aft",
    leaf.prior = linear("x")
  ),
  basis = newFit(y ~ x + z, m, forests = list(forest(), forest(basis = t)))
)
unread <- c(
  gaussian = "the center and scale of \"x\" are",
  aft = "the center and scale of \"x\" are"
)
for (label in names(recorded)) {
  s <- recorded[[label]]
  held <- dbarts:::dataResponseRange(s$data)
  made <- fromRecord(s, withMask(s$data, single))
  expect_identical(made$said, character(), info = label)
  expect_identical(dbarts:::dataActive(made$value$data), single, info = label)
  s$setActiveRows(m$mask)
  made <- fromRecord(s)
  expect_identical(
    dbarts:::dataResponseRange(made$value$data),
    held,
    info = label
  )
  if (label %in% names(unread)) {
    data <- s$data
    data@standardization <- NULL
    made <- fromRecord(s, withMask(data, single))
    expect_identical(
      made$said,
      paste0(
        "fewer than two distinct values of the response are in the ",
        "likelihood (1 of 60 observations is in it), so ",
        unread[[label]],
        " taken from all 60"
      ),
      info = label
    )
  }
}

# a basis constant over the rows kept is refused as at weight 0, though it
# varies over every row
m$flat <- ifelse(rowsIn, 2, m$t)
m$oneLevel <- factor(ifelse(rowsIn, "a", "b"))
for (data in ways) {
  expect_error(
    newFit(data, forests = list(forest(), forest(basis = m$flat))),
    "is constant \\(2 on every row in the likelihood\\)"
  )
  expect_error(
    newFit(data, forests = list(forest(), forest(basis = m$oneLevel))),
    "on every row in the likelihood, so its other level has no observations"
  )
}
