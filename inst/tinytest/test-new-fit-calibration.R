# A new fit made from a data object, one that came out of a sampler included,
# calibrates its response-based priors from that data's response: the
# response's scale and sigma's starting estimate, unless the caller states
# sigest. A new fit is a new model; copy() is the same model again.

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
m$wm <- m$w * m$mask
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

# whatever else the regression reads: the routine, weights of either reading,
# an offset, a factor, a forest's basis
for (rule in c("dense", "sparse")) {
  expect_identical(
    sigmaOf(masked, sigest = rule),
    sigmaOf(y ~ x + z, m, weights = mask, sigest = rule),
    info = rule
  )
}
for (type in c("precision", "frequency")) {
  expect_identical(
    sigmaOf(
      maskedData(y ~ x + z, m, weights = w, weights.type = type),
      weights.type = type
    ),
    suppressWarnings(
      sigmaOf(y ~ x + z, m, weights = wm, weights.type = type)
    ),
    info = type
  )
}
expect_identical(
  sigmaOf(maskedData(y ~ x + g, m, offset = off)),
  sigmaOf(y ~ x + g, m, weights = mask, offset = off)
)
expect_identical(
  sigmaOf(
    maskedData(y ~ x + z, m, forests = list(forest(), forest(basis = t))),
    forests = list(forest(), forest(basis = t))
  ),
  sigmaOf(
    y ~ x + z,
    m,
    weights = mask,
    forests = list(forest(), forest(basis = t))
  )
)
# Student-t errors, and a survival fit, which takes no weights
expect_identical(sigmaOf(masked, family = student(4)), atZero)
survivalData <- function(mask) {
  maskedData(
    as.matrix(m[c("x", "z")]),
    cbind(exp(m$y), 1),
    family = "aft",
    mask = mask
  )
}
survivalSpec <- function(mask) {
  dbartsSpec(
    survivalData(mask),
    ctl,
    n.trees = 5L,
    family = "aft",
    survival = rep(1, n)
  )
}
expect_equal(survivalSpec(m$mask)$data@sigma, atZero, tolerance = 1e-12)

# fewer than two distinct values of the response in: every row, under one
# warning that counts the rows in. Two rows in leave no residual degrees of
# freedom, and their sd stands in
none <- rep(0, n)
single <- replace(none, 3L, 1)
for (mask in list(none, single)) {
  made <- heard(newFit(maskedData(y ~ x + z, m, mask = mask)))
  expect_identical(made$value$data@sigma, every)
  expect_identical(made$fallback, TRUE)
  expect_true(any(grepl(
    paste0(sum(mask), " of 60 observations? (is|are) in it.*starting sigma"),
    made$said
  )))
  survival <- heard(survivalSpec(mask))
  expect_equal(survival$value$data@sigma, every, tolerance = 1e-12)
  expect_identical(survival$fallback, TRUE)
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
expect_identical(keeps$copy()$data@sigma, every)
keeps$setData(keeps$data, updateScale = TRUE)
expect_identical(dbarts:::dataActive(keeps$data), m$mask)
expect_identical(keeps$data@sigma, every)
keeps$storeState()
file <- tempfile(fileext = ".rds")
saveRDS(keeps, file)
reloaded <- readRDS(file)
unlink(file)
invisible(reloaded$run(0L, 1L))
expect_identical(reloaded$data@sigma, every)

# a mask that keeps every row is no mask
expect_identical(
  draws(newFit(maskedData(y ~ x + z, m, mask = rep(1, n)))),
  draws(newFit(y ~ x + z, m))
)
