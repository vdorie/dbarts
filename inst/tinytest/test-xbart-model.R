source(
  system.file("common", "friedmanData.R", package = "dbarts"),
  local = TRUE
)

# test that works with non-standard models
x <- testData$x
y <- testData$y

k <- c(4, 8)
expect_silent(
  dbarts::xbart(
    x,
    y,
    method = "k-fold",
    n.reps = 3L,
    n.samples = 6L,
    n.burn = c(10L, 5L),
    n.test = 5,
    k = k,
    n.threads = 1L,
    family = gaussian(sigma = chisq(2.5, 0.9))
  )
)

expect_silent(
  dbarts::xbart(
    x,
    y,
    method = "k-fold",
    n.reps = 3L,
    n.samples = 6L,
    n.burn = c(10L, 5L),
    n.test = 5,
    k = k,
    n.threads = 1L,
    family = gaussian(sigma = fixed(2))
  )
)

# xbart's own residual-prior default is the literal chisq() object - it has
# no sigdf/sigquant shorthands for bart's NULL-triggers-shorthand sentinel to
# build from - so an unsupplied one is byte-identical to naming the default
# explicitly
expect_identical(
  dbarts::xbart(
    x,
    y,
    n.reps = 2L,
    n.samples = 6L,
    n.burn = c(10L, 5L),
    n.threads = 1L,
    seed = 15L
  ),
  dbarts::xbart(
    x,
    y,
    n.reps = 2L,
    n.samples = 6L,
    n.burn = c(10L, 5L),
    n.threads = 1L,
    seed = 15L,
    family = gaussian(sigma = chisq())
  )
)

n.trees <- c(5L, 10L)
expect_silent(
  dbarts::xbart(
    x,
    y,
    method = "k-fold",
    n.reps = 3L,
    n.samples = 6L,
    n.burn = c(10L, 5L),
    n.test = 5,
    n.trees = n.trees,
    n.threads = 1L
  )
)

# split.probs and dart reach the tree prior, which used to be hardcoded to a
# uniform cgm; both fix or sample the split-variable probabilities while power
# and base stay the swept grid
p <- ncol(x)
expect_silent(
  dbarts::xbart(
    x,
    y,
    method = "k-fold",
    n.reps = 2L,
    n.samples = 6L,
    n.burn = c(10L, 5L),
    n.test = 5,
    n.threads = 1L,
    split.probs = c(5, rep(1, p - 1L))
  )
)
expect_silent(
  dbarts::xbart(
    x,
    y,
    method = "k-fold",
    n.reps = 2L,
    n.samples = 6L,
    n.burn = c(10L, 5L),
    n.test = 5,
    n.threads = 1L,
    split.probs = dbarts::dbartsPriors$dart()
  )
)
expect_silent(
  dbarts::xbart(
    x,
    y,
    method = "k-fold",
    n.reps = 2L,
    n.samples = 6L,
    n.burn = c(10L, 5L),
    n.test = 5,
    n.threads = 1L,
    split.probs = dbarts::dbartsPriors$dart(a = 1)
  )
)
expect_error(
  dbarts::xbart(x, y, n.reps = 1L, n.threads = 1L, split.probs = c(1, 2)),
  pattern = "does not equal number of columns"
)

# The four flat knobs. Fits stay tiny; each assertion shows a knob
# demonstrably reaches the fit or a bad value is refused.
quickXbart <- function(...) {
  dbarts::xbart(
    x,
    y,
    n.reps = 2L,
    n.samples = 6L,
    n.burn = c(10L, 5L),
    n.threads = 1L,
    ...
  )
}

# each knob moves the fit at a fixed seed: n.cuts changes the cut grid,
# useQuantiles changes rule placement, n.thin changes which sweeps are
# recorded, storage changes the residual's working precision
expect_false(identical(
  quickXbart(seed = 11L, n.cuts = 5L),
  quickXbart(seed = 11L, n.cuts = 90L)
))
expect_false(identical(
  quickXbart(seed = 12L, useQuantiles = FALSE),
  quickXbart(seed = 12L, useQuantiles = TRUE)
))
expect_false(identical(
  quickXbart(seed = 13L, n.thin = 1L),
  quickXbart(seed = 13L, n.thin = 3L)
))
# storage: in single precision each fold's fit draws the trees it draws in
# double, so the losses agree to that precision and are not the same numbers,
# whether the argument or the control says it
double <- quickXbart(seed = 14L, storage = "double")
single <- quickXbart(seed = 14L, storage = "single")
expect_false(identical(single, double))
expect_equal(single, double, tolerance = 1e-5)
expect_identical(
  quickXbart(seed = 14L, control = dbartsControl(storage = "single")),
  single
)
# a fit that cannot keep it is refused as any other fit of its kind is
unsupported <- paste(
  "storage = \"single\" is currently supported only for gaussian models with",
  "constant leaves"
)
expect_error(
  quickXbart(seed = 14L, storage = "single", leaf.prior = linear(1L)),
  unsupported,
  fixed = TRUE
)
expect_error(
  xbart(
    x,
    as.integer(y > stats::median(y)),
    n.reps = 1L,
    n.samples = 2L,
    n.burn = c(1L, 1L),
    n.threads = 1L,
    storage = "single"
  ),
  unsupported,
  fixed = TRUE
)

# shape-check refusals (f2), mirroring dbartsControl's own validity messages
expect_error(
  quickXbart(n.cuts = 0L),
  pattern = "'n.cuts' must contain positive integers"
)
expect_error(
  quickXbart(n.cuts = NA_integer_),
  pattern = "'n.cuts' must contain positive integers"
)
expect_error(
  quickXbart(useQuantiles = NA),
  pattern = "'useQuantiles' must be TRUE or FALSE"
)
expect_error(
  quickXbart(n.thin = -1L),
  pattern = "'n.thin' must be a positive integer"
)
expect_error(quickXbart(storage = "half"), pattern = "should be one of")

# tree.prior is not an argument of xbart; a written value is refused with its
# translation into the plain arguments
expect_error(
  quickXbart(tree.prior = dbarts::dbartsPriors$cgm(3, 0.5)),
  pattern = paste0(
    "'tree.prior' is not an argument of 'xbart': write the tree prior as ",
    "plain arguments, power = 3, base = 0.5; xbart() takes power and base ",
    "as grid axes"
  ),
  fixed = TRUE
)
expect_silent(quickXbart(
  split.probs = c(5, rep(1, p - 1L)),
  power = c(1, 2),
  base = 0.9,
  k = 2
))

rm(quickXbart)

# the control's proposal mixture reaches the folds' samplers
proposing <- function(...) {
  dbarts::xbart(
    x,
    y,
    n.reps = 1L,
    n.samples = 6L,
    n.burn = c(10L, 5L),
    n.trees = 5L,
    n.threads = 1L,
    seed = 15L,
    control = dbartsControl(...)
  )
}
stated <- proposing(
  proposal.probs = c(birth_death = 0.6, swap = 0, change = 0.4, birth = 0.5)
)
moved <- proposing(
  proposal.probs = c(birth_death = 1, swap = 0, change = 0, birth = 0.5)
)
expect_identical(stated, proposing())
expect_false(identical(moved, stated))
rm(moved, stated, proposing)

# fits whose gp leaves pass the cap are reported once a call: in how many of its
# fits, and the share over those. Under warn = 2 each fit's own warning comes
# through, which gives what the one has to add up to
source(
  system.file("common", "captureWarnings.R", package = "dbarts"),
  local = TRUE
)
overCap <- function() {
  captureWarnings(dbarts::xbart(
    x,
    y,
    n.samples = 6L,
    n.burn = c(5L, 3L),
    n.reps = 1L,
    n.test = 2,
    n.trees = c(2L, 5L),
    k = c(1, 3),
    leaf.prior = gp(1L, max.leaf.size = 30L),
    seed = 5L,
    n.threads = 1L
  ))
}
oldWarn <- options(warn = 2)
each <- overCap()
options(oldWarn)
# some of the 8 fits and not all
expect_true(length(each) > 1L && length(each) < 8L)
added <- Reduce(`+`, lapply(each, `[[`, "tally"))
merged <- overCap()
expect_equal(length(merged), 1L)
expect_inherits(merged[[1L]], "dbartsGPFallbackWarning")
expect_identical(merged[[1L]]$tally, added)
expect_true(startsWith(
  conditionMessage(merged[[1L]]),
  sprintf(
    paste(
      "In %d of 8 fits more than a quarter of the Gaussian-process leaf",
      "evaluations fell back to a constant leaf (%.1f%% over those fits)"
    ),
    length(each),
    100 * added[["fallbacks"]] / added[["evaluations"]]
  )
))
# one fit of several, and a call of one fit, which says what a fit does
gpWords <- function(fits) {
  tally <- c(evaluations = 200, fallbacks = 80)
  conditionMessage(captureWarnings(
    dbarts:::warnOnGPFallback(structure(list(), gp.fallback = tally), fits)
  )[[1L]])
}
one <- gpWords(c(1L, 8L))
expect_true(grepl("In 1 of 8 fits ", one, fixed = TRUE))
expect_true(grepl("(40.0% over that fit)", one, fixed = TRUE))
expect_true(grepl("so much of that fit is not", one, fixed = TRUE))
expect_true(startsWith(
  gpWords(c(1L, 1L)),
  "40.0% of Gaussian-process leaf evaluations fell back"
))
expect_true(grepl("so much of this fit is not", gpWords(c(1L, 1L))))
rm(captureWarnings, overCap, oldWarn, each, added, merged, gpWords, one)

rm(p, n.trees, k, y, x)

rm(testData)

source(system.file("common", "probitData.R", package = "dbarts"), local = TRUE)

# test that runs with binary data
x <- testData$X
z <- testData$Z

n.reps <- 3L
power <- c(1.5, 2)

xval <- dbarts::xbart(
  x,
  z,
  n.samples = 6L,
  n.burn = c(5L, 3L),
  method = "k-fold",
  n.test = 5,
  n.reps = n.reps,
  power = power,
  n.threads = 2L
)

expect_inherits(xval, "matrix")
expect_equal(dim(xval), c(n.reps, length(power)))
expect_true(!anyNA(xval))
expect_equal(
  dimnames(xval),
  list(
    rep = NULL,
    power = as.character(power)
  )
)

rm(xval)

# an absent k is ONE cell at the front door's own default for the response
# type, so a default xbart call scores the model a default bart call fits:
# fixed 2 for a continuous response, chi(1.5, 2) for a binary one (dec ruling
# 6, superseding dec-B12's fixed-2 binary default). The modeled cell is
# labeled by the constructor call that rebuilds it, and its draws move,
# since k is drawn every sweep inside it
binaryCV <- function(...) {
  dbarts::xbart(
    x,
    z,
    n.samples = 5L,
    n.burn = c(3L, 2L),
    method = "k-fold",
    n.test = 5,
    n.reps = 1L,
    n.threads = 1L,
    seed = 41L,
    drop = FALSE,
    ...
  )
}
binaryDefault <- binaryCV()
expect_identical(dimnames(binaryDefault)[["k"]], "chi(1.5, 2)")
# the same run naming the hyperprior, forwarded through the helper's '...'
binaryNamed <- binaryCV(k = chi(1.5, 2))
expect_identical(binaryDefault, binaryNamed)
# and it is a different cell from the fixed 2 that used to be the default
expect_true(all(binaryDefault != binaryCV(k = 2)))
expect_identical(dimnames(binaryCV(k = 2))[["k"]], "2")
# a continuous response keeps the fixed default, named or not
expect_identical(dimnames(binaryCV(family = "gaussian"))[["k"]], "2")
expect_identical(
  binaryCV(family = "gaussian"),
  binaryCV(family = "gaussian", k = 2)
)
rm(binaryCV, binaryDefault, binaryNamed)

# family routes through to the folds: logistic and forced-gaussian fit 0/1
# responses, binary families reject continuous ones
xval.logistic <- dbarts::xbart(
  x,
  z,
  n.samples = 6L,
  n.burn = c(5L, 3L),
  method = "k-fold",
  n.test = 5,
  n.reps = n.reps,
  n.threads = 1L,
  family = "logistic"
)
expect_equal(dim(xval.logistic), NULL)
expect_true(!anyNA(xval.logistic))

xval.gaussian <- dbarts::xbart(
  x,
  z,
  n.samples = 6L,
  n.burn = c(5L, 3L),
  method = "k-fold",
  n.test = 5,
  n.reps = n.reps,
  n.threads = 1L,
  family = "gaussian"
)
expect_true(!anyNA(xval.gaussian))

expect_error(
  dbarts::xbart(
    x,
    rnorm(nrow(x)),
    n.reps = 1L,
    n.threads = 1L,
    family = "probit"
  ),
  pattern = "requires a response coded 0/1"
)

rm(xval.logistic, xval.gaussian, power, n.reps, z, x)

rm(testData)
