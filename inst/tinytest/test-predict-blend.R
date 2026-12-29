# The combined arm at new rows on an amplitude-coupled fit: predict(type =
# "ev"/"ppd"/"bart") performs the recombination predict(type = "forest")
# leaves to the caller, from the per-forest replay, the fit's own glue, and
# the bases at those rows. The raw per-forest arm itself is
# test-predict-forest.R; what is pinned here is the BLEND - that it reproduces
# the fit in sample on every family and shape that can carry amplitudes, that
# it moves with the basis it is given, that a forest() term's basis is
# re-derived from newdata, and what it refuses.

set.seed(811)
n <- 60L
p <- 3L
x <- matrix(runif(n * p), n, p)
colnames(x) <- paste0("x", seq_len(p))
z <- rbinom(n, 1L, 0.5)
# forest 1's own basis in the both-bases fixture below
w <- runif(n)
g3 <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
y <- 2 * sin(pi * x[, 1L]) + z * (1 + 2 * x[, 2L]) + rnorm(n, sd = 0.2)
yBin <- rbinom(n, 1L, pnorm(-0.4 + 1.5 * x[, 1L] + 0.8 * z))

nNew <- 25L
xNew <- matrix(runif(nNew * p), nNew, p)
colnames(xNew) <- colnames(x)

n.samples <- 6L

# keepTrees is installed for the SAMPLING run only, after burn-in, as bart()
# installs it: the saved-tree store then holds exactly the recorded draws, in
# order, which is what pairs each draw's forests with its own amplitudes below.
keptControlPredictBlend <- function(n.chains = 1L, ...) {
  dbartsControl(
    n.threads = 1L,
    n.chains = n.chains,
    n.samples = n.samples,
    n.burn = 2L,
    keepTrees = FALSE,
    updateState = FALSE,
    seed = 811L,
    ...
  )
}

fitFromPredictBlend <- function(
  forests,
  response = y,
  family = "auto",
  n.chains = 1L,
  combineChains = TRUE,
  keepTrees = TRUE,
  n.trees = 8L,
  design = x
) {
  # the count is that of the forest with no basis; a model in
  # which every forest has a basis hands over NULL and states its own
  control <- keptControlPredictBlend(n.chains)
  sampler <- dbarts(
    design,
    response,
    forests = forests,
    family = family,
    control = control,
    n.trees = n.trees
  )
  burn <- dbarts:::runWithBurnIn(
    sampler,
    sampler$control,
    keepTrees,
    combineChains
  )
  dbarts:::packageBartResults(
    sampler,
    burn$samples,
    burn$burnInSigma,
    burn$burnInK,
    TRUE
  )
}

# ragged widths (1, 2): forest 1's implicit all-ones column beside a two-level
# basis, the shape that tells reading the glue by its "forest" attribute apart
# from reading it positionally
twoForests <- list(
  dbarts::dbartsForests$forest(),
  dbarts::dbartsForests$forest(basis = ~ factor(z))
)
fit <- fitFromPredictBlend(twoForests)

# --- THE PRIMARY ORACLE. At the TRAINING rows, with the fit's OWN bases, the
# blend is the fit. yhat.train is what the engine's own combiner recorded, so
# this is independent of any R-side recombination. Not bitwise, and the gap is
# accumulation ORDER alone: the engine sums its forests last-first and applies
# the shift as fitScale * f + fitShift, where the blend sums forest 1 first
# into a shift-filled matrix. Measured 1.8e-15 here, three orders under the
# 1e-12 bar the reconstruction identities elsewhere use.
blendAtTraining <- function(fitted, ...) {
  predict(fitted, x, bases = fitted$bases, ...)
}
expect_true(
  max(abs(blendAtTraining(fit, type = "bart") - fit$yhat.train)) < 1e-12
)
# the gaussian fixture is the only one whose shift and scale are both nonzero
# and non-unit, which is what makes it - and not the binary arms - the cell
# that would catch a dropped shift or a doubled response scale
shift <- fit$fit$getLeafPrior(1L)$response.shift
expect_true(abs(shift) > 1e-8)
expect_true(abs(fit$fit$getLeafPrior(1L)$response.scale - 1) > 1e-8)

# the same oracle on every other shape that can carry amplitudes. Under a
# latent family the response transform is the identity, so "ev" is the link
# applied to the recorded latent draws.
probitFit <- fitFromPredictBlend(twoForests, yBin, "probit")
expect_true(
  max(abs(
    blendAtTraining(probitFit, type = "ev") - pnorm(probitFit$yhat.train)
  )) <
    1e-12
)
logisticFit <- fitFromPredictBlend(twoForests, yBin, "logistic")
expect_true(
  max(abs(
    blendAtTraining(logisticFit, type = "ev") - plogis(logisticFit$yhat.train)
  )) <
    1e-12
)
# two chains stored uncombined: glue and the replay pair draw for draw only in
# the combined layout, so the split result is a reshape of that one
chainFit <- fitFromPredictBlend(
  twoForests,
  n.chains = 2L,
  combineChains = FALSE
)
expect_equal(dim(chainFit$yhat.train), c(2L, n.samples, n))
expect_true(
  max(abs(
    blendAtTraining(chainFit, type = "bart", combineChains = FALSE) -
      chainFit$yhat.train
  )) <
    1e-12
)
expect_identical(
  blendAtTraining(chainFit, type = "bart", combineChains = FALSE),
  dbarts:::uncombineChains(blendAtTraining(chainFit, type = "bart"), 2L)
)
# a logical basis, whose levels are FALSE then TRUE
logicalFit <- fitFromPredictBlend(list(
  dbarts::dbartsForests$forest(),
  dbarts::dbartsForests$forest(basis = ~ g3 == "b")
))
# a forest of levels stores the factor, one value for each row
expect_identical(length(logicalFit$bases[[2L]]), n)
expect_identical(levels(logicalFit$bases[[2L]]), c("FALSE", "TRUE"))
expect_true(
  max(abs(blendAtTraining(logicalFit, type = "bart") - logicalFit$yhat.train)) <
    1e-12
)
# forest 1 carrying a basis of its own rather than the implicit column
bothBasesFit <- fitFromPredictBlend(
  list(
    dbarts::dbartsForests$forest(
      basis = ~w,
      n.trees = 8L,
      base = 0.95,
      power = 2
    ),
    dbarts::dbartsForests$forest(basis = ~ factor(z))
  ),
  n.trees = NULL
)
expect_identical(dim(bothBasesFit$bases[[1L]]), c(n, 1L))
expect_true(
  max(abs(
    blendAtTraining(bothBasesFit, type = "bart") - bothBasesFit$yhat.train
  )) <
    1e-12
)

# --- SECONDARY: the manual recombination man/bart.Rd documents as the fallback
# (test-predict-forest.R's own closure, verbatim) is what the blend performs,
# bitwise, on BOTH counterfactual arms. The same loop written twice, so what it
# pins is accumulation order; the oracle above is what pins the arithmetic.
glueForest <- attr(fit$glue, "forest")
predicted <- predict(fit, xNew, type = "forest")
source(
  system.file("common", "recombine.R", package = "dbarts"),
  local = TRUE
)
# an arm is the factor with every row at one of the fit's levels
zeroBasis <- list(NULL, factor(rep(0, nNew), levels = 0:1))
oneBasis <- list(NULL, factor(rep(1, nNew), levels = 0:1))
atZero <- predict(fit, xNew, type = "bart", bases = zeroBasis)
atOne <- predict(fit, xNew, type = "bart", bases = oneBasis)
expect_equal(dim(atZero), c(n.samples, nNew))
expect_identical(atZero, recombine(predicted, zeroBasis, nNew))
expect_identical(atOne, recombine(predicted, oneBasis, nNew))

# the arms differ by exactly forest 2's own total moved from its first
# amplitude to its second - the whole point of a basis, and what an
# implementation that ignored the basis would collapse to zero
amplitudes <- fit$glue[, glueForest == "factor(z)", drop = FALSE]
expect_true(max(abs(atOne - atZero)) > 1e-6)
expect_true(
  max(abs(
    (atOne - atZero) - (amplitudes[, 2L] - amplitudes[, 1L]) * predicted[,, 2L]
  )) <
    1e-12
)

# a bare value positions itself when exactly one forest carries a basis, which
# is how a counterfactual arm is written for a Bayesian causal forest
expect_identical(
  atOne,
  predict(fit, xNew, type = "bart", bases = oneBasis[[2L]])
)

# --- the caller's own offset and weights at the predicted rows ---
# an offset enters eta, before any link, length-1 recycled or one per row
expect_identical(
  predict(fit, xNew, type = "bart", bases = zeroBasis, offset = 0.5),
  atZero + 0.5
)
offsetNew <- runif(nNew)
expect_identical(
  predict(fit, xNew, type = "bart", bases = zeroBasis, offset = offsetNew),
  atZero + rep(offsetNew, each = n.samples)
)
# under a gaussian response "ev" is eta itself, and "ppd" is that eta through
# the unchanged sampleFromPPD, so a shared seed makes the equality exact
expect_identical(predict(fit, xNew, type = "ev", bases = zeroBasis), atZero)
set.seed(7)
drawn <- predict(fit, xNew, type = "ppd", bases = zeroBasis)
set.seed(7)
expect_identical(drawn, dbarts:::sampleFromPPD(atZero, fit, NULL, 1L))
# and the band ci.level opts into is taken over the blended draws
band <- predict(fit, xNew, type = "bart", bases = zeroBasis, ci.level = 0.9)
expect_equal(dim(band), c(nNew, 3L))
expect_identical(colnames(band), c("est", "ci.lower", "ci.upper"))
expect_equal(band[, "est"], apply(atZero, 2L, mean))

# --- the bart forest() term route: the basis is re-derived from newdata, so
# nothing has to be spelled twice, and an explicit 'bases' overrides that ---
set.seed(812)
nFrame <- 80L
frame <- data.frame(
  x1 = runif(nFrame),
  x2 = runif(nFrame),
  z = rbinom(nFrame, 1L, 0.5)
)
frame$y <- 2 * frame$x1 + frame$z * (1 + frame$x2) + rnorm(nFrame, sd = 0.2)
termFit <- bart(
  y ~ x1 + x2 + forest(x1 + x2, basis = ~z),
  data = frame,
  n.trees = 8L,
  n.chains = 1L,
  n.threads = 1L,
  n.burn = 2L,
  n.samples = n.samples,
  keepTrees = TRUE,
  verbose = FALSE
)
# the sugar declares a ONE-column numeric basis, not an indicator pair, so the
# explicit spelling of the same thing is that one column
expect_identical(dim(termFit$bases[[2L]]), c(nFrame, 1L))
newFrame <- frame[1:10, ]
expect_identical(
  predict(termFit, newFrame, type = "bart"),
  predict(termFit, newFrame, type = "bart", bases = matrix(newFrame$z))
)
expect_true(
  max(abs(predict(termFit, frame, type = "bart") - termFit$yhat.train)) < 1e-12
)
# a counterfactual is written into newdata on this route
armed <- newFrame
armed$z <- 1
expect_true(
  max(abs(
    predict(termFit, armed, type = "bart") -
      predict(termFit, newFrame, type = "bart")
  )) >
    1e-6
)
# the variable the basis names is demanded by name, rather than resolved in an
# enclosing scope the way model.frame would resolve it
withoutZ <- newFrame
withoutZ$z <- NULL
expect_error(
  predict(termFit, withoutZ, type = "bart"),
  pattern = "missing variable 'z', required by forest 2"
)

# a factor basis expands to the indicator pair, and the fit's own LEVELS are
# what set the width at the new rows: an all-control arm still gets both
# columns, in the order amplitude j is stated against, rather than the one
# column factor(z) would derive from that newdata alone
factorFit <- bart(
  y ~ x1 + x2 + forest(x1 + x2, basis = ~ factor(z)),
  data = frame,
  n.trees = 8L,
  n.chains = 1L,
  n.threads = 1L,
  n.burn = 2L,
  n.samples = n.samples,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_identical(length(factorFit$bases[[2L]]), nFrame)
expect_identical(levels(factorFit$bases[[2L]]), c("0", "1"))
expect_true(
  max(abs(predict(factorFit, frame, type = "bart") - factorFit$yhat.train)) <
    1e-12
)
allControl <- frame
allControl$z <- 0
expect_identical(
  predict(factorFit, allControl, type = "bart"),
  predict(
    factorFit,
    allControl,
    type = "bart",
    bases = list(NULL, factor(rep(0, nFrame), levels = 0:1))
  )
)

# --- refusals ---
# 'bases' on a fit with nothing to distribute it over, named by count
plainFit <- fitFromPredictBlend(NULL)
expect_error(
  predict(plainFit, xNew, bases = list(NULL)),
  pattern = "this fit has 1 forest"
)
# ill-shaped: the wrong list length, the wrong row count, the wrong width
expect_error(
  predict(fit, xNew, type = "bart", bases = list(NULL, NULL, NULL)),
  pattern = "must be a length-2 list"
)
expect_error(
  predict(fit, xNew, type = "bart", bases = list(NULL, factor(c(0, 1, 0)))),
  pattern = "same length as 'newdata'"
)
expect_error(
  predict(termFit, newFrame, type = "bart", bases = cbind(newFrame$z, 1)),
  pattern = "multiplies one numeric column, and 'bases' gives it 2"
)
# non-finite, which the predict path refuses on its own rather than carrying
# into the blend and reporting infinite or NA fits
expect_error(
  predict(termFit, newFrame, type = "bart", bases = rep(Inf, 10L)),
  pattern = "a 'bases' must be finite"
)
expect_error(
  predict(termFit, newFrame, type = "bart", bases = rep(NA_real_, 10L)),
  pattern = "a 'bases' cannot be NA"
)
# a bare value is unambiguous only at one basis-carrying forest
expect_error(
  predict(bothBasesFit, xNew, type = "bart", bases = rep(1, nNew)),
  pattern = "bare value only when exactly one forest carries a basis"
)
# a basis for a forest that was created without one, whose amplitude has an
# implicit all-ones column of its own
expect_error(
  predict(
    fit,
    xNew,
    type = "bart",
    bases = list(rep(1, nNew), zeroBasis[[2L]])
  ),
  pattern = "'bases' gives forest 1 a basis, and forest 1 was created without"
)
# and nothing at all: the basis's own variable, a vector with a value for
# every fitted row found where the forest was written, has none for the new
# rows
expect_error(
  predict(fit, xNew, type = "bart"),
  pattern = paste0(
    "'newdata' is missing variable 'z', required by forest 2's basis ",
    "(factor(z)); supply it, or give that basis at the new rows with ",
    "'bases ='"
  ),
  fixed = TRUE
)
# and on a fit whose basis arrived as a value there is no code to build from
valueFit <- fitFromPredictBlend(list(
  dbarts::dbartsForests$forest(),
  do.call(dbarts::dbartsForests$forest, list(basis = factor(z)))
))
expect_error(
  predict(valueFit, xNew, type = "bart"),
  pattern = "carries a basis, so its 2 columns at"
)
# 'bases' does not reach the pre-basis arm
expect_error(
  predict(fit, xNew, type = "forest", bases = zeroBasis),
  pattern = "does not apply to type = \"forest\""
)
# the offset and the weights are checked against the predicted rows
expect_error(
  predict(fit, xNew, type = "bart", bases = zeroBasis, offset = rep(0.5, 3L)),
  pattern = "'offset' must have the same number of rows"
)
expect_error(
  predict(fit, xNew, type = "ppd", bases = zeroBasis, weights = rep(1, 3L)),
  pattern = "'weights' must have the same number of rows"
)
# keepTrees gates BOTH amplitude arms, with one text: without the store the
# replay reports the current trees once for every draw, and the pairing the
# blend is defined by does not exist
noTrees <- fitFromPredictBlend(twoForests, keepTrees = FALSE)
expect_false(noTrees$fit$control@keepTrees)
expect_error(
  predict(noTrees, xNew, type = "bart", bases = zeroBasis),
  pattern = "saved trees"
)
expect_error(
  predict(noTrees, xNew, type = "forest"),
  pattern = "saved trees"
)
# a request a refit would not allow is not answered with advice to refit
expect_error(
  predict(noTrees, xNew, type = "forest", ci.level = 0.9),
  pattern = "does not support 'ci.level'"
)

# and on a fit of bart()'s defaults, which keeps no sampler at all
unkept <- bart(
  y ~ x,
  data.frame(x = x[, 1L], y = x[, 2L]),
  n.trees = 3L,
  n.samples = 2L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
expect_error(
  predict(
    unkept,
    data.frame(x = x[1:3, 1L]),
    type = "forest",
    ci.level = 0.9
  ),
  pattern = "does not support 'ci.level'"
)

# --- a single-forest fit's own arms are untouched: no gate, no blend. Without
# the store it still reports the current trees as ONE draw, which is the shape
# the amplitude arms refuse rather than pair against an n.samples glue.
expect_equal(dim(predict(plainFit, xNew, type = "bart")), c(n.samples, nNew))
noTreesPlain <- fitFromPredictBlend(NULL, keepTrees = FALSE)
plainReplay <- predict(noTreesPlain, xNew, type = "bart")
expect_null(dim(plainReplay))
expect_equal(length(plainReplay), nNew)

# ---- surface refusals on an amplitude-coupled fit: 'ci.level' does not
# ---- reach the per-forest arm (that arm reports each forest's own total
# ---- before any basis), and 'forest'/'contribution' do not reach an arm
# ---- that has already recombined every forest into the location it
# ---- reports ----
expect_error(
  predict(fit, xNew, type = "forest", ci.level = 0.9),
  pattern = "does not support 'ci.level'"
)
expect_error(
  predict(fit, xNew, type = "ev", forest = 1L),
  pattern = "does not support 'forest'"
)
expect_error(
  extract(fit, type = "ev", forest = 1L),
  pattern = "does not support 'forest'"
)
expect_error(
  extract(fit, type = "ev", contribution = TRUE),
  pattern = "does not support 'contribution'"
)
# the acceptance half: 'forest' still selects a slice on the one arm it
# belongs to
oneForestSlice <- predict(fit, xNew, type = "forest", forest = 1L)
allForests <- predict(fit, xNew, type = "forest")
expect_equal(oneForestSlice, allForests[,, 1L, drop = FALSE])

# ---- bases with no newdata: the fit rebuilt at the TRAINING rows on the bases
# ---- given, which replace its own there. The oracle is the call at newdata =
# ---- the training data with the same bases, to rounding (measured 4e-15); the
# ---- rebuild reads the stored forestFits, glue and bases and no trees ----
arm1 <- factor(rep(1, n), levels = 0:1)
arm0 <- factor(rep(0, n), levels = 0:1)
sameAsNewdata <- function(fitted, newdata, bases, ..., tolerance = 1e-12) {
  at <- predict(fitted, bases = bases, ...)
  expect_equal(
    at,
    predict(fitted, newdata, bases = bases, ...),
    tolerance = tolerance
  )
  at
}
# a forest of levels, the counterfactual arms, every type and shape
for (type in c("ev", "bart")) {
  for (arm in list(arm1, arm0)) {
    sameAsNewdata(fit, x, arm, type = type)
    sameAsNewdata(fit, x, list(NULL, arm), type = type)
  }
}
set.seed(21)
at <- predict(fit, bases = arm1, type = "ppd")
set.seed(21)
expect_equal(at, predict(fit, x, bases = arm1, type = "ppd"), tolerance = 1e-12)
sameAsNewdata(fit, x, arm1, type = "bart", ci.level = 0.9)
expect_true(
  max(abs(predict(fit, bases = arm1) - predict(fit, bases = arm0))) > 1e-6
)
# the chains split, and a fit of two chains kept uncombined
for (combine in c(TRUE, FALSE)) {
  sameAsNewdata(chainFit, x, arm1, type = "bart", combineChains = combine)
  sameAsNewdata(chainFit, x, arm1, type = "ev", combineChains = combine)
}
expect_equal(
  dim(predict(chainFit, bases = arm1, combineChains = FALSE)),
  c(2L, n.samples, n)
)
expect_equal(
  dimnames(predict(chainFit, bases = arm1, combineChains = FALSE)),
  dimnames(chainFit$yhat.train)
)
# binary fits read the rebuilt latent through their link
sameAsNewdata(probitFit, x, arm1, type = "ev")
sameAsNewdata(probitFit, x, arm1, type = "bart")
sameAsNewdata(logisticFit, x, arm1, type = "ev")
set.seed(22)
at <- predict(probitFit, bases = arm1, type = "ppd")
set.seed(22)
expect_equal(at, predict(probitFit, x, bases = arm1, type = "ppd"))
# a forest of numbers, whose basis is one numeric column, given bare
newZ <- rep(c(0, 1), length.out = nFrame)
for (type in c("ev", "bart")) {
  expect_equal(
    predict(termFit, bases = newZ, type = type),
    predict(termFit, frame, bases = newZ, type = type),
    tolerance = 1e-12
  )
  expect_equal(
    predict(termFit, bases = matrix(newZ), type = type),
    predict(termFit, frame, bases = list(NULL, matrix(newZ)), type = type),
    tolerance = 1e-12
  )
}
# and a fit whose two forests both carry a basis, one of numbers
wNew <- runif(n)
expect_equal(
  predict(bothBasesFit, bases = list(wNew, arm1), type = "bart"),
  predict(bothBasesFit, x, bases = list(wNew, arm1), type = "bart"),
  tolerance = 1e-12
)
# the fit's own bases give its own draws back, bit for bit
expect_identical(
  predict(fit, bases = fit$bases, type = "bart"),
  extract(fit, "bart")
)
expect_identical(
  predict(fit, bases = fit$bases[[2L]], type = "ev"),
  extract(fit, "ev")
)
expect_identical(
  predict(
    chainFit,
    bases = chainFit$bases,
    type = "bart",
    combineChains = FALSE
  ),
  extract(chainFit, "bart", combineChains = FALSE)
)
expect_identical(
  predict(termFit, bases = termFit$bases[[2L]], type = "bart"),
  extract(termFit, "bart")
)
expect_identical(
  predict(bothBasesFit, bases = bothBasesFit$bases, type = "bart"),
  extract(bothBasesFit, "bart")
)
# an offset and bases given together both apply
offsetTraining <- runif(n)
expect_equal(
  predict(fit, bases = arm1, offset = offsetTraining, type = "bart"),
  predict(fit, x, bases = arm1, offset = offsetTraining, type = "bart"),
  tolerance = 1e-12
)
expect_equal(
  predict(fit, bases = arm1, offset = offsetTraining, type = "bart"),
  predict(fit, bases = arm1, type = "bart") +
    rep(offsetTraining, each = n.samples),
  tolerance = 1e-12
)
# the fit's own offset is replaced, not added to
offsetFit <- bart(
  y ~ x1 + x2 + forest(x1 + x2, basis = ~ factor(z)),
  data = frame,
  offset = rep(0.7, nFrame),
  n.trees = 8L,
  n.chains = 1L,
  n.threads = 1L,
  n.burn = 2L,
  n.samples = n.samples,
  keepTrees = TRUE,
  verbose = FALSE
)
armFrame <- factor(rep(1, nFrame), levels = 0:1)
# (a vector offset is the training rows', so at newdata the one given is the
# whole of it, as it is at the training rows)
expect_equal(
  predict(offsetFit, bases = armFrame, offset = 0.2, type = "bart"),
  predict(
    offsetFit,
    frame,
    bases = armFrame,
    offset = 0.2,
    type = "bart"
  ),
  tolerance = 1e-12
)
expect_equal(
  predict(offsetFit, bases = armFrame, offset = 0.2, type = "bart"),
  predict(offsetFit, bases = armFrame, type = "bart") - 0.5,
  tolerance = 1e-12
)
# with weights, which act on the posterior predictive draw
wTraining <- runif(n, 0.5, 2)
set.seed(23)
at <- predict(fit, bases = arm1, weights = wTraining, type = "ppd")
set.seed(23)
expect_equal(
  at,
  predict(fit, x, bases = arm1, weights = wTraining, type = "ppd"),
  tolerance = 1e-12
)
# needing no trees: a fit kept without them rebuilds from the stored channels
expect_identical(
  predict(noTrees, bases = noTrees$bases, type = "bart"),
  extract(noTrees, "bart")
)
armsApart <- predict(noTrees, bases = arm1, type = "bart") -
  predict(noTrees, bases = arm0, type = "bart")
noTreesAmplitudes <- noTrees$glue[, attr(noTrees$glue, "forest") == "factor(z)"]
expect_equal(
  armsApart,
  (noTreesAmplitudes[, 2L] - noTreesAmplitudes[, 1L]) *
    noTrees$forestFits[,, 2L],
  tolerance = 1e-12,
  check.attributes = FALSE
)
# a forest given its basis as a value is handed it by position all the same
expect_identical(
  predict(valueFit, bases = valueFit$bases[[2L]], type = "bart"),
  extract(valueFit, "bart")
)

# --- refusals at the training rows, as at newdata, worded for them ---
# a forest that carries a basis must be given one, since the entry for it is
# not a request to keep the fit's own
expect_error(
  predict(fit, bases = list(NULL, NULL)),
  pattern = "forest \"factor(z)\" carries a basis, so its 2 columns at the training rows are needed",
  fixed = TRUE
)
# and the message names the way to keep the fit's own bases and change the
# others, fit$bases with the entries to change replaced, at the forest's index
nullHint <- function(index, refused, width, label = refused) {
  paste0(
    "forest ",
    label,
    " carries a basis, so its ",
    if (width == 1L) "1 column" else paste(width, "columns"),
    " at the training rows ",
    if (width == 1L) "is" else "are",
    " needed, and NULL does not stand for the fit's own: start ",
    "from them, b <- fit$bases; b[[",
    index,
    "]] <- <the new values of forest ",
    index,
    ">, and give bases = b"
  )
}
expect_identical(
  tryCatch(predict(fit, bases = list(NULL, NULL)), error = conditionMessage),
  nullHint(2L, 2L, 2L, "\"factor(z)\"")
)
# three forests, the second given and the third left NULL, as a caller writes
# list(NULL, z1, NULL): the entry given is the one the idiom replaces
threeForests <- fitFromPredictBlend(
  list(
    dbarts::dbartsForests$forest(),
    dbarts::dbartsForests$forest(basis = ~ factor(z)),
    dbarts::dbartsForests$forest(basis = ~w)
  ),
  keepTrees = FALSE
)
expect_identical(
  tryCatch(
    predict(threeForests, bases = list(NULL, arm1, NULL)),
    error = conditionMessage
  ),
  nullHint(2L, 3L, 1L, "\"w\"")
)
# with several entries given, the idiom names the first of them
fourForests <- fitFromPredictBlend(
  list(
    dbarts::dbartsForests$forest(),
    dbarts::dbartsForests$forest(basis = ~ factor(z)),
    dbarts::dbartsForests$forest(basis = ~w),
    dbarts::dbartsForests$forest(basis = ~ I(w^2))
  ),
  keepTrees = FALSE
)
expect_identical(
  tryCatch(
    predict(fourForests, bases = list(NULL, arm1, runif(n), NULL)),
    error = conditionMessage
  ),
  nullHint(2L, 4L, 1L, "\"I(w^2)\"")
)
# the first entry given names the forest to change, whichever forest is refused
expect_identical(
  tryCatch(
    predict(bothBasesFit, bases = list(runif(n), NULL)),
    error = conditionMessage
  ),
  nullHint(1L, 2L, 2L, "\"factor(z)\"")
)
# at newdata the fit's own bases are not those rows' bases, and the message is
# the one it was
expect_false(grepl(
  "fit$bases",
  tryCatch(predict(fit, x, bases = list(NULL, NULL)), error = conditionMessage),
  fixed = TRUE
))
# the idiom serves: the fit's own bases with the ones to change replaced, which
# are the fit's own bit for bit where none is
b <- threeForests$bases
expect_identical(
  predict(threeForests, bases = b, type = "bart"),
  extract(threeForests, "bart")
)
b[[2L]] <- arm1
b[[3L]] <- threeForests$bases[[3L]]
oneArm <- predict(threeForests, bases = b, type = "bart")
expect_equal(
  oneArm,
  predict(
    threeForests,
    bases = list(NULL, arm1, threeForests$bases[[3L]]),
    type = "bart"
  )
)
expect_true(max(abs(oneArm - extract(threeForests, "bart"))) > 1e-6)
expect_error(
  predict(fit, bases = factor(c(0, 1, 0))),
  pattern = "'bases' must have the same length as the training rows"
)
expect_error(
  predict(fit, bases = list(NULL, arm1[1:5])),
  pattern = "same length as the training rows"
)
expect_error(
  predict(fit, bases = factor(c(NA, rep(1, n - 1L)), levels = 0:1)),
  pattern = "a 'bases' cannot be NA"
)
expect_error(
  predict(fit, bases = factor(rep(2, n), levels = 0:2)),
  pattern = "which it does not have"
)
expect_error(predict(fit, bases = rep(1, n)), pattern = "multiplies a factor")
expect_error(
  predict(termFit, bases = cbind(1, newZ)),
  pattern = "multiplies one numeric column, and 'bases' gives it 2"
)
expect_error(
  predict(fit, bases = list(rep(1, n), arm1)),
  pattern = "'bases' gives forest 1 a basis, and forest 1 was created without"
)
expect_error(
  predict(bothBasesFit, bases = rep(1, n)),
  pattern = "bare value only when exactly one forest carries a basis"
)
expect_error(
  predict(fit, bases = list(NULL, arm1, NULL)),
  pattern = "must be a length-2 list"
)
expect_error(
  predict(fit, bases = arm1, type = "forest"),
  pattern = "does not apply to type = \"forest\""
)
expect_error(
  predict(plainFit, bases = list(NULL)),
  pattern = "this fit has 1 forest"
)
# the per-forest arm reads no weight, at the training rows as at newdata, but
# both check the form of the one given: a value or one per row, whatever the
# value holds, and answer a missing one by na.action
forestOwn <- predict(fit, type = "forest")
forestNew <- predict(fit, x, type = "forest")
for (given in list(-1, c(-1, rep(1, n - 1L)))) {
  expect_identical(
    tryCatch(
      predict(fit, type = "forest", weights = given),
      error = conditionMessage
    ),
    forestOwn
  )
  expect_identical(
    tryCatch(
      predict(fit, x, type = "forest", weights = given),
      error = conditionMessage
    ),
    forestNew
  )
}
for (given in list(NA_real_, c(NA, rep(1, n - 1L)))) {
  here <- tryCatch(
    predict(fit, type = "forest", weights = given),
    error = conditionMessage
  )
  expect_identical(
    here,
    tryCatch(
      predict(fit, x, type = "forest", weights = given),
      error = conditionMessage
    )
  )
  expect_true(startsWith(here, "'weights' has missing values"))
}
expect_error(
  predict(fit, type = "forest", weights = 1:3),
  pattern = paste0("one per training row \\(", n, "\\)")
)
expect_error(
  predict(fit, x, type = "forest", weights = 1:3),
  pattern = "'weights' must have the same number of rows"
)
# a missing weight or offset at the training rows is its row's na.action to
# answer, as at newdata (dec-B482): the per-forest arm and the blend alike, the
# fit's own bases or others, the rows set aside NA or cut
blend.w <- rep(1, n)
blend.w[c(4L, 11L)] <- NA
blend.o <- runif(n)
blend.o[6L] <- NA
for (action in list(na.pass, na.omit, na.exclude)) {
  expect_equal(
    predict(fit, type = "forest", weights = blend.w, na.action = action),
    predict(fit, x, type = "forest", weights = blend.w, na.action = action)
  )
  for (type in c("ev", "bart")) {
    expect_equal(
      predict(fit, type = type, offset = blend.o, na.action = action),
      blendAtTraining(fit, type = type, offset = blend.o, na.action = action),
      tolerance = 1e-12
    )
    expect_equal(
      predict(
        fit,
        type = type,
        offset = blend.o,
        weights = blend.w,
        bases = arm1,
        na.action = action,
        ci.level = 0.9
      ),
      predict(
        fit,
        x,
        type = type,
        offset = blend.o,
        weights = blend.w,
        bases = arm1,
        na.action = action,
        ci.level = 0.9
      ),
      tolerance = 1e-12
    )
  }
}
expect_true(all(is.na(
  predict(fit, type = "forest", weights = blend.w, na.action = na.pass)[,
    c(4L, 11L),
  ]
)))
expect_identical(
  dim(predict(fit, type = "forest", weights = blend.w, na.action = na.omit)),
  c(dim(forestOwn)[1L], n - 2L, dim(forestOwn)[3L])
)
expect_error(
  predict(fit, offset = blend.o, bases = arm1),
  pattern = "'offset' has missing values; use na.action = na.pass to return NA for them, or na.omit to drop them",
  fixed = TRUE
)

# the rows set aside keep the names of the rest: named training rows, the
# per-forest arm and the blend alike, as newdata's are named
design.named <- x
rownames(design.named) <- paste0("r", seq_len(n))
fit.named <- fitFromPredictBlend(twoForests, design = design.named)
for (action in list(na.pass, na.omit, na.exclude)) {
  here <- predict(
    fit.named,
    type = "forest",
    weights = blend.w,
    na.action = action
  )
  there <- predict(
    fit.named,
    design.named,
    type = "forest",
    weights = blend.w,
    na.action = action
  )
  expect_identical(dimnames(here), dimnames(there))
  expect_identical(
    dimnames(here)[[2L]],
    if (identical(action, na.omit)) {
      rownames(design.named)[-c(4L, 11L)]
    } else {
      rownames(design.named)
    }
  )
}

# a matrix of several columns is refused on both paths and for every arm, the
# blend's included; one column is a vector
for (type in c("ev", "forest")) {
  expect_error(
    predict(fit, type = type, weights = matrix(1, n, 2L)),
    pattern = "'weights' must be one number or one per training row",
    fixed = TRUE
  )
  expect_error(
    predict(
      fit,
      x,
      type = type,
      weights = matrix(1, n, 2L),
      bases = if (type == "ev") fit$bases
    ),
    pattern = "'weights' must be one number or one per row of 'newdata'",
    fixed = TRUE
  )
}
expect_identical(
  predict(fit, x, type = "forest", weights = matrix(1, n, 1L)),
  forestNew
)

# a weight is a number or a logical: a factor or a character vector is refused
# naming its class, at newdata's rows and the training rows, for every type
for (type in c("ev", "forest")) {
  for (bad in list(factor(rep(c(1, 0), length.out = n)), rep("1", n))) {
    expect_error(
      predict(fit, type = type, weights = bad),
      pattern = paste0(
        "'weights' must be numeric or logical, not a ",
        class(bad)
      ),
      fixed = TRUE
    )
    expect_error(
      predict(
        fit,
        x,
        type = type,
        weights = bad,
        bases = if (type == "ev") fit$bases
      ),
      pattern = paste0(
        "'weights' must be numeric or logical, not a ",
        class(bad)
      ),
      fixed = TRUE
    )
  }
}
# a fit made with keepFits = FALSE keeps its amplitudes and sampler, so it
# predicts at new rows what the fit that kept its fits predicts, every type
# and its bases replayed or given; at the training rows it names what is
# missing and the fix (dec-B743)
byKeepFits <- function(keep) {
  bart(
    y ~ x1 + x2 + forest(x1 + x2, basis = ~ factor(z)),
    data = frame,
    n.trees = 8L,
    n.chains = 2L,
    n.threads = 1L,
    n.burn = 2L,
    n.samples = n.samples,
    keepFits = keep,
    keepTrees = TRUE,
    seed = 11L,
    verbose = FALSE
  )
}
keptFits <- byKeepFits(TRUE)
droppedFits <- byKeepFits(FALSE)
expect_null(droppedFits[["forestFits"]])
expect_identical(droppedFits$glue, keptFits$glue)
newRows <- frame[c(2L, 5L, 9L), ]
for (type in c("ev", "bart", "forest")) {
  expect_identical(
    predict(droppedFits, newRows, type = type, combineChains = FALSE),
    predict(keptFits, newRows, type = type, combineChains = FALSE),
    info = type
  )
}
set.seed(5L)
droppedPpd <- predict(droppedFits, newRows, type = "ppd")
set.seed(5L)
expect_identical(droppedPpd, predict(keptFits, newRows, type = "ppd"))
expect_identical(
  predict(droppedFits, newRows, bases = armFrame[1:3], ci.level = 0.9),
  predict(keptFits, newRows, bases = armFrame[1:3], ci.level = 0.9)
)
droppedPattern <- paste0(
  "does not have each forest's fits at the training rows, as 'keepFits', ",
  "'keepTrainingFits' or 'keepForestFits' was FALSE.*fit again with all three ",
  "TRUE, or predict at "
)
expect_error(predict(droppedFits, bases = armFrame), pattern = droppedPattern)
expect_error(predict(droppedFits, type = "forest"), pattern = droppedPattern)
expect_error(extract(droppedFits, type = "forest"), pattern = droppedPattern)
droppedTraining <- bart(
  y ~ x1 + x2 + forest(x1 + x2, basis = ~ factor(z)),
  data = frame,
  n.trees = 8L,
  n.chains = 1L,
  n.threads = 1L,
  n.burn = 2L,
  n.samples = n.samples,
  keepTrainingFits = FALSE,
  verbose = FALSE
)
expect_error(
  predict(droppedTraining, bases = armFrame),
  pattern = droppedPattern
)
