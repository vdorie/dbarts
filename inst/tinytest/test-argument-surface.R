# Maintained contracts on bart's argument surface live here: the
# family-gating contract, the shared-default-text contract, the
# dbartsControl-formal-parity contract, the bart-to-bart concept-map
# contract, and the per-forest reconstruction-identity contract.

# The family-gating contract. One diagnosis test per gated argument: the
# classed warning fires under a family that ignores the argument and not
# under one that uses it; plus monotonicity assertions that already-loud
# refusals keep their severity and message.

source(
  system.file("common", "captureWarnings.R", package = "dbarts"),
  local = TRUE
)

set.seed(101)
n <- 40L
x <- matrix(rnorm(n * 2L), n, dimnames = list(NULL, c("a", "b")))
quick <- list(
  n.trees = 3L,
  n.samples = 5L,
  n.burn = 2L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)

y.gaussian <- rnorm(n)
y.binary <- rbinom(n, 1L, 0.5)
y.multi <- factor(sample(letters[1:3], n, replace = TRUE))
y.ordinal <- factor(sample(1:3, n, replace = TRUE), ordered = TRUE)
y.count <- rpois(n, 4)
y.aft <- cbind(abs(rnorm(n)) + 0.1, rep(1L, n))

fit2 <- function(y, ...) {
  do.call(dbarts::bart, c(list(x, y), quick, list(...)))
}

# one inventory row x one representative family/site each, class asserted
warnings.multiSigest <- captureWarnings(
  fit2(y.multi, family = "multinomial", sigest = 5)
)
expect_equal(length(warnings.multiSigest), 1L)
expect_match(conditionMessage(warnings.multiSigest[[1L]]), "sigest")

# 'resid.prior' rides '...' for the transition release, so the retirement's
# own once-per-session warning stands beside the gating one
warnings.ordinalResidPrior <- captureWarnings(
  fit2(
    y.ordinal,
    family = "ordinal",
    resid.prior = dbarts::dbartsPriors$chisq()
  )
)
gated.ordinalResidPrior <- Filter(
  function(w) grepl("has no use for", conditionMessage(w), fixed = TRUE),
  warnings.ordinalResidPrior
)
expect_equal(length(gated.ordinalResidPrior), 1L)
expect_match(
  conditionMessage(gated.ordinalResidPrior[[1L]]),
  "resid.prior"
)

# 'sigquant' rides '...' for the transition release, so the retirement's own
# once-per-session warning stands beside the gating one; the gated names are
# still read off what the CALLER wrote
source(
  system.file("common", "countWarnings.R", package = "dbarts"),
  local = TRUE
)
warnings.nbinomSigquant <- captureWarnings(
  fit2(y.count, family = "nbinom", sigquant = 0.8)
)
gated.nbinomSigquant <- Filter(
  function(w) grepl("has no use for", conditionMessage(w), fixed = TRUE),
  warnings.nbinomSigquant
)
expect_equal(length(gated.nbinomSigquant), 1L)
expect_match(conditionMessage(gated.nbinomSigquant[[1L]]), "sigquant")

# counter-tests: live families stay silent
expect_silent(fit2(y.gaussian, family = "gaussian", sigest = 5))
expect_silent(fit2(y.aft, family = "aft", sigest = 5))

# the suppliedness bit: a defaulted (unsupplied) argument never gates
expect_silent(fit2(y.binary, family = "probit"))

# a written NULL is no sigest, and "auto" is its documented synonym: neither
# is gated, where a number is
expect_silent(fit2(y.binary, family = "probit", sigest = NULL))
expect_silent(fit2(y.binary, family = "probit", sigest = "auto"))
expect_equal(
  countWarnings(
    fit2(y.binary, family = "probit", sigest = NULL, sigdf = 5),
    pattern = "has no use for 'sigdf'"
  ),
  1L
)

# two gated names supplied together still emit exactly one warning
expect_equal(
  countWarnings(
    fit2(y.binary, family = "probit", sigest = 5, sigdf = 5),
    pattern = "has no use for"
  ),
  1L
)

# samplerOnly = TRUE still warns (the standard-site reordering)
warnings.samplerOnly <- captureWarnings(
  fit2(y.binary, family = "probit", sigest = 5, samplerOnly = TRUE)
)
expect_equal(length(warnings.samplerOnly), 1L)
expect_match(
  conditionMessage(warnings.samplerOnly[[1L]]),
  "family = \"probit\" has no use for 'sigest'"
)

# hurdle.lognormal: sigest is live on the positive half, so the rule's own
# scoping ("an argument whose only effect is on a family this fit is not")
# makes a diagnosis against the zero half's forced "probit" a FALSE
# one; bart2Hurdle strips it from that component call rather than let it
# leak. No warning at all - not even the zero component's.
y.hurdle <- c(rep(0, n / 2L), abs(rnorm(n / 2L)) + 0.1)
expect_equal(
  countWarnings(
    fit2(y.hurdle, family = "hurdle.lognormal", sigest = 5),
    pattern = "has no use for"
  ),
  0L
)

# the inventory is down to the four gaussian-scale names, every one of them
# live on hurdle.lognormal's positive half, so no family-gated warning can
# reach a hurdle fit at all - including from a family-only setting that
# rides the family object rather than this signature
expect_equal(
  countWarnings(
    fit2(
      y.hurdle,
      family = "hurdle.lognormal",
      resid.prior = dbarts::dbartsPriors$chisq()
    ),
    pattern = "has no use for"
  ),
  0L
)

# bartBT() never calls the helper - silence is preserved by construction
expect_silent(dbarts::bartBT(
  x,
  y.binary,
  sigest = 5,
  ntree = 3L,
  ndpost = 5L,
  nskip = 2L,
  verbose = FALSE
))

# monotonicity: an already-loud refusal keeps its severity and message
expect_error(
  fit2(y.multi, family = "multinomial", weights = rep(0.5, n)),
  pattern = "multinomial weights are observation counts and must be non-negative whole numbers",
  fixed = TRUE
)

# samplerOnly: unblocked for ordinal/nbinom now that pointer adoption makes
# the returned sampler load-bearing - it is the SAME correctly-configured,
# unrun sampler dbarts(family = ...) builds directly, not a refusal
samplerOrdinal <- fit2(y.ordinal, family = "ordinal", samplerOnly = TRUE)
expect_inherits(samplerOrdinal, "dbartsSampler")
expect_equal(samplerOrdinal$model@family, "ordinal")
rOrdinal <- samplerOrdinal$run()
expect_equal(dim(rOrdinal$train), c(n, quick$n.samples))

samplerNbinom <- fit2(y.count, family = "nbinom", samplerOnly = TRUE)
expect_inherits(samplerNbinom, "dbartsSampler")
expect_equal(samplerNbinom$model@family, "nbinom")
rNbinom <- samplerNbinom$run()
expect_equal(dim(rNbinom$train), c(n, quick$n.samples))

# samplerOnly: unblocked for multinomial too - direct construction means
# the returned sampler IS the K-forest engine bart would have run, not a
# discarded host
samplerMultinomial <- fit2(y.multi, family = "multinomial", samplerOnly = TRUE)
expect_inherits(samplerMultinomial, "dbartsSampler")
expect_equal(samplerMultinomial$model@family, "multinomial")
rMultinomial <- samplerMultinomial$run()
expect_equal(dim(rMultinomial$train), c(n, 3L, quick$n.samples))

# The shared-default-text contract. For every name shared by bart and
# dbarts, the deparsed default expressions agree, except the table below.
# leaf.prior is a bart formal too, so the loop walks it; it stays excepted
# because bart's NULL means "build from the shorthands" while dbarts's own
# default is the bare constructor. power, base and split.probs are formals of
# both with one default each, so the loop compares them. 'resid.prior' is no
# longer a bart formal at all - the residual prior rides the family object -
# so it never reaches this comparison, nor does dbarts's retired tree.prior.
tbExceptions <- data.frame(
  name = c(
    "verbose",
    "n.samples",
    "family",
    "leaf.prior"
  ),
  reason = c(
    "fitters announce, constructors do not",
    "different roles; semantics differ (d2)",
    "multinomial is a bart-only composition",
    "bart's NULL means \"build from the shorthands\""
  ),
  stringsAsFactors = FALSE
)
expect_false("resid.prior" %in% names(formals(dbarts::bart)))
# and it has left the other three doors too: the prior has one home
expect_false("resid.prior" %in% names(formals(dbarts::dbarts)))
expect_false("resid.prior" %in% names(formals(dbarts::dbartsSpec)))
expect_false("resid.prior" %in% names(formals(dbarts::xbart)))
bart2Formals <- formals(dbarts::bart)
dbartsFormals <- formals(dbarts::dbarts)
# bart's three pass a resolved value to dbarts, whose NULL means not stated
sharedFormalNames <- setdiff(
  intersect(names(bart2Formals), names(dbartsFormals)),
  c(tbExceptions$name, "n.trees", "n.cuts", "useQuantiles")
)
diverged <- Filter(
  function(nm) {
    !identical(deparse(bart2Formals[[nm]]), deparse(dbartsFormals[[nm]]))
  },
  sharedFormalNames
)
expect_equal(diverged, character(0))

# the tree prior's three plain arguments stand on every door with one default
# each, xbart's power and base being its grid axes; tree.prior stands only on
# the two doors that shipped it, trailing and NULL
for (door in list(dbarts::bart, dbarts::dbarts, dbarts::dbartsSpec)) {
  expect_identical(
    as.list(formals(door)[c("power", "base", "split.probs")]),
    alist(power = 2, base = 0.95, split.probs = NULL)
  )
}
expect_identical(
  as.list(formals(dbarts::xbart)[c("power", "base", "split.probs")]),
  alist(power = 2, base = 0.95, split.probs = NULL)
)
expect_false("tree.prior" %in% names(formals(dbarts::bart)))
expect_false("tree.prior" %in% names(formals(dbarts::xbart)))
expect_null(formals(dbarts::dbarts)$tree.prior)
expect_null(formals(dbarts::dbartsSpec)$tree.prior)
expect_true("tree.prior" %in% names(formals(dbarts::dbarts)))
expect_true("tree.prior" %in% names(formals(dbarts::dbartsSpec)))

# match.arg error messages for bad tokens: bart resolves factors in its own
# frame before forwarding, so a bad token errors here, naming the choices,
# same as R's own match.arg does for any other formal
expect_error(fit2(y.gaussian, factors = "bogus"), pattern = "should be one of")

# Interaction with family gating: the suppliedNames snapshot (argNames,
# R/bart.R) precedes the resolve-and-forward step, so making
# 'factors' unconditionally forwarded does not make it look "supplied" to
# family gating - a defaulted factors call under a gating family stays silent
expect_silent(fit2(y.multi, family = "multinomial"))
expect_silent(fit2(y.count, family = "nbinom"))

# defaulted-vs-explicit equivalence: the resolved default is exactly what
# dbarts() already applied, so forwarding it explicitly changes no draw
sameDraws <- function(a, b) {
  identical(a$yhat.train, b$yhat.train) && identical(a$sigma, b$sigma)
}
defaultedProbs <- fit2(y.gaussian, seed = 77L)
explicitProbs <- fit2(
  y.gaussian,
  control = dbarts::dbartsControl(
    proposal.probs = c(
      birth_death = 0.6,
      swap = 0,
      change = 0.4,
      perturb = 0,
      rule_gibbs = 0,
      birth = 0.5
    )
  ),
  seed = 77L
)
expect_true(sameDraws(defaultedProbs, explicitProbs))

dfFactor <- data.frame(
  x1 = rnorm(n),
  x2 = factor(sample(letters[1:3], n, replace = TRUE))
)
defaultedFactors <- do.call(
  dbarts::bart,
  c(list(y.gaussian ~ ., dfFactor), quick, list(seed = 77L))
)
explicitFactors <- do.call(
  dbarts::bart,
  c(
    list(y.gaussian ~ ., dfFactor),
    quick,
    list(factors = "categorical", seed = 77L)
  )
)
expect_true(sameDraws(defaultedFactors, explicitFactors))

defaultedNaAction <- fit2(y.gaussian, seed = 77L)
explicitNaAction <- fit2(
  y.gaussian,
  na.action = dbarts::na.keepPredictors,
  seed = 77L
)
expect_true(sameDraws(defaultedNaAction, explicitNaAction))

# the mixture rides the control now - a defaulted bart call still composes
# with monotone
expect_silent(fit2(y.gaussian, monotone = c(a = "increasing")))

# the callback's channels and control are the last two NAMED formals, after
# callback and its count; the trailing '...' exists for the transition release
# alone, to carry a retired spelling to a message naming its successor
# rather than to R's own "unused argument".

lastTwoNamed <- function(fn) {
  fnFormals <- setdiff(names(formals(fn)), "...")
  fnFormals[length(fnFormals) - c(1L, 0L)]
}
expect_equal(
  lastTwoNamed(dbarts::bart),
  c("callback.channels", "control")
)
expect_identical(
  names(formals(dbarts::bart))[length(formals(dbarts::bart))],
  "..."
)

# storage/updateState reach the control with explicit, non-default values
explicitControl <- fit2(
  y.gaussian,
  storage = "single",
  updateState = FALSE,
  samplerOnly = TRUE
)
expect_equal(explicitControl$control@storage, "single")
expect_equal(explicitControl$control@updateState, FALSE)
defaultControl <- fit2(y.gaussian, samplerOnly = TRUE)
expect_equal(defaultControl$control@storage, "double")
expect_equal(defaultControl$control@updateState, TRUE)

# no dots channel: bart has no '...' formal at all, so an unknown
# name is R's own "unused argument" wall, unsuggested - the same wall
# dbarts()/dbartsSpec()/xbart() already stood behind
expect_error(fit2(y.gaussian, n.tres = 5), pattern = "unused argument")
expect_error(fit2(y.gaussian, zzzznotarg = 5), pattern = "unused argument")

# rngSeed: a retired spelling with a registry entry, so it reaches a message
# naming its successor and its value is used (test-front-door.R pins the
# warning and the value); an unregistered name is still refused
expect_error(
  fit2(y.gaussian, zzzzretired = 99L, samplerOnly = TRUE),
  pattern = "unused argument"
)

# partial matching still works for a real formal
partialFit <- do.call(
  dbarts::bart,
  c(
    list(x, y.gaussian, n.sampl = 5L, samplerOnly = TRUE),
    quick[setdiff(names(quick), "n.samples")]
  )
)
expect_equal(partialFit$control@n.samples, 5L)

# The dbartsControl-formal-parity contract: every dbartsControl formal is a
# bart formal, spelled identically - an explicit list of the 16 slots as of
# 1.0-0, a freeze-time snapshot rather than a ratchet: a dbartsControl
# formal added after 1.0-0 does not silently enlarge what this test checks.
controlFormals1_0_0 <- c(
  "verbose",
  "keepTrainingFits",
  "useQuantiles",
  "keepTrees",
  "storage",
  "n.samples",
  "n.cuts",
  "n.burn",
  "n.trees",
  "n.chains",
  "n.threads",
  "n.thin",
  "printEvery",
  "printCutoffs",
  "seed",
  "updateState"
)
# formals added after the 1.0-0 freeze. They carry the same parity contract -
# every one is a bart formal, spelled identically - but stay off the frozen
# list, which is what keeps that list a snapshot rather than a ratchet.
# treeShift and the four engine limits below are this list's documented
# exceptions to the parity contract itself (see below); keepFits and
# keepForestFits follow the rule.
controlFormalsAdded <- c(
  "treeShift",
  "rescaleTrees",
  "keepFits",
  "keepForestFits",
  "categoricalExhaustiveCap",
  "testFitParallelCutoff",
  "predictParallelCutoff",
  "sparseDensityThreshold",
  "proposal.probs",
  "n.perturb.cuts",
  "freshLatentsAfterChange"
)
# '...' is the transition release's retired-spelling channel on this entry
# point, not a control field
expect_equal(
  sort(setdiff(names(formals(dbarts::dbartsControl)), "...")),
  sort(c(controlFormals1_0_0, controlFormalsAdded))
)
expect_true(setequal(
  intersect(controlFormals1_0_0, names(formals(dbarts::bart))),
  controlFormals1_0_0
))
# treeShift is a control field with no flat spelling on the fitting
# functions and none on the tree priors, so its default, "auto", is the one
# place the automatic step is decided. It is the one item of
# controlFormalsAdded absent from bart's own formals; keepFits and
# keepForestFits follow the general parity rule instead - present on both,
# spelled identically.
expect_false("treeShift" %in% names(formals(dbarts::bart)))
expect_false("levelGibbs" %in% names(formals(dbarts::bart)))
expect_true("keepFits" %in% names(formals(dbarts::bart)))
expect_true("keepForestFits" %in% names(formals(dbarts::bart)))
# the engine limits and the perturb window are control-only for the same
# reason: they are tuning and representation limits of the sampler, not
# modeling arguments of a fit, and they are reached through
# dbarts(control = ) rather than mirrored onto every fitting function
for (limit in c(
  "rescaleTrees",
  "categoricalExhaustiveCap",
  "testFitParallelCutoff",
  "predictParallelCutoff",
  "sparseDensityThreshold",
  "n.perturb.cuts"
)) {
  expect_false(limit %in% names(formals(dbarts::bart)))
  expect_true(limit %in% names(formals(dbarts::dbartsControl)))
}
rm(limit)
# freshLatentsAfterChange governs a sampler changed between sweeps, which no
# fitting function does, so it too is the control's alone
expect_false("freshLatentsAfterChange" %in% names(formals(dbarts::bart)))
expect_identical(
  eval(formals(dbarts::dbartsControl)[["treeShift"]]),
  c("auto", "always", "never")
)
expect_false("levelGibbs" %in% names(formals(dbarts::dbartsControl)))

# The variance quartet collapses to a dedicated varianceForest() constructor;
# variance = keeps its shorthand (NULL/FALSE/TRUE/formula/character/index)
# and additionally accepts a varianceForest object. The flat
# n.trees.variance/power.variance/base.variance formals are gone from
# bart/dbarts/dbartsSpec; the base-vs-HEAD byte-identity gate for the
# removed flat spelling rides an out-of-tree A/B probe (a second installed
# build is needed to exercise a formal this build no longer has), recorded
# in the landing notes. What lives here runs entirely against HEAD.

varN <- 40L
varX <- matrix(
  rnorm(varN * 2L),
  varN,
  dimnames = list(NULL, c("x1", "x2"))
)
varY <- rnorm(varN)
varControl <- dbarts::dbartsControl(
  n.chains = 1L,
  n.samples = 5L,
  n.burn = 2L,
  n.threads = 1L,
  verbose = FALSE,
  updateState = FALSE
)
varianceAttr <- function(variance, factors = "categorical") {
  dbarts::dbarts(
    varX,
    varY,
    control = varControl,
    variance = variance,
    factors = factors,
    n.trees = 3L
  )$model@variance
}

# round-trip identity (one argument, two accepted types): a varianceForest
# with no knobs declared resolves BYTE-IDENTICALLY to the shorthand it wraps,
# both when it reads every column and when it is restricted
expect_identical(
  varianceAttr(TRUE),
  varianceAttr(dbarts::dbartsForests$varianceForest())
)
expect_identical(
  varianceAttr(~x1),
  varianceAttr(dbarts::dbartsForests$varianceForest(vars = ~x1))
)

# a declared n.trees/base/power on the object is honored and distinguishes it
# from the plain shorthand's own defaults
objectAttr <- varianceAttr(
  dbarts::dbartsForests$varianceForest(
    vars = ~x1,
    n.trees = 20L,
    base = 0.9,
    power = 1.5
  )
)
expect_equal(objectAttr@n.trees, 20L)
expect_equal(objectAttr@base, 0.9)
expect_equal(objectAttr@power, 1.5)
expect_false(identical(objectAttr, varianceAttr(~x1)))

# factor-term expansion through vars = ~z under factors = "indicators" (the
# selector requirement - vars resolves through the SAME resolveVarianceColumns
# the shorthand uses, so a factor term expands identically through either route)
dfFactorVar <- data.frame(
  x1 = rnorm(varN),
  z = factor(sample(letters[1:3], varN, replace = TRUE))
)
attrShorthandZ <- dbarts::dbarts(
  y ~ x1 + z,
  data.frame(y = varY, dfFactorVar),
  control = varControl,
  variance = ~z,
  factors = "indicators",
  n.trees = 3L
)$model@variance
attrObjectZ <- dbarts::dbarts(
  y ~ x1 + z,
  data.frame(y = varY, dfFactorVar),
  control = varControl,
  variance = varianceForest(vars = ~z),
  factors = "indicators",
  n.trees = 3L
)$model@variance
expect_identical(attrShorthandZ, attrObjectZ)
expect_equal(attrShorthandZ@columns, 2:4) # z's 3 indicator columns

# variance = NULL/FALSE still declare no variance forest (the object's own
# NULL vars means "every column", the opposite of variance = NULL's meaning,
# by construction - only reachable through the object)
expect_null(varianceAttr(NULL))
expect_null(varianceAttr(FALSE))

# collision rule: the three removed formal spellings are now simply
# unused arguments - R's own wall, with no dots channel to name them through
expect_error(
  fit2(y.gaussian, n.trees.variance = 10L),
  pattern = "unused argument"
)
expect_error(
  fit2(y.gaussian, power.variance = 1),
  pattern = "unused argument"
)
expect_error(
  fit2(y.gaussian, base.variance = 1),
  pattern = "unused argument"
)
# dbarts()/dbartsSpec() have no dots at all, so R's own unused-argument
# refusal fires instead
expect_error(
  dbarts::dbarts(
    varX,
    varY,
    control = varControl,
    n.trees.variance = 10L,
    n.trees = 3L
  ),
  pattern = "unused argument"
)

# print/format smoke
printed <- capture.output(print(dbarts::dbartsForests$varianceForest(
  n.trees = 20L
)))
expect_true(any(grepl("variance forest", printed)))
expect_true(any(grepl("n.trees\\s*= 20", printed)))
expect_true(any(grepl("proposal.probs\\s*= <control's>", printed)))
expect_true(any(grepl("<all columns>", printed, fixed = TRUE)))
formatted <- format(
  dbarts::dbartsForests$varianceForest(
    vars = ~x1,
    n.trees = 20L,
    base = 0.9,
    power = 1.5
  )
)
expect_true(is.character(formatted))
expect_true(any(grepl("base\\s*= 0.9", formatted)))

# leaf.prior is a bart formal (NULL). A supplied object forwards unevaluated
# - exactly as k already does - and a shorthand that would otherwise build the
# same prior is a collision, refused by name; no object leaves the flat
# shorthand build untouched. The residual prior rides the family object, and
# its retired flat spelling is carried on '...'.

# reachability: leaf.prior = linear() and a fixed residual prior were
# unreachable from bart before (no route existed to hand dbarts() a prior
# OBJECT). samplerOnly = TRUE returns bart's sampler before any tree
# initialization, so it is a fair byte-identity comparison against a fresh
# dbarts() sampler built with the same object and control at the same seed -
# real closure evidence, not merely "it does not error".
reachSeed <- 909L
dfLeaf <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
yLeaf <- rnorm(n)

samplerViaBart2Linear <- dbarts::bart(
  yLeaf ~ x1 + x2 + x3,
  dfLeaf,
  leaf.prior = dbarts::dbartsPriors$linear("x2"),
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 0L,
  n.chains = 1L,
  n.threads = 1L,
  seed = reachSeed,
  verbose = FALSE,
  samplerOnly = TRUE
)
samplerViaDbartsLinear <- dbarts::dbarts(
  yLeaf ~ x1 + x2 + x3,
  dfLeaf,
  leaf.prior = dbarts::dbartsPriors$linear("x2"),
  control = dbarts::dbartsControl(
    n.samples = 5L,
    n.burn = 0L,
    n.chains = 1L,
    n.threads = 1L,
    seed = reachSeed,
    verbose = FALSE
  ),
  n.trees = 5L
)
samplesViaBart2Linear <- samplerViaBart2Linear$run()
samplesViaDbartsLinear <- samplerViaDbartsLinear$run()
expect_identical(samplesViaBart2Linear$train, samplesViaDbartsLinear$train)
expect_identical(samplesViaBart2Linear$sigma, samplesViaDbartsLinear$sigma)

samplerViaBart2Fixed <- dbarts::bart(
  x,
  y.gaussian,
  family = gaussian(sigma = fixed(1)),
  n.trees = 3L,
  n.samples = 5L,
  n.burn = 0L,
  n.chains = 1L,
  n.threads = 1L,
  seed = reachSeed,
  verbose = FALSE,
  samplerOnly = TRUE
)
samplerViaDbartsFixed <- dbarts::dbarts(
  x,
  y.gaussian,
  family = gaussian(sigma = fixed(1)),
  control = dbarts::dbartsControl(
    n.samples = 5L,
    n.burn = 0L,
    n.chains = 1L,
    n.threads = 1L,
    seed = reachSeed,
    verbose = FALSE
  ),
  n.trees = 3L
)
samplesViaBart2Fixed <- samplerViaBart2Fixed$run()
samplesViaDbartsFixed <- samplerViaDbartsFixed$run()
expect_identical(samplesViaBart2Fixed$train, samplesViaDbartsFixed$train)
expect_identical(samplesViaBart2Fixed$sigma, samplesViaDbartsFixed$sigma)
# fixed(1) holds the residual VARIANCE at 1, not sigma bit-exactly at 1 (the
# rescale to/from the response's internal [-0.5, 0.5] coding is floating
# point), so the sanity check is a tolerance, not '=='
expect_true(all(abs(samplesViaBart2Fixed$sigma - 1) < 1e-8))

# tree.prior never shipped on bart: refused by name, with the plain spelling
expect_error(
  fit2(y.gaussian, tree.prior = dbarts::dbartsPriors$cgm(power = 3)),
  "'tree.prior' is not an argument of 'bart': write the tree prior as plain arguments, power = 3",
  fixed = TRUE
)
# collision refusals: a prior object plus a shorthand that would build it
# errors naming both
expect_error(
  fit2(y.gaussian, leaf.prior = dbarts::dbartsPriors$normal(), k = 3),
  pattern = "'leaf.prior' cannot be combined with 'k'"
)
expect_error(
  fit2(y.gaussian, resid.prior = dbarts::dbartsPriors$fixed(1), sigdf = 5),
  pattern = "'resid.prior' cannot be combined with 'sigdf'"
)
# sigest collides too, even though it is not built into resid.prior by
# buildSamplerPriors (it rides dbarts()'s separate 'sigma')
expect_error(
  fit2(y.gaussian, resid.prior = dbarts::dbartsPriors$fixed(1), sigest = 2),
  pattern = "'resid.prior' cannot be combined with 'sigest'"
)

# family gating: resid.prior joins the sigest/sigdf/sigquant trio - inert
# (silently overwritten with fixed(1), R/spec.R) under a fixed-unit-scale
# family, now diagnosed instead of silent
warnings.residPrior <- Filter(
  function(w) grepl("has no use for", conditionMessage(w), fixed = TRUE),
  captureWarnings(
    fit2(
      y.binary,
      family = "probit",
      resid.prior = dbarts::dbartsPriors$fixed(2)
    )
  )
)
expect_equal(length(warnings.residPrior), 1L)
expect_match(conditionMessage(warnings.residPrior[[1L]]), "resid.prior")
expect_equal(
  countWarnings(
    fit2(
      y.binary,
      family = "probit",
      resid.prior = dbarts::dbartsPriors$fixed(2)
    ),
    pattern = "has no use for"
  ),
  1L
)

# abbreviations: 't=' is 'test' alone, the one formal it abbreviates; 'n.'
# matches several, and R's own ambiguous partial-match error fires, not a
# package one
expect_error(
  dbarts::bart(
    x,
    y.gaussian,
    t = 3L,
    n.samples = 5L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  pattern = "number of columns in 'test'"
)
expect_error(
  dbarts::bart(
    x,
    y.gaussian,
    n. = 1,
    n.trees = 3L,
    n.samples = 5L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  pattern = "matches multiple formal arguments"
)

# power/leaf.prior are live on BOTH hurdle components, unlike the
# resid.prior/sigest quartet (positive half only): a differing power
# changes both components' draws relative to the default (a cheap liveness
# check, not a value-level assertion). The two fits share a seed, so each
# component's chains part only at the first birth or death whose uniform falls
# between the acceptance probabilities the two priors give it. Over the quick
# settings' 7 sweeps of 3 trees the zero part stays together for about one
# seed in 15; over 52 sweeps, for under one in a billion, so these fits keep
# 50 samples and the check does not hang on the seed or on what else the
# sampler draws.
fitHurdleLonger <- function(...) {
  do.call(
    dbarts::bart,
    c(list(x, y.hurdle), modifyList(quick, list(n.samples = 50L)), list(...))
  )
}
hurdleDefaultTree <- fitHurdleLonger(family = "hurdle.lognormal", seed = 55L)
hurdleOtherTree <- fitHurdleLonger(
  family = "hurdle.lognormal",
  power = 4,
  seed = 55L
)
expect_false(identical(
  hurdleDefaultTree$zero$yhat.train,
  hurdleOtherTree$zero$yhat.train
))
expect_false(identical(
  hurdleDefaultTree$positive$yhat.train,
  hurdleOtherTree$positive$yhat.train
))

# The per-forest reconstruction-identity contract:
# yhat = response.shift + sum_k (basis_k %*% glue_k) * forestFits_k holds to
# < 1e-12 - the tolerance test-bcf-reporting.R's own assertion of this
# identity uses - on a binary basis and a 3-level-factor basis. Not bitwise:
# the engine associates the sum differently from any R-side re-derivation.
# forestFits_k already carries response.scale, so the
# identity needs no further scaling. Built directly off dbarts() plus the
# internal packager, since a formula term is not a route into a
# multi-forest fit.

set.seed(8104)
teN <- 60L
tex <- matrix(runif(teN * 3L), teN, 3L)
tez <- rbinom(teN, 1L, 0.5)
tey <- 2 *
  sin(pi * tex[, 1L]) +
  tex[, 2L] +
  tez * (1 + 2 * tex[, 3L]) +
  rnorm(teN, sd = 0.2)
tezf <- factor(sample(c("lo", "hi"), teN, replace = TRUE))

teControl <- dbarts::dbartsControl(
  n.threads = 1L,
  n.chains = 1L,
  n.samples = 8L,
  n.burn = 2L,
  updateState = FALSE,
  seed = 8104L
)

fitMultiForest <- function(basis) {
  sampler <- dbarts::dbarts(
    tex,
    tey,
    forests = list(forest(), forest(basis = basis)),
    control = teControl,
    n.trees = 10L
  )
  burn <- dbarts:::runWithBurnIn(sampler, sampler$control, FALSE)
  fit <- dbarts:::packageBartResults(
    sampler,
    burn$samples,
    burn$burnInSigma,
    burn$burnInK,
    FALSE
  )
  list(sampler = sampler, fit = fit)
}

reconstructionIdentityError <- function(res) {
  shift <- res$sampler$getLeafPrior(1L)$response.shift
  forestNames <- dimnames(res$fit$forestFits)[[3L]]
  glueForest <- attr(res$fit$glue, "forest")
  err <- 0
  for (s in seq_len(nrow(res$fit$glue))) {
    recon <- rep(shift, ncol(res$fit$yhat.train))
    for (k in seq_along(forestNames)) {
      basis <- dbarts:::storedBasisBlock(res$fit$bases[[k]])
      if (is.null(basis)) {
        basis <- matrix(1, ncol(res$fit$yhat.train), 1L)
      }
      g <- res$fit$glue[s, glueForest == forestNames[k]]
      recon <- recon + as.vector(basis %*% g) * res$fit$forestFits[s, , k]
    }
    err <- max(err, max(abs(recon - res$fit$yhat.train[s, ])))
  }
  err
}

binaryBasisFit <- fitMultiForest(~ factor(tez))
expect_true(reconstructionIdentityError(binaryBasisFit) < 1e-12)

factorBasisFit <- fitMultiForest(~tezf)
expect_true(reconstructionIdentityError(factorBasisFit) < 1e-12)

# xbart takes control = again (dec-B116), beside the flat
# n.cuts/useQuantiles/n.thin/storage formals: a flat one the
# caller named wins over the control's slot of the same name.
xbartKnobs <- c("n.cuts", "useQuantiles", "n.thin", "storage")
expect_true(setequal(
  intersect(xbartKnobs, names(formals(dbarts::xbart))),
  xbartKnobs
))
for (knob in c("n.thin", "storage")) {
  expect_equal(
    deparse(formals(dbarts::xbart)[[knob]]),
    deparse(formals(dbarts::dbartsControl)[[knob]])
  )
}
expect_true("control" %in% names(formals(dbarts::xbart)))
# '...' is the transition release's retired-spelling channel; a name it does
# not carry is refused as unused
expect_identical(
  names(formals(dbarts::xbart))[length(formals(dbarts::xbart))],
  "..."
)
# the sd grid beside k, weights.type, monotone, and no tree.prior
expect_equal(length(formals(dbarts::xbart)), 37L)
# The two-door contract (dec-B83): the legacy door is a strict compatibility
# mode carrying 0.9-34's argument list and nothing else, and every capability
# the branch had briefly appended to it lives at the modern door instead.
legacyOnly <- c(
  "subset",
  "storage",
  "family"
)
expect_false(any(legacyOnly %in% names(formals(dbarts::bartBT))))
expect_true(all(legacyOnly %in% names(formals(dbarts::bart))))
# the named leaf calibration is one of them too, spelled on the leaf prior
# rather than as a formal of either door
expect_false("prior.scale" %in% names(formals(dbarts::bartBT)))
expect_false("prior.scale" %in% names(formals(dbarts::bart)))
# the residual distribution is one of those capabilities, spelled as a
# family rather than as a formal of its own on either door
expect_false("resid.dist" %in% names(formals(dbarts::bart)))
expect_false("resid.dist" %in% names(formals(dbarts::bartBT)))
expect_true("student" %in% eval(formals(dbarts::bart)$family))

# the modern door offers every family token the package fits from one
# sampler, plus the hurdle composition it builds itself
expect_true(all(
  c(
    "logistic",
    "aft",
    "multinomial",
    "ordinal",
    "nbinom",
    "hurdle.lognormal"
  ) %in%
    eval(formals(dbarts::bart)$family)
))
