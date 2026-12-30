## the A_ prefix forces this file first in the package's alphabetical
## load order, so these S4 class definitions exist before any other
## R/ file references them

methods::setClassUnion("matrixOrNULL", c("matrix", "NULL"))
methods::setClassUnion("numericOrNULL", c("numeric", "NULL"))
methods::setClassUnion("listOrNULL", c("list", "NULL"))
methods::setClassUnion("integerOrNULL", c("integer", "NULL"))
methods::setClassUnion("characterOrNULL", c("character", "NULL"))

methods::setClass("dbartsTreePrior")
methods::setClass(
  "dbartsCGMPrior",
  contains = "dbartsTreePrior",
  slots = list(
    power = "numeric",
    base = "numeric",
    splitProbabilities = "numeric",
    # the raw user specification (possibly named, referencing columns);
    # resolved against the data into splitProbabilities when a sampler is
    # built, and NULL thereafter
    splitProbabilitiesSpec = "ANY"
  ),
  prototype = list(splitProbabilitiesSpec = NULL)
)
methods::setValidity("dbartsCGMPrior", function(object) {
  refusal <- c(
    priorScalarRefusal(
      object@power,
      "power",
      isPositiveNumber,
      "positive number"
    ),
    priorScalarRefusal(
      object@base,
      "base",
      isOpenUnitInterval,
      "number in (0, 1)"
    )
  )
  if (length(refusal) > 0L) {
    return(refusal[1L])
  }
  if (
    length(object@splitProbabilities) > 0L &&
      (any(object@splitProbabilities < 0.0) ||
        abs(sum(object@splitProbabilities) - 1.0) > 1.0e-10)
  ) {
    return("'splitProbabilities' must form a simplex")
  }
  TRUE
})

# DART (Linero 2018): a Dirichlet prior over the split-variable
# probabilities on top of the CGM structure prior; only the bartcore engine
# runs it. rho of NA means the number of predictors; update.delay of NA
# resolves to half the control's burn-in when a sampler is built.
methods::setClass(
  "dbartsDartPrior",
  contains = "dbartsCGMPrior",
  slots = list(
    a = "numeric",
    b = "numeric",
    rho = "numeric",
    alpha = "numeric",
    update.alpha = "logical",
    update.delay = "numeric"
  ),
  prototype = list(
    a = 0.5,
    b = 1.0,
    rho = NA_real_,
    alpha = 1.0,
    update.alpha = TRUE,
    update.delay = NA_real_
  )
)
methods::setValidity("dbartsDartPrior", function(object) {
  # an NA rho or update.delay is the default, which the slot spells NA
  stated <- function(x) length(x) != 1L || !is.na(x) || is.nan(x)
  refusal <- c(
    priorScalarRefusal(
      object@a,
      "a",
      isPositiveFinite,
      "positive finite number"
    ),
    priorScalarRefusal(
      object@b,
      "b",
      isPositiveFinite,
      "positive finite number"
    ),
    if (stated(object@rho)) {
      priorScalarRefusal(
        object@rho,
        "rho",
        isPositiveFinite,
        "positive finite number"
      )
    },
    priorScalarRefusal(
      object@alpha,
      "alpha",
      isPositiveFinite,
      "positive finite number"
    ),
    if (stated(object@update.delay)) {
      priorScalarRefusal(
        object@update.delay,
        "update.delay",
        function(x) x >= 0,
        "non-negative number"
      )
    }
  )
  if (length(refusal) > 0L) {
    return(refusal[1L])
  }
  if (length(object@update.alpha) != 1L || is.na(object@update.alpha)) {
    return("'update.alpha' must be TRUE or FALSE")
  }
  if (
    length(object@splitProbabilities) > 0L ||
      !is.null(object@splitProbabilitiesSpec)
  ) {
    return("a DART prior samples its split probabilities and cannot fix them")
  }
  TRUE
})

# this is a prior over k
methods::setClass("dbartsLeafHyperprior")
# the priors k is drawn under; dbartsFixedHyperprior holds k instead
methods::setClass(
  "dbartsDrawnHyperprior",
  contains = c("dbartsLeafHyperprior", "VIRTUAL"),
  slots = list(degreesOfFreedom = "numeric", scale = "numeric")
)
methods::setClass("dbartsChiHyperprior", contains = "dbartsDrawnHyperprior")
methods::setValidity("dbartsChiHyperprior", function(object) {
  refusal <- c(
    priorScalarRefusal(
      object@degreesOfFreedom,
      "df",
      isPositiveFinite,
      chiDfKind
    ),
    priorScalarRefusal(
      object@scale,
      "scale",
      isPositiveNumber,
      "positive number"
    )
  )
  if (length(refusal) > 0L) refusal[1L] else TRUE
})
# The prior under which the leaf prior's sd is half-t. As a normal()'s sd its
# scale is the sd's; as a model's leaf hyperprior it is k's, (k / scale)^2 being
# F(df, 1), so 'k' takes it at one degree of freedom alone, the half-Cauchy,
# where that is k's own half-Cauchy. halfcauchy() leaves the scale empty where
# none is given, until normal() reads which of the two it is on.
methods::setClass("dbartsHalfTHyperprior", contains = "dbartsDrawnHyperprior")
methods::setValidity("dbartsHalfTHyperprior", function(object) {
  kind <- "positive finite number"
  refusal <- c(
    priorScalarRefusal(object@degreesOfFreedom, "df", isPositiveFinite, kind),
    if (length(object@scale) > 0L) {
      priorScalarRefusal(object@scale, "scale", isPositiveFinite, kind)
    }
  )
  if (length(refusal) > 0L) refusal[1L] else TRUE
})
methods::setClass(
  "dbartsHalfCauchyHyperprior",
  contains = "dbartsHalfTHyperprior",
  prototype = list(degreesOfFreedom = 1)
)
methods::setClass(
  "dbartsFixedHyperprior",
  contains = "dbartsLeafHyperprior",
  slots = list(k = "numeric"),
  prototype = list(k = 2)
)
methods::setValidity("dbartsFixedHyperprior", function(object) {
  if (length(object@k) != 1L || is.na(object@k) || object@k <= 0.0) {
    return("'k' must be positive")
  }
  TRUE
})

# A distribution on the leaf prior's sd itself, sd = scale / chi_df: not a
# distribution on k, so it is deliberately not a dbartsLeafHyperprior and 'k'
# refuses it. scale = 0 is the improper sd^-(df + 1) limit.
methods::setClass(
  "dbartsSdHyperprior",
  slots = list(df = "numeric", scale = "numeric")
)
methods::setValidity("dbartsSdHyperprior", function(object) {
  if (
    length(object@df) != 1L ||
      is.na(object@df) ||
      !is.finite(object@df) ||
      object@df <= 0.0
  ) {
    return("invchi() 'df' must be a single positive finite number")
  }
  if (
    length(object@scale) != 1L ||
      is.na(object@scale) ||
      !is.finite(object@scale) ||
      object@scale < 0.0
  ) {
    return("invchi() 'scale' must be a single non-negative finite number")
  }
  TRUE
})


methods::setClass("dbartsLeafPrior")
# an NA spread states no prior, and it must not write back as the unnamed
# spelling: the refusal's text, or NULL
leafPriorRefusal <- function(prior) {
  isMissing <- function(value) is.numeric(value) && anyNA(value)
  name <- if (isMissing(prior@k)) {
    "k"
  } else if (isMissing(prior@prior.sd)) {
    "sd"
  }
  if (!is.null(name)) {
    paste0(
      "the leaf prior's '",
      name,
      "' is NA, a missing value; name a value"
    )
  }
}
methods::setValidity("dbartsLeafPrior", function(object) {
  refusal <- leafPriorRefusal(object)
  if (is.null(refusal)) TRUE else refusal
})
# k and prior.sd hold the raw user specification: k is a positive scalar, a
# dbartsLeafHyperprior, or NULL for the family-dependent default; prior.sd is
# NULL (unnamed), a positive scalar, a dbartsSdHyperprior or a
# dbartsHalfTHyperprior. At most one is non-NULL. Both become the model's
# leaf.hyperprior and prior.scale when a sampler is built, and a sampler
# reports a named sd from here, as named.
methods::setClass(
  "dbartsNormalPrior",
  contains = "dbartsLeafPrior",
  slots = list(k = "ANY", prior.sd = "ANY"),
  prototype = list(k = NULL, prior.sd = NULL)
)
# each leaf fits an intercept plus a linear term in the designated
# continuous columns; columns holds the raw user designation (character
# names or numeric indices) until a fitting function resolves it against
# the model matrix, after which it is 1-based integer column indices
methods::setClass(
  "dbartsLinearPrior",
  contains = "dbartsLeafPrior",
  slots = list(k = "ANY", columns = "ANY", prior.sd = "ANY"),
  prototype = list(k = NULL, columns = NULL, prior.sd = NULL)
)

methods::setClass("dbartsResidPrior")
methods::setClass(
  "dbartsChiSqPrior",
  contains = "dbartsResidPrior",
  slots = list(df = "numeric", quantile = "numeric")
)
methods::setValidity("dbartsChiSqPrior", function(object) {
  # the argument chisq() names it by, 'quant', for the quantile
  refusal <- c(
    priorScalarRefusal(object@df, "df", isPositiveFinite, chisqDfKind),
    priorScalarRefusal(
      object@quantile,
      "quant",
      isOpenUnitInterval,
      "number between 0 and 1"
    )
  )
  if (length(refusal) > 0L) refusal[1L] else TRUE
})
methods::setClass(
  "dbartsFixedPrior",
  contains = "dbartsResidPrior",
  slots = list(value = "numeric")
)
methods::setValidity("dbartsFixedPrior", function(object) {
  refusal <- priorScalarRefusal(
    object@value,
    "value",
    isPositiveFinite,
    "positive finite number"
  )
  if (is.null(refusal)) TRUE else refusal
})

## A drawn coefficient's Student-t prior, amplitude = student(df) on a forest:
## df is finite and at least 1. Not a leaf or residual prior, so no prior
## argument but a forest's 'amplitude' takes it.
methods::setClass("dbartsStudentPrior", slots = list(df = "numeric"))
methods::setValidity("dbartsStudentPrior", function(object) {
  refusal <- studentPriorRefusal(object@df)
  if (is.null(refusal)) TRUE else refusal
})

## A response family and the settings that ride only on it. `token` is the
## front-door spelling ("gaussian", "student", "hazard.probit", ...) and
## `settings` holds that family's own arguments - a Student-t df, a count
## shape, a hazard time grid - so that no family-specific name has to
## live on a fitting function's signature. The constructors are in
## R/family.R and the resolution into the engine's own family list is in
## R/spec.R.
methods::setClass(
  "dbartsFamily",
  slots = list(token = "character", settings = "list"),
  prototype = list(token = NA_character_, settings = list())
)
methods::setClassUnion("familyOrNULL", c("dbartsFamily", "NULL"))
methods::setValidity("dbartsFamily", function(object) {
  if (length(object@token) != 1L || is.na(object@token)) {
    return("'token' must be a single family name")
  }
  if (is.null(names(object@settings)) && length(object@settings) > 0L) {
    return("'settings' must be named")
  }
  refused <- familyRefusedSettings(object@token, names(object@settings))
  if (length(refused) > 0L) {
    return(refused)
  }
  TRUE
})

methods::setClass(
  "dbartsControl",
  slots = list(
    binary = "logical",
    verbose = "logical",
    keepTrainingFits = "logical",
    keepFits = "logical",
    keepForestFits = "logical",
    useQuantiles = "logical",
    levelGibbs = "logical",
    rescaleTrees = "logical",
    keepTrees = "logical",
    storage = "character",
    n.samples = "integer",
    n.burn = "integer",
    n.trees = "integer",
    n.chains = "integer",
    n.threads = "integer",
    n.thin = "integer",
    printEvery = "integer",
    printCutoffs = "integer",
    categoricalExhaustiveCap = "integer",
    testFitParallelCutoff = "integer",
    predictParallelCutoff = "integer",
    sparseDensityThreshold = "numeric",
    ## the tree-move mixture, resolved to its six canonical names: it selects
    ## the structure move a sweep proposes and, within a birth/death move,
    ## birth against death
    proposal.probs = "numeric",
    ## the most cut positions a perturb proposal moves a split either way; a
    ## double so that it can hold Inf, which the bridge reads as the cut cap
    n.perturb.cuts = "numeric",
    seed = "integer",
    updateState = "logical",
    freshLatentsAfterChange = "logical",
    call = "language",
    ## the package's own records, which no caller sets. supplied: the arguments
    ## the dbartsControl() call named. n.cuts: the cut count written there, NULL
    ## where none was and on a sampler's control. mirror: the values a sampler
    ## last wrote from its model and data (mirrorControl), NULL on any other
    ## control
    supplied = "character",
    n.cuts = "integerOrNULL",
    mirror = "listOrNULL"
  ),
  prototype = list(
    binary = FALSE,
    verbose = FALSE,
    keepTrainingFits = TRUE,
    keepFits = TRUE,
    keepForestFits = TRUE,
    useQuantiles = FALSE,
    levelGibbs = NA,
    rescaleTrees = TRUE,
    keepTrees = FALSE,
    storage = "double",
    n.samples = NA_integer_,
    n.burn = 200L,
    n.trees = 75L,
    n.chains = 4L,
    n.threads = 1L,
    n.thin = 1L,
    printEvery = 100L,
    printCutoffs = 0L,
    categoricalExhaustiveCap = 10L,
    testFitParallelCutoff = 65536L,
    predictParallelCutoff = 50000L,
    sparseDensityThreshold = 0.2,
    proposal.probs = c(
      birth_death = 0.6,
      swap = 0,
      change = 0.4,
      perturb = 0,
      rule_gibbs = 0,
      birth = 0.5
    ),
    n.perturb.cuts = 1,
    seed = NA_integer_,
    updateState = TRUE,
    freshLatentsAfterChange = TRUE,
    call = quote(call("NA")),
    supplied = character(0L),
    n.cuts = NULL,
    mirror = NULL
  )
)

## The control one fitting function hands to dbarts(), with what the first read
## of its caller's arguments beside it: `stated`, plainForestStated's value, and
## `carried`, releaseCarriedControl's, empty where the caller gave no control.
## `samplerOnly` says that the sampler goes to the caller, unrun. Made in the
## call to dbarts(), which takes it apart before anything else.
methods::setClass(
  "dbartsHandedControl",
  slots = list(
    control = "dbartsControl",
    stated = "character",
    carried = "list",
    samplerOnly = "logical"
  )
)

## the thread defaults are defaultNumThreads(): the core count, capped at the
## chain count (none for xbart) and at two under R CMD check's variable, which
## is NA when the cores cannot be counted; a default that is NA is one thread
## (dec-B306). `unstated` is missing(n.threads) read in the door's own body;
## an NA that is stated is left for the refusal below.
fallBackToOneThread <- function(n.threads, unstated) {
  if (unstated && length(n.threads) == 1L && is.na(n.threads)) 1L else n.threads
}

naThreadsMessage <- paste0(
  "'n.threads' must be a positive integer, not NA; leave it out to take the ",
  "default"
)

naThreadsControlMessage <- paste0(
  "a control's 'n.threads' slot must be a positive integer, not NA"
)

## The most cuts a predictor's grid holds, the engine's own limit
## (bartcore::maxNumCutsRepresentable). The perturb window is clipped to a
## node's range, so any window at or above a column's cut count is its whole
## range, and 'Inf' is the explicit spelling of that.
maxCutsRepresentable <- 65533L

## Why a perturb window cannot be taken, NULL when it can: a whole number from
## one to the cap, or Inf. A finite value above the cap is refused rather than
## clamped, naming both ways to ask for the widest window; a value under the
## cap that exceeds a column's cut count stays taken, being a maximum.
perturbCutsRefusal <- function(width) {
  if (
    length(width) != 1L ||
      is.na(width) ||
      width < 1 ||
      (is.finite(width) && width != trunc(width))
  ) {
    return("'n.perturb.cuts' must be a single positive whole number or Inf")
  }
  if (is.finite(width) && width > maxCutsRepresentable) {
    return(paste0(
      "'n.perturb.cuts' of ",
      format(width, scientific = FALSE),
      " is over the cap of ",
      maxCutsRepresentable,
      ", the most cuts a predictor's grid can carry; give ",
      maxCutsRepresentable,
      " or Inf for a window over the node's whole range"
    ))
  }
  NULL
}

## Why a resolved mixture cannot be taken, NULL when it can: the six names in
## order, the five structural shares in [0, 1] summing to 1 or all 0 (the
## frozen mixture, which has no share to normalize), and birth in (0, 1). The
## control's slot and a forest's own mixture are both held to it.
proposalProbsRefusal <- function(proposal.probs) {
  if (
    length(proposal.probs) != 6L ||
      !identical(
        names(proposal.probs),
        c("birth_death", "swap", "change", "perturb", "rule_gibbs", "birth")
      )
  ) {
    return(paste0(
      "'proposal.probs' must name 'birth_death', 'swap', 'change', ",
      "'perturb', 'rule_gibbs' and 'birth', in that order"
    ))
  }
  structural <- proposal.probs[
    c("birth_death", "swap", "change", "perturb", "rule_gibbs")
  ]
  if (anyNA(structural) || any(structural < 0.0 | structural > 1.0)) {
    return("rule proposal probabilities must be in [0, 1]")
  }
  if (
    sum(structural) != 0.0 &&
      abs(sum(structural) - 1.0) >= sqrt(.Machine$double.eps)
  ) {
    return("rule proposal probabilities must sum to 1")
  }
  birth <- proposal.probs[["birth"]]
  if (is.na(birth) || birth <= 0.0 || birth >= 1.0) {
    return("birth probability for birth/death step must be in (0, 1)")
  }
  NULL
}

## What is wrong with a control's record of its sampler, NULL when nothing is.
controlRecordRefusal <- function(control) {
  held <- names(controlMirrorTypes)
  if (
    !is.null(control@mirror) &&
      !identical(vapply(control@mirror[held], typeof, ""), controlMirrorTypes)
  ) {
    return(paste0(
      "the control's 'mirror' must hold what a sampler wrote there: ",
      paste0("'", held, "'", collapse = ", ")
    ))
  }
  NULL
}
controlMirrorTypes <- c(
  n.trees = "integer",
  useQuantiles = "logical",
  binary = "logical",
  n.cuts = "integer"
)

methods::setValidity("dbartsControl", function(object) {
  if (length(object@verbose) != 1L) {
    return("'verbose' must be of length 1")
  }
  if (length(object@keepTrainingFits) != 1L) {
    return("'keepTrainingFits' must be of length 1")
  }
  if (length(object@keepFits) != 1L) {
    return("'keepFits' must be of length 1")
  }
  if (length(object@keepForestFits) != 1L) {
    return("'keepForestFits' must be of length 1")
  }
  if (length(object@useQuantiles) != 1L) {
    return("'useQuantiles' must be of length 1")
  }
  if (length(object@levelGibbs) != 1L) {
    return("'levelGibbs' must be of length 1")
  }
  if (length(object@rescaleTrees) != 1L) {
    return("'rescaleTrees' must be of length 1")
  }
  if (length(object@keepTrees) != 1L) {
    return("'keepTrees' must be of length 1")
  }
  cuts <- object@n.cuts
  if (
    !is.null(cuts) && (length(cuts) == 0L || anyNA(cuts) || any(cuts <= 0L))
  ) {
    return("'n.cuts' must contain only positive integers")
  }

  if (length(object@n.burn) != 1L) {
    return("'n.burn' must be of length 1")
  }
  if (length(object@n.trees) != 1L) {
    return("'n.trees' must be of length 1")
  }
  if (length(object@n.chains) != 1L) {
    return("'n.chains' must be of length 1")
  }
  if (length(object@n.threads) != 1L) {
    return("'n.threads' must be of length 1")
  }
  if (length(object@n.thin) != 1L) {
    return("'n.thin' must be of length 1")
  }

  if (length(object@printEvery) != 1L) {
    return("'printEvery' must be of length 1")
  }
  if (length(object@printCutoffs) != 1L) {
    return("'printCutoffs' must be of length 1")
  }
  if (length(object@updateState) != 1L) {
    return("'updateState' must be of length 1")
  }
  if (length(object@n.samples) != 1L) {
    return("'n.samples' must be of length 1")
  }

  if (length(object@seed) != 1L) {
    return("'seed' must be of length 1")
  }

  if (is.na(object@verbose)) {
    return("'verbose' must be TRUE or FALSE")
  }
  if (is.na(object@keepTrainingFits)) {
    return("'keepTrainingFits' must be TRUE or FALSE")
  }
  if (is.na(object@keepFits)) {
    return("'keepFits' must be TRUE or FALSE")
  }
  if (is.na(object@keepForestFits)) {
    return("'keepForestFits' must be TRUE or FALSE")
  }
  if (is.na(object@useQuantiles)) {
    return("'useQuantiles' must be TRUE or FALSE")
  }
  if (is.na(object@rescaleTrees)) {
    return("'rescaleTrees' must be TRUE or FALSE")
  }
  # levelGibbs, the slot behind treeShift, alone reads NA as a value rather
  # than as a missing one: it is the automatic mode, which takes the step for
  # a forest exactly where that forest's structural mixture is frozen
  if (is.na(object@keepTrees)) {
    return("'keepTrees' must be TRUE or FALSE")
  }
  if (
    length(object@freshLatentsAfterChange) != 1L ||
      is.na(object@freshLatentsAfterChange)
  ) {
    return("'freshLatentsAfterChange' must be TRUE or FALSE")
  }

  if (
    length(object@storage) != 1L ||
      is.na(object@storage) ||
      !(object@storage %in% c("double", "single"))
  ) {
    return("'storage' must be \"double\" or \"single\"")
  }

  if (is.na(object@n.burn) || object@n.burn < 0L) {
    return("'n.burn' must be a non-negative integer")
  }
  if (!is.na(object@n.trees) && object@n.trees <= 0L) {
    return("'n.trees' must be a positive integer or NA")
  }
  if (is.na(object@n.chains) || object@n.chains <= 0L) {
    return("'n.chains' must be a positive integer")
  }
  if (is.na(object@n.threads)) {
    return(naThreadsMessage)
  }
  if (object@n.threads <= 0L) {
    return("'n.threads' must be a positive integer")
  }
  if (is.na(object@n.thin) || object@n.thin <= 0L) {
    return("'n.thin' must be a positive integer")
  }

  if (is.na(object@printEvery) || object@printEvery < 1L) {
    return("'printEvery' must be a positive integer")
  }
  if (is.na(object@printCutoffs) || object@printCutoffs < 0L) {
    return("'printCutoffs' must be a non-negative integer")
  }

  ## the four engine limits: each is read once, when the sampler is created
  if (
    length(object@categoricalExhaustiveCap) != 1L ||
      is.na(object@categoricalExhaustiveCap) ||
      object@categoricalExhaustiveCap < 2L
  ) {
    return("'categoricalExhaustiveCap' must be a single integer >= 2")
  }
  ## 2^(P - 1) - 1 candidates are enumerated at P present levels, so a cap
  ## past 30 asks for more candidates than an int can index
  if (object@categoricalExhaustiveCap > 30L) {
    return(
      "'categoricalExhaustiveCap' must be at most 30 (2^29 candidates at the cap; 8 to 14 is recommended)"
    )
  }
  if (
    length(object@testFitParallelCutoff) != 1L ||
      is.na(object@testFitParallelCutoff) ||
      object@testFitParallelCutoff < 1L
  ) {
    return("'testFitParallelCutoff' must be a single positive integer")
  }
  if (
    length(object@predictParallelCutoff) != 1L ||
      is.na(object@predictParallelCutoff) ||
      object@predictParallelCutoff < 1L
  ) {
    return("'predictParallelCutoff' must be a single positive integer")
  }
  if (
    length(object@sparseDensityThreshold) != 1L ||
      is.na(object@sparseDensityThreshold) ||
      object@sparseDensityThreshold < 0.0 ||
      object@sparseDensityThreshold > 1.0
  ) {
    return("'sparseDensityThreshold' must be a single number in [0, 1]")
  }

  ## the tree-move mixture, resolved by dbartsControl() before it lands here
  ## and read from this slot by the bridge
  refusal <- proposalProbsRefusal(object@proposal.probs)
  if (!is.null(refusal)) {
    return(refusal)
  }
  refusal <- perturbCutsRefusal(object@n.perturb.cuts)
  if (!is.null(refusal)) {
    return(refusal)
  }

  if (is.na(object@updateState)) {
    return("'updateState' must be TRUE or FALSE")
  }

  ## handle this in particular b/c it is set through dbarts, not
  ## standard initializer
  if (!is.na(object@n.samples) && object@n.samples < 0L) {
    return("'n.samples' must be a non-negative integer")
  }

  refusal <- controlRecordRefusal(object)
  if (is.null(refusal)) TRUE else refusal
})


## One mean forest of a model as it was declared and runs: a model built by a
## door carries one per mean forest, a model of one forest and a multinomial
## model's category forests one. `n.trees` is the count it runs, NULL where
## none is recorded (a record made by hand), and `stated` names what of the
## record its caller stated. On a model of one forest the forest's tree prior
## and constraints are the model's own (its tree prior and the slots the
## bridge reads), and `base`, `power` and the rest stay at the prototype; on a
## model of several, the record holds each forest's. `moves` is the forest's
## move settings, NULL where no forest of the model states any. `share` is a
## forest's part of the prior total it shares with the other forests with no
## basis that state no sd, as its creation set it, NA on every other forest:
## one that states its sd on a live sampler leaves the group, and the parts of
## those left stay as they were. `fit.count` is TRUE where the forest's count
## is the fitting function's n.trees or a share of it, a forest with no basis
## that states no count of its own, which is what a control's n.trees slot
## reads.
methods::setClass(
  "dbartsForestRecord",
  slots = list(
    n.trees = "integerOrNULL",
    stated = "character",
    fit.count = "logical",
    base = "numeric",
    power = "numeric",
    held.amplitude = "logical",
    sd = "numeric",
    amplitude.df = "numeric",
    vars = "integerOrNULL",
    interactions = "listOrNULL",
    blocks = "listOrNULL",
    label = "character",
    basis.term = "ANY",
    moves = "listOrNULL",
    share = "numeric"
  ),
  prototype = list(
    n.trees = NULL,
    stated = character(0L),
    fit.count = FALSE,
    base = NA_real_,
    power = NA_real_,
    held.amplitude = FALSE,
    sd = NA_real_,
    amplitude.df = NA_real_,
    vars = NULL,
    interactions = NULL,
    blocks = NULL,
    label = "",
    basis.term = NULL,
    moves = NULL,
    share = NA_real_
  )
)
methods::setValidity("dbartsForestRecord", function(object) {
  count <- object@n.trees
  if (!is.null(count) && (length(count) != 1L || is.na(count) || count < 1L)) {
    return("a forest record's 'n.trees' must be NULL or a positive integer")
  }
  if (anyNA(object@stated)) {
    return("a forest record's 'stated' must name what was stated")
  }
  if (length(object@fit.count) != 1L || is.na(object@fit.count)) {
    return("a forest record's 'fit.count' must be TRUE or FALSE")
  }
  for (name in c("base", "power", "sd", "amplitude.df", "share")) {
    if (length(methods::slot(object, name)) != 1L) {
      return(paste0("a forest record's '", name, "' must be one number or NA"))
    }
  }
  if (length(object@held.amplitude) != 1L || is.na(object@held.amplitude)) {
    return("a forest record's 'held.amplitude' must be TRUE or FALSE")
  }
  if (length(object@label) != 1L || is.na(object@label)) {
    return("a forest record's 'label' must be one string")
  }
  share <- object@share
  if (!is.na(share) && !(share > 0 && share <= 1 && is.na(object@sd))) {
    return(
      "a forest record's 'share' must be NA, or in (0, 1] where no 'sd' is stated"
    )
  }
  TRUE
})

## The variance forest of a model: its count, what of it the caller stated, its
## tree prior, the 1-based columns it may split on (NULL for every one) and its
## move settings, NULL where it states none.
methods::setClass(
  "dbartsVarianceRecord",
  slots = list(
    n.trees = "integer",
    stated = "character",
    base = "numeric",
    power = "numeric",
    columns = "integerOrNULL",
    moves = "listOrNULL"
  ),
  prototype = list(
    n.trees = 40L,
    stated = character(0L),
    base = 0.95,
    power = 2,
    columns = NULL,
    moves = NULL
  )
)
methods::setValidity("dbartsVarianceRecord", function(object) {
  if (
    length(object@n.trees) != 1L ||
      is.na(object@n.trees) ||
      object@n.trees < 1L
  ) {
    return("a variance record's 'n.trees' must be a positive integer")
  }
  if (length(object@base) != 1L || length(object@power) != 1L) {
    return("a variance record's 'base' and 'power' must be single numbers")
  }
  TRUE
})
methods::setClassUnion(
  "varianceRecordOrNULL",
  c("dbartsVarianceRecord", "NULL")
)

methods::setClass(
  "dbartsModel",
  slots = list(
    leaf.scale = "numeric",
    # A named leaf-prior sd, encoded beside leaf.hyperprior's reference k:
    # this slot over a fixed k, or over a k prior's scale, is the sd named,
    # in response units, and NA says the prior is written with k. It records
    # the named intent, which setLeafPrior rewrites; the engine holds the sd
    # itself, as k against the data's scale, and restates it whenever the
    # response transform is re-anchored.
    prior.scale = "numeric",
    # "auto" until a fitting function resolves it against the response
    family = "character",

    tree.prior = "dbartsTreePrior",
    leaf.prior = "dbartsLeafPrior",
    leaf.hyperprior = "dbartsLeafHyperprior",
    resid.prior = "dbartsResidPrior",

    # the model's mean forests, one dbartsForestRecord each; empty on a model
    # made by hand, which records none
    forests = "list",
    # the variance forest, NULL where the model has none
    variance = "varianceRecordOrNULL",
    # an ordinal model's category count, NA on every other family
    n.categories = "integer",
    # a negative-binomial model's shape setting, a positive value fixing the
    # shape and a non-positive one drawing it; NA on every other family
    shape = "numeric",
    # a hazard model's period grid, NULL on every other
    hazard.periods = "ANY",
    # how the weights are read: NA for the family's own reading, else
    # "precision" or "frequency"; the bridge reads "frequency" as counts of
    # identical rows and anything else as precisions. Fixed at creation.
    weights.type = "character",
    # Student-t errors' degrees of freedom, a double, 0 where they are drawn;
    # NULL for the family's own errors
    resid.df = "numericOrNULL",
    # the family as the caller specified it, whose engine token `family` is;
    # NULL on a model made by hand
    family.spec = "familyOrNULL",

    # The constraints on the one forest, or on each category forest, resolved
    # against the predictors and read by the bridge; NULL where there is none.
    # monotone: a direction (-1, 0 or 1) for each predictor, with its prior,
    # "leaf" or "joint"
    monotone = "integerOrNULL",
    monotone.prior = "characterOrNULL",
    # the most predictors on a path, 0 for no limit, with a 2 x k matrix of the
    # pairs that share none, counted from 0
    interaction.max.order = "integerOrNULL",
    interaction.forbidden = "matrixOrNULL",
    # each predictor's block, counted from 0 and -1 for none, with each block's
    # number of trees
    block.of.column = "integerOrNULL",
    block.tree.counts = "integerOrNULL",
    # the columns the forest may split on, counted from 1, NULL for every one
    forest.columns = "integerOrNULL"
  ),
  prototype = list(
    leaf.scale = 0.5,
    prior.scale = NA_real_,
    family = "auto",
    tree.prior = new("dbartsCGMPrior"),
    leaf.prior = new("dbartsNormalPrior"),
    leaf.hyperprior = new("dbartsFixedHyperprior"),
    resid.prior = new("dbartsChiSqPrior"),
    forests = list(),
    variance = NULL,
    n.categories = NA_integer_,
    shape = NA_real_,
    hazard.periods = NULL,
    weights.type = NA_character_,
    resid.df = NULL,
    family.spec = NULL,
    monotone = NULL,
    monotone.prior = NULL,
    interaction.max.order = NULL,
    interaction.forbidden = NULL,
    block.of.column = NULL,
    block.tree.counts = NULL,
    forest.columns = NULL
  )
)

methods::setValidity("dbartsModel", function(object) {
  if (object@leaf.scale <= 0.0) {
    return("leaf.scale must be > 0")
  }

  # NaN is not the unnamed spelling, though is.na() accepts it as one: it
  # names no intent and cannot serve as a divisor, so it is refused with every
  # other malformed value rather than read as an absent one
  if (
    length(object@prior.scale) != 1L ||
      is.nan(object@prior.scale) ||
      (!is.na(object@prior.scale) &&
        (!is.finite(object@prior.scale) || object@prior.scale <= 0.0))
  ) {
    return("prior.scale must be NA or a single positive number")
  }

  if (
    length(object@family) != 1L ||
      is.na(object@family) ||
      !(object@family %in%
        c(
          "auto",
          "gaussian",
          "probit",
          "logistic",
          "aft",
          "multinomial",
          "ordinal",
          "nbinom"
        ))
  ) {
    return(
      paste0(
        "'family' must be \"auto\", \"gaussian\", \"probit\", ",
        "\"logistic\", \"aft\", \"multinomial\", \"ordinal\", or \"nbinom\""
      )
    )
  }

  if (!all(vapply(object@forests, is, logical(1L), "dbartsForestRecord"))) {
    return("'forests' must hold one forest record for each mean forest")
  }
  if (
    length(object@n.categories) != 1L ||
      (!is.na(object@n.categories) && object@n.categories < 2L)
  ) {
    return("'n.categories' must be NA or an integer of at least 2")
  }
  if (length(object@shape) != 1L) {
    return("'shape' must be a single number or NA")
  }
  if (
    length(object@weights.type) != 1L ||
      !(is.na(object@weights.type) ||
        object@weights.type %in% c("precision", "frequency"))
  ) {
    return("'weights.type' must be NA, \"precision\" or \"frequency\"")
  }
  TRUE
})


methods::setClass(
  "dbartsData",
  slots = list(
    # numeric on a block-holding object; on a frame-keeping one (dataKeepsFrame)
    # the y, x, weights and offset slots hold a stand-in that stops when read,
    # naming model.frame()
    y = "ANY",
    # a dense matrix or a Matrix::dgCMatrix (validated below; the class
    # cannot appear in a slot union without Matrix at load time)
    x = "ANY",
    varTypes = "integer",
    # a dense matrix, a Matrix::dgCMatrix, a mixed container, or null
    # (validated below; validateXTest wraps a bare dgCMatrix as an all-sparse
    # mixed container before storage, so this slot never actually holds a
    # bare dgCMatrix - the class union stays symmetric with 'x' regardless)
    x.test = "ANY",
    # what the test rows are of an at() object (dataAt), NULL for rows given as
    # they are
    test.at = "listOrNULL",
    # the values at the rows, by name, of the variables that a formula read and
    # no column has (withReadValues), NULL for none
    read.values = "listOrNULL",
    # the same at the test rows, of the variables that a forest's basis reads
    # or may be given to read (withTestValues); NULL for none
    read.values.test = "listOrNULL",
    weights = "ANY",
    weights.test = "numericOrNULL",
    offset = "ANY",
    offset.test = "numericOrNULL",
    n.cuts = "integer",
    sigma = "numeric",
    # always "incorporate", the one mode: missing predictor values are
    # modeled for whichever rows 'na.action' kept, and na.action is the one
    # way to refuse them
    missing = "character",
    # what the fit's 'na.action' removed, in the shape base R records it: a
    # named integer vector of dropped row numbers whose class ("omit" or
    # "exclude") decides whether training fits pad back to the caller's own
    # row count through stats::naresid. NULL when nothing was dropped.
    na.action = "ANY",
    # the row names every observation-indexed output of a fit carries:
    # list(train, test), each a character vector or NULL, or NULL when
    # neither set of rows is named. Recorded at entry from the raw inputs
    # (the model frame's rows, or rownames(x) and rownames(test)) after
    # 'subset' and the na.action, outside 'x' so that no container, builder
    # or setter has to carry it. A data object saved before the slot existed
    # lacks it, so every read goes through dataRowNames.
    rowNames = "ANY",
    # the predictor columns the sampler holding this object has been given a
    # missing value in, whatever they hold now: NULL, or a logical per column.
    # Written from the sampler's own flags after each predictor change, and
    # read when a sampler is created, so a copy and a reload can hold a
    # missing value where their source can. A data object saved before the
    # slot existed lacks it, so every read goes through dataMissingSeen.
    missing.seen = "ANY",
    # the predictor columns that have held more than one value since the
    # sampler holding this object was given its data, whatever they hold now:
    # NULL, or a logical per column. A column that never has takes no split,
    # so a copy and a reload have to know of one that has. Written and read
    # as missing.seen is, and lacking in the same objects.
    varied = "ANY",
    # the levels each factor column has held since then, whatever it holds now:
    # NULL where no column is a factor, or a list with one entry per column, NULL
    # for a numeric one, else the levels' positions. No split parts a level no
    # row has had from the rest, so a copy and a reload have to know of one that
    # has been. Written and read as missing.seen is, and lacking in the same
    # objects.
    levels.seen = "ANY",
    # What the sampler holding this object derived from its data and holds
    # while the data move, written from the engine after creation and after
    # each call that can change one, and read when a sampler is created from
    # the object, so a copy and a reload take them and none from a state.
    # NULL derives the value. cutPoints: one entry per predictor, NULL on an
    # unordered factor, else the grid, its weights as the entry's "mass"
    # attribute where they are not equal. response.range: the response's
    # (min, max), NULL on a family that reads none. forest.calibration:
    # c(anchor = , unit = ) of a calibration map of several forests.
    # standardization: NULL as a whole where no forest's leaves take a
    # covariate, else one entry per forest, NULL where its leaves take none
    # and otherwise list(center = , scale = ) named by the leaf covariates,
    # where each name is present, non-empty and no other column's, or else
    # with columns, their positions, beside them;
    # a scale NA for a column without spread. A data object saved before the
    # slots existed lacks them, so every read goes through the accessors in
    # data.R.
    cutPoints = "ANY",
    response.range = "ANY",
    forest.calibration = "ANY",
    standardization = "ANY",
    # the original response's type before it was coded to the doubles the
    # engine reads: "numeric", "factor", "ordered factor", "logical", or
    # "character". The fitters key family = "auto" and the categorical-response
    # refusals off this and response.n.levels rather than re-inspecting the
    # already-coded y (0/1/2 codes are indistinguishable from integer data).
    response.type = "character",
    response.n.levels = "integer",
    # the original response's levels in order, kept for the round-trip an
    # ordinal (cumulative-probit) fit needs to label its K category-probability
    # columns and map an argmax code back to a level. Character for a
    # factor/character response, NULL otherwise (a
    # numeric ordinal fit derives sort(unique(y)) itself). The other families
    # never read it.
    response.levels = "ANY",
    # the per-forest amplitude bases a multi-forest fit combines its forests
    # through, null for an ordinary single-forest fit. Element f is forest
    # f's numeric matrix, n x 1 for numbers and one column for each of a
    # factor's two levels, or NULL for a forest whose basis is the implicit
    # intercept its single amplitude scales. The slot is the engine view's
    # (engineData): a sampler's data hold each basis as the column
    # '(basis.<label>)' of the model frame, so that the setter that replaces
    # one writes the column and a re-created sampler carries it without
    # further discipline - and, because they arrive at CREATION, a swap
    # applied after a state restore preserves the restored amplitudes rather
    # than the constructed ones.
    bases = "listOrNULL",
    # the forests' bases at the test rows, those in force as 'bases' are
    # (withTestBases): a list of one block for each forest, NULL for one with no
    # basis, or NULL where the object has no bases or no test rows
    bases.test = "listOrNULL",
    # the levels of each forest whose basis is a factor's, a character
    # vector's or a logical vector's, in the order of its block's columns in
    # the basis: NULL, or a list with one entry per forest, NULL where a forest
    # has no basis or multiplies numbers. Written with the basis at creation
    # and never afterwards, so it is what says which kind a forest is. A data
    # object saved before the slot existed lacks it, so every read goes
    # through dataBasisLevels.
    basis.levels = "listOrNULL",
    # the scale of each numeric forest's column as the sampler first created
    # on this object took it: NULL, or a list with one entry per forest, NULL
    # or one number for each column of that forest's basis. The engine takes
    # it, at a first creation, for a numeric forest that states no sd, and
    # every later creation from the object is handed it, so the prior stays
    # the first creation's whatever column is then in force. A data object
    # saved before the slot existed lacks it, so every read goes through
    # dataBasisScale.
    basis.scale = "listOrNULL",
    # the text each forest's basis was written as, where it was written as
    # code: NULL, or a character vector with one entry per forest, NA where a
    # forest has no basis or was handed a value. Written with the basis at
    # creation and kept through a swap, so that a forest naming the same text
    # beside this object keeps the held columns
    basis.written = "characterOrNULL",
    # The multinomial (K-forest softmax) response: an n x K integer matrix whose
    # column k holds category k's counts, null for every other family. It rides
    # the data object rather than an R5 field for the reason the bases do - it
    # is conditioning data, so a re-created sampler carries it without further
    # discipline and a saved fit reloads with it - and the response carries the
    # trials n_i = sum_k counts[i, k], which is what keeps every reader of the
    # response's length meaningful on such a sampler.
    counts = "matrixOrNULL",
    # How that response was written: TRUE for a factor (or character) vector,
    # FALSE for a count matrix, NA where the object carries no counts. Only
    # the shape of a draw from the response's distribution reads it. Read
    # through dataCountsAsFactor, as an object saved before the slot existed
    # has none.
    counts.as.factor = "logical",
    # The n x K category offset, added to the raw per-category fits BEFORE the
    # softmax; null for none. Not the offset, which is added after the blend and
    # is the softmax's own null direction besides.
    offset.category = "matrixOrNULL",
    # Its test twin, one row per test row rather than per training row.
    offset.category.test = "matrixOrNULL",
    # an aft fit's censoring status, one value per row, NULL on every other
    # family
    status = "numericOrNULL",
    # an aft fit's times as given, whose logs are the response, for
    # model.frame() to show; NULL where there are none and on every other family
    time = "numericOrNULL",
    # a Surv response whose family is not yet known: list(status, time), with
    # omitted, the times of the rows the na.action dropped, beside them. Taken
    # by the door that learns the family, so NULL on a sampler's data; an
    # object that keeps its frame holds omitted alone, the rest read again
    # from the response
    survival = "listOrNULL",
    # whether the response holds an ordinal sampler's codes, 1 to K, where a
    # factor's are held from 0
    ordinal.codes = "logical",
    # whether a predictor's grid is taken at its quantiles where it is
    # derived, NA where its caller stated no rule, which reads as uniform
    useQuantiles = "logical",
    # the arguments as the caller wrote them, where the slot of the name holds
    # only what they came to: NULL, or a list of those there are. offset:
    # list(formula = , text = , needs = , training = ), evaluated again on new
    # rows or, where it belongs to the training rows, not (argumentRecord).
    # offset.test: "offset" where the test offset was taken from the training
    # one and "none" where it was given as NULL, until a setter changes it; it
    # links nothing, and the warnings about a test offset alone read it.
    # weights: as offset, without `training`, for any but a constant.
    # n.cuts: the count, which a sampler reads again over the columns it holds
    # and then drops. useQuantiles: NA on a sampler's data whose FALSE no
    # caller wrote. Read and set through dataWritten: the data of a fit saved by
    # 0.9-x have no such slot
    written = "listOrNULL",
    # the caller's data frame or list, whole, on an object that keeps its frame
    # (dbartsData(formula, data) with keep.data = TRUE); NULL on every other
    frame = "ANY",
    # the 0/1 mask of the rows a sampler's data keep, read as the creation mask
    # by the doors that take the data (the engine view of data that hold a
    # model frame, whose '(active)' column is the mask itself); NULL where no
    # row is out
    active = "numericOrNULL",
    # the model frame the data a sampler holds are kept in: one data frame of
    # the response, the predictors the frame holds, '(weights)', '(offset)',
    # '(status)', '(offset.category)', '(active)' and, for a sampler of several
    # forests, '(basis.<label>)' and '(forest.weights.<label>)'; NULL on every
    # other kind of object
    model.frame = "ANY",
    # how the columns of that frame make the engine's, a list, with what the
    # predictors' builders recorded of them (its coding: factor.levels,
    # indicator.levels and terms), read through predictorAttr; NULL where
    # 'model.frame' is
    layout = "listOrNULL",
    # what each matrix term of the formula (poly(), scale(), a matrix variable)
    # was: NULL, or a list named by the terms, each list(width, attributes),
    # by which model.frame() gives the term whole, as the formula made it, and
    # what each other column was whose class the engine's does not say (text, a
    # date, an ordered factor), as list(column), the column with no rows.
    # NULL on an object that keeps its frame, which makes them again
    term.templates = "listOrNULL",
    # whether every sparse column of the predictors was made here from a
    # factor's levels, so that the starting sigma reads them as the dense design
    # the caller gave
    sparse.from.indicators = "logical",
    # the sparse columns of a sparse-bearing design, one dgCMatrix, beside a
    # model frame that holds the dense ones; NULL on every other
    x.sparse = "ANY",
    # the predictor values a setter has recorded and the frame has not yet
    # taken (a list the data object folds in on read), NULL on every object a
    # user is handed; see foldPending
    pending = "ANY",
    # the positions, in the frame handed over, of the rows kept after 'subset'
    # and the na.action, in order, repeats and a padded NA included; NULL when
    # every row is kept in order, and all NA where a caller's own na.action left
    # nothing to tell the rows by (see knownRows)
    rows = "integerOrNULL",
    # the number of rows handed over, which 'rows' are positions within; NULL
    # where 'rows' is
    rows.total = "integerOrNULL",
    # the names of the columns of the data the formula was read from, a frame's
    # or an environment's, held beside a block as well as beside a frame; NULL
    # where no data were given
    frame.columns = "characterOrNULL",
    # the kind of data those names came from, "frame" for a data frame or a
    # list and "environment" for an environment, by which a basis named later
    # is refused naming the kind of data that would be kept; NULL where no
    # data were given
    frame.source = "characterOrNULL",
    # what reads the frame again at the resolution (resolveDataObject): the
    # formula with the caller's variables it names held in its environment, the
    # 'weights' and 'offset' as written, the factor coding, and the number of
    # rows kept, which nobs() reads without evaluating the formula again
    build = "listOrNULL"
  ),
  prototype = list(
    y = numeric(0),
    x = matrix(0, 0, 0),
    varTypes = integer(0),
    x.test = NULL,
    test.at = NULL,
    read.values = NULL,
    read.values.test = NULL,
    weights = NULL,
    weights.test = NULL,
    offset = NULL,
    offset.test = NULL,
    n.cuts = integer(0),
    sigma = NA_real_,
    missing = "incorporate",
    na.action = NULL,
    rowNames = NULL,
    missing.seen = NULL,
    varied = NULL,
    levels.seen = NULL,
    cutPoints = NULL,
    response.range = NULL,
    forest.calibration = NULL,
    standardization = NULL,
    response.type = "numeric",
    response.n.levels = NA_integer_,
    response.levels = NULL,
    bases = NULL,
    bases.test = NULL,
    basis.levels = NULL,
    basis.scale = NULL,
    basis.written = NULL,
    counts = NULL,
    counts.as.factor = NA,
    offset.category = NULL,
    offset.category.test = NULL,
    status = NULL,
    time = NULL,
    survival = NULL,
    ordinal.codes = FALSE,
    useQuantiles = NA,
    written = NULL,
    frame = NULL,
    active = NULL,
    model.frame = NULL,
    layout = NULL,
    term.templates = NULL,
    sparse.from.indicators = FALSE,
    x.sparse = NULL,
    pending = NULL,
    rows = NULL,
    rows.total = NULL,
    frame.columns = NULL,
    frame.source = NULL,
    build = NULL
  )
)
methods::setValidity("dbartsData", function(object) {
  if (dataKeepsFrame(object)) {
    return(validateFrameKeepingData(object))
  }
  if (dataHoldsModelFrame(object)) {
    fault <- validateModelFrameData(object)
    return(if (is.null(fault)) validateBlockData(engineData(object)) else fault)
  }
  validateBlockData(object)
})

validateBlockData <- function(object) {
  fault <- validateBlockSlotTypes(object)
  if (!is.null(fault)) {
    return(fault)
  }
  numObservations <- length(dataResponse(object))
  if (
    !is.matrix(dataPredictors(object)) &&
      !inherits(dataPredictors(object), "dgCMatrix") &&
      !inherits(dataPredictors(object), "dbartsMixedMatrix")
  ) {
    return("'x' must be a matrix, a Matrix::dgCMatrix, or a mixed container")
  }
  if (nrow(dataPredictors(object)) != numObservations) {
    return("'x' must have the same length as 'y'")
  }
  for (name in c("missing.seen", "varied")) {
    flags <- recordedSlot(object, name)
    if (
      !is.null(flags) &&
        (!is.logical(flags) ||
          length(flags) != ncol(dataPredictors(object)) ||
          anyNA(flags))
    ) {
      return(paste0(
        "'",
        name,
        "' must be NULL or a logical vector with one element per predictor ",
        "and no NA"
      ))
    }
  }
  seen <- recordedSlot(object, "levels.seen")
  if (
    !is.null(seen) &&
      (!is.list(seen) || length(seen) != ncol(dataPredictors(object)))
  ) {
    return(
      "'levels.seen' must be NULL or a list with one element per predictor"
    )
  }

  if (
    length(object@varTypes) > 0 &&
      any(
        !object@varTypes %in%
          c(ORDINAL_VARIABLE, CATEGORICAL_VARIABLE, ORDERED_FACTOR_VARIABLE)
      )
  ) {
    return(
      "variable types must all be ordinal, categorical, or ordered factor"
    )
  }

  if (!is.null(dataWeights(object))) {
    if (length(dataWeights(object)) != numObservations) {
      return("'weights' must be null or have length equal to that of 'y'")
    }
    if (anyNA(dataWeights(object))) {
      return(paste0(
        "'weights' cannot be NA; use na.action = na.omit to drop those rows"
      ))
    }
    if (any(dataWeights(object) < 0.0)) {
      return("'weights' must all be non-negative")
    }
    if (!all(is.finite(dataWeights(object)))) {
      return("'weights' must all be finite")
    }
  }
  if (
    !is.null(dataOffset(object)) &&
      length(dataOffset(object)) != numObservations
  ) {
    return("'offset' must be null or have length equal to that of 'y'")
  }
  bases <- dataBases(object)
  if (!is.null(bases)) {
    # a data object is a container, and one forest's basis is a well-formed
    # thing to carry; what refuses a one-forest model is the designed refusal at
    # spec resolution, which is the site both creation routes reach and the only
    # one that can name where the count came from
    if (length(bases) < 1L) {
      return("'bases' must be null or name at least one forest")
    }
    for (basis in bases) {
      if (is.null(basis)) {
        next
      }
      if (!is.numeric(basis) || NROW(basis) != numObservations) {
        return(paste0(
          "each 'bases' element must be null or a numeric matrix with as ",
          "many rows as 'y' has elements"
        ))
      }
      if (anyNA(basis) || !all(is.finite(basis))) {
        return("'bases' values must all be finite")
      }
    }
  }
  active <- dataActive(object)
  if (
    !is.null(active) &&
      (length(active) != numObservations ||
        anyNA(active) ||
        any(active != 0 & active != 1))
  ) {
    return("'active' must be null or hold a 0 or 1 for each element of 'y'")
  }
  fault <- checkBasisRecord(object, refuse = FALSE)
  if (!is.null(fault)) {
    return(fault)
  }
  # the multinomial response and its two category offsets. Read bare,
  # unlike every read outside this function: a
  # dbartsData deserialized from a fit saved before the slots existed never
  # reaches here, because validObject rejects it for the missing slots before
  # any validity function runs. Such an object stays READABLE - that is what
  # the guarded accessor buys it - but it is not revalidatable.
  counts <- object@counts
  if (length(object@counts.as.factor) != 1L) {
    return("'counts.as.factor' must be a single TRUE, FALSE or NA")
  }
  categoryOffset <- object@offset.category
  categoryTestOffset <- object@offset.category.test
  if (!is.null(counts)) {
    if (!is.integer(counts)) {
      return("'counts' must be null or an integer matrix")
    }
    if (nrow(counts) != numObservations) {
      return("'counts' must have the same number of rows as 'y' has elements")
    }
    # K = 1 names one category with nothing to be distinguished from, and the
    # engine sizes its forest count off K
    if (ncol(counts) < 2L) {
      return("'counts' must have at least two categories")
    }
    if (anyNA(counts)) {
      return("'counts' cannot be NA")
    }
    if (any(counts < 0L)) {
      return("'counts' must all be non-negative")
    }
    # a row with no trial is accepted: it enters no likelihood
    trials <- rowSums(counts)
    # G1a: 'y' is the trials vector, which is what keeps every length(y)
    # reader meaningful on a multinomial data object
    if (
      !isTRUE(all.equal(as.double(dataResponse(object)), as.double(trials)))
    ) {
      return(
        "'y' must hold the row sums of 'counts', the per-observation trials"
      )
    }
  } else if (!is.null(categoryOffset) || !is.null(categoryTestOffset)) {
    return(paste0(
      "'offset.category'/'offset.category.test' must be null on a data ",
      "object that carries no 'counts'"
    ))
  }
  if (!is.null(categoryOffset)) {
    if (
      !is.numeric(categoryOffset) ||
        nrow(categoryOffset) != numObservations ||
        ncol(categoryOffset) != ncol(counts)
    ) {
      return(paste0(
        "'offset.category' must be null or a numeric matrix with the ",
        "dimensions of 'counts'"
      ))
    }
    if (anyNA(categoryOffset) || !all(is.finite(categoryOffset))) {
      return("'offset.category' values must all be finite")
    }
  }
  if (!is.null(categoryTestOffset)) {
    # its rows are the TEST rows, so it has nothing to describe without them
    if (!dataHasTestRows(object)) {
      return("'offset.category.test' must be null when 'x.test' is null")
    }
    if (
      !is.numeric(categoryTestOffset) ||
        nrow(categoryTestOffset) != dataNumTestRows(object) ||
        ncol(categoryTestOffset) != ncol(counts)
    ) {
      return(paste0(
        "'offset.category.test' must be null or a numeric matrix with as ",
        "many rows as 'x.test' and as many columns as 'counts'"
      ))
    }
    if (anyNA(categoryTestOffset) || !all(is.finite(categoryTestOffset))) {
      return("'offset.category.test' values must all be finite")
    }
  }
  x.test <- dataTestRows(object)
  if (!is.null(x.test)) {
    if (
      !is.matrix(x.test) &&
        !inherits(x.test, "dgCMatrix") &&
        !inherits(x.test, "dbartsMixedMatrix")
    ) {
      return(
        "'x.test' must be a matrix, a Matrix::dgCMatrix, a mixed container, or null"
      )
    }
    if (ncol(x.test) != ncol(dataPredictors(object))) {
      return("'x.test' must be null or have number of columns equal to 'x'")
    }
    if (
      !is.null(object@weights.test) &&
        length(object@weights.test) != nrow(x.test)
    ) {
      return(
        "'weights.test' must be null or have the same number of rows as 'x.test'"
      )
    }
    if (
      !is.null(object@offset.test) &&
        length(object@offset.test) != nrow(x.test)
    ) {
      return(
        "'offset.test' must be null or have the same number of rows as 'x.test'"
      )
    }
  }
  if (
    !anyNA(object@n.cuts) &&
      length(object@n.cuts) != ncol(dataPredictors(object))
  ) {
    return(paste0("'n.cuts' must have length ", ncol(dataPredictors(object))))
  }
  if (!anyNA(object@n.cuts) && any(object@n.cuts < 1L)) {
    return("'n.cuts' must contain only positive integers")
  }

  if (!is.na(object@sigma) && object@sigma <= 0.0) {
    return("'sigma' must be positive")
  }
  if (!is.null(object@status) && length(object@status) != numObservations) {
    return("'status' must be null or have length equal to that of 'y'")
  }
  if (length(object@useQuantiles) != 1L) {
    return("'useQuantiles' must be TRUE, FALSE or NA")
  }
  if (!identical(object@missing, "incorporate")) {
    return("'missing' must be \"incorporate\"")
  }

  TRUE
}

# An unordered-factor predictor in sparse form (the Matrix package's naming
# convention): rows listed in i carry the level coded in values, every
# other row the implicit reference level. A missing value is a stored entry
# whose value is NA, never the reference. Constructor and methods live in
# R/sparseFactor.R.
methods::setClass(
  "sparseFactor",
  slots = list(
    i = "integer", # 1-based rows of the stored entries, ascending
    values = "integer", # 1-based level codes of the stored entries
    levels = "character",
    reference = "character", # the implicit level of unstored rows
    length = "integer"
  ),
  prototype = list(
    i = integer(0),
    values = integer(0),
    levels = "0",
    reference = "0",
    length = 0L
  )
)
methods::setValidity("sparseFactor", function(object) {
  numLevels <- length(object@levels)
  if (anyNA(object@levels)) {
    return("'levels' must be a character vector without NAs")
  }
  if (anyDuplicated(object@levels) > 0L) {
    return("'levels' cannot contain duplicates")
  }
  if (numLevels == 0L) {
    # the one shape without a level: every row a stored missing value
    if (
      length(object@reference) != 1L ||
        !is.na(object@reference) ||
        length(object@length) != 1L ||
        length(object@i) != object@length ||
        !all(is.na(object@values))
    ) {
      return(
        "'levels' can be empty only when every row is a stored missing value"
      )
    }
  } else if (
    length(object@reference) != 1L ||
      is.na(object@reference) ||
      object@reference %not_in% object@levels
  ) {
    return("'reference' must be a single element of 'levels'")
  }
  if (
    length(object@length) != 1L ||
      is.na(object@length) ||
      object@length < 0L
  ) {
    return("'length' must be a single non-negative integer")
  }
  if (length(object@values) != length(object@i)) {
    return("'i' and 'values' must have equal length")
  }
  if (any(object@values < 1L | object@values > numLevels, na.rm = TRUE)) {
    return("'values' must be level codes in [1, length(levels)], or NA")
  }
  if (anyNA(object@i) || any(object@i < 1L | object@i > object@length)) {
    return("'i' must hold 1-based rows in [1, length]")
  }
  if (length(object@i) > 1L && any(diff(object@i) <= 0L)) {
    return("'i' must be strictly increasing")
  }
  TRUE
})

## Printing is a short summary (objectPrint.R); str() lists the slots. An object
## saved by 0.9-x lacks slots the class has, and is refused.
methods::setMethod("show", "dbartsData", function(object) {
  refuseObjectSavedBy09x(object)
  writeLines(dataSummaryLines(object))
  invisible(object)
})

methods::setMethod("show", "dbartsControl", function(object) {
  refuseObjectSavedBy09x(object)
  writeLines(controlSummaryLines(object))
  invisible(object)
})

methods::setMethod("show", "dbartsModel", function(object) {
  refuseObjectSavedBy09x(object)
  writeLines(modelSummaryLines(object))
  invisible(object)
})
