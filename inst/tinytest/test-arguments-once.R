# Each argument of a fitting function is evaluated once, however it reaches the
# function: written in the call, forwarded through a wrapper's dots, or as a
# wrapper's own argument. The tables below hold one entry for every argument of
# every function, so an argument added to one fails here until it is listed.

here <- environment()

n <- 20L
d <- data.frame(x1 = (1:20) / 20, x2 = rep((1:5) / 5, 4L))
d$y <- d$x1 + rep(c(-0.5, 0.25, 0.25, 0, 0.1), 4L)
d$z <- rep(0:1, 10L)
d$semi <- ifelse(d$z == 1, exp(d$y), 0)
d$g <- rep(1:4, 5L)
d$w <- rep(c(1, 2), 10L)
d$o <- rep(c(0, 0.25), 10L)
x <- as.matrix(d[c("x1", "x2")])
dTest <- d[1:4, ]
xTest <- x[1:4, ]

# The counter is code of base functions alone: an offset's expression is stored
# with the fit, which refuses a function from no package.
counter <- new.env()
counted <- function(value) {
  bquote({
    assign("n", get("n", .(counter)) + 1L, envir = .(counter))
    .(value)
  })
}

# How many times `fun`, called with `base` and `argument` = `value`, evaluates
# that value, by each way in; a call that fails is NA.
doors <- c("direct", "dots", "dots twice", "formal")
countEvaluations <- function(fun, base, argument, value, formalValue = value) {
  base[[argument]] <- NULL
  given <- function(value) {
    c(base, structure(list(value), names = argument))
  }
  one <- eval(call("function", as.pairlist(alist(... = )), fun(quote(...))))
  environment(one) <- here
  two <- function(...) one(...)
  formal <- eval(call(
    "function",
    as.pairlist(alist(ARG = )),
    fun(given(quote(ARG)))
  ))
  environment(formal) <- here
  calls <- list(
    fun(given(counted(value))),
    as.call(c(one, given(counted(value)))),
    as.call(c(two, given(counted(value)))),
    as.call(list(formal, counted(formalValue)))
  )
  vapply(
    calls,
    function(call) {
      counter$n <- 0L
      done <- tryCatch(
        {
          utils::capture.output(
            suppressMessages(suppressWarnings(eval(call, here)))
          )
          TRUE
        },
        error = function(e) FALSE
      )
      if (done) counter$n else NA_integer_
    },
    0L
  )
}

calling <- function(name) {
  function(arguments) as.call(c(as.name(name), arguments))
}

# Checks a function's table: `values`, what each argument is given, and
# `counts`, the arguments whose count is not one by every way in, as the four
# counts of `doors`.
checkTable <- function(
  name,
  base,
  values,
  counts = list(),
  beside = list(),
  formalValues = list(),
  retired = character()
) {
  expect_equal(
    sort(setdiff(names(values), retired)),
    sort(setdiff(names(formals(get(name, asNamespace("dbarts")))), "...")),
    info = paste0("the arguments listed for ", name)
  )
  observed <- lapply(names(values), function(argument) {
    formalValue <- formalValues[[argument]]
    countEvaluations(
      calling(name),
      c(
        base[setdiff(names(base), names(beside[[argument]]))],
        beside[[argument]]
      ),
      argument,
      values[[argument]],
      if (is.null(formalValue)) values[[argument]] else formalValue
    )
  })
  names(observed) <- names(values)
  expected <- lapply(names(values), function(argument) {
    if (is.null(counts[[argument]])) rep(1L, 4L) else counts[[argument]]
  })
  names(expected) <- names(values)
  differs <- !mapply(identical, observed, expected)
  expect_equal(
    observed[differs],
    expected[differs],
    info = paste0(name, "; the counts are ", toString(doors))
  )
}

# as.list(quote(f(...))) keeps the values as code
code <- function(...) as.list(substitute(list(...)))[-1L]

small <- code(
  n.trees = 2L,
  n.samples = 2L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
formulaCall <- code(formula = y ~ x1 + x2, data = d)
matrixCall <- code(formula = x, data = d$y)
rowsByFormula <- code(
  test = dTest,
  subset = x1 > 0.1,
  weights = w * 2,
  offset = o + 0.5
)
rowsByMatrix <- code(
  test = xTest,
  subset = d$x1 > 0.1,
  weights = d$w * 2,
  offset = d$o + 0.5
)
# outside a call to the package, a prior is written with its list
qualified <- code(
  leaf.prior = dbartsPriors$normal(2),
  node.prior = dbartsPriors$normal(2),
  tree.prior = dbartsPriors$cgm(2, 0.9),
  interactions = dbartsForests$interactions(max.order = 1L),
  blocks = dbartsForests$blocks(list("x1", "x2")),
  variance = dbartsForests$varianceForest(n.trees = 2L),
  forests = list(dbartsForests$forest(vars = "x1")),
  subset = d$x1 > 0.1,
  weights = d$w * 2,
  offset = d$o + 0.5
)
withTest <- function(iface) {
  if (iface == "formula") code(test = dTest) else code(test = xTest)
}
callbackValue <- quote(.Call(dbarts:::C_dbarts_testFitCallback, "mean"))

shared <- code(
  sigest = 1,
  k = 2,
  power = 2,
  base = 0.9,
  split.probs = c(0.5, 0.5),
  n.trees = 2L,
  n.samples = 2L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  combineChains = TRUE,
  n.cuts = 5L,
  useQuantiles = FALSE,
  n.thin = 1L,
  keepTrainingFits = TRUE,
  printEvery = 100L,
  printCutoffs = 0L,
  verbose = FALSE,
  keepTrees = TRUE,
  keepCall = TRUE,
  samplerOnly = FALSE,
  seed = 12L,
  monotone = c(x1 = 1),
  interactions = interactions(max.order = 1L),
  blocks = blocks(list("x1", "x2")),
  variance = varianceForest(n.trees = 2L),
  keepSampler = TRUE,
  warm.start = NULL,
  n.grow.sweeps = 1L,
  factors = "indicators",
  family = "gaussian",
  weights.type = "precision",
  na.action = stats::na.omit,
  leaf.prior = normal(2),
  storage = "double",
  updateState = TRUE,
  keepFits = TRUE,
  n.callback.values = 1L,
  callback.channels = "train",
  control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L)
)
shared$callback <- callbackValue
callbackBeside <- list(
  callback = code(n.callback.values = 1L),
  n.callback.values = list(callback = callbackValue),
  callback.channels = list(callback = callbackValue, n.callback.values = 1L)
)

argumentsOf <- function(name) {
  setdiff(names(formals(get(name, asNamespace("dbarts")))), "...")
}
valuesFor <- function(name, ...) {
  all <- c(...)
  listed <- all[!duplicated(names(all))]
  listed[names(listed) %in% argumentsOf(name)]
}
# 'na.action' is not called on for the matrix interface's complete rows
unusedNaAction <- list(na.action = rep(0L, 4L))

# bart ------------------------------------------------------------------------

retiredValues <- code(sigdf = 3, sigquant = 0.9, rngSeed = 12L)
for (iface in c("formula", "matrix")) {
  first <- if (iface == "formula") formulaCall else matrixCall
  rows <- if (iface == "formula") rowsByFormula else rowsByMatrix
  checkTable(
    "bart",
    c(first, small),
    c(
      valuesFor("bart", first, rows, code(offset.test = rep(0, 4)), shared),
      retiredValues
    ),
    counts = if (iface == "matrix") unusedNaAction,
    beside = c(callbackBeside, list(offset.test = withTest(iface))),
    formalValues = qualified,
    retired = names(retiredValues)
  )
}

# dbarts ----------------------------------------------------------------------

oneChain <- code(
  control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L),
  n.trees = 2L
)
for (iface in c("formula", "matrix")) {
  first <- if (iface == "formula") formulaCall else matrixCall
  rows <- if (iface == "formula") rowsByFormula else rowsByMatrix
  checkTable(
    "dbarts",
    c(first, oneChain),
    valuesFor(
      "dbarts",
      first,
      rows,
      code(
        offset.test = rep(0, 4),
        proposal.probs = NULL,
        forests = list(forest(vars = "x1")),
        sigma = 1,
        node.prior = normal(2),
        tree.prior = cgm(2, 0.9)
      ),
      shared
    ),
    counts = if (iface == "matrix") unusedNaAction,
    beside = list(offset.test = withTest(iface)),
    formalValues = qualified
  )
}

# dbartsData ------------------------------------------------------------------

for (iface in c("formula", "matrix")) {
  first <- if (iface == "formula") formulaCall else matrixCall
  rows <- if (iface == "formula") rowsByFormula else rowsByMatrix
  checkTable(
    "dbartsData",
    first,
    valuesFor(
      "dbartsData",
      first,
      rows,
      code(offset.test = rep(0, 4), counts = NULL, keep.data = TRUE),
      shared
    ),
    counts = if (iface == "matrix") unusedNaAction,
    beside = list(offset.test = withTest(iface)),
    formalValues = qualified
  )
}

# dbartsControl ---------------------------------------------------------------

controlValues <- code(
  treeShift = "auto",
  rescaleTrees = TRUE,
  categoricalExhaustiveCap = 10L,
  testFitParallelCutoff = 65536L,
  predictParallelCutoff = 50000L,
  sparseDensityThreshold = 0.2,
  proposal.probs = c(birth_death = 0.6, swap = 0, change = 0.4, birth = 0.5),
  n.perturb.cuts = 1L,
  freshLatentsAfterChange = TRUE,
  rngKind = "default",
  rngNormalKind = "default",
  rngSeed = 12L
)
checkTable(
  "dbartsControl",
  list(),
  valuesFor("dbartsControl", controlValues, shared)
)

# xbart -----------------------------------------------------------------------

xbartBase <- code(
  n.trees = 2L,
  n.samples = 2L,
  n.burn = c(1L, 1L),
  n.reps = 1L,
  method = "random subsample",
  n.test = 0.2,
  k = 2,
  n.threads = 1L
)
for (iface in c("formula", "matrix")) {
  first <- if (iface == "formula") formulaCall else matrixCall
  rows <- if (iface == "formula") rowsByFormula else rowsByMatrix
  checkTable(
    "xbart",
    c(first, xbartBase),
    valuesFor(
      "xbart",
      first,
      rows,
      xbartBase,
      code(
        loss = "rmse",
        sd = 0.5,
        drop = TRUE,
        parallel = "auto",
        cl = NULL,
        sigma = 1
      ),
      shared
    ),
    counts = if (iface == "matrix") unusedNaAction,
    beside = list(sd = code(k = NULL)),
    formalValues = qualified
  )
}

# rbart_vi --------------------------------------------------------------------

rbartBase <- small
rbartBase$n.samples <- 5L
rbartBase$n.burn <- 5L
for (iface in c("formula", "matrix")) {
  first <- if (iface == "formula") formulaCall else matrixCall
  rows <- if (iface == "formula") rowsByFormula else rowsByMatrix
  checkTable(
    "rbart_vi",
    c(first, code(group.by = d$g), rbartBase),
    valuesFor(
      "rbart_vi",
      first,
      replace(rows, "subset", code(rep(TRUE, 20))),
      code(
        group.by = d$g,
        group.by.test = d$g[1:4],
        offset.test = rep(0, 4),
        prior = "cauchy",
        sigdf = 3,
        sigquant = 0.9,
        keepTestFits = TRUE,
        callback = NULL,
        n.samples = 5L,
        n.burn = 5L
      ),
      shared
    ),
    beside = list(
      offset.test = withTest(iface),
      group.by.test = withTest(iface)
    ),
    formalValues = c(
      code(subset = rep(TRUE, 20)),
      qualified[c("weights", "offset")]
    )
  )
}

# bartBT ----------------------------------------------------------------------

bayesTreeCall <- code(
  x.train = x,
  y.train = d$y,
  ntree = 2L,
  ndpost = 2L,
  nskip = 1L,
  verbose = FALSE
)
checkTable(
  "bartBT",
  bayesTreeCall,
  valuesFor(
    "bartBT",
    bayesTreeCall,
    code(
      x.test = xTest,
      sigest = 1,
      sigdf = 3,
      sigquant = 0.9,
      k = 2,
      power = 2,
      base = 0.9,
      splitprobs = c(0.5, 0.5),
      binaryOffset = 0,
      weights = d$w,
      printevery = 100L,
      keepevery = 1L,
      keeptrainfits = TRUE,
      usequants = FALSE,
      numcut = 5L,
      printcutoffs = 0L,
      nchain = 1L,
      nthread = 1L,
      combinechains = TRUE,
      keeptrees = TRUE,
      keepcall = TRUE,
      sampleronly = FALSE,
      seed = 12L,
      proposalprobs = c(birth_death = 0.6, swap = 0, change = 0.4, birth = 0.5),
      keepsampler = TRUE
    )
  )
)

# pdbart and pd2bart ----------------------------------------------------------

# the arguments passed on to bart that these two functions read as well
passedOn <- code(
  seed = 12L,
  family = "gaussian",
  power = 2,
  keepTrees = TRUE,
  keepSampler = TRUE,
  k = 2,
  leaf.prior = normal(2),
  variance = varianceForest(n.trees = 2L)
)
for (name in c("pdbart", "pd2bart")) {
  for (iface in c("formula", "matrix")) {
    first <- if (iface == "formula") formulaCall else matrixCall
    rows <- if (iface == "formula") rowsByFormula else rowsByMatrix
    # one that names no column: a column is read on each grid setting's rows
    rows$offset <- quote(rep(c(0, 0.25), 10))
    grid <- if (name == "pdbart") {
      code(xind = "x1", levs = list(c(0, 1)))
    } else {
      code(xind = c("x1", "x2"), levs = list(c(0, 1), c(0, 1)))
    }
    checkTable(
      name,
      c(first, small, grid["xind"], code(pl = FALSE)),
      c(
        valuesFor(
          name,
          first,
          grid,
          code(
            levquants = c(0.1, 0.9),
            pl = FALSE,
            plquants = c(0.05, 0.95),
            type = "ev",
            n.average.rows = 10L,
            average.weights = rep(1, 20),
            times = NULL
          ),
          if (iface == "formula") code(newdata = d) else code(newdata = x)
        ),
        passedOn,
        rows[c("subset", "weights", "offset")]
      ),
      counts = list(plquants = rep(0L, 4L)),
      formalValues = qualified[setdiff(names(qualified), "offset")],
      retired = c(names(passedOn), "subset", "weights", "offset")
    )
  }
}

# A hurdle fit is two calls to bart, which share each argument ----------------

hurdleNames <- c(
  "power",
  "base",
  "split.probs",
  "k",
  "leaf.prior",
  "n.trees",
  "n.samples",
  "n.burn",
  "n.chains",
  "n.cuts",
  "verbose",
  "keepTrees",
  "keepCall",
  "combineChains",
  "seed",
  "monotone",
  "interactions",
  "blocks",
  "n.grow.sweeps",
  "control"
)
for (iface in c("formula", "matrix")) {
  first <- if (iface == "formula") {
    code(formula = semi ~ x1 + x2, data = d)
  } else {
    code(formula = x, data = d$semi)
  }
  rows <- if (iface == "formula") {
    code(subset = x1 > 0.1, weights = z^0, offset = o + 0.5)
  } else {
    code(subset = d$x1 > 0.1, weights = d$z^0, offset = d$o + 0.5)
  }
  for (naAction in list(NULL, code(na.action = stats::na.omit))) {
    values <- c(first, rows, if (is.null(naAction)) shared[hurdleNames])
    observed <- lapply(names(values), function(argument) {
      countEvaluations(
        calling("bart"),
        c(first, small, naAction, code(family = "hurdle.lognormal")),
        argument,
        values[[argument]]
      )[1:3]
    })
    names(observed) <- names(values)
    differs <- !vapply(observed, identical, NA, rep(1L, 3L))
    expect_equal(observed[differs], observed[character()], info = "hurdle")
  }
}

# Rows given with a test set --------------------------------------------------

# An expression that names a column of the data is read on the test rows too,
# which are other rows, and only the parts that read a column are.
testCounts <- function(argument, value, beside = list()) {
  countEvaluations(
    calling("dbartsData"),
    c(formulaCall, code(test = dTest), beside),
    argument,
    value
  )[1:3]
}
expect_equal(testCounts("weights", quote(w * 2)), rep(1L, 3L))
expect_equal(testCounts("offset", quote(o + 0.5)), rep(1L, 3L))
expect_equal(testCounts("weights", quote(rep(1, 20))), rep(1L, 3L))
expect_equal(testCounts("offset", quote(0.5)), rep(1L, 3L))
expect_equal(
  testCounts("offset", quote(rep(1, 20)), code(offset.test = NULL)),
  rep(1L, 3L)
)
rowsRead <- function(argument, column) {
  read <- new.env()
  value <- bquote({
    assign(paste("rows", length(.(column))), TRUE, envir = .(read))
    .(column)
  })
  arguments <- c(formulaCall, code(test = dTest))
  arguments[[argument]] <- value
  eval(as.call(c(quote(dbarts::dbartsData), arguments)), here)
  sort(ls(read))
}
expect_equal(rowsRead("weights", quote(w)), c("rows 20", "rows 4"))
expect_equal(rowsRead("offset", quote(o)), c("rows 20", "rows 4"))
# so a number drawn beside a column is one number for both sets of rows
set.seed(5L)
drawnBeside <- dbarts::dbartsData(
  y ~ x1 + x2,
  d,
  test = dTest,
  weights = w * stats::runif(1L),
  offset = o + stats::rnorm(1L)
)
expect_equal(
  unname(drawnBeside@weights.test / dTest$w),
  unname(drawnBeside@weights[1:4] / d$w[1:4])
)
expect_equal(
  unname(drawnBeside@offset.test - dTest$o),
  unname(drawnBeside@offset[1:4] - d$o[1:4])
)

# An argument that draws random numbers ---------------------------------------

fit <- function(...) {
  dbarts::bart(
    ...,
    n.trees = 2L,
    n.samples = 3L,
    n.burn = 1L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )
}

# the draw is the caller's stream's, taken once and before the fit's seed is
# set, and the fit is the one made with the value
seedFor <- function(expr) {
  set.seed(5L)
  force(expr)
}
drawnRows <- seedFor(sample.int(20L, 15L))
afterRows <- sample.int(1000L, 1L)
expected <- fit(y ~ x1 + x2, d, subset = drawnRows, seed = 7L)$yhat.train
expect_identical(
  seedFor(fit(
    y ~ x1 + x2,
    d,
    subset = sample.int(20L, 15L),
    seed = 7L
  ))$yhat.train,
  expected
)
expect_identical(sample.int(1000L, 1L), afterRows)
expect_identical(
  seedFor(fit(x, d$y, subset = sample.int(20L, 15L), seed = 7L))$yhat.train,
  fit(x, d$y, subset = drawnRows, seed = 7L)$yhat.train
)
drawnSeed <- seedFor(sample.int(1000000L, 1L))
expect_identical(
  seedFor(dbarts::bart(
    y ~ x1 + x2,
    d,
    seed = sample.int(1000000L, 1L),
    n.trees = 2L,
    n.samples = 3L,
    n.burn = 1L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ))$yhat.train,
  fit(y ~ x1 + x2, d, seed = drawnSeed)$yhat.train
)
# the offset the curve is averaged with is the fit's
drawnOffset <- seedFor(stats::rnorm(20L))
curve <- function(offset) {
  suppressMessages(dbarts::pdbart(
    x,
    d$y,
    xind = 1L,
    pl = FALSE,
    offset = offset,
    seed = 7L,
    n.trees = 2L,
    n.samples = 3L,
    n.burn = 1L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ))$fd
}
written <- seedFor(suppressMessages(dbarts::pdbart(
  x,
  d$y,
  xind = 1L,
  pl = FALSE,
  offset = stats::rnorm(20L),
  seed = 7L,
  n.trees = 2L,
  n.samples = 3L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)))$fd
expect_equal(written, curve(drawnOffset))

# The stored call, errors and unused arguments --------------------------------

one <- 1L
stored <- dbarts::bart(
  y ~ x1 + x2,
  d,
  power = one + 1,
  seed = one + 6L,
  subset = x1 > 0.1,
  weights = w * 2,
  n.trees = one + 1L,
  n.samples = 3L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = !TRUE
)
expect_identical(stored$call$power, quote(one + 1))
expect_identical(stored$call$seed, quote(one + 6L))
expect_identical(stored$call$subset, quote(x1 > 0.1))
expect_identical(stored$call$weights, quote(w * 2))
expect_identical(stored$call$n.trees, quote(one + 1L))
expect_identical(stored$call$verbose, quote(!TRUE))
expect_identical(update(stored)$yhat.train, stored$yhat.train)
sampler <- dbarts::dbarts(
  y ~ x1 + x2,
  d,
  sigest = one + 0.5,
  n.samples = one + 1L,
  n.trees = 2L
)
expect_identical(sampler$control@call$sigest, quote(one + 0.5))
expect_identical(sampler$control@call$n.samples, quote(one + 1L))
forwarded <- fit(y ~ x1 + x2, d, seed = one + 6L, leaf.prior = normal(one + 1))
expect_identical(forwarded$call$seed, quote(one + 6L))
expect_identical(forwarded$call$leaf.prior, quote(normal(one + 1)))

# an error in an argument is the argument's own
expect_error(fit(x, d$y, seed = noSuchObject + 1), "object 'noSuchObject'")
expect_error(
  fit(y ~ x1, d, subset = noSuchObject > 1),
  "object 'noSuchObject'"
)
# the call shown is the caller's code, not where the value is held
shown <- tryCatch(
  dbarts::bart(x, d$y, n.samples = stop("mine"), verbose = FALSE),
  error = conditionCall
)
expect_identical(shown$n.samples, quote(stop("mine")))
# a check that needs less comes first, and an unused argument is not evaluated
expect_error(
  dbarts::bart(x, d$y, n.trees = NULL, seed = stop("evaluated")),
  "'n.trees'"
)
counter$n <- 0L
invisible(eval(
  bquote(dbarts::dbartsData(
    x,
    d$y,
    na.action = .(counted(quote(stats::na.omit)))
  )),
  here
))
expect_equal(counter$n, 0L)
