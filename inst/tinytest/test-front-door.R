# The two front doors for the transition release: bart carries the modern
# interface and defaults, bartBT carries 0.9-34's argument list exactly, and
# a BayesTree-spelled bart call is forwarded to bartBT once per session.
# Also covers the renamed creation-time sigma estimate, the retired hurdle
# alias, and the refusal of a fit saved by 0.9-x.

resetWarnKey <- function(key) {
  env <- dbarts:::onceWarnState
  env[[key]] <- NULL
  invisible(NULL)
}

# every warning raised by an expression, by message, so an extra one cannot
# hide behind a pattern-only expectation
warningsOf <- function(expr) {
  seen <- character(0L)
  withCallingHandlers(
    expr,
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  seen
}

set.seed(2718)
nFD <- 90L
xFD <- matrix(runif(nFD * 3L), nFD, 3L)
colnames(xFD) <- c("x1", "x2", "x3")
linFD <- 2 * (xFD[, 1L] - 0.5) + xFD[, 2L] - xFD[, 3L]
yFD <- linFD + rnorm(nFD, 0, 0.5)
dfFD <- data.frame(xFD, y = yFD)

modernFD <- list(
  n.trees = 12L,
  n.samples = 40L,
  n.burn = 20L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
legacyFD <- list(
  ntree = 12L,
  ndpost = 40L,
  nskip = 20L,
  nchain = 1L,
  nthread = 1L,
  verbose = FALSE
)

# --- bartBT's signature is 0.9-34's, name for name and in order ---
expect_identical(
  names(formals(dbarts::bartBT)),
  c(
    "x.train",
    "y.train",
    "x.test",
    "sigest",
    "sigdf",
    "sigquant",
    "k",
    "power",
    "base",
    "splitprobs",
    "binaryOffset",
    "weights",
    "ntree",
    "ndpost",
    "nskip",
    "printevery",
    "keepevery",
    "keeptrainfits",
    "usequants",
    "numcut",
    "printcutoffs",
    "verbose",
    "nchain",
    "nthread",
    "combinechains",
    "keeptrees",
    "keepcall",
    "sampleronly",
    "seed",
    "proposalprobs",
    "keepsampler"
  )
)

# the names that select the legacy door: a derived set, pinned here so a
# formal added to either signature has to be looked at
expect_identical(
  sort(dbarts:::bartBTOnlyFormals),
  sort(c(
    "x.train",
    "y.train",
    "x.test",
    "splitprobs",
    "binaryOffset",
    "ntree",
    "ndpost",
    "nskip",
    "printevery",
    "keepevery",
    "keeptrainfits",
    "usequants",
    "numcut",
    "printcutoffs",
    "nchain",
    "nthread",
    "combinechains",
    "keeptrees",
    "keepcall",
    "sampleronly",
    "proposalprobs",
    "keepsampler"
  ))
)

# --- bart2 is a real formal list, not function(...) - a consumer reads its
# defaults - and forwards to bart bit for bit (its one default that differs
# is pinned below) ---
expect_false(identical(names(formals(dbarts::bart2)), "..."))
expect_identical(
  eval(formals(dbarts::bart2)[["n.trees"]]),
  eval(formals(dbarts::bart)[["n.trees"]])
)

set.seed(41L)
fitModern <- do.call(dbarts::bart, c(list(y ~ x1 + x2 + x3, dfFD), modernFD))
resetWarnKey("tombstone.bart2")
set.seed(41L)
aliasWarnings <- character(0L)
fitAlias <- withCallingHandlers(
  do.call(dbarts::bart2, c(list(y ~ x1 + x2 + x3, dfFD), modernFD)),
  warning = function(w) {
    aliasWarnings <<- c(aliasWarnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_identical(fitAlias$yhat.train, fitModern$yhat.train)
expect_identical(fitAlias$sigma, fitModern$sigma)
expect_equal(length(aliasWarnings), 1L)
expect_true(grepl("'bart2' is now 'bart'", aliasWarnings[1L], fixed = TRUE))
# once per session: the second call is silent
expect_identical(
  length(warningsOf(
    do.call(dbarts::bart2, c(list(y ~ x1 + x2 + x3, dfFD), modernFD))
  )),
  0L
)

# --- bart2 keeps 0.9-34's separate chains; bart combines them (dec-A08) ---
expect_identical(formals(dbarts::bart2)$combineChains, FALSE)
expect_identical(formals(dbarts::bart)$combineChains, TRUE)
expect_identical(
  formals(dbarts::bart2)[setdiff(
    names(formals(dbarts::bart)),
    "combineChains"
  )],
  formals(dbarts::bart)[setdiff(names(formals(dbarts::bart)), "combineChains")]
)
chainsFD <- modernFD
chainsFD$n.chains <- 2L
chainsFD$n.threads <- 2L
chainsFD$seed <- 6L
resetWarnKey("tombstone.bart2")
chainsMsgs <- character(0L)
fitAlias2 <- withCallingHandlers(
  do.call(dbarts::bart2, c(list(y ~ x1 + x2 + x3, dfFD), chainsFD)),
  warning = function(w) {
    chainsMsgs <<- c(chainsMsgs, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
fitSep <- do.call(
  dbarts::bart,
  c(list(y ~ x1 + x2 + x3, dfFD), chainsFD, combineChains = FALSE)
)
fitMerged <- do.call(dbarts::bart, c(list(y ~ x1 + x2 + x3, dfFD), chainsFD))
# chains by samples by observations, as 0.9-34's bart2 returned, draws
# unchanged from bart's own
expect_identical(dim(fitAlias2$yhat.train), c(2L, 40L, 90L))
expect_identical(dim(fitAlias2$sigma), c(2L, 40L))
expect_identical(fitAlias2$yhat.train, fitSep$yhat.train)
expect_identical(fitAlias2$sigma, fitSep$sigma)
expect_identical(dim(fitMerged$yhat.train), c(80L, 90L))
expect_identical(dim(fitMerged$sigma), NULL)
expect_identical(
  as.vector(fitMerged$yhat.train),
  as.vector(aperm(fitSep$yhat.train, c(2L, 1L, 3L)))
)
# the warning says the default differs and what keeps chains in bart
expect_equal(length(chainsMsgs), 1L)
expect_true(grepl(
  "'bart' combines chains by default",
  chainsMsgs,
  fixed = TRUE
))
expect_true(grepl(
  "combineChains = FALSE to 'bart' to keep them separate",
  chainsMsgs,
  fixed = TRUE
))
# an explicit value wins, in either direction
fitAliasMerged <- suppressWarnings(
  do.call(
    dbarts::bart2,
    c(list(y ~ x1 + x2 + x3, dfFD), chainsFD, combineChains = TRUE)
  )
)
expect_identical(fitAliasMerged$yhat.train, fitMerged$yhat.train)
# one chain drops the chain margin, as 0.9-34's did
fitAlias1 <- suppressWarnings(
  do.call(dbarts::bart2, c(list(y ~ x1 + x2 + x3, dfFD), modernFD))
)
expect_identical(dim(fitAlias1$yhat.train), c(40L, 90L))
expect_identical(dim(fitAlias1$sigma), NULL)
expect_identical(length(fitAlias1$sigma), 40L)

# --- every chain-shaped element keeps 0.9-34's layout, run on 0.9-34 with
# the same sizes: three chains of six draws, five test rows, two predictors ---
dfLayout <- dfFD
dfLayout$b <- dfLayout$y > 0
layoutFit <- function(formula, nChains, ...) {
  suppressWarnings(dbarts::bart2(
    formula,
    dfLayout,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 5L,
    n.chains = nChains,
    n.threads = 1L,
    verbose = FALSE,
    ...
  ))
}
layoutTest <- dfLayout[1:5, ]
continuous <- layoutFit(
  y ~ x1 + x2,
  3L,
  test = layoutTest,
  keepTrees = TRUE
)
expect_identical(dim(continuous$yhat.train), c(3L, 6L, 90L))
expect_identical(dim(continuous$yhat.test), c(3L, 6L, 5L))
expect_identical(dim(continuous$sigma), c(3L, 6L))
expect_identical(dim(continuous$varcount), c(3L, 6L, 2L))
expect_identical(dim(continuous$first.sigma), c(3L, 5L))
binary <- layoutFit(b ~ x1 + x2, 3L, test = layoutTest)
expect_identical(dim(binary$yhat.train), c(3L, 6L, 90L))
expect_identical(dim(binary$yhat.test), c(3L, 6L, 5L))
expect_identical(dim(binary$varcount), c(3L, 6L, 2L))
expect_identical(dim(binary$k), c(3L, 6L))
fixedK <- layoutFit(y ~ x1 + x2, 3L, k = 2)
expect_identical(dim(fixedK$yhat.train), c(3L, 6L, 90L))
expect_null(fixedK$k)
# one chain drops the margin everywhere
oneChain <- layoutFit(y ~ x1 + x2, 1L, test = layoutTest, keepTrees = TRUE)
expect_identical(dim(oneChain$yhat.train), c(6L, 90L))
expect_identical(dim(oneChain$yhat.test), c(6L, 5L))
expect_identical(dim(oneChain$varcount), c(6L, 2L))
expect_identical(length(oneChain$sigma), 6L)
oneBinary <- layoutFit(b ~ x1 + x2, 1L)
expect_identical(length(oneBinary$k), 6L)
expect_null(dim(oneBinary$k))
rm(continuous, binary, fixedK, oneChain, oneBinary, layoutTest, dfLayout)

# --- BayesTree spellings still reach bartBT through the alias, which injects
# nothing the legacy door does not take ---
resetWarnKey("tombstone.bart2")
resetWarnKey("tombstone.bartShim")
btWarnings <- character(0L)
btFit <- withCallingHandlers(
  dbarts::bart2(
    x.train = xFD,
    y.train = yFD,
    ntree = 10L,
    nskip = 10L,
    ndpost = 30L,
    nchain = 2L,
    nthread = 1L,
    verbose = FALSE
  ),
  warning = function(w) {
    btWarnings <<- c(btWarnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_inherits(btFit, "bart")
expect_identical(dbarts:::callName(btFit$call), "bartBT")
expect_true(any(grepl("now 'bartBT'", btWarnings, fixed = TRUE)))
expect_true(any(grepl("'bart2' is now 'bart'", btWarnings, fixed = TRUE)))
expect_null(dbarts:::aliasForwardState[["pending"]])
rm(btFit, btWarnings)

# --- a bart call nested in a bart2 argument is its own call: the alias's
# entry is taken when bart starts, before any argument is read ---
nestedInner <- NULL
nestedOuter <- suppressWarnings(
  dbarts::bart2(
    y ~ x1 + x2 + x3,
    dfFD,
    n.trees = 5L,
    n.samples = 10L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    k = {
      nestedInner <<- dbarts::bart(
        y ~ x1 + x2 + x3,
        dfFD,
        n.trees = 5L,
        n.samples = 10L,
        n.burn = 5L,
        n.chains = 2L,
        n.threads = 1L,
        verbose = FALSE
      )
      2
    }
  )
)
expect_identical(dbarts:::callName(nestedOuter$call), "bart2")
expect_identical(nestedInner$call[[1L]], quote(dbarts::bart))
expect_identical(dim(nestedInner$yhat.train), c(20L, 90L))
rm(nestedInner, nestedOuter)

# --- the fit stores the call as the caller wrote it ---
bart2 <- dbarts::bart2
writtenFD <- suppressWarnings(
  bart2(
    y ~ x1 + x2 + x3,
    dfFD,
    n.trees = 12L,
    n.samples = 20L,
    n.burn = 10L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )
)
expect_identical(writtenFD$call[[1L]], quote(bart2))
expect_false("combineChains" %in% names(writtenFD$call))
expect_identical(dim(writtenFD$yhat.train), c(2L, 20L, 90L))
qualifiedFD <- suppressWarnings(
  dbarts::bart2(
    y ~ x1 + x2 + x3,
    dfFD,
    n.trees = 12L,
    n.samples = 20L,
    n.burn = 10L,
    n.chains = 1L,
    n.threads = 1L,
    combineChains = TRUE,
    verbose = FALSE
  )
)
expect_identical(qualifiedFD$call[[1L]], quote(dbarts::bart2))
# written by the caller, so it stays
expect_identical(qualifiedFD$call[["combineChains"]], TRUE)
# a bart fit after a bart2 call that failed keeps bart's own head: here the
# alias's warning raised as an error before bart ran, and a formula bart
# refused
afterBart <- function() {
  dbarts::bart(
    y ~ x1 + x2 + x3,
    dfFD,
    n.trees = 12L,
    n.samples = 20L,
    n.burn = 10L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )
}
resetWarnKey("tombstone.bart2")
oldWarn <- options(warn = 2L)
expect_error(
  bart2(y ~ x1, dfFD, n.threads = 1L, verbose = FALSE),
  pattern = "converted from warning"
)
options(oldWarn)
expect_identical(afterBart()$call[[1L]], quote(dbarts::bart))
expect_error(
  suppressWarnings(
    bart2(y ~ nonexistent, dfFD, n.threads = 1L, verbose = FALSE)
  ),
  pattern = "nonexistent"
)
expect_identical(afterBart()$call[[1L]], quote(dbarts::bart))
expect_null(dbarts:::aliasForwardState[["pending"]])
# update() re-runs the alias, so it keeps separate chains too
updatedFD <- suppressWarnings(update(writtenFD, n.samples = 10L))
expect_identical(dim(updatedFD$yhat.train), c(2L, 10L, 90L))
expect_identical(updatedFD$call[[1L]], quote(bart2))
rm(bart2)

# --- a BayesTree-spelled bart call is the legacy door's fit, and warns
# exactly once per session ---
set.seed(31L)
fitLegacy <- do.call(dbarts::bartBT, c(list(xFD, yFD), legacyFD))
resetWarnKey("tombstone.bartShim")
set.seed(31L)
shimWarnings <- character(0L)
fitShim <- withCallingHandlers(
  do.call(dbarts::bart, c(list(x.train = xFD, y.train = yFD), legacyFD)),
  warning = function(w) {
    shimWarnings <<- c(shimWarnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_identical(fitShim$yhat.train, fitLegacy$yhat.train)
expect_identical(fitShim$sigma, fitLegacy$sigma)
expect_equal(length(shimWarnings), 1L)
expect_true(grepl("'bartBT'", shimWarnings[1L], fixed = TRUE))
expect_true(grepl("x.train", shimWarnings[1L], fixed = TRUE))
# the second BayesTree-spelled call in the session is silent
set.seed(31L)
expect_identical(
  length(warningsOf(
    fitShim2 <- do.call(dbarts::bart, c(list(xFD, yFD), legacyFD))
  )),
  0L
)
expect_identical(fitShim2$yhat.train, fitLegacy$yhat.train)

# the forwarded call is the one the caller wrote, so positional arguments
# stay positional and reach the legacy door's own names
expect_identical(dbarts:::callName(fitShim2$call), "bartBT")
expect_identical(
  dbarts:::callName(
    dbarts::bart(
      xFD,
      yFD,
      n.trees = 3L,
      n.samples = 2L,
      n.burn = 1L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    )$call
  ),
  "bart"
)

# --- a call naming BayesTree-only arguments beside ones bartBT does not take
# fits under neither door: refused before anything is forwarded, naming both
# kinds and the modern spelling of each BayesTree name ---
mixedHead <- paste0(
  "this call to '%s' mixes BayesTree-style and modern argument names. ",
  "BayesTree-style: "
)
mixedTail <- paste0(
  ". Use one style for the whole call: the modern names with 'bart', or ",
  "BayesTree's with 'bartBT'."
)
resetWarnKey("tombstone.bartShim")
expect_identical(
  tryCatch(
    dbarts::bart(y ~ x1 + x2, data = dfFD, ndpost = 20L),
    error = conditionMessage
  ),
  paste0(
    sprintf(mixedHead, "bart"),
    "'ndpost' (modern 'n.samples'). Modern only: 'data'",
    mixedTail
  )
)
# nothing was forwarded or warned: the once-per-session key is untouched
expect_null(dbarts:::onceWarnState[["tombstone.bartShim"]])
# every name that selects the legacy door is named with its modern spelling
expectedSpelling <- c(
  x.train = "formula",
  y.train = "data",
  x.test = "test",
  splitprobs = "split.probs",
  binaryOffset = "offset",
  ntree = "n.trees",
  ndpost = "n.samples",
  nskip = "n.burn",
  printevery = "printEvery",
  keepevery = "n.thin",
  keeptrainfits = "keepTrainingFits",
  usequants = "useQuantiles",
  numcut = "n.cuts",
  printcutoffs = "printCutoffs",
  nchain = "n.chains",
  nthread = "n.threads",
  combinechains = "combineChains",
  keeptrees = "keepTrees",
  keepcall = "keepCall",
  sampleronly = "samplerOnly",
  proposalprobs = "control = dbartsControl(proposal.probs = )",
  keepsampler = "keepSampler"
)
expect_identical(
  sort(names(expectedSpelling)),
  sort(dbarts:::bartBTOnlyFormals)
)
for (name in names(expectedSpelling)) {
  mixedCall <- as.call(c(
    list(quote(dbarts::bart)),
    structure(list(1, 1), names = c(name, "n.samples"))
  ))
  expect_identical(
    tryCatch(eval(mixedCall), error = conditionMessage),
    paste0(
      sprintf(mixedHead, "bart"),
      "'",
      name,
      "' (modern '",
      expectedSpelling[[name]],
      if (name == "y.train") "', the second argument" else "'",
      "). Modern only: 'n.samples'",
      mixedTail
    ),
    info = name
  )
}
# a name in neither vocabulary is no style, and gets the ordinary refusal
expect_identical(
  tryCatch(
    dbarts::bart(xFD, yFD, bogus = 1, ntree = 10L),
    error = conditionMessage
  ),
  "unused argument 'bogus' passed to 'bart'"
)
# bart2's refusals name bart2, the function called, beside a legacy name or
# not
for (bart2Args in list(list(bogus = 1), list(bogus = 1, ntree = 10L))) {
  expect_identical(
    tryCatch(
      suppressWarnings(do.call(
        dbarts::bart2,
        c(list(xFD, yFD), bart2Args)
      )),
      error = conditionMessage
    ),
    "unused argument 'bogus' passed to 'bart2'",
    info = paste(names(bart2Args), collapse = ", ")
  )
}
expect_identical(
  tryCatch(
    suppressWarnings(dbarts::bart2(xFD, yFD, tree.prior = NULL)),
    error = conditionMessage
  ),
  "'tree.prior' is not an argument of 'bart2': leave it out"
)
expect_identical(
  tryCatch(
    dbarts::bart(xFD, yFD, test = xFD[1:5, ], ntree = 10L),
    error = conditionMessage
  ),
  paste0(
    sprintf(mixedHead, "bart"),
    "'ntree' (modern 'n.trees'). Modern only: 'test'",
    mixedTail
  )
)
rm(mixedCall, name)
# several of each kind: every BayesTree name given, in the order written
expect_identical(
  tryCatch(
    dbarts::bart(
      x.train = xFD,
      y.train = yFD,
      test = xFD[1:3, ],
      ntree = 5L,
      n.threads = 1L,
      verbose = FALSE
    ),
    error = conditionMessage
  ),
  paste0(
    sprintf(mixedHead, "bart"),
    "'x.train' (modern 'formula'), 'y.train' (modern 'data', the second ",
    "argument), 'ntree' ",
    "(modern 'n.trees'). Modern only: 'test' and 'n.threads'",
    mixedTail
  )
)
# the alias gets the same refusal, under its own name
expect_identical(
  tryCatch(
    suppressWarnings(
      dbarts::bart2(y ~ x1 + x2, data = dfFD, ndpost = 20L)
    ),
    error = conditionMessage
  ),
  paste0(
    sprintf(mixedHead, "bart2"),
    "'ndpost' (modern 'n.samples'). Modern only: 'formula' and 'data'",
    mixedTail
  )
)
expect_null(dbarts:::aliasForwardState[["pending"]])
# a pure BayesTree call still forwards, with its warning: names the two doors
# share (k, sigest, verbose, weights, seed) do not make it mixed, and a
# positional formula and data frame bind the same under both
resetWarnKey("tombstone.bartShim")
pureWarnings <- character(0L)
purePositional <- withCallingHandlers(
  dbarts::bart(
    y ~ x1 + x2,
    dfFD,
    ndpost = 6L,
    nskip = 4L,
    ntree = 5L,
    k = 2,
    sigest = 1,
    seed = 1L,
    verbose = FALSE
  ),
  warning = function(w) {
    pureWarnings <<- c(pureWarnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_identical(dbarts:::callName(purePositional$call), "bartBT")
expect_equal(length(pureWarnings), 1L)
expect_true(grepl("'ndpost' is dbarts 0.9-x's", pureWarnings, fixed = TRUE))
expect_identical(
  dbarts:::callName(
    suppressWarnings(dbarts::bart(
      x.train = xFD,
      y.train = yFD,
      weights = rep(1, nFD),
      ndpost = 6L,
      nskip = 4L,
      ntree = 5L,
      verbose = FALSE
    ))$call
  ),
  "bartBT"
)
# a partial name bartBT matches to its own formal is bartBT's to read, not a
# modern name
expect_identical(
  dbarts:::callName(
    suppressWarnings(dbarts::bart(
      x.train = xFD,
      y.train = yFD,
      ndpost = 6L,
      nskip = 4L,
      ntree = 5L,
      nthr = 1L,
      verbose = FALSE
    ))$call
  ),
  "bartBT"
)
# R matches exact names first and partial names among the formals left, so a
# partial name beside an exact one that claims the formal it would match is
# bartBT's to read: 'x' is x.test beside x.train, 'b' is binaryOffset beside
# base
set.seed(77L)
fitPartialX <- suppressWarnings(dbarts::bart(
  x.train = xFD,
  y.train = yFD,
  x = xFD[1:5, ],
  ntree = 5L,
  ndpost = 8L,
  nskip = 8L,
  nchain = 1L,
  verbose = FALSE,
  seed = 1L
))
expect_identical(dbarts:::callName(fitPartialX$call), "bartBT")
expect_identical(
  fitPartialX$yhat.test,
  dbarts::bartBT(
    x.train = xFD,
    y.train = yFD,
    x.test = xFD[1:5, ],
    ntree = 5L,
    ndpost = 8L,
    nskip = 8L,
    nchain = 1L,
    verbose = FALSE,
    seed = 1L
  )$yhat.test
)
fitPartialB <- suppressWarnings(dbarts::bart(
  x.train = xFD,
  y.train = yFD,
  base = 0.9,
  b = 0.5,
  ntree = 5L,
  ndpost = 8L,
  nskip = 8L,
  nchain = 1L,
  verbose = FALSE,
  seed = 1L
))
expect_identical(dbarts:::callName(fitPartialB$call), "bartBT")
expect_identical(
  fitPartialB$yhat.train,
  dbarts::bartBT(
    x.train = xFD,
    y.train = yFD,
    base = 0.9,
    binaryOffset = 0.5,
    ntree = 5L,
    ndpost = 8L,
    nskip = 8L,
    nchain = 1L,
    verbose = FALSE,
    seed = 1L
  )$yhat.train
)
# two names for one formal are still refused: 'x' with x.test leaves nothing
# for it to match
expect_error(
  suppressWarnings(dbarts::bart(
    x.train = xFD,
    y.train = yFD,
    x.test = xFD[1:5, ],
    x = xFD[1:5, ],
    ntree = 5L,
    verbose = FALSE
  )),
  pattern = "mixes BayesTree-style and modern argument names"
)
rm(fitPartialX, fitPartialB)
# a pure modern call is untouched, whichever names it shares with bartBT
modernShared <- dbarts::bart(
  y ~ x1 + x2,
  data = dfFD,
  n.samples = 6L,
  n.burn = 4L,
  n.trees = 5L,
  n.chains = 1L,
  n.threads = 1L,
  k = 2,
  sigest = 1,
  verbose = FALSE
)
expect_identical(dbarts:::callName(modernShared$call), "bart")
rm(purePositional, pureWarnings, modernShared, expectedSpelling)

# --- a plain bart(x, y) with no BayesTree spelling is fit HERE, silently,
# at the MODERN defaults (75 trees, not 0.9-34's 200) ---
expect_identical(
  length(warningsOf(
    fitPlain <- dbarts::bart(xFD, yFD, samplerOnly = TRUE, verbose = FALSE)
  )),
  0L
)
expect_equal(fitPlain$control@n.trees, 75L)
expect_equal(
  dbarts::bartBT(xFD, yFD, sampleronly = TRUE, verbose = FALSE)$control@n.trees,
  200L
)

# --- the positional guard: 0.9-x's fourth positional argument was sigest,
# this one's is subset ---
expect_error(
  dbarts::bart(xFD, yFD, xFD[1:5, ], 1.0),
  pattern = "at most three positional arguments"
)
expect_error(
  dbarts::bart(xFD, yFD, xFD[1:5, ], 1.0),
  pattern = "bartBT"
)
# three positional arguments are the modern signature's own and are fine
expect_inherits(
  do.call(dbarts::bart, c(list(xFD, yFD, xFD[1:5, ]), modernFD)),
  "bart"
)
# a wrapper forwarding its dots after three positional arguments is judged
# by what the dots hold, not by the '...' symbol in its call: empty or named
# dots pass, an unnamed fourth value is refused however many wrappers
# forward it
xtFD <- xFD[1:5, ]
wrap3FD <- function(...) {
  dbarts::bart(
    xFD,
    yFD,
    xtFD,
    samplerOnly = TRUE,
    n.threads = 1L,
    verbose = FALSE,
    ...
  )
}
expect_inherits(wrap3FD(), "dbartsSampler")
expect_inherits(wrap3FD(n.trees = 12L, n.chains = 1L), "dbartsSampler")
wrapFormalsFD <- function(f, d, t, ...) {
  dbarts::bart(
    f,
    d,
    t,
    samplerOnly = TRUE,
    n.threads = 1L,
    verbose = FALSE,
    ...
  )
}
expect_inherits(wrapFormalsFD(xFD, yFD, xtFD, n.trees = 12L), "dbartsSampler")
expect_error(
  dbarts::bart(xFD, yFD, xtFD, 1.0, samplerOnly = TRUE),
  pattern = "at most three positional arguments \\(formula, data, test\\); 4 were"
)
expect_error(
  wrap3FD(1.0),
  pattern = "at most three positional arguments \\(formula, data, test\\); 4 were"
)
wrapTwiceFD <- function(...) wrap3FD(...)
expect_error(
  wrapTwiceFD(1.0),
  pattern = "at most three positional arguments \\(formula, data, test\\); 4 were"
)

# --- '...' carries only registry names; anything else is a caller mistake ---
expect_error(
  do.call(dbarts::bart, c(list(xFD, yFD, zzzznotarg = 1), modernFD)),
  pattern = "unused argument 'zzzznotarg'"
)
expect_error(
  dbarts::dbartsControl(zzzznotarg = 1),
  pattern = "unused argument 'zzzznotarg'"
)
expect_error(
  dbarts::xbart(xFD, yFD, zzzznotarg = 1),
  pattern = "unused argument 'zzzznotarg'"
)

# rngSeed IS a registry name: accepted as seed, once-warned, and the value
# is used rather than dropped
resetWarnKey("tombstone.rngSeed.bart")
seedWarnings <- character(0L)
fitRngSeed <- withCallingHandlers(
  do.call(
    dbarts::bart,
    c(list(xFD, yFD, rngSeed = 77L, samplerOnly = TRUE), modernFD)
  ),
  warning = function(w) {
    seedWarnings <<- c(seedWarnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_equal(length(seedWarnings), 1L)
expect_equal(fitRngSeed$control@seed, 77L)
resetWarnKey("tombstone.rngSeed.dbartsControl")
expect_equal(
  suppressWarnings(dbarts::dbartsControl(rngSeed = 88L))@seed,
  88L
)

# --- sigest is the creation-time estimate everywhere ---
expect_true("sigest" %in% names(formals(dbarts::dbarts)))
expect_true("sigest" %in% names(formals(dbarts::dbartsSpec)))
sigControl <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)
expect_equal(
  dbarts::dbarts(
    xFD,
    yFD,
    control = sigControl,
    sigest = 1.25,
    n.trees = 5L
  )$data@sigma,
  1.25
)
resetWarnKey("tombstone.sigma.dbarts")
sigmaWarnings <- character(0L)
sigmaSampler <- withCallingHandlers(
  dbarts::dbarts(xFD, yFD, control = sigControl, sigma = 1.25, n.trees = 5L),
  warning = function(w) {
    sigmaWarnings <<- c(sigmaWarnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_equal(length(sigmaWarnings), 1L)
expect_equal(sigmaSampler$data@sigma, 1.25)
expect_error(
  dbarts::dbarts(
    xFD,
    yFD,
    control = sigControl,
    sigma = 1.25,
    sigest = 2.0,
    n.trees = 5L
  ),
  pattern = "supply one"
)

# --- hurdle tokens: one spelling at the front door, none at dbarts() ---
expect_error(
  dbarts::dbarts(xFD, abs(yFD), family = "hurdle.lognormal"),
  pattern = "bart\\(x, y, family = \"hurdle.lognormal\"\\)"
)
# "twopart" was never a spelling on either door: unrecognized, refused
# through match.arg; dbarts()'s message lists only the tokens dbarts() takes,
# so it does not offer "hurdle.lognormal", which it refuses
twopartMsgFD <- tryCatch(
  dbarts::dbarts(xFD, abs(yFD), family = "twopart"),
  error = function(e) conditionMessage(e)
)
expect_true(grepl("'family' should be one of", twopartMsgFD, fixed = TRUE))
expect_false(grepl("hurdle.lognormal", twopartMsgFD, fixed = TRUE))
expect_error(
  do.call(
    dbarts::bart,
    c(list(xFD, abs(yFD), family = "twopart"), modernFD)
  ),
  pattern = "hurdle.lognormal"
)
expect_false("twopart" %in% eval(formals(dbarts::dbarts)[["family"]]))
expect_false(
  "hurdle.lognormal" %in% eval(formals(dbarts::dbarts)[["family"]])
)
expect_false("twopart" %in% eval(formals(dbarts::bart)[["family"]]))
expect_true(
  "hurdle.lognormal" %in% eval(formals(dbarts::bart)[["family"]])
)

# --- a fit saved by dbarts 0.9-x is refused by name ---
# Built by hand from 0.9-x's own per-chain shape: an object of its
# dbartsState class, and the same field names with no class at all, since a
# class definition this version no longer carries leaves only the attribute
# behind on a loaded object. Neither has a format field - the whole version
# test. The fit object is otherwise a live one, so the refusal has to come
# from the state and not from a missing slot.
legacyChain <- list(
  fit.tree = matrix(0.0, 1L, 1L),
  fit.total = numeric(1L),
  sigma = 1.0,
  runningTime = 0.0,
  trees = "",
  treeFits = numeric(1L),
  savedTrees = NULL
)
legacyState <- list(legacyChain)
legacyStateClassed <- list(structure(legacyChain, class = "dbartsState"))

stateFit <- do.call(
  dbarts::bart,
  c(list(xFD, yFD, keepTrees = TRUE, keepSampler = TRUE), modernFD)
)
stateFit$fit$storeState()
for (fixture in list(legacyState, legacyStateClassed)) {
  expect_error(
    stateFit$fit$setState(fixture),
    pattern = "saved by dbarts 0.9-x"
  )
}
# an object that is no state under ANY version is a type error, not a
# misdiagnosed 0.9-x fit
for (notAState in list(list(), list(1, 2), "nope", 1:3)) {
  notAStateMsg <- tryCatch(
    stateFit$fit$setState(notAState),
    error = function(e) conditionMessage(e)
  )
  expect_true(grepl("bartcoreState", notAStateMsg, fixed = TRUE))
  expect_false(grepl("0.9-x", notAStateMsg, fixed = TRUE))
}
# and through the re-creation branch getPointer takes after a load, which
# is what predict on a restored 0.9-x fit reaches: a round trip through
# serialization leaves the engine pointer dead, exactly as a save/load does
reloaded <- unserialize(serialize(stateFit, NULL))
reloaded$fit$state <- legacyStateClassed
expect_error(
  predict(reloaded, xFD[1:3, ]),
  pattern = "refit with this version"
)

# a whole fit saved by 0.9-x, as a load leaves it: the data object lacks the
# slots this version added (0.9-34's has no 'counts'), which is how the
# object is told. Verified against a real 0.9-34 fit, whose predict, trees
# and plotTree all read the slot errors this replaces; no 0.9-34 file is
# shipped, so the shape is made by taking the attribute off.
expect_false(dbarts:::isSavedBy09x(
  stateFit$fit$data,
  stateFit$fit$model,
  stateFit$fit$control
))
savedFit <- unserialize(serialize(stateFit, NULL))
savedData <- savedFit$fit$data
attr(savedData, "counts") <- NULL
assign("dataHeld", savedData, envir = as.environment(savedFit$fit))
expect_true(dbarts:::isSavedBy09x(savedFit$fit$data))
savedMsg <- "saved by dbarts 0.9-x; dbarts 1.0-0 cannot read it, so refit it"
expect_error(predict(savedFit, xFD[1:3, ]), pattern = savedMsg)
expect_error(extract(savedFit, type = "trees"), pattern = savedMsg)
expect_error(plotTree(savedFit), pattern = savedMsg)
expect_error(plotTree(savedFit$fit), pattern = savedMsg)
expect_error(
  dbarts::pdbart(savedFit, xind = 1L, levs = list(c(0.2, 0.8)), pl = FALSE),
  pattern = savedMsg
)
expect_error(
  dbarts::pd2bart(
    savedFit,
    xind = 1:2,
    levs = list(c(0.2, 0.8), c(0.2, 0.8)),
    pl = FALSE
  ),
  pattern = savedMsg
)
expect_error(
  dbarts::pdbart(savedFit$fit, xind = 1L, levs = list(c(0.2, 0.8)), pl = FALSE),
  pattern = "sampler was saved by dbarts 0.9-x"
)
# the test reads the model and the control as well as the data: a fit whose
# model or control lacks a slot 0.9-x's lacked is refused, and one of a later
# release's added slots would not matter, as the list is fixed
for (sampleSlot in list(c("model", "leaf.prior"), c("control", "seed"))) {
  slotFit <- unserialize(serialize(stateFit, NULL))
  slotObject <- get(sampleSlot[1L], as.environment(slotFit$fit))
  attr(slotObject, sampleSlot[2L]) <- NULL
  assign(sampleSlot[1L], slotObject, envir = as.environment(slotFit$fit))
  expect_error(predict(slotFit, xFD[1:3, ]), pattern = savedMsg)
}
expect_false(dbarts:::isSavedBy09x(
  structure(stateFit$fit$control, extraSlotOfALaterRelease = 1)
))
rm(slotFit, slotObject, sampleSlot)
# what the saved arrays alone answer still answers
expect_identical(dim(predict(savedFit)), dim(stateFit$yhat.train))
# and the live fit is never taken for one
expect_identical(dim(predict(stateFit, xFD[1:3, ])), c(40L, 3L))
# the sampler's own methods, reached through `$`: a saved sampler carries
# 0.9-x's closures or falls through to this version's, and both failed on a
# missing symbol or slot before; every method name is refused by name, and
# the fields 0.9-x had read as they did
savedSamplerMsg <- "sampler was saved by dbarts 0.9-x; dbarts 1.0-0 cannot read"
savedSampler <- savedFit$fit
expect_error(savedSampler$run(1L, 2L), pattern = savedSamplerMsg)
expect_error(savedSampler$copy(), pattern = savedSamplerMsg)
expect_error(savedSampler$getTrees(), pattern = savedSamplerMsg)
expect_error(
  savedSampler$predict(xFD[1:3, ]),
  pattern = savedSamplerMsg
)
expect_error(savedSampler$setResponse(yFD), pattern = savedSamplerMsg)
# print of a saved sampler shows what 0.9-x showed, its name and its call,
# and the refit sentence as a note
samplerPrintMsgs <- character()
samplerPrintOut <- withCallingHandlers(
  capture.output(samplerPrintValue <- print(savedSampler)),
  message = function(m) {
    samplerPrintMsgs <<- c(samplerPrintMsgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
expect_identical(samplerPrintOut[1L], "dbarts sampler")
expect_true(grepl("^  call: ", samplerPrintOut[2L]))
expect_identical(length(samplerPrintMsgs), 1L)
expect_true(grepl(
  paste0("^Note: this ", savedSamplerMsg),
  samplerPrintMsgs
))
rm(samplerPrintOut, samplerPrintMsgs, samplerPrintValue)

# a data object or a control saved by 0.9-x, lacking the slots this version
# added, is refused in one sentence at every door that takes one, and a live
# one is not
oldData <- dbarts::dbartsData(xFD, yFD)
attr(oldData, "counts") <- NULL
oldControl <- dbarts::dbartsControl(n.threads = 1L)
attr(oldControl, "seed") <- NULL
oldDataMsg <- "data object was saved by dbarts 0.9-x"
oldControlMsg <- "control was saved by dbarts 0.9-x"
quickOld <- list(
  n.trees = 3L,
  n.samples = 3L,
  n.burn = 2L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
expect_error(do.call(dbarts::bart, c(list(oldData), quickOld)), oldDataMsg)
expect_error(dbarts::dbarts(oldData), oldDataMsg)
expect_error(dbarts::xbart(oldData, n.reps = 1L, n.threads = 1L), oldDataMsg)
expect_error(dbarts::dbartsData(oldData), oldDataMsg)
expect_error(dbarts::dbartsSpec(oldData), oldDataMsg)
expect_error(model.frame(oldData), oldDataMsg)
expect_error(print(oldData), oldDataMsg)
expect_error(print(oldControl), oldControlMsg)
expect_error(
  dbarts::bart(xFD, yFD, control = oldControl, n.trees = 3L),
  oldControlMsg
)
expect_error(
  dbarts::dbarts(xFD, yFD, control = oldControl),
  oldControlMsg
)
expect_error(
  dbarts::xbart(xFD, yFD, control = oldControl, n.reps = 1L),
  oldControlMsg
)
liveSampler <- dbarts::dbarts(
  xFD,
  yFD,
  n.trees = 3L,
  control = dbarts::dbartsControl(n.threads = 1L)
)
expect_error(liveSampler$setData(oldData), oldDataMsg)
expect_error(liveSampler$setControl(oldControl), oldControlMsg)
expect_error(
  dbarts::bartBT(oldData, ntree = 3L, nskip = 2L, ndpost = 3L),
  oldDataMsg
)
expect_silent(capture.output(print(dbarts::dbartsData(xFD, yFD))))
# the same refusals from objects a 0.9-34 session saved: its data object,
# control and model, which the strip above only imitates
saved09 <- readRDS("fixtures/saved-0.9-34.rds")
expect_error(print(saved09$data), oldDataMsg)
expect_error(print(saved09$control), oldControlMsg)
expect_error(print(saved09$model), "model was saved by dbarts 0.9-x")
expect_error(
  liveSampler$setModel(saved09$model),
  "model was saved by dbarts 0.9-x, which dbarts 1.0-0 cannot read; create"
)
expect_error(liveSampler$setData(saved09$data), oldDataMsg)
expect_error(liveSampler$setControl(saved09$control), oldControlMsg)
# the spec door takes a control as dbarts() does
expect_error(
  dbarts::dbartsSpec(dbarts::dbartsData(xFD, yFD), control = saved09$control),
  oldControlMsg
)
expect_error(
  dbarts::dbartsSpec(dbarts::dbartsData(xFD, yFD), control = oldControl),
  oldControlMsg
)
expect_error(
  dbarts::dbartsSpec(saved09$data, control = dbarts::dbartsControl()),
  oldDataMsg
)
rm(saved09)
rm(oldData, oldControl, liveSampler, quickOld)
# print of a saved fit shows its call and the refit sentence as a note
savedPrintOut <- character()
savedPrintMsgs <- character()
savedPrintValue <- withCallingHandlers(
  {
    savedPrintOut <- capture.output(res <- print(savedFit))
    res
  },
  message = function(m) {
    savedPrintMsgs <<- c(savedPrintMsgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
expect_true(any(grepl("^Call:", savedPrintOut)))
expect_identical(length(savedPrintMsgs), 1L)
expect_true(grepl(paste0("^Note: this fit was ", savedMsg), savedPrintMsgs))
expect_identical(savedPrintValue, savedFit)
rm(savedPrintOut, savedPrintMsgs, savedPrintValue)
# a fit saved by 0.9-x without its trees prints the family 0.9-x's draws imply,
# not a blank line: no family element, and a sigma, is a gaussian fit
noFamily <- unserialize(serialize(stateFit, NULL))
noFamily$family <- NULL
noFamily$fit <- NULL
noFamily$sigma <- c(1, 1)
expect_true(any(
  capture.output(print(noFamily)) == "family: gaussian"
))
noFamily$sigma <- NULL
expect_true(any(
  capture.output(print(noFamily)) == "family: probit"
))
rm(noFamily)
expect_true(inherits(savedSampler$data, "dbartsData"))
expect_true(inherits(savedSampler$control, "dbartsControl"))
expect_true(inherits(savedSampler$model, "dbartsModel"))
# a sampler of this version is not touched by the check
expect_identical(
  dim(dbarts:::dataPredictors(stateFit$fit$copy()$data)),
  dim(dbarts:::dataPredictors(stateFit$fit$data))
)
expect_identical(
  capture.output(print(stateFit))[1L],
  capture.output(print(unserialize(serialize(stateFit, NULL))))[1L]
)
rm(savedFit, savedData, savedMsg, savedSampler, savedSamplerMsg)

# --- a 0.9-x call with no BayesTree name runs here, and the first one in a
# session says so with a classed message, not a warning ---
messagesOf <- function(expr) {
  seen <- list()
  withCallingHandlers(
    expr,
    message = function(m) {
      seen[[length(seen) + 1L]] <<- m
      invokeRestart("muffleMessage")
    }
  )
  seen
}
defaultsKey <- dbarts:::frontDoorDefaultsKey
defaultsKeyOnEntry <- dbarts:::onceWarnState[[defaultsKey]]

resetWarnKey(defaultsKey)
seenFormula <- messagesOf(
  do.call(dbarts::bart, c(list(y ~ x1 + x2 + x3, dfFD), modernFD))
)
expect_identical(length(seenFormula), 0L)

seenFirst <- messagesOf(do.call(dbarts::bart, c(list(xFD, yFD), modernFD)))
expect_identical(length(seenFirst), 1L)
expect_inherits(seenFirst[[1L]], "dbartsFrontDoorMessage")
expect_true(grepl("'bartBT'", conditionMessage(seenFirst[[1L]]), fixed = TRUE))
seenSecond <- messagesOf(do.call(dbarts::bart, c(list(xFD, yFD), modernFD)))
expect_identical(length(seenSecond), 0L)

# a call made from package code is the package author's to change
resetWarnKey(defaultsKey)
packageFrame <- new.env(parent = asNamespace("stats"))
packageFrame$args <- c(list(xFD, yFD), modernFD)
seenPackage <- messagesOf(
  eval(quote(do.call(dbarts::bart, args)), packageFrame)
)
expect_identical(length(seenPackage), 0L)

# bart2's own warning already names the change, so its forward is quiet
resetWarnKey(defaultsKey)
resetWarnKey("tombstone.bart2")
seenAlias <- messagesOf(suppressWarnings(
  do.call(dbarts::bart2, c(list(xFD, yFD), modernFD))
))
expect_identical(length(seenAlias), 0L)
warnState <- dbarts:::onceWarnState
warnState[[defaultsKey]] <- defaultsKeyOnEntry

rm(
  nFD,
  xFD,
  yFD,
  linFD,
  dfFD,
  modernFD,
  legacyFD,
  fitModern,
  fitAlias,
  fitLegacy,
  fitShim,
  fitShim2,
  fitPlain,
  fitRngSeed,
  sigControl,
  sigmaSampler,
  stateFit,
  reloaded,
  legacyChain,
  legacyState,
  legacyStateClassed,
  notAStateMsg,
  aliasWarnings,
  shimWarnings,
  seedWarnings,
  sigmaWarnings,
  twopartMsgFD,
  messagesOf,
  defaultsKey,
  defaultsKeyOnEntry,
  seenFormula,
  seenFirst,
  seenSecond,
  packageFrame,
  seenPackage,
  seenAlias,
  warnState
)

# argument checks on bart's own surface
set.seed(17L)
d.fd <- data.frame(x = runif(40L))
d.fd$y <- d.fd$x + rnorm(40L, 0, 0.1)
smallFit <- function(...) {
  bart(
    y ~ x,
    data = d.fd,
    n.trees = 5L,
    n.samples = 10L,
    n.burn = 10L,
    n.threads = 1L,
    verbose = FALSE,
    ...
  )
}

# combineChains is refused by name, as keepTrees is; a number is read as
# as.logical reads it, as 0.9-34's bart2 read one
for (value in list(NA, "yes", c(TRUE, FALSE))) {
  expect_error(
    smallFit(combineChains = value),
    pattern = "'combineChains' must be TRUE or FALSE"
  )
}
expect_identical(
  dim(smallFit(n.chains = 2L, combineChains = 0)$yhat.train),
  dim(smallFit(n.chains = 2L, combineChains = FALSE)$yhat.train)
)
expect_identical(
  dim(smallFit(n.chains = 2L, combineChains = 1)$yhat.train),
  dim(smallFit(n.chains = 2L, combineChains = TRUE)$yhat.train)
)

# keepCall = FALSE stores no call, as a base R fit without one has none
fit.noCall <- smallFit(n.chains = 1L, keepCall = FALSE)
expect_null(fit.noCall$call)
expect_false(any(grepl("Call", capture.output(summary(fit.noCall)))))
expect_false(any(grepl("Call", capture.output(print(fit.noCall)))))
expect_error(update(fit.noCall, n.trees = 3L), pattern = "call component")
# a fit saved with the earlier placeholder call NULL() reads as having none
fit.placeholder <- fit.noCall
fit.placeholder$call <- call("NULL")
expect_null(getCall(fit.placeholder))
expect_error(update(fit.placeholder, n.trees = 3L), pattern = "call component")
expect_false(any(grepl("Call", capture.output(summary(fit.placeholder)))))
rm(fit.placeholder)
# no fit made with keepCall = FALSE carries 'call', whatever its family
set.seed(18L)
d.fam <- data.frame(x = runif(40L))
d.fam$k <- factor(sample(c("a", "b", "c"), 40L, TRUE))
d.fam$o <- factor(d.fam$k, ordered = TRUE)
d.fam$cnt <- rpois(40L, 2)
d.fam$z <- ifelse(d.fam$x < 0.3, 0, exp(d.fam$x))
familyFit <- function(formula, ...) {
  bart(
    formula,
    data = d.fam,
    keepCall = FALSE,
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    ...
  )
}
fits.noCall <- list(
  familyFit(k ~ x),
  familyFit(o ~ x),
  familyFit(cnt ~ x, family = "nbinom"),
  bart(
    d.fam["x"],
    d.fam$z,
    family = "hurdle.lognormal",
    keepCall = FALSE,
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  fit.noCall
)
for (fit in fits.noCall) {
  expect_false("call" %in% names(fit))
  expect_null(getCall(fit))
}
rm(d.fam, familyFit, fits.noCall, fit)

# k = chi() forwarded through a wrapper's dots resolves in the prior
# vocabulary, as it does written directly
wrapper <- function(...) smallFit(n.chains = 1L, seed = 3L, ...)
expect_identical(
  wrapper(k = chi(1.5, 2))$k,
  smallFit(n.chains = 1L, seed = 3L, k = chi(1.5, 2))$k
)

# a multi-chain fit kept without its trees has only each chain's current
# trees, which are no draws to predict from
fit.noTrees <- smallFit(n.chains = 2L, keepSampler = TRUE, keepTrees = FALSE)
expect_error(
  predict(fit.noTrees, d.fd[1:3, ]),
  pattern = "predict requires the fit's saved trees; refit with keepTrees = TRUE"
)

rm(d.fd, smallFit, value, fit.noCall, wrapper, fit.noTrees)


# A front door called through an alias forwards its arguments as when called
# by name.
aliasFrame <- data.frame(y = rnorm(30L), x = runif(30L))
fn <- bart
aliasFit <- suppressMessages(fn(
  y ~ .,
  data = aliasFrame,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  n.trees = 5L,
  n.threads = 1L,
  verbose = FALSE
))
expect_true(inherits(aliasFit, "bart"))
call <- dbarts
expect_true(inherits(call(y ~ ., aliasFrame), "dbartsSampler"))
rm(aliasFrame, fn, aliasFit, call)
