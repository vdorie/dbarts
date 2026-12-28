# The flat C API (inst/include/dbarts/dbarts.h): compiles a small consumer
# against the installed headers, resolves every entry point through
# R_GetCCallable as a LinkingTo package would, and drives the
# conditional-sampling workout stan4bart performs. Skips wherever the
# consumer cannot be compiled.

source(
  system.file("common", "capiConsumer.R", package = "dbarts"),
  local = TRUE
)
source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

consumer <- compileCapiConsumer("capi", "the C API consumer")
if (!is.null(consumer$skip)) {
  exit_file(consumer$skip)
}
consumerSource <- consumer$consumerSource
includeDir <- consumer$includeDir
dll <- consumer$dll
CALL <- consumer$CALL

# the signature token, resolved BOTH ways: through the stubs and through the
# raw R_GetCCallable canary, which is the un-stubbed per-symbol path a consumer
# that declines DBARTS_USE_STUBS still relies on. The two must agree, and the
# installed library must carry the token this consumer compiled against - the
# only runtime signal that separates a stale consumer binary from a fresh one
# while the version constants stay put.
hashes <- CALL("capi_hash")
expect_true(hashes$raw.agrees)
expect_true(hashes$matches.header)
# and the token really moved on each re-signing: these are the literals the
# pre-reshape header and the post-reshape header baked, so a token blind to
# either change would still read one of them
expect_false(identical(hashes$text, "0x1a911c00bb26dcd7"))
expect_false(identical(hashes$text, "0xcd88efcd67de55d7"))
# the layout-blind token, back when the fold covered the entry-point signatures
# alone: a token that still could not see a struct's layout, an ABI enumerator
# or the callback's parameters would read this one
expect_false(identical(hashes$text, "0x85bd1ef04beb3848"))
# the token the header baked before dbarts_sampler_predict took a thread
# count: a signature that gained a parameter must move it
expect_false(identical(hashes$text, "0x6c9776ae1197e8f5"))
# the token before the freeze slice: the family enum, the four get renames,
# the widened printEvery and printTrees' useLiveTrees all moved it
expect_false(identical(hashes$text, "0x66d33f1613892406"))
# the token before the shape freeze: seven void setters became int, getTrees
# and printTrees took the forest index second, and setForestBasis renamed its
# basis parameter, so a token blind to a return type, an argument order or a
# parameter name would still read this one
expect_false(identical(hashes$text, "0x0939c0224353505b"))
# the token before dbarts_drawLatents' ordinal threshold parameter was renamed
# off the split-candidate grid's spelling: a parameter rename is an ABI
# acknowledgment here, so a token blind to one would still read this
expect_false(identical(hashes$text, "0x5a32aa4cd3872d55"))
# the token from the first half of that rename, when only the threshold vector
# itself had moved and its length still spelled numCutpoints: a token blind to
# one parameter of a signature would still read this
expect_false(identical(hashes$text, "0xc4a2d83f6050bb1f"))
# the token before dbarts_column_type gained its ordered-factor enumerator: an
# appended enumerator moves it, which is what makes the enumerator list the
# place a new column kind is declared
expect_false(identical(hashes$text, "0xb6c0e97dc0688991"))
# the token before dbarts_predictor_source gained its code channel: an
# appended field moves it, since the fold carries each struct's size
expect_false(identical(hashes$text, "0xe14b499a84f501d2"))
# and again when the code channel gained the width that bounds it: a second
# appended field moves the same size the first did
expect_false(identical(hashes$text, "0x37288e7c56449b34"))
# and again when dbarts_results LOST two fields: a pre-1.0-0 removal shifts
# every field below it and shrinks the struct, both of which the fold sees
expect_false(identical(hashes$text, "0xca7b56a64c812b8d"))
# the token the header baked while it still declared the four SEXP entries and
# the twenty other entries this release trims: half the surface leaving is what
# the signature half of the fold sees, and the callback's parameter list and
# dbarts_forest_calibration's layout leaving the fold is what the rest sees
expect_false(identical(hashes$text, "0x616ffcda8c947777"))
# the token before the per-draw callback: one entry added to the surface and
# one struct added to the layout fold, so a token blind to either half would
# still read this
expect_false(identical(hashes$text, "0xab4909b71853c7df"))
# the token before the multinomial run and predict: two accessors appended to
# the surface and the draw struct's numReportedLocations renamed, so a token
# blind to an appended entry or a field name would still read this
expect_false(identical(hashes$text, "0x6380bf095d5cae3f"))
# the token before the nbinom shape fields: two struct fields renamed, which only
# the by-name layout fold sees
expect_false(identical(hashes$text, "0xa7415a6f1bcc93c3"))
# the token before the swap entries' status took names: a fourth enumerator
# list joined the fold with no signature moving, so a token that folded only
# the lists it already knew would still read this
expect_false(identical(hashes$text, "0xa33182bf349aa60d"))
# the token before the sweep hook: one entry, a parameter, two enum lists
# (the statuses and the draw channels) with DBARTS_DRAW_ALL, the chain
# view's layout and operations, both callback types' text and the draw's
# latents joined the fold
expect_false(identical(hashes$text, "0xa84b67742536fbc4"))
# the tokens of this header with one parameter retyped at the same width: the
# sweep hook's isBurnIn unsigned, the view's setOffset taking a non-const
# offset, the draw callback a non-const draw. A token blind to a callback's
# or an operation's parameter list would read one of these
expect_false(identical(hashes$text, "0xc1495bdaac5b47be"))
expect_false(identical(hashes$text, "0x7b31291d7b8c0128"))
expect_false(identical(hashes$text, "0x40d60efc77c79b00"))
# and this header's with DBARTS_DRAW_ALL naming channels past the list's
expect_false(identical(hashes$text, "0x392cdda1d6bcba23"))
# the token before DBARTS_DRAW_ALL was the channel list's own flags
expect_false(identical(hashes$text, "0x2f7fe00e6d31f2df"))
# the token before the statuses carried their words, which it now folds
expect_false(identical(hashes$text, "0x7220b30db0d94fd4"))
# the token before the compiled fit callback: its type's text and its
# result's layout joined the fold
expect_false(identical(hashes$text, "0x69badf29e16961a9"))
# this header's with the fit callback's result taken const: a token blind to
# that type's parameter list would read it
expect_false(identical(hashes$text, "0x68dd56c5fa1d1b78"))
# the token before the chain view's shared level move: an operation appended
# to the view moves both its operations' text and its layout
expect_false(identical(hashes$text, "0xf41da14c3deb350d"))
# the token before every entry returned a status, C could create a sampler and
# one struct held a sampler's facts
expect_false(identical(hashes$text, "0x8a9c14b4c33496fb"))
# the token before the test rows' offset had a setter of its own
expect_false(identical(hashes$text, "0xf404e061e14933f0"))
# and it does NOT move for doc text outside what it folds, which the token
# cannot see
expect_identical(hashes$text, "0xa98a2da7432e23b4")

# the two version components did NOT move: no version of this API has shipped,
# so whatever they read at the first release becomes the initial contract, and
# the hash above is what acknowledges a pre-release change
versions <- CALL("capi_versions")
expect_equal(versions, c(1L, 0L))

# the enum round trip: this consumer's compiled-in dbarts_family numbering
# agrees with the installed header's, in header (not alphabetical) order
familyConstants <- CALL("capi_family_constants")
expect_equal(unname(familyConstants), 0:8)
# and the statuses, by name, each with its words
statusConstants <- CALL("capi_status_constants")
expect_identical(
  statusConstants,
  c(
    DBARTS_OK = 0L,
    DBARTS_SCALE_KEPT = 1L,
    DBARTS_STOPPED = 2L,
    DBARTS_UNSUPPORTED = -1L,
    DBARTS_INVALID_ARGUMENT = -2L,
    DBARTS_OUT_OF_MEMORY = -3L,
    DBARTS_INTERRUPTED = -4L,
    DBARTS_CALLBACK_FAILED = -5L,
    DBARTS_FAILED = -6L,
    DBARTS_NOT_FINITE = -7L
  )
)
statusWords <- vapply(
  statusConstants,
  function(status) CALL("capi_status_string", status),
  ""
)
expect_false(anyDuplicated(statusWords) > 0L)
expect_false("unknown status" %in% statusWords)
expect_identical(CALL("capi_status_string", -99L), "unknown status")
# DBARTS_R_CHECK raises a status the thread's record does not hold in the
# status's words, and an interrupt as R's own condition
expect_identical(
  tryCatch(CALL("capi_raise_status", -3L), error = conditionMessage),
  "out of memory"
)
expect_identical(
  tryCatch(CALL("capi_raise_status", -4L), interrupt = class),
  c("interrupt", "condition")
)

# what the header says of messages, which package authors read
headerText <- readLines(file.path(includeDir, "dbarts", "dbarts.h"))
headerText <- paste(
  sub("^ *///<? ?", "", grep("^ *///", headerText, value = TRUE)),
  collapse = " "
)
for (sentence in c(
  "Run-end messages count chains and sweeps from 1; indices count from 0.",
  paste(
    "During a run, numSavedSamples counts the draws stored before the run;",
    "the run's draws are counted once it returns."
  )
)) {
  found <- gregexpr(sentence, headerText, fixed = TRUE)[[1L]]
  expect_true(length(found) == 1L && found > 0L, info = sentence)
}
rm(statusWords, headerText, sentence, found)

set.seed(0)
n <- 150L
p <- 4L
x <- matrix(runif(n * p), n, p)
y <- 2 + x[, 1L] + 0.5 * sin(4 * x[, 2L]) + rnorm(n, 0, 0.4)
x.test <- matrix(runif(20L * p), 20L, p)

nSamples <- 7L
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 99L
)
# THE HANDLE of a sampler built in R is read out of the object's own external
# pointer, which is what every ptr below is - so the R object has to stay
# reachable for as long as the C side holds one, and a fresh sampler is a fresh
# dbarts() call.
spec <- dbarts(x, y, test = x.test, control = control, n.trees = 25L)

# queries and a run into caller-owned buffers
ptr1 <- spec$getPointer()
expect_equal(
  CALL("capi_info", ptr1),
  list(
    numObservations = n,
    numPredictors = p,
    numTestObservations = 20L,
    numChains = 1L,
    numForests = 1L,
    numSavedSamples = 0L,
    numFittedValuesPerObservation = 1L,
    numVariableCountForests = 1L,
    family = familyConstants[["gaussian"]],
    kIsSampled = 0L,
    usesDart = 0L,
    usesVarianceForest = 0L,
    usesStudentResidual = 0L,
    numTrees = 25L
  )
)

CALL("capi_sample_trees_from_prior", ptr1)
r1 <- CALL("capi_run", ptr1, 5L, nSamples, TRUE, TRUE)
expect_equal(length(r1$sigma), as.integer(nSamples))
expect_true(all(is.finite(r1$sigma)) && all(r1$sigma > 0))
expect_equal(length(r1$train), n * nSamples)
expect_true(all(is.finite(r1$train)))
expect_equal(length(r1$test), 20L * nSamples)
expect_equal(length(r1$varcount), p * nSamples)
expect_true(all(colSums(matrix(r1$varcount, p)) > 0))
# training fits are on the response scale
expect_true(abs(mean(r1$train) - mean(y)) < 1)

# a seeded single-chain sampler reproduces bitwise across creations
spec2 <- dbarts(x, y, test = x.test, control = control, n.trees = 25L)
ptr2 <- spec2$getPointer()
CALL("capi_sample_trees_from_prior", ptr2)
r2 <- CALL("capi_run", ptr2, 5L, nSamples, TRUE, TRUE)
expect_identical(r1, r2)

# a results struct whose size was never set, or is one no release's had, is
# refused rather than passed over, which would leave the caller's buffers
# unwritten under a success. The struct is a size and nine pointers.
ptrSize <- dbarts(x, y, control = control, n.trees = 25L)$getPointer()
runSized <- function(size) {
  tryCatch(CALL("capi_run_sized", ptrSize, size), error = conditionMessage)
}
resultsSize <- 10L * .Machine$sizeof.pointer
expect_null(runSized(resultsSize))
expect_identical(
  runSized(0L),
  paste0(
    "dbarts_sampler_run: results.structSize is 0 - set it to ",
    "sizeof(dbarts_results) (e.g. dbarts_results s = DBARTS_RESULTS_INIT)"
  )
)
expect_identical(
  runSized(resultsSize - 1L),
  paste(
    "dbarts_sampler_run: structSize",
    resultsSize - 1L,
    "is smaller than any dbarts_results"
  )
)
# a raised status whose words the record lacks, the record being of another
# failure, is raised in its own
expect_identical(
  tryCatch(CALL("capi_raise_status", -3L), error = conditionMessage),
  "out of memory"
)
rm(ptrSize, runSized, resultsSize)

# the per-observation log-likelihood channel: for a gaussian sampler it must
# equal dnorm(y, train, sigma, log = TRUE) recomputed on the same draws (train
# is n x nSamples, sigma constant within a draw), pairing observation-fastest
specLL <- dbarts(x, y, test = x.test, control = control, n.trees = 25L)
ptrLL <- specLL$getPointer()
CALL("capi_sample_trees_from_prior", ptrLL)
rLL <- CALL("capi_run_loglik", ptrLL, 5L, nSamples)
expect_equal(length(rLL$loglik), n * nSamples)
expectedLL <- dnorm(
  rep(y, times = nSamples),
  rLL$train,
  rep(rLL$sigma, each = n),
  log = TRUE
)
expect_equal(rLL$loglik, expectedLL, tolerance = 1e-12)

# THE PER-DRAW CALLBACK. A registered C observer fires once per RECORDED draw
# per chain: five burn-in sweeps produce no call, so the count is nSamples and
# not nSamples + 5, and the draw indices run 0, 1, ... within the chain. The
# consumer's status word is how it reports a disagreement - a callback cannot
# raise - so a nonzero sum here is a malformed draw, not a failed comparison.
specDraw <- dbarts(x, y, test = x.test, control = control, n.trees = 25L)
ptrDraw <- specDraw$getPointer()
CALL("capi_draw_reset", -1L)
CALL("capi_set_draw_callback", ptrDraw, TRUE)
rDraw <- CALL("capi_run", ptrDraw, 5L, nSamples, TRUE, TRUE)
drawReport <- CALL("capi_draw_report")
expect_equal(sum(drawReport$calls), as.integer(nSamples))
expect_equal(drawReport$calls[1L], as.integer(nSamples))
expect_equal(drawReport$last.draw.index[1L], nSamples - 1L)
expect_equal(sum(drawReport$status), 0L)
# the library fills structSize with its own sizeof, which for a consumer built
# against this installed header is the size it compiled
expect_equal(drawReport$struct.size, drawReport$expected.struct.size)
expect_equal(drawReport$num.observations, n)
expect_equal(drawReport$num.predictors, p)
expect_equal(drawReport$num.fitted.values.per.observation, 1L)
expect_equal(drawReport$num.variable.count.forests, 1L)
# and the draw the callback saw IS the draw the run recorded
expect_equal(drawReport$last.sigma[1L], rDraw$sigma[nSamples])

# a null function clears: the next run fires nothing
CALL("capi_set_draw_callback", ptrDraw, FALSE)
CALL("capi_draw_reset", -1L)
invisible(CALL("capi_run", ptrDraw, 0L, 3L, TRUE, FALSE))
expect_equal(sum(CALL("capi_draw_report")$calls), 0L)

# and a second registration takes effect on the run after it
CALL("capi_set_draw_callback", ptrDraw, TRUE)
CALL("capi_draw_reset", -1L)
invisible(CALL("capi_run", ptrDraw, 0L, 4L, TRUE, FALSE))
expect_equal(sum(CALL("capi_draw_report")$calls), 4L)

# a positive return STOPS the run at that draw, on purpose: the entry says so
# and nothing is raised, so the caller discards the results
CALL("capi_draw_reset", 2L)
expect_identical(
  CALL("capi_run_plain", ptrDraw, 0L, 6L),
  statusConstants[["DBARTS_STOPPED"]]
)
expect_equal(sum(CALL("capi_draw_report")$calls), 3L)
# a negative one is the callback's failure, which stops it the same way and
# names the chain and the value, but no entry
CALL("capi_draw_reset", 2L)
CALL("capi_draw_stop_status", -1L)
callbackFailure <- "the draw callback for chain 1 returned -1"
expect_identical(
  tryCatch(
    CALL("capi_run_plain", ptrDraw, 0L, 6L),
    error = conditionMessage
  ),
  callbackFailure
)
expect_identical(CALL("capi_last_message"), callbackFailure)
expect_equal(sum(CALL("capi_draw_report")$calls), 3L)
rm(callbackFailure)

# the run drops the saved trees it wrote: of a full store of ten draws, a
# run stopped at its draw 5 overwrote six, and the sampler predicts from the
# four it left, oldest first; what the kept draws hold beside their trees, for
# predict() on a fit, stays with them
CALL("capi_set_tree_storage", ptrDraw, TRUE, 10L)
CALL("capi_draw_reset", -1L)
fullRun <- CALL("capi_run", ptrDraw, 0L, 10L, FALSE, FALSE)
expect_identical(dbarts:::keptDraws(specDraw)["sigma", 1L, ], fullRun$sigma)
predFull <- CALL("capi_predict", ptrDraw, x.test, NULL)
expect_equal(length(predFull), 20L * 10L)
CALL("capi_draw_reset", 5L)
invisible(CALL("capi_run", ptrDraw, 0L, 10L, FALSE, FALSE))
expect_equal(sum(CALL("capi_draw_report")$calls), 6L)
expect_identical(
  CALL("capi_predict", ptrDraw, x.test, NULL),
  predFull[(6L * 20L + 1L):(10L * 20L)]
)
expect_identical(
  dbarts:::keptDraws(specDraw)["sigma", 1L, ],
  fullRun$sigma[7:10]
)
CALL("capi_set_draw_callback", ptrDraw, FALSE)
rm(predFull, fullRun, ptrDraw, specDraw)
invisible(gc(FALSE))

# what a kept draw holds beside its trees is kept of a run that stores no
# results too, so a fit predicts after it as after the same run from R
drawsData <- data.frame(x1 = x[, 1L], x2 = x[, 2L], y = y)
drawsData$level <- factor(
  findInterval(y, quantile(y, 1:2 / 3)) + 1L,
  ordered = TRUE
)
for (keptFormula in list(
  y ~ forest(x1) + forest(x1, basis = x2),
  level ~ x1 + x2
)) {
  keptFits <- lapply(1:2, function(i) {
    suppressMessages(bart(
      keptFormula,
      drawsData,
      n.trees = 5L,
      n.samples = 4L,
      n.burn = 2L,
      n.chains = 2L,
      n.threads = 1L,
      keepTrees = TRUE,
      verbose = FALSE,
      seed = 3L
    ))
  })
  before <- predict(keptFits[[1L]], drawsData)
  invisible(keptFits[[1L]]$fit$run(0L, 3L))
  invisible(CALL("capi_run_plain", keptFits[[2L]]$fit$getPointer(), 0L, 3L))
  after <- predict(keptFits[[1L]], drawsData)
  expect_false(isTRUE(all.equal(after, before)))
  expect_equal(predict(keptFits[[2L]], drawsData), after)
}
rm(drawsData, keptFormula, keptFits, before, after)

# A RAISING callback, on a fresh sampler because a run that stops mid-stream
# is not reused. dbarts_draw_callback admits an R error from an INLINE run -
# one chain here, so every call reaches this thread - and dbarts_sampler_run
# protects itself against the jump: the run stops at the raising draw, the
# entry does NOT return, and the condition reaches R carrying the callback's
# own message.
specRaise <- dbarts(x, y, control = control, n.trees = 25L)
ptrRaise <- specRaise$getPointer()

# registered but idle first, so raising is the only difference between the two
# runs below
CALL("capi_set_raising_callback", ptrRaise, -1L)
invisible(CALL("capi_run_raising", ptrRaise, 0L, 4L))
idleReport <- CALL("capi_raise_report")
expect_equal(idleReport$calls, 4L)
expect_true(idleReport$returned)

CALL("capi_set_raising_callback", ptrRaise, 2L)
expect_error(
  CALL("capi_run_raising", ptrRaise, 0L, 6L),
  "callback refused draw 2"
)
raiseReport <- CALL("capi_raise_report")
# three draws arrived and the sixth never did, and the entry never returned:
# the jump really came out of the middle of the run rather than after it
expect_equal(raiseReport$calls, 3L)
expect_false(raiseReport$returned)

# and the handle survives it. The callback is cleared and the SAME sampler
# runs again - the "a later run or a destroy is safe" half of the contract -
# and the cleared hook fires nothing.
CALL("capi_set_draw_callback", ptrRaise, FALSE)
CALL("capi_draw_reset", -1L)
afterRaise <- CALL("capi_run", ptrRaise, 0L, 3L, TRUE, FALSE)
expect_equal(length(afterRaise$sigma), 3L)
expect_true(all(is.finite(afterRaise$sigma)) && all(afterRaise$sigma > 0))
expect_equal(sum(CALL("capi_draw_report")$calls), 0L)

# a sweep hook may not raise, but one that does on an inline run is caught at
# the call all the same: R's error arrives as it was raised, and the next run
# is not refused as if this one were still going
CALL("capi_set_raising_hook", ptrRaise, TRUE)
expect_error(
  CALL("capi_run_plain", ptrRaise, 0L, 3L),
  "hook refused sweep 1"
)
CALL("capi_set_raising_hook", ptrRaise, FALSE)
expect_identical(CALL("capi_run_plain", ptrRaise, 0L, 2L), 0L)

# an explicit destroy after the raise, which is the other way out
CALL("capi_destroy", ptrRaise)
rm(ptrRaise, specRaise)

# a sweep that leaves sigma infinite stops the run with R's classed error: no
# call, and none of the entry's own name, which a fit through R does not show
specNonFinite <- dbarts(
  x,
  y,
  control = control,
  n.trees = 5L,
  offset = rep(1e300, n)
)
caught <- tryCatch(
  CALL("capi_run", specNonFinite$getPointer(), 0L, 2L, TRUE, FALSE),
  error = identity
)
expect_inherits(caught, "dbartsNonFiniteSweepError")
expect_null(conditionCall(caught))
expect_true(startsWith(conditionMessage(caught), "the fit stopped at chain 1"))
expect_false(grepl("dbarts_sampler_run", conditionMessage(caught)))
expect_identical(caught$quantity, "sigma")
expect_identical(CALL("capi_last_message"), conditionMessage(caught))
rm(specNonFinite, caught)

# and linear leaves that cannot be computed accurately are the same status and
# the same class: a logistic response under a very large offset, whose
# drawn k falls to nothing
set.seed(1)
nLarge <- 200L
largeOffset <- data.frame(x1 = runif(nLarge), xd = rep(0:1, nLarge / 2L))
largeOffset$y <- rbinom(nLarge, 1L, 0.5)
specLinear <- dbarts(
  y ~ x1 + xd,
  largeOffset,
  offset = rep(1e14, nLarge),
  family = "logistic",
  leaf.prior = linear("xd"),
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    seed = 1L
  )
)
caught <- tryCatch(
  CALL("capi_run_plain", specLinear$getPointer(), 200L, 0L),
  error = identity
)
expect_inherits(caught, "dbartsNonFiniteSweepError")
expect_identical(caught$quantity, "linear leaves")
expect_true(grepl(
  "k is too small for the linear leaves to be computed accurately",
  conditionMessage(caught)
))
rm(specLinear, largeOffset, nLarge, caught)

# a k that grew without bound warns once over two runs on one holder
specDiverged <- dbarts(
  x,
  y,
  control = control,
  n.trees = 5L,
  leaf.prior = dbartsPriors$normal(dbartsPriors$chi(1.5, Inf))
)
invisible(specDiverged$run(0L, 1L))
specDiverged$storeState()
stateDiverged <- specDiverged$state
stateDiverged[[1L]]$forests[[1L]]$k <- Inf
expect_true(specDiverged$setState(stateDiverged))
divergenceWarnings <- 0L
withCallingHandlers(
  for (i in 1:2) {
    CALL("capi_run", specDiverged$getPointer(), 0L, 2L, TRUE, FALSE)
  },
  dbartsKDivergenceWarning = function(w) {
    divergenceWarnings <<- divergenceWarnings + 1L
    invokeRestart("muffleWarning")
  }
)
expect_identical(divergenceWarnings, 1L)
# and once more after a run under another prior on k
specDiverged$setModel(
  dbarts(
    x,
    y,
    control = control,
    n.trees = 5L,
    leaf.prior = dbartsPriors$normal(dbartsPriors$chi(2, Inf))
  )$model
)
withCallingHandlers(
  for (i in 1:2) {
    CALL("capi_run", specDiverged$getPointer(), 0L, 2L, TRUE, FALSE)
  },
  dbartsKDivergenceWarning = function(w) {
    divergenceWarnings <<- divergenceWarnings + 1L
    invokeRestart("muffleWarning")
  }
)
expect_identical(divergenceWarnings, 2L)
rm(specDiverged, stateDiverged, divergenceWarnings)
invisible(gc(FALSE))

# close calls of the Polya-Gamma draws, which the test widening makes of every
# rejection draw, as rows of shape 20 at log-odds near 12 take, warn once over
# two runs on one holder, with the count so far
closeSampler <- function() {
  sampler <- dbarts(
    x,
    as.numeric(y > median(y)),
    weights = rep_len(20, length(y)),
    offset = rep_len(c(-12, 12), length(y)),
    family = "logistic",
    control = control,
    n.trees = 5L
  )
  dbarts:::setLatentTestSettings(sampler, widen = 1e300)
  sampler
}
specClose <- closeSampler()
closeCounts <- double(0L)
withCallingHandlers(
  for (i in 1:2) {
    CALL("capi_run", specClose$getPointer(), 0L, 2L, TRUE, FALSE)
    if (i == 1L) {
      closeAfterFirst <- sum(specClose$getLatentStepCounts()[, "close.calls"])
    }
  },
  dbartsCloseCallWarning = function(w) {
    closeCounts <<- c(closeCounts, w$count)
    invokeRestart("muffleWarning")
  }
)
expect_true(closeAfterFirst > 0)
expect_equal(closeCounts, closeAfterFirst)
expect_true(
  sum(specClose$getLatentStepCounts()[, "close.calls"]) > closeAfterFirst
)
# a warning turned into an error leaves a run that is over: the sampler runs on
specWarned <- closeSampler()
warned <- options(warn = 2L)
expect_error(
  CALL("capi_run", specWarned$getPointer(), 0L, 2L, TRUE, FALSE),
  "converted from warning"
)
options(warned)
expect_silent(
  CALL("capi_run", specWarned$getPointer(), 0L, 2L, TRUE, FALSE)
)
# a run that failed gives no warning, and the next that ends well gives it
specFailed <- closeSampler()
CALL("capi_set_draw_callback", specFailed$getPointer(), TRUE)
CALL("capi_draw_reset", 1L)
CALL("capi_draw_stop_status", -1L)
expect_identical(
  tryCatch(
    CALL("capi_run_plain", specFailed$getPointer(), 0L, 2L),
    warning = class,
    error = conditionMessage
  ),
  "the draw callback for chain 1 returned -1"
)
CALL("capi_draw_reset", -1L)
CALL("capi_set_draw_callback", specFailed$getPointer(), FALSE)
expect_warning(
  CALL("capi_run_plain", specFailed$getPointer(), 0L, 2L),
  "random draws were left undecided by rounding error",
  class = "dbartsCloseCallWarning"
)
rm(specClose, specWarned, specFailed, closeSampler, warned)
rm(closeCounts, closeAfterFirst)
invisible(gc(FALSE))

# and the same from a MULTI-CHAIN inline run: two chains on one thread, so
# every call still reaches this thread, and the jump comes out of the middle of
# the engine's chain loop rather than its first iteration - where the per-chain
# results vector and the cancel closure are live. Chains run in order, so the
# refused draw is chain 0's.
controlRaiseChains <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 11L
)
specRaiseChains <- dbarts(x, y, control = controlRaiseChains, n.trees = 25L)
ptrRaiseChains <- specRaiseChains$getPointer()
CALL("capi_set_raising_callback", ptrRaiseChains, 1L)
expect_error(
  CALL("capi_run_raising", ptrRaiseChains, 1L, 5L),
  "callback refused draw 1"
)
chainRaiseReport <- CALL("capi_raise_report")
expect_equal(chainRaiseReport$calls, 2L)
expect_false(chainRaiseReport$returned)

# the session is intact afterwards, which is the check standing in for a
# memory-check run here: a FRESH sampler builds and runs ...
specAfterRaise <- dbarts(x, y, control = control, n.trees = 25L)
ptrAfterRaise <- specAfterRaise$getPointer()
afterFresh <- CALL("capi_run", ptrAfterRaise, 2L, 3L, TRUE, FALSE)
expect_true(all(is.finite(afterFresh$sigma)) && all(afterFresh$sigma > 0))
rm(ptrAfterRaise, specAfterRaise)

# ... and the sampler the raise came out of destroys cleanly
CALL("capi_destroy", ptrRaiseChains)
rm(ptrRaiseChains, specRaiseChains, controlRaiseChains)
invisible(gc(FALSE))

# two chains on two threads: each chain counts its own draws, and each chain
# writes only its own slot - the header's (chainIndex, drawIndex) discipline,
# which is what makes a callback safe with no engine lock
controlChains <- dbartsControl(
  n.chains = 2L,
  n.threads = 2L,
  updateState = FALSE,
  seed = 7L
)
specChains <- dbarts(x, y, control = controlChains, n.trees = 25L)
ptrChains <- specChains$getPointer()
CALL("capi_draw_reset", -1L)
CALL("capi_set_draw_callback", ptrChains, TRUE)
invisible(CALL("capi_run", ptrChains, 2L, 4L, TRUE, FALSE))
reportChains <- CALL("capi_draw_report")
expect_equal(reportChains$calls[1:2], c(4L, 4L))
expect_equal(sum(reportChains$calls), 8L)
expect_equal(reportChains$last.draw.index[1:2], c(3L, 3L))
expect_equal(sum(reportChains$status), 0L)
rm(ptrChains, specChains)
invisible(gc(FALSE))

# THE R ROUTE. bart()'s own 'callback' argument takes a compiled fit callback,
# here the C++ consumer's, which calls the counting draw callback above. It is
# independent of dbarts_sampler_setDrawCallback: a hook registered through
# that C entry does not fire here, and one given as 'callback' does not fire
# through capi_run's own 'callback' slot either.
throwingDir <- tempfile("capi-throwing")
dir.create(throwingDir)
file.copy(
  system.file("tinytest", "capi", "throwing.cpp", package = "dbarts"),
  file.path(throwingDir, "throwing.cpp")
)
writeLines(
  c(
    sprintf('PKG_CPPFLAGS = -I"%s"', includeDir),
    "PKG_CXXFLAGS = -pthread",
    "PKG_LIBS = -pthread"
  ),
  file.path(throwingDir, "Makevars")
)
throwingLib <- compileCapiSource(
  throwingDir,
  "throwing.cpp",
  "the throwing C++ consumer"
)
throwingDll <- dyn.load(throwingLib)
THROW <- function(name, ...) {
  .Call(getNativeSymbolInfo(name, throwingDll), ...)
}
countingCallback <- THROW(
  "throwing_adapt",
  CALL("capi_draw_function"),
  CALL("capi_draw_context")
)

# exactly n.samples calls at bart()'s own n.burn/n.samples defaults (500,
# 500): the burn-in regression. A hook that saw the burn phase too would
# report 1000 calls, not 500 - the split bart()'s runWithBurnIn makes
# installs the callback on the kept-sample run alone. Kept small everywhere
# BUT n.burn/n.samples so 1000 total sweeps stays fast.
set.seed(101)
nBurnIn <- 16L
xBurnIn <- matrix(runif(nBurnIn * 2L), nBurnIn, 2L)
yBurnIn <- xBurnIn[, 1L] + rnorm(nBurnIn, 0, 0.2)
CALL("capi_draw_reset", -1L)
fitBurnIn <- bart(
  xBurnIn,
  yBurnIn,
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 5L,
  callback = countingCallback,
  n.callback.values = 1L,
  verbose = FALSE
)
reportBurnIn <- CALL("capi_draw_report")
expect_equal(sum(reportBurnIn$calls), 500L)
expect_equal(reportBurnIn$calls[1L], 500L)
expect_equal(reportBurnIn$last.draw.index[1L], 499L)
expect_equal(sum(reportBurnIn$status), 0L)
# a callback fit's automatic keepFits = FALSE means no train channel at all
expect_null(fitBurnIn$yhat.train)

# per-chain counts under n.threads > 1, driven the same way through bart()
nMulti <- 20L
xMulti <- matrix(runif(nMulti * 2L), nMulti, 2L)
yMulti <- xMulti[, 1L] + rnorm(nMulti, 0, 0.2)
CALL("capi_draw_reset", -1L)
fitMulti <- bart(
  xMulti,
  yMulti,
  n.chains = 2L,
  n.threads = 2L,
  n.trees = 5L,
  n.burn = 3L,
  n.samples = 6L,
  callback = countingCallback,
  n.callback.values = 1L,
  verbose = FALSE
)
reportMulti <- CALL("capi_draw_report")
expect_equal(reportMulti$calls[1:2], c(6L, 6L))
expect_equal(sum(reportMulti$calls), 12L)
expect_equal(reportMulti$last.draw.index[1:2], c(5L, 5L))
expect_equal(sum(reportMulti$status), 0L)

# a stop-flag run: the callback returns 1 partway through the kept-sample run,
# which a fit callback may not, and bart() surfaces that as an error distinct
# from an interrupt
nStop <- 20L
xStop <- matrix(runif(nStop * 2L), nStop, 2L)
yStop <- xStop[, 1L] + rnorm(nStop, 0, 0.2)
CALL("capi_draw_reset", 2L)
stopped <- tryCatch(
  bart(
    xStop,
    yStop,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 5L,
    n.burn = 0L,
    n.samples = 6L,
    callback = countingCallback,
    n.callback.values = 1L,
    verbose = FALSE
  ),
  interrupt = function(cond) "an interrupt",
  error = conditionMessage
)
expect_identical(
  stopped,
  paste(
    "the compiled callback returned 1 at chain 1, draw 3",
    "(positive values are reserved)"
  )
)
expect_equal(sum(CALL("capi_draw_report")$calls), 3L)
CALL("capi_draw_reset", -1L)

# null buffers skip quantities
r3 <- CALL("capi_run", ptr2, 0L, 2L, FALSE, FALSE)
expect_null(r3$train)
expect_null(r3$test)
expect_equal(length(r3$sigma), 2L)

# the Gibbs conditioning surface: an external offset enters the training
# fits, and with a fixed residual prior an externally set sigma is held
offset <- rep(100, n)
CALL("capi_set_offset", ptr2, offset, TRUE)
rOffset <- CALL("capi_run", ptr2, 30L, 3L, TRUE, FALSE)
expect_true(abs(mean(rOffset$train) - mean(y)) < 3)

# a named leaf-prior sd keeps its meaning in response units across a
# re-anchor made through the flat entry, which never returns to R: the engine
# holds the sd and restates it as k against the data's new scale. A held sd's
# spread stays the sd; a prior on the sd has its chi scale restated, and the
# k drawn so far is left to lag until its next draw. The reads are the
# engine's own calibration, since the R object is not told of the move.
engineLeafPrior <- function(sampler) {
  .Call(dbarts:::C_dbarts_bartcore_getLeafPrior, sampler$getPointer(), 0L)
}
# an offset that moves the range of the response less the offset
rangeOffset <- 4 * x[, 3L] - 1
namedControl <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 99L
)
heldSd <- dbarts(
  x,
  y,
  control = namedControl,
  leaf.prior = normal(sd = 0.6),
  n.trees = 25L
)
heldBefore <- engineLeafPrior(heldSd)
expect_true(max(abs(heldBefore[, "prior.sd"] / 0.6 - 1)) < 1e-12)
expect_equal(
  CALL("capi_set_offset", heldSd$getPointer(), rangeOffset, TRUE),
  0L
)
heldAfter <- engineLeafPrior(heldSd)
expect_true(all(
  abs(heldAfter[, "prior.scale"] / heldBefore[, "prior.scale"] - 1) > 0.05
))
expect_true(max(abs(heldAfter[, "prior.sd"] / 0.6 - 1)) < 1e-12)
expect_identical(heldAfter[, "k"], heldAfter[, "prior.scale"] / 0.6)
expect_identical(heldAfter[, "named.sd"], c(0.6, 0.6))

drawnSd <- dbarts(
  x,
  y,
  control = namedControl,
  leaf.prior = normal(sd = invchi(3, 0.6)),
  n.trees = 25L
)
invisible(CALL("capi_run", drawnSd$getPointer(), 20L, 1L, FALSE, FALSE))
drawnBefore <- engineLeafPrior(drawnSd)
expect_identical(
  drawnBefore[, "k.prior.scale"],
  drawnBefore[, "prior.scale"] / 0.6
)
# the chains have left their common start
expect_true(drawnBefore[1L, "k"] != drawnBefore[2L, "k"])
expect_equal(
  CALL("capi_set_offset", drawnSd$getPointer(), rangeOffset, TRUE),
  0L
)
drawnAfter <- engineLeafPrior(drawnSd)
expect_true(all(
  abs(drawnAfter[, "prior.scale"] / drawnBefore[, "prior.scale"] - 1) > 0.05
))
expect_identical(
  drawnAfter[, "k.prior.scale"],
  drawnAfter[, "prior.scale"] / 0.6
)
expect_identical(drawnAfter[, "k"], drawnBefore[, "k"])
# and without the scale update nothing is restated
expect_equal(CALL("capi_set_offset", drawnSd$getPointer(), offset, FALSE), 0L)
expect_identical(engineLeafPrior(drawnSd), drawnAfter)

# the kept scale. A re-derivation with a row out of the likelihood and the
# rows in at fewer than two distinct values of the response less the offset
# has too little to read: the entry keeps the scale, answers 1 and raises
# nothing, and the sampler is where the same swap without updateScale leaves
# it, in its calibration and in the sweeps that follow. Each sampler is
# created with every row in and loses its rows afterwards, so creation has
# nothing to say; the vectors handed over span another range than creation's,
# so an entry that re-derived from every row would move the calibration.
keepRows <- 1:3
keepWeights <- replace(numeric(n), keepRows, 1)
keepOffset <- replace(rangeOffset, keepRows, 0.25)
keepResponse <- replace(3 * y + 10, keepRows, 7)
keepSampler <- function() {
  sampler <- dbarts(
    x,
    replace(y, keepRows, 1.5),
    control = namedControl,
    n.trees = 25L
  )
  sampler$setWeights(keepWeights)
  sampler
}
countConditions <- function(expr, class = "condition") {
  count <- 0L
  value <- withCallingHandlers(expr, condition = function(cond) {
    if (inherits(cond, class)) {
      count <<- count + 1L
    }
    if (inherits(cond, "warning")) invokeRestart("muffleWarning")
  })
  list(value = value, count = count)
}
kept <- keepSampler()
twin <- keepSampler()
keptBefore <- engineLeafPrior(kept)
flatKeep <- countConditions(c(
  CALL("capi_set_offset", kept$getPointer(), keepOffset, TRUE),
  CALL("capi_set_response", kept$getPointer(), keepResponse, TRUE)
))
expect_identical(flatKeep$value, c(1L, 1L))
expect_identical(flatKeep$count, 0L)
expect_identical(
  c(
    CALL("capi_set_offset", twin$getPointer(), keepOffset, FALSE),
    CALL("capi_set_response", twin$getPointer(), keepResponse, FALSE)
  ),
  c(0L, 0L)
)
expect_identical(engineLeafPrior(kept), keptBefore)
expect_identical(engineLeafPrior(kept), engineLeafPrior(twin))
expect_identical(
  CALL("capi_run", kept$getPointer(), 0L, 5L, TRUE, FALSE),
  CALL("capi_run", twin$getPointer(), 0L, 5L, TRUE, FALSE)
)
# the flat keeps spent nothing: the R method's first keep on the same sampler
# still warns, once, and its second does not
methodKeep <- countConditions(
  kept$setOffset(keepOffset, updateScale = TRUE),
  "dbartsScaleFallbackWarning"
)
expect_identical(methodKeep$count, 1L)
methodKeep <- countConditions(
  kept$setOffset(keepOffset, updateScale = TRUE),
  "warning"
)
expect_identical(methodKeep$count, 0L)
# and a flat keep after it is still a 1, as a swap that does not ask is a 0
expect_identical(
  CALL("capi_set_offset", kept$getPointer(), keepOffset, TRUE),
  1L
)
expect_identical(
  CALL("capi_set_offset", kept$getPointer(), keepOffset, FALSE),
  0L
)
# two rows in at two values are enough: 0, and the transform is theirs
twoRows <- dbarts(x, y, control = namedControl, n.trees = 25L)
twoRows$setWeights(replace(numeric(n), 4:5, 1))
expect_identical(CALL("capi_set_response", twoRows$getPointer(), y, TRUE), 0L)
expect_identical(
  engineLeafPrior(twoRows)[, "response.scale"],
  rep(max(y[4:5]) - min(y[4:5]), 2L)
)
# a constant response with every row in takes its window and answers 0
constantRows <- dbarts(x, y, control = namedControl, n.trees = 25L)
expect_identical(
  CALL("capi_set_response", constantRows$getPointer(), rep(3, n), TRUE),
  0L
)
expect_identical(
  engineLeafPrior(constantRows)[1L, c("response.scale", "response.shift")],
  c(response.scale = 1, response.shift = 3)
)
# a count sampler under a mask keeping rows of one count keeps its center
# counts written out, not drawn: nothing here moves the session's stream
keepCounts <- replace(as.double(seq_len(n) %% 5L), keepRows, 2)
countRows <- dbarts(
  x,
  keepCounts,
  family = "nbinom",
  control = namedControl,
  n.trees = 25L
)
countBefore <- engineLeafPrior(countRows)
countRows$setActiveRows(keepWeights)
expect_identical(
  CALL("capi_set_offset", countRows$getPointer(), rangeOffset / 10, TRUE),
  1L
)
expect_identical(
  engineLeafPrior(countRows)[, "response.shift"],
  countBefore[, "response.shift"]
)
# a probit sampler takes nothing from its response, so it has nothing to keep
probitRows <- dbarts(x, as.double(y > 2), control = namedControl, n.trees = 25L)
probitRows$setActiveRows(keepWeights)
expect_identical(
  CALL("capi_set_offset", probitRows$getPointer(), rangeOffset / 10, TRUE),
  0L
)
rm(kept, twin, twoRows, constantRows, countRows, probitRows, countConditions)

specFixed <- dbarts(
  x,
  y,
  family = gaussian(sigma = fixed(1)),
  control = control,
  n.trees = 25L
)
ptrFixed <- specFixed$getPointer()
expect_equal(CALL("capi_set_sigma", ptrFixed, 0.37), 0L)
rFixed <- CALL("capi_run", ptrFixed, 0L, 3L, FALSE, FALSE)
expect_equal(unique(rFixed$sigma), 0.37)

# the remaining conditioning hooks: a replacement response moves the fits,
# gaussian weights install, and leaf parameters redraw from the prior. Each
# answers 0 - the accepting half, without which a -1 somewhere below would not
# discriminate
yShifted <- y + 10
expect_equal(CALL("capi_set_response", ptr2, yShifted, TRUE), 0L)
rShifted <- CALL("capi_run", ptr2, 10L, 3L, TRUE, FALSE)
expect_true(abs(mean(rShifted$train) - mean(yShifted)) < 3)
CALL("capi_set_response", ptr2, y, TRUE)

# thinning, thread, and verbosity controls apply to subsequent runs
CALL("capi_set_run_controls", ptr2, 1L, 2L, FALSE)
rThinned <- CALL("capi_run", ptr2, 0L, 2L, FALSE, FALSE)
expect_equal(length(rThinned$sigma), 2L)
CALL("capi_set_run_controls", ptr2, 1L, 1L, FALSE)

# printEvery divides the iteration count in the print condition, so 0 is a
# division by zero in the engine rather than "never print"
expect_error(
  CALL("capi_set_verbose", ptr2, TRUE, 0L),
  "dbarts_sampler_setVerbose: printEvery must be at least 1"
)
CALL("capi_set_verbose", ptr2, FALSE, 1L)

# a live-tree dump goes through the R console without touching state
printed <- capture.output(CALL("capi_print_trees", ptr2, FALSE, 0L))
expect_true(is.character(printed))

# useLiveTrees forces the live branch on a sampler that has tree storage on
# but nothing recorded yet: FALSE still hits the empty-store refusal there,
# TRUE bypasses it and prints
specLiveTrees <- dbarts(x, y, test = x.test, control = control, n.trees = 25L)
ptrLiveTrees <- specLiveTrees$getPointer()
CALL("capi_set_tree_storage", ptrLiveTrees, TRUE, 2L)
expect_true(
  length(capture.output(CALL("capi_print_trees", ptrLiveTrees, TRUE, 0L))) > 0L
)
expect_error(
  CALL("capi_print_trees", ptrLiveTrees, FALSE, 0L),
  "holds no recorded draws"
)
rm(ptrLiveTrees, specLiveTrees)
invisible(gc(FALSE))

# latents: absent for gaussian, sign-locked to the response for probit
expect_null(CALL("capi_get_latents", ptr1))

yBinary <- rbinom(n, 1L, pnorm(scale(y)))
specBinary <- dbarts(x, yBinary, control = control, n.trees = 25L)
ptrBinary <- specBinary$getPointer()
invisible(CALL("capi_run", ptrBinary, 3L, 2L, FALSE, FALSE))
latents <- CALL("capi_get_latents", ptrBinary)
expect_equal(length(latents), n)
expect_true(all(latents[yBinary == 1] > 0))
expect_equal(
  CALL("capi_info", ptrBinary)$family,
  familyConstants[["probit"]]
)
expect_true(all(latents[yBinary == 0] <= 0))

# probit log-likelihood: the recorded train fits are the latent location eta,
# so the channel must be the stable log dbinom(y, 1, pnorm(eta)) - log Phi(eta)
# for a success, log Phi(-eta) for a failure - and it agrees with the R twin's
# dbinom(y, 1, pnorm(eta)) form wherever that stays finite
rBinLL <- CALL("capi_run_loglik", ptrBinary, 3L, 2L)
etaBin <- rBinLL$train
yRep <- rep(as.double(yBinary), times = 2L)
stableLL <- ifelse(
  yRep == 1,
  pnorm(etaBin, log.p = TRUE),
  pnorm(etaBin, lower.tail = FALSE, log.p = TRUE)
)
expect_equal(rBinLL$loglik, stableLL, tolerance = 1e-12)
twinLL <- dbinom(yRep, 1L, pnorm(etaBin), log = TRUE)
finite <- is.finite(twinLL)
expect_equal(rBinLL$loglik[finite], twinLL[finite], tolerance = 1e-9)

# dbarts_sampler_setSigma carries the same family rule as the R bridge entry:
# a probit sampler's sigma is pinned at 1 by the model definition, so a write
# would persist (no redraw corrects it) and rescale every leaf posterior
# precision. The flat entry answers this as unsupported - no sigma would have
# worked. ptrFixed above is the permitted case - gaussian with a fixed sigma
# prior, the outer-Gibbs conduit - and answers 0 there
expect_equal(CALL("capi_set_sigma", ptrBinary, 0.5), -1L)
unsupported <- "dbarts_sampler_setSigma: this sampler has no single sigma to set"
expect_identical(CALL("capi_last_message"), unsupported)
expect_identical(
  tryCatch(
    CALL("capi_check_sigma", ptrBinary, 0.5),
    error = conditionMessage
  ),
  unsupported
)
rm(unsupported)

# the nbinom magnitude cap at the flat funnel, which has no R layer ahead of it
# to state the rule: creation and the one conduit that swaps y here both carry
# it. The counts are built without drawing, so the stream stays where the seeds
# above put it
yCount <- as.double(seq_len(n) %% 7L)
specCount <- dbarts(
  x,
  yCount,
  family = "nbinom",
  control = control,
  n.trees = 25L
)
ptrCount <- specCount$getPointer()
capRefusal <- paste0(
  "counts no larger than 1000000; the time a fit takes grows with its ",
  "counts"
)
expect_error(
  CALL("capi_set_response", ptrCount, replace(yCount, 1L, 1000001), FALSE),
  capRefusal
)

# the shape channel from C. The slot is NA-poisoned before the run, so an
# unfilled channel cannot pass for a filled one
shapes <- CALL("capi_run_shape", ptrCount, 2L, 3L)
expect_equal(length(shapes), 3L)
expect_true(all(is.finite(shapes)))
expect_true(all(shapes > 0))
expect_equal(CALL("capi_info", ptrCount)$family, familyConstants[["nbinom"]])

rm(ptrCount, specCount, capRefusal)
invisible(gc(FALSE))

# the families no sampler above has, each by the header's own name
thirds <- cut(y, 3L, labels = FALSE)
familyResponses <- list(
  logistic = yBinary,
  aft = cbind(exp(y), 1),
  ordinal = thirds,
  multinomial = factor(thirds)
)
for (name in names(familyResponses)) {
  named <- dbarts(
    x,
    familyResponses[[name]],
    family = name,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      seed = 5L
    ),
    n.trees = 5L
  )
  expect_equal(
    CALL("capi_info", named$getPointer())$family,
    familyConstants[[name]],
    info = name
  )
}
rm(familyResponses, name, named, thirds)

# tree storage, prediction, and the state round trip stan4bart's
# predict-after-reload uses
CALL("capi_set_tree_storage", ptr1, TRUE, nSamples)
r4 <- CALL("capi_run", ptr1, 0L, nSamples, FALSE, TRUE)
expect_equal(CALL("capi_info", ptr1)$numSavedSamples, as.integer(nSamples))

pred1 <- CALL("capi_predict", ptr1, x.test, NULL)
expect_equal(length(pred1), 20L * nSamples)
expect_equal(pred1, as.double(r4$test))

predOffset <- CALL("capi_predict", ptr1, x.test, rep(2, 20L))
expect_equal(predOffset, pred1 + 2)

# the per-call thread count: it does not persist and cannot move a value, so
# every count answers with pred1 bit for bit. 0 resolves to the sampler's own
# count, which capi_predict itself already passes.
for (nThreads in c(0L, 1L, 2L)) {
  expect_identical(CALL("capi_predict_threads", ptr1, x.test, nThreads), pred1)
}
rm(nThreads)

# recorded draws oldest first, so the second run's draws are the last of them
r5 <- CALL("capi_run", ptr1, 0L, 2L, FALSE, TRUE)
pred5 <- CALL("capi_predict", ptr1, x.test, NULL)
expect_equal(length(pred5), 20L * nSamples)
expect_equal(tail(pred5, 20L * 2L), as.double(r5$test))

# ---------------------------------------------------------------------------
# The self-describing predictor source. One struct carries the four predictor
# entries' arguments, so a C consumer hands the sampler compressed-column
# storage for prediction and test data without densifying it, and every
# argument declares its own width and its own CSC column count.
# ---------------------------------------------------------------------------

# a CSC column over a dense vector: the rows differing from the implicit value
# are stored, and every other row reads the implicit one
cscColumn <- function(values, implicit) {
  stored <- which(values != implicit)
  list(i = as.integer(stored - 1L), x = as.double(values[stored]))
}

# an R-built dbarts_predictor_source, member for member, so a malformed
# argument is as easy to hand the entries as a well-formed one
makeSource <- function(
  numRows,
  numColumns,
  dense = NULL,
  cscColumns = NULL,
  map = NULL,
  types = NULL,
  counts = NULL,
  refs = NULL,
  numCscColumns = NULL,
  codes = NULL,
  numCodeColumns = NULL,
  channels = NULL
) {
  spec <- list(
    numRows = as.integer(numRows),
    numColumns = as.integer(numColumns)
  )
  if (!is.null(dense)) {
    spec$dense <- as.double(dense)
  }
  if (!is.null(cscColumns)) {
    sizes <- vapply(cscColumns, function(column) length(column$i), integer(1L))
    spec$cscColumnPointers <- as.integer(c(0L, cumsum(sizes)))
    spec$cscRowIndices <- as.integer(unlist(lapply(cscColumns, `[[`, "i")))
    spec$cscValues <- as.double(unlist(lapply(cscColumns, `[[`, "x")))
  }
  if (!is.null(numCscColumns)) {
    spec$numCscColumns <- as.integer(numCscColumns)
  }
  if (!is.null(map)) {
    spec$columnSources <- as.integer(map)
  }
  if (!is.null(types)) {
    spec$columnTypes <- as.integer(types)
  }
  if (!is.null(counts)) {
    spec$categoryCounts <- as.integer(counts)
  }
  if (!is.null(refs)) {
    spec$referenceCodes <- as.integer(refs)
  }
  if (!is.null(codes)) {
    spec$denseCodes <- as.integer(codes)
  }
  if (!is.null(numCodeColumns)) {
    spec$numDenseCodeColumns <- as.integer(numCodeColumns)
  }
  if (!is.null(channels)) {
    spec$denseChannels <- as.integer(channels)
  }
  spec
}

set.seed(909L)
nSrc <- 120L
levelsSrc <- c("a", "b", "c")
labelsSrc <- sample(levelsSrc, nSrc, replace = TRUE)
frameSrc <- data.frame(x1 = rnorm(nSrc))
frameSrc$f <- factor(labelsSrc, levels = levelsSrc)
ySrc <- 2 * match(labelsSrc, levelsSrc) + rnorm(nSrc, 0, 0.2)
controlSrc <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 17L
)
specSrc <- dbarts(frameSrc, ySrc, control = controlSrc, n.trees = 20L)
ptrSrc <- specSrc$getPointer()
CALL("capi_set_tree_storage", ptrSrc, TRUE, 4L)
rSrc <- CALL("capi_run", ptrSrc, 20L, 4L, FALSE, FALSE)
# the categorical column is split on, so the implicit-value legs below are not
# vacuous: a wrong reference has somewhere to show up
expect_true(sum(matrix(rSrc$varcount, 2L)[2L, ]) > 0L)

codesSrc <- as.matrix(dbarts:::dataPredictors(specSrc$data))
storage.mode(codesSrc) <- "double"

nTestSrc <- 30L
x1TestSrc <- rnorm(nTestSrc)
x1TestSrc[c(2L, 5L, 9L, 14L, 21L, 27L)] <- 0 # implicit rows of an ordinal CSC
codesTestSrc <- as.double(sample(0:2, nTestSrc, replace = TRUE))
codesTestSrc[c(1L, 4L, 8L)] <- 1 # implicit rows under reference "b"
denseTestSrc <- cbind(x1TestSrc, codesTestSrc)
predDenseSrc <- CALL("capi_predict", ptrSrc, denseTestSrc, NULL)

# the sparse-predict oracle: a CSC source predicts bitwise identically to the
# dense source holding the materialized same values, on an ordinal CSC column,
# a categorical CSC column with a NONZERO reference, an all-CSC design, and a
# column whose every row is implicit
srcOrdinal <- makeSource(
  nTestSrc,
  2L,
  dense = codesTestSrc,
  cscColumns = list(cscColumn(x1TestSrc, 0)),
  map = c(-1L, 0L),
  types = c(0L, 1L)
)
expect_identical(CALL("capi_predict_source", ptrSrc, srcOrdinal), predDenseSrc)

srcCategorical <- makeSource(
  nTestSrc,
  2L,
  dense = x1TestSrc,
  cscColumns = list(cscColumn(codesTestSrc, 1)),
  map = c(0L, -1L),
  types = c(0L, 1L),
  counts = c(0L, 3L),
  refs = c(-1L, 1L)
)
expect_identical(
  CALL("capi_predict_source", ptrSrc, srcCategorical),
  predDenseSrc
)

srcBoth <- makeSource(
  nTestSrc,
  2L,
  cscColumns = list(cscColumn(x1TestSrc, 0), cscColumn(codesTestSrc, 1)),
  map = c(-1L, -2L),
  types = c(0L, 1L),
  counts = c(0L, 3L),
  refs = c(-1L, 1L)
)
expect_identical(CALL("capi_predict_source", ptrSrc, srcBoth), predDenseSrc)

codesAllImplicit <- rep(1, nTestSrc)
predAllImplicit <- CALL(
  "capi_predict",
  ptrSrc,
  cbind(x1TestSrc, codesAllImplicit),
  NULL
)
srcAllImplicit <- makeSource(
  nTestSrc,
  2L,
  dense = x1TestSrc,
  cscColumns = list(cscColumn(codesAllImplicit, 1)),
  map = c(0L, -1L),
  types = c(0L, 1L),
  counts = c(0L, 3L),
  refs = c(-1L, 1L)
)
expect_identical(
  CALL("capi_predict_source", ptrSrc, srcAllImplicit),
  predAllImplicit
)

# the code channel: a caller whose factor column is already integer codes
# hands it over as integers, and the answer is the dense one bitwise.
# denseChannels says where each dense predictor is: v >= 0 names a column of
# denseValues, v < 0 column -v - 1 of denseCodes, whatever else the blocks hold
codesIntSrc <- as.integer(codesTestSrc)
srcCodedIdentity <- makeSource(
  nTestSrc,
  2L,
  dense = c(x1TestSrc, rep(0, nTestSrc)),
  codes = c(rep(0L, nTestSrc), codesIntSrc),
  channels = c(0L, -2L)
)
expect_identical(
  CALL("capi_predict_source", ptrSrc, srcCodedIdentity),
  predDenseSrc
)

# and each block may hold the columns read from it alone, one here
srcCodedPacked <- makeSource(
  nTestSrc,
  2L,
  dense = x1TestSrc,
  codes = codesIntSrc,
  channels = c(0L, -1L)
)
expect_identical(
  CALL("capi_predict_source", ptrSrc, srcCodedPacked),
  predDenseSrc
)

# the code channel composes with CSC storage rather than densifying it: the
# ordinal column stays sparse beside the coded factor column
srcCodedCsc <- makeSource(
  nTestSrc,
  2L,
  codes = codesIntSrc,
  cscColumns = list(cscColumn(x1TestSrc, 0)),
  map = c(-1L, 0L),
  types = c(0L, 1L),
  channels = c(0L, -1L)
)
expect_identical(
  CALL("capi_predict_source", ptrSrc, srcCodedCsc),
  predDenseSrc
)

# with no channels named, every dense predictor is a column of denseValues, and
# codes that say otherwise go unread
srcNoCodes <- makeSource(nTestSrc, 2L, dense = denseTestSrc)
expect_identical(CALL("capi_predict_source", ptrSrc, srcNoCodes), predDenseSrc)
srcUnread <- makeSource(
  nTestSrc,
  2L,
  dense = denseTestSrc,
  codes = rep(7L, 2L * nTestSrc)
)
expect_identical(CALL("capi_predict_source", ptrSrc, srcUnread), predDenseSrc)

# so a source with codes and no denseValues is refused rather than read through
# a null, and one that names a code column it does not carry likewise
srcCodesOnly <- makeSource(
  nTestSrc,
  2L,
  codes = c(rep(0L, nTestSrc), codesIntSrc)
)
expect_error(
  CALL("capi_predict_source", ptrSrc, srcCodesOnly),
  "names no denseValues"
)

# an ORDERED factor's codes come from the same channel, though its column
# splits on order and is stored as a numeric one is. The dense block holds other
# codes for it, so a source read there answers differently
frameOrdered <- data.frame(
  x1 = frameSrc$x1,
  f = factor(labelsSrc, levels = levelsSrc, ordered = TRUE)
)
specOrdered <- dbarts(frameOrdered, ySrc, control = controlSrc, n.trees = 20L)
ptrOrdered <- specOrdered$getPointer()
CALL("capi_set_tree_storage", ptrOrdered, TRUE, 4L)
invisible(CALL("capi_run", ptrOrdered, 20L, 4L, FALSE, FALSE))
predOrdered <- CALL("capi_predict", ptrOrdered, denseTestSrc, NULL)
misleading <- c(x1TestSrc, 2 - codesTestSrc)
expect_false(identical(
  CALL(
    "capi_predict_source",
    ptrOrdered,
    makeSource(nTestSrc, 2L, dense = misleading)
  ),
  predOrdered
))
expect_identical(
  CALL(
    "capi_predict_source",
    ptrOrdered,
    makeSource(
      nTestSrc,
      2L,
      dense = misleading,
      codes = codesIntSrc,
      channels = c(0L, -1L)
    )
  ),
  predOrdered
)
rm(frameOrdered, specOrdered, ptrOrdered, predOrdered, misleading)

# no source, and a source whose size was never set, are refused before either
# is read
expect_identical(
  tryCatch(CALL("capi_predict_source", ptrSrc, NULL), error = conditionMessage),
  "dbarts_sampler_predict: the predictor source cannot be NULL"
)
expect_identical(
  tryCatch(
    CALL("capi_predict_source", ptrSrc, c(srcNoCodes, structSize = 0L)),
    error = conditionMessage
  ),
  paste0(
    "dbarts_sampler_predict: source.structSize is 0 - set it to ",
    "sizeof(dbarts_predictor_source) (e.g. dbarts_predictor_source s = ",
    "DBARTS_PREDICTOR_SOURCE_INIT)"
  )
)

# and the code block declares its own extent, so an index past it is refused
# rather than read past the caller's array: the predictor's own number, where
# the block holds one column, is exactly that mistake
srcCodesNarrow <- makeSource(
  nTestSrc,
  2L,
  dense = c(x1TestSrc, rep(0, nTestSrc)),
  codes = codesIntSrc,
  channels = c(0L, -2L)
)
expect_error(
  CALL("capi_predict_source", ptrSrc, srcCodesNarrow),
  "names code column 1, but the source declares 1"
)

# the channel's own missing marker is R's integer NA, and it reaches the
# entries as the NA every double-typed rule tests for - here the refusal a
# test NA takes against a training column that carried none
codesWithNA <- codesIntSrc
codesWithNA[3L] <- NA_integer_
srcCodedNA <- makeSource(
  nTestSrc,
  2L,
  dense = x1TestSrc,
  codes = codesWithNA,
  channels = c(0L, -1L)
)
expect_error(
  CALL("capi_predict_source", ptrSrc, srcCodedNA),
  "test column 1 (counted from 0) has missing values but the training column had none",
  fixed = TRUE
)

# the negative half of that oracle: force the categorical column's implicit
# rows to read the storage's zero rather than the declared reference and the
# answers must part company
srcWrongReference <- makeSource(
  nTestSrc,
  2L,
  dense = x1TestSrc,
  cscColumns = list(cscColumn(codesTestSrc, 1)),
  map = c(0L, -1L),
  types = c(0L, 1L),
  counts = c(0L, 3L),
  refs = c(-1L, 0L)
)
expect_false(identical(
  CALL("capi_predict_source", ptrSrc, srcWrongReference),
  predDenseSrc
))

# ... while an UNDECLARED reference on the same ordinal column is accepted and
# reads exactly as a source declaring none at all: "< 0" is the absence a code
# type with no sentinel cannot express
srcUndeclared <- makeSource(
  nTestSrc,
  2L,
  dense = codesTestSrc,
  cscColumns = list(cscColumn(x1TestSrc, 0)),
  map = c(-1L, 0L),
  types = c(0L, 1L),
  refs = c(-1L, -1L)
)
expect_identical(
  CALL("capi_predict_source", ptrSrc, srcUndeclared),
  CALL("capi_predict_source", ptrSrc, srcOrdinal)
)
expect_identical(
  CALL("capi_predict_source", ptrSrc, srcUndeclared),
  predDenseSrc
)

# the self-description matrix: an argument that does not describe itself is
# refused rather than read to the sampler's own width. The dense entries used
# to infer p from the sampler and consume whatever lay past a narrow caller's
# matrix - a measured one-unit swing on the response scale, silently
wideTest <- makeSource(nTestSrc, 3L, dense = cbind(denseTestSrc, x1TestSrc))
expect_error(CALL("capi_predict_source", ptrSrc, wideTest), "columns")
# DBARTS_COLUMN_ORDERED_FACTOR (2) is a declared column type a source may
# carry: the entrance accepts it and answers exactly as the same source
# declaring DBARTS_COLUMN_ORDINAL does, since a source's declared types are
# validated and then discarded - the STORE's types are what route.
expect_identical(
  CALL(
    "capi_predict_source",
    ptrSrc,
    makeSource(nTestSrc, 2L, dense = denseTestSrc, types = c(2L, 1L))
  ),
  predDenseSrc
)
# a column type outside {ordinal, categorical, ordered factor}, a declared
# level count or a reference code past the engine's category limit, and a
# source naming a CSC column it does not carry (without the bound, the ~v
# decode reads past the caller's own pointer array)
expect_error(
  CALL(
    "capi_predict_source",
    ptrSrc,
    makeSource(nTestSrc, 2L, dense = denseTestSrc, types = c(0L, 7L))
  ),
  "DBARTS_COLUMN_ORDERED_FACTOR"
)
expect_error(
  CALL(
    "capi_predict_source",
    ptrSrc,
    makeSource(nTestSrc, 2L, dense = denseTestSrc, counts = c(0L, 70000L))
  ),
  "categoryCounts"
)
expect_error(
  CALL(
    "capi_predict_source",
    ptrSrc,
    makeSource(nTestSrc, 2L, dense = denseTestSrc, refs = c(-1L, 70000L))
  ),
  "referenceCodes"
)
expect_error(
  CALL(
    "capi_predict_source",
    ptrSrc,
    makeSource(
      nTestSrc,
      2L,
      dense = x1TestSrc,
      cscColumns = list(cscColumn(codesTestSrc, 1)),
      map = c(0L, -2L),
      numCscColumns = 1L,
      types = c(0L, 1L),
      counts = c(0L, 3L),
      refs = c(-1L, 1L)
    )
  ),
  "CSC column"
)
# a refusal reaches the caller in its own words alone: one that names the entry
# names it once, and one that names none gains none
refusedSource <- function(dense) {
  tryCatch(
    CALL(
      "capi_predict_source",
      ptrSrc,
      makeSource(nTestSrc, ncol(dense), dense = dense)
    ),
    error = conditionMessage
  )
}
expect_identical(
  refusedSource(cbind(denseTestSrc, x1TestSrc)),
  "dbarts_sampler_predict: the source declares 3 columns; 2 are required"
)
expect_identical(
  refusedSource(cbind(x1TestSrc, replace(codesTestSrc, 1L, 9))),
  paste(
    "dbarts_sampler_predict: categorical test predictors must hold existing",
    "category codes"
  )
)

# forest addressing on a single-forest sampler: forest 0 is exactly today's
# behavior, and an index past the last forest is refused rather than read (the
# engine's printers index their forest unchecked, so the entry's check is the
# only guard)
expect_equal(CALL("capi_info", ptrSrc)$numTrees, 20L)
expect_error(
  CALL("capi_print_trees", ptrSrc, FALSE, 1L),
  "dbarts_sampler_printTrees: forest index 1 is out of range; the sampler has 1"
)
# both print branches take the index: ptr2 has no tree storage (the live
# trees print), ptrSrc has it (the saved ones)
expect_true(
  length(capture.output(CALL("capi_print_trees", ptr2, FALSE, 0L))) > 0L
)
expect_true(
  length(capture.output(CALL("capi_print_trees", ptrSrc, FALSE, 0L))) > 0L
)

# useLiveTrees overrides the store on a sampler that HAS one: forcing the
# live branch prints a different (unsaved, most-recent) tree than the saved
# read the same call without it takes
printSrcLive <- capture.output(CALL("capi_print_trees", ptrSrc, TRUE, 0L))
printSrcSaved <- capture.output(CALL("capi_print_trees", ptrSrc, FALSE, 0L))
expect_true(length(printSrcLive) > 0L)
expect_false(identical(printSrcLive, printSrcSaved))


# the Student-t df channel from C, on a sampler whose error distribution is
# selected by the model's resid.df attribute rather than by the family string.
# The slot is NA-poisoned before the run, so an unfilled channel cannot pass
# for a filled one
specT <- dbarts(
  x,
  y,
  family = student(df = 5),
  control = control,
  n.trees = 25L
)
ptrT <- specT$getPointer()
dfT <- CALL("capi_run_residual_df", ptrT, 2L, 3L)
# a FIXED df repeats the value the sampler was created with, every draw
expect_equal(dfT, rep(5, 3L))
# and it is ABSENT off the error distribution: a gaussian sampler handed
# the buffer leaves the poisoned slot exactly as it found it
dfG <- CALL("capi_run_residual_df", ptr1, 2L, 3L)
expect_true(all(is.na(dfG)))
# a Student-t residual sampler's family IS gaussian: family = student()
# selects the error distribution, not a family of its own
expect_equal(CALL("capi_info", ptrT)$family, familyConstants[["gaussian"]])
rm(specT, ptrT, dfT, dfG)
invisible(gc(FALSE))

# ---------------------------------------------------------------------------
# COPY-ON-SET. The value setters copy into a buffer the sampler owns, so the
# caller's array is free the moment the call returns. The probe hands the
# entry a buffer the consumer owns, OVERWRITES that buffer before returning,
# and reads a channel that goes back to the installed vector every draw: the
# per-observation log-likelihood is dnorm(y_i, ., .) with the offset in the
# mean, so a setter that RETAINED the pointer scores the clobbered values.
# (The fits alone would not discriminate: gaussian bakes y into its working
# scale at set time, so the leak shows only where the vector is re-read.)
# ---------------------------------------------------------------------------
specCopyA <- dbarts(x, y, control = control, n.trees = 25L)
specCopyB <- dbarts(x, y, control = control, n.trees = 25L)
yConditioned <- y + 3
yClobber <- y - 99
expect_equal(
  CALL(
    "capi_set_response_clobber",
    specCopyA$getPointer(),
    yConditioned,
    yClobber
  ),
  0L
)
expect_equal(
  CALL("capi_set_response", specCopyB$getPointer(), yConditioned, FALSE),
  0L
)
expect_identical(
  CALL("capi_run_loglik", specCopyA$getPointer(), 5L, 3L),
  CALL("capi_run_loglik", specCopyB$getPointer(), 5L, 3L)
)
# and the clobbered values are not merely equal to the conditioned ones: a
# sampler actually set from them scores differently, so the assertion above
# has somewhere to fail
specCopyC <- dbarts(x, y, control = control, n.trees = 25L)
expect_equal(
  CALL("capi_set_response", specCopyC$getPointer(), yClobber, FALSE),
  0L
)
expect_false(identical(
  CALL("capi_run_loglik", specCopyC$getPointer(), 5L, 3L),
  CALL("capi_run_loglik", specCopyB$getPointer(), 5L, 3L)
))
# the offset conduit carries the same contract, and the same channel reads it
specOffA <- dbarts(x, y, control = control, n.trees = 25L)
specOffB <- dbarts(x, y, control = control, n.trees = 25L)
offsetConditioned <- rep(2, n)
expect_equal(
  CALL(
    "capi_set_offset_clobber",
    specOffA$getPointer(),
    offsetConditioned,
    rep(-50, n)
  ),
  0L
)
expect_equal(
  CALL("capi_set_offset", specOffB$getPointer(), offsetConditioned, FALSE),
  0L
)
expect_identical(
  CALL("capi_run_loglik", specOffA$getPointer(), 5L, 3L),
  CALL("capi_run_loglik", specOffB$getPointer(), 5L, 3L)
)
rm(specCopyA, specCopyB, specCopyC, specOffA, specOffB)
invisible(gc(FALSE))

# ---------------------------------------------------------------------------
# THE HANDLE ACROSS A RESTORE. The handle is the address in the R object's
# external pointer, so it is valid only until that object replaces its
# pointer - which is exactly what a save/load round trip makes it do. A
# consumer re-reads the handle afterwards and drives the re-created engine.
# ---------------------------------------------------------------------------
specRestore <- dbarts(x, y, control = control, n.trees = 25L)
handleBefore <- specRestore$getPointer()
invisible(CALL("capi_run", handleBefore, 5L, 2L, FALSE, FALSE))
specRestore$storeState()
revived <- unserialize(serialize(specRestore, NULL))
handleAfter <- revived$getPointer()
# a deserialized external pointer carries no address, so getPointer built a
# new engine from the stored state and the old handle is not it
expect_false(identical(handleBefore, handleAfter))
rRestored <- CALL("capi_run", handleAfter, 0L, 2L, TRUE, FALSE)
expect_equal(length(rRestored$train), n * 2L)
expect_true(all(is.finite(rRestored$train)))
expect_equal(CALL("capi_info", handleAfter)$numObservations, n)
rm(specRestore, revived, handleBefore, handleAfter, rRestored)
invisible(gc(FALSE))

# ---------------------------------------------------------------------------
# DESTROY. The engine goes early, the R object is left in its dead-pointer
# state, and its own methods re-create from a stored state or refuse for want
# of one. A second destroy is the one call a destroyed handle still takes.
# ---------------------------------------------------------------------------
specDestroy <- dbarts(x, y, control = control, n.trees = 25L)
invisible(CALL("capi_run", specDestroy$getPointer(), 5L, 2L, FALSE, FALSE))
specDestroy$storeState()
handleDestroyed <- specDestroy$getPointer()
CALL("capi_destroy", handleDestroyed)
CALL("capi_destroy", handleDestroyed) # a no-op, not a double free
# the R object's pointer now reads DEAD, which is the branch its own methods
# take to re-create; without this the re-creation below would prove nothing,
# since a live pointer is returned as it stands
expect_false(.Call(dbarts:::C_dbarts_bartcore_isValidPointer, handleDestroyed))
handleRecreated <- specDestroy$getPointer()
expect_false(identical(handleDestroyed, handleRecreated))
expect_true(all(is.finite(
  CALL("capi_run", handleRecreated, 0L, 2L, TRUE, FALSE)$train
)))

# and without a stored state the R object refuses rather than re-creating
specNoState <- dbarts(x, y, control = control, n.trees = 25L)
CALL("capi_destroy", specNoState$getPointer())
expect_error(
  specNoState$getPointer(),
  "cannot be re-created without a stored state"
)
rm(specDestroy, specNoState, handleDestroyed, handleRecreated)
invisible(gc(FALSE))

# The handshake, D3: every stub enforces major-equality plus a minor floor by
# default on its first resolution, and checks the exact-ABI hash too only when
# the consumer opts in with DBARTS_REQUIRE_EXACT_ABI before including the
# header. Five arms: (a) a wrong hash ALONE now passes silently - the half
# proving the default gate does not look at it; (b) the same wrong hash plus
# the opt-in macro raises the ABI mismatch; (c) and (d) a wrong major or minor
# raise the version mismatch regardless of the opt-in; (e) the opt-in macro
# alone, hash untouched, loads and calls clean - the configuration both
# consumers ship. Each arm is its own translation unit of capi/handshake.h,
# with its own macros, symbol names and static handshake state; one library
# holds all five, so they compile once. Arm (a) probes through its version
# accessors: they are allocation-free stubs, so the handshake still runs on
# their first resolution without touching a sampler. The other arms read the
# handle spec already holds - no arm owns a sampler, so nothing an arm
# resolves outlives the dyn.unload.
handshakeArms <- list(
  hash_alone = "#define DBARTS_C_API_HASH 0x0123456789abcdefULL",
  hash_exact = c(
    "#define DBARTS_C_API_HASH 0x0123456789abcdefULL",
    "#define DBARTS_REQUIRE_EXACT_ABI"
  ),
  major = "#define DBARTS_C_API_MAJOR 99",
  minor = "#define DBARTS_C_API_MINOR 99",
  exact = "#define DBARTS_REQUIRE_EXACT_ABI"
)
handshakeDir <- tempfile("capi-handshake")
dir.create(handshakeDir)
file.copy(
  system.file("tinytest", "capi", "handshake.h", package = "dbarts"),
  file.path(handshakeDir, "handshake.h")
)
handshakeSources <- paste0("handshake_", names(handshakeArms), ".c")
for (i in seq_along(handshakeArms)) {
  writeLines(
    c(
      handshakeArms[[i]],
      paste("#define HANDSHAKE_ARM", names(handshakeArms)[i]),
      '#include "handshake.h"'
    ),
    file.path(handshakeDir, handshakeSources[i])
  )
}
writeLines(
  sprintf('PKG_CPPFLAGS = -I"%s"', includeDir),
  file.path(handshakeDir, "Makevars")
)
handshakeLib <- compileCapiSource(
  handshakeDir,
  handshakeSources,
  "the handshake C API consumers"
)
handshakeDll <- dyn.load(handshakeLib)
ARM <- function(name, ...) {
  .Call(getNativeSymbolInfo(name, handshakeDll), ...)
}

expect_equal(ARM("versions_hash_alone"), c(1L, 0L))
expect_error(ARM("rows_hash_exact", ptr1), "dbarts C ABI mismatch")
expect_error(ARM("rows_major", ptr1), "dbarts C API version mismatch")
expect_error(ARM("rows_minor", ptr1), "dbarts C API version mismatch")
expect_equal(ARM("rows_exact", ptr1), n)

dyn.unload(handshakeLib)
rm(handshakeDll)

# the flat conduits refuse a non-finite value, as creation does, and the
# sampler runs on unharmed
specFinite <- dbarts(x, y, control = control, n.trees = 25L)
ptrFinite <- specFinite$getPointer()
expect_error(
  CALL("capi_set_response", ptrFinite, replace(y, 1L, Inf), FALSE),
  "dbarts_sampler_setResponse: response contains non-finite values"
)
expect_error(
  CALL("capi_set_offset", ptrFinite, replace(numeric(n), 1L, NaN), FALSE),
  "dbarts_sampler_setOffset: offset contains non-finite values"
)
expect_error(
  CALL("capi_set_sigma", ptrFinite, Inf),
  "dbarts_sampler_setSigma: sigma must be finite and positive"
)
finiteRun <- specFinite$run(0L, 2L)
expect_true(all(is.finite(finiteRun$sigma)))
rm(specFinite, ptrFinite, finiteRun)

# the test rows' offset: a value a row, added to the test fits a run reports
# and a draw callback reads and to nothing else, copied, and removed by NULL
testOffset <- seq(-1, 1, length.out = nrow(x.test))
withTest <- function(...) {
  sampler <- dbarts(x, y, x.test, control = control, n.trees = 25L, ...)
  CALL("capi_set_tree_storage", sampler$getPointer(), TRUE, 3L)
  sampler
}
setTestOffset <- function(sampler, value) {
  CALL("capi_set_test_offset", sampler$getPointer(), value)
}
runOf <- function(sampler) {
  CALL("capi_run", sampler$getPointer(), 0L, 3L, TRUE, TRUE)
}
predictOf <- function(sampler) {
  CALL("capi_predict", sampler$getPointer(), x.test, NULL)
}
bare <- withTest()
bareRun <- runOf(bare)
shifted <- bareRun
shifted$test <- as.vector(matrix(bareRun$test, nrow(x.test)) + testOffset)
viaC <- withTest()
expect_identical(setTestOffset(viaC, testOffset), 0L)
CALL("capi_recording_reset", 0L, 2L)
CALL("capi_set_recording_callback", viaC$getPointer(), TRUE, NA_integer_)
viaCRun <- runOf(viaC)
CALL("capi_set_recording_callback", viaC$getPointer(), FALSE, NA_integer_)
expect_identical(viaCRun, shifted)
expect_identical(
  CALL("capi_recording_report", 1L, 3L)$copies$test,
  shifted$test[2L * nrow(x.test) + seq_len(nrow(x.test))]
)
CALL("capi_recording_reset", 0L, 0L)
expect_identical(predictOf(viaC), predictOf(bare))
viaR <- withTest()
viaR$setTestOffset(testOffset)
expect_identical(runOf(viaR), shifted)
expect_identical(predictOf(viaR), predictOf(bare))
bareNext <- runOf(bare)
expect_identical(setTestOffset(viaC, NULL), 0L)
expect_identical(runOf(viaC), bareNext)

# each setter changes only the offset it names: with both in force from
# creation, one is set, removed and set again from C, and after each the fits
# and the data are those of a twin set from R
one <- x[, 1L] / 2
setOffset <- function(sampler, value) {
  CALL("capi_set_offset", sampler$getPointer(), value, FALSE)
}
for (which in c("test", "training")) {
  both <- lapply(1:2, function(i) withTest(offset = one, offset.test = 0.25))
  for (step in 1:3) {
    info <- paste(which, step)
    if (which == "test") {
      value <- list(testOffset, NULL, -testOffset)[[step]]
      status <- setTestOffset(both[[1L]], value)
      both[[2L]]$setTestOffset(value)
    } else {
      value <- list(x[, 2L], NULL, -x[, 2L])[[step]]
      status <- setOffset(both[[1L]], value)
      both[[2L]]$setOffset(value, updateScale = FALSE)
    }
    expect_identical(status, 0L, info = info)
    expect_identical(runOf(both[[1L]]), runOf(both[[2L]]), info = info)
    now <- both[[1L]]$data
    expect_identical(
      now@offset.test,
      if (which == "test") value else rep(0.25, nrow(x.test)),
      info = info
    )
    expect_identical(
      dbarts:::dataOffset(now),
      if (which == "test") one else value,
      info = info
    )
  }
}
rm(one, which, step, info, status, now)

# an offset far larger than the fits, there for one iteration, leaves no
# rounding of its size behind once 100 more are run, three at a time: the fits
# reported are the trees' again
far <- dbarts(x, y, x, control = control, n.trees = 25L)
CALL("capi_set_tree_storage", far$getPointer(), TRUE, 3L)
invisible(runOf(far))
expect_identical(setOffset(far, 1e16 * x[, 1L]), 0L)
invisible(runOf(far))
expect_identical(setOffset(far, NULL), 0L)
for (i in 1:34) {
  farRun <- runOf(far)
}
expect_equal(farRun$train, farRun$test, tolerance = 1e-10)
rm(far, farRun, i, setOffset)

# a NaN is refused, by predict too, and the offset in force stays
kept <- withTest(offset.test = testOffset)
for (bad in c(NaN, NA)) {
  expect_error(
    setTestOffset(kept, replace(testOffset, 20L, bad)),
    "dbarts_sampler_setTestOffset: testOffset contains NaN values",
    info = bad
  )
}
expect_identical(runOf(kept), shifted)
expect_error(
  CALL("capi_predict", kept$getPointer(), x.test, replace(testOffset, 1L, NaN)),
  "dbarts_sampler_predict: offsetTest contains NaN values"
)

# the count follows the test set: new test rows from R, and none, where values
# are refused and NULL has nothing to remove
expect_identical(setTestOffset(kept, NULL), 0L)
kept$setTestPredictorAndOffset(x.test[1:5, ], NULL)
fewer <- runOf(kept)$test
kept <- withTest()
invisible(runOf(kept))
kept$setTestPredictorAndOffset(x.test[1:5, ], NULL)
expect_identical(setTestOffset(kept, testOffset[1:5]), 0L)
expect_identical(
  runOf(kept)$test,
  as.vector(matrix(fewer, 5L) + testOffset[1:5])
)
kept$setTestPredictor(NULL)
expect_error(
  setTestOffset(kept, testOffset),
  "dbarts_sampler_setTestOffset: the sampler has no test rows"
)
expect_identical(setTestOffset(kept, NULL), 0L)
expect_null(kept$data@offset.test)

# a sampler of several forests has no one fit a row to add it to, with or
# without test rows, and never takes it
severalForests <- list(
  multinomial = dbarts(
    x,
    factor(rep(1:3, length.out = n)),
    x.test,
    family = "multinomial",
    control = control,
    n.trees = 5L
  ),
  amplitudes = dbarts(
    x,
    y,
    forests = list(forest(), forest(basis = ~ factor(rep(0:1, n / 2L)))),
    control = control,
    n.trees = 5L
  )
)
for (shape in names(severalForests)) {
  for (value in list(testOffset, NULL)) {
    expect_identical(
      setTestOffset(severalForests[[shape]], value),
      -1L,
      info = shape
    )
    expect_identical(
      CALL("capi_last_message"),
      paste0(
        "dbarts_sampler_setTestOffset: a sampler of several forests takes no ",
        "test offset of one value per row"
      ),
      info = shape
    )
  }
  expect_null(severalForests[[shape]]$data@offset.test, info = shape)
}
rm(testOffset, withTest, setTestOffset, runOf, predictOf, bare, bareRun)
rm(shifted, viaC, viaCRun, viaR, bareNext, both, kept, bad, fewer)
rm(severalForests, shape, value)
invisible(gc(FALSE))

# a negative-binomial row of count w draws w (y + r) Polya-Gamma units a
# sweep, so the flat response conduit holds a counted sampler to the cap
# $setResponse states, r read as the number a drawn shape's prior passes with
# chance 1e-6 (138); the counts reach the sampler through the bridge entry,
# which the fitting functions do not yet open
countY <- as.double(rpois(n, 3))
nbinomCounts <- dbarts(
  x,
  countY,
  family = "nbinom",
  control = control,
  n.trees = 5L
)
.Call(
  dbarts:::C_dbarts_bartcore_setWeights,
  nbinomCounts$getPointer(),
  replace(rep(1, n), 1L, 2),
  FALSE,
  FALSE,
  NULL
)
expect_error(
  CALL(
    "capi_set_response",
    nbinomCounts$getPointer(),
    replace(countY, 1L, 499870),
    FALSE
  ),
  paste0(
    "dbarts_sampler_setResponse: family \"nbinom\" requires 'weights' times ",
    "(y + r) no larger than 1000000"
  ),
  fixed = TRUE
)
# 2 (499860 + 138.2) is under it
expect_equal(
  CALL(
    "capi_set_response",
    nbinomCounts$getPointer(),
    replace(countY, 1L, 499860),
    FALSE
  ),
  0L
)
rm(countY, nbinomCounts)

# a binomial sampler (the counts slot under logistic) refuses a flat response
# on the flat conduit in $setResponse's words
binomialControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 2L,
  n.burn = 0L,
  updateState = FALSE,
  seed = 5L
)
binaryFit <- dbarts(
  x,
  as.double(y > median(y)),
  family = "logistic",
  control = binomialControl,
  n.trees = 5L
)
binomialData <- dbarts:::engineData(binaryFit$data)
binomialData@counts <- cbind(rep(1L, n), rep(2L, n))
binomialData@y <- rep(3, n)
ptrBinomial <- .Call(
  dbarts:::C_dbarts_bartcore_create,
  binomialControl,
  binaryFit$model,
  binomialData,
  "logistic",
  NULL,
  NULL
)
expect_equal(CALL("capi_set_response", ptrBinomial, rep(1, n), FALSE), -1L)
expect_identical(
  CALL("capi_last_message"),
  paste0(
    "dbarts_sampler_setResponse: its response is the n x 2 count pair of ",
    "successes and failures, which this entry, taking one vector, does not ",
    "read; pass the pair, or the successes against the trials held, to the R ",
    "sampler's $setResponse, or make a new sampler"
  )
)
rm(binaryFit, binomialData, ptrBinomial)

# a call that is served answers 0; one wrongly refused answers its message
# here, so that it is counted and the file runs on
served <- function(...) tryCatch(CALL(...), error = conditionMessage)
# a family with no response scale has none to re-derive, so a probit, logistic
# or ordinal sampler that holds saved draws takes both calls with updateScale
# true (dec-B481), the saved draws as they were
yBinary <- as.double(y > median(y))
yOrdinal <- as.double(cut(y, quantile(y, 0:3 / 3), include.lowest = TRUE))
for (kind in c("probit", "logistic", "ordinal")) {
  responseOf <- if (kind == "ordinal") yOrdinal else yBinary
  specFree <- dbarts(
    x,
    responseOf,
    family = kind,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 3L,
      n.burn = 10L,
      keepTrees = TRUE,
      updateState = FALSE,
      seed = 99L
    ),
    n.trees = 8L
  )
  invisible(specFree$run())
  ptrFree <- specFree$getPointer()
  freeDraws <- specFree$predict(x.test)
  expect_equal(
    served(
      "capi_set_response",
      ptrFree,
      # the flat door counts ordinal categories from 0
      if (kind == "ordinal") rev(responseOf) - 1 else rev(responseOf),
      TRUE
    ),
    0L,
    info = kind
  )
  expect_equal(
    served("capi_set_offset", ptrFree, rep(-5, n), TRUE),
    0L,
    info = kind
  )
  expect_equal(served("capi_set_offset", ptrFree, NULL, TRUE), 0L, info = kind)
  expect_identical(specFree$predict(x.test), freeDraws, info = kind)
}
rm(yBinary, yOrdinal, responseOf, specFree, ptrFree, freeDraws, kind, served)

# the flat door takes an ordinal response from 0, as every category code in
# dbarts.h counts, and R's $setResponse from 1: the same swap through either
# gives the same draws, and the range each door refuses is its own
yOrdinal <- as.double(cut(y, quantile(y, 0:3 / 3), include.lowest = TRUE))
ordinalSampler <- function() {
  dbarts(
    x,
    yOrdinal,
    family = "ordinal",
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 3L,
      n.burn = 5L,
      updateState = FALSE,
      seed = 17L
    ),
    n.trees = 8L
  )
}
viaFlat <- ordinalSampler()
viaR <- ordinalSampler()
CALL("capi_set_response", viaFlat$getPointer(), rev(yOrdinal) - 1, FALSE)
viaR$setResponse(rev(yOrdinal))
expect_identical(viaFlat$run()$train, viaR$run()$train)
expect_error(
  CALL("capi_set_response", viaFlat$getPointer(), yOrdinal, FALSE),
  "dbarts_sampler_setResponse: an ordinal response must be an integer category index in [0, 2]",
  fixed = TRUE
)
expect_error(
  CALL("capi_set_response", viaFlat$getPointer(), yOrdinal - 2, FALSE),
  "in [0, 2]",
  fixed = TRUE
)
expect_error(viaR$setResponse(yOrdinal - 1), "in [1, 3]", fixed = TRUE)
rm(yOrdinal, ordinalSampler, viaFlat, viaR)

# a store too large to hold raises from the flat setter rather than aborting,
# and leaves the store at its previous capacity: the allocation's exception
# leaves the entry as its status, with the store's own words
specStorage <- dbarts(x, y, control = control, n.trees = 25L)
ptrStorage <- specStorage$getPointer()
CALL("capi_set_tree_storage", ptrStorage, TRUE, 3L)
expect_error(
  CALL("capi_set_tree_storage", ptrStorage, TRUE, -1L),
  "^saved-tree storage of this many samples exceeds the addressable size$"
)
invisible(specStorage$run(0L, 3L))
expect_identical(dim(specStorage$predict(x))[2L], 3L)
rm(specStorage, ptrStorage)

# a store switched on through the flat API survives a save and load: the
# state the R object stores carries it, and the re-created sampler takes its
# capacity, so predict and run work as on the live one
storageControl <- control
storageControl@keepTrees <- FALSE
specFlatStore <- dbarts(x, y, control = storageControl, n.trees = 25L)
CALL("capi_set_tree_storage", specFlatStore$getPointer(), TRUE, 4L)
invisible(specFlatStore$run(3L, 4L))
specFlatStore$storeState()
livePredict <- specFlatStore$predict(x)
reloaded <- reloadOf(specFlatStore)
expect_identical(reloaded$predict(x), livePredict)
expect_silent(invisible(reloaded$run(0L, 1L)))
rm(specFlatStore, reloaded, storageControl, livePredict)
invisible(gc(FALSE))

# ---- THE FITTED-VALUE AND SPLIT-COUNT WIDTHS. Every buffer below is sized by
# the documented layout from an F and a V computed in R - F the count matrix's
# column count (1 off multinomial), V the sampler's own forest count - and
# carries a canaried tail K bodies long, so a write past the documented size
# shows as a tail that moved. Every channel the flat struct carries is then
# compared bitwise against what the R route returns on the same seed.

tailFactor <- 3L
widths <- function(sampler, numFitted) {
  c(numFitted, dbarts:::bartcoreNumForests(sampler$getPointer()))
}
channelOk <- function(channel) {
  isTRUE(channel$tail.intact)
}

set.seed(77)
nW <- 40L
xW <- matrix(runif(nW * 3L), nW, 3L)
zW <- rbinom(nW, 1L, 0.5)
wW <- runif(nW)
yW <- xW[, 1L] + zW * (1 + xW[, 2L]) + wW * xW[, 3L] + rnorm(nW, sd = 0.2)
xTestW <- xW[1:6, , drop = FALSE]
KW <- 3L
countsW <- matrix(rpois(nW * KW, 1.2), nW, KW)
countsW[rowSums(countsW) == 0L, 1L] <- 1L
storage.mode(countsW) <- "integer"
widthControl <- function(keepTrees = TRUE) {
  dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 4L,
    keepTrees = keepTrees,
    updateState = FALSE,
    seed = 21L
  )
}
gaussianW <- function(keepTrees = TRUE) {
  dbarts(xW, yW, test = xTestW, control = widthControl(keepTrees), n.trees = 8L)
}
multinomialW <- function(keepTrees = TRUE) {
  dbarts(
    dbartsData(xW, counts = countsW, test = xTestW),
    family = "multinomial",
    control = widthControl(keepTrees),
    n.trees = 8L
  )
}
bcfW <- function() {
  dbarts(
    xW,
    yW,
    forests = list(forest(), forest(basis = ~ factor(zW))),
    control = widthControl(),
    n.trees = 8L
  )
}
threeW <- function() {
  dbarts(
    xW,
    yW,
    forests = list(
      forest(),
      forest(basis = ~ factor(zW)),
      forest(basis = ~wW)
    ),
    control = widthControl(),
    n.trees = 8L
  )
}

# the widths the facts state, each against its R-side count: F is K, 1, 1, 1 and V is K, 1,
# 1, 2 on multinomial, gaussian, probit and BCF
probitW <- dbarts(
  xW,
  as.numeric(yW > 1),
  family = "probit",
  control = widthControl(),
  n.trees = 8L
)
for (case in list(
  list(sampler = multinomialW(), F = KW),
  list(sampler = gaussianW(), F = 1L),
  list(sampler = probitW, F = 1L),
  list(sampler = bcfW(), F = 1L)
)) {
  expected <- widths(case$sampler, case$F)
  factsW <- CALL("capi_info", case$sampler$getPointer())
  expect_equal(factsW$numFittedValuesPerObservation, expected[1L])
  expect_equal(factsW$numVariableCountForests, expected[2L])
}

# the gaussian parity check comes first: a flat run and an R run of two
# identically seeded samplers agree on every channel both carry
flatG <- gaussianW()
rG <- gaussianW()
widthG <- widths(flatG, 1L)
outG <- CALL(
  "capi_run_canaried",
  flatG$getPointer(),
  3L,
  4L,
  widthG[1L],
  widthG[2L],
  tailFactor
)
runG <- rG$run(3L, 4L)
expect_identical(outG$sigma$body, as.vector(runG$sigma))
expect_identical(outG$train$body, as.vector(runG$train))
expect_identical(outG$test$body, as.vector(runG$test))
expect_identical(outG$varcount$body, as.vector(runG$varcount))
expect_true(all(is.finite(outG$logLikelihood$body)))
for (channel in c("k", "varprobs", "shape", "residualDf")) {
  expect_true(outG[[channel]]$body.untouched, info = channel)
}
for (channel in names(outG)) {
  expect_true(channelOk(outG[[channel]]), info = channel)
}

# multinomial: K fitted values per observation and K split-count sets, the
# softmax probabilities with every row of K summing to 1, sigma the pinned 1,
# and the log-likelihood the engine's quiet NaN in every word
flatM <- multinomialW()
rM <- multinomialW()
widthM <- widths(flatM, KW)
outM <- CALL(
  "capi_run_canaried",
  flatM$getPointer(),
  3L,
  4L,
  widthM[1L],
  widthM[2L],
  tailFactor
)
runM <- rM$run(3L, 4L)
expect_true(all(outM$sigma$body == 1))
expect_identical(outM$train$body, as.vector(runM$train))
expect_identical(outM$test$body, as.vector(runM$test))
expect_true(all(abs(apply(runM$train, c(1L, 3L, 4L), sum) - 1) < 1e-12))
expect_identical(outM$varcount$body, as.vector(runM$varcount))
expect_true(outM$logLikelihood$all.quiet.nan)
for (channel in c("k", "varprobs", "shape", "residualDf")) {
  expect_true(outM[[channel]]$body.untouched, info = channel)
}
for (channel in names(outM)) {
  expect_true(channelOk(outM[[channel]]), info = channel)
}

# BCF and a three-forest sampler: one split-count set per mean forest, the
# prognostic forest's first
flatB <- bcfW()
widthB <- widths(flatB, 1L)
outB <- CALL(
  "capi_run_canaried",
  flatB$getPointer(),
  3L,
  4L,
  widthB[1L],
  widthB[2L],
  tailFactor
)
expect_identical(outB$varcount$body, as.vector(bcfW()$run(3L, 4L)$varcount))
expect_true(channelOk(outB$varcount))
flatT <- threeW()
widthT <- widths(flatT, 1L)
expect_equal(widthT[2L], 3L)
expect_equal(CALL("capi_info", flatT$getPointer())$numVariableCountForests, 3L)
outT <- CALL(
  "capi_run_canaried",
  flatT$getPointer(),
  3L,
  4L,
  widthT[1L],
  widthT[2L],
  tailFactor
)
runT <- threeW()$run(3L, 4L)
expect_identical(outT$varcount$body, as.vector(runT$varcount))
expect_identical(dim(runT$varcount), c(3L, 3L, 4L, 2L))
expect_true(channelOk(outT$varcount))

# the callback sees F and V equal to the facts' on every multi-forest model
for (build in list(multinomialW, bcfW, threeW)) {
  sampler <- build()
  ptrW <- sampler$getPointer()
  factsW <- CALL("capi_info", ptrW)
  CALL("capi_draw_reset", -1L)
  CALL("capi_set_draw_callback", ptrW, TRUE)
  invisible(CALL(
    "capi_run_canaried",
    ptrW,
    0L,
    2L,
    factsW$numFittedValuesPerObservation,
    factsW$numVariableCountForests,
    tailFactor
  ))
  CALL("capi_set_draw_callback", ptrW, FALSE)
  report <- CALL("capi_draw_report")
  expect_equal(
    report$num.fitted.values.per.observation,
    factsW$numFittedValuesPerObservation
  )
  expect_equal(
    report$num.variable.count.forests,
    factsW$numVariableCountForests
  )
}

# ---- THE FACTS, each against R's view of the same sampler, on every kind that
# answers one of them differently
factsControl <- dbartsControl(
  n.chains = 2L,
  n.threads = 2L,
  updateState = FALSE,
  seed = 21L
)
treatedW <- function(...) {
  dbarts(
    xW,
    yW,
    forests = list(
      forest(n.trees = 12L),
      forest(basis = ~ factor(zW), n.trees = 5L)
    ),
    control = factsControl,
    ...
  )
}
varianceW <- function(...) {
  dbarts(
    xW,
    ...,
    variance = varianceForest(n.trees = 4L),
    control = factsControl,
    n.trees = 10L
  )
}
expectedFacts <- function(...) {
  facts <- list(
    numObservations = nW,
    numPredictors = 3L,
    numTestObservations = 0L,
    numChains = 2L,
    numForests = 1L,
    numSavedSamples = 0L,
    numFittedValuesPerObservation = 1L,
    numVariableCountForests = 1L,
    family = familyConstants[["gaussian"]],
    kIsSampled = 0L,
    usesDart = 0L,
    usesVarianceForest = 0L,
    usesStudentResidual = 0L,
    numTrees = 10L
  )
  utils::modifyList(facts, list(...))
}
heldFacts <- list(
  dart = list(
    dbarts(
      xW,
      yW,
      split.probs = dart(),
      control = factsControl,
      n.trees = 10L
    ),
    expectedFacts(usesDart = 1L)
  ),
  probit = list(
    dbarts(
      xW,
      as.numeric(yW > 1),
      test = xTestW,
      control = factsControl,
      n.trees = 10L
    ),
    expectedFacts(
      numTestObservations = 6L,
      family = familyConstants[["probit"]],
      kIsSampled = 1L
    )
  ),
  student = list(
    dbarts(
      xW,
      yW,
      family = student(),
      control = factsControl,
      n.trees = 10L
    ),
    expectedFacts(usesStudentResidual = 1L)
  ),
  treated = list(
    treatedW(),
    expectedFacts(
      numForests = 2L,
      numVariableCountForests = 2L,
      numTrees = c(12L, 5L)
    )
  ),
  multinomial = list(
    dbarts(
      dbartsData(xW, counts = countsW),
      family = "multinomial",
      control = factsControl,
      n.trees = 10L
    ),
    expectedFacts(
      numForests = KW,
      numFittedValuesPerObservation = KW,
      numVariableCountForests = KW,
      family = familyConstants[["multinomial"]],
      numTrees = rep(10L, KW)
    )
  ),
  variance = list(varianceW(yW), expectedFacts(usesVarianceForest = 1L)),
  variance.aft = list(
    varianceW(
      structure(
        cbind(time = exp(yW), status = rep(1:0, c(nW - 4L, 4L))),
        class = "Surv",
        type = "right"
      ),
      family = "aft"
    ),
    expectedFacts(
      family = familyConstants[["aft"]],
      usesVarianceForest = 1L
    )
  )
)
for (name in names(heldFacts)) {
  sampler <- heldFacts[[name]][[1L]]
  facts <- CALL("capi_info", sampler$getPointer())
  expect_equal(facts, heldFacts[[name]][[2L]], info = name)
  # what the two flags predict: whether a run writes a residual df, and whether
  # there is a sigma to read
  if (facts$numForests == 1L) {
    written <- CALL("capi_run_residual_df", sampler$getPointer(), 0L, 2L)
    expect_identical(
      !anyNA(written),
      facts$usesStudentResidual == 1L,
      info = name
    )
  }
  expect_identical(
    is.null(CALL("capi_get_sigmas", sampler$getPointer())),
    facts$usesVarianceForest == 1L,
    info = name
  )
}
sampler <- heldFacts$variance[[1L]]
sampler$setVarianceForest(power = 3)
expect_equal(CALL("capi_info", sampler$getPointer())$usesVarianceForest, 1L)
copied <- sampler$copy()
expect_equal(CALL("capi_info", copied$getPointer())$usesVarianceForest, 1L)

# a read is as things stand at the call: the draws stored by a run, a store
# emptied, and R's change of the test rows and of the data
sampler <- gaussianW()
savedOf <- function() CALL("capi_info", sampler$getPointer())$numSavedSamples
expect_equal(savedOf(), 0L)
invisible(CALL("capi_run", sampler$getPointer(), 0L, 3L, FALSE, FALSE))
expect_equal(savedOf(), 3L)
invisible(CALL("capi_run", sampler$getPointer(), 0L, 3L, FALSE, FALSE))
expect_equal(savedOf(), 4L)
CALL("capi_set_tree_storage", sampler$getPointer(), TRUE, 9L)
expect_equal(savedOf(), 0L)
sampler$setTestPredictor(xTestW[1:2, ])
expect_equal(CALL("capi_info", sampler$getPointer())$numTestObservations, 2L)
sampler$setData(dbartsData(xW[1:30, ], yW[1:30]))
expect_equal(CALL("capi_info", sampler$getPointer())$numObservations, 30L)

# what a read writes, by the byte: nothing a caller sets, nothing past the sizes
# it states, and each forest at its own stride
sizes <- CALL("capi_info_sizes")
ptrTreated <- treatedW()$getPointer()
infoBytes <- function(
  length,
  slots,
  stride = NULL,
  structSize = NULL,
  init = 0L
) {
  CALL(
    "capi_info_bytes",
    ptrTreated,
    init,
    structSize,
    as.integer(length),
    stride,
    as.integer(slots)
  )
}
headSize <- 4L * sizes[["forest"]]
everyField <- c(headSize, sizes[["last.end"]] - 1L)
# a short array, a long one, none, and one of no length whose stride is unread
bytes <- infoBytes(1L, 2L)
expect_identical(bytes$status, 0L)
expect_identical(bytes$written, everyField)
expect_identical(bytes$numTrees, c(12, NA))
bytes <- infoBytes(4L, 4L)
expect_identical(bytes$numTrees, c(12, 5, NA, NA))
bytes <- infoBytes(4L, 0L)
expect_identical(bytes$status, 0L)
expect_identical(bytes$written, everyField)
bytes <- infoBytes(0L, 2L, 0L)
expect_identical(bytes$status, 0L)
expect_identical(bytes$written, everyField)
expect_identical(bytes$numTrees, c(NA_real_, NA_real_))
# elements larger than the library's, at a stride that aligns none past the first
bytes <- infoBytes(4L, 3L, sizes[["forest"]] + 13L)
expect_identical(bytes$numTrees, c(12, 5, NA))
expect_true(all(bytes$tail.intact))
# a struct that ends before the last fields leaves them, and one too small to be
# read, like an element too small, leaves everything
bytes <- infoBytes(2L, 2L, structSize = sizes[["last.end"]])
expect_identical(bytes$written, everyField)
refusedBytes <- function(message, ...) {
  bytes <- infoBytes(2L, 2L, ...)
  expect_identical(bytes$status, -2L, info = message)
  expect_identical(bytes$written, c(NA_integer_, NA_integer_), info = message)
  expect_identical(bytes$numTrees, c(NA_real_, NA_real_), info = message)
  expect_identical(
    CALL("capi_last_message"),
    paste0("dbarts_sampler_getInfo: ", message)
  )
}
refusedBytes(
  paste0(
    "info.structSize is 0 - set it to sizeof(dbarts_sampler_info) (e.g. ",
    "dbarts_sampler_info s = DBARTS_SAMPLER_INFO_INIT, or ",
    "dbarts_sampler_info_init(&s, sizeof s))"
  ),
  structSize = 0L
)
refusedBytes(
  paste(
    "structSize",
    sizes[["last.end"]] - 1L,
    "is smaller than any dbarts_sampler_info"
  ),
  structSize = sizes[["last.end"]] - 1L
)
strideMessage <-
  "info.forestStride is 0 - set it to sizeof(dbarts_forest_info)"
refusedBytes(strideMessage, stride = 0L)
refusedBytes(
  "info.forestStride 4 is smaller than any dbarts_forest_info",
  stride = 4L
)
# the entry's initializer leaves the stride for its caller to set
refusedBytes(strideMessage, init = 1L)
bytes <- infoBytes(2L, 2L, sizes[["forest"]], init = 1L)
expect_identical(bytes$numTrees, c(12, 5))

# the one entry that answers during a run, from either callback, inline and on
# two threads, with k drawn: what it says there is what it said before the run
getInfoEntry <- length(CALL("capi_entry_names")$in.run)
for (threads in 1:2) {
  for (which in 1:2) {
    info <- paste("callback", which, "threads", threads)
    sampler <- dbarts(
      xW,
      yW,
      leaf.prior = normal(k = chi(1.5, 2)),
      control = dbartsControl(
        n.chains = 2L,
        n.threads = threads,
        n.samples = 5L,
        keepTrees = TRUE,
        updateState = FALSE,
        seed = 3L
      ),
      n.trees = 10L
    )
    ptr <- sampler$getPointer()
    invisible(CALL("capi_run", ptr, 0L, 2L, FALSE, FALSE))
    before <- CALL("capi_info", ptr)
    expect_equal(c(before$numSavedSamples, before$kIsSampled), 2:1)
    CALL("capi_set_in_run", ptr, getInfoEntry, which)
    invisible(CALL("capi_run", ptr, 0L, 3L, FALSE, FALSE))
    expect_identical(CALL("capi_in_run_answer"), 0L, info = info)
    expect_identical(CALL("capi_in_run_info"), before, info = info)
    before$numSavedSamples <- 5L
    expect_identical(CALL("capi_info", ptr), before, info = info)
  }
}
# and from a closure during the R object's own run
ptr <- dbarts(
  xW,
  yW,
  control = dbartsControl(n.chains = 1L, updateState = FALSE, seed = 3L),
  n.trees = 10L
)$getPointer()
before <- CALL("capi_info", ptr)
inside <- NULL
invisible(.Call(
  dbarts:::C_dbarts_bartcore_runWithCallback,
  ptr,
  0L,
  2L,
  list(),
  function(i) {
    inside <<- CALL("capi_info", ptr)
    NULL
  },
  environment()
))
expect_identical(inside, before)
rm(heldFacts, sampler, copied, ptr, ptrTreated, bytes, before, inside)
invisible(gc(FALSE))

# predict, against $predict on the same sampler, with and without tree storage
for (keepTrees in c(TRUE, FALSE)) {
  sampler <- gaussianW(keepTrees)
  invisible(sampler$run(3L, 4L))
  flatPredict <- CALL(
    "capi_predict_canaried",
    sampler$getPointer(),
    xTestW,
    NULL,
    1L,
    tailFactor
  )
  expect_equal(flatPredict$status, 0L)
  expect_identical(flatPredict$out$body, as.vector(sampler$predict(xTestW)))
  expect_true(channelOk(flatPredict$out))

  sampler <- multinomialW(keepTrees)
  invisible(sampler$run(3L, 4L))
  flatPredict <- CALL(
    "capi_predict_canaried",
    sampler$getPointer(),
    xTestW,
    NULL,
    KW,
    tailFactor
  )
  expect_equal(flatPredict$status, 0L)
  expect_identical(flatPredict$out$body, as.vector(sampler$predict(xTestW)))
  expect_true(channelOk(flatPredict$out))
}

# the offset arms. A gaussian offset still adds after the fit
sampler <- gaussianW()
invisible(sampler$run(3L, 4L))
offsetG <- seq(-1, 1, length.out = nrow(xTestW))
flatPredict <- CALL(
  "capi_predict_canaried",
  sampler$getPointer(),
  xTestW,
  offsetG,
  1L,
  tailFactor
)
expect_identical(
  flatPredict$out$body,
  as.vector(sampler$predict(xTestW, offset = offsetG))
)

# a multinomial one is rows x K, entering before the softmax, bitwise R's
sampler <- multinomialW()
invisible(sampler$run(3L, 4L))
offsetM <- cbind(0.5 * xTestW[, 1L], -0.3, 0.2 * xTestW[, 2L])
flatPredict <- CALL(
  "capi_predict_canaried",
  sampler$getPointer(),
  xTestW,
  offsetM,
  KW,
  tailFactor
)
expect_equal(flatPredict$status, 0L)
expect_identical(
  flatPredict$out$body,
  as.vector(sampler$predict(xTestW, offset = offsetM))
)
expect_true(channelOk(flatPredict$out))
expect_false(identical(
  flatPredict$out$body,
  as.vector(sampler$predict(xTestW))
))
# a non-finite entry raises, as R's does: an infinite one has no softmax
for (bad in c(Inf, -Inf, NaN)) {
  expect_error(
    CALL(
      "capi_predict_canaried",
      sampler$getPointer(),
      xTestW,
      replace(offsetM, 2L, bad),
      KW,
      tailFactor
    ),
    "dbarts_sampler_predict: offset requires every category offset entry",
    info = bad
  )
}
rm(bad)
# and the conduits a softmax has no use for answer -1
expect_equal(CALL("capi_set_response", sampler$getPointer(), yW, FALSE), -1L)
expect_equal(
  CALL("capi_set_offset", sampler$getPointer(), numeric(nW), FALSE),
  -1L
)

# a sampler given a category offset from R - a train one, or only a test one -
# refuses a predict that names none, and an all-zero matrix asks for the
# offset-free surface exactly as R's does
trainOffsetW <- cbind(0.4 * xW[, 1L], -0.2, 0.3 * xW[, 3L])
testOffsetW <- cbind(0.1, 0.5 * xTestW[, 2L], -0.4)
zeroOffsetW <- matrix(0, nrow(xTestW), KW)
withTrain <- multinomialW()
withTrain$setCategoryOffset(trainOffsetW, updateState = FALSE)
withTest <- multinomialW()
withTest$setCategoryTestOffset(testOffsetW)
for (sampler in list(withTrain, withTest)) {
  invisible(sampler$run(3L, 4L))
  expect_error(
    CALL(
      "capi_predict_canaried",
      sampler$getPointer(),
      xTestW,
      NULL,
      KW,
      tailFactor
    ),
    "dbarts_sampler_predict: this sampler carries an n x K category offset"
  )
  expect_error(sampler$predict(xTestW), "carries an n x K category offset")
  flatPredict <- CALL(
    "capi_predict_canaried",
    sampler$getPointer(),
    xTestW,
    zeroOffsetW,
    KW,
    tailFactor
  )
  expect_identical(
    flatPredict$out$body,
    as.vector(sampler$predict(xTestW, offset = zeroOffsetW))
  )
}
rm(
  flatG,
  rG,
  flatM,
  rM,
  flatB,
  flatT,
  runT,
  probitW,
  sampler,
  withTrain,
  withTest,
  outG,
  outM,
  outB,
  outT,
  runG,
  runM,
  flatPredict
)
invisible(gc(FALSE))

# EVERY CHANNEL THE FIT CARRIES reaches a registered callback, whether or not
# the run stores it: the recording callback notes the channels each call hands
# over and copies each one at draw 2 of chain 2. Each arm runs 3 draws on 2
# chains and 2 threads, with results NULL and with every dbarts_results field,
# and through the R run at keepFits TRUE and FALSE; under one seed each copy
# equals the array of the route that stores it (the flat route: train, test,
# varcount, varprobs, the log-likelihood; the R route: the thresholds, the
# variance pair, forestFits and glue). So storing or not moves no draw either.
set.seed(31)
nC <- 60L
pC <- 3L
nTestC <- 8L
xC <- matrix(runif(nC * pC), nC, pC)
xTestC <- matrix(runif(nTestC * pC), nTestC, pC)
zC <- rbinom(nC, 1L, 0.5)
yC <- xC[, 1L] + zC * (1 + xC[, 2L]) + (0.2 + xC[, 3L]) * rnorm(nC, sd = 0.3)
ordinalC <- cut(xC[, 1L] + rnorm(nC, sd = 0.2), 3L, labels = FALSE)
timeC <- exp(yC / 2)
statusC <- rbinom(nC, 1L, 0.7)
channelControl <- function(keepFits = TRUE) {
  dbartsControl(
    n.chains = 2L,
    n.threads = 2L,
    updateState = FALSE,
    seed = 17L,
    keepFits = keepFits
  )
}
channelArms <- list(
  dart = list(
    build = function(keepFits = TRUE) {
      dbarts(
        xC,
        yC,
        test = xTestC,
        split.probs = dart(),
        control = channelControl(keepFits),
        n.trees = 8L
      )
    },
    channels = c("train", "test", "varprobs", "logLikelihood", "varcount")
  ),
  ordinal = list(
    build = function(keepFits = TRUE) {
      dbarts(
        xC,
        ordinalC,
        test = xTestC,
        family = "ordinal",
        control = channelControl(keepFits),
        n.trees = 8L
      )
    },
    channels = c(
      "train",
      "test",
      "logLikelihood",
      "thresholds",
      "varcount",
      "latents"
    )
  ),
  variance = list(
    build = function(keepFits = TRUE) {
      dbarts(
        xC,
        yC,
        test = xTestC,
        variance = varianceForest(n.trees = 4L),
        control = channelControl(keepFits),
        n.trees = 8L
      )
    },
    channels = c(
      "train",
      "test",
      "variance",
      "varianceTest",
      "logLikelihood",
      "varcount"
    )
  ),
  aft = list(
    build = function(keepFits = TRUE) {
      dbarts(
        xC,
        cbind(timeC, statusC),
        test = xTestC,
        family = "aft",
        variance = varianceForest(n.trees = 4L),
        control = channelControl(keepFits),
        n.trees = 8L
      )
    },
    channels = c(
      "train",
      "test",
      "variance",
      "varianceTest",
      "logLikelihood",
      "varcount",
      "latents"
    )
  ),
  bcf = list(
    build = function(keepFits = TRUE) {
      dbarts(
        xC,
        yC,
        forests = list(forest(), forest(basis = ~ factor(zC))),
        control = channelControl(keepFits),
        n.trees = 8L
      )
    },
    channels = c("train", "forestFits", "glue", "varcount")
  )
)
recordingCallback <- THROW(
  "throwing_adapt",
  CALL("capi_recording_function"),
  CALL("capi_recording_context")
)
# chain 2's draw 2 of an array whose leading extent is perDraw, draws and then
# chains varying slowest
drawOf <- function(values, perDraw) {
  slot <- 1L * 3L + 1L
  as.vector(values)[slot * perDraw + seq_len(perDraw)]
}
flatRecording <- function(sampler, every, channels = NA_integer_) {
  CALL("capi_recording_reset", 1L, 1L)
  CALL("capi_set_recording_callback", sampler$getPointer(), TRUE, channels)
  stored <- CALL("capi_run_every", sampler$getPointer(), 5L, 3L, every)
  CALL("capi_set_recording_callback", sampler$getPointer(), FALSE, NA_integer_)
  list(stored = stored, report = CALL("capi_recording_report", 2L, 3L))
}
rRecording <- function(sampler) {
  CALL("capi_recording_reset", 1L, 1L)
  stored <- sampler$run(
    5L,
    3L,
    callback = recordingCallback,
    n.callback.values = 1L
  )
  list(stored = stored, report = CALL("capi_recording_report", 2L, 3L))
}
for (armName in names(channelArms)) {
  arm <- channelArms[[armName]]
  flatNone <- flatRecording(arm$build(), FALSE)
  flatEvery <- flatRecording(arm$build(), TRUE)
  rKept <- rRecording(arm$build(TRUE))
  rDropped <- rRecording(arm$build(FALSE))
  reports <- list(
    flat.null = flatNone$report,
    flat.every = flatEvery$report,
    r.keepFits = rKept$report,
    r.noFits = rDropped$report
  )
  for (route in names(reports)) {
    report <- reports[[route]]
    info <- paste(armName, route)
    expect_identical(report$calls, c(3L, 3L), info = info)
    expect_true(report$steady, info = info)
    for (chain in 1:2) {
      expect_identical(report$channels[[chain]], arm$channels, info = info)
    }
    # every route hands over the same draw
    expect_identical(report$copies, flatNone$report$copies, info = info)
    expect_identical(report$sigma, flatNone$report$sigma, info = info)
  }
  copies <- flatNone$report$copies
  flat <- flatEvery$stored
  expect_identical(copies$train, drawOf(flat$train, nC), info = armName)
  expect_identical(
    copies$varcount,
    as.double(drawOf(flat$varcount, length(copies$varcount))),
    info = armName
  )
  if ("test" %in% arm$channels) {
    expect_identical(copies$test, drawOf(flat$test, nTestC), info = armName)
  }
  if ("varprobs" %in% arm$channels) {
    expect_identical(copies$varprobs, drawOf(flat$varprobs, pC), info = armName)
  }
  if ("logLikelihood" %in% arm$channels) {
    expect_identical(
      copies$logLikelihood,
      drawOf(flat$logLikelihood, nC),
      info = armName
    )
  }
  stored <- rKept$stored
  if ("thresholds" %in% arm$channels) {
    expect_identical(
      copies$thresholds,
      drawOf(stored$thresholds, flatNone$report$num.ordinal.thresholds),
      info = armName
    )
  }
  if ("variance" %in% arm$channels) {
    expect_identical(copies$variance, drawOf(stored$variance, nC))
    expect_identical(copies$varianceTest, drawOf(stored$varianceTest, nTestC))
  }
  if ("forestFits" %in% arm$channels) {
    expect_identical(copies$forestFits, drawOf(stored$forestFits, 2L * nC))
    expect_identical(copies$glue, drawOf(stored$glue, 3L))
  }
  # a variance forest has no single residual scale: sigma is NaN in every
  # draw the callback sees and every draw the flat run stores; elsewhere the
  # callback's sigma is the stored one
  if ("variance" %in% arm$channels) {
    expect_true(all(is.nan(flatNone$report$sigma)), info = armName)
    expect_true(all(is.nan(flat$sigma)), info = armName)
    expect_null(stored$sigma, info = armName)
  } else {
    expect_identical(as.vector(flatNone$report$sigma), flat$sigma)
    expect_identical(as.vector(flatNone$report$sigma), as.vector(stored$sigma))
  }
}

# A callback gets the channels it names that the fit carries, the ones the run
# stores, and no other. Each flag alone, with results NULL, hands over that
# channel where the fit carries it and nothing else, the draw it hands over
# the one every channel's registration does; with every dbarts_results array
# stored and no channel named, the ones those arrays hold.
channelFlags <- CALL("capi_draw_channel_flags")
# DBARTS_DRAW_ALL is those flags and no other bit
expect_identical(CALL("capi_draw_all"), Reduce(bitwOr, channelFlags))
for (armName in names(channelArms)) {
  arm <- channelArms[[armName]]
  everyCopy <- flatRecording(arm$build(), FALSE)$report$copies
  for (flag in names(channelFlags)) {
    named <- if (flag == "variance") c("variance", "varianceTest") else flag
    report <- flatRecording(arm$build(), FALSE, channelFlags[[flag]])$report
    info <- paste(armName, flag)
    expected <- intersect(arm$channels, named)
    for (chain in 1:2) {
      expect_identical(report$channels[[chain]], expected, info = info)
    }
    expect_identical(report$copies[expected], everyCopy[expected], info = info)
  }
  report <- flatRecording(arm$build(), TRUE, 0L)$report
  for (chain in 1:2) {
    expect_identical(
      report$channels[[chain]],
      intersect(
        arm$channels,
        c("train", "test", "varprobs", "logLikelihood", "varcount")
      ),
      info = armName
    )
  }
}
rm(everyCopy, named, expected)

# the scalar sigma is NaN keyed on the variance forest, not on a sigma held
# fixed: a probit sampler stores and hands over the pinned 1, a gaussian one at
# sigma = fixed(1) the 1 it holds
for (pinned in list(
  probit = function() {
    dbarts(
      xC,
      as.numeric(yC > 1),
      family = "probit",
      control = channelControl(),
      n.trees = 8L
    )
  },
  fixed = function() {
    dbarts(
      xC,
      yC,
      family = gaussian(sigma = fixed(1)),
      control = channelControl(),
      n.trees = 8L
    )
  }
)) {
  recorded <- flatRecording(pinned(), TRUE)
  expect_true(all(recorded$stored$sigma == 1))
  expect_true(all(recorded$report$sigma == 1))
}
rm(
  flatNone,
  flatEvery,
  rKept,
  rDropped,
  reports,
  report,
  copies,
  flat,
  stored,
  recorded
)
CALL("capi_recording_reset", 0L, 0L)
invisible(gc(FALSE))

# kIsSampled follows the model as it now stands, through setLeafPrior and
# setModel alike: a fixed-k sampler given a k hyperprior reports 1 and writes
# results.k, its draws varying, and the R run returns k; given a fixed k again
# it reports 0, leaves results.k at the caller's sentinel and the R run returns
# no k
kControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 23L
)
kFixed <- function() dbarts(xC, yC, control = kControl, n.trees = 8L)
kDrawn <- function() {
  dbarts(
    xC,
    yC,
    leaf.prior = normal(k = chi(1.5, 2)),
    control = kControl,
    n.trees = 8L
  )
}
expectKDrawn <- function(sampler, drawn, info) {
  expect_equal(
    CALL("capi_info", sampler$getPointer())$kIsSampled,
    as.integer(drawn)
  )
  flatK <- CALL("capi_run_every", sampler$getPointer(), 0L, 4L, TRUE)$k
  if (drawn) {
    expect_true(all(is.finite(flatK) & flatK > 0), info = info)
    expect_true(length(unique(flatK)) > 1L, info = info)
  } else {
    expect_identical(flatK, rep(-1, 4L), info = info)
  }
  expect_identical(!is.null(sampler$run(0L, 2L)$k), drawn, info = info)
}
sK <- kFixed()
expectKDrawn(sK, FALSE, "created with k fixed")
sK$setLeafPrior(normal(k = chi(1.5, 2)))
expectKDrawn(sK, TRUE, "setLeafPrior to a k hyperprior")
sK$setLeafPrior(normal(k = 2))
expectKDrawn(sK, FALSE, "setLeafPrior back to k = 2")
sK <- kFixed()
fixedModel <- sK$model
sK$setModel(kDrawn()$model)
expectKDrawn(sK, TRUE, "setModel to a k hyperprior")
sK$setModel(fixedModel)
expectKDrawn(sK, FALSE, "setModel back to k fixed")
sK <- kDrawn()
expectKDrawn(sK, TRUE, "created with a k hyperprior")
rm(sK, fixedModel)
invisible(gc(FALSE))

# ---- the sweep hook: a compiled toy Gibbs step through the chain view ----
# Each chain's next offset and sigma are a fixed function of its own last
# draw (consumer.c, capi_gibbsStep), handed back before each sweep through
# the chain view; chunked, the same step goes through the sampler-wide
# setters between one-sweep runs.
set.seed(5L)
nH <- 80L
xH <- matrix(runif(nH * 3L), nH, 3L)
yH <- 1 + xH[, 1L] + sin(3 * xH[, 2L]) + rnorm(nH, 0, 0.3)
hookSampler <- function(chains, threads, binary = FALSE, family = "auto") {
  dbarts(
    xH,
    if (binary) as.numeric(yH > 1.5) else yH,
    control = dbartsControl(
      n.chains = chains,
      n.threads = threads,
      updateState = FALSE,
      seed = 7L
    ),
    n.trees = 10L,
    family = family
  )
}
gibbsRun <- function(
  sampler,
  numSweeps,
  chunked,
  setsSigma = TRUE,
  stop = c(-1L, -1L, 1L)
) {
  ptr <- sampler$getPointer()
  CALL("capi_gibbs_reset", ptr, setsSigma, stop[1L], stop[2L], stop[3L])
  status <- CALL("capi_set_gibbs_hooks", ptr, if (chunked) 1L else 2L)
  result <- CALL("capi_gibbs_run", ptr, numSweeps, chunked)
  CALL("capi_set_gibbs_hooks", ptr, 0L)
  c(result, status = status, CALL("capi_gibbs_report"))
}

# at one chain the two routes are the same model, bit for bit, on a sampler
# that takes sigma and on one that pins it
for (binary in c(FALSE, TRUE)) {
  hooked <- gibbsRun(hookSampler(1L, 1L, binary), 6L, FALSE, !binary)
  chunked <- gibbsRun(hookSampler(1L, 1L, binary), 6L, TRUE, !binary)
  plain <- CALL(
    "capi_run",
    hookSampler(1L, 1L, binary)$getPointer(),
    0L,
    6L,
    TRUE,
    FALSE
  )
  expect_identical(hooked$status, 0L, info = paste("binary", binary))
  expect_false(hooked$unexpected, info = paste("binary", binary))
  expect_identical(hooked$train, chunked$train, info = paste("binary", binary))
  expect_identical(hooked$sigma, chunked$sigma, info = paste("binary", binary))
  # and the step moves the draws it is checked by
  expect_false(identical(hooked$train, plain$train))
}

# four chains, each on its own offset, the same at one thread and two
fourInline <- gibbsRun(hookSampler(4L, 1L), 6L, FALSE)
fourThreaded <- gibbsRun(hookSampler(4L, 2L), 6L, FALSE)
expect_false(fourThreaded$unexpected)
expect_identical(fourInline$train, fourThreaded$train)
expect_identical(fourInline$sigma, fourThreaded$sigma)

# the view's refusals touch nothing and raise nothing: an offset non-finite in
# its second row or its last, a sigma of 0, and on a probit sampler any sigma,
# which it pins
gaussianProbe <- CALL("capi_view_probe", hookSampler(2L, 2L)$getPointer(), 3L)
expect_identical(gaussianProbe$status, c(0L, -2L, -2L, -2L, 0L))
probitProbe <- CALL(
  "capi_view_probe",
  hookSampler(2L, 2L, TRUE)$getPointer(),
  3L
)
expect_identical(probitProbe$status, c(0L, -2L, -2L, -1L, -1L))
expect_identical(
  probitProbe$train,
  CALL(
    "capi_run",
    hookSampler(2L, 2L, TRUE)$getPointer(),
    0L,
    3L,
    TRUE,
    FALSE
  )$train
)
# a softmax, whose offset no chain can write, registers nothing
softmaxProbe <- CALL("capi_view_probe", multinomialW()$getPointer(), 2L)
expect_identical(softmaxProbe$status, c(-1L, NA, NA, NA, NA))

# the shared level move from a compiled hook, on chain 0's first sweep of a
# run it then stops, on a gaussian, a probit and a logistic sampler: the view
# carries the member; a factor the move refuses answers -2 and leaves the
# shift; one it takes answers 0, and the trees' fit rises on every row by the
# S returned; a linear leaf answers -1, with no shift written, after the same
# refusal
for (levelFamily in c("gaussian", "probit", "logistic")) {
  levelPtr <- hookSampler(
    1L,
    1L,
    levelFamily != "gaussian",
    levelFamily
  )$getPointer()
  invisible(CALL("capi_run", levelPtr, 0L, 5L, TRUE, FALSE))
  fitBefore <- CALL("capi_predict", levelPtr, xH, NULL)
  level <- CALL("capi_level_shift", levelPtr)
  fitAfter <- CALL("capi_predict", levelPtr, xH, NULL)
  info <- levelFamily
  expect_identical(level$registered, 0L, info = info)
  expect_identical(level$carries, 1L, info = info)
  expect_identical(level$status, c(-2L, 0L), info = info)
  expect_identical(level$shift[1L], -7, info = info)
  expect_true(level$shift[2L] != 0, info = info)
  expect_equal(
    fitAfter - fitBefore,
    rep(level$shift[2L], nH),
    tolerance = 1e-10,
    info = info
  )
}
xNamed <- xH
colnames(xNamed) <- c("x1", "x2", "z")
linearLevel <- CALL(
  "capi_level_shift",
  dbarts(
    xNamed,
    yH,
    control = dbartsControl(updateState = FALSE, seed = 7L),
    n.trees = 10L,
    leaf.prior = dbartsPriors$linear("z")
  )$getPointer()
)
expect_identical(linearLevel$status, c(-2L, -1L))
expect_identical(linearLevel$shift, c(-7, -7))
rm(levelFamily, levelPtr, fitBefore, fitAfter, level, info, xNamed, linearLevel)

# a hook that never calls the move leaves the draws as they are, though its
# registration prepares the move's buffers: on a constant and a monotone
# forest, bitwise the draws of the same sampler run with no hook
for (monotone in list(NULL, c(1, 0, 0))) {
  idleSampler <- function() {
    dbarts(
      xH,
      yH,
      control = dbartsControl(updateState = FALSE, seed = 11L),
      n.trees = 10L,
      monotone = monotone
    )
  }
  expect_identical(
    CALL("capi_idle_hook_run", idleSampler()$getPointer(), 8L),
    CALL("capi_run", idleSampler()$getPointer(), 0L, 8L, TRUE, FALSE)$train,
    info = paste("monotone", !is.null(monotone))
  )
}
rm(idleSampler, monotone)

# a hook's nonzero return stops the run: a positive value, a deliberate stop,
# which the run returns, and a negative one, the hook's failure
stopped <- gibbsRun(hookSampler(2L, 2L), 6L, FALSE, stop = c(1L, 3L, 1L))
expect_true(stopped$stopped)
expect_error(
  gibbsRun(hookSampler(2L, 2L), 6L, FALSE, stop = c(1L, 3L, -1L)),
  "^the sweep hook for chain 2 returned -1$"
)
rm(stopped)

# an interrupt in a loop of one-sweep hooked runs on two threads raises the
# interrupt condition, and a fresh sampler then draws what one did before it;
# every run polls before its workers start, so the third poll falls within the
# five runs however the threads are scheduled
setInterruptAfter <- function(polls) {
  .Call(
    dbarts:::C_dbarts_bartcore_setMonotoneCountHooks,
    NA_real_,
    FALSE,
    as.integer(polls)
  )
}
reference <- gibbsRun(hookSampler(2L, 2L), 6L, FALSE)
interrupted <- local({
  ptr <- hookSampler(2L, 2L)$getPointer()
  CALL("capi_gibbs_reset", ptr, TRUE, -1L, -1L, 1L)
  CALL("capi_set_gibbs_hooks", ptr, 2L)
  on.exit({
    setInterruptAfter(0L)
    CALL("capi_set_gibbs_hooks", ptr, 0L)
  })
  setInterruptAfter(3L)
  tryCatch(
    {
      for (i in 1:5) {
        CALL("capi_gibbs_run", ptr, 1L, FALSE)
      }
      "not interrupted"
    },
    interrupt = function(cond) class(cond)
  )
})
expect_identical(interrupted, c("interrupt", "condition"))
expect_identical(CALL("capi_last_message"), "the run was interrupted")
again <- gibbsRun(hookSampler(2L, 2L), 6L, FALSE)
expect_identical(again$train, reference$train)
expect_identical(again$sigma, reference$sigma)

# so do a prediction, which leaves the sampler as it was, and the draw of the
# trees from their prior, which polls once 65,536 rows have gone by
local({
  n <- 400L
  x <- matrix(runif(n * 2L), n, 2L)
  sampler <- dbarts(
    x,
    x[, 1L] + rnorm(n),
    n.trees = 200L,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      seed = 7L
    )
  )
  invisible(sampler$run(5L, 1L))
  ptr <- sampler$getPointer()
  stopped <- function(expr) {
    on.exit(setInterruptAfter(0L))
    setInterruptAfter(1L)
    tryCatch(
      {
        expr
        "not interrupted"
      },
      interrupt = function(cond) class(cond)
    )
  }
  before <- CALL("capi_predict", ptr, x, NULL)
  expect_identical(
    stopped(CALL("capi_predict", ptr, x, NULL)),
    c("interrupt", "condition")
  )
  expect_identical(
    CALL("capi_last_message"),
    "the prediction was interrupted"
  )
  expect_identical(CALL("capi_predict", ptr, x, NULL), before)
  # a prediction on a thread that is not R's asks nothing of R: it runs to its
  # end, and the interrupt is still there for the next one that asks
  expect_identical(THROW("throwing_predict", ptr, x, FALSE), before)
  setInterruptAfter(1L)
  offThread <- THROW("throwing_predict", ptr, x, TRUE)
  onThread <- THROW("throwing_predict", ptr, x, FALSE)
  setInterruptAfter(0L)
  expect_identical(offThread, before)
  expect_identical(onThread, statusConstants[["DBARTS_INTERRUPTED"]])
  expect_identical(
    stopped(CALL("capi_sample_trees_from_prior", ptr)),
    c("interrupt", "condition")
  )
  expect_identical(
    CALL("capi_last_message"),
    "the draw from the prior was interrupted"
  )
  expect_true(all(is.finite(sampler$run(0L, 1L)$train)))
})

# while chains hold their own offsets a re-derivation of the transform is
# refused on every route; a sampler-wide offset, new data, or a clear, puts
# every chain back on one offset and lifts it; an accepted call is checked
# through outcome, so a wrong refusal fails its test and the file runs on
refusal <- paste0(
  "sweep hook wrote, since no one response transform fits chains on their own ",
  "offsets; set a sampler-wide offset first, or pass updateScale = FALSE$"
)
outcome <- function(expr) tryCatch(expr, error = conditionMessage)
heldOffsets <- function(binary = FALSE) {
  sampler <- hookSampler(2L, 2L, binary)
  ptr <- sampler$getPointer()
  CALL("capi_gibbs_reset", ptr, !binary, -1L, -1L, 1L)
  CALL("capi_set_gibbs_hooks", ptr, 2L)
  CALL("capi_gibbs_run", ptr, 3L, FALSE)
  sampler
}
held <- heldOffsets()
ptr <- held$getPointer()
expect_error(CALL("capi_set_response", ptr, yH, TRUE), refusal)
expect_error(held$setResponse(yH, updateScale = TRUE), refusal)
expect_error(
  held$setWeights(c(0.5, rep(1, nH - 1L)), updateScale = TRUE),
  refusal
)
expect_error(
  held$setActiveRows(c(0, rep(1, nH - 1L)), updateScale = TRUE),
  refusal
)
expect_equal(outcome(CALL("capi_set_response", ptr, yH, FALSE)), 0L)
expect_equal(outcome(CALL("capi_set_offset", ptr, rep(0.1, nH), FALSE)), 0L)
expect_equal(outcome(CALL("capi_set_response", ptr, yH, TRUE)), 0L)
CALL("capi_set_gibbs_hooks", ptr, 0L)
held <- heldOffsets()
ptr <- held$getPointer()
CALL("capi_set_gibbs_hooks", ptr, 0L)
expect_equal(outcome(CALL("capi_set_response", ptr, yH, TRUE)), 0L)
held <- heldOffsets()
held$setData(dbartsData(xH, yH, offset = rep(0.1, nH)))
ptr <- held$getPointer()
expect_equal(outcome(CALL("capi_set_response", ptr, yH, TRUE)), 0L)
CALL("capi_set_gibbs_hooks", ptr, 0L)
# new rows under a registered hook: the chains' buffers follow the sampler to
# its new row count, a hooked run draws at it, and the refusal then still holds
held <- heldOffsets()
ptr <- held$getPointer()
nMore <- nH + 40L
xMore <- matrix(runif(nMore * 3L), nMore, 3L)
yMore <- 1 + xMore[, 1L] + rnorm(nMore, 0, 0.3)
expect_null(outcome(held$setData(dbartsData(xMore, yMore))))
expect_equal(outcome(CALL("capi_set_response", ptr, yMore, TRUE)), 0L)
CALL("capi_gibbs_reset", ptr, TRUE, -1L, -1L, 1L)
grownRun <- outcome(CALL("capi_gibbs_run", ptr, 3L, FALSE))
expect_equal(length(grownRun$train), 3L * nMore * 2L)
expect_true(all(is.finite(grownRun$train)))
expect_error(CALL("capi_set_response", ptr, yMore, TRUE), refusal)
CALL("capi_set_gibbs_hooks", ptr, 0L)
rm(nMore, xMore, yMore, grownRun)
# a setData that is refused records no offset: a linear-leaf sampler given an
# infinite covariate with an offset keeps what it had, and a later re-derivation
# is accepted, as the sampler never hooked
xNamed <- xH
colnames(xNamed) <- c("x1", "x2", "z")
linearHeld <- dbarts(
  xNamed,
  yH,
  control = dbartsControl(
    n.chains = 2L,
    n.threads = 2L,
    updateState = FALSE,
    seed = 7L
  ),
  n.trees = 10L,
  leaf.prior = dbartsPriors$linear("z")
)
xInf <- xNamed
xInf[5L, "z"] <- Inf
expect_true(is.character(outcome(
  linearHeld$setData(dbartsData(xInf, yH, offset = rep(0.1, nH)))
)))
expect_null(outcome(linearHeld$setResponse(yH, updateScale = TRUE)))
rm(linearHeld, xInf, xNamed)
# a refused setWeights or setActiveRows leaves the sampler as it was: its
# hooked draws are those of a twin that never saw the call
doors <- list(
  setWeights = function(s, rows) s$setWeights(rows, updateScale = TRUE),
  setActiveRows = function(s, rows) s$setActiveRows(rows, updateScale = TRUE)
)
for (door in names(doors)) {
  refusedOn <- heldOffsets()
  twinOf <- heldOffsets()
  rowsOut <- c(0, rep(1, nH - 1L))
  expect_error(doors[[door]](refusedOn, rowsOut), refusal, info = door)
  runOf <- function(s) {
    p <- s$getPointer()
    CALL("capi_gibbs_reset", p, TRUE, -1L, -1L, 1L)
    r <- CALL("capi_gibbs_run", p, 3L, FALSE)
    CALL("capi_set_gibbs_hooks", p, 0L)
    r
  }
  refusedRun <- runOf(refusedOn)
  twinRun <- runOf(twinOf)
  expect_identical(refusedRun$train, twinRun$train, info = door)
  expect_identical(refusedRun$sigma, twinRun$sigma, info = door)
}
rm(doors, refusedOn, twinOf, rowsOut, runOf, refusedRun, twinRun, door)
# a probit sampler has no response scale to re-derive, so its chains' own
# offsets refuse nothing
held <- heldOffsets(TRUE)
ptr <- held$getPointer()
oneRowOut <- c(0, rep(1, nH - 1L))
expect_null(outcome(held$setWeights(oneRowOut, updateScale = TRUE)))
expect_null(outcome(held$setActiveRows(oneRowOut, updateScale = TRUE)))
expect_equal(
  outcome(CALL("capi_set_response", ptr, as.numeric(yH > 1.5), TRUE)),
  0L
)
CALL("capi_set_gibbs_hooks", ptr, 0L)
rm(held, ptr, outcome, oneRowOut, refusal, heldOffsets)

# an entry called on a sampler during its own run, from either callback, inline
# and on a worker, answers -2 and does nothing: the run returns, and its draws
# and the next run's, taken with the hooks cleared, are those of a sampler
# nobody called into. At one thread first, which is where each stub resolves
# its entry
entryNames <- CALL("capi_entry_names")
inRun <- entryNames$in.run
expect_identical(
  sort(inRun),
  sort(grep(
    paste0(
      "^dbarts_(api|statusString|lastError|",
      "sampler_(spec_init|create|info_init|getInfo))"
    ),
    entryNames$all,
    invert = TRUE,
    value = TRUE
  ))
)
for (threads in 1:2) {
  untouched <- hookSampler(2L, threads)
  first <- CALL("capi_run", untouched$getPointer(), 0L, 3L, TRUE, FALSE)
  then <- CALL("capi_run", untouched$getPointer(), 0L, 2L, TRUE, FALSE)
  for (entry in seq_along(inRun)) {
    for (which in 1:2) {
      info <- paste(inRun[entry], "callback", which, "threads", threads)
      sampler <- hookSampler(2L, threads)
      ptr <- sampler$getPointer()
      CALL("capi_set_in_run", ptr, entry - 1L, which)
      run <- CALL("capi_run", ptr, 0L, 3L, TRUE, FALSE)
      expect_identical(CALL("capi_in_run_answer"), -2L, info = info)
      expect_identical(run, first, info = info)
      CALL("capi_set_in_run", ptr, 0L, 0L)
      expect_identical(
        CALL("capi_run", ptr, 0L, 2L, TRUE, FALSE),
        then,
        info = info
      )
    }
  }
}
# so during the R object's own run, from the compiled callback it takes
sampler <- hookSampler(2L, 1L)
ptr <- sampler$getPointer()
CALL("capi_set_in_run", ptr, match("dbarts_sampler_setVerbose", inRun) - 1L, 0L)
invisible(sampler$run(
  0L,
  2L,
  callback = THROW(
    "throwing_adapt",
    CALL("capi_in_run_function"),
    CALL("capi_in_run_context")
  ),
  n.callback.values = 1L
))
expect_identical(CALL("capi_in_run_answer"), -2L)
# and during a run that takes a sweep closure
sampler <- hookSampler(1L, 1L)
ptr <- sampler$getPointer()
answers <- NULL
expect_null(.Call(
  dbarts:::C_dbarts_bartcore_runWithCallback,
  ptr,
  0L,
  2L,
  list(),
  function(i) {
    answers <<- c(
      answers,
      tryCatch(CALL("capi_set_sigma", ptr, 1), error = conditionMessage)
    )
    NULL
  },
  environment()
))
expect_identical(
  answers,
  rep(
    paste(
      "dbarts_sampler_setSigma: called during this sampler's run; a sweep",
      "hook changes its chain through the chain view"
    ),
    2L
  )
)
rm(entryNames, inRun, untouched, first, then, run, answers)

# a C++ consumer's exceptions, from its sweep hook and its draw callback,
# inline and on a worker, come back to R as errors carrying their what(), and
# the sampler runs on
for (threads in 1:2) {
  for (which in 1:2) {
    info <- paste("threads", threads, "callback", which)
    sampler <- hookSampler(2L, threads)
    ptr <- sampler$getPointer()
    THROW("throwing_register", ptr, which)
    expect_error(
      THROW("throwing_run", ptr, 4L),
      paste0(
        "^the ",
        if (which == 1L) "sweep hook" else "draw callback",
        " for chain 2 threw: the ",
        if (which == 1L) "sweep hook threw$" else "draw callback threw$"
      ),
      info = info
    )
    THROW("throwing_register", ptr, 0L)
    expect_identical(CALL("capi_run_plain", ptr, 0L, 2L), 0L, info = info)
  }
}

# a variance forest owns the residual scale, so its sampler has no sigma to
# set, as a probit sampler has none
sampler <- dbarts(
  xH,
  yH,
  variance = varianceForest(n.trees = 4L),
  control = dbartsControl(n.chains = 1L, updateState = FALSE, seed = 7L),
  n.trees = 10L
)
ptr <- sampler$getPointer()
expect_equal(CALL("capi_set_sigma", ptr, 0.5), -1L)
expect_null(sampler$getSigmas())
expect_null(CALL("capi_get_sigmas", ptr))
expect_identical(
  CALL("capi_last_message"),
  paste(
    "dbarts_sampler_getSigmas: this sampler's variance forest gives each row a",
    "residual standard deviation of its own"
  )
)

# elsewhere what the reader gives is what the R object's gives: each chain's own
# after a run, the one set by either, and the 1 a probit sampler holds
sampler <- dbarts(
  xH,
  yH,
  control = dbartsControl(n.chains = 2L, updateState = FALSE, seed = 7L),
  n.trees = 10L
)
ptr <- sampler$getPointer()
ran <- CALL("capi_run", ptr, 0L, 2L, FALSE, FALSE)
expect_identical(CALL("capi_get_sigmas", ptr), matrix(ran$sigma, 2L)[2L, ])
expect_identical(CALL("capi_get_sigmas", ptr), sampler$getSigmas())
expect_true(diff(CALL("capi_get_sigmas", ptr)) != 0)
CALL("capi_set_sigma", ptr, 0.5)
expect_equal(CALL("capi_get_sigmas", ptr), c(0.5, 0.5))
expect_identical(CALL("capi_get_sigmas", ptr), sampler$getSigmas())
sampler <- dbarts(
  xH,
  as.numeric(yH > 1.5),
  control = dbartsControl(n.chains = 2L, updateState = FALSE, seed = 7L),
  n.trees = 10L
)
expect_identical(CALL("capi_get_sigmas", sampler$getPointer()), c(1, 1))

# a sampler made from C draws what the R object's does, of the same data, seed
# and settings: each family with its own channel of the description, a factor
# column, a test set, two chains and saved trees
nMade <- 60L
xMade <- cbind(a = rnorm(nMade), b = runif(nMade))
fMade <- factor(sample(c("u", "v", "w"), nMade, replace = TRUE))
frameMade <- data.frame(xMade, f = fMade)
trialsMade <- sample(1:4, nMade, replace = TRUE)
countsMade <- rbinom(nMade, trialsMade, plogis(xMade[, 1L]))
responsesMade <- list(
  gaussian = xMade[, 1L] + 0.3 * rnorm(nMade),
  counted = xMade[, 1L] + 0.3 * rnorm(nMade),
  binomial = cbind(countsMade, trialsMade - countsMade),
  ordinal = factor(
    findInterval(xMade[, 1L] + 0.5 * rnorm(nMade), c(-0.5, 0.5)),
    levels = 0:2,
    ordered = TRUE
  )
)
sourceMade <- function(rows) {
  makeSource(
    length(rows),
    3L,
    dense = xMade[rows, ],
    codes = as.integer(fMade)[rows] - 1L,
    channels = c(0L, 1L, -1L),
    types = c(0L, 0L, 1L),
    counts = c(0L, 0L, 3L)
  )
}
for (name in names(responsesMade)) {
  yMade <- responsesMade[[name]]
  arguments <- list(
    frameMade,
    yMade,
    test = frameMade[1:5, ],
    n.trees = 10L,
    n.samples = 4L,
    control = dbartsControl(
      n.chains = 2L,
      n.threads = 1L,
      keepTrees = TRUE,
      updateState = FALSE,
      seed = 31L
    )
  )
  described <- list(
    x = sourceMade(seq_len(nMade)),
    xTest = sourceMade(1:5),
    y = as.double(yMade)[seq_len(nMade)],
    family = familyConstants[["gaussian"]],
    numTrees = 10L,
    numChains = 2L,
    keepTrees = 1L,
    numSamplesToStore = 4L,
    hasSeed = 1L,
    seed = 31L
  )
  if (name == "counted") {
    arguments$weights <- as.double(trialsMade)
    arguments$weights.type <- "frequency"
    described$weights <- as.double(trialsMade)
    described$weightsType <- 2L
  } else if (name == "binomial") {
    arguments$family <- "logistic"
    described$family <- familyConstants[["logistic"]]
    described$trials <- as.double(trialsMade)
    described$nodeScale <- pi * sqrt(3)
    described$kIsDrawn <- 1L
  } else if (name == "ordinal") {
    arguments$family <- "ordinal"
    described$y <- as.integer(yMade) - 1
    described$family <- familyConstants[["ordinal"]]
    described$numCategories <- 3L
    described$nodeScale <- 3
  }
  twin <- do.call(dbarts, arguments)
  if (name %in% c("gaussian", "counted")) {
    described$sigmaEstimate <- twin$data@sigma
  }
  factsTwin <- CALL("capi_info", twin$getPointer())
  runTwin <- CALL("capi_run", twin$getPointer(), 3L, 4L, TRUE, FALSE)
  for (useEntry in c(FALSE, TRUE)) {
    made <- CALL("capi_create", described, useEntry)
    expect_identical(CALL("capi_info", made), factsTwin)
    expect_identical(
      CALL("capi_run", made, 3L, 4L, TRUE, FALSE),
      runTwin,
      info = name
    )
    expect_identical(
      CALL("capi_predict_source", made, sourceMade(1:5)),
      CALL("capi_predict_source", twin$getPointer(), sourceMade(1:5)),
      info = name
    )
    CALL("capi_free", made)
  }
}
# a test row's offset may be infinite, as in R: given to a sampler made here,
# set, or handed to predict, it makes that row's fits the infinity, as R's own
# doors do, and moves neither another row nor a draw
latentMade <- xMade[, 1L] + 0.5 * rnorm(nMade)
yInfinite <- list(
  gaussian = latentMade,
  probit = as.double(latentMade > 0),
  ordinal = factor(findInterval(latentMade, c(-0.5, 0.5)), 0:2, ordered = TRUE),
  nbinom = as.double(rpois(nMade, exp(latentMade)))
)
offsetFinite <- c(0.5, 0, -0.5, 0, 1)
offsetInfinite <- replace(offsetFinite, c(2L, 4L), c(-Inf, Inf))
denseMade <- function(rows) makeSource(length(rows), 2L, dense = xMade[rows, ])
for (name in names(yInfinite)) {
  yMade <- yInfinite[[name]]
  madeInR <- function(offset.test) {
    dbarts(
      xMade,
      yMade,
      test = xMade[1:5, ],
      offset.test = offset.test,
      family = name,
      leaf.prior = normal(2),
      n.trees = 10L,
      n.samples = 4L,
      control = dbartsControl(
        n.chains = 2L,
        n.threads = 1L,
        keepTrees = TRUE,
        updateState = FALSE,
        seed = 31L
      )
    )
  }
  runMade <- function(ptr) CALL("capi_run", ptr, 3L, 4L, TRUE, TRUE)
  predictMade <- function(ptr) {
    CALL("capi_predict", ptr, xMade[1:5, ], offsetInfinite)
  }
  finite <- madeInR(offsetFinite)
  described <- list(
    x = denseMade(seq_len(nMade)),
    xTest = denseMade(1:5),
    y = as.double(yMade) - (name == "ordinal"),
    testOffset = offsetInfinite,
    family = familyConstants[[name]],
    nodeScale = if (name == "gaussian") 0.5 else 3,
    numCategories = if (name == "ordinal") 3L else 0L,
    numTrees = 10L,
    numChains = 2L,
    keepTrees = 1L,
    numSamplesToStore = 4L,
    hasSeed = 1L,
    seed = 31L
  )
  if (name == "gaussian") {
    described$sigmaEstimate <- finite$data@sigma
  }
  made <- CALL("capi_create", described, FALSE)
  setInC <- madeInR(offsetFinite)
  expect_identical(
    CALL("capi_set_test_offset", setInC$getPointer(), offsetInfinite),
    0L,
    info = name
  )
  setInR <- madeInR(offsetFinite)
  setInR$setTestOffset(offsetInfinite)
  pointers <- list(
    made = made,
    setInC = setInC$getPointer(),
    setInR = setInR$getPointer(),
    createdInR = madeInR(offsetInfinite)$getPointer()
  )

  runFinite <- runMade(finite$getPointer())
  expected <- runFinite
  isBelow <- rep(offsetInfinite == -Inf, 8L)
  isAbove <- rep(offsetInfinite == Inf, 8L)
  expected$test[isBelow] <- -Inf
  expected$test[isAbove] <- Inf
  for (how in names(pointers)) {
    info <- paste(name, how)
    expect_identical(runMade(pointers[[how]]), expected, info = info)
    # predict adds its own offset to the same trees
    expect_identical(predictMade(pointers[[how]]), expected$test, info = info)
  }
  expect_identical(
    as.vector(finite$predict(xMade[1:5, ], offsetInfinite)),
    expected$test,
    info = name
  )
  expect_identical(setInC$data@offset.test, offsetInfinite, info = name)
  CALL("capi_free", made)

  described$testOffset[3L] <- NaN
  expect_error(
    CALL("capi_create", described, FALSE),
    "dbarts_sampler_create: testOffset contains NaN values",
    info = name
  )
  # the training rows' may not be
  for (bad in c(-Inf, Inf)) {
    described$testOffset <- NULL
    described$offset <- replace(numeric(nMade), 7L, bad)
    expect_error(
      CALL("capi_create", described, FALSE),
      "dbarts_sampler_create: offset contains non-finite values",
      info = name
    )
    expect_error(
      CALL("capi_set_offset", finite$getPointer(), described$offset, FALSE),
      "dbarts_sampler_setOffset: offset contains non-finite values",
      info = name
    )
  }
}
rm(latentMade, yInfinite, offsetFinite, offsetInfinite, denseMade, madeInR)
rm(runMade, predictMade, finite, setInC, setInR, pointers, runFinite, expected)
rm(isBelow, isAbove, how, bad)

# and one it cannot make is an R error in the entry's own words, no handle left
described$family <- familyConstants[["multinomial"]]
expect_identical(
  tryCatch(CALL("capi_create", described, FALSE), error = conditionMessage),
  "dbarts_sampler_create: this build creates no multinomial sampler from C"
)
rm(twin, made, described, arguments, factsTwin, runTwin)

# the adapters' finalizers live in the library, so they run before it goes
rm(sampler, ptr, countingCallback, recordingCallback)
invisible(gc(FALSE))
dyn.unload(throwingLib)
rm(throwingDll)
