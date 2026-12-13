# family = "auto": a count matrix is read as multinomial, every resolution is
# announced once per call, and an explicit family or verbose = FALSE is silent.

set.seed(3)
n <- 60L
x <- matrix(rnorm(n * 3L), n, 3L, dimnames = list(NULL, paste0("x", 1:3)))
counts <- t(rmultinom(n, 3L, c(0.2, 0.3, 0.5)))
colnames(counts) <- c("a", "b", "c")
frame <- data.frame(x, counts)
frame$cm <- counts

ctl <- dbartsControl(
  n.samples = 15L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L
)
quiet <- function(expr) {
  capture.output(value <- expr)
  value
}
# the "auto" announcements a call emitted, by count
autoLines <- function(expr) {
  lines <- character()
  capture.output(withCallingHandlers(
    expr,
    message = function(m) {
      if (grepl("family = \"auto\"", conditionMessage(m), fixed = TRUE)) {
        lines <<- c(lines, trimws(conditionMessage(m), "right"))
      }
      invokeRestart("muffleMessage")
    }
  ))
  lines
}

# --- a count matrix under auto == explicit multinomial, draws identical ---
set.seed(5)
fitExplicit <- quiet(bart(
  x,
  counts,
  family = "multinomial",
  control = ctl,
  verbose = FALSE,
  n.trees = 10L
))
set.seed(5)
fitMatrix <- quiet(bart(
  x,
  counts,
  control = ctl,
  verbose = FALSE,
  n.trees = 10L
))
expect_identical(fitMatrix$yhat.train, fitExplicit$yhat.train)
expect_identical(fitMatrix$levels, c("a", "b", "c"))

set.seed(5)
fitCbind <- quiet(bart(
  cbind(a, b, c) ~ x1 + x2 + x3,
  frame,
  control = ctl,
  verbose = FALSE,
  n.trees = 10L
))
set.seed(5)
fitCbindExplicit <- quiet(bart(
  cbind(a, b, c) ~ x1 + x2 + x3,
  frame,
  family = "multinomial",
  control = ctl,
  verbose = FALSE,
  n.trees = 10L
))
expect_identical(fitCbind$yhat.train, fitCbindExplicit$yhat.train)

set.seed(5)
fitColumn <- quiet(bart(
  cm ~ x1 + x2 + x3,
  frame,
  control = ctl,
  verbose = FALSE,
  n.trees = 10L
))
set.seed(5)
fitColumnExplicit <- quiet(bart(
  cm ~ x1 + x2 + x3,
  frame,
  family = "multinomial",
  control = ctl,
  verbose = FALSE,
  n.trees = 10L
))
expect_identical(fitColumn$yhat.train, fitColumnExplicit$yhat.train)

# a row with a missing cell goes to na.action, as the explicit path does
countsNA <- counts
countsNA[2L, 1L] <- NA
set.seed(5)
fitNA <- quiet(bart(x, countsNA, control = ctl, verbose = FALSE, n.trees = 10L))
set.seed(5)
fitNAExplicit <- quiet(bart(
  x,
  countsNA,
  family = "multinomial",
  control = ctl,
  verbose = FALSE,
  n.trees = 10L
))
expect_identical(fitNA$yhat.train, fitNAExplicit$yhat.train)

# dbarts() takes the matrix interface; a formula is refused by name
sampler <- dbarts(x, counts, control = ctl, n.trees = 10L)
expect_identical(sampler$model@family, "multinomial")
expect_error(
  dbarts(cbind(a, b, c) ~ x1 + x2, frame, control = ctl, n.trees = 10L),
  "is fit by bart\\(cbind\\(c1, c2, c3\\) ~ x, data\\), which needs .data."
)

# --- refusals, each naming what to write ---
twoColumn <- "family = \"multinomial\".*survival::Surv.*family = \"aft\" / \"hazard\""
expect_error(bart(x, counts[, 1:2], control = ctl, n.trees = 10L), twoColumn)
expect_error(
  bart(cbind(a, b) ~ x1, frame, control = ctl, n.trees = 10L),
  twoColumn
)
expect_error(dbarts(x, counts[, 1:2], control = ctl, n.trees = 10L), twoColumn)
expect_error(
  bart(x, counts + 0.5, control = ctl, n.trees = 10L),
  "does not read as multinomial counts"
)
expect_error(
  bart(x, counts - 1, control = ctl, n.trees = 10L),
  "non-negative whole numbers"
)
expect_error(
  bart(
    cbind(a, b, c) ~ x1,
    transform(frame, a = a + 0.5),
    control = ctl,
    n.trees = 10L
  ),
  "non-negative whole numbers"
)
expect_error(
  dbarts(x, counts + 0.5, control = ctl, n.trees = 10L),
  "non-negative whole numbers"
)
expect_error(
  xbart(x, counts, n.reps = 2L),
  "xbart\\(\\) takes a single-column response.*family = \"multinomial\""
)
expect_error(
  xbart(x, counts[, 1:2], n.reps = 2L),
  "xbart\\(\\) takes a single-column response.*survival::Surv"
)
# an explicit family that takes one column says so under its own name
expect_error(
  bart(x, counts, family = "gaussian", control = ctl, n.trees = 10L),
  "family = \"gaussian\" takes a single-column response"
)

# --- the announcement: once per call, for every family auto resolves ---
yCont <- rnorm(n)
yBin <- rbinom(n, 1L, 0.5)
yFac3 <- factor(sample(c("p", "q", "r"), n, TRUE))
yOrd <- factor(sample(c("p", "q", "r"), n, TRUE), ordered = TRUE)

expected <- function(description, family) {
  paste0(
    "family = \"auto\": ",
    description,
    " detected, fitting family = \"",
    family,
    "\"; set 'family' to override"
  )
}
expect_identical(
  autoLines(bart(x, yCont, control = ctl, n.trees = 10L)),
  expected("continuous response", "gaussian")
)
expect_identical(
  autoLines(bart(x, yBin, control = ctl, n.trees = 10L)),
  expected("0/1 response", "probit")
)
expect_identical(
  autoLines(bart(x, factor(yBin), control = ctl, n.trees = 10L)),
  expected("2-level factor response", "probit")
)
expect_identical(
  autoLines(bart(x, yFac3, control = ctl, n.trees = 10L)),
  expected("3-level factor response", "multinomial")
)
expect_identical(
  autoLines(bart(x, yOrd, control = ctl, n.trees = 10L)),
  expected("3-level ordered factor response", "ordinal")
)
expect_identical(
  autoLines(bart(x, counts, control = ctl, n.trees = 10L)),
  expected("3-column count matrix response", "multinomial")
)
expect_identical(
  autoLines(bart(cbind(a, b, c) ~ x1, frame, control = ctl, n.trees = 10L)),
  expected("3-column count matrix response", "multinomial")
)
expect_identical(
  autoLines(bart(cm ~ x1, frame, control = ctl, n.trees = 10L)),
  expected("3-column count matrix response", "multinomial")
)
expect_identical(
  autoLines(bart(
    x,
    yCont,
    control = ctl,
    keepTrees = TRUE,
    n.chains = 2L,
    n.trees = 10L
  )),
  expected("continuous response", "gaussian")
)
if (requireNamespace("survival", quietly = TRUE)) {
  survY <- survival::Surv(rexp(n), rbinom(n, 1L, 0.7))
  expect_identical(
    autoLines(bart(x, survY, control = ctl, n.trees = 10L)),
    expected("survival (Surv) response", "aft")
  )
}

# dbarts() and dbartsSpec() speak only when their verbose is on
expect_identical(
  autoLines(dbarts(x, yCont, verbose = TRUE)),
  expected("continuous response", "gaussian")
)
expect_identical(autoLines(dbarts(x, yCont)), character())
expect_identical(
  autoLines(dbarts(x, counts, verbose = TRUE)),
  expected("3-column count matrix response", "multinomial")
)
spec.data <- dbartsData(x, yCont)
expect_identical(
  autoLines(dbartsSpec(spec.data, control = dbartsControl(verbose = TRUE))),
  expected("continuous response", "gaussian")
)
expect_identical(autoLines(dbartsSpec(spec.data)), character())

# xbart announces once, not per replication or worker
expect_identical(
  autoLines(xbart(
    x,
    yCont,
    n.reps = 3L,
    n.trees = 10L,
    n.threads = 1L,
    verbose = TRUE
  )),
  expected("continuous response", "gaussian")
)
expect_identical(
  autoLines(xbart(
    x,
    yCont,
    n.reps = 3L,
    n.trees = 10L,
    n.threads = 2L,
    verbose = TRUE
  )),
  expected("continuous response", "gaussian")
)
expect_identical(
  autoLines(xbart(
    x,
    yBin,
    n.reps = 2L,
    n.trees = 10L,
    n.threads = 1L,
    verbose = TRUE
  )),
  expected("0/1 response", "probit")
)
expect_identical(
  autoLines(xbart(x, yCont, n.reps = 2L, n.trees = 10L, n.threads = 1L)),
  character()
)

# never under verbose = FALSE or an explicit family
expect_identical(
  autoLines(bart(x, yCont, control = ctl, verbose = FALSE, n.trees = 10L)),
  character()
)
expect_identical(
  autoLines(bart(x, counts, control = ctl, verbose = FALSE, n.trees = 10L)),
  character()
)
expect_identical(
  autoLines(bart(x, yCont, family = "gaussian", control = ctl, n.trees = 10L)),
  character()
)
expect_identical(
  autoLines(bart(
    x,
    counts,
    family = "multinomial",
    control = ctl,
    n.trees = 10L
  )),
  character()
)
expect_identical(
  autoLines(bart(x, yOrd, family = "ordinal", control = ctl, n.trees = 10L)),
  character()
)

# expect_message with a pattern, once
expect_message(
  quiet(bart(x, yCont, control = ctl, n.trees = 10L)),
  "fitting family = \"gaussian\""
)
expect_silent(quiet(bart(
  x,
  yCont,
  control = ctl,
  verbose = FALSE,
  n.trees = 10L
)))

# --- rbart_vi and bartBT: one line, or none ---
frame$g <- factor(rep(1:4, length.out = n))
frame$yc <- rnorm(n)
rbartViLines <- NULL
# the deprecation warning is once per session; an earlier file may have used it
onceState <- dbarts:::onceWarnState
onceState[["tombstone.rbart_vi"]] <- FALSE
rm(onceState)
expect_warning(
  rbartViLines <- autoLines(rbart_vi(
    yc ~ x1,
    frame,
    group.by = g,
    n.chains = 3L,
    n.threads = 1L,
    n.trees = 10L,
    n.samples = 10L,
    n.burn = 5L,
    verbose = TRUE
  )),
  "'rbart_vi' is deprecated",
  strict = TRUE
)
expect_identical(rbartViLines, expected("continuous response", "gaussian"))
expect_identical(
  autoLines(bartBT(
    x,
    yCont,
    ntree = 10L,
    ndpost = 10L,
    nskip = 5L,
    nchain = 1L,
    nthread = 1L
  )),
  character()
)
expect_error(
  bartBT(x, counts, ntree = 10L),
  "bartBT\\(\\) takes a single-column response.*use bart\\(\\)"
)
expect_error(bartBT(x, counts[, 1:2], ntree = 10L), "use bart\\(\\).*Surv")
expect_error(
  rbart_vi(cbind(a, b, c) ~ x1, frame, group.by = g, n.threads = 1L),
  "rbart_vi\\(\\) takes a single-column response.*use bart\\(\\)"
)
# an ordered factor is ordinal, which rbart_vi cannot fit: refused before the
# chains run, raw or in a data object
frameOrd <- data.frame(x1 = x[, 1L], yOrd = yOrd)
gOrd <- rep_len(1:3, n)
ordMessage <- "3-level ordered factor response is ordinal.*rbart_vi\\(\\) fits only"
expect_error(
  suppressWarnings(rbart_vi(
    yOrd ~ x1,
    frameOrd,
    group.by = gOrd,
    n.threads = 1L
  )),
  ordMessage
)
expect_error(
  suppressWarnings(rbart_vi(
    dbartsData(yOrd ~ x1, frameOrd),
    group.by = gOrd,
    n.threads = 1L
  )),
  ordMessage
)

# a threaded bart announces once too
expect_identical(
  autoLines(bart(
    x,
    yCont,
    control = dbartsControl(
      n.samples = 10L,
      n.burn = 5L,
      n.chains = 2L,
      n.threads = 2L
    ),
    n.trees = 10L
  )),
  expected("continuous response", "gaussian")
)

# a refusal comes before the announcement
expect_identical(
  autoLines(try(
    bart(x, counts, monotone = 1, control = ctl, n.trees = 10L),
    silent = TRUE
  )),
  character()
)
a <- counts[, 1L]
b <- counts[, 2L]
c <- counts[, 3L]
x1 <- x[, 1L]
expect_error(
  bart(cbind(a, b, c) ~ x1, control = ctl, n.trees = 10L),
  "needs 'data'"
)
rm(a, b, c, x1)
expect_error(
  dbarts(x, yFac3),
  "or dbarts\\(x, y, family = \"multinomial\"\\)"
)

# --- a pre-built dbartsData holding an ordered factor is ordinal under auto,
# the same fit as the raw ordered response ---
ordData <- dbartsData(x, yOrd)
set.seed(11)
fitOrdRaw <- quiet(bart(x, yOrd, control = ctl, seed = 11L))
fitOrdData <- quiet(bart(ordData, control = ctl, seed = 11L))
expect_true(inherits(fitOrdData, "bartOrdinal"))
expect_identical(class(fitOrdData), class(fitOrdRaw))
expect_identical(fitted(fitOrdData), fitted(fitOrdRaw))
expect_identical(extract(fitOrdData), extract(fitOrdRaw))
expect_identical(
  autoLines(bart(ordData, control = ctl)),
  expected("3-level ordered factor response", "ordinal")
)
# a continuous response in a data object stays on the standard path
expect_false(inherits(
  quiet(bart(dbartsData(x, yCont), control = ctl)),
  "bartOrdinal"
))

# --- a pre-built dbartsData holding an unordered factor of 3 or more levels,
# or a count matrix of 3 or more columns, is multinomial under auto, the same
# fit as the raw response ---
facData <- dbartsData(x, yFac3)
fitFacRaw <- quiet(bart(x, yFac3, control = ctl, seed = 13L))
fitFacData <- quiet(bart(facData, control = ctl, seed = 13L))
expect_true(inherits(fitFacData, "bartMultinomial"))
expect_identical(class(fitFacData), class(fitFacRaw))
expect_identical(fitFacData$levels, fitFacRaw$levels)
expect_identical(fitFacData$yhat.train, fitFacRaw$yhat.train)
expect_identical(fitted(fitFacData), fitted(fitFacRaw))
expect_identical(extract(fitFacData), extract(fitFacRaw))
expect_identical(
  autoLines(bart(facData, control = ctl)),
  expected("3-level factor response", "multinomial")
)
countsData <- dbartsData(x, counts = counts)
fitCountsRaw <- quiet(bart(x, counts, control = ctl, seed = 13L))
fitCountsData <- quiet(bart(countsData, control = ctl, seed = 13L))
expect_true(inherits(fitCountsData, "bartMultinomial"))
expect_identical(fitCountsData$levels, fitCountsRaw$levels)
expect_identical(fitCountsData$yhat.train, fitCountsRaw$yhat.train)
expect_identical(fitted(fitCountsData), fitted(fitCountsRaw))
expect_identical(extract(fitCountsData), extract(fitCountsRaw))
expect_identical(
  autoLines(bart(countsData, control = ctl)),
  expected("3-column count matrix response", "multinomial")
)
# two levels or two count columns read as they do on the raw response
yFac2 <- factor(sample(c("p", "q"), n, TRUE))
expect_identical(
  class(quiet(bart(dbartsData(x, yFac2), control = ctl, seed = 13L))),
  class(quiet(bart(x, yFac2, control = ctl, seed = 13L)))
)
expect_error(
  bart(dbartsData(x, counts = counts[, 1:2]), control = ctl),
  "leaves ambiguous - successes and failures need family = binomial"
)
# any other family keeps refusing a count-carrying object
expect_error(
  bart(countsData, family = "gaussian", control = ctl),
  "bart() cannot fit a data object of counts with family = \"gaussian\"; use family = \"multinomial\"",
  fixed = TRUE
)

# --- what is left of the auto refusal names the function that was called ---
expect_error(
  dbarts(facData),
  "dbarts() fits only binary and continuous responses",
  fixed = TRUE
)
expect_error(
  dbarts(x, yFac3),
  "dbarts() fits only binary and continuous responses",
  fixed = TRUE
)
expect_false(grepl(
  "bartBT",
  tryCatch(dbarts(facData), error = conditionMessage),
  fixed = TRUE
))
expect_error(
  suppressWarnings(rbart_vi(
    dbartsData(yFac3 ~ x1, data.frame(x1 = x[, 1L], yFac3 = yFac3)),
    group.by = rep_len(1:3, n),
    n.threads = 1L
  )),
  "rbart_vi() fits only binary and continuous responses",
  fixed = TRUE
)

# dbartsSpec() says the same of itself
expect_error(
  dbartsSpec(facData),
  "dbartsSpec() fits only binary and continuous responses",
  fixed = TRUE
)
