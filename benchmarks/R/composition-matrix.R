#!/usr/bin/env Rscript

# Executable composition matrix: an oracle for docs/design/feature-matrix.md.
# Every claim the matrix makes is turned into one small composition that is
# actually attempted, and the outcome is classified as CONSTRUCTS (runs without
# error), REFUSES (a named stop()), ERRORS (a generic R/engine failure nothing
# chose to name) or HARNESS (the runner's own fixture or argument was wrong).
# The outcome is then diffed against what the matrix says:
#
#   S  must CONSTRUCT, and where a read-back is cheap the effect must show:
#      latents non-NULL and one per row, sigma read back by getSigmas(), the
#      active-row mask on the sampler, installed trees equal to the donor's,
#      weights, response, offset, predictors and test predictors read back
#      from the data object, a named leaf sd changing the leaf prior. New
#      weights and responses, and all of section 6, must show in what the
#      sweeps draw as well, since a record can be right and never reach them
#   R  must REFUSE, and the message must match the package's own refusal text
#      pinned here for the cell; any other error, or a REFUSES with other
#      text (a typo in a fixture, say), disagrees
#   M  must not CONSTRUCT, with the same text rule; a bare R "unused argument"
#      is accepted only where the cell is unreachable for want of a formal
#   -  unchecked, except: unit-scale (footnote f7: updateScale = TRUE is
#      ignored, so it must construct) and latents (gaussian and hetero
#      gaussian report NULL)
#
# Two kinds of claim are read. The two tables (section 1, five capability
# columns; section 2, the xbart() and flat C columns) are parsed out of the
# file cell by cell, qualifiers included, and checked against pins: the exact
# row and column sets, the number of non-"-" alternatives per table and the
# number of checks per part. A cell, qualifier or count this runner has no
# fixture or pin for stops the run, so a cell cannot leave the matrix, or a
# row join it, unnoticed; so does a refusal pinned here that no cell states,
# as where an R was edited to S. Change a pin deliberately when the matrix
# changes.
# Each R carries a mark, [rN], defined in the matrix's section of reasons; one
# with none stops the run.
# The prose rules (construction reach, the universal capabilities, zero
# weights, variance forest, DART, warm start and grow-from-root, whole-data
# setData, and section 6: single precision, sparse predictors, subset,
# per-column cut counts, test rows, forest options, latent draws) have no
# table, so each is a hand-written probe anchored to a phrase that must still
# be in the matrix.
#
# Needs: the installed dbarts (the flat C consumer is compiled from its
# inst/tinytest/capi sources, so a C compiler and make), survival, and the
# matrix file two directories up from this script. The run stops, and says so,
# when the consumer cannot be built.
#
# Does NOT check: statistical correctness of any draw; that updateScale or
# growFromRoot changed anything (they are checked to run); that a variance
# forest's own trees are not DART (only that a DART mean forest composes);
# per-family flat C buffers beyond the dimensions and one plain run; any cell
# the matrix marks "-" other than the two kinds above; the Gaps table.
#
# equivalence.yaml runs it on every pull request that changes package code, and
# doc-freshness.yaml runs --parse on every one, so a documents-only change that
# drifts from the pins is caught as well.
#
# Every fixture is tiny (n = 40, a handful of trees, 0 burn-in, 1 sample,
# n.threads = 1L throughout) and reseeded per check, so a run is deterministic
# and fast.
#
# Usage: Rscript benchmarks/R/composition-matrix.R [--verbose] [--flip=<text>]
#          [--shift=<k>] [--parse]
# Exit status is nonzero iff at least one disagreement or harness failure was
# recorded. --verbose prints every check. --flip=<text> inverts the
# expectation of every check whose label contains <text>, to show that a
# check can fail. --shift=<k> moves every check's seed by k, and with it the
# check's data and draws. After a change that moves draws, a check that fails
# at shift 0 and passes at others met an unlucky draw and wants a condition
# that holds at any seed; one that fails at every shift is broken. Write a
# check to hold at any shift. --parse stops once the matrix has been read against every
# pin and anchor, runs no check and needs no installed dbarts.

cmdArgs <- commandArgs()
parseOnly <- "--parse" %in% cmdArgs
if (!parseOnly) {
  suppressPackageStartupMessages(library(dbarts))
}
scriptDir <- dirname(sub(
  "--file=",
  "",
  grep("--file=", cmdArgs, value = TRUE)
))
flipText <- sub("^--flip=", "", grep("^--flip=", cmdArgs, value = TRUE))
flipText <- if (length(flipText) == 1L) flipText else ""
seedShift <- sub("^--shift=", "", grep("^--shift=", cmdArgs, value = TRUE))
seedShift <- if (length(seedShift) == 0L) 0L else as.integer(seedShift)
if (length(seedShift) != 1L || is.na(seedShift) || seedShift < 0L) {
  stop("composition-matrix: --shift takes one whole number from 0 up")
}
unknownArgs <- grep(
  "^--(verbose|parse|flip=.*|shift=.*)$",
  commandArgs(trailingOnly = TRUE),
  value = TRUE,
  invert = TRUE
)
if (length(unknownArgs) > 0L) {
  stop("composition-matrix: unknown argument '", unknownArgs[1L], "'")
}
verbose <- "--verbose" %in% cmdArgs
matrixPath <- file.path(
  scriptDir,
  "..",
  "..",
  "docs",
  "design",
  "feature-matrix.md"
)

## ---- 0. Pins -----------------------------------------------------------------

# Deliberate: update these when the matrix, or the set of checks, changes on
# purpose. nonDash counts the non-"-" alternatives parsed per table.
pinNonDash <- c(table1 = 50L, table2 = 24L)
pinChecks <- c(table1 = 61L, table2 = 27L, prose = 285L)

pinStop <- function(what, got, pinned) {
  stop(
    "composition-matrix: ",
    what,
    " is ",
    got,
    ", pinned at ",
    pinned,
    " - if the matrix or the check set changed on purpose, update the pin ",
    "deliberately; otherwise a cell has left (or joined) the matrix"
  )
}

## ---- 1. Parse the matrix's two tables --------------------------------------

rowKeys <- c(
  "gaussian",
  "student",
  "probit",
  "logistic",
  "ordinal",
  "nbinom",
  "multinom",
  "aft",
  "hazard",
  "hurdle",
  "bcf",
  "hetero"
)
# transcribed once from the doc's table headers; the "start" attribute finds
# the table, the names are dispatch keys of its columns - the cell VALUES are
# read out of the file
tables <- list(
  table1 = structure(
    c(
      setWeights = "case weights",
      setSigma = "sigma",
      getLatents = "latents",
      updateScale = "unit-scale transform",
      testSurface = "test fits defined"
    ),
    start = "| model | case weights |"
  ),
  table2 = structure(
    c(xbart = "`xbart()`", flatc = "flat C `dbarts.h`"),
    start = "| model | `xbart()` |"
  )
)

# a cell is one or more alternatives split by " / "; each is a token (S, R, M,
# -) with an optional qualifier after a comma, or the whole cell "as <row>",
# which copies that row's cell
parseCell <- function(text) {
  alts <- strsplit(text, " / ", fixed = TRUE)[[1L]]
  lapply(alts, function(a) {
    reasons <- regmatches(a, gregexpr("\\[r[0-9]+\\]", a))[[1L]]
    a <- gsub("\\[[^]]*\\]\\([^)]*\\)", "", a) # cites
    a <- gsub("\\[[fr][0-9]+\\]", "", a) # footnote and reason marks
    a <- gsub("\\s+", " ", trimws(a))
    a <- sub(" ,", ",", a, fixed = TRUE)
    a <- sub("[ ,]+$", "", a)
    if (grepl("^as [a-z]+$", a)) {
      return(list(
        token = "as",
        qualifier = sub("^as ", "", a),
        reasons = reasons
      ))
    }
    m <- regmatches(a, regexec("^(S|R|M|-)(?:, (.+))?$", a))[[1L]]
    if (length(m) == 0L) {
      stop(
        "composition-matrix: cell '",
        text,
        "' has no legend token - matrix vocabulary needs a human look"
      )
    }
    list(
      token = m[2L],
      qualifier = if (nzchar(m[3L])) m[3L] else "",
      reasons = reasons
    )
  })
}

parseTables <- function(lines) {
  claims <- list()
  for (tab in names(tables)) {
    cols <- tables[[tab]]
    start <- attr(cols, "start")
    hdr <- which(startsWith(trimws(lines), start))
    if (length(hdr) != 1L) {
      stop("composition-matrix: no unique table header '", start, "'")
    }
    headerCells <- trimws(strsplit(lines[hdr], "|", fixed = TRUE)[[1L]][-1L])
    if (!identical(headerCells[-1L], as.character(cols))) {
      stop(
        "composition-matrix: columns under '",
        start,
        "' read '",
        paste(headerCells[-1L], collapse = "' '"),
        "', expected '",
        paste(cols, collapse = "' '"),
        "' - column drift"
      )
    }
    # the rows: every line of the table, in both directions
    last <- hdr + 1L
    while (
      last + 1L <= length(lines) && startsWith(trimws(lines[last + 1L]), "|")
    ) {
      last <- last + 1L
    }
    body <- lines[seq(hdr + 2L, length.out = last - hdr - 1L)]
    keys <- trimws(vapply(
      strsplit(body, "|", fixed = TRUE),
      function(p) p[2L],
      ""
    ))
    if (!identical(keys, rowKeys)) {
      stop(
        "composition-matrix: rows under '",
        start,
        "' read '",
        paste(keys, collapse = "' '"),
        "', expected '",
        paste(rowKeys, collapse = "' '"),
        "' - row drift"
      )
    }
    parsed <- list()
    for (i in seq_along(rowKeys)) {
      raw <- trimws(strsplit(body[i], "|", fixed = TRUE)[[1L]][-1L])
      if (length(raw) != length(cols) + 1L) {
        stop(
          "composition-matrix: row '",
          rowKeys[i],
          "' under '",
          start,
          "' has ",
          length(raw),
          " cells, expected ",
          length(cols) + 1L
        )
      }
      parsed[[rowKeys[i]]] <- lapply(raw[-1L], parseCell)
    }
    n <- 0L
    for (family in rowKeys) {
      for (j in seq_along(cols)) {
        alts <- parsed[[family]][[j]]
        if (alts[[1L]]$token == "as") {
          alts <- parsed[[alts[[1L]]$qualifier]][[j]]
        }
        for (alt in alts) {
          claims[[length(claims) + 1L]] <- list(
            table = tab,
            family = family,
            capability = names(cols)[j],
            token = alt$token,
            qualifier = alt$qualifier,
            reasons = alt$reasons
          )
          n <- n + (alt$token != "-")
        }
      }
    }
    if (n != pinNonDash[[tab]]) {
      pinStop(paste0("the non-'-' cell count of ", tab), n, pinNonDash[[tab]])
    }
  }
  claims
}

# an R says that a refusal is part of the model, so each states why: a mark in
# the cell, defined in the matrix's section of reasons. A mark nothing carries,
# or one on a cell that is not refused, is left over from an edit.
checkReasons <- function(claims, lines) {
  start <- which(lines == "## Reasons for the refusals")
  if (length(start) != 1L) {
    stop("composition-matrix: no one section 'Reasons for the refusals'")
  }
  section <- lines[-seq_len(start)]
  section <- section[cumsum(startsWith(section, "## ")) == 0L]
  defined <- grep("^\\[r[0-9]+\\] +[^ ]", section, value = TRUE)
  defined <- sub("^(\\[r[0-9]+\\]).*", "\\1", defined)
  if (anyDuplicated(defined)) {
    stop(
      "composition-matrix: ",
      defined[anyDuplicated(defined)],
      " is defined twice"
    )
  }
  for (claim in claims) {
    cell <- paste(claim$family, claim$capability, sep = "|")
    if (claim$token != "R") {
      if (length(claim$reasons) > 0L) {
        stop(
          "composition-matrix: ",
          cell,
          " is ",
          claim$token,
          " and carries the reason of a refusal"
        )
      }
    } else if (length(claim$reasons) == 0L) {
      stop("composition-matrix: ", cell, " is refused with no reason")
    } else if (!all(claim$reasons %in% defined)) {
      stop(
        "composition-matrix: ",
        cell,
        " carries a mark with no reason: ",
        paste(setdiff(claim$reasons, defined), collapse = ", ")
      )
    }
  }
  unused <- setdiff(defined, unlist(lapply(claims, `[[`, "reasons")))
  if (length(unused) > 0L) {
    stop(
      "composition-matrix: no refused cell carries ",
      paste(unused, collapse = ", ")
    )
  }
}

## ---- 2. Shared fixture data -----------------------------------------------

n <- 40L
mkXY <- function(seed) {
  set.seed(seed)
  x <- matrix(runif(n * 2L), n, 2L)
  list(
    x = x,
    y = x[, 1L] - 0.5 * x[, 2L] + rnorm(n, sd = 0.3),
    yBin = rbinom(n, 1L, plogis(x[, 1L])),
    yOrd = ordered(
      c("lo", "mid", "hi")[1L + (x[, 1L] > 1 / 3) + (x[, 1L] > 2 / 3)],
      levels = c("lo", "mid", "hi")
    ),
    yNb = rnbinom(n, size = 5L, mu = exp(x[, 1L])),
    time = exp(x[, 1L] + rnorm(n, sd = 0.3)),
    status = rep(1, n),
    z = rbinom(n, 1L, 0.5),
    group = sample.int(4L, n, replace = TRUE),
    label = sample.int(3L, n, replace = TRUE)
  )
}

ctl <- function(seed, ...) {
  dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.burn = 0L,
    n.samples = 1L,
    updateState = TRUE,
    seed = seed,
    ...
  )
}

varForest <- function() dbartsForests$varianceForest(n.trees = 3L)

## ---- 3. Per-variant base fixture (the R5 dbartsSampler the mutations act on)

# variants: the twelve row keys, plus the qualified sub-cases the cells name -
# aft.var (aft under a variance forest), bcf.probit and bcf.logistic (bcf over
# a latent family; plain "bcf" is the gaussian one) and hazard.logistic (the
# third hazard spelling). hurdle has no sampler: dbarts() refuses it, and that
# refusal is itself a checked claim. 'x' maps the predictors, test rows
# included, to the matrix handed over; 'rows' keeps those training rows.
buildBase <- function(
  variant,
  seed,
  extra = list(),
  x = NULL,
  rows = seq_len(n)
) {
  d <- mkXY(seed)
  test <- d$x[1:5, , drop = FALSE]
  d <- lapply(d, function(v) {
    if (is.matrix(v)) v[rows, , drop = FALSE] else v[rows]
  })
  bcfForests <- function() {
    list(
      dbartsForests$forest(),
      dbartsForests$forest(basis = ~ factor(d$z))
    )
  }
  # no 'test =' for bcf: this basis reads a value from outside the data, which
  # has none at test rows; bcfInFrame() has one that does
  args <- switch(
    variant,
    gaussian = list(d$x, d$y, test = test, control = ctl(seed), n.trees = 4L),
    student = list(
      d$x,
      d$y,
      test = test,
      family = dbarts:::student(df = 5),
      control = ctl(seed),
      n.trees = 4L
    ),
    probit = list(
      d$x,
      d$yBin,
      test = test,
      family = "probit",
      control = ctl(seed),
      n.trees = 4L
    ),
    logistic = list(
      d$x,
      d$yBin,
      test = test,
      family = "logistic",
      control = ctl(seed),
      n.trees = 4L
    ),
    ordinal = list(
      d$x,
      d$yOrd,
      test = test,
      family = "ordinal",
      control = ctl(seed),
      n.trees = 4L
    ),
    nbinom = list(
      d$x,
      d$yNb,
      test = test,
      family = dbarts:::nbinom(shape = 5),
      control = ctl(seed),
      n.trees = 4L
    ),
    multinom = list(
      d$x,
      factor(d$label),
      test = test,
      family = "multinomial",
      control = ctl(seed),
      n.trees = 4L
    ),
    aft = list(
      d$x,
      cbind(d$time, d$status),
      test = test,
      family = "aft",
      control = ctl(seed),
      n.trees = 4L
    ),
    aft.var = list(
      d$x,
      cbind(d$time, d$status),
      test = test,
      family = "aft",
      variance = varForest(),
      control = ctl(seed),
      n.trees = 4L
    ),
    hazard = list(
      d$x,
      survival::Surv(d$time, d$status),
      family = "hazard",
      control = ctl(seed),
      n.trees = 4L
    ),
    hazard.logistic = list(
      d$x,
      survival::Surv(d$time, d$status),
      family = "hazard.logistic",
      control = ctl(seed),
      n.trees = 4L
    ),
    hurdle = list(
      d$x,
      ifelse(d$yBin == 1L, exp(d$x[, 1L]) + 0.1, 0),
      family = "hurdle.lognormal",
      control = ctl(seed),
      n.trees = 4L
    ),
    bcf = list(
      d$x,
      d$y,
      forests = bcfForests(),
      control = ctl(seed),
      n.trees = 4L
    ),
    bcf.probit = list(
      d$x,
      d$yBin,
      forests = bcfForests(),
      family = "probit",
      control = ctl(seed),
      n.trees = 4L
    ),
    bcf.logistic = list(
      d$x,
      d$yBin,
      forests = bcfForests(),
      family = "logistic",
      control = ctl(seed),
      n.trees = 4L
    ),
    hetero = list(
      d$x,
      d$y,
      test = test,
      variance = varForest(),
      control = ctl(seed),
      n.trees = 4L
    ),
    stop("composition-matrix: no base fixture recipe for '", variant, "'")
  )
  if (length(extra) > 0L) {
    args[names(extra)] <- extra
  }
  if (!is.null(x)) {
    args[[1L]] <- x(args[[1L]])
    if (!is.null(args$test)) {
      args$test <- x(args$test)
    }
  }
  sampler <- do.call(dbarts, args)
  invisible(sampler$run(0L, 1L))
  sampler
}

## ---- 4. Outcome classification --------------------------------------------
## A caught condition is REFUSES when its message reads as a deliberate,
## named stop() - this codebase's own convention throughout. It is ERRORS when
## the message instead looks like a generic R/engine malfunction: a bounds,
## conformability, symbol or NA-propagation failure nothing chose to name. A
## dbarts tombstone ("unused argument 'x' passed to 'f'") is named, so it is
## not generic; R's bare "unused argument (x = ..)" is.
genericFailure <- c(
  "subscript out of bounds",
  "non-conformable",
  "missing value where",
  "NA/NaN/Inf",
  "attempt to apply non-function",
  "could not find function",
  "unused argument",
  "is missing, with no default",
  "object '.*' not found",
  "no applicable method",
  "argument .* matches multiple"
)

# the runner's own mistake (an invalid fixture or argument), never a verdict
harnessStop <- function(...) {
  stop(structure(
    class = c("cmxHarness", "error", "condition"),
    list(message = paste0(...), call = NULL)
  ))
}

# an S cell's effect did not show: reads as a disagreement, not a refusal
effect <- function(ok, what) {
  if (!isTRUE(ok)) {
    stop("effect missing: ", what, call. = FALSE)
  }
  invisible(TRUE)
}

attempt <- function(expr) {
  ok <- tryCatch(
    {
      force(expr)
      TRUE
    },
    cmxHarness = function(e) structure(conditionMessage(e), harness = TRUE),
    error = function(e) conditionMessage(e)
  )
  if (isTRUE(ok)) {
    return(list(verdict = "CONSTRUCTS", detail = ""))
  }
  if (isTRUE(attr(ok, "harness"))) {
    return(list(verdict = "HARNESS", detail = as.character(ok)))
  }
  isGeneric <- !grepl("passed to '", ok, fixed = TRUE) &&
    any(vapply(genericFailure, grepl, logical(1L), x = ok))
  list(verdict = if (isGeneric) "ERRORS" else "REFUSES", detail = ok)
}

## ---- 5. Construction doors -------------------------------------------------

doorArgs <- function(...) {
  list(
    n.trees = 3L,
    n.burn = 0L,
    n.samples = 1L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    ...
  )
}

# gaussian bcf with its treatment a column of the data, as test rows need
bcfFrame <- function(seed) {
  d <- mkXY(seed)
  data.frame(x1 = d$x[, 1L], x2 = d$x[, 2L], z = d$z, y = d$y)
}
bcfFormula <- y ~ x1 + x2 + forest(x1 + x2, basis = ~ factor(z))
bcfInFrame <- function(seed, ...) {
  dbarts(bcfFormula, bcfFrame(seed), ..., control = ctl(seed), n.trees = 4L)
}

# the bart() argument recipe shared by the bart door, extract(loglik) and the
# alternate-family arcs; NULL for bcf, whose forest() term is a formula
bartArgs <- function(family, d) {
  switch(
    family,
    gaussian = list(d$x, d$y),
    student = list(d$x, d$y, family = dbarts:::student(df = 5)),
    probit = list(d$x, d$yBin, family = "probit"),
    logistic = list(d$x, d$yBin, family = "logistic"),
    ordinal = list(d$x, d$yOrd, family = "ordinal"),
    nbinom = list(d$x, d$yNb, family = "nbinom"),
    multinom = list(d$x, factor(d$label), family = "multinomial"),
    aft = list(d$x, cbind(d$time, d$status), family = "aft"),
    hazard = list(d$x, survival::Surv(d$time, d$status), family = "hazard"),
    hurdle = list(
      d$x,
      ifelse(d$yBin == 1L, exp(d$x[, 1L]) + 0.1, 0),
      family = "hurdle.lognormal"
    ),
    hetero = list(d$x, d$y, variance = varForest()),
    NULL
  )
}

doBart <- function(family, seed, ...) {
  if (family == "bcf") {
    return(do.call(bart, c(list(bcfFormula, bcfFrame(seed)), doorArgs(...))))
  }
  do.call(bart, c(bartArgs(family, mkXY(seed)), doorArgs(...)))
}

# bartBT() takes 0.9-x's argument names and has no family formal, so a family
# is passed as one anyway; a binary response is fitted as probit
doBartBT <- function(family, seed) {
  d <- mkXY(seed)
  a <- list(
    ntree = 3L,
    ndpost = 1L,
    nskip = 0L,
    nchain = 1L,
    nthread = 1L,
    verbose = FALSE
  )
  y <- if (family == "probit") d$yBin else d$y
  famArg <- if (family %in% c("gaussian", "probit")) {
    list()
  } else {
    list(family = family)
  }
  do.call(bartBT, c(list(d$x, y), famArg, a))
}

doXbart <- function(family, seed, response = NULL, ...) {
  d <- mkXY(seed)
  df <- data.frame(x1 = d$x[, 1L], x2 = d$x[, 2L], y = d$y, yBin = d$yBin)
  a <- list(
    n.samples = 2L,
    n.reps = 1L,
    n.burn = c(1L, 1L),
    n.trees = 3L,
    n.threads = 1L,
    verbose = FALSE
  )
  further <- list(...)
  call <- function(f, ...) {
    do.call(xbart, c(list(f, df), a, further, list(...)))
  }
  if (!is.null(response)) {
    df$y <- switch(
      response,
      ordered = d$yOrd,
      factor = factor(d$label),
      harnessStop("no xbart() response recipe '", response, "'")
    )
    return(call(y ~ x1 + x2))
  }
  switch(
    family,
    gaussian = call(y ~ x1 + x2),
    probit = call(yBin ~ x1 + x2, family = "probit"),
    logistic = call(yBin ~ x1 + x2, family = "logistic"),
    student = call(y ~ x1 + x2, family = dbarts:::student(df = 5)),
    ordinal = call(y ~ x1 + x2, family = "ordinal"),
    nbinom = call(y ~ x1 + x2, family = "nbinom"),
    multinom = call(y ~ x1 + x2, family = "multinomial"),
    aft = call(y ~ x1 + x2, family = "aft"),
    hazard = call(y ~ x1 + x2, family = "hazard"),
    hurdle = call(y ~ x1 + x2, family = "hurdle.lognormal"),
    bcf = call(y ~ x1 + x2 + forest(x1 + x2, basis = ~yBin)),
    hetero = call(y ~ x1 + x2, variance = varForest()),
    harnessStop("no xbart() recipe for '", family, "'")
  )
}

# the flat C dbarts.h route: the same compiled consumer test-capi.R drives,
# resolved through R_GetCCallable exactly as a LinkingTo package would. The
# header creates no sampler, so the handle is the address in an R-built
# sampler's external pointer; the probe reads the sampler's dimensions
# (observations, predictors, fitted values and variable-count forests per
# observation) and runs it through the flat entry.
capiConsumer <- if (!parseOnly) {
  local({
    helper <- system.file("common", "capiConsumer.R", package = "dbarts")
    if (!nzchar(helper)) {
      return(NULL)
    }
    env <- new.env()
    source(helper, local = env)
    consumer <- env$compileCapiConsumer("capi", "the C API consumer")
    if (!is.null(consumer$skip)) NULL else consumer
  })
}
if (is.null(capiConsumer) && !parseOnly) {
  stop(
    "composition-matrix: the flat C consumer could not be built (it needs ",
    "the installed dbarts with inst/tinytest/capi and a C toolchain); the ",
    "flat C cells cannot be judged without it"
  )
}

doFlatC <- function(sampler, variant) {
  ptr <- sampler$getPointer()
  facts <- capiConsumer$CALL("capi_info", ptr)
  effect(
    facts$numObservations == NROW(dbarts:::dataResponse(sampler$data)),
    "flat dimensions report the sampler's observations"
  )
  if (variant == "multinom") {
    # footnote f4: K fitted values per observation, one count set per forest
    effect(
      facts$numFittedValuesPerObservation == 3L,
      "flat multinomial: K values per observation"
    )
    effect(
      facts$numVariableCountForests == 3L,
      "flat multinomial: K variable-count forests"
    )
  }
  effect(
    identical(capiConsumer$CALL("capi_run_plain", ptr, 0L, 1L), 0L),
    "flat run"
  )
}

## ---- 6. Mutation channels (table 1) and universal capabilities ------------

# case weights the variant's family reads: whole counts for logistic, nbinom
# and multinomial, any positive number elsewhere
caseWeights <- function(v, nr) {
  if (grepl("logistic|nbinom|multinom", v)) {
    as.double(sample(1:3, nr, replace = TRUE))
  } else {
    runif(nr, 0.5, 1.5)
  }
}

# what the next sweeps report: sigma, the fits at the training and the test
# rows, and the variances at both
drawsOf <- function(s, sweeps = 1L) {
  draws <- s$run(0L, sweeps)
  lapply(
    draws[c("sigma", "train", "test", "variance", "varianceTest")],
    as.numeric
  )
}
sameDraws <- function(a, b) isTRUE(all.equal(a, b))
# of a sampler whose test rows are its first five training rows
testFitsAreTraining <- function(draws) {
  effect(
    sameDraws(c(draws$test), draws$train[1:5]),
    "the fits of the same training rows"
  )
}
# a change held by the data object alone leaves the next sweep as it was
reachesDraws <- function(s, v, seed, what) {
  draws <- drawsOf(s)
  effect(all(is.finite(draws$train)), paste("a finite draw under", what))
  effect(
    !sameDraws(draws, drawsOf(buildBase(v, seed))),
    paste(what, "in the next sweep")
  )
}

# the sampler's response with another value at 'rows', every one by default,
# that its family takes: counts with their categories moved round by one, the
# next category up, the other of two outcomes, or a larger value
otherResponse <- function(s, v, rows = TRUE) {
  if (v == "multinom") {
    # unnamed, so the columns are read by position
    y <- unname(dbarts:::dataCounts(s$data))
    y[rows, ] <- y[rows, c(2L, 3L, 1L)]
    return(y)
  }
  y <- dbarts:::dataResponse(s$data)
  y[rows] <- if (grepl("probit|logistic|hazard", v)) {
    1 - y[rows]
  } else if (v == "ordinal") {
    y[rows] %% 3 + 1
  } else {
    y[rows] + 1
  }
  y
}

# each takes the sampler, the variant it was built as and its seed
mutate <- list(
  setWeights = function(s, v, seed) {
    nr <- length(dbarts:::dataResponse(s$data))
    w <- caseWeights(v, nr)
    s$setWeights(w)
    effect(
      isTRUE(all.equal(dbarts:::dataWeights(s$data), w)),
      "weights read back"
    )
    reachesDraws(s, v, seed, "the weights")
  },
  setSigma = function(s, v, seed) {
    s$setSigma(1.7)
    effect(isTRUE(all.equal(as.numeric(s$getSigmas()), 1.7)), "sigma read back")
  },
  getLatents = function(s, v, seed) {
    latents <- s$getLatents()
    # the matrix's multinomial cell is R by a DECIDED decline that "reports
    # nothing" (docs/design/multinomial.md): the refusal is a NULL, not a stop
    if (v == "multinom" && is.null(latents)) {
      stop("$getLatents reports NULL on a multinomial sampler")
    }
    effect(
      is.numeric(latents) &&
        length(latents) == length(dbarts:::dataResponse(s$data)),
      "latents are one number per row"
    )
  },
  nullLatents = function(s, v, seed) {
    if (!is.null(s$getLatents())) {
      return(invisible(TRUE))
    }
    stop("$getLatents reports NULL, as the '-' cell says", call. = FALSE)
  },
  updateScale = function(s, v, seed) {
    # multinomial has no flat offset, so the flag is written on the response
    if (v == "multinom") {
      counts <- otherResponse(s, v)
      s$setResponse(counts, updateScale = TRUE)
      without <- buildBase(v, seed)
      without$setResponse(counts)
      return(effect(
        sameDraws(drawsOf(s), drawsOf(without)),
        "the flag ignored"
      ))
    }
    s$setOffset(
      rep(0, length(dbarts:::dataResponse(s$data))),
      updateScale = TRUE
    )
  },
  updateScaleActiveRows = function(s, v, seed) {
    nr <- length(dbarts:::dataResponse(s$data))
    s$setActiveRows(c(rep(1, nr - 1L), 0), updateScale = TRUE)
  },
  updateScaleWeights = function(s, v, seed) {
    nr <- length(dbarts:::dataResponse(s$data))
    w <- caseWeights(v, nr)
    s$setWeights(w, updateScale = TRUE)
  },
  setResponseRange = function(s, v, seed) {
    s$setResponseRange(c(-8, 12.5))
    effect(
      identical(s$getLeafPrior()$response.scale, 20.5),
      "the leaf prior on the range given"
    )
  },
  testSurface = function(s, v, seed) {
    if (v == "bcf") {
      s <- bcfInFrame(seed)
      s$setTestPredictor(bcfFrame(seed)[1:5, ])
      return(testFitsAreTraining(s$run(0L, 1L)))
    }
    x <- dbarts:::dataPredictorMatrix(s$data)
    s$setTestPredictor(x[seq_len(min(5L, nrow(x))), , drop = FALSE])
    effect(nrow(s$data@x.test) == min(5L, nrow(x)), "test predictors read back")
  },
  setResponse = function(s, v, seed) {
    y <- otherResponse(s, v)
    s$setResponse(y)
    held <- if (v == "multinom") {
      unname(dbarts:::dataCounts(s$data))
    } else {
      dbarts:::dataResponse(s$data)
    }
    effect(isTRUE(all.equal(held, y)), "response read back")
    reachesDraws(s, v, seed, "the response")
  },
  setResponseVector = function(s, v, seed) {
    s$setResponse(dbarts:::dataResponse(s$data))
  },
  setOffset = function(s, v, seed) {
    s$setOffset(rep(0.25, length(dbarts:::dataResponse(s$data))))
    effect(all(dbarts:::dataOffset(s$data) == 0.25), "offset read back")
  },
  setPredictor = function(s, v, seed) {
    x <- dbarts:::dataPredictorMatrix(s$data)
    s$setPredictor(x)
    effect(
      isTRUE(all.equal(dbarts:::dataPredictorMatrix(s$data), x)),
      "predictors read back"
    )
  },
  activeRows = function(s, v, seed) {
    nr <- length(dbarts:::dataResponse(s$data))
    mask <- c(rep(1, nr - 1L), 0)
    s$setActiveRows(mask)
    effect(
      identical(as.numeric(dbarts:::dataActive(s$data)), mask),
      "mask held by the sampler"
    )
  },
  # a named sd written over the sampler's own prior, fixed where its k is
  # fixed and under invchi() where its k is drawn; the engine states either
  # as k against the data's scale, so the probe is the named-sd writer
  leafSd = function(s, v, seed) {
    if (v == "multinom") {
      return(s$setLeafPrior(dbarts:::normal(sd = 0.5)))
    }
    # the fitting function's prior reaches the forest with no basis alone
    if (v == "bcf") {
      sds <- function() {
        vapply(s$getLeafPrior(), function(prior) unname(prior$sd), 0)
      }
      before <- sds()
      s$setLeafPrior(dbarts:::normal(sd = 1e-4))
      effect(
        isTRUE(all.equal(unname(sds()), c(1e-4, before[[2L]]))),
        "the sd on the forest with no basis, and there alone"
      )
      s$run(0L, 2L)
      trees <- s$getTrees(current = TRUE)
      leaves <- trees[trees$var < 0, ]
      largest <- tapply(abs(leaves$value), leaves$forest, max)
      return(effect(
        largest[[1L]] < 0.01 * largest[[2L]],
        "the sd in the leaves that forest draws, and in no other's"
      ))
    }
    before <- s$getLeafPrior()$leaf.prior@k
    if (is.numeric(before)) {
      s$setLeafPrior(dbarts:::normal(sd = 1.2 / before))
    } else {
      s$setLeafPrior(dbarts:::normal(
        sd = dbarts:::invchi(before@degreesOfFreedom, 0.6)
      ))
    }
    effect(
      !identical(s$getLeafPrior()$leaf.prior@k, before),
      "leaf prior changed by the named sd"
    )
  },
  leafHalfT = function(s, v, seed) {
    halfT <- dbarts:::normal(sd = dbarts:::halft(3, 0.6))
    s$setLeafPrior(halfT)
    read <- s$getLeafPrior()
    # by forest on a model of several, the forest with no basis the first
    if (v == "bcf") {
      read <- read[[1L]]
    }
    effect(identical(read$leaf.prior, halfT), "half-t prior read back")
  },
  growFromRoot = function(s, v, seed) s$growFromRoot(1L),
  setData = function(s, v, seed) {
    if (v == "gaussian") {
      s$setData(dbartsData(
        dbarts:::dataPredictorMatrix(s$data)[1:30, ],
        dbarts:::dataResponse(s$data)[1:30]
      ))
      effect(
        length(dbarts:::dataResponse(s$data)) == 30L,
        "whole-data replacement read back"
      )
    } else {
      s$setData(s$data)
    }
  },
  setForestWeights = function(s, v, seed) {
    s$setForestWeights(
      1L,
      c(rep(1, length(dbarts:::dataResponse(s$data)) - 1L), 0)
    )
  }
)

# how a table 1 or 2 qualifier picks fixtures; "" is the row itself (the
# gaussian bcf for plain "bcf"). A qualifier absent here stops the run.
qualifierVariants <- list(
  "bcf|setWeights|gaussian/logistic" = c("bcf", "bcf.logistic"),
  "bcf|setSigma|gaussian only" = "bcf",
  "bcf|getLatents|probit/logistic only" = c("bcf.probit", "bcf.logistic"),
  "aft|setSigma|no variance forest" = "aft",
  "aft|setSigma|variance forest" = "aft.var",
  "aft|updateScale|a variance forest re-anchored with it" = c("aft", "aft.var"),
  "hetero|setWeights|gaussian" = "hetero",
  "hetero|setWeights|aft" = "aft.var",
  "hetero|getLatents|aft" = "aft.var",
  "hazard|flatc|as probit" = c("hazard", "hazard.logistic")
)

# the package's own refusal text for every R or M cell, matched as a regular
# expression against the message; keyed "row|capability" or, where the cell is
# qualified, "row|capability|qualifier". A cell with no entry stops the run.
# a setter multinomial does not have, refused by its own name
multinomText <- function(setter) {
  sprintf("\\$%s is not available on a multinomial sampler", setter)
}
aftWeightsText <- "aft \\(survival\\) models do not support case weights"
caseWeightsText <- "models do not support case weights other than 0 and 1"
fixedSigmaText <- "fixes the residual standard deviation by definition"
varOwnsText <- "variance forest owns the residual scale"
tableText <- c(
  "probit|setWeights" = caseWeightsText,
  "ordinal|setWeights" = caseWeightsText,
  "hazard|setWeights" = caseWeightsText,
  "aft|setWeights" = aftWeightsText,
  "hetero|setWeights|aft" = aftWeightsText,
  "probit|setSigma" = fixedSigmaText,
  "logistic|setSigma" = fixedSigmaText,
  "ordinal|setSigma" = fixedSigmaText,
  "nbinom|setSigma" = fixedSigmaText,
  "hazard|setSigma" = fixedSigmaText,
  "aft|setSigma|variance forest" = varOwnsText,
  "hetero|setSigma" = varOwnsText,
  "multinom|setSigma" = multinomText("setSigma"),
  "multinom|getLatents" = "reports NULL on a multinomial sampler",
  "bcf|updateScale" = "does not support a sampler that carries forest amplitudes",
  "student|xbart" = "does not fit family",
  "ordinal|xbart" = "'family' should be one of",
  "nbinom|xbart" = "'family' should be one of",
  "multinom|xbart" = "'family' should be one of",
  "aft|xbart" = "'family' should be one of",
  "hazard|xbart" = "'family' should be one of",
  "hurdle|xbart" = "'family' should be one of",
  "bcf|xbart" = "does not take a forest\\(\\) term",
  "hetero|xbart" = "unused argument 'variance' passed to 'xbart'",
  "hurdle|flatc" = "composes two independent samplers"
)
# the keys looked up; one left over at the end is a refusal the matrix no
# longer states
usedText <- character()
usedVariants <- character()
lookupText <- function(fam, cap, qualifier) {
  keys <- c(paste(fam, cap, qualifier, sep = "|"), paste(fam, cap, sep = "|"))
  hit <- keys[keys %in% names(tableText)]
  if (length(hit) == 0L) {
    stop(
      "composition-matrix: no refusal text pinned for the cell '",
      keys[1L],
      "' - matrix vocabulary needs a human look"
    )
  }
  usedText <<- c(usedText, hit[1L])
  tableText[[hit[1L]]]
}

## ---- 7. The checks ---------------------------------------------------------

checks <- list()
# act(setupResult, seed) runs inside attempt(); setup(seed) does not, so a
# fixture that fails to build is a harness failure rather than a refusal -
# unless the claim is S (then the failure is the disagreement) or the check
# says the fixture's construction is itself the claim (setupClaim). msg is the
# regular expression an R or M check's refusal must match; generic lets a
# bare R error carry that text (a cell unreachable for want of a formal).
addCheck <- function(
  source,
  label,
  expect,
  act,
  setup = NULL,
  anchor = NULL,
  setupClaim = FALSE,
  msg = NULL,
  generic = FALSE
) {
  if (expect != "S" && is.null(msg)) {
    stop("composition-matrix: check '", label, "' needs a refusal text")
  }
  checks[[length(checks) + 1L]] <<- list(
    source = source,
    label = label,
    expect = expect,
    act = act,
    setup = setup,
    anchor = anchor,
    setupClaim = setupClaim,
    msg = msg,
    generic = generic
  )
}
addMutation <- function(
  source,
  label,
  expect,
  variant,
  probe,
  anchor = NULL,
  msg = NULL
) {
  force(variant)
  force(probe)
  addCheck(
    source,
    label,
    expect,
    act = function(s, seed) mutate[[probe]](s, variant, seed),
    setup = function(seed) buildBase(variant, seed),
    anchor = anchor,
    msg = msg
  )
}

lines <- readLines(matrixPath)
matrixText <- gsub("\\s+", " ", paste(lines, collapse = " "))

# -- tables 1 and 2, read from the file
claims <- parseTables(lines)
checkReasons(claims, lines)
invisible(lapply(claims, function(cl) {
  fam <- cl$family
  cap <- cl$capability
  label <- sprintf("%-8s %-11s %s", fam, cap, cl$token)
  if (cl$qualifier != "") {
    label <- paste0(label, ", ", cl$qualifier)
  }
  if (fam == "hurdle" && cl$token == "-") {
    return(invisible()) # no sampler, no concept: the row's footnote [f10]
  }
  if (cl$token == "-") {
    if (cap == "updateScale") {
      # [f7]: ignored rather than refused where the transform is fixed
      addMutation(cl$table, label, "S", fam, cap)
    } else if (cap == "getLatents" && fam %in% c("gaussian", "hetero")) {
      # reports nothing: the latent concept does not apply to this sampler
      addMutation(
        cl$table,
        label,
        "R",
        fam,
        "nullLatents",
        msg = "reports NULL, as the '-' cell says"
      )
    }
    return(invisible())
  }
  variants <- if (cl$qualifier == "") {
    fam
  } else {
    key <- paste(fam, cap, cl$qualifier, sep = "|")
    if (is.null(qualifierVariants[[key]])) {
      stop(
        "composition-matrix: no fixture for qualifier '",
        key,
        "' - matrix vocabulary needs a human look"
      )
    }
    usedVariants <<- c(usedVariants, key)
    qualifierVariants[[key]]
  }
  text <- if (cl$token == "S") NULL else lookupText(fam, cap, cl$qualifier)
  for (v in variants) {
    local({
      v <- v
      lab <- if (length(variants) > 1L) paste0(label, " [", v, "]") else label
      if (cap == "xbart") {
        addCheck(
          cl$table,
          lab,
          cl$token,
          act = function(s, seed) doXbart(fam, seed),
          msg = text
        )
      } else if (cap == "flatc") {
        addCheck(
          cl$table,
          lab,
          cl$token,
          act = function(s, seed) doFlatC(s, v),
          setup = function(seed) buildBase(v, seed),
          setupClaim = fam == "hurdle",
          msg = text
        )
      } else {
        addMutation(cl$table, lab, cl$token, v, cap, msg = text)
      }
    })
  }
}))

# xbart's other refusal of the classification families: an ordered or
# categorical response, whose message redirects to bart()
for (r in c("ordered", "factor")) {
  local({
    r <- r
    addCheck(
      "table2",
      sprintf(
        "%-8s xbart       R, %s response",
        if (r == "ordered") "ordinal" else "multinom",
        r
      ),
      "R",
      act = function(s, seed) doXbart("gaussian", seed, response = r),
      msg = "xbart does not fit a 3-level"
    )
  })
}

# -- prose: construction reach
reachAnchor <- "gaussian and probit reach all three"
onlyAnchor <- "student, logistic and aft reach `bart()` and `dbarts()` only"
bartBTAnchor <- "are out of `bartBT()`'s reach"
bartBTText <- "unused argument \\(family = "
for (fam in c("gaussian", "probit")) {
  local({
    fam <- fam
    addCheck(
      "prose",
      sprintf("reach %-8s bartBT", fam),
      "S",
      function(s, seed) doBartBT(fam, seed),
      anchor = reachAnchor
    )
  })
}
for (fam in c("gaussian", "student", "probit", "logistic", "aft")) {
  local({
    fam <- fam
    addCheck(
      "prose",
      sprintf("reach %-8s bart", fam),
      "S",
      function(s, seed) doBart(fam, seed),
      anchor = reachAnchor
    )
    addCheck(
      "prose",
      sprintf("reach %-8s dbarts", fam),
      "S",
      function(s, seed) NULL,
      setup = function(seed) buildBase(fam, seed),
      anchor = reachAnchor
    )
  })
}
for (fam in c("student", "logistic", "aft")) {
  local({
    fam <- fam
    addCheck(
      "prose",
      sprintf("reach %-8s bartBT", fam),
      "M",
      function(s, seed) doBartBT(fam, seed),
      anchor = onlyAnchor,
      msg = bartBTText,
      generic = TRUE
    )
  })
}
for (fam in c("ordinal", "nbinom", "multinom", "hurdle", "hazard", "bcf")) {
  local({
    fam <- fam
    addCheck(
      "prose",
      sprintf("reach %-8s bartBT", fam),
      "M",
      function(s, seed) doBartBT(fam, seed),
      anchor = bartBTAnchor,
      msg = bartBTText,
      generic = TRUE
    )
  })
}
addCheck(
  "prose",
  "reach hetero   bartBT",
  "M",
  function(s, seed) {
    d <- mkXY(seed)
    bartBT(d$x, d$y, variance = varForest())
  },
  anchor = bartBTAnchor,
  msg = "unused argument \\(variance = ",
  generic = TRUE
)
for (fam in c(
  "ordinal",
  "nbinom",
  "multinom",
  "hurdle",
  "hazard",
  "bcf",
  "hetero"
)) {
  local({
    fam <- fam
    addCheck(
      "prose",
      sprintf("reach %-8s bart", fam),
      "S",
      function(s, seed) doBart(fam, seed),
      anchor = "`bart()` ships all six"
    )
  })
}
for (fam in c("ordinal", "nbinom", "multinom", "hazard", "bcf", "hetero")) {
  local({
    fam <- fam
    addCheck(
      "prose",
      sprintf("reach %-8s dbarts", fam),
      "S",
      function(s, seed) NULL,
      setup = function(seed) buildBase(fam, seed),
      anchor = "`dbarts()` + R5 ships every one but hurdle"
    )
  })
}
addCheck(
  "prose",
  "reach hurdle   dbarts",
  "R",
  function(s, seed) buildBase("hurdle", seed),
  anchor = "`dbarts()` + R5 ships every one but hurdle",
  msg = "composes two independent samplers"
)
addCheck(
  "prose",
  "reach twopart  bart",
  "R",
  function(s, seed) {
    d <- mkXY(seed)
    do.call(bart, c(list(d$x, d$y, family = "twopart"), doorArgs()))
  },
  anchor = "is not a family token at either door",
  msg = "'family' should be one of"
)
addCheck(
  "prose",
  "bartBT factor of three levels",
  "R",
  function(s, seed) {
    d <- mkXY(seed)
    bartBT(d$x, factor(d$label), ntree = 3L, ndpost = 1L, nskip = 0L)
  },
  anchor = "a factor of three or more levels",
  msg = "does not fit a factor response with three or more levels"
)

# -- prose: forests = admits gaussian/probit/logistic only; variance forest
# requires gaussian or aft
for (fam in c("aft", "ordinal", "nbinom")) {
  local({
    fam <- fam
    addCheck(
      "prose",
      sprintf("forests= %-8s dbarts", fam),
      "R",
      function(s, seed) {
        d <- mkXY(seed)
        y <- switch(
          fam,
          aft = cbind(d$time, d$status),
          ordinal = d$yOrd,
          d$yNb
        )
        dbarts(
          d$x,
          y,
          forests = list(
            dbartsForests$forest(),
            dbartsForests$forest(basis = ~ factor(d$z))
          ),
          family = fam,
          control = ctl(seed),
          n.trees = 4L
        )
      },
      anchor = "A `forests =` fit resolves gaussian, probit or logistic only",
      msg = paste0(
        "a model of several forests does not support family \"",
        fam,
        "\""
      )
    )
  })
}
addCheck(
  "prose",
  "forests= aft      bart forest() term",
  "R",
  function(s, seed) {
    d <- mkXY(seed)
    df <- data.frame(x1 = d$x[, 1L], x2 = d$x[, 2L], z = d$z, y = d$time)
    do.call(
      bart,
      c(
        list(
          survival::Surv(y, rep(1, n)) ~ x1 + forest(x1, basis = ~z),
          df,
          family = "aft"
        ),
        doorArgs()
      )
    )
  },
  anchor = "under an identical gate",
  msg = "does not support a forest\\(\\) formula term"
)
# the string "extra:variance" below is cited by docs/design/aft-variance-forest.md
for (fam in c("gaussian", "aft")) {
  local({
    fam <- fam
    v <- if (fam == "aft") "aft.var" else "hetero"
    addCheck(
      "prose",
      sprintf("variance= %-8s", fam),
      "S",
      function(s, seed) NULL,
      setup = function(seed) buildBase(v, seed),
      anchor = "requires `family = \"gaussian\"` or `\"aft\"`"
    )
  })
}
for (fam in c("probit", "logistic", "ordinal", "nbinom", "student")) {
  local({
    fam <- fam
    addCheck(
      "prose",
      sprintf("variance= %-8s", fam),
      "R",
      function(s, seed) buildBase(fam, seed, list(variance = varForest())),
      anchor = if (fam == "student") {
        "it refuses Student-t residuals"
      } else {
        "The other four single-forest families"
      },
      msg = if (fam == "student") {
        "a variance forest does not support Student-t residuals"
      } else {
        paste0(
          "a variance forest requires family = \"gaussian\" or \"aft\"; ",
          "family \"",
          fam,
          "\""
        )
      }
    )
  })
}
addCheck(
  "prose",
  "variance= gaussian monotone",
  "R",
  function(s, seed) {
    d <- mkXY(seed)
    do.call(
      bart,
      c(
        list(d$x, d$y, variance = varForest(), monotone = c(1L, 0L)),
        doorArgs()
      )
    )
  },
  anchor = "not supported with monotone constraints",
  msg = "a variance forest is not supported with monotone constraints"
)
# the variance forest never takes DART itself; a DART mean forest composes
addCheck(
  "prose",
  "variance= gaussian dart mean forest",
  "S",
  function(s, seed) NULL,
  setup = function(seed) {
    buildBase("hetero", seed, list(split.probs = dbarts:::dart()))
  },
  anchor = "It never takes DART either"
)

# -- prose: DART refused for both couplings
dartAnchor <- "DART is refused for both multi-forest couplings by value"
addCheck(
  "prose",
  "dart bcf",
  "R",
  function(s, seed) {
    buildBase("bcf", seed, list(split.probs = dbarts:::dart()))
  },
  anchor = dartAnchor,
  msg = "a model of several forests does not support 'split.probs'"
)
addCheck(
  "prose",
  "dart multinom",
  "R",
  function(s, seed) {
    d <- mkXY(seed)
    do.call(
      bart,
      c(bartArgs("multinom", d), doorArgs(split.probs = dbarts:::dart()))
    )
  },
  anchor = dartAnchor,
  msg = "multinomial .softmax. model does not support .split.probs."
)

# -- prose: warm start and grow-from-root
warmAnchor <- "every other family's `bart` arc takes `warm.start`"
warmDonor <- function(d) {
  do.call(bart, c(list(d$x, d$y), doorArgs(keepSampler = TRUE)))
}
for (fam in c("ordinal", "nbinom", "multinom", "hurdle")) {
  local({
    fam <- fam
    addCheck(
      "prose",
      sprintf("grow-from-root %-8s bart", fam),
      "S",
      function(s, seed) {
        d <- mkXY(seed)
        do.call(bart, c(bartArgs(fam, d), doorArgs(n.grow.sweeps = 1L)))
      },
      anchor = "grow-from-root ships on every family"
    )
    if (fam == "multinom") {
      addCheck(
        "prose",
        sprintf("warm start %-8s bart", fam),
        "M",
        function(s, seed) {
          d <- mkXY(seed)
          do.call(
            bart,
            c(bartArgs(fam, d), doorArgs(warm.start = warmDonor(d)))
          )
        },
        anchor = "multinomial `bart` arc, which refuses before it builds",
        msg = "does not support a multi-forest sampler"
      )
    } else {
      addCheck(
        "prose",
        sprintf("warm start %-8s bart", fam),
        "S",
        function(s, seed) {
          d <- mkXY(seed)
          do.call(
            bart,
            c(bartArgs(fam, d), doorArgs(warm.start = warmDonor(d)))
          )
        },
        anchor = warmAnchor
      )
    }
  })
}
treeKey <- c("tree", "var", "value")
for (fam in c("gaussian", "student", "probit", "logistic", "aft", "hazard")) {
  local({
    fam <- fam
    addMutation(
      "prose",
      sprintf("grow-from-root %-8s", fam),
      "S",
      fam,
      "growFromRoot",
      anchor = "grow-from-root ships on every family"
    )
    addCheck(
      "prose",
      sprintf("warm start %-8s", fam),
      "S",
      function(s, seed) {
        s$sampler$installTrees(s$donor)
        effect(
          identical(
            s$sampler$getTrees(current = TRUE)[treeKey],
            s$donor$getTrees(current = TRUE)[treeKey]
          ),
          "installed trees equal the donor's"
        )
      },
      setup = function(seed) {
        list(
          sampler = buildBase(fam, seed),
          # same data, another stream: the donor's trees differ from the sampler's
          donor = buildBase(fam, seed, list(control = ctl(seed + 1000L)))
        )
      },
      anchor = warmAnchor
    )
  })
}
addMutation(
  "prose",
  "grow-from-root bcf (two forests)",
  "S",
  "bcf",
  "growFromRoot",
  anchor = "covered at two forests"
)
addMutation(
  "prose",
  "grow-from-root hetero",
  "S",
  "hetero",
  "growFromRoot",
  anchor = "grow-from-root ships on every family"
)
addCheck(
  "prose",
  "warm start bcf donor (multi-forest)",
  "M",
  function(s, seed) s$sampler$installTrees(s$donor),
  setup = function(seed) {
    list(
      sampler = buildBase("bcf", seed),
      donor = buildBase("bcf", seed + 1000L)
    )
  },
  anchor = "wherever the sampler carries several forests: bcf",
  msg = "does not support a multi-forest sampler"
)

# -- prose: setResponse / setOffset / setPredictor open wherever a sampler
# exists, multinomial taking the first as its count matrix, or as a factor
# where every row holds one trial, and blocking the second
openAnchor <- "are open wherever a sampler exists"
samplerVariants <- c(
  "gaussian",
  "student",
  "probit",
  "logistic",
  "ordinal",
  "nbinom",
  "multinom",
  "aft",
  "hazard",
  "bcf",
  "hetero"
)
for (v in samplerVariants) {
  for (probe in c("setResponse", "setOffset", "setPredictor")) {
    blocked <- v == "multinom" && probe == "setOffset"
    addMutation(
      "prose",
      sprintf("%-8s %s", v, probe),
      if (blocked) "R" else "S",
      v,
      probe,
      anchor = openAnchor,
      msg = if (blocked) multinomText("setOffset") else NULL
    )
  }
}

responseAnchor <- paste(
  "multinomial takes `setResponse` as its count matrix, or as a factor where",
  "every row holds one trial, and never as a numeric vector"
)
addMutation(
  "prose",
  "multinom setResponse, a vector",
  "R",
  "multinom",
  "setResponseVector",
  anchor = responseAnchor,
  msg = "a vector cannot say how each row's trials split"
)
addCheck(
  "prose",
  "multinom setResponse, a factor",
  "S",
  function(s, seed) {
    label <- mkXY(seed)$label %% 3L + 1L
    counts <- outer(label, 1:3, "==") + 0
    # the levels in another order than the sampler's: they are read by label
    s$setResponse(factor(label, levels = 3:1))
    effect(
      isTRUE(all.equal(unname(dbarts:::dataCounts(s$data)), counts)),
      "one trial per row, in the category the factor names"
    )
    asCounts <- buildBase("multinom", seed)
    asCounts$setResponse(counts)
    draws <- drawsOf(s)
    effect(sameDraws(draws, drawsOf(asCounts)), "the count matrix's draws")
    effect(
      !sameDraws(draws, drawsOf(buildBase("multinom", seed))),
      "the factor in the next sweep"
    )
  },
  setup = function(seed) buildBase("multinom", seed),
  anchor = responseAnchor
)
addCheck(
  "prose",
  "multinom setResponse, a factor over several trials",
  "R",
  function(s, seed) s$setResponse(factor(mkXY(seed)$label)),
  setup = function(seed) {
    s <- buildBase("multinom", seed)
    s$setResponse(2 * unname(dbarts:::dataCounts(s$data)))
    s
  },
  anchor = responseAnchor,
  msg = "a factor gives one trial to each row"
)

# -- prose: updateScale = TRUE on setActiveRows (every variant) and setWeights
# (where the case-weights cell is S) follows the unit-scale cell: run where it
# is a no-op or a re-anchor, refused on bcf; multinomial takes it on both and
# derives nothing
scaleAnchor <- paste0(
  "`updateScale = TRUE`, on `setResponse`, `setOffset`, `setWeights` and ",
  "`setActiveRows`, follows the unit-scale column"
)
for (v in samplerVariants) {
  for (probe in c("updateScaleActiveRows", "updateScaleWeights")) {
    if (
      probe == "updateScaleWeights" &&
        !v %in%
          c(
            "gaussian",
            "student",
            "logistic",
            "nbinom",
            "hetero",
            "bcf",
            "multinom"
          )
    ) {
      next
    }
    refused <- v == "bcf"
    addMutation(
      "prose",
      sprintf("%-8s %s", v, probe),
      if (refused) "M" else "S",
      v,
      probe,
      anchor = scaleAnchor,
      msg = if (refused) {
        "does not support a sampler that carries forest amplitudes"
      }
    )
  }
}

# -- prose: setResponseRange, on the families whose response has a range
for (v in samplerVariants) {
  ranged <- v %in% c("gaussian", "student", "aft", "hetero")
  addMutation(
    "prose",
    sprintf("%-8s setResponseRange", v),
    if (ranged) {
      "S"
    } else if (v == "bcf") {
      "M"
    } else {
      "R"
    },
    v,
    "setResponseRange",
    anchor = "is open on gaussian, student, aft and hetero, whose response has a range",
    msg = if (v == "bcf") {
      "does not support a sampler that carries forest amplitudes"
    } else if (!ranged) {
      "only gaussian and aft \\(survival\\) samplers have a response range"
    }
  )
}

# -- prose: whole-data setData needs a sampler that owns its predictors, one
# forest, and a status-free family
dataAnchor <- "Whole-data `setData` (n free) is narrower than `setPredictor`"
addMutation(
  "prose",
  "setData gaussian",
  "S",
  "gaussian",
  "setData",
  anchor = dataAnchor
)
addMutation(
  "prose",
  "setData aft",
  "R",
  "aft",
  "setData",
  anchor = dataAnchor,
  msg = "fix the censoring structure at creation"
)
addMutation(
  "prose",
  "setData bcf",
  "R",
  "bcf",
  "setData",
  anchor = dataAnchor,
  msg = "does not support a sampler that carries forest amplitudes"
)
addMutation(
  "prose",
  "setData multinom",
  "S",
  "multinom",
  "setData",
  anchor = dataAnchor
)

# -- prose: bcf "only" cells, the third hazard spelling
addMutation(
  "prose",
  "bcf.probit setSigma",
  "R",
  "bcf.probit",
  "setSigma",
  anchor = "S, gaussian only",
  msg = fixedSigmaText
)
addMutation(
  "prose",
  "bcf.logistic setSigma",
  "R",
  "bcf.logistic",
  "setSigma",
  anchor = "S, gaussian only",
  msg = fixedSigmaText
)
addMutation(
  "prose",
  "bcf getLatents gaussian",
  "R",
  "bcf",
  "nullLatents",
  anchor = "S, probit/logistic only",
  msg = "reports NULL, as the '-' cell says"
)
addMutation(
  "prose",
  "hazard.logistic setWeights",
  "S",
  "hazard.logistic",
  "setWeights",
  anchor = "or, under the third spelling, the logistic row"
)
addMutation(
  "prose",
  "hazard.logistic getLatents",
  "S",
  "hazard.logistic",
  "getLatents",
  anchor = "or, under the third spelling, the logistic row"
)

# -- prose: a zero weight is taken by every sampler but an aft one, and takes
# its row out: another response there leaves every other row's draws alone,
# where another in a row of weight one does not
zeroAnchor <- "is taken by every sampler but an aft one"
for (v in c(
  "gaussian",
  "student",
  "probit",
  "ordinal",
  "hetero",
  "bcf",
  "logistic",
  "bcf.logistic",
  "aft",
  "nbinom",
  "multinom"
)) {
  local({
    v <- v
    refused <- v == "aft"
    addCheck(
      "prose",
      sprintf("zero weight at creation %-8s", v),
      if (refused) "R" else "S",
      function(s, seed) {
        w <- c(0, rep(1, n - 1L))
        s <- buildBase(v, seed, list(weights = w))
        effect(
          identical(as.numeric(dbarts:::dataWeights(s$data)), w),
          "weights read back"
        )
        # the draws at every row but the first, the response changed at 'row'
        others <- function(row = NULL) {
          s <- buildBase(v, seed, list(weights = w))
          if (!is.null(row)) {
            s$setResponse(otherResponse(s, v, row))
          }
          matrix(s$run(0L, 3L)$train, nrow = n)[-1L, ]
        }
        effect(
          isTRUE(all.equal(others(), others(1L))),
          "the row out of the likelihood"
        )
        effect(
          !isTRUE(all.equal(others(), others(2L))),
          "a row of weight one in it"
        )
      },
      anchor = zeroAnchor,
      msg = aftWeightsText
    )
  })
}

# -- prose: the universal capabilities
for (v in c(samplerVariants, "aft.var", "bcf.probit", "bcf.logistic")) {
  addMutation(
    "prose",
    sprintf("active-rows mask %-12s", v),
    "S",
    v,
    "activeRows",
    anchor = "the mid-chain active-rows mask"
  )
}
addMutation(
  "prose",
  "per-forest mask multinom",
  "R",
  "multinom",
  "setForestWeights",
  anchor = "Multinomial's per-forest active-rows mask: refused permanently",
  msg = multinomText("setForestWeights")
)
for (fam in c(
  "gaussian",
  "student",
  "probit",
  "logistic",
  "ordinal",
  "nbinom",
  "multinom",
  "aft",
  "hazard",
  "hurdle",
  "bcf",
  "hetero"
)) {
  local({
    fam <- fam
    addCheck(
      "prose",
      sprintf("extract loglik %-8s", fam),
      "S",
      function(s, seed) {
        ll <- extract(s, type = "loglik")
        effect(is.numeric(ll) && length(ll) > 0L, "loglik is numeric")
      },
      setup = function(seed) doBart(fam, seed),
      anchor = "`extract(type = \"loglik\")` (every row"
    )
  })
}
addCheck(
  "prose",
  "hurdle bart weights",
  "R",
  function(s, seed) {
    d <- mkXY(seed)
    do.call(
      bart,
      c(bartArgs("hurdle", d), doorArgs(), list(weights = rep(2, n)))
    )
  },
  anchor = "takes its weights at 0 and 1",
  msg = "takes weights of 0 and 1 only"
)
for (v in c(
  "gaussian",
  "student",
  "probit",
  "logistic",
  "ordinal",
  "nbinom",
  "aft",
  "hazard",
  "hetero",
  "bcf",
  "multinom"
)) {
  refused <- v == "multinom"
  addMutation(
    "prose",
    sprintf("named leaf sd %-8s", v),
    if (refused) "R" else "S",
    v,
    "leafSd",
    anchor = "A named leaf-prior sd",
    msg = if (refused) "takes normal\\(k = \\) with a fixed k"
  )
  addMutation(
    "prose",
    sprintf("half-t leaf sd %-8s", v),
    if (refused) "R" else "S",
    v,
    "leafHalfT",
    anchor = "A named leaf-prior sd",
    msg = if (refused) "takes normal\\(k = \\) with a fixed k"
  )
}

# -- prose: section 6, what the engine's builders take beyond the family. Not
# a full cross: one probe per builder, leaf, storage or refusal that a change
# to the engine's stores, factories or replay could move
# the predictors with their values below a half at 0, and the same values as
# a sparse matrix
withZeros <- function(x) {
  x[x < 0.5] <- 0
  x
}
asSparse <- function(x) {
  methods::as(Matrix::Matrix(x, sparse = TRUE), "dgCMatrix")
}
leafPriors <- list(
  linear = function() dbarts:::linear(columns = 1L)
)

singleAnchor <- "`storage = \"single\"` is taken by a gaussian or Student-t fit"
singleFamilyText <- "currently supported only for gaussian models"
singleForestText <- "does not support storage = \"single\""
for (fixture in c(
  "gaussian",
  "student",
  "gaussian weighted",
  "gaussian sparse"
)) {
  local({
    fixture <- fixture
    v <- sub(" .*$", "", fixture)
    x <- if (fixture == "gaussian sparse") asSparse
    extra <- if (fixture == "gaussian weighted") {
      list(weights = seq(0.5, 1.5, length.out = n))
    }
    addCheck(
      "prose",
      sprintf("single precision %s", fixture),
      "S",
      function(s, seed) {
        single <- drawsOf(s)
        double <- drawsOf(buildBase(v, seed, extra, x = x))
        effect(
          !identical(single$train, double$train),
          "rounding of the residual"
        )
        effect(
          isTRUE(all.equal(single, double, tolerance = 1e-4)),
          "the double-precision draws but for rounding"
        )
      },
      setup = function(seed) {
        buildBase(
          v,
          seed,
          c(extra, list(control = ctl(seed, storage = "single"))),
          x = x
        )
      },
      anchor = singleAnchor
    )
  })
}
# the variant, what more its construction takes, and the refusal
singleRefusals <- list(
  probit = list("probit", list, singleFamilyText),
  logistic = list("logistic", list, singleFamilyText),
  aft = list("aft", list, singleFamilyText),
  monotone = list(
    "gaussian",
    function() list(monotone = c(1L, 0L)),
    "with constant leaves and no monotone constraint"
  ),
  linear = list(
    "gaussian",
    function() list(leaf.prior = leafPriors$linear()),
    singleFamilyText
  ),
  hetero = list(
    "hetero",
    list,
    "not supported with a heteroscedastic variance forest"
  ),
  bcf = list("bcf", list, singleForestText),
  multinom = list("multinom", list, singleForestText)
)
for (fixture in names(singleRefusals)) {
  local({
    refusal <- singleRefusals[[fixture]]
    addCheck(
      "prose",
      sprintf("single precision %s", fixture),
      "M",
      function(s, seed) {
        buildBase(
          refusal[[1L]],
          seed,
          c(refusal[[2L]](), list(control = ctl(seed, storage = "single")))
        )
      },
      anchor = singleAnchor,
      msg = refusal[[3L]]
    )
  })
}
addCheck(
  "prose",
  "single precision xbart",
  "S",
  function(s, seed) {
    single <- doXbart("gaussian", seed, storage = "single")
    double <- doXbart("gaussian", seed)
    effect(!identical(single, double), "losses other than double's")
    effect(
      isTRUE(all.equal(single, double, tolerance = 1e-4)),
      "the losses of the same fit in double"
    )
  },
  anchor = singleAnchor
)
addCheck(
  "prose",
  "single precision xbart probit",
  "M",
  function(s, seed) doXbart("probit", seed, storage = "single"),
  anchor = singleAnchor,
  msg = singleFamilyText
)

sparseAnchor <- "is taken at creation by every family but hurdle"
for (v in c(
  "gaussian",
  "logistic",
  "aft",
  "hazard",
  "hetero",
  "bcf",
  "multinom"
)) {
  local({
    v <- v
    # the basis of the bcf fixture has no value at test rows, and the hazard
    # fixture has none of its own
    tested <- v != "bcf"
    test <- function(seed) if (tested) list(test = mkXY(seed)$x[1:5, ])
    addCheck(
      "prose",
      sprintf("sparse predictors %s", v),
      "S",
      function(s, seed) {
        effect(
          dbarts:::predictorSourceIsSparse(dbarts:::dataPredictors(s$data)),
          "predictors held sparse"
        )
        sweeps <- 5L
        dense <- drawsOf(buildBase(v, seed, test(seed), x = withZeros), sweeps)
        fits <- matrix(if (tested) dense$test else dense$train, ncol = sweeps)
        effect(any(diff(fits) != 0), "fits that differ from row to row")
        effect(
          sameDraws(drawsOf(s, sweeps), dense),
          "the draws of the same values held dense, at the test rows too"
        )
      },
      setup = function(seed) {
        buildBase(v, seed, test(seed), x = function(x) asSparse(withZeros(x)))
      },
      anchor = sparseAnchor
    )
  })
}
addCheck(
  "prose",
  "sparse predictors xbart",
  "S",
  function(s, seed) {
    d <- mkXY(seed)
    losses <- function(x) {
      xbart(
        x,
        d$y,
        n.samples = 2L,
        n.reps = 1L,
        n.burn = c(1L, 1L),
        n.trees = 3L,
        n.threads = 1L,
        sigest = 0.5,
        seed = seed,
        verbose = FALSE
      )
    }
    dense <- withZeros(d$x)
    effect(
      isTRUE(all.equal(losses(asSparse(dense)), losses(dense))),
      "the losses of the same values held dense"
    )
  },
  anchor = sparseAnchor
)
addCheck(
  "prose",
  "sparse predictors hurdle",
  "M",
  function(s, seed) {
    args <- bartArgs("hurdle", mkXY(seed))
    args[[1L]] <- asSparse(args[[1L]])
    do.call(bart, c(args, doorArgs()))
  },
  anchor = sparseAnchor,
  msg = "\"hurdle.lognormal\" does not take a sparse design matrix"
)
addCheck(
  "prose",
  "sparse predictors setData",
  "S",
  function(s, seed) {
    replaced <- function(sampler, as) {
      d <- mkXY(seed + 1L)
      sampler$setData(dbartsData(as(withZeros(d$x)), d$y))
      drawsOf(sampler, 5L)
    }
    dense <- replaced(buildBase("gaussian", seed, x = withZeros), identity)
    effect(
      any(diff(matrix(dense$train, ncol = 5L)) != 0),
      "fits that differ from row to row"
    )
    effect(
      sameDraws(replaced(s, asSparse), dense),
      "the draws of the same values held dense"
    )
  },
  setup = function(seed) {
    buildBase("gaussian", seed, x = function(x) asSparse(withZeros(x)))
  },
  anchor = "wherever a dense one is, whatever the sampler held"
)

keptRows <- c(2:15, 18:33)
subsetWeights <- seq(0.5, 1.5, length.out = n)
for (v in c("gaussian", "multinom", "aft", "hazard")) {
  local({
    v <- v
    # the gaussian fit is weighted, a subset taking the weights with the rows
    weights <- function(rows) {
      if (v == "gaussian") list(weights = subsetWeights[rows])
    }
    addCheck(
      "prose",
      sprintf("subset %s", v),
      "S",
      function(s, seed) {
        effect(
          sameDraws(
            drawsOf(s),
            drawsOf(buildBase(v, seed, weights(keptRows), rows = keptRows))
          ),
          "the draws of the kept rows alone"
        )
      },
      setup = function(seed) {
        buildBase(v, seed, c(weights(seq_len(n)), list(subset = keptRows)))
      },
      anchor = "keeps the rows it names on every family"
    )
  })
}

cutsAnchor <- "are taken by every sampler, one of several forests included"
for (v in c("gaussian", "multinom", "bcf")) {
  local({
    v <- v
    addCheck(
      "prose",
      sprintf("per-column n.cuts %s", v),
      "S",
      function(s, seed) {
        cuts <- s$data@cutPoints
        effect(
          identical(unname(lengths(cuts)), c(3L, 20L)),
          "each column's own number of cut points"
        )
        trees <- do.call(
          rbind,
          lapply(1:30, function(i) {
            s$run(0L, 1L)
            s$getTrees(current = TRUE)[c("var", "value")]
          })
        )
        used <- lapply(1:2, function(j) unique(trees$value[trees$var == j]))
        effect(
          length(used[[1L]]) > 1L &&
            length(used[[2L]]) > 3L &&
            all(used[[1L]] %in% cuts[[1L]]) &&
            all(used[[2L]] %in% cuts[[2L]]),
          "splits at those cut points alone"
        )
      },
      setup = function(seed) buildBase(v, seed, list(n.cuts = c(3L, 20L))),
      anchor = cutsAnchor
    )
  })
}
testAnchor <- "several forests take them where every basis is written as code"
addCheck(
  "prose",
  "test rows bcf dbarts",
  "S",
  function(s, seed) testFitsAreTraining(s$run(0L, 1L)),
  setup = function(seed) bcfInFrame(seed, test = bcfFrame(seed)[1:5, ]),
  anchor = testAnchor
)
addCheck(
  "prose",
  "test rows bcf bart",
  "S",
  function(s, seed) {
    testFitsAreTraining(list(test = s$yhat.test, train = s$yhat.train))
  },
  setup = function(seed) doBart("bcf", seed, test = bcfFrame(seed)[1:5, ]),
  anchor = testAnchor
)
addCheck(
  "prose",
  "test rows bcf extract forest",
  "S",
  function(s, seed) {
    fits <- lapply(
      c("test", "train"),
      function(sample) extract(s, type = "forest", sample = sample)
    )
    effect(
      sameDraws(c(fits[[1L]]), c(fits[[2L]][, 1:5, ])),
      "each forest's fits of the same training rows"
    )
  },
  setup = function(seed) doBart("bcf", seed, test = bcfFrame(seed)[1:5, ]),
  anchor = testAnchor
)
addCheck(
  "prose",
  "test rows bcf basis of values",
  "M",
  function(s, seed) s$setTestPredictor(bcfFrame(seed)[1:5, ]),
  setup = function(seed) {
    s <- bcfInFrame(seed)
    s$setForestBasis(2L, factor(bcfFrame(seed)$z))
    s
  },
  anchor = testAnchor,
  msg = "is given as values, one for each training row"
)
addCheck(
  "prose",
  "new rows bcf predict",
  "S",
  function(s, seed) {
    d <- mkXY(seed)
    fits <- s$run(0L, 1L)$train
    fits <- matrix(fits, length(d$z))[1:5, ]
    atRows <- s$predict(d$x[1:5, ], bases = factor(d$z)[1:5], current = TRUE)
    effect(isTRUE(all.equal(c(atRows), c(fits))), "the run's own fits there")
  },
  setup = function(seed) buildBase("bcf", seed),
  anchor = "sums them at new rows by `$predict`"
)
leafExtra <- function(leaf) {
  if (leaf != "constant") list(leaf.prior = leafPriors[[leaf]]())
}
# the leaf a sampler draws, told from the fits of one tree that never splits:
# one value, a line in the leaf's column, or a curve in it. A fit that moves
# with the other column, or a tree that did split, is none of them.
leafShape <- function(leaf, seed) {
  s <- buildBase(
    "gaussian",
    seed,
    c(leafExtra(leaf), list(n.trees = 1L, power = 2, base = 1e-100))
  )
  fit <- as.numeric(s$run(0L, 5L)$train[, 5L])
  if (nrow(s$getTrees(current = TRUE)) != 1L) {
    return("a split")
  }
  x <- mkXY(seed)$x[, 1L]
  # no column names, as the training rows have none
  at <- function(other) s$predict(cbind(x, other, deparse.level = 0L))
  if (!sameDraws(at(0.1), at(0.9))) {
    return("neither")
  }
  if (diff(range(fit)) < 1e-8) {
    "constant"
  } else if (max(abs(resid(lm(fit ~ x)))) < 1e-8) {
    "linear"
  } else {
    "neither"
  }
}
for (leaf in c("constant", "linear")) {
  local({
    leaf <- leaf
    addCheck(
      "prose",
      sprintf("test rows %s leaf", leaf),
      "S",
      function(s, seed) {
        draws <- drawsOf(s)
        effect(
          isTRUE(all.equal(
            draws$test,
            as.numeric(s$predict(mkXY(seed)$x[1:5, ]))
          )),
          "the run's test fits are the current trees' predictions"
        )
        # the test rows are the first training rows
        effect(
          isTRUE(all.equal(
            draws$test,
            draws$train[1:5],
            tolerance = 1e-8
          )),
          "the training fits at the same rows"
        )
        trees <- s$getTrees(current = TRUE)
        effect(
          if (leaf == "linear") {
            !is.null(trees$beta.1) && all(trees$beta.1[trees$var < 0] != 0)
          } else {
            is.null(trees$beta.1)
          },
          "a slope column for the linear leaf and no other"
        )
        effect(leafShape(leaf, seed) == leaf, "the leaf's own shape")
      },
      setup = function(seed) buildBase("gaussian", seed, leafExtra(leaf)),
      anchor = "a run's last test fits are what `$predict` returns"
    )
  })
}
for (kept in c(TRUE, FALSE)) {
  local({
    kept <- kept
    addCheck(
      "prose",
      sprintf(
        "predict hetero variances, %s trees",
        if (kept) "kept" else "current"
      ),
      "S",
      function(s, seed) {
        draws <- drawsOf(s)
        prediction <- s$predict(mkXY(seed)$x[1:5, ])
        effect(
          isTRUE(all.equal(as.numeric(prediction$mean), draws$test)) &&
            isTRUE(all.equal(
              as.numeric(prediction$variance),
              draws$varianceTest
            )),
          "the run's test fits and variances"
        )
      },
      setup = function(seed) {
        buildBase("hetero", seed, list(control = ctl(seed, keepTrees = kept)))
      },
      anchor = "from its kept trees and from the current ones alike"
    )
  })
}

# a forest() option must reach the forest it is written on, so each is read
# off that forest's trees, never off the R-side record: the trees the prior
# draws, those the sweeps then leave, every tree move switched on, and those
# grow-from-root builds
optionTrees <- 20L
everyMove <- c(
  birth_death = 0.4,
  swap = 0.15,
  change = 0.15,
  perturb = 0.15,
  rule_gibbs = 0.15,
  birth = 0.5
)
buildForestOption <- function(v, seed, options, trees = optionTrees) {
  d <- mkXY(seed)
  x <- cbind(d$x, runif(n))
  colnames(x) <- c("x1", "x2", "x3")
  options$n.trees <- trees
  options$proposal.probs <- everyMove
  if (v == "bcf") {
    options$basis <- ~ d$z
  }
  forest <- do.call(dbartsForests$forest, options)
  y <- if (v == "multinom") factor(d$label) else d$y
  s <- dbarts(
    x,
    y,
    forests = if (v == "bcf") {
      list(dbartsForests$forest(n.trees = optionTrees), forest)
    } else {
      forest
    },
    family = if (v == "multinom") "multinomial" else "gaussian",
    control = ctl(seed)
  )
  drawFromPrior(s)
  s
}
drawFromPrior <- function(s) {
  s$sampleTreesFromPrior()
  s$sampleLeafParametersFromPrior()
}
# the trees of the forest the option is on (every category's on multinomial),
# as a list of the predictors each splits on, NA at a leaf
optionForests <- function(s, v) {
  trees <- s$getTrees(current = TRUE)
  forest <- if (is.null(trees$forest)) 1L else as.integer(trees$forest)
  keep <- v != "bcf" | forest == 2L
  splits <- ifelse(trees$var > 0, trees$var, NA)
  split(
    splits[keep],
    paste(forest, trees$tree)[keep]
  )
}
usedBy <- function(tree) unique(tree[!is.na(tree)])
forestOptions <- list(
  vars = list(
    options = function() list(vars = "x2"),
    holds = function(trees, v, times) {
      identical(usedBy(unlist(trees)) + 0, 2)
    }
  ),
  n.trees = list(
    options = function() list(),
    trees = 7L,
    holds = function(trees, v, times) {
      length(trees) == 7L * times * (if (v == "multinom") 3L else 1L)
    }
  ),
  # the root splits and its children do not, where the default prior would
  # split a child in about half of the trees
  "power and base" = list(
    options = function() list(power = 8, base = 0.99),
    holds = function(trees, v, times) mean(lengths(trees) == 3L) > 0.85
  ),
  blocks = list(
    options = function() {
      list(
        blocks = dbartsForests$blocks(list("x1", c("x2", "x3"))),
        power = 0.5,
        base = 0.99
      )
    },
    holds = function(trees, v, times) {
      used <- lapply(trees, usedBy)
      any(lengths(used) == 2L) &&
        !any(vapply(used, function(u) 1 %in% u && length(u) > 1L, NA))
    }
  ),
  interactions = list(
    options = function() {
      list(
        interactions = dbartsForests$interactions(1L),
        power = 0.5,
        base = 0.99
      )
    },
    holds = function(trees, v, times) {
      any(lengths(trees) > 3L) &&
        all(vapply(trees, function(tree) length(usedBy(tree)) <= 1L, NA))
    }
  )
)
optionAnchor <- "shape the trees of the forest they are written on"
for (v in c("gaussian", "bcf", "multinom")) {
  for (option in names(forestOptions)) {
    local({
      v <- v
      option <- option
      recipe <- forestOptions[[option]]
      addCheck(
        "prose",
        sprintf("forest option %s %s", v, option),
        "S",
        function(s, seed) {
          # enough forests that some of the trees are sure to be deep ones
          times <- 20L
          shapes <- function(change) {
            trees <- lapply(seq_len(times), function(i) {
              change()
              optionForests(s, v)
            })
            recipe$holds(do.call(c, trees), v, times)
          }
          effect(
            shapes(function() drawFromPrior(s)),
            paste0("'", option, "' on the trees the prior draws")
          )
          effect(
            shapes(function() s$run(0L, 5L)),
            paste0("'", option, "' on the trees the sweeps leave")
          )
          effect(
            shapes(function() s$growFromRoot(1L)),
            paste0("'", option, "' on the trees grown from the root")
          )
        },
        setup = function(seed) {
          trees <- if (is.null(recipe$trees)) optionTrees else recipe$trees
          buildForestOption(v, seed, recipe$options(), trees)
        },
        anchor = optionAnchor
      )
    })
  }
}
addCheck(
  "prose",
  "forest option bcf sd",
  "S",
  function(s, seed) {
    leaves <- function(s) {
      trees <- s$getTrees(current = TRUE)
      trees$value[as.integer(trees$forest) == 2L & trees$var < 0]
    }
    twice <- buildForestOption("bcf", seed, list(sd = 0.6))
    effect(
      isTRUE(all.equal(leaves(twice), 2 * leaves(s))),
      "twice the sd, twice the leaves the prior draws"
    )
    largest <- function(sd) {
      s <- buildForestOption("bcf", seed, list(sd = sd))
      s$run(0L, 3L)
      max(abs(leaves(s)))
    }
    effect(
      largest(6e-4) < 0.01 * largest(0.6),
      "the sd in the leaves the sweeps draw"
    )
  },
  setup = function(seed) buildForestOption("bcf", seed, list(sd = 0.3)),
  anchor = "`sd` and `amplitude` do on several forests"
)
addCheck(
  "prose",
  "forest option bcf amplitude",
  "S",
  function(s, seed) {
    last <- function(s) {
      s$run(0L, 2L)
      s$getForestAmplitudes()[2L, 1L]
    }
    drawn <- buildForestOption("bcf", seed, list())
    effect(last(s) == 1 && last(drawn) != 1, "a held and a drawn coefficient")
  },
  setup = function(seed) {
    buildForestOption("bcf", seed, list(amplitude = dbarts:::fixed(1)))
  },
  anchor = "`sd` and `amplitude` do on several forests"
)

fractionAnchor <- "Logistic weights may be fractional"
fractions <- seq(0.5, 1.5, length.out = n)
for (v in c("logistic", "bcf.logistic", "nbinom", "multinom")) {
  local({
    v <- v
    logistic <- endsWith(v, "logistic")
    addCheck(
      "prose",
      sprintf("fractional weights %s", v),
      if (logistic) "S" else "R",
      function(s, seed) {
        if (!logistic) {
          return(s$setWeights(fractions))
        }
        # the latents the first sweep under the weights draws, every sampler
        # at the same fits before it; the weights are their shapes
        doors <- list(
          "at creation" = function(w) {
            buildBase(v, seed, list(weights = w))$getLatents()
          },
          "by $setWeights" = function(w) {
            s <- buildBase(v, seed)
            s$setWeights(w)
            effect(all(is.finite(drawsOf(s)$train)), "a finite draw")
            s$getLatents()
          }
        )
        whole <- fractions == round(fractions)
        for (door in names(doors)) {
          latents <- doors[[door]](fractions)
          for (rounded in list(ceiling(fractions), floor(fractions))) {
            effect(
              all((latents != doors[[door]](rounded))[!whole]),
              paste("latents other than at the weights rounded,", door)
            )
          }
        }
      },
      setup = function(seed) buildBase(v, seed),
      anchor = fractionAnchor,
      msg = if (!logistic) "must be non-negative whole numbers"
    )
  })
}
stepAnchor <- "`$getLatentStepCounts` reports on logistic samplers"
for (v in c(
  "logistic",
  "bcf.logistic",
  "nbinom",
  "gaussian",
  "probit",
  "multinom"
)) {
  local({
    v <- v
    reports <- grepl("logistic|nbinom|multinom", v)
    addCheck(
      "prose",
      sprintf("latent step counts %s", v),
      if (reports) "S" else "R",
      function(s, seed) {
        counts <- s$getLatentStepCounts()
        if (is.null(counts)) {
          stop("$getLatentStepCounts reports NULL", call. = FALSE)
        }
        effect(identical(dim(counts), c(1L, 4L)), "one row of four counts")
        if (v == "multinom") {
          effect(counts[1L, "steps"] == 0, "no step on a multinomial sampler")
        }
      },
      setup = function(seed) buildBase(v, seed),
      anchor = stepAnchor,
      msg = if (!reports) "reports NULL"
    )
  })
}
for (v in c("logistic", "bcf.logistic", "nbinom")) {
  local({
    v <- v
    addCheck(
      "prose",
      sprintf("fresh latents after a change %s", v),
      "S",
      function(s, seed) {
        # rows this heavy take the accept-or-keep step wherever the log-odds
        # is under 4.5 in size, and leaves this small keep it there
        small <- 1e-3
        leaves <- if (v == "bcf.logistic") {
          list(
            forests = list(
              dbartsForests$forest(sd = small),
              dbartsForests$forest(basis = ~ factor(mkXY(seed)$z), sd = small)
            )
          )
        } else {
          list(leaf.prior = dbarts:::normal(sd = small))
        }
        stepsAfterChange <- function(fresh) {
          s <- buildBase(
            v,
            seed,
            c(
              leaves,
              list(
                weights = rep(1000, n),
                control = ctl(seed, freshLatentsAfterChange = fresh)
              )
            )
          )
          # at their shipped settings such rows take no Polya-Gamma latent
          dbarts:::setGammaRowTestSettings(s, leastTotal = Inf)
          s$run(0L, 2L)
          s$setWeights(c(1001, rep(1000, n - 1L)))
          before <- s$getLatentStepCounts()[1L, "steps"]
          latents <- s$getLatents()
          s$run(0L, 1L)
          effect(
            !fresh || !any(s$getLatents() == latents),
            "every row's latent drawn afresh"
          )
          s$run(0L, 3L)
          s$getLatentStepCounts()[1L, "steps"] - before
        }
        effect(stepsAfterChange(TRUE) == 0, "no step after a change")
        effect(
          stepsAfterChange(FALSE) == 4L * n - 1L,
          "a step at every row but the changed one, and at it from the next sweep"
        )
      },
      anchor = "unchanged rows of large count step again"
    )
  })
}
largeAnchor <- "A row whose latent would be Polya-Gamma of shape 100 or more"
# the parts of a sweep that are kept or refused, each as a whole
partsOfSweep <- c(
  logistic = 1L,
  nbinom = 1L,
  multinom = nlevels(factor(mkXY(1L)$label)),
  bcf.logistic = 3L # the trees of both forests and the coefficients drawn
)
partsRun <- function(s, n.sweeps) {
  before <- dbarts:::gammaBlockCounts(s)[1L, "blocks"]
  s$run(0L, n.sweeps)
  dbarts:::gammaBlockCounts(s)[1L, "blocks"] - before
}
for (v in names(partsOfSweep)) {
  local({
    v <- v
    addCheck(
      "prose",
      sprintf("rows of large totals %s", v),
      "S",
      function(s, seed) {
        effect(partsRun(s, 3L) == 0, "no gamma latent at a small total")
        s$setWeights(rep(200, n))
        effect(
          partsRun(s, 3L) == 3 * partsOfSweep[[v]],
          "each part of a sweep kept or refused"
        )
        if (v == "bcf.logistic") {
          s$setForestWeights(2L, replace(rep(1, n), 1L, 0))
          effect(partsRun(s, 3L) == 0, "no gamma latent under forest weights")
        }
      },
      setup = function(seed) buildBase(v, seed),
      anchor = largeAnchor
    )
  })
}

for (ck in checks) {
  if (!is.null(ck$anchor) && !grepl(ck$anchor, matrixText, fixed = TRUE)) {
    stop(
      "composition-matrix: the matrix no longer says '",
      ck$anchor,
      "' (check '",
      ck$label,
      "') - the prose probe needs a human look"
    )
  }
}
unused <- c(
  setdiff(names(tableText), usedText),
  setdiff(names(qualifierVariants), usedVariants)
)
if (length(unused) > 0L) {
  stop(
    "composition-matrix: pinned here, stated by no cell of the matrix: '",
    paste(unused, collapse = "', '"),
    "' - a cell that was refused or qualified no longer is; if the package ",
    "changed with it, drop the pin"
  )
}
labels <- vapply(checks, function(ck) ck$label, "")
if (anyDuplicated(labels)) {
  stop(
    "composition-matrix: duplicate check label '",
    labels[anyDuplicated(labels)],
    "'"
  )
}
perPart <- table(factor(
  vapply(checks, function(ck) ck$source, ""),
  levels = names(pinChecks)
))
for (part in names(pinChecks)) {
  if (perPart[[part]] != pinChecks[[part]]) {
    pinStop(
      paste0("the number of ", part, " checks"),
      perPart[[part]],
      pinChecks[[part]]
    )
  }
}

## ---- 8. Run every check, diff against the matrix --------------------------

if (parseOnly) {
  cat(sprintf(
    "composition-matrix: the matrix agrees with every pin and anchor (%d checks not run)\n",
    length(checks)
  ))
  quit(status = 0L)
}

cat(sprintf(
  "composition-matrix: %d checks (%d table 1, %d table 2, %d prose), seeds shifted by %d\n",
  length(checks),
  perPart[["table1"]],
  perPart[["table2"]],
  perPart[["prose"]],
  seedShift
))
cat(sprintf(
  "dbarts from %s (%s build)\n",
  find.package("dbarts"),
  dbarts:::buildInfo()$mode
))

confirmations <- 0L
notes <- character()
disagreements <- character()
harnessFailures <- character()

for (ck in checks) {
  seed <- (sum(utf8ToInt(ck$label)) + seedShift) %% 100000L + 1L
  setupResult <- NULL
  if (!is.null(ck$setup)) {
    setupResult <- tryCatch(ck$setup(seed), error = function(e) e)
    if (inherits(setupResult, "error")) {
      if (ck$expect != "S" && !ck$setupClaim) {
        harnessFailures <- c(
          harnessFailures,
          sprintf(
            "[%s] %s: fixture did not build (%s)",
            ck$source,
            ck$label,
            conditionMessage(setupResult)
          )
        )
        next
      }
      result <- attempt(stop(conditionMessage(setupResult)))
    } else {
      result <- attempt(ck$act(setupResult, seed))
    }
  } else {
    result <- attempt(ck$act(NULL, seed))
  }
  if (result$verdict == "HARNESS") {
    harnessFailures <- c(
      harnessFailures,
      sprintf("[%s] %s: %s", ck$source, ck$label, result$detail)
    )
    next
  }
  expect <- ck$expect
  msg <- ck$msg
  if (nzchar(flipText) && grepl(flipText, ck$label, fixed = TRUE)) {
    expect <- if (expect == "S") "R" else "S"
    msg <- ""
  }
  textOk <- !is.null(msg) && grepl(msg, result$detail)
  agree <- switch(
    expect,
    S = result$verdict == "CONSTRUCTS",
    R = textOk &&
      (result$verdict == "REFUSES" ||
        (ck$generic && result$verdict == "ERRORS")),
    M = textOk &&
      (result$verdict == "REFUSES" ||
        (ck$generic && result$verdict == "ERRORS"))
  )
  line <- sprintf(
    "[%s] %s: matrix %s, got %s%s",
    ck$source,
    ck$label,
    expect,
    result$verdict,
    if (nzchar(result$detail)) sprintf(" (%s)", result$detail) else ""
  )
  if (!agree && expect != "S" && result$verdict %in% c("REFUSES", "ERRORS")) {
    line <- paste0(line, sprintf(" - expected text /%s/", msg))
  }
  if (verbose) {
    cat(if (agree) "ok   " else "FAIL ", line, "\n")
  }
  if (agree) {
    confirmations <- confirmations + 1L
    if (result$verdict == "ERRORS") {
      notes <- c(notes, line)
    }
  } else {
    disagreements <- c(disagreements, line)
  }
}

cat(sprintf("\nconfirmations: %d of %d\n", confirmations, length(checks)))
cat(sprintf(
  "\nnotes, bare R error on a cell unreachable for want of a formal (%d):\n",
  length(notes)
))
for (line in notes) {
  cat("  ", line, "\n")
}
cat(sprintf("\nDISAGREEMENTS (%d):\n", length(disagreements)))
for (line in disagreements) {
  cat("  ", line, "\n")
}
cat(sprintf("\nHARNESS FAILURES (%d):\n", length(harnessFailures)))
for (line in harnessFailures) {
  cat("  ", line, "\n")
}

quit(
  status = if (length(disagreements) + length(harnessFailures) > 0L) 1L else 0L
)
