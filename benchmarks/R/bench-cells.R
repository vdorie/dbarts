#!/usr/bin/env Rscript

# Times two installed dbarts libraries against each other, cell by cell: a
# cell is one case the engine answers with its own code (a kind of predictor,
# a response, a leaf, test rows, prediction, single storage).
#
# Usage:
#   Rscript bench-cells.R compare <libA> <libB> [cells=a,b]
#     [rows=200,5000,100000] [trees=75] [chains=1] [rounds=] [bar=1.02]
#     [out=file.csv]
#       times every cell at every row count, one process a library and round,
#       prints B/A with a 95 percent interval over the rounds, and judges the
#       interval against the bar; exits 0 only when every line passes. out=
#       keeps each process's line as it finishes
#   Rscript bench-cells.R run <cell> <rows> <trees> <chains> <round> [sweeps]
#       is one such process, on the library R_LIBS names; without sweeps it
#       sizes its own blocks
#
# The two libraries are absolute paths. One thread a chain. How to read the
# output: benchmarks/README.md.

n.blocks <- 3L
n.warmup <- 30L
# what the first library's block is sized to; the second runs as many sweeps,
# so a library 40 percent faster times blocks of about 0.3 s
block.seconds <- 0.5
n.predictors <- 10L
n.kept.draws <- 20L
# x86 repeats its fastest time closely; arm64's fastest moves with the clock,
# so there the median is read, over more rounds
on.x86 <- R.version$arch == "x86_64"
usual.rounds <- if (on.x86) 5L else 9L
# seconds one process may take before the run stops
time.limit <- 1800

## Data. Each returns dbarts()'s arguments by name, 'formula' the predictors
## and 'data' the response, and whatever else the cell's calls or step name.

friedman <- function(x) {
  10 *
    sin(pi * x[, 1L] * x[, 2L]) +
    20 * (x[, 3L] - 0.5)^2 +
    10 * x[, 4L] +
    5 * x[, 5L]
}

uniforms <- function(n, p = n.predictors) matrix(runif(n * p), n)

gaussianData <- function(n, p = n.predictors) {
  x <- uniforms(n, p)
  list(formula = x, data = friedman(x) + rnorm(n))
}

missingData <- function(n) {
  data <- gaussianData(n)
  data$formula[runif(n * n.predictors) < 0.05] <- NA
  data
}

# every level is present, and its place on the surface is shuffled, so a rule
# has to choose a set of levels rather than a cut
factorData <- function(n.levels) {
  function(n) {
    codes <- replicate(n.predictors, sample(rep_len(seq_len(n.levels), n)))
    x <- apply(codes, 2L, function(code) {
      ((sample(n.levels) - 0.5) / n.levels)[code]
    })
    frame <- as.data.frame(codes)
    frame[] <- lapply(frame, factor, levels = seq_len(n.levels))
    list(formula = frame, data = friedman(x) + rnorm(n))
  }
}

sparseData <- function(n) {
  x <- uniforms(n)
  x[runif(n * n.predictors) >= 0.05] <- 0
  list(
    formula = Matrix::Matrix(x, sparse = TRUE),
    data = friedman(x) + rnorm(n)
  )
}

weightedData <- function(n) {
  c(gaussianData(n), list(weights = runif(n, 0.5, 2)))
}

# the noise's spread moves with two predictors the mean does not read
varianceData <- function(n) {
  x <- uniforms(n)
  spread <- exp(1.5 * (x[, 6L] - 0.5) + x[, 7L] - 0.5)
  list(formula = x, data = friedman(x) + spread * rnorm(n))
}

# a response drawn from the surface, centered and scaled to about unit spread
drawnData <- function(draw) {
  function(n) {
    x <- uniforms(n)
    list(formula = x, data = draw((friedman(x) - 14) / 5))
  }
}

drawOrdinal <- function(z) {
  cut(z + rlogis(length(z)), c(-Inf, -2, -0.5, 0.5, 2, Inf), ordered = TRUE)
}

# means from about 0.7 to 7 and a shape of 3, so that nearly every row draws
# its latent as a sum of a few units
drawCounts <- function(z) {
  rnbinom(length(z), size = 3, mu = exp(0.8 + 0.4 * z))
}

drawClasses <- function(n.classes = 3L) {
  slopes <- c(0, 1, -1, 0.5, -0.5, 1.5, -1.5, 0.75, -0.75, 0.25)[seq_len(
    n.classes
  )]
  function(z) {
    noise <- -log(-log(runif(n.classes * length(z))))
    scores <- outer(z, slopes) + noise
    factor(max.col(scores, "first"), levels = seq_len(n.classes))
  }
}

# 50 trials a row, one class of the three with about a chance in 400 each: its
# latents are drawn far from log-odds 0
drawTrials <- function(z) {
  rare <- rbinom(length(z), 50L, plogis(-6 + 0.5 * z))
  first <- rbinom(length(z), 50L - rare, plogis(z))
  cbind(first, second = 50L - rare - first, rare)
}

# as many rows again, of the same kind, under the name 'as'
withMoreRows <- function(make, as) {
  function(n) {
    data <- make(2L * n)
    more <- data$formula[-seq_len(n), , drop = FALSE]
    data$formula <- data$formula[seq_len(n), , drop = FALSE]
    data$data <- data$data[seq_len(n)]
    data[[as]] <- more
    data
  }
}

# a second forest's amount moves with a treatment
treatedData <- function(n) {
  data <- gaussianData(n)
  data$treated <- rbinom(n, 1L, 0.5)
  data$data <- data$data + data$treated * (1 + 2 * data$formula[, 2L])
  data
}

## Steps. Each takes a sampler and its cell's data, and returns the function
## the clock runs: 'count' sweeps, predictions or changes of a predictor.

sweepStep <- function(sampler, data) function(count) sampler$run(count, 0L)

recordedStep <- function(sampler, data) function(count) sampler$run(0L, count)

predictStep <- function(sampler, data) {
  sampler$run(100L, n.kept.draws)
  function(count) {
    for (i in seq_len(count)) {
      sampler$predict(data$new)
    }
  }
}

# 'change' makes the new values of the first predictor, and 'accepted' says
# what becomes of them: a call that answered otherwise would time other work.
# The trees have grown first, since a tree of one leaf has no row to send
setPredictorStep <- function(change, accepted) {
  function(sampler, data) {
    sampler$run(100L, 0L)
    column <- change(data$formula[, 1L])
    function(count) {
      for (i in seq_len(count)) {
        taken <- sampler$setPredictor(column, column = 1L, forceUpdate = FALSE)
        stopifnot(taken == accepted)
      }
    }
  }
}

# the same values again: every tree's fits are rebuilt
sameValuesStep <- setPredictorStep(identity, accepted = TRUE)

# one value in every row, which leaves a leaf without rows: what was rebuilt is
# put back
oneValueStep <- setPredictorStep(
  function(column) rep(column[1L], length(column)),
  accepted = FALSE
)

## The cells. data builds the data; args and control join the calls to
## dbarts() and dbartsControl(); trees replaces trees=; step is the timed
## work, 'warmup' the steps of a warm-up at 5,000 rows or more, and draws how
## many sweeps or draws a step holds. A cell with default = FALSE is timed only
## when cells= names it.

cell <- function(
  data,
  args = list(),
  control = list(),
  trees = NULL,
  step = sweepStep,
  warmup = n.warmup,
  draws = 1L,
  default = TRUE
) {
  as.list(environment())
}

varianceCell <- function(trees) {
  forest <- quote(varianceForest(n.trees = 40L))
  cell(varianceData, list(variance = forest), trees = trees)
}

testCell <- function(make, control = list(), ...) {
  control$keepTrainingFits <- FALSE
  cell(
    withMoreRows(make, "test"),
    control = control,
    step = recordedStep,
    ...
  )
}

predictCell <- function(make, ...) {
  cell(
    withMoreRows(make, "new"),
    control = list(keepTrees = TRUE, n.samples = n.kept.draws),
    step = predictStep,
    warmup = 1L,
    draws = n.kept.draws,
    ...
  )
}

cells <- list(
  numeric = cell(gaussianData),
  missing5 = cell(missingData),
  factor10 = cell(factorData(10L)),
  factor80 = cell(factorData(80L)),
  sparse5 = cell(sparseData),
  weighted = cell(weightedData),
  probit = cell(
    drawnData(function(z) rbinom(length(z), 1L, pnorm(z))),
    list(family = "probit")
  ),
  logistic = cell(
    drawnData(function(z) rbinom(length(z), 1L, plogis(z))),
    list(family = "logistic")
  ),
  ordinal = cell(drawnData(drawOrdinal), list(family = "ordinal")),
  nbinom = cell(drawnData(drawCounts), list(family = "nbinom")),
  multinomial = cell(drawnData(drawClasses()), list(family = "multinomial")),
  variance1 = varianceCell(1L),
  variance75 = varianceCell(75L),
  variance200 = varianceCell(200L),
  linear1 = cell(gaussianData, list(leaf.prior = quote(linear(1L)))),
  linear3 = cell(gaussianData, list(leaf.prior = quote(linear(1:3)))),
  test = testCell(gaussianData),
  predict = predictCell(gaussianData),
  single = cell(gaussianData, control = list(storage = "single")),

  weightedSingle = cell(
    weightedData,
    control = list(storage = "single"),
    default = FALSE
  ),
  monotone = cell(
    gaussianData,
    list(monotone = rep(c(0L, 1L, 0L), c(3L, 2L, 5L))),
    default = FALSE
  ),
  testFactor10 = testCell(factorData(10L), default = FALSE),
  testThin10 = testCell(
    gaussianData,
    control = list(n.thin = 10L),
    warmup = 3L,
    draws = 10L,
    default = FALSE
  ),
  predictFactor10 = predictCell(factorData(10L), default = FALSE),
  multinomial5 = cell(
    drawnData(drawClasses(5L)),
    list(family = "multinomial"),
    default = FALSE
  ),
  multinomial10 = cell(
    drawnData(drawClasses(10L)),
    list(family = "multinomial"),
    default = FALSE
  ),
  multinomialTrials = cell(
    drawnData(drawTrials),
    list(family = "multinomial"),
    default = FALSE
  ),
  deep = cell(
    gaussianData,
    list(power = 0.5, base = 0.99),
    trees = 5L,
    default = FALSE
  ),
  numeric100 = cell(function(n) gaussianData(n, 100L), default = FALSE),
  setPredictor = cell(gaussianData, step = sameValuesStep, default = FALSE),
  setPredictorRefused = cell(
    gaussianData,
    step = oneValueStep,
    default = FALSE
  ),
  setPredictorLinear1 = cell(
    gaussianData,
    list(leaf.prior = quote(linear(1L))),
    step = sameValuesStep,
    default = FALSE
  ),
  forests = cell(
    treatedData,
    list(forests = quote(list(forest(), forest(basis = treated)))),
    default = FALSE
  )
)

## One process: one cell, one library, one round.

# dbarts 0.9-34 has other names for the tree count and the noise estimate, and
# reads its seed from R's generator
createSampler <- function(cell, data, n.trees, n.chains, seed) {
  common <- list(
    verbose = FALSE,
    n.chains = n.chains,
    n.threads = n.chains,
    updateState = FALSE
  )
  if ("sigest" %in% names(formals(dbarts::dbarts))) {
    own <- list(n.trees = n.trees, seed = seed)
    if (!("family" %in% names(cell$args))) {
      own$sigest <- 1
    }
  } else {
    common$n.trees <- n.trees
    own <- if ("family" %in% names(cell$args)) list() else list(sigma = 1)
  }
  data$control <- eval(as.call(c(
    quote(dbarts::dbartsControl),
    common,
    cell$control
  )))
  # the data go in by name, so that no message or stored call spells them out
  given <- intersect(names(data), c("formula", "data", "test", "weights"))
  arguments <- c(
    sapply(given, as.name),
    list(control = quote(control)),
    cell$args,
    own
  )
  set.seed(seed)
  eval(
    as.call(c(quote(dbarts::dbarts), arguments)),
    list2env(data, parent = globalenv())
  )
}

seconds <- function() as.numeric(Sys.time())

# everything the clock covers: nothing else runs between its two readings
timeSweeps <- function(step, count, blocks) {
  vapply(
    seq_len(blocks),
    function(block) {
      start <- seconds()
      step(count)
      seconds() - start
    },
    0
  )
}

# of one more draw's fitted values and sigma, or of the kept draws' predictions
digestOf <- function(sampler, data) {
  values <- if (!is.null(data$new)) {
    sampler$predict(data$new)
  } else {
    sampler$run(0L, 1L)[c("train", "test", "variance", "sigma")]
  }
  file <- tempfile()
  on.exit(unlink(file))
  writeBin(as.double(unlist(values)), file)
  unname(tools::md5sum(file))
}

loadAverage <- function() {
  sub(".*averages?: *([0-9.]+).*", "\\1", system("uptime", intern = TRUE))
}

printLine <- function(...) {
  fields <- list(...)
  cat("bench-cells", paste0(names(fields), "=", fields), sep = "\t")
  cat("\n")
}

runCell <- function(name, n, n.trees, n.chains, round, count = NULL) {
  suppressPackageStartupMessages(library(dbarts))
  cell <- cells[[name]]
  library.path <- dirname(find.package("dbarts"))
  start.load <- loadAverage()

  # the round alone sets both seeds, so two libraries meet the same problem
  # and two rounds never do
  set.seed(1000L + round)
  data <- cell$data(n)
  trees <- if (is.null(cell$trees)) n.trees else cell$trees
  sampler <- tryCatch(
    createSampler(cell, data, trees, n.chains, 2000L + round),
    error = function(e) {
      text <- gsub("[[:space:]]+", " ", conditionMessage(e))
      printLine(lib = library.path, error = text)
      NULL
    }
  )
  if (is.null(sampler)) {
    return(invisible())
  }

  # the warm-up's length depends on the row count alone, never on the clock:
  # both libraries must reach the timed blocks after the same sweeps
  step <- cell$step(sampler, data)
  warmup <- ceiling(cell$warmup * max(1, 5000 / n))
  step(warmup)
  warm <- timeSweeps(step, warmup, 1L)
  # every round has run as many sweeps here, so two rounds with equal digests
  # ran on the same data; later their block lengths would tell them apart
  warm.digest <- digestOf(sampler, data)
  if (is.null(count)) {
    count <- max(1, ceiling(block.seconds * warmup / warm))
  }
  elapsed <- timeSweeps(step, count, n.blocks)

  printLine(
    lib = library.path,
    sweeps = count,
    ms = sprintf("%.6g", 1000 * median(elapsed) / (count * cell$draws)),
    warm.digest = warm.digest,
    digest = digestOf(sampler, data),
    load = paste0(start.load, "-", loadAverage())
  )
}

## The comparison.

# A 95 percent t interval on the mean of the rounds' log(B/A), exponentiated:
# a round's two times share its data and seeds, so they are read as a pair
ratioInterval <- function(a, b) {
  log.ratio <- log(b / a)
  n <- length(log.ratio)
  if (n < 3L) {
    return(c(NA_real_, NA_real_))
  }
  half.width <- qt(0.975, n - 1L) * sd(log.ratio) / sqrt(n)
  exp(mean(log.ratio) + c(-1, 1) * half.width)
}

rscript <- function(library.path, arguments) {
  errors <- tempfile()
  on.exit(unlink(errors))
  output <- suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"),
    shQuote(arguments),
    stdout = TRUE,
    stderr = errors,
    env = paste0("R_LIBS=", shQuote(library.path)),
    timeout = time.limit
  ))
  status <- attr(output, "status")
  if (identical(as.integer(status), 124L)) {
    stop(
      paste(arguments[-1L], collapse = " "),
      " took longer than ",
      time.limit,
      " seconds with the library ",
      library.path,
      call. = FALSE
    )
  }
  if (!is.null(status) && status != 0L) {
    stop(
      paste(arguments[-1L], collapse = " "),
      " failed with the library ",
      library.path,
      ":\n",
      paste(c(output, readLines(errors)), collapse = "\n"),
      call. = FALSE
    )
  }
  output
}

runProcess <- function(script, library.path, arguments) {
  output <- rscript(library.path, c(script, "run", arguments))
  line <- grep("^bench-cells\t", output, value = TRUE)
  if (length(line) != 1L) {
    stop("no result from: ", paste(arguments, collapse = " "), call. = FALSE)
  }
  fields <- strsplit(line, "\t")[[1L]][-1L]
  result <- as.list(sub("^[^=]*=", "", fields))
  names(result) <- sub("=.*", "", fields)
  if (normalizePath(result$lib) != normalizePath(library.path)) {
    stop("dbarts was loaded from ", result$lib, ", not ", library.path)
  }
  result
}

# One round of one cell: both libraries' times, or, where a library did not
# create the sampler, the words of that. A refusal is A's, in round 1; what A
# creates and B does not, or what fails later, is an error in the library.
timePair <- function(script, libraries, name, n, round, settings) {
  pair <- NULL
  errors <- character()
  for (arm in names(libraries)) {
    # the block the first library sized is the second's too
    arguments <- c(
      name,
      n,
      settings$trees,
      settings$chains,
      round,
      pair$sweeps[1L]
    )
    result <- runProcess(script, libraries[[arm]], arguments)
    if (!is.null(result$error)) {
      errors[[arm]] <- result$error
      next
    }
    line <- data.frame(
      cell = name,
      rows = n,
      round = round,
      arm = arm,
      sweeps = as.integer(result$sweeps),
      ms = as.numeric(result$ms),
      warm.digest = result$warm.digest,
      digest = result$digest,
      load = result$load
    )
    pair <- rbind(pair, line)
  }
  if (length(errors) == 0L) {
    return(pair)
  }
  who <- paste(sort(names(errors)), collapse = " and ")
  what <- if (round == 1L && "A" %in% names(errors)) {
    paste("refused by", who)
  } else {
    paste0("ERROR creating the sampler in round ", round, " with ", who)
  }
  words <- unique(errors[order(names(errors))])
  paste0(what, ": ", paste(words, collapse = "; "))
}

describeLibrary <- function(library.path) {
  code <- paste(
    "info <- tryCatch(dbarts:::buildInfo(), error = function(e) NULL);",
    "info <- vapply(info, paste, '', collapse = '+');",
    "cat(if (length(info) == 0L) 'mode=unknown' else",
    "paste0(names(info), '=', info))"
  )
  rscript(library.path, c("-e", code))
}

# the installed package's compiled code, "none" where it has none
digestOfCode <- function(library.path) {
  files <- list.files(
    file.path(library.path, "dbarts", "libs"),
    "^dbarts[.](so|dll)$",
    recursive = TRUE,
    full.names = TRUE
  )
  if (length(files) == 0L) "none" else unname(tools::md5sum(files[1L]))
}

checkLibrary <- function(library.path) {
  if (!grepl("^(/|[A-Za-z]:)", library.path)) {
    stop("'", library.path, "' must be an absolute path", call. = FALSE)
  }
  if (!dir.exists(file.path(library.path, "dbarts"))) {
    stop("dbarts is not installed in '", library.path, "'", call. = FALSE)
  }
}

checkCells <- function(wanted) {
  unknown <- setdiff(wanted, names(cells))
  if (length(unknown) > 0L) {
    stop(
      "no cell is called ",
      paste0("'", unknown, "'", collapse = ", "),
      "; the cells are ",
      toString(names(cells)),
      call. = FALSE
    )
  }
}

readSettings <- function(arguments) {
  settings <- list(
    cells = names(Filter(function(cell) cell$default, cells)),
    rows = c(200L, 5000L, 100000L),
    trees = 75L,
    chains = 1L,
    rounds = usual.rounds,
    bar = 1.02,
    out = NULL
  )
  for (argument in arguments) {
    name <- sub("=.*", "", argument)
    if (!grepl("=", argument) || !(name %in% names(settings))) {
      stop("'", argument, "' is not an argument of compare", call. = FALSE)
    }
    value <- sub("^[^=]*=", "", argument)
    if (name != "out") {
      value <- unique(strsplit(value, ",")[[1L]])
      if (length(value) == 0L) {
        stop("'", name, "' is empty", call. = FALSE)
      }
      if (!(name %in% c("cells", "rows")) && length(value) != 1L) {
        stop("'", name, "' takes one number", call. = FALSE)
      }
    }
    if (!(name %in% c("cells", "out"))) {
      value <- suppressWarnings(as.numeric(value))
      whole <- name != "bar"
      if (anyNA(value) || any(value <= 0 | (whole & value %% 1 != 0))) {
        stop(
          "'",
          name,
          "' must be a ",
          if (whole) "whole ",
          "number above 0",
          call. = FALSE
        )
      }
      if (whole) {
        value <- as.integer(value)
      }
    }
    settings[[name]] <- value
  }
  checkCells(settings$cells)
  settings
}

timeOf <- function(ms) if (on.x86) min(ms) else median(ms)

# An interval below the bar passes and one at or above it fails. One that
# straddles is run once more, at twice the rounds, and that run decides: where
# it straddles too, the line is left unsettled.
judge <- function(interval, rounds, bar) {
  if (!anyNA(interval) && interval[2L] < bar) {
    "pass"
  } else if (!anyNA(interval) && interval[1L] >= bar) {
    "fail"
  } else if (rounds >= 2L * usual.rounds) {
    "unsettled"
  } else {
    "rerun"
  }
}

# one line of the report, from one cell's processes at one row count
summarizeCell <- function(name, n, times, base, bar) {
  if (length(times) == 0L || nrow(times) == 0L) {
    return(data.frame(
      cell = name,
      rows = n,
      verdict = "not timed",
      A.ms = "-",
      B.ms = "-",
      A.numeric = "-",
      B.numeric = "-",
      B.over.A = "-",
      low = "-",
      high = "-",
      rounds = 0L,
      digests = "-",
      load = "-",
      by.round = "-"
    ))
  }
  a <- times[times$arm == "A", ]
  b <- times[times$arm == "B", ]
  a <- a[order(a$round), ]
  b <- b[order(b$round), ]
  interval <- ratioInterval(a$ms, b$ms)
  differ <- sum(a$digest != b$digest)
  repeated <- anyDuplicated(a$warm.digest) > 0L ||
    anyDuplicated(b$warm.digest) > 0L
  toNumeric <- function(ms, arm) {
    own <- base$ms[base$arm == arm]
    if (length(own) == 0L) "-" else sprintf("%.2f", timeOf(ms) / timeOf(own))
  }
  loads <- unlist(strsplit(times$load, "-"))
  data.frame(
    cell = name,
    rows = n,
    # rounds on the same data are no evidence, whatever the interval
    verdict = if (repeated) "fail" else judge(interval, nrow(a), bar),
    A.ms = sprintf("%.4g", timeOf(a$ms)),
    B.ms = sprintf("%.4g", timeOf(b$ms)),
    A.numeric = toNumeric(a$ms, "A"),
    B.numeric = toNumeric(b$ms, "B"),
    B.over.A = sprintf("%.3f", timeOf(b$ms) / timeOf(a$ms)),
    low = sprintf("%.3f", interval[1L]),
    high = sprintf("%.3f", interval[2L]),
    rounds = nrow(a),
    digests = if (repeated) {
      "ROUNDS REPEAT"
    } else if (differ > 0L) {
      paste("differ in", differ)
    } else {
      "agree"
    },
    load = paste0(loads[1L], "-", loads[length(loads)]),
    by.round = paste(sprintf("%.3f", b$ms / a$ms), collapse = " ")
  )
}

# prints the report and returns whether every line passes; 'given' is
# compare's arguments as they were written
report <- function(times, untimed, settings, given) {
  at <- function(name, n) times[times$cell == name & times$rows == n, ]
  cases <- expand.grid(rows = sort(settings$rows), cell = settings$cells)
  lines <- lapply(seq_len(nrow(cases)), function(i) {
    name <- as.character(cases$cell[i])
    n <- cases$rows[i]
    summarizeCell(name, n, at(name, n), at("numeric", n), settings$bar)
  })
  lines <- do.call(rbind, lines)
  options(width = 1000L)
  print(lines, row.names = FALSE, right = FALSE)
  for (case in names(untimed)) {
    cat(case, " ", untimed[[case]], "\n", sep = "")
  }
  counts <- table(lines$verdict)
  cat("\n", paste(counts, names(counts), collapse = ", "), "\n", sep = "")
  # what is not replaced here is handed on as written, so that a new argument
  # reaches the rerun too; out= is left out, as it would overwrite this run's
  kept <- grep("^(cells|rows|rounds|out)=", given, value = TRUE, invert = TRUE)
  again <- lines[lines$verdict == "rerun", ]
  for (n in unique(again$rows)) {
    cat(
      "run once more: cells=",
      paste(again$cell[again$rows == n], collapse = ","),
      " rows=",
      n,
      " rounds=",
      2L * usual.rounds,
      paste0(" ", kept, recycle0 = TRUE),
      "\n",
      sep = ""
    )
  }
  all(lines$verdict == "pass")
}

# what each library is, and a warning where the pair cannot be the one meant
describePair <- function(libraries) {
  build <- vapply(libraries, describeLibrary, "")
  code <- vapply(libraries, digestOfCode, "")
  for (arm in names(libraries)) {
    cat(arm, ": ", libraries[[arm]], "  ", build[[arm]], sep = "")
    cat("  code=", code[[arm]], "\n", sep = "")
  }
  if (build[["A"]] != build[["B"]]) {
    cat("WARNING: the two libraries were not built the same way\n")
  }
  if (code[["A"]] == code[["B"]] && code[["A"]] != "none") {
    cat("WARNING: A and B hold the same compiled code\n")
  }
  code
}

compareLibraries <- function(script, libraries, given) {
  settings <- readSettings(given)
  code <- describePair(libraries)
  machine <- Sys.info()[c("nodename", "sysname", "release", "machine")]
  cat(R.version.string, " on ", paste(machine, collapse = " "), "\n", sep = "")
  for (name in setdiff(names(settings), "out")) {
    cat(name, "=", paste(settings[[name]], collapse = ","), " ", sep = "")
  }
  cat("\n\n")

  times <- NULL
  untimed <- character()
  start <- seconds()
  for (round in seq_len(settings$rounds)) {
    # the library that goes first changes each round
    arms <- if (round %% 2L == 1L) c("A", "B") else c("B", "A")
    for (n in settings$rows) {
      for (name in settings$cells) {
        case <- paste(name, n)
        if (case %in% names(untimed)) {
          next
        }
        pair <- timePair(script, libraries[arms], name, n, round, settings)
        if (is.character(pair)) {
          # the rounds a case did time are no result once it fails
          untimed[[case]] <- pair
          times <- times[times$cell != name | times$rows != n, ]
        } else {
          pair$library <- libraries[pair$arm]
          pair$code <- code[pair$arm]
          times <- rbind(times, pair)
        }
        if (!is.null(settings$out) && !is.null(times)) {
          write.csv(times, settings$out, row.names = FALSE)
        }
      }
    }
    if (round == 1L) {
      spent <- seconds() - start
      message(
        sprintf("round 1 took %.1f minutes; ", spent / 60),
        "the last round should end at ",
        format(Sys.time() + spent * (settings$rounds - 1L), "%H:%M")
      )
    }
  }
  report(times, untimed, settings, given)
}

main <- function(arguments) {
  mode <- if (length(arguments) > 0L) arguments[[1L]] else ""
  if (mode == "compare" && length(arguments) >= 3L) {
    libraries <- c(A = arguments[[2L]], B = arguments[[3L]])
    lapply(libraries, checkLibrary)
    script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
    given <- arguments[-(1:3)]
    if (!compareLibraries(normalizePath(script), libraries, given)) {
      quit(status = 1L)
    }
  } else if (mode == "run" && length(arguments) %in% 6:7) {
    checkCells(arguments[[2L]])
    counts <- as.integer(as.numeric(arguments[-(1:2)]))
    do.call(runCell, c(list(arguments[[2L]]), as.list(counts)))
  } else {
    stop(
      "usage: bench-cells.R compare <libA> <libB> [cells=] [rows=] [trees=] ",
      "[chains=] [rounds=] [bar=] [out=], or bench-cells.R run <cell> <rows> ",
      "<trees> <chains> <round> [sweeps]",
      call. = FALSE
    )
  }
}

if (sys.nframe() == 0L) {
  main(commandArgs(trailingOnly = TRUE))
}
