#!/usr/bin/env Rscript

# Times two installed dbarts libraries against each other, cell by cell: a
# cell is one case the engine answers with its own code (a kind of predictor,
# a response, a leaf, test rows, prediction, single storage).
#
# Usage:
#   Rscript bench-cells.R compare <libA> <libB> [cells=a,b]
#     [rows=200,5000,100000] [trees=75] [chains=1] [rounds=5] [out=file.csv]
#       times every cell at every row count, one process a library and round,
#       and prints B/A with a 95 percent interval over the rounds; out= keeps
#       each process's line as it finishes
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

## Data. Each returns dbarts()'s arguments by name: 'formula' the predictors,
## 'data' the response.

friedman <- function(x) {
  10 *
    sin(pi * x[, 1L] * x[, 2L]) +
    20 * (x[, 3L] - 0.5)^2 +
    10 * x[, 4L] +
    5 * x[, 5L]
}

uniforms <- function(n) matrix(runif(n * n.predictors), n)

gaussianData <- function(n) {
  x <- uniforms(n)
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

drawClasses <- function(z) {
  scores <- cbind(0, z, -z) - log(-log(runif(3L * length(z))))
  factor(max.col(scores, "first"), levels = 1:3)
}

testData <- function(n) {
  c(gaussianData(n), list(test = uniforms(n)))
}

## Steps. Each takes a sampler, a cell's data and a row count, and returns the
## function the clock runs: 'count' sweeps, or 'count' predictions.

sweepStep <- function(sampler, n) function(count) sampler$run(count, 0L)

recordedStep <- function(sampler, n) function(count) sampler$run(0L, count)

predictStep <- function(sampler, n) {
  sampler$run(100L, n.kept.draws)
  x <- uniforms(n)
  function(count) {
    for (i in seq_len(count)) {
      sampler$predict(x)
    }
  }
}

## The cells. data builds the data; args and control join the calls to
## dbarts() and dbartsControl(); trees replaces trees=; step is the timed
## work, 'warmup' the steps of a warm-up at 5,000 rows or more, and draws how
## many draws a step holds.

cell <- function(
  data,
  args = list(),
  control = list(),
  trees = NULL,
  step = sweepStep,
  warmup = n.warmup,
  draws = 1L
) {
  as.list(environment())
}

varianceCell <- function(trees) {
  forest <- quote(varianceForest(n.trees = 40L))
  cell(varianceData, list(variance = forest), trees = trees)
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
  multinomial = cell(drawnData(drawClasses), list(family = "multinomial")),
  variance1 = varianceCell(1L),
  variance75 = varianceCell(75L),
  variance200 = varianceCell(200L),
  linear1 = cell(gaussianData, list(leaf.prior = quote(linear(1L)))),
  linear3 = cell(gaussianData, list(leaf.prior = quote(linear(1:3)))),
  test = cell(
    testData,
    control = list(keepTrainingFits = FALSE),
    step = recordedStep
  ),
  predict = cell(
    gaussianData,
    control = list(keepTrees = TRUE, n.samples = n.kept.draws),
    step = predictStep,
    warmup = 1L,
    draws = n.kept.draws
  ),
  single = cell(gaussianData, control = list(storage = "single"))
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
  arguments <- c(sapply(names(data), as.name), cell$args, own)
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
digestOf <- function(sampler, name, data) {
  values <- if (identical(name, "predict")) {
    sampler$predict(data$formula)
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
      printLine(lib = library.path, refused = text)
      NULL
    }
  )
  if (is.null(sampler)) {
    return(invisible())
  }

  # the warm-up's length depends on the row count alone, never on the clock:
  # both libraries must reach the timed blocks after the same sweeps
  step <- cell$step(sampler, n)
  warmup <- ceiling(cell$warmup * max(1, 5000 / n))
  step(warmup)
  warm <- timeSweeps(step, warmup, 1L)
  # every round has run as many sweeps here, so two rounds with equal digests
  # ran on the same data; later their block lengths would tell them apart
  warm.digest <- digestOf(sampler, name, data)
  if (is.null(count)) {
    count <- max(1, ceiling(block.seconds * warmup / warm))
  }
  elapsed <- timeSweeps(step, count, n.blocks)

  printLine(
    lib = library.path,
    sweeps = count,
    ms = sprintf("%.6g", 1000 * median(elapsed) / (count * cell$draws)),
    shortest = sprintf("%.3f", min(elapsed)),
    warm.digest = warm.digest,
    digest = digestOf(sampler, name, data),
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
    env = paste0("R_LIBS=", shQuote(library.path))
  ))
  status <- attr(output, "status")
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

# one round of one cell: both libraries' times, or the words of a refusal
timePair <- function(script, libraries, name, n, round, settings) {
  pair <- NULL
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
    if (!is.null(result$refused)) {
      return(paste0("refused by ", arm, ": ", result$refused))
    }
    line <- data.frame(
      cell = name,
      rows = n,
      round = round,
      arm = arm,
      sweeps = as.integer(result$sweeps),
      ms = as.numeric(result$ms),
      shortest = as.numeric(result$shortest),
      warm.digest = result$warm.digest,
      digest = result$digest,
      load = result$load
    )
    pair <- rbind(pair, line)
  }
  pair
}

describeLibrary <- function(library.path) {
  code <- paste(
    "info <- tryCatch(dbarts:::buildInfo(), error = function(e) NULL);",
    "cat(if (is.null(info)) 'mode=unknown' else",
    "paste0(names(info), '=', info))"
  )
  rscript(library.path, c("-e", code))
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
    cells = names(cells),
    rows = c(200L, 5000L, 100000L),
    trees = 75L,
    chains = 1L,
    rounds = 5L,
    out = NULL
  )
  for (argument in arguments) {
    name <- sub("=.*", "", argument)
    if (!grepl("=", argument) || !(name %in% names(settings))) {
      stop("'", argument, "' is not an argument of compare", call. = FALSE)
    }
    value <- sub("^[^=]*=", "", argument)
    if (name != "out") {
      value <- strsplit(value, ",")[[1L]]
      if (name != "cells") {
        value <- suppressWarnings(as.integer(as.numeric(value)))
        if (length(value) == 0L || anyNA(value) || any(value < 1L)) {
          stop("'", name, "' must be a whole number above 0", call. = FALSE)
        }
        if (name != "rows" && length(value) != 1L) {
          stop("'", name, "' takes one number", call. = FALSE)
        }
      }
    }
    settings[[name]] <- value
  }
  checkCells(settings$cells)
  settings
}

# x86 repeats its fastest time closely; arm64's fastest moves with the clock
timeOf <- function(ms) {
  if (R.version$arch == "x86_64") min(ms) else median(ms)
}

# one line of the report, from one cell's processes at one row count
summarizeCell <- function(times, base) {
  a <- times[times$arm == "A", ]
  b <- times[times$arm == "B", ]
  a <- a[order(a$round), ]
  b <- b[order(b$round), ]
  interval <- ratioInterval(a$ms, b$ms)
  differ <- sum(a$digest != b$digest)
  repeated <- anyDuplicated(a$warm.digest) || anyDuplicated(b$warm.digest)
  toNumeric <- function(ms, arm) {
    own <- base$ms[base$arm == arm]
    if (length(own) == 0L) "-" else sprintf("%.2f", timeOf(ms) / timeOf(own))
  }
  loads <- unlist(strsplit(times$load, "-"))
  data.frame(
    cell = a$cell[1L],
    rows = a$rows[1L],
    A.ms = sprintf("%.4g", timeOf(a$ms)),
    B.ms = sprintf("%.4g", timeOf(b$ms)),
    A.numeric = toNumeric(a$ms, "A"),
    B.numeric = toNumeric(b$ms, "B"),
    B.over.A = sprintf("%.3f", timeOf(b$ms) / timeOf(a$ms)),
    low = sprintf("%.3f", interval[1L]),
    high = sprintf("%.3f", interval[2L]),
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

report <- function(times, refusals) {
  at <- function(cell, n) times[times$cell == cell & times$rows == n, ]
  cases <- unique(times[c("cell", "rows")])
  cases <- cases[order(match(cases$cell, names(cells)), cases$rows), ]
  lines <- lapply(seq_len(nrow(cases)), function(i) {
    n <- cases$rows[i]
    summarizeCell(at(cases$cell[i], n), at("numeric", n))
  })
  if (length(lines) > 0L) {
    options(width = 1000L)
    print(do.call(rbind, lines), row.names = FALSE, right = FALSE)
  }
  for (refusal in refusals) {
    cat(refusal, "\n", sep = "")
  }
}

compareLibraries <- function(script, libraries, settings) {
  build <- vapply(libraries, describeLibrary, "")
  for (arm in names(libraries)) {
    cat(arm, ": ", libraries[[arm]], "  ", build[[arm]], "\n", sep = "")
  }
  modes <- sub(".*mode=([^ ]*).*", "\\1", build)
  if (modes[[1L]] != modes[[2L]]) {
    cat("WARNING: the two libraries were built in different modes\n")
  }
  machine <- Sys.info()[c("nodename", "sysname", "release", "machine")]
  cat(R.version.string, " on ", paste(machine, collapse = " "), "\n", sep = "")
  for (name in setdiff(names(settings), "out")) {
    cat(name, "=", paste(settings[[name]], collapse = ","), " ", sep = "")
  }
  cat("\n\n")

  times <- NULL
  refusals <- character()
  start <- seconds()
  for (round in seq_len(settings$rounds)) {
    # the library that goes first changes each round
    arms <- if (round %% 2L == 1L) c("A", "B") else c("B", "A")
    for (n in settings$rows) {
      for (name in settings$cells) {
        case <- paste(name, n)
        if (case %in% names(refusals)) {
          next
        }
        pair <- timePair(script, libraries[arms], name, n, round, settings)
        if (is.character(pair)) {
          refusals[case] <- paste(case, pair)
          next
        }
        times <- rbind(times, pair)
        if (!is.null(settings$out)) {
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
  report(times, refusals)
}

main <- function(arguments) {
  mode <- if (length(arguments) > 0L) arguments[[1L]] else ""
  if (mode == "compare" && length(arguments) >= 3L) {
    libraries <- c(A = arguments[[2L]], B = arguments[[3L]])
    lapply(libraries, checkLibrary)
    script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
    settings <- readSettings(arguments[-(1:3)])
    compareLibraries(normalizePath(script), libraries, settings)
  } else if (mode == "run" && length(arguments) %in% 6:7) {
    checkCells(arguments[[2L]])
    counts <- as.integer(as.numeric(arguments[-(1:2)]))
    do.call(runCell, c(list(arguments[[2L]]), as.list(counts)))
  } else {
    stop(
      "usage: bench-cells.R compare <libA> <libB> [cells=] [rows=] [trees=] ",
      "[chains=] [rounds=] [out=], or bench-cells.R run <cell> <rows> ",
      "<trees> <chains> <round> [sweeps]",
      call. = FALSE
    )
  }
}

if (sys.nframe() == 0L) {
  main(commandArgs(trailingOnly = TRUE))
}
