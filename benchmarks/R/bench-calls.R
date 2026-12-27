#!/usr/bin/env Rscript

# Times each call a user's own sampling loop makes on a sampler, and whole
# steps of such loops, in two or more installed dbarts libraries. dbarts
# 0.9-34 may be one of them; a call it does not have is left out for it.
#
# Usage:
#   Rscript bench-calls.R compare <lib> <lib>... [rows=200,2000,100000]
#     ["calls=name;name"] [rounds=15] [out=file.csv]
#       one process a library, row count and round, the libraries taking
#       turns; prints the median microseconds a call in each library and, for
#       each library after the first, the median over the rounds of its time
#       over the first's. calls= takes names from the printed table
#   Rscript bench-calls.R run <rows> ["name;name"]
#       is one such process, on the library R_LIBS names
#
# The libraries are absolute paths. How to read the output:
# benchmarks/README.md.

n.blocks <- 5L
block.seconds <- 0.03
n.predictors <- 10L
usual.rounds <- 15L

## The data and samplers. One chain and one thread; the calls are timed on one
## tree, where next to nothing of the time is the sweep's, the steps on the
## usual 75.

is.release.0.9 <- function() utils::packageVersion("dbarts") < "1.0"

makeData <- function(n) {
  set.seed(20261226L)
  x <- matrix(runif(n * n.predictors), n)
  mean <- 10 *
    sin(pi * x[, 1L] * x[, 2L]) +
    20 * (x[, 3L] - 0.5)^2 +
    10 * x[, 4L] +
    5 * x[, 5L]
  list(
    x = x,
    y = mean + rnorm(n),
    binary = rbinom(n, 1L, pnorm((mean - 14.4) / 5)),
    weights = runif(n, 0.5, 1.5),
    offset = 0.01 * rnorm(n)
  )
}

makeSampler <- function(x, y, n.trees, ..., control = list()) {
  control <- c(control, list(n.chains = 1L, n.threads = 1L))
  if (is.null(control$updateState)) {
    control$updateState <- FALSE
  }
  given <- list(x, y, ...)
  if (is.release.0.9()) {
    control$n.trees <- n.trees
  } else {
    given$n.trees <- n.trees
  }
  given$control <- do.call(dbarts::dbartsControl, control)
  sampler <- do.call(dbarts::dbarts, given)
  sampler$run(50L, 1L)
  sampler
}

# A function giving the two values in turn, so that no call is handed what the
# sampler already holds.
inTurn <- function(a, b) {
  first <- FALSE
  function() {
    first <<- !first
    if (first) a else b
  }
}

## The cells: each a function of the data that returns the call to time.

cells <- list(
  "getPointer" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    function() s$getPointer()
  },
  "run(0, 1)" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    function() s$run(0L, 1L)
  },
  "run(0, 1), 10 test rows" = function(d) {
    s <- makeSampler(d$x, d$y, 1L, d$x[1:10, ])
    function() s$run(0L, 1L)
  },
  "setResponse" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    y <- inTurn(d$y, rev(d$y))
    function() s$setResponse(y())
  },
  "setOffset" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    offset <- inTurn(d$offset, rev(d$offset))
    function() s$setOffset(offset())
  },
  "setWeights" = function(d) {
    s <- makeSampler(d$x, d$y, 1L, weights = d$weights)
    weights <- inTurn(d$weights, rev(d$weights))
    function() s$setWeights(weights())
  },
  "setSigma" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    sigma <- inTurn(1, 1.1)
    function() s$setSigma(sigma())
  },
  "setPredictor, a column" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    # the last predictor is noise, moved within its cut points
    column <- d$x[, n.predictors]
    x <- inTurn(column, 0.999 * column)
    function() s$setPredictor(x(), n.predictors)
  },
  "setPredictor, the matrix" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    x <- inTurn(d$x, 0.999 * d$x)
    function() s$setPredictor(x())
  },
  "setPredictor, a data frame's column" = function(d) {
    s <- makeSampler(y ~ ., data.frame(d$x, y = d$y), 1L)
    column <- d$x[, n.predictors]
    x <- inTurn(column, 0.999 * column)
    function() s$setPredictor(x(), n.predictors)
  },
  "setTestPredictor, 10 rows" = function(d) {
    s <- makeSampler(d$x, d$y, 1L, d$x[1:10, ])
    x <- inTurn(d$x[1:10, ], d$x[11:20, ])
    function() s$setTestPredictor(x())
  },
  "setTestPredictor, a column" = function(d) {
    s <- makeSampler(d$x, d$y, 1L, d$x[1:10, ])
    x <- inTurn(d$x[1:10, 1L], d$x[11:20, 1L])
    function() s$setTestPredictor(x(), 1L)
  },
  "setTestOffset, 10 rows" = function(d) {
    s <- makeSampler(d$x, d$y, 1L, d$x[1:10, ])
    offset <- inTurn(d$offset[1:10], d$offset[11:20])
    function() s$setTestOffset(offset())
  },
  "setTestPredictorAndOffset" = function(d) {
    s <- makeSampler(d$x, d$y, 1L, d$x[1:10, ])
    x <- inTurn(d$x[1:10, ], d$x[11:20, ])
    offset <- d$offset[1:10]
    function() s$setTestPredictorAndOffset(x(), offset)
  },
  "predict, 1 row" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    x <- d$x[1L, , drop = FALSE]
    function() s$predict(x)
  },
  "predict, 1 row of a data frame" = function(d) {
    frame <- data.frame(d$x, y = d$y)
    s <- makeSampler(y ~ ., frame, 1L)
    x <- frame[1L, ]
    function() s$predict(x)
  },
  "setControl" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    a <- b <- s$control
    b@n.burn <- a@n.burn + 1L
    control <- inTurn(a, b)
    function() s$setControl(control())
  },
  "setModel" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    a <- b <- s$model
    b@tree.prior@power <- a@tree.prior@power + 0.1
    model <- inTurn(a, b)
    function() s$setModel(model())
  },
  "storeState" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    function() s$storeState()
  },
  "storeState, 1,000 draws" = function(d) {
    s <- makeSampler(
      d$x,
      d$y,
      1L,
      control = list(keepTrees = TRUE, n.samples = 1000L)
    )
    s$run(0L, 1000L)
    function() s$storeState()
  },
  "setState" = function(d) {
    s <- makeSampler(d$x, d$y, 1L)
    s$storeState()
    state <- s$state
    function() s$setState(state)
  },
  "setState, forced" = function(d) {
    if (is.release.0.9()) {
      return(NULL)
    }
    s <- makeSampler(d$x, d$y, 1L)
    s$storeState()
    state <- s$state
    function() s$setState(state, forceUpdate = TRUE)
  },
  "setActiveRows" = function(d) {
    if (is.release.0.9()) {
      return(NULL)
    }
    s <- makeSampler(d$x, d$y, 1L)
    keep <- as.numeric(seq_along(d$y) %% 10L != 0L)
    active <- inTurn(keep, rev(keep))
    function() s$setActiveRows(active())
  },
  "setForestWeights" = function(d) {
    if (is.release.0.9()) {
      return(NULL)
    }
    frame <- data.frame(d$x, z = d$binary)
    s <- makeSampler(
      y ~ forest(. - z) + forest(X1 + X2, basis = z),
      data.frame(frame, y = d$y),
      1L
    )
    weights <- inTurn(d$weights, rev(d$weights))
    function() s$setForestWeights(2L, weights())
  },
  "step: run, setOffset, setResponse" = function(d) {
    s <- makeSampler(d$x, d$y, 75L)
    offset <- inTurn(d$offset, rev(d$offset))
    function() {
      s$run(0L, 1L)
      s$setOffset(offset())
      s$setResponse(d$y)
    }
  },
  "step, the state stored" = function(d) {
    s <- makeSampler(d$x, d$y, 75L, control = list(updateState = TRUE))
    offset <- inTurn(d$offset, rev(d$offset))
    function() {
      s$run(0L, 1L)
      s$setOffset(offset())
      s$setResponse(d$y)
    }
  },
  "probit step: run, setOffset" = function(d) {
    s <- makeSampler(d$x, d$binary, 75L)
    offset <- inTurn(d$offset, rev(d$offset))
    function() {
      s$run(0L, 1L)
      s$setOffset(offset())
    }
  },
  "weighted step: run, setWeights, setOffset" = function(d) {
    s <- makeSampler(d$x, d$y, 75L, weights = d$weights)
    offset <- inTurn(d$offset, rev(d$offset))
    weights <- inTurn(d$weights, rev(d$weights))
    function() {
      s$run(0L, 1L)
      s$setWeights(weights())
      s$setOffset(offset())
    }
  }
)

## One process

# microseconds a call: the median over blocks of repeated calls
microseconds <- function(call) {
  seconds <- function(times) {
    # proc.time() counts whole milliseconds
    start <- Sys.time()
    for (i in seq_len(times)) {
      call()
    }
    as.numeric(Sys.time() - start, units = "secs")
  }
  times <- 4L
  while (seconds(times) < block.seconds / 2) {
    times <- 2L * times
  }
  gc()
  blocks <- vapply(seq_len(n.blocks), function(i) seconds(2L * times), 0)
  1e6 * stats::median(blocks) / (2L * times)
}

runCells <- function(n, names) {
  data <- makeData(n)
  for (name in names) {
    call <- cells[[name]](data)
    if (!is.null(call)) {
      cat(paste("cell", name, microseconds(call), sep = "|"), "\n")
    }
  }
}

## The comparison

scriptPath <- function() {
  file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  normalizePath(sub("^--file=", "", file[1L]))
}

runProcess <- function(library, n, names) {
  answer <- system2(
    file.path(R.home("bin"), "Rscript"),
    c(
      "--vanilla",
      shQuote(scriptPath()),
      "run",
      n,
      shQuote(paste(names, collapse = ";"))
    ),
    env = paste0("R_LIBS=", shQuote(library)),
    stdout = TRUE
  )
  if (!is.null(attr(answer, "status"))) {
    stop("a process on ", library, " failed", call. = FALSE)
  }
  parts <- strsplit(grep("^cell\\|", answer, value = TRUE), "|", fixed = TRUE)
  data.frame(
    library = library,
    rows = n,
    call = vapply(parts, `[[`, "", 2L),
    us = as.numeric(vapply(parts, `[[`, "", 3L))
  )
}

printTable <- function(times, libraries, n) {
  times <- times[times$rows == n, ]
  # rounds x libraries, for one call
  byRound <- function(name) {
    vapply(
      libraries,
      function(library) {
        times$us[times$library == library & times$call == name][seq_len(max(
          times$round
        ))]
      },
      numeric(max(times$round))
    )
  }
  names <- unique(times$call)
  table <- t(vapply(
    names,
    function(name) {
      us <- matrix(byRound(name), ncol = length(libraries))
      over <- us[, -1L, drop = FALSE] / us[, 1L]
      c(apply(us, 2L, stats::median), apply(over, 2L, stats::median))
    },
    numeric(2L * length(libraries) - 1L)
  ))
  labels <- LETTERS[seq_along(libraries)]
  colnames(table) <- c(labels, paste0(labels[-1L], "/A"))
  cat("\n", format(n, big.mark = ","), " rows, microseconds a call\n", sep = "")
  print(round(table, 2L))
}

compareLibraries <- function(libraries, rows, names, rounds, out) {
  cat(paste0(LETTERS[seq_along(libraries)], " = ", libraries, "\n"), sep = "")
  times <- NULL
  for (n in rows) {
    for (round in seq_len(rounds)) {
      # each library goes first in turn
      turn <- (seq_along(libraries) + round - 2L) %% length(libraries) + 1L
      for (library in libraries[turn]) {
        times <- rbind(
          times,
          cbind(runProcess(library, n, names), round = round)
        )
      }
      if (!is.null(out)) {
        utils::write.csv(times, out, row.names = FALSE)
      }
    }
    printTable(times, libraries, n)
  }
}

## The command line

args <- commandArgs(TRUE)
mode <- if (length(args) > 0L) args[1L] else ""
args <- args[-1L]
# the names hold commas, so a semicolon parts them
namedCells <- function(given = NULL) {
  names <- if (is.null(given)) names(cells) else strsplit(given, ";")[[1L]]
  unknown <- setdiff(names, names(cells))
  if (length(unknown) > 0L) {
    stop("no such call: ", paste(unknown, collapse = "; "), call. = FALSE)
  }
  names
}
if (mode == "run") {
  runCells(
    as.integer(args[1L]),
    namedCells(if (length(args) > 1L) args[2L])
  )
} else if (mode == "compare") {
  isOption <- grepl("^[a-z]+=", args)
  options <- as.list(sub("^[a-z]+=", "", args[isOption]))
  names(options) <- sub("=.*", "", args[isOption])
  libraries <- normalizePath(args[!isOption], mustWork = TRUE)
  if (length(libraries) < 2L) {
    stop("'compare' takes two libraries or more", call. = FALSE)
  }
  compareLibraries(
    libraries,
    as.integer(strsplit(c(options$rows, "200,2000,100000")[1L], ",")[[1L]]),
    namedCells(options$calls),
    as.integer(c(options$rounds, usual.rounds)[1L]),
    options$out
  )
} else {
  stop("usage: see the head of this file", call. = FALSE)
}
