# What a prediction of at() rows gains from the engine's being told that they
# are settings of the same rows: each call as it is, and with the number of
# settings dropped on its way to the engine, which then takes the rows as any
# others. One library, one process, the best of three runs of each, the ways in
# turn; the whole call and, in parentheses, the engine's part of it. Stops where
# the two give a value that differs by more than 1e-10.
#
#   R_LIBS=<lib> Rscript benchmarks/R/at-settings-timing.R [threads]
#
# 'threads' is "1,4" unless given. It takes about 5 minutes, of a machine with
# nothing else to do. The last column is the gate: a prediction at two settings
# is no slower, a grid of a number is twice as fast, one that linear leaves fit
# a line in among them, and a hazard fit's or one of 1,000 columns is no slower
# and twice as fast in the engine.

suppressPackageStartupMessages(library(dbarts))

threads <- commandArgs(trailingOnly = TRUE)
threads <- as.integer(strsplit(c(threads, "1,4")[1L], ",")[[1L]])

together <- TRUE
inEngine <- 0
local({
  ns <- asNamespace("dbarts")
  predictCodedTest <- get("predictCodedTest", ns)
  unlockBinding("predictCodedTest", ns)
  assign(
    "predictCodedTest",
    function(..., n.settings = NULL) {
      if (!together) {
        n.settings <- NULL
      }
      started <- proc.time()[["elapsed"]]
      result <- predictCodedTest(..., n.settings = n.settings)
      inEngine <<- inEngine + proc.time()[["elapsed"]] - started
      result
    },
    ns
  )
})

# 'call' both ways. 'gate' is one of "no slower", "twice" and "engine twice".
compare <- function(what, gate, call, repeats = 3L) {
  call <- substitute(call)
  env <- parent.frame()
  for (n.threads in threads) {
    assign("n.threads", n.threads, env)
    best <- matrix(Inf, 2L, 2L, dimnames = list(c("plain", "settings"), NULL))
    values <- list()
    for (i in seq_len(repeats)) {
      for (way in rownames(best)) {
        together <<- way == "settings"
        inEngine <<- 0
        gc(FALSE)
        time <- system.time(value <- eval(call, env))[["elapsed"]]
        best[way, ] <- pmin(best[way, ], c(time, inEngine))
        values[[way]] <- value
      }
    }
    difference <- max(abs(values$plain - values$settings))
    if (!isTRUE(difference <= 1e-10)) {
      stop(what, ": the values differ by ", difference)
    }
    ratio <- best["plain", ] / best["settings", ]
    passes <- switch(
      gate,
      "no slower" = ratio[1L] >= 0.97,
      twice = ratio[1L] >= 2,
      "engine twice" = ratio[1L] >= 0.97 && ratio[2L] >= 2
    )
    cat(sprintf(
      "%-48s %d thread%s %7.3f (%7.3f) %7.3f (%7.3f)  x%-5.2f (x%.2f) %s: %s\n",
      what,
      n.threads,
      if (n.threads == 1L) " " else "s",
      best[1L, 1L],
      best[1L, 2L],
      best[2L, 1L],
      best[2L, 2L],
      ratio[1L],
      ratio[2L],
      gate,
      if (passes) "pass" else "FAIL"
    ))
  }
}

grid <- function(n) as.list(seq(0.05, 0.95, length.out = n))

makeData <- function(n, p) {
  data <- as.data.frame(matrix(runif(n * p), n))
  names(data) <- paste0("x", seq_len(p))
  data$z <- rep_len(0:1, n)
  data$f <- factor(sample(letters[1:5], n, TRUE))
  data$y <- 10 *
    sin(pi * data$x1 * data$x2) +
    data$z +
    10 * data$x4 +
    5 * data$x5 +
    as.integer(data$f) +
    rnorm(n)
  data
}
fitTo <- function(formula, data, n.samples, n.trees = 200L, ...) {
  bart(
    formula,
    data,
    n.trees = n.trees,
    n.samples = n.samples,
    n.burn = 100L,
    n.chains = 1L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE,
    seed = 1L,
    ...
  )
}

cat(R.version$platform, "\n")
cat("load before:", system("uptime", intern = TRUE), "\n")
set.seed(1L)

for (size in list(c(1e4, 10, 100), c(1e4, 100, 100), c(1e5, 10, 10))) {
  data <- makeData(size[1L], size[2L])
  fit <- fitTo(y ~ ., data, size[3L])
  says <- sprintf(
    "%.0e rows, %d predictors, %d draws",
    size[1L],
    size[2L],
    size[3L]
  )
  compare(
    paste0("z = 0, 1: ", says),
    "no slower",
    predict(fit, at(z = list(0, 1)), n.threads = n.threads)
  )
  compare(
    paste0("by row: ", says),
    "no slower",
    predict(fit, at(x1 = list(x1, x1 / 2)), n.threads = n.threads)
  )
  compare(
    paste0("11 points: ", says),
    "twice",
    predict(fit, at(x1 = grid(11L)), n.threads = n.threads)
  )
}

data <- makeData(1e4, 10)
fit <- fitTo(y ~ ., data, 1000L)
compare(
  "11 points: 1e+04 rows, 1000 draws",
  "twice",
  predict(fit, at(x1 = grid(11L)), n.threads = n.threads),
  repeats = 1L
)

data <- makeData(1e4, 10)
for (leafPrior in list(
  quote(linear("x1")),
  quote(linear(c("x1", "x3", "x4")))
)) {
  fit <- do.call(
    fitTo,
    list(y ~ ., quote(data), 100L, n.trees = 75L, leaf.prior = leafPrior)
  )
  says <- paste0(deparse(leafPrior), ": 1e+04 rows")
  compare(
    paste("two points,", says),
    "no slower",
    predict(fit, at(x1 = list(0.2, 0.8)), n.threads = n.threads)
  )
  compare(
    paste("11 points,", says),
    "twice",
    predict(fit, at(x1 = grid(11L)), n.threads = n.threads)
  )
}

data <- makeData(1e3, 10)
fit <- fitTo(y ~ ., data, 50L)
compare(
  "20 x 20: 1e+03 rows, 50 draws",
  "twice",
  predict(fit, at(x1 = grid(20L), x2 = grid(20L)), n.threads = n.threads)
)

data <- makeData(1e4, 10)
fit <- fitTo(
  y ~ splines::ns(x1, 4) + x2 + x3 + x4 + x5 + z + f,
  data,
  50L,
  factors = "indicators"
)
compare(
  "ns(x1, 4), 11 points: 1e+04 rows, 50 draws",
  "twice",
  predict(fit, at(x1 = grid(11L)), n.threads = n.threads)
)
compare(
  "5 levels as indicators: 1e+04 rows, 50 draws",
  "twice",
  predict(fit, at(f = as.list(letters[1:5])), n.threads = n.threads)
)

data <- makeData(1e3, 5)
data$time <- pmin(12L, 1L + rgeom(1e3, plogis(-2 + data$x1 + data$z / 2)))
data$status <- rbinom(1e3, 1L, 0.8)
fit <- fitTo(
  survival::Surv(time, status) ~ x1 + x2 + x3 + z,
  data,
  200L,
  n.trees = 75L,
  family = "hazard.probit"
)
compare(
  "hazard, no at(): 1,000 subjects",
  "no slower",
  predict(fit, data, type = "survival", n.threads = n.threads)
)
compare(
  "hazard, z = 0, 1: 1,000 subjects",
  "no slower",
  predict(fit, at(z = list(0, 1)), type = "survival", n.threads = n.threads)
)
compare(
  "hazard, 11 points: 1,000 subjects",
  "engine twice",
  predict(fit, at(x1 = grid(11L)), type = "survival", n.threads = n.threads)
)

data <- makeData(1e3, 1e3)
time <- system.time(fit <- fitTo(y ~ ., data, 200L, n.trees = 75L))
cat(sprintf("bart() at 1,000 columns: %.3f\n", time[["elapsed"]]))
compare(
  "1,000 columns, z = 0, 1: 1e+03 rows",
  "no slower",
  predict(fit, at(z = list(0, 1)), n.threads = n.threads)
)
compare(
  "1,000 columns, 11 points: 1e+03 rows",
  "engine twice",
  predict(fit, at(x1 = grid(11L)), n.threads = n.threads)
)
cat("load after:", system("uptime", intern = TRUE), "\n")
