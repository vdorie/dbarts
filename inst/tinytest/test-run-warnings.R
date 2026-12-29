# Each warning of a call's runs comes once, with its total.

source(
  system.file("common", "captureWarnings.R", package = "dbarts"),
  local = TRUE
)

set.seed(81L)
n <- 40L
x <- matrix(runif(2L * n), n, dimnames = list(NULL, c("a", "b")))

# ---- the sum of each kind ----

# the warnings of runs with these attributes, collected and then signaled
collected <- function(attributes) {
  held <- list()
  for (attribute in attributes) {
    result <- attribute
    withCallingHandlers(
      dbarts:::warnOfRun(result),
      warning = function(w) {
        held <<- dbarts:::addWarning(held, w)
        invokeRestart("muffleWarning")
      }
    )
  }
  captureWarnings(dbarts:::signalCollected(held))
}
close <- function(count) structure(list(), close.calls = count)

got <- collected(list(close(1), close(2), close(3), close(2)))
expect_identical(length(got), 1L)
expect_inherits(got[[1L]], "dbartsCloseCallWarning")
expect_equal(got[[1L]]$count, 8)
expect_identical(
  conditionMessage(got[[1L]]),
  paste0(
    "8 random draws were left undecided by rounding error; this is rare and ",
    "has a negligible effect on the result"
  )
)
expect_null(conditionCall(got[[1L]]))
expect_true(startsWith(
  conditionMessage(collected(list(close(1)))[[1L]]),
  "1 random draw was left"
))

slow <- function(counts, seconds, leaves) {
  structure(
    list(),
    slow.count = c(
      counts = counts,
      order.types = 0,
      slowest.seconds = seconds,
      slowest.leaves = leaves
    )
  )
}
diverged <- structure(
  list(),
  k.diverged = list(chains = 1L, n.chains = 1L, df = 1)
)

# one of each, in the order first raised, however often each came
got <- collected(list(
  slow(2, 3, 5),
  diverged,
  close(1),
  slow(1, 7, 9),
  diverged
))
expect_identical(
  vapply(got, function(w) class(w)[1L], ""),
  c(
    "dbartsSlowCountWarning",
    "dbartsKDivergenceWarning",
    "dbartsCloseCallWarning"
  )
)
expect_true(startsWith(
  conditionMessage(got[[1L]]),
  "3 monotone leaf-order counts took more than about a second (the slowest 7.0"
))

# ---- xbart: one warning for its fits' close calls ----

# rows this far in the tails take one exact draw each, and under the widening
# every exact draw is a close call
tails <- rep(c(-12, 12), length.out = n)
binary <- as.numeric(runif(n) < plogis(tails))
trials <- rep(c(8, 20, 50), length.out = n)
widen <- function(sampler) {
  invisible(.Call(
    dbarts:::C_dbarts_bartcore_setLatentTestSettings,
    sampler$ptr,
    1e300,
    1,
    0
  ))
}
perFit <- numeric()
record <- function(result) {
  # a run without any has no attribute
  perFit <<- c(perFit, sum(attr(result, "close.calls")))
}
trace(
  "bartcoreSamplerFromHandle",
  exit = bquote(.(widen)(returnValue())),
  print = FALSE,
  where = asNamespace("dbarts")
)
trace(
  "warnOfRun",
  tracer = bquote(.(record)(result)),
  print = FALSE,
  where = asNamespace("dbarts")
)
got <- captureWarnings(dbarts::xbart(
  x,
  binary,
  weights = trials,
  offset = tails,
  family = "logistic",
  method = "k-fold",
  n.test = 4,
  n.reps = 1L,
  n.trees = c(2L, 4L),
  n.samples = 3L,
  n.burn = c(2L, 1L),
  n.threads = 1L,
  seed = 2L
))
untrace("bartcoreSamplerFromHandle", where = asNamespace("dbarts"))
untrace("warnOfRun", where = asNamespace("dbarts"))
# the fits have different counts, or the test would show little
expect_true(length(unique(perFit)) > 1L)
expect_identical(length(got), 1L)
expect_inherits(got[[1L]], "dbartsCloseCallWarning")
expect_equal(got[[1L]]$count, sum(perFit))

# ---- a hurdle fit: one warning for its two parts ----

# below 0 every monotone leaf-order count is slow
countHooks <- function(slowSeconds) {
  .Call(
    dbarts:::C_dbarts_bartcore_setMonotoneCountHooks,
    slowSeconds,
    FALSE,
    NA_integer_
  )
}
slowSeconds <- countHooks(-1)

y <- exp(x[, 1L]) * rep(c(0, 1, 1, 1), length.out = n)
perRun <- numeric()
record <- function(result) {
  perRun <<- c(perRun, sum(attr(result, "slow.count")["counts"]))
}
hurdle <- function() {
  dbarts::bart(
    x,
    y,
    family = "hurdle.lognormal",
    monotone = dbarts:::monotone(c(a = 1), prior = "leaf"),
    n.trees = 3L,
    n.burn = 2L,
    n.samples = 2L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  )
}
trace(
  "warnOfRun",
  tracer = bquote(.(record)(result)),
  print = FALSE,
  where = asNamespace("dbarts")
)
got <- captureWarnings(hurdle())
untrace("warnOfRun", where = asNamespace("dbarts"))
slowWarnings <- Filter(
  function(w) inherits(w, "dbartsSlowCountWarning"),
  got
)
expect_identical(length(slowWarnings), 1L)
# a burn-in and a kept run for each part
expect_identical(length(perRun), 4L)
expect_equal(slowWarnings[[1L]]$tally[["counts"]], sum(perRun))

# the first part's warning still comes where the second part fails
fits <- 0L
fail <- function() {
  fits <<- fits + 1L
  if (fits == 2L) {
    stop("the second part fails")
  }
}
trace(
  "runWithBurnIn",
  tracer = bquote(.(fail)()),
  print = FALSE,
  where = asNamespace("dbarts")
)
got <- captureWarnings(tryCatch(hurdle(), error = function(e) NULL))
expect_true(any(vapply(got, inherits, NA, "dbartsSlowCountWarning")))

# and under warn = 2 it stops the fit after the first part, as before
fits <- 0L
oldWarn <- options(warn = 2L)
message <- tryCatch(hurdle(), error = conditionMessage)
options(oldWarn)
untrace("runWithBurnIn", where = asNamespace("dbarts"))
expect_true(grepl("monotone leaf-order count", message))
expect_identical(fits, 1L)

# as it does where the first part fails after its runs
packaged <- 0L
failFirst <- function() {
  packaged <<- packaged + 1L
  if (packaged == 1L) {
    stop("the first part fails")
  }
}
trace(
  "packageBartResults",
  tracer = bquote(.(failFirst)()),
  print = FALSE,
  where = asNamespace("dbarts")
)
order <- character()
withCallingHandlers(
  tryCatch(hurdle(), error = function(e) {
    order <<- c(order, conditionMessage(e))
  }),
  dbartsSlowCountWarning = function(w) {
    order <<- c(order, "slow count")
    invokeRestart("muffleWarning")
  }
)
untrace("packageBartResults", where = asNamespace("dbarts"))
expect_identical(order, c("slow count", "the first part fails"))

# ---- a warning of a call's first run comes where a later one ends it ----

# the calls, each of which raises a slow count in its first run, and what each
# of its runs begins with
runs <- 0L
endAt <- NULL
end <- NULL
ending <- function() {
  runs <<- runs + 1L
  if (identical(runs, endAt)) end()
}
loss <- function(y.test, y.test.hat, weights) {
  ending()
  0
}
ended <- list(
  bart = function() {
    dbarts::bart(
      x,
      y,
      monotone = dbarts:::monotone(c(a = 1), prior = "leaf"),
      n.trees = 3L,
      n.burn = 2L,
      n.samples = 2L,
      n.chains = 1L,
      n.threads = 1L,
      seed = 3L,
      verbose = FALSE
    )
  },
  hurdle = hurdle,
  xbart = function() {
    dbarts::xbart(
      x,
      y,
      loss = loss,
      monotone = dbarts:::monotone(c(a = 1), prior = "leaf"),
      n.trees = 3L,
      n.reps = 1L,
      n.test = 2,
      n.burn = 2L,
      n.samples = 2L,
      n.threads = 1L,
      seed = 3L
    )
  }
)
ends <- list(
  error = function() stop("ended"),
  interrupt = function() {
    signalCondition(structure(
      class = c("interrupt", "condition"),
      list(message = "", call = NULL)
    ))
  }
)
trace(
  "bartcoreSamplerRun",
  tracer = bquote(.(ending)()),
  print = FALSE,
  where = asNamespace("dbarts")
)
for (call in names(ended)) {
  for (way in names(ends)) {
    runs <- 0L
    # the last run of a hurdle fit's first part is its second
    endAt <- if (call == "hurdle") 3L else 2L
    end <- ends[[way]]
    order <- character()
    withCallingHandlers(
      tryCatch(
        ended[[call]](),
        error = function(e) order <<- c(order, "error"),
        interrupt = function(e) order <<- c(order, "interrupt")
      ),
      dbartsSlowCountWarning = function(w) {
        order <<- c(order, "slow count")
        invokeRestart("muffleWarning")
      }
    )
    expect_identical(order, c("slow count", way), info = paste(call, way))
  }
  # under warn = 2 the first run's warning ends the call where it is raised
  runs <- 0L
  endAt <- NULL
  oldWarn <- options(warn = 2L)
  message <- tryCatch(ended[[call]](), error = conditionMessage)
  options(oldWarn)
  expect_true(grepl("monotone leaf-order count", message), info = call)
  expect_identical(runs, if (call == "xbart") 0L else 1L, info = call)
}
untrace("bartcoreSamplerRun", where = asNamespace("dbarts"))

countHooks(slowSeconds)

# k grows without bound in both parts, and that is said once of each
perRun <- 0L
record <- function(result) {
  perRun <<- perRun + !is.null(attr(result, "k.diverged"))
}
trace(
  "warnOfRun",
  tracer = bquote(.(record)(result)),
  print = FALSE,
  where = asNamespace("dbarts")
)
got <- captureWarnings(dbarts::bart(
  x,
  y,
  family = "hurdle.lognormal",
  k = dbarts:::chi(1000, Inf),
  n.trees = 1L,
  n.burn = 100L,
  n.samples = 100L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 1L,
  verbose = FALSE
))
untrace("warnOfRun", where = asNamespace("dbarts"))
expect_identical(perRun, 2L)
got <- Filter(function(w) inherits(w, "dbartsKDivergenceWarning"), got)
expect_identical(
  sub(" part, k grew.*", "", vapply(got, conditionMessage, "")),
  c("in the zero", "in the positive")
)
