# The calls besides a run that can take long - predictions, the trees as a data
# frame, the draws from the prior and the grow from the root - stop when the
# user interrupts them, through the poll's test hook: R's interrupt condition is
# raised, not an error, and the object gives the same values after.

# the nth poll from here on answers that the user interrupted; 0 disarms it
interruptAfter <- function(polls) {
  invisible(.Call(
    dbarts:::C_dbarts_bartcore_setMonotoneCountHooks,
    NA_real_,
    FALSE,
    as.integer(polls)
  ))
}
interrupted <- function(expr, polls = 1L) {
  on.exit(interruptAfter(0L))
  interruptAfter(polls)
  tryCatch(
    {
      expr
      "not interrupted"
    },
    interrupt = function(cond) class(cond),
    error = function(e) paste("error:", conditionMessage(e))
  )
}
isInterrupt <- c("interrupt", "condition")

set.seed(20261228L)
n <- 400L
x <- matrix(runif(n * 3L), n, 3L, dimnames = list(NULL, c("a", "b", "c")))
y <- sin(4 * x[, 1L]) + x[, 2L] + rnorm(n, 0, 0.2)
x.new <- matrix(runif(900L), 300L, 3L, dimnames = list(NULL, colnames(x)))
control <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  n.samples = 20L,
  keepTrees = TRUE,
  updateState = FALSE,
  seed = 11L
)

# predictions: the poll before the first draw of the fits, and one between two
# of them. 300 rows through 50 trees are 15,000 a draw, so a second poll falls
# due within the 40 draws.
sampler <- dbarts(
  x,
  y,
  n.trees = 50L,
  control = control,
  variance = varianceForest(n.trees = 50L)
)
invisible(sampler$run(20L, 20L))
z <- rep(0:1, n / 2L)
coupled <- dbarts(
  x,
  y,
  forests = list(
    dbartsForests$forest(),
    dbartsForests$forest(basis = ~ factor(z))
  ),
  n.trees = 50L,
  control = control
)
invisible(coupled$run(20L, 20L))
predictions <- list(
  fits = function(threads) sampler$predict(x.new, n.threads = threads),
  forests = function(threads) {
    coupled$predictForests(x.new, n.threads = threads)
  }
)
for (name in names(predictions)) {
  call <- predictions[[name]]
  before <- call(1L)
  for (polls in 1:2) {
    expect_identical(interrupted(call(1L), polls), isInterrupt, info = name)
  }
  expect_identical(interrupted(call(2L)), isInterrupt, info = name)
  expect_identical(call(1L), before, info = name)
}

# predict on fits, each through its own method
fit <- bart(
  x,
  y,
  n.trees = 20L,
  n.samples = 20L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
classes <- factor(c("u", "v", "w")[1L + (y > 0.8) + (y > 1.3)])
multinomial <- bart(
  x,
  classes,
  n.trees = 10L,
  n.samples = 10L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
for (object in list(fit, multinomial)) {
  before <- predict(object, x.new)
  expect_identical(interrupted(predict(object, x.new)), isInterrupt)
  expect_identical(predict(object, x.new), before)
}

# the trees as a data frame count the training rows through every saved tree
before <- sampler$getTrees()
expect_identical(interrupted(sampler$getTrees()), isInterrupt)
expect_identical(sampler$getTrees(), before)

# The draws from the prior poll once 65,536 rows have gone by, 400 a tree, and
# the grow from the root, which reads each row at each column, sooner. What one
# leaves runs, stores and restores, and the state stored before the call puts
# the sampler back.
draws <- list(
  trees = function(s) s$sampleTreesFromPrior(),
  leaves = function(s) s$sampleLeafParametersFromPrior(),
  variance = function(s) s$sampleVarianceForestFromPrior(),
  grow = function(s) s$growFromRoot(3L)
)
make <- function() {
  s <- dbarts(
    x,
    y,
    n.trees = 200L,
    control = dbartsControl(
      n.chains = 2L,
      n.threads = 1L,
      updateState = FALSE,
      seed = 12L
    ),
    variance = varianceForest(n.trees = 200L)
  )
  invisible(s$run(5L, 1L))
  s$storeState()
  s
}
for (name in names(draws)) {
  draw <- draws[[name]]
  s <- make()
  stored <- s$state
  expect_identical(interrupted(draw(s)), isInterrupt, info = name)
  # the kept state is the one stored before
  expect_identical(s$state, stored, info = name)
  expect_true(all(is.finite(s$run(0L, 2L)$train)), info = name)
  s$storeState()
  expect_true(all(is.finite(s$copy()$run(0L, 1L)$train)), info = name)
  # and going back to it, the call and a run give what they would have
  s$setState(stored)
  twin <- make()
  twin$setState(stored)
  draw(s)
  draw(twin)
  expect_identical(s$run(0L, 1L), twin$run(0L, 1L), info = name)
}

# Under blocks() a stop leaves trees that each keep to one group's columns, and
# fits that are the trees' own.
partition <- list("a", c("b", "c"))
keepsToBlocks <- function(s) {
  splits <- subset(s$getTrees(), var > 0L)
  block <- ifelse(splits$var == 1L, 1L, 2L)
  nrow(splits) > 0L &&
    all(
      tapply(block, splits[c("chain", "tree")], function(b) {
        length(unique(b)) == 1L
      }),
      na.rm = TRUE
    )
}
for (name in c("trees", "leaves", "grow")) {
  s <- dbarts(
    x,
    y,
    n.trees = 200L,
    control = dbartsControl(
      n.chains = 2L,
      n.threads = 1L,
      updateState = FALSE,
      seed = 13L
    ),
    blocks = blocks(partition, trees.per.group = c(50L, 150L))
  )
  invisible(s$run(5L, 1L))
  before <- s$getTrees()
  expect_identical(interrupted(draws[[name]](s)), isInterrupt, info = name)
  expect_false(identical(s$getTrees(), before), info = name)
  expect_true(keepsToBlocks(s), info = name)
  train <- s$run(0L, 1L)$train[, 1L, ]
  expect_equal(s$predict(x), train, info = name)
  expect_true(keepsToBlocks(s), info = name)
  s$storeState()
  expect_equal(s$copy()$predict(x), train, info = name)
}

# a prior predictive draw makes its own sampler and leaves this one alone
s <- make()
twin <- make()
expect_identical(
  interrupted(s$samplePriorPredictive(n.samples = 2L, type = "ev")),
  isInterrupt
)
expect_identical(s$run(0L, 1L), twin$run(0L, 1L))

# the latents drawn from R, in the families that take long over a row
expect_identical(
  interrupted(dbartsDrawLatents(
    "logistic",
    rep(0.1, 5L),
    c(0, 1, 0, 1, 1),
    weights = rep(30000, 5L)
  )),
  isInterrupt
)

# A time limit is an error in its own words, not an interrupt. One call that
# outlasts it, so that the poll and not R's own evaluator meets it.
timedOut <- tryCatch(
  {
    setTimeLimit(elapsed = 0.2, transient = TRUE)
    s$growFromRoot(2000L)
  },
  interrupt = function(cond) "an interrupt",
  error = conditionMessage
)
setTimeLimit()
expect_true(grepl("time limit", timedOut))

# A function called at each sweep: what stops it stops the run and is raised as
# R raised it, whether an interrupt, an error or a time limit.
single <- dbarts(
  x,
  y,
  n.trees = 10L,
  control = dbartsControl(n.chains = 1L, n.threads = 1L, updateState = FALSE)
)
sweeps <- function(callback) {
  tryCatch(
    .Call(
      dbarts:::C_dbarts_bartcore_runWithCallback,
      single$getPointer(),
      5L,
      1L,
      list(),
      callback,
      environment()
    ),
    interrupt = function(cond) class(cond),
    error = function(e) e
  )
}
expect_identical(
  sweeps(function(i) i == 3L && dbarts:::signalInterrupt()),
  isInterrupt
)
own <- structure(
  class = c("ownError", "error", "condition"),
  list(message = "boom", call = NULL)
)
expect_identical(sweeps(function(i) i == 3L && stop(own)), own)
expect_true(grepl(
  "time limit",
  conditionMessage(sweeps(function(i) {
    setTimeLimit(elapsed = 0.05, transient = TRUE)
    repeat {
      Sys.time()
    }
  }))
))
setTimeLimit()
expect_true(all(is.finite(single$run(0L, 1L)$train)))

# an interrupt that stops another sampler's run inside the function is one too
expect_identical(
  sweeps(function(i) {
    interruptAfter(1L)
    s$run(0L, 1L)
    FALSE
  }),
  isInterrupt
)
interruptAfter(0L)
