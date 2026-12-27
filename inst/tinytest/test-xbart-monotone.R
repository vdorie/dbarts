# A monotone constraint at xbart(): the forms bart() takes, the constraint held
# in every draw of every cell and fold, the fixed k, bart()'s refusals in its
# words ahead of any fit, and the losses at one and two threads.

source(
  system.file("common", "captureWarnings.R", package = "dbarts"),
  local = TRUE
)

set.seed(353L)
n <- 60L
x <- cbind(
  up = runif(n),
  down = runif(n),
  free = rep(c(0, 1), length.out = n)
)
# against the constraint in 'up', so that a fit without it breaks the order
y <- -2 * x[, "up"] - x[, "down"] + x[, "free"] + rnorm(n, 0, 0.3)
directions <- c(up = 1, down = -1)
predictors <- x
response <- y

xval <- function(..., x = predictors, y = response) {
  dbarts::xbart(
    x,
    y,
    n.samples = 6L,
    n.burn = c(8L, 4L),
    n.reps = 1L,
    n.test = 3,
    seed = 11L,
    ...
  )
}
quick <- function(...) xval(..., n.trees = 5L, n.threads = 1L)

# ---- the forms bart() takes ----

ref <- quick(monotone = c(up = "increasing", down = "decreasing"))
free <- quick()
expect_false(identical(ref, free))
expect_identical(quick(monotone = directions), ref)
expect_identical(quick(monotone = c(1, -1, 0)), ref)
expect_identical(quick(monotone = c("inc", "dec", 0)), ref)
expect_identical(quick(monotone = monotone(directions)), ref)
expect_identical(quick(monotone = monotone(directions, prior = "joint")), ref)
specification <- dbarts::dbartsForests$monotone(directions)
expect_identical(quick(monotone = specification), ref)
expect_false(identical(
  quick(monotone = monotone(directions, prior = "leaf")),
  ref
))
frame <- data.frame(y, x)
expect_identical(
  dbarts::xbart(
    y ~ up + down + free,
    frame,
    monotone = directions,
    n.samples = 6L,
    n.burn = c(8L, 4L),
    n.reps = 1L,
    n.test = 3,
    n.trees = 5L,
    n.threads = 1L,
    seed = 11L
  ),
  ref
)

# none, however written, is the unconstrained cross-validation
expect_identical(quick(monotone = NULL), free)
expect_identical(quick(monotone = c(up = 0)), free)
expect_identical(quick(monotone = c(0, 0, 0)), free)

# ---- held in every draw of every cell and fold ----

# the draws and the held-out rows of every fit, the rows found by their
# responses
fits <- new.env(parent = emptyenv())
keepFits <- function(y.test, y.test.hat, weights) {
  fits$all <- c(fits$all, list(list(y = y.test, draws = y.test.hat)))
  0
}
fitsOf <- function(...) {
  fits$all <- list()
  xval(..., loss = keepFits, n.threads = 1L)
  fits$all
}
# the most any draw of any fit falls from a row to one the constraint puts at or
# above it: 'up' no smaller, 'down' and any 'also' column no larger and no
# smaller, 'free' the same
largestFall <- function(allFits, x, y, also = NULL) {
  falls <- vapply(
    allFits,
    function(fit) {
      rows <- match(fit$y, y)
      above <- outer(x[rows, "up"], x[rows, "up"], `<=`) &
        outer(x[rows, "down"], x[rows, "down"], `>=`) &
        outer(x[rows, "free"], x[rows, "free"], `==`)
      if (!is.null(also)) {
        above <- above & outer(x[rows, also], x[rows, also], `<=`)
      }
      pairs <- which(above, arr.ind = TRUE)
      max(fit$draws[pairs[, 1L], ] - fit$draws[pairs[, 2L], ])
    },
    0
  )
  max(falls)
}
rounding <- 1e-10
grid <- function(...) {
  fitsOf(n.trees = c(3L, 8L), k = c(1, 3), power = c(1, 2), ...)
}
expect_true(largestFall(grid(), x, y) > 0.1)
for (prior in c("joint", "leaf")) {
  allFits <- grid(monotone = monotone(directions, prior = prior))
  expect_equal(length(allFits), 3L * 8L)
  expect_true(largestFall(allFits, x, y) < rounding)
}

# a predictor with one value in the training rows of a fold: 'rare' is 1 in one
# row alone, which one of the folds holds out
rare <- cbind(x, rare = c(1, rep(0, n - 1L)))
rareFits <- fitsOf(
  x = rare,
  monotone = c(directions, rare = 1),
  n.trees = 5L,
  k = c(1, 3)
)
expect_equal(sum(vapply(rareFits, function(fit) y[1L] %in% fit$y, NA)), 2L)
expect_true(largestFall(rareFits, rare, y, "rare") < rounding)

# ---- k ----

expect_identical(
  names(dimnames(quick(drop = FALSE, monotone = directions))),
  c("rep", "n.trees", "k", "power", "base")
)
scoredK <- function(...) dimnames(quick(..., drop = FALSE))$k
binary <- as.numeric(y > stats::median(y))
expect_identical(scoredK(monotone = directions), "2")
for (family in c("probit", "logistic")) {
  expect_identical(scoredK(y = binary, family = family), "chi(1.5, 2)")
  expect_identical(
    scoredK(y = binary, family = family, monotone = directions),
    "2"
  )
  expect_identical(
    quick(y = binary, family = family, monotone = directions),
    quick(y = binary, family = family, monotone = directions, k = 2)
  )
}
# what each of these gives is not what it would were its constraint lost, the
# moves and k the constraint takes kept
birthDeath <- dbarts::dbartsControl(
  proposal.probs = c(birth_death = 1, swap = 0, change = 0)
)
for (arm in list(
  list(y = binary, family = "probit"),
  list(y = binary, family = "logistic"),
  list(method = "random subsample"),
  list(useQuantiles = TRUE)
)) {
  expect_false(
    identical(
      do.call(quick, c(arm, list(k = 2, monotone = directions))),
      do.call(quick, c(arm, list(k = 2, control = birthDeath)))
    ),
    info = toString(names(arm))
  )
}
# a fixed sd is a fixed k
expect_identical(
  scoredK(monotone = directions, leaf.prior = normal(1.5)),
  "1.5"
)
expect_true(all(is.finite(quick(monotone = directions, sd = c(0.1, 0.3)))))

# ---- what bart() refuses, in its words, ahead of any fit ----

messageOf <- function(expr) {
  tryCatch(
    {
      force(expr)
      "no error"
    },
    error = conditionMessage
  )
}
numScored <- 0L
counting <- function(y.test, y.test.hat, weights) {
  numScored <<- numScored + 1L
  0
}
refusedAlike <- function(pattern, ..., x = predictors, y = response) {
  numScored <<- 0L
  atXbart <- messageOf(xval(
    ...,
    x = x,
    y = y,
    n.trees = 5L,
    n.threads = 1L,
    loss = counting
  ))
  atBart <- messageOf(dbarts::bart(
    x,
    y,
    ...,
    n.trees = 5L,
    n.samples = 2L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ))
  expect_true(grepl(pattern, atXbart, fixed = TRUE), info = atXbart)
  expect_identical(atXbart, atBart)
  expect_identical(numScored, 0L)
}

refusedAlike(
  "unrecognized variable name 'other'",
  monotone = c(other = 1)
)
refusedAlike(
  "unnamed 'monotone' must have length 3",
  monotone = c(1, 0)
)
refusedAlike(
  "monotone directions must be one of",
  monotone = c(up = "upward")
)
refusedAlike(
  "names a predictor more than once: 'up'",
  monotone = c(up = 1, up = 1)
)
refusedAlike(
  "monotone constraints require the constant leaf",
  monotone = directions,
  leaf.prior = linear("up")
)
refusedAlike(
  "monotone constraints require the constant leaf",
  monotone = directions,
  leaf.prior = gp("up")
)
refusedAlike(
  "a 'k' hyperprior is not supported under a monotone constraint",
  monotone = directions,
  k = chi(1.5, 2)
)
refusedAlike(
  "a 'k' hyperprior is not supported under a monotone constraint",
  monotone = directions,
  leaf.prior = normal(chi())
)
refusedAlike(
  "an 'sd' hyperprior is not supported under a monotone constraint",
  monotone = directions,
  leaf.prior = normal(sd = invchi(3, 1))
)
refusedAlike(
  "'monotone' forces birth/death-only proposals",
  monotone = directions,
  control = dbarts::dbartsControl(
    proposal.probs = c(birth_death = 0.5, change = 0.5, swap = 0)
  )
)
refusedAlike(
  "only for gaussian models with constant leaves and no monotone constraint",
  monotone = directions,
  storage = "single"
)
withFactor <- data.frame(x, group = factor(rep(c("a", "b", "c"), n / 3L)))
refusedAlike(
  "monotone constraints are undefined for categorical predictors: 'group'",
  x = withFactor,
  monotone = c(group = 1)
)
# one modeled entry of a grid refuses the grid
expect_error(
  quick(monotone = directions, k = list(1, chi())),
  "a 'k' hyperprior is not supported under a monotone constraint",
  fixed = TRUE
)
expect_error(
  quick(monotone = directions, sd = list(0.2, invchi(3, 0.2))),
  "an 'sd' hyperprior is not supported under a monotone constraint",
  fixed = TRUE
)

# an ordered factor and a sparse column are constrained, as at bart()
withFactor$group <- ordered(withFactor$group)
expect_true(is.finite(quick(x = withFactor, monotone = c(group = 1))))
if (requireNamespace("Matrix", quietly = TRUE)) {
  zeros <- x
  zeros[x[, "up"] < 0.8, "up"] <- 0
  sparse <- methods::as(zeros, "CsparseMatrix")
  sparseFits <- fitsOf(x = sparse, monotone = directions, n.trees = 5L)
  expect_true(largestFall(sparseFits, zeros, y) < rounding)
}

# ---- threads and a loss of the user's own ----

loss <- function(y.test, y.test.hat, weights) {
  c(
    absolute = mean(abs(y.test - rowMeans(y.test.hat))),
    worst = max(abs(y.test - rowMeans(y.test.hat)))
  )
}
atThreads <- function(n.threads, ...) {
  xval(
    monotone = directions,
    n.trees = c(3L, 6L),
    k = c(1, 3),
    n.threads = n.threads,
    ...
  )
}
expect_identical(atThreads(2L), atThreads(1L))
own <- atThreads(1L, loss = loss)
expect_equal(dim(own), c(1L, 2L, 2L, 2L))
expect_true(all(own[,,, 1L] < own[,,, 2L]))
expect_identical(atThreads(2L, loss = loss), own)

# ---- slow leaf-order counts are reported once a call, as by a fit ----

countHooks <- function(slowSeconds) {
  .Call(
    dbarts:::C_dbarts_bartcore_setMonotoneCountHooks,
    slowSeconds,
    FALSE,
    NA_integer_
  )
}
# below 0 every count is slow; "joint" counts nothing
slowSeconds <- countHooks(-1)
slowCounts <- function(...) {
  captureWarnings(xval(
    monotone = monotone(directions, prior = "leaf"),
    n.trees = c(2L, 4L),
    k = c(1, 3),
    ...
  ))
}
slow <- slowCounts(n.threads = 1L)
expect_equal(length(slow), 1L)
expect_inherits(slow[[1L]], "dbartsSlowCountWarning")
expect_true(grepl(
  sprintf("^%d monotone leaf-order counts", slow[[1L]]$tally[["counts"]]),
  conditionMessage(slow[[1L]])
))
# 12 fits of 6 kept draws and the burn-in before them, most counting each draw
expect_true(slow[[1L]]$tally[["counts"]] > 100)
if (.Platform$OS.type != "windows") {
  forked <- slowCounts(n.threads = 2L, parallel = "fork")
  expect_equal(length(forked), 1L)
  expect_identical(
    forked[[1L]]$tally[["counts"]],
    slow[[1L]]$tally[["counts"]]
  )
}
expect_silent(quick(monotone = directions))
countHooks(slowSeconds)
