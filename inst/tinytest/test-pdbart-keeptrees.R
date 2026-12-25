# pdbart and pd2bart predict from the saved trees of the fit they make, so the
# sampling phase has to record its draws even with no burn-in: a run that
# recorded none returned a flat surface (sd 0 at every level), silently. A
# BayesTree-spelled call with keeptrees = TRUE and nskip = 0 is translated
# and fits the same model as the call in bart's names.

onceState <- dbarts:::onceWarnState
savedKeys <- grep("^tombstone\\.pd2?bart", ls(onceState), value = TRUE)
savedState <- mget(savedKeys, envir = onceState)

set.seed(11L)
n <- 80L
x <- matrix(runif(n * 3L), n, 3L)
colnames(x) <- c("x1", "x2", "x3")
y <- 3 * x[, 1L] - 2 * x[, 2L] + rnorm(n, 0, 0.4)
levels.pd <- list(c(0.2, 0.5, 0.8))

pd.translated <- suppressWarnings(dbarts::pdbart(
  x,
  y,
  xind = 1L,
  levs = levels.pd,
  keeptrees = TRUE,
  nskip = 0L,
  ndpost = 6L,
  ntree = 10L,
  nchain = 1L,
  nthread = 1L,
  seed = 5L,
  pl = FALSE,
  verbose = FALSE
))
pd.named <- dbarts::pdbart(
  x,
  y,
  xind = 1L,
  levs = levels.pd,
  keepTrees = TRUE,
  n.burn = 0L,
  n.samples = 6L,
  n.trees = 10L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 5L,
  pl = FALSE,
  verbose = FALSE
)

# the surface varies over the draws and over the levels: the defect returned a
# single value everywhere
expect_equal(dim(pd.translated$fd[[1L]]), c(6L, 3L))
expect_true(all(apply(pd.translated$fd[[1L]], 2L, sd) > 1e-8))
expect_true(diff(range(colMeans(pd.translated$fd[[1L]]))) > 1e-8)
expect_identical(pd.translated$fd, pd.named$fd)

# pd2bart shares the prologue and so is fixed with it
pd2.kept <- dbarts::pd2bart(
  x,
  y,
  xind = 1:2,
  levs = list(c(0.2, 0.8), c(0.2, 0.8)),
  n.burn = 0L,
  n.samples = 6L,
  n.trees = 10L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 5L,
  pl = FALSE,
  verbose = FALSE
)
expect_equal(dim(pd2.kept$fd), c(6L, 4L))
expect_true(all(apply(pd2.kept$fd, 2L, sd) > 1e-8))

# A sampler that keeps its trees is averaged at the draws it holds, which are
# fewer than its n.samples before it has run that many; with a variance forest
# the curve is that of the mean. One that keeps none draws n.samples itself.
samplerOf <- function(numColumns, keepTrees, ...) {
  dbarts::dbarts(
    x[, seq_len(numColumns)],
    y,
    ...,
    n.trees = 5L,
    seed = 5L,
    control = dbarts::dbartsControl(
      n.samples = 6L,
      n.chains = 2L,
      n.threads = 1L,
      verbose = FALSE,
      updateState = FALSE,
      keepTrees = keepTrees
    )
  )
}
grid.pd <- list(c(0.2, 0.8), c(0.3, 0.6, 0.9))
# two predictors are predicted over the grid at once, three averaged at each
# of its points
for (numColumns in 2:3) {
  for (variance in list(FALSE, ~x2)) {
    for (n.run in c(1L, 4L, 6L, 9L)) {
      sampler <- samplerOf(numColumns, TRUE, variance = variance)
      invisible(sampler$run(2L, n.run))
      n.held <- 2L * min(n.run, 6L)
      meanAt <- function(...) {
        at <- x[, seq_len(numColumns)]
        at[, seq_along(c(...))] <- rep(c(...), each = n)
        pred <- sampler$predict(at)
        colMeans(matrix(if (is.list(pred)) pred$mean else pred, n))
      }
      pd <- dbarts::pdbart(sampler, xind = 1:2, levs = grid.pd, pl = FALSE)
      expect_equal(dim(pd$fd[[2L]]), c(n.held, 3L))
      expect_equal(pd$fd[[1L]][, 2L], meanAt(0.8))
      pd2 <- dbarts::pd2bart(sampler, xind = 1:2, levs = grid.pd, pl = FALSE)
      expect_equal(dim(pd2$fd), c(n.held, 6L))
      expect_equal(pd2$fd[, 6L], meanAt(0.8, 0.9))
    }
    pd <- suppressWarnings(dbarts::pdbart(
      samplerOf(numColumns, FALSE, variance = variance),
      xind = 1:2,
      levs = grid.pd,
      pl = FALSE
    ))
    expect_equal(dim(pd$fd[[2L]]), c(12L, 3L))
  }
}

# so is a fit's, whose chains are kept apart where the fit keeps them so
frame.pd <- data.frame(x, y)
for (combineChains in c(TRUE, FALSE)) {
  fit <- dbarts::bart(
    y ~ x1 + x2,
    frame.pd,
    variance = ~x2,
    combineChains = combineChains,
    n.trees = 5L,
    n.samples = 4L,
    n.burn = 2L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 5L,
    verbose = FALSE,
    keepTrees = TRUE
  )
  # draws x values, the draws of the mean at the rows with the values set
  at <- transform(frame.pd, x1 = 0.8)
  onRows <- predict(fit, at, type = "bart", combineChains = TRUE)
  merged <- function(fd) {
    if (combineChains) fd else apply(aperm(fd, c(2L, 1L, 3L)), 3L, c)
  }
  pd <- dbarts::pdbart(fit, xind = "x1", levs = grid.pd[1L], pl = FALSE)
  expect_equal(merged(pd$fd[[1L]])[, 2L], rowMeans(onRows))
  at$x2 <- 0.9
  onRows <- predict(fit, at, type = "bart", combineChains = TRUE)
  pd2 <- dbarts::pd2bart(fit, xind = c("x1", "x2"), levs = grid.pd, pl = FALSE)
  expect_equal(merged(pd2$fd)[, 6L], rowMeans(onRows))
}
rm(frame.pd, combineChains, fit, at, onRows, merged)


for (key in grep("^tombstone\\.pd2?bart", ls(onceState), value = TRUE)) {
  onceState[[key]] <- if (key %in% savedKeys) savedState[[key]]
}
rm(n, x, y, levels.pd, pd.translated, pd.named, pd2.kept)
rm(samplerOf, grid.pd, numColumns, variance, n.run, sampler, n.held, meanAt)
rm(pd, pd2)
rm(key, onceState, savedKeys, savedState)
