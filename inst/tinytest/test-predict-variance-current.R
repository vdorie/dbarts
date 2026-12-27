# $predict on a sampler with a variance forest returns the means and the
# variances from its current trees too, when it keeps none: the same list a
# sampler with kept trees returns, without the axis of draws, and the values of
# that sampler's last draw.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(31, sample.kind = "Rejection")
n <- 120L
x <- cbind(a = runif(n), b = runif(n), c = rnorm(n))
x[seq.int(5L, n, by = 11L), "c"] <- NA
y <- x[, "a"] + (0.2 + x[, "b"]) * rnorm(n)
# rows of its own, one missing where training rows are
x.new <- cbind(a = runif(25L), b = runif(25L), c = rnorm(25L))
x.new[3L, "c"] <- NA

numDraws <- 6L
buildSampler <- function(keepTrees, n.chains) {
  sampler <- dbarts(
    x,
    y,
    variance = varianceForest(n.trees = 5L),
    n.trees = 10L,
    control = dbartsControl(
      n.chains = n.chains,
      n.threads = 1L,
      n.samples = numDraws,
      n.burn = 0L,
      keepTrees = keepTrees,
      updateState = FALSE,
      seed = 12L
    )
  )
  sampler$run(10L, numDraws)
  sampler
}

for (n.chains in 1:2) {
  current <- buildSampler(FALSE, n.chains)
  kept <- buildSampler(TRUE, n.chains)
  for (n.threads in 1:2) {
    info <- paste(n.chains, "chains,", n.threads, "threads")
    fromCurrent <- current$predict(x.new, n.threads = n.threads)
    fromKept <- kept$predict(x.new, n.threads = n.threads)

    expect_identical(names(fromCurrent), c("mean", "variance"), info = info)
    expect_identical(names(fromKept), names(fromCurrent), info = info)
    for (part in c("mean", "variance")) {
      lastDraw <- if (n.chains > 1L) {
        fromKept[[part]][, numDraws, ]
      } else {
        fromKept[[part]][, numDraws]
      }
      expect_equal(
        fromCurrent[[part]],
        lastDraw,
        tolerance = 1e-12,
        info = paste(info, part)
      )
    }
    expect_true(all(fromCurrent$variance > 0), info = info)
    expect_true(
      length(unique(as.vector(fromCurrent$variance))) > 1L,
      info = info
    )
  }

  # a save and a load keep each chain's own trees of either kind
  kept$storeState()
  expect_identical(reloadOf(kept)$predict(x.new), fromKept, info = info)

  # an offset moves the means and leaves the variances
  shifted <- current$predict(x.new, rep_len(2, nrow(x.new)))
  expect_equal(shifted$mean, fromCurrent$mean + 2, info = info)
  expect_identical(shifted$variance, fromCurrent$variance, info = info)
}

# the trees are the ones the sampler holds when asked
before <- current$predict(x.new)
current$sampleVarianceForestFromPrior()
after <- current$predict(x.new)
expect_identical(after$mean, before$mean)
expect_true(!identical(after$variance, before$variance))

# a sampler without a variance forest returns the means alone
plain <- dbarts(
  x,
  y,
  n.trees = 10L,
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = numDraws,
    n.burn = 0L,
    updateState = FALSE,
    seed = 12L
  )
)
plain$run(0L, 1L)
expect_true(is.numeric(plain$predict(x.new)))
