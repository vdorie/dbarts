# A sampler keeps the sum of its trees by adding and taking away, so an
# iteration at a far larger offset or response leaves rounding of that size in
# the sum. Every 100th iteration sums the trees again: from then on the fits
# reported are the trees' own, which predict sums afresh.

set.seed(1)
n <- 120L
x <- cbind(a = runif(n), b = runif(n))
y <- sin(6 * x[, 1L]) + rnorm(n, 0, 0.3)
far <- 1e16 * sin(seq_len(n))

newSampler <- function(storage) {
  dbarts::dbarts(
    x,
    y,
    n.trees = 10L,
    control = dbarts::dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 1L,
      n.burn = 0L,
      updateState = FALSE,
      verbose = FALSE,
      seed = 5L,
      storage = storage
    )
  )
}
# after n.burn iterations and one more, which is to be the sampler's 100th since
# it was made or its state set, or its 200th: a setter does not start the count
# again
gap <- function(sampler, n.burn) {
  fits <- sampler$run(n.burn, 1L)$train
  max(abs(as.vector(fits) - as.vector(sampler$predict(x))))
}

for (storage in c("double", "single")) {
  tolerance <- if (storage == "double") 1e-10 else 1e-4

  sampler <- newSampler(storage)
  invisible(sampler$run(50L, 1L))
  sampler$setOffset(far, updateScale = FALSE)
  invisible(sampler$run(0L, 1L))

  # saved while the offset is there, and put into another sampler
  sampler$storeState()
  restored <- newSampler(storage)
  restored$setState(sampler$state)

  sampler$setOffset(NULL, updateScale = FALSE)
  expect_true(gap(sampler, 47L) < tolerance, info = paste(storage, "offset"))
  expect_true(gap(restored, 99L) < tolerance, info = paste(storage, "restored"))

  sampler$setResponse(y + far, updateScale = FALSE)
  invisible(sampler$run(0L, 1L))
  sampler$setResponse(y, updateScale = FALSE)
  expect_true(gap(sampler, 98L) < tolerance, info = paste(storage, "response"))
}
