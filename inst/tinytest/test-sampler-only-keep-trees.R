# A sampler returned unrun keeps no trees unless keepTrees = TRUE is written,
# and a written TRUE is kept whatever n.burn is: through bart(samplerOnly =
# TRUE), flat or on a control, and through bartBT(sampleronly = TRUE,
# keeptrees = TRUE). The family's default (a hazard fit keeps its trees) is a
# fit's alone.

set.seed(21)
n <- 60L
x <- cbind(a = runif(n), b = rnorm(n))
times <- rexp(n, exp(x[, "a"] - 0.5))
status <- rbinom(n, 1L, 0.8)
y <- x[, "b"] + rnorm(n)

samplerOnly <- function(...) {
  dbarts::bart(
    ...,
    n.trees = 5L,
    n.samples = 6L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE,
    samplerOnly = TRUE
  )
}
# the draws a sampler keeps trees for: its predictions at its own training
# rows hold one column per kept draw, and one where it keeps none
replayed <- function(sampler) {
  sampler$sampleTreesFromPrior()
  sampler$run(0L, 3L)
  ncol(as.matrix(sampler$predict(dbarts:::dataPredictors(sampler$data))))
}

# unwritten, none is kept, a hazard sampler's included, whatever n.burn is
for (burn in c(0L, 20L, 500L)) {
  hazardSampler <- samplerOnly(
    x,
    cbind(times, status),
    family = "hazard",
    n.burn = burn
  )
  expect_false(hazardSampler$control@keepTrees)
  expect_identical(replayed(hazardSampler), 1L)
}
expect_false(samplerOnly(x, y, n.burn = 0L)$control@keepTrees)

# written, it is kept whatever n.burn is (500 is the default)
for (burn in c(0L, 20L, 500L)) {
  for (family in c("gaussian", "hazard")) {
    response <- if (family == "hazard") cbind(times, status) else y
    sampler <- samplerOnly(
      x,
      response,
      family = family,
      n.burn = burn,
      keepTrees = TRUE
    )
    expect_true(sampler$control@keepTrees)
    expect_identical(replayed(sampler), 3L)
  }
}
probitSampler <- samplerOnly(
  x,
  status,
  family = "probit",
  n.burn = 20L,
  keepTrees = TRUE
)
expect_true(probitSampler$control@keepTrees)
# a control that keeps trees speaks for the sampler too
controlSampler <- samplerOnly(
  x,
  y,
  n.burn = 20L,
  control = dbarts::dbartsControl(keepTrees = TRUE)
)
expect_true(controlSampler$control@keepTrees)
expect_identical(replayed(controlSampler), 3L)

# keeping the trees moves no draw
draws <- function(keepTrees) {
  sampler <- samplerOnly(x, y, n.burn = 20L, keepTrees = keepTrees)
  sampler$sampleTreesFromPrior()
  sampler$run(0L, 4L)
}
withTrees <- draws(TRUE)
withoutTrees <- draws(FALSE)
expect_identical(withTrees$train, withoutTrees$train)
expect_identical(withTrees$sigma, withoutTrees$sigma)

# bartBT: keeptrees = TRUE is kept whatever nskip is
bayesTreeSampler <- function(...) {
  dbarts::bartBT(
    x,
    y,
    ntree = 5L,
    ndpost = 6L,
    nchain = 1L,
    nthread = 1L,
    seed = 3L,
    verbose = FALSE,
    sampleronly = TRUE,
    ...
  )
}
for (skip in c(0L, 20L, 100L)) {
  kept <- bayesTreeSampler(keeptrees = TRUE, nskip = skip)
  expect_true(kept$control@keepTrees)
  expect_identical(replayed(kept), 3L)
}
expect_false(bayesTreeSampler(nskip = 20L)$control@keepTrees)
expect_false(bayesTreeSampler(nskip = 0L)$control@keepTrees)
