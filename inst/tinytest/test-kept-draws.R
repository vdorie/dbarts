# A prediction from the trees a fit's sampler keeps goes by what the same draws
# hold beside them - the forests' coefficients, sigma and a family's own
# parameters - after $run() has put draws among the kept ones that the fit
# itself does not store. What the run returned says what those are.

source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

set.seed(41L)
n <- 60L
d <- data.frame(x = runif(n), z = runif(n, 1, 2))
rows <- data.frame(x = c(0.2, 0.5, 0.8), z = c(1.2, 1.5, 1.8))
numKept <- 8L
fitTo <- function(formula, ..., n.chains = 1L, n.samples = numKept) {
  suppressMessages(do.call(
    bart,
    list(
      formula,
      quote(d),
      ...,
      n.trees = 5L,
      n.samples = n.samples,
      n.burn = 5L,
      n.chains = n.chains,
      n.threads = n.chains,
      verbose = FALSE,
      keepTrees = TRUE,
      seed = 7L
    )
  ))
}
seeded <- function(expr) {
  set.seed(5L)
  expr
}
# several forests: at the training rows a prediction is the run's own fits,
# with chains merged and apart, and the fit's stored draws stay the fit's
d$y <- 3 * d$x * d$z + rnorm(n, 0, 0.2)
twoForests <- y ~ forest(x) + forest(x, basis = z)
trainOf <- function(run) matrix(aperm(run$train, c(2:3, 1L)), ncol = n)
for (combineChains in c(TRUE, FALSE)) {
  info <- paste("combineChains", combineChains)
  fit <- fitTo(twoForests, n.chains = 2L, combineChains = combineChains)
  normals <- (seeded(predict(fit, rows, type = "ppd", combineChains = TRUE)) -
    seeded(predict(fit, rows, type = "ev", combineChains = TRUE))) /
    if (combineChains) fit$sigma else as.vector(t(fit$sigma))
  stored <- predict(fit)
  expect_equal(predict(fit, d), stored, check.attributes = FALSE, info = info)
  fit$fit$setResponse(6 * d$x * d$z + rnorm(n, 0, 2))
  run <- fit$fit$run(20L, numKept)
  expect_equal(
    predict(fit, d, combineChains = TRUE),
    trainOf(run),
    check.attributes = FALSE,
    info = info
  )
  expect_identical(predict(fit), stored, info = info)

  # and the noise of a predictive draw is of that draw's sigma: the fit's own
  # call at the same seed gave the same normal draws
  center <- seeded(predict(fit, rows, type = "ev", combineChains = TRUE))
  noise <- seeded(predict(fit, rows, type = "ppd", combineChains = TRUE)) -
    center
  expect_equal(noise, normals * as.vector(run$sigma), info = info)

  # a copy, a reload and a state put on another sampler take them along
  given <- seeded(predict(fit, rows, type = "ppd"))
  other <- fit
  other$fit <- fit$fit$copy()
  expect_equal(seeded(predict(other, rows, type = "ppd")), given, info = info)
  invisible(other$fit$run(0L, 3L))
  fit$fit$storeState()
  other$fit$setState(fit$fit$state)
  expect_equal(seeded(predict(other, rows, type = "ppd")), given, info = info)
  expect_equal(
    seeded(predict(reloadOf(fit), rows, type = "ppd")),
    given,
    info = info
  )
}

# runs shorter than what is kept leave the newest draws, over the end of the
# store and round again
fit <- fitTo(twoForests)
made <- predict(fit)
for (m in c(3L, 1L, 6L, 2L, 11L)) {
  made <- rbind(made, t(fit$fit$run(0L, m)$train))
  expect_equal(
    predict(fit, d),
    made[nrow(made) - (numKept - 1L):0, ],
    check.attributes = FALSE,
    info = m
  )
}

# a forest of levels, whose coefficients a state puts on the sampler's own
# order of them
d$arm <- factor(rep(c("a", "b"), length.out = n))
d$y <- d$x * c(1, 6)[d$arm] + rnorm(n, 0, 0.2)
fit <- fitTo(y ~ forest(x) + forest(x, basis = arm))
run <- fit$fit$run(0L, numKept)
fit$fit$storeState()
d$arm <- factor(d$arm, levels = c("b", "a"))
taker <- fitTo(y ~ forest(x) + forest(x, basis = arm))
expect_true(taker$fit$setState(fit$fit$state))
expect_equal(predict(taker, d), t(run$train), check.attributes = FALSE)

# a state of more draws than the sampler it goes on keeps gives it the newest
d$y <- 3 * d$x * d$z + rnorm(n, 0, 0.2)
fit <- fitTo(twoForests)
run <- fit$fit$run(0L, numKept)
fit$fit$storeState()
taker <- fitTo(twoForests, n.samples = 3L)
expect_true(taker$fit$setState(fit$fit$state))
expect_equal(
  predict(taker, d),
  t(run$train)[numKept - 2:0, ],
  check.attributes = FALSE
)

# a state that does not say what its draws hold leaves the fit's own in use,
# not those of the draws it takes the place of
own <- predict(fit)
fit <- fitTo(twoForests)
fit$fit$storeState()
unsaid <- fit$fit$state
attr(unsaid, "keptDraws") <- NULL
invisible(fit$fit$run(0L, numKept))
expect_true(fit$fit$setState(unsaid))
expect_equal(predict(fit, d), own, check.attributes = FALSE)

# one forest: each family's own values, by hand from the trees' and the run's
rerun <- function(fit, response) {
  fit$setResponse(response)
  fit$run(20L, numKept)
}
latents <- function(fit) predict(fit, rows, type = "bart")
numValues <- numKept * nrow(rows)
center <- 2 * d$x

d$y <- center + rnorm(n, 0, 0.2)
fit <- fitTo(y ~ x)
run <- rerun(fit$fit, center + rnorm(n, 0, 2))
expect_equal(
  seeded(predict(fit, rows, type = "ppd")),
  latents(fit) + run$sigma * seeded(rnorm(numValues))
)
fit <- fitTo(y ~ x, family = quote(gaussian(sigma = fixed(0.2^2))))
fit$fit$setSigma(2)
run <- fit$fit$run(0L, 3L)
expect_equal(
  seeded(predict(fit, rows, type = "ppd")),
  latents(fit) + rep(c(0.2, 2), c(5L, 3L)) * seeded(rnorm(numValues))
)

fit <- fitTo(y ~ x, family = "student")
run <- rerun(fit$fit, center + 2 * rt(n, 3))
expect_equal(
  seeded(predict(fit, rows, type = "ppd")),
  latents(fit) + run$sigma * seeded(rt(numValues, run$resid.df))
)

d$y <- rnbinom(n, size = 50, mu = exp(center))
fit <- fitTo(y ~ x, family = "nbinom")
run <- rerun(fit$fit, as.double(rnbinom(n, size = 0.5, mu = exp(center))))
expect_equal(
  seeded(predict(fit, rows, type = "ppd")),
  latents(fit) *
    0 +
    seeded(rnbinom(numValues, size = run$shape, mu = predict(fit, rows)))
)

cut3 <- function(at) {
  factor(findInterval(center + rnorm(n), at) + 1L, 1:3, ordered = TRUE)
}
d$y <- cut3(c(0.5, 1))
fit <- fitTo(y ~ x, family = "ordinal")
run <- rerun(fit$fit, cut3(c(0.5, 3)))
expect_equal(
  predict(fit, rows)[,, 3L],
  pnorm(latents(fit) - run$thresholds[2L, ]),
  check.attributes = FALSE
)

d$y <- ifelse(d$x < 0.3, 0, exp(center + rnorm(n, 0, 0.2)))
fit <- fitTo(y ~ x, family = "hurdle.lognormal")
run <- rerun(fit$positive$fit, (center + rnorm(n, 0, 1.5))[d$y > 0])
expect_equal(
  predict(fit, rows),
  predict(fit$zero, rows) * exp(latents(fit$positive) + run$sigma^2 / 2),
  check.attributes = FALSE
)

if (requireNamespace("survival", quietly = TRUE)) {
  d$time <- exp(center + rnorm(n, 0, 0.2))
  d$status <- 1
  fit <- fitTo(survival::Surv(time, status) ~ x, family = "aft")
  run <- rerun(fit$fit, center + rnorm(n, 0, 2))
  survival <- pnorm((latents(fit) - 1) / run$sigma)
  expect_equal(
    drop(survivalProbabilities(fit, times = exp(1), newdata = rows)),
    survival,
    check.attributes = FALSE
  )
  curve <- pdbart(
    fit,
    xind = "x",
    levs = list(rows$x),
    times = exp(1),
    pl = FALSE
  )$fd
  expect_equal(drop(curve[[1L]]), survival, check.attributes = FALSE)
}
