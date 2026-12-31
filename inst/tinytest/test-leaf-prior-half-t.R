# halfcauchy(scale), on a leaf prior's k or sd, and halft(df, scale), on its
# sd. A half-t of scale s on the sd is run as a prior on k of scale
# k.scale / s; at one degree of freedom that prior is the half-Cauchy on k.

set.seed(1L)
n <- 120L
x <- matrix(runif(n * 2L), n, 2L)
colnames(x) <- c("x1", "x2")
yg <- 3 * x[, 1L] + rnorm(n)
yb <- rbinom(n, 1L, pnorm(1.5 * (x[, 1L] - 0.5)))
halfcauchy <- dbartsPriors$halfcauchy
halft <- dbartsPriors$halft
chi <- dbartsPriors$chi
invchi <- dbartsPriors$invchi
normal <- dbartsPriors$normal
samplerOf <- function(leaf.prior, y = yb, verbose = FALSE, ...) {
  dbarts(
    x,
    y,
    leaf.prior = leaf.prior,
    control = dbartsControl(
      n.chains = 2L,
      n.threads = 1L,
      n.samples = 15L,
      n.burn = 10L,
      seed = 7L,
      verbose = verbose
    ),
    ...,
    n.trees = 20L
  )
}
drawsOf <- function(sampler, ...) sampler$run(...)[c("train", "k")]

# --- one prior in every spelling: k.scale is 3 on probit, so a scale of 1.5
# on the sd is one of 2 on k ---
halfCauchyDraws <- drawsOf(samplerOf(normal(k = halfcauchy(2))))
for (same in list(
  normal(k = halfcauchy()),
  normal(k = halfcauchy),
  normal(sd = halfcauchy(1.5)),
  normal(sd = halft(1, 1.5))
)) {
  expect_identical(drawsOf(samplerOf(same)), halfCauchyDraws)
}
halfTDraws <- drawsOf(samplerOf(normal(sd = halft(3, 1.5))))
for (other in list(
  normal(k = chi(1, 2)),
  normal(sd = halfcauchy(1)),
  normal(sd = halft(3, 1.5))
)) {
  expect_false(identical(drawsOf(samplerOf(other)), halfCauchyDraws))
}
expect_false(identical(
  drawsOf(samplerOf(normal(sd = invchi(3, 1.5)))),
  halfTDraws
))

# --- a prior written into a sampler is the one it runs: both ways between a
# half-t and a chi of the same df and scale, whose samplers start alike ---
for (pair in list(
  list(normal(k = halfcauchy(2)), normal(k = chi(1, 2))),
  list(normal(sd = halft(3, 1.5)), normal(sd = invchi(3, 1.5)))
)) {
  for (to in 1:2) {
    created <- samplerOf(pair[[to]])
    written <- samplerOf(pair[[3L - to]])
    written$setLeafPrior(pair[[to]])
    expect_identical(written$getLeafPrior(), created$getLeafPrior())
    remodeled <- samplerOf(pair[[3L - to]])
    remodeled$setModel(created$model)
    draws <- drawsOf(created)
    expect_identical(drawsOf(written), draws)
    expect_identical(drawsOf(remodeled), draws)
  }
}

# --- and in forests that share one drawn k ---
d <- data.frame(x, y = yb)
sharedOf <- function(leaf.prior) {
  dbarts(
    y ~ forest(x1, n.trees = 5L) + forest(x2, n.trees = 5L),
    d,
    family = "probit",
    leaf.prior = leaf.prior,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 15L,
      n.burn = 10L,
      seed = 7L,
      verbose = FALSE
    )
  )
}
sharedPriors <- list(normal(k = halfcauchy(2)), normal(k = chi(1, 2)))
sharedDraws <- lapply(sharedPriors, function(p) drawsOf(sharedOf(p)))
expect_false(identical(sharedDraws[[1L]], sharedDraws[[2L]]))
for (to in 1:2) {
  written <- sharedOf(sharedPriors[[3L - to]])
  written$setLeafPrior(sharedPriors[[to]])
  expect_identical(drawsOf(written), sharedDraws[[to]])
}

# --- a named sd keeps its meaning where the response moves, and a reloaded
# sampler runs under the prior it was saved with ---
moved <- samplerOf(normal(sd = halft(3, 1.5)), yg)
invisible(moved$run(0L, 5L))
moved$setResponse(10 * yg, updateScale = TRUE)
expect_identical(
  moved$getLeafPrior()$leaf.prior@prior.sd,
  halft(3, 1.5)
)
# and the engine draws the sd under it: given one state, a sampler moved to a
# response runs as one made on it, at a sigma held so that nothing else differs
heldOf <- function(y) {
  samplerOf(normal(sd = halft(3, 1.5)), y, family = gaussian(sigma = fixed(1)))
}
donor <- heldOf(10 * yg)
invisible(donor$run(0L, 5L))
donor$storeState()
moved <- heldOf(yg)
moved$setResponse(10 * yg, updateScale = TRUE)
made <- heldOf(10 * yg)
moved$setState(donor$state)
made$setState(donor$state)
expect_identical(drawsOf(moved), drawsOf(made))
saved <- samplerOf(normal(sd = halft(3, 1.5)))
invisible(saved$run(0L, 5L))
saved$storeState()
restored <- unserialize(serialize(saved, NULL))
expect_identical(
  restored$getLeafPrior()$leaf.prior@prior.sd,
  halft(3, 1.5)
)
# the reload starts its generators again, as a new sampler given the state does
continued <- lapply(list(halft(3, 1.5), invchi(3, 1.5)), function(prior.sd) {
  sampler <- samplerOf(normal(sd = prior.sd))
  sampler$setState(saved$state)
  drawsOf(sampler, 0L, 10L)
})
restoredDraws <- drawsOf(restored, 0L, 10L)
expect_identical(restoredDraws, continued[[1L]])
expect_false(identical(restoredDraws, continued[[2L]]))

# --- the prior itself: f(x), less its mean, is the sd, half-t, times a
# standard normal ---
for (df in c(1, 3)) {
  sampler <- samplerOf(normal(sd = halft(df, 1.5)), yg)
  draws <- sampler$samplePriorPredictive(
    x[1L, , drop = FALSE],
    n.samples = 2000L,
    type = "ev"
  )
  draws <- as.vector(draws) - sampler$getLeafPrior()$prior.mean
  below <- function(q) {
    vapply(
      q,
      function(q) {
        integrate(
          function(s) pnorm(q / (1.5 * s)) * 2 * dt(s, df),
          0,
          Inf,
          rel.tol = 1e-8
        )$value
      },
      0
    )
  }
  expect_true(ks.test(draws, below)$p.value > 0.001)
}

# --- what says which prior a sampler runs says the right one ---
summaryLines <- function(leaf.prior) {
  out <- capture.output(samplerOf(leaf.prior, verbose = TRUE))
  grep("^\tprior on", out, value = TRUE)
}
expect_identical(
  summaryLines(normal(k = halfcauchy(2.5))),
  "\tprior on k: half-Cauchy with 2.500000 scale"
)
expect_identical(
  summaryLines(normal(sd = halfcauchy(1.5))),
  "\tprior on the sd: half-Cauchy with 1.500000 scale"
)
expect_identical(
  summaryLines(normal(sd = halft(3, 1.5))),
  "\tprior on the sd: half-t with 3.000000 degrees of freedom and 1.500000 scale"
)
for (prior in list(
  normal(k = halfcauchy(2.5)),
  normal(sd = halfcauchy(1.5)),
  normal(sd = halft(3, 1.5))
)) {
  expect_identical(samplerOf(prior)$getLeafPrior()$leaf.prior, prior)
}
expect_identical(
  samplerOf(normal(k = halfcauchy()))$getLeafPrior()$leaf.prior,
  normal(k = halfcauchy(2))
)

lossesOf <- function(..., y = yb) {
  xbart(
    x,
    y,
    n.samples = 5L,
    n.reps = 2L,
    n.burn = c(5L, 5L),
    n.trees = 5L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE,
    drop = FALSE,
    ...
  )
}
cells <- function(...) {
  losses <- lossesOf(...)
  expect_true(all(is.finite(losses)))
  dimnames(losses)[[3L]]
}
expect_identical(
  cells(k = list(2, chi(), halfcauchy())),
  c("2", "chi(1.5, 2)", "halfcauchy(2)")
)
expect_identical(
  cells(sd = list(1, halft(3, 1.5), halfcauchy(1))),
  c("1", "halft(3, 1.5)", "halfcauchy(1)")
)
expect_identical(
  cells(leaf.prior = normal(sd = halfcauchy(1.5))),
  "halfcauchy(1.5)"
)
# a halft() with no cell of another kind before it, however it is stated, is the
# prior it says: at one degree of freedom, halfcauchy()'s losses
for (y in list(yg, yb)) {
  for (alone in list(
    function(prior) lossesOf(leaf.prior = normal(sd = prior), y = y),
    function(prior) lossesOf(sd = list(prior), y = y),
    function(prior) lossesOf(leaf.prior = linear("x1", sd = prior), y = y)
  )) {
    expect_true(all(is.finite(alone(halft(3, 1.5)))))
    expect_identical(
      as.vector(alone(halft(1, 1.5))),
      as.vector(alone(halfcauchy(1.5)))
    )
  }
}

# --- the refusals ---
for (prior in list(halft(3, 2), halft(1, 2))) {
  expect_error(
    normal(k = prior),
    paste0(
      "halft() is a prior on the sd, not on k; write ",
      "leaf.prior = normal(sd = halft(df, scale)), with scale in the units ",
      "of sd"
    ),
    fixed = TRUE
  )
}
expect_error(bart(x, yb, k = halft(3, 2)), "not on k")
expect_error(xbart(x, yb, k = list(2, halft(3, 2))), "not on k")
expect_error(
  normal(sd = halfcauchy()),
  "halfcauchy() needs a 'scale' on 'sd'",
  fixed = TRUE
)
expect_error(normal(sd = halfcauchy), "needs a 'scale' on 'sd'")
expect_error(xbart(x, yb, sd = list(halfcauchy())), "needs a 'scale' on 'sd'")
expect_error(halft(3), "halft() needs both 'df' and 'scale'", fixed = TRUE)
expect_error(halft(scale = 3), "needs both 'df' and 'scale'")
for (bad in list(0, -1, Inf, NA_real_, c(1, 2), "a")) {
  expect_error(halfcauchy(bad), "'scale' must be")
  expect_error(halft(3, bad), "'scale' must be")
  expect_error(halft(bad, 1), "'df' must be")
}
expect_error(
  samplerOf(normal(k = halfcauchy()), yg, monotone = c(x1 = 1)),
  "'k' hyperprior is not supported under a monotone"
)
expect_error(
  samplerOf(normal(sd = halft(3, 1)), yg, monotone = c(x1 = 1)),
  "'sd' hyperprior is not supported under a monotone"
)
expect_error(
  samplerOf(normal(k = halfcauchy()), factor(sample.int(3L, n, TRUE))),
  "multinomial"
)
expect_error(
  dbarts(y ~ forest(x1, sd = halfcauchy(2)), d),
  "'sd' must be a number, not halfcauchy()",
  fixed = TRUE
)
