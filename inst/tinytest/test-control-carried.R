# A control taken from a bart() fit or from a dbarts() sampler gives the next
# bart() call every run setting it holds, keepTrees included, whichever
# function made it: a sampler's own control carries no unwritten marks.
# update() on a fit re-reads its call, so it is unchanged.

if (!requireNamespace("survival", quietly = TRUE)) {
  exit_file("survival is not installed")
}
Surv <- survival::Surv

set.seed(43)
n <- 50L
df <- data.frame(a = runif(n), b = runif(n))
df$y <- df$a + rnorm(n, 0, 0.2)
df$t <- rexp(n, exp(df$a - 0.5))
df$s <- rbinom(n, 1L, 0.8)
x <- as.matrix(df[, c("a", "b")])

lines <- function(expr) length(utils::capture.output(invisible(expr)))
keeps <- function(fit) !is.null(fit$fit) && fit$fit$control@keepTrees

# ---- a dbarts() sampler's control ----

sampler <- dbarts::dbarts(
  x,
  df$y,
  n.trees = 5L,
  n.samples = 6L,
  control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L, seed = 7L)
)
expect_identical(sampler$control@n.burn, 200L)
expect_false(sampler$control@verbose)
carried <- function(...) {
  dbarts::bart(
    x,
    df$y,
    n.trees = 5L,
    keepSampler = TRUE,
    control = sampler$control,
    ...
  )
}
# its warm-up, its draw count and its printing, not bart()'s 500, 500 and TRUE
fromSampler <- carried()
expect_identical(fromSampler$fit$control@n.burn, 200L)
expect_identical(fromSampler$fit$control@n.samples, 6L)
expect_identical(lines(carried()), 0L)
# the draws of those settings written flat
expect_identical(
  fromSampler$yhat.train,
  dbarts::bart(
    x,
    df$y,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 200L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 7L,
    verbose = FALSE
  )$yhat.train
)
# its keepTrees = FALSE: a hazard fit given it keeps none
hazardFromSampler <- dbarts::bart(
  x,
  cbind(df$t, df$s),
  family = "hazard",
  n.trees = 5L,
  n.burn = 4L,
  keepSampler = TRUE,
  control = sampler$control
)
expect_false(keeps(hazardFromSampler))

# ---- a bart() fit's control ----

fitDefault <- function(...) {
  dbarts::bart(
    ...,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )
}
gaussianFit <- fitDefault(y ~ a + b, df, keepSampler = TRUE)
hazardFit <- fitDefault(Surv(t, s) ~ a + b, df, family = "hazard")
# the gaussian fit's keepTrees = FALSE, carried, keeps no hazard trees; the
# curves are refused, naming the fix
hazardFromGaussian <- fitDefault(
  Surv(t, s) ~ a + b,
  df,
  family = "hazard",
  keepSampler = TRUE,
  control = gaussianFit$fit$control
)
expect_false(keeps(hazardFromGaussian))
expect_error(
  dbarts::survivalProbabilities(hazardFromGaussian),
  "keepTrees = TRUE"
)
# the hazard fit's keepTrees = TRUE, carried, keeps a gaussian fit's
expect_true(keeps(fitDefault(
  y ~ a + b,
  df,
  control = hazardFit$fit$control
)))
# a flat argument still wins over a carried setting
expect_true(keeps(fitDefault(
  Surv(t, s) ~ a + b,
  df,
  family = "hazard",
  keepTrees = TRUE,
  control = gaussianFit$fit$control
)))

# ---- update() re-reads the call ----

# the stored formula's environment is not this file's, so Surv is named in full
expect_true(keeps(update(
  gaussianFit,
  survival::Surv(t, s) ~ a + b,
  family = "hazard"
)))
expect_false(keeps(update(hazardFit, y ~ a + b, family = "gaussian")))
