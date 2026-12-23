# The count cap. A logistic count weight and a fixed negative-binomial shape
# cost one Polya-Gamma draw per unit per row per sweep, so both are refused
# above 1e6, the bound a negative-binomial response already carries, on every
# surface that takes them, as is a multinomial count row totaling more
# trials; the bound itself is in. The interrupt inside a sweep's draws cannot
# be simulated here without racing the run's 100 ms poll throttle, so
# tests/cpp drives it with an injected cancel.

set.seed(5309L, sample.kind = "Rejection")
n <- 20L
x <- matrix(runif(n), n)
y <- as.double(rbinom(n, 1L, 0.5))
counts <- as.double(rpois(n, 3))
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 17L
)
atCap <- replace(rep(1, n), 1L, 1e6)
overCap <- replace(rep(1, n), 1L, 1e6 + 1)
# every cap refusal names its entry, the family, the argument and the cap
refusal <- function(caller, family, what) {
  sprintf(
    "%s: family \"%s\" requires %s no larger than 1000000",
    caller,
    family,
    what
  )
}
weightRefusal <- function(caller) refusal(caller, "logistic", "'weights'")

# --- logistic weights: creation, $setWeights, $setData ---
expect_error(
  dbarts(
    x,
    y,
    weights = overCap,
    family = "logistic",
    control = control,
    n.trees = 5L
  ),
  weightRefusal("sampler creation"),
  fixed = TRUE
)
sampler <- dbarts(
  x,
  y,
  weights = atCap,
  family = "logistic",
  control = control,
  n.trees = 5L
)
expect_identical(model.weights(model.frame(sampler$data)), atCap)
expect_error(
  sampler$setWeights(overCap),
  weightRefusal("$setWeights"),
  fixed = TRUE
)
sampler$setWeights(atCap)
expect_error(
  sampler$setData(dbartsData(x, y, weights = overCap)),
  weightRefusal("$setData"),
  fixed = TRUE
)
sampler$setData(dbartsData(x, y, weights = atCap))
expect_identical(model.weights(model.frame(sampler$data)), atCap)

# --- a fixed nbinom shape at creation; a drawn one at a state install ---
expect_error(
  dbarts(
    x,
    counts,
    family = nbinom(shape = 1e6 + 1),
    control = control,
    n.trees = 5L
  ),
  refusal("sampler creation", "nbinom", "a fixed 'shape'"),
  fixed = TRUE
)
fixed <- dbarts(
  x,
  counts,
  family = nbinom(shape = 1e6),
  control = control,
  n.trees = 5L
)
expect_equal(fixed$getShape(), 1e6)

drawn <- dbarts(
  x,
  counts,
  family = "nbinom",
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = TRUE,
    seed = 17L
  ),
  n.trees = 5L
)
invisible(drawn$run(5L, 1L))
state <- drawn$state
state[[1L]]$shape <- 1e6
drawn$setState(state)
expect_equal(drawn$getShape(), 1e6)
state[[1L]]$shape <- 1e6 + 1
expect_error(drawn$setState(state), "not consistent with this sampler")

# --- the augmentation helpers take the same cap, though they build no count
# histogram: dbartsDrawLatents for the time its draws take, and
# dbartsWorkingResponse held to its bound ---
helperReasons <- c(
  dbartsDrawLatents = "; the time a row's latent takes to draw grows with it",
  dbartsWorkingResponse = ", as dbartsDrawLatents does"
)
helperRefusal <- function(caller, family, what) {
  paste0(refusal(caller, family, what), helperReasons[[caller]])
}
for (caller in c("dbartsDrawLatents", "dbartsWorkingResponse")) {
  helper <- get(caller)
  expect_error(
    helper("logistic", 1, 1, weights = 1e6 + 1),
    helperRefusal(caller, "logistic", "'weights'"),
    fixed = TRUE
  )
  expect_error(
    helper("nbinom", 1, 2, shape = 1e6 + 1),
    helperRefusal(caller, "nbinom", "'shape'"),
    fixed = TRUE
  )
  expect_error(
    helper("nbinom", c(1, 1), c(2, 1e6 + 1), shape = 2),
    helperRefusal(caller, "nbinom", "counts"),
    fixed = TRUE
  )
}
expect_true(dbartsDrawLatents("logistic", 0, 1, weights = 1e6) > 0)
expect_true(dbartsDrawLatents("nbinom", 0, 2, shape = 1e6) > 0)

# --- multinomial: a count row's trial total, at creation and $setResponse ---
trialRefusal <- function(caller) {
  refusal(caller, "multinomial", "'counts' row totals")
}
mnCounts <- function(first) {
  counts <- matrix(1L, n, 3L)
  counts[1L, ] <- as.integer(first)
  counts
}
atTrialCap <- mnCounts(c(1e6 - 2, 1, 1))
overTrialCap <- mnCounts(c(1e6 - 1, 1, 1))
mnControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = TRUE,
  seed = 17L
)
expect_error(
  dbarts(
    dbartsData(x, counts = overTrialCap),
    family = "multinomial",
    control = mnControl,
    n.trees = 5L
  ),
  trialRefusal("sampler creation"),
  fixed = TRUE
)
expect_error(
  bart(
    x,
    overTrialCap,
    family = "multinomial",
    control = mnControl,
    n.trees = 5L
  ),
  trialRefusal("sampler creation"),
  fixed = TRUE
)
multinomial <- dbarts(
  dbartsData(x, counts = atTrialCap),
  family = "multinomial",
  control = mnControl,
  n.trees = 5L
)
expect_error(
  multinomial$setResponse(overTrialCap),
  trialRefusal("$setResponse"),
  fixed = TRUE
)
expect_identical(dbarts:::dataCounts(multinomial$data), atTrialCap)
multinomial$setResponse(atTrialCap)
# the totals are read with the weights at creation, ahead of the chains' seeds:
# a refusal leaves R's stream where it was
set.seed(1)
unmoved <- runif(1)
set.seed(1)
expect_error(
  dbarts(
    dbartsData(x, counts = atTrialCap, weights = rep(2, n)),
    family = "multinomial",
    control = dbartsControl(n.chains = 1L, n.threads = 1L),
    n.trees = 5L
  ),
  refusal(
    "sampler creation",
    "multinomial",
    "'weights' times the 'counts' row totals"
  ),
  fixed = TRUE
)
expect_identical(runif(1), unmoved)
