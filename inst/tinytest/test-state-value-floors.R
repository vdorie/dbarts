# A state holds values no chain could run from only when edited or damaged:
# setState refuses one with a sigma that is not positive, a k that is
# negative, a response transform that is not finite, a generator whose index
# is out of range or whose bits are all zero, DART weights that weigh nothing
# where the forest may split, or ordinal cutpoints out of order, with the
# message every refusal gives and the sampler left as it was; a reload of one
# is refused the same way, not a crash; and a warm-start donor holding one is
# refused by its own message. The gamma memo the generator block carries is
# a cache and is recomputed on the way in.

set.seed(20261106L)
n <- 80L
x <- matrix(runif(n * 3L), n, 3L, dimnames = list(NULL, c("x1", "x2", "x3")))
y <- x[, 1L] + 2 * x[, 2L] + rnorm(n, 0, 0.2)
df <- data.frame(x, y = y)
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  updateState = FALSE
)
make <- function(...) {
  dbarts(y ~ x1 + x2 + x3, df, n.trees = 5L, control = control, ...)
}
refused <- "state is not consistent with this sampler"

# two copies of one sampler continue it identically; the one handed an
# edited state refuses it and runs as the other does
sampler <- make(leaf.prior = normal(chi(1.5, 2)))
invisible(sampler$run(20L, 5L))
sampler$storeState()
own <- sampler$state
expect_true(is.finite(own[[1L]]$forests[[1L]]$k))
edits <- list(
  "sigma 0" = function(s) {
    s[[1L]]$sigma <- 0
    s
  },
  "sigma -1" = function(s) {
    s[[1L]]$sigma <- -1
    s
  },
  "sigma Inf" = function(s) {
    s[[1L]]$sigma <- Inf
    s
  },
  "k -1" = function(s) {
    s[[1L]]$forests[[1L]]$k <- -1
    s
  },
  "fit.scale NA" = function(s) {
    s[[1L]]$fit.scale[1L] <- NA_real_
    s
  },
  "fit.scale Inf" = function(s) {
    s[[1L]]$fit.scale[2L] <- Inf
    s
  },
  "rng index -1" = function(s) {
    s[[1L]]$rng.state[1L] <- -1L
    s
  },
  "rng index -100000" = function(s) {
    s[[1L]]$rng.state[1L] <- -100000L
    s
  },
  "rng index NA" = function(s) {
    s[[1L]]$rng.state[1L] <- NA_integer_
    s
  },
  "rng index N + 1" = function(s) {
    s[[1L]]$rng.state[1L] <- 625L
    s
  },
  "rng state all zero" = function(s) {
    s[[1L]]$rng.state[2L:625L] <- 0L
    s
  }
)
for (edit in names(edits)) {
  edited <- edits[[edit]](own)
  a <- sampler$copy()
  b <- sampler$copy()
  expect_error(a$setState(edited), refused, info = edit)
  expect_error(a$setState(edited, forceUpdate = TRUE), refused, info = edit)
  expect_identical(a$run(0L, 2L), b$run(0L, 2L), info = edit)
}

# the generator's index at its ends, and the sampler's own sigma, install
for (index in c(0L, 624L)) {
  edited <- own
  edited[[1L]]$rng.state[1L] <- index
  expect_true(sampler$copy()$setState(edited), info = index)
}

# the gamma memo after the generator is recomputed from the shapes it
# records: a constant edited under its shape installs as it was stored, and
# the chain runs as an unedited one does
memo <- readBin(
  writeBin(own[[1L]]$rng.state[626L:643L], raw()),
  "double",
  n = 9L
)
expect_true(memo[1L] >= 1 && memo[4L] == memo[1L] - 0.5)
edited <- own
edited[[1L]]$rng.state[632L:633L] <- readBin(
  writeBin(NaN, raw()),
  "integer",
  n = 2L
)
a <- sampler$copy()
b <- sampler$copy()
expect_true(a$setState(edited))
a$storeState()
expect_identical(a$state[[1L]]$rng.state, own[[1L]]$rng.state)
run.a <- a$run(0L, 3L)
expect_identical(run.a, b$run(0L, 3L))
expect_true(all(is.finite(run.a$sigma)))

# a reload of an edited state is refused when the engine is re-created
reloaded <- sampler$copy()
reloaded$state <- edits[["sigma 0"]](own)
stateFile <- tempfile(fileext = ".rds")
saveRDS(reloaded, stateFile)
reloaded <- readRDS(stateFile)
unlink(stateFile)
expect_error(reloaded$run(0L, 1L), refused)

# a warm-start donor holding such a value is refused by name, in both forms
donorRefused <- paste(
  "warm-start donor holds a value this sampler cannot run from"
)
donorEdits <- c(
  "sigma 0",
  "k -1",
  "fit.scale Inf"
)
for (edit in donorEdits) {
  recipient <- sampler$copy()
  donor <- edits[[edit]](own)
  expect_error(recipient$installTrees(donor), donorRefused, info = edit)
  expect_error(
    recipient$installTrees(donor, forceUpdate = TRUE),
    donorRefused,
    info = edit
  )
}

# a k of NaN is absent, as a state of a sampler holding k fixed records it:
# the sampler keeps its own k and runs as an unedited copy does
absent <- own
absent[[1L]]$forests[[1L]]$k <- NaN
a <- sampler$copy()
b <- sampler$copy()
expect_true(a$setState(absent))
expect_identical(a$run(0L, 2L), b$run(0L, 2L))

# k = Inf installs under any prior (below for a finite scale), and a sweep from
# it holds every tree at 0. Under an infinite scale k's conditional given those
# leaves has no finite draw, so k stays and the fit is one constant
flat <- make(leaf.prior = normal(chi(1.5, Inf)))
invisible(flat$run(5L, 1L))
flat$storeState()
infinite <- flat$state
infinite[[1L]]$forests[[1L]]$k <- Inf
expect_true(flat$copy()$installTrees(infinite))
stuck <- flat$copy()
expect_true(stuck$setState(infinite))
# the run warns, once, that k grew without bound
warned <- 0L
run <- withCallingHandlers(
  stuck$run(0L, 3L),
  dbartsKDivergenceWarning = function(w) {
    warned <<- warned + 1L
    invokeRestart("muffleWarning")
  }
)
expect_identical(warned, 1L)
expect_identical(run$k, rep(Inf, 3L))
expect_equal(as.vector(run$train), rep(mean(range(y)), 3L * n))

# that sampler, diverged under chi(1.5, Inf), warm-starts a fit under
# chi(1.5, 2), whose first sweep draws k off infinity
fit <- bart(
  y ~ x1 + x2 + x3,
  df,
  k = chi(1.5, 2),
  n.trees = 5L,
  n.samples = 3L,
  n.burn = 0L,
  n.chains = 1L,
  n.threads = 1L,
  warm.start = stuck,
  verbose = FALSE,
  seed = 1L
)
expect_true(
  all(is.finite(fit$k) & fit$k > 0),
  info = paste(fit$k, collapse = " ")
)

# k = 0 is what a draw reaches where the prior's rate term overflows: the
# sampler's own state installs, a copy and a reload run from it, and it
# warm-starts another such sampler
tiny <- make(leaf.prior = normal(chi(1.5, 1e-160)))
invisible(tiny$run(20L, 5L))
tiny$storeState()
zero <- tiny$state
expect_identical(zero[[1L]]$forests[[1L]]$k, 0)
expect_true(tiny$setState(zero))
expect_true(all(is.finite(tiny$copy()$run(0L, 2L)$train)))
stateFile <- tempfile(fileext = ".rds")
saveRDS(tiny, stateFile)
reloaded <- readRDS(stateFile)
unlink(stateFile)
expect_true(all(is.finite(reloaded$run(0L, 2L)$train)))
expect_true(make(leaf.prior = normal(chi(1.5, 1e-160)))$installTrees(zero))

# DART on two of three columns: weights that are negative, missing or all zero
# are refused, a column the forest may not split on holds anything, and a weight
# of 0 where it may split is not clean (declined, forced started fresh)
restricted <- make(forests = list(forest(x1 + x2)), split.probs = dart())
invisible(restricted$run(20L, 1L))
restricted$storeState()
dart.own <- restricted$state
expect_identical(dart.own[[1L]]$dart.probabilities[3L], 0)
for (weights in list(c(-5, 1, 0), c(NA, 1, 0), c(0, 0, 0))) {
  edited <- dart.own
  edited[[1L]]$dart.probabilities <- weights
  expect_error(
    restricted$copy()$setState(edited),
    refused,
    info = paste(weights, collapse = " ")
  )
}
zeroed <- dart.own
zeroed[[1L]]$dart.probabilities <- c(0, 1, 0)
expect_false(restricted$copy()$setState(zeroed))
fresh <- restricted$copy()
fresh$setState(zeroed, forceUpdate = TRUE)
expect_identical(fresh$state[[1L]]$dart.probabilities, c(0.5, 0.5, 0))
for (alpha in c(0, -1, Inf)) {
  edited <- dart.own
  edited[[1L]]$dart.alpha <- alpha
  expect_error(restricted$copy()$setState(edited), refused, info = alpha)
}
edited <- dart.own
edited[[1L]]$dart.probabilities <- c(0.25, 0.25, 0.5)
expect_true(restricted$copy()$setState(edited))

# those weights, the forest's own, warm-start a forest on every column with
# its own weights started fresh
everywhere <- make(split.probs = dart())
invisible(everywhere$run(5L, 1L))
expect_true(everywhere$installTrees(dart.own))
expect_identical(everywhere$state[[1L]]$dart.probabilities, rep(1 / 3, 3L))
expect_true(all(is.finite(everywhere$run(0L, 2L)$sigma)))

# ordinal cutpoints: the first 0, each above the one before, all finite
y.ordinal <- as.double(cut(
  y,
  quantile(y, c(0, 0.3, 0.6, 1)),
  include.lowest = TRUE
))
ordinal <- dbarts(
  x,
  y.ordinal,
  family = "ordinal",
  n.trees = 5L,
  control = control
)
invisible(ordinal$run(20L, 1L))
ordinal$storeState()
ordinal.own <- ordinal$state
gamma <- ordinal.own[[1L]]$thresholds
expect_identical(length(gamma), 2L)
expect_identical(gamma[1L], 0)
broken <- list(
  c(0.1, gamma[2L]),
  c(0, 0),
  c(0, -gamma[2L]),
  c(0, NA),
  c(0, Inf)
)
for (thresholds in broken) {
  edited <- ordinal.own
  edited[[1L]]$thresholds <- thresholds
  expect_error(
    ordinal$copy()$setState(edited),
    refused,
    info = paste(thresholds, collapse = " ")
  )
}
expect_true(ordinal$copy()$setState(ordinal.own))

# leaves fit to a huge offset under an ordinary prior drive their sum of
# squares past the largest double, and the fit stops rather than write k = 0
set.seed(1L)
y.binary <- rbinom(30L, 1L, 0.5)
offset <- dbarts(
  x[1L:30L, ],
  y.binary,
  family = "logistic",
  offset = rep(1e154, 30L),
  n.trees = 5L,
  control = control
)
expect_error(offset$run(0L, 30L), "k cannot be drawn")

# a k of 0 or Inf installs under any prior, at setState on one forest, one
# probit forest and two probit forests that share one k, and as a warm-start
# donor on one forest (installTrees takes no sampler of several forests), the
# chain running on from it with its next k positive and finite: from Inf a
# sweep holds every tree at 0, and under a finite scale k's conditional given
# those leaves is proper
df.binary <- data.frame(x, y = as.double(y > median(y)))
forms <- list(
  "one forest" = function(nu) make(leaf.prior = normal(chi(nu, 2))),
  "one probit forest" = function(nu) {
    dbarts(
      y ~ x1 + x2 + x3,
      df.binary,
      family = "probit",
      n.trees = 5L,
      control = control,
      leaf.prior = normal(chi(nu, 2))
    )
  },
  "two probit forests" = function(nu) {
    dbarts(
      y ~ forest(x1) + forest(x2 + x3),
      df.binary,
      family = "probit",
      n.trees = 5L,
      control = control,
      leaf.prior = normal(chi(nu, 2))
    )
  }
)
for (form in names(forms)) {
  for (nu in c(1.5, 0.5)) {
    ordinary <- forms[[form]](nu)
    invisible(ordinary$run(5L, 1L))
    ordinary$storeState()
    for (value in c(0, Inf)) {
      info <- paste(form, nu, value)
      edited <- ordinary$state
      for (f in seq_along(edited[[1L]]$forests)) {
        edited[[1L]]$forests[[f]]$k <- value
      }
      if (form == "one forest") {
        expect_true(forms[[form]](nu)$installTrees(edited), info = info)
      }
      expect_true(ordinary$setState(edited), info = info)
      after <- ordinary$run(0L, 2L)
      expect_true(all(after$k > 0 & is.finite(after$k)), info = info)
      expect_true(all(is.finite(after$train)), info = info)
    }
  }
}

# the leaf prior has infinite variance at k = 0, so a draw of leaf values from
# it is refused there, before anything is drawn, and the chain runs on from the
# state it held; samplePriorPredictive, whose k draws can be 0, keeps drawing
# on its own copy
for (leaf in c("normal", "gp")) {
  held <- make(
    leaf.prior = if (leaf == "gp") {
      gp("x1", k = chi(1.5, 2))
    } else {
      normal(chi(1.5, 2))
    }
  )
  invisible(held$run(5L, 1L))
  held$storeState()
  zero <- held$state
  zero[[1L]]$forests[[1L]]$k <- 0
  expect_true(held$setState(zero), info = leaf)
  # a gp leaf's values are functions, which getTrees does not show, so the
  # leaves held are compared by what they predict
  fits <- held$predict(x)
  expect_error(
    held$sampleLeafParametersFromPrior(),
    "cannot draw leaf values from their prior when k is 0",
    fixed = TRUE,
    info = leaf
  )
  expect_identical(held$predict(x), fits, info = leaf)
  after <- held$run(0L, 2L)
  expect_true(all(after$k > 0 & is.finite(after$train)), info = leaf)
  # at k = Inf the leaf prior is a point mass at 0, so the draw is made and
  # the sampler then predicts the center of the response's range
  infinite <- zero
  infinite[[1L]]$forests[[1L]]$k <- Inf
  expect_true(held$setState(infinite), info = leaf)
  held$sampleLeafParametersFromPrior()
  expect_equal(as.vector(held$predict(x)), rep(mean(range(y)), n), info = leaf)
}
# a gp leaf at k = Inf, on rows with weight and rows without, draws every
# leaf as 0: under an infinite scale k stays at Inf and the fit is the center
# of the response's range, and under a finite scale k moves off on the first
# sweep
weighted <- rep(c(0, 1, 1, 1), length.out = n)
for (scale in c(Inf, 2)) {
  gpLeaf <- make(weights = weighted, leaf.prior = gp("x1", k = chi(1.5, scale)))
  invisible(gpLeaf$run(5L, 1L))
  gpLeaf$storeState()
  edited <- gpLeaf$state
  edited[[1L]]$forests[[1L]]$k <- Inf
  expect_true(gpLeaf$setState(edited), info = scale)
  # under the infinite scale the run warns, once, that k grew without bound
  warned <- 0L
  run <- withCallingHandlers(
    gpLeaf$run(0L, 3L),
    dbartsKDivergenceWarning = function(w) {
      warned <<- warned + 1L
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(warned, if (is.finite(scale)) 0L else 1L, info = scale)
  expect_equal(as.vector(run$train[, 1L]), rep(mean(range(y)), n), info = scale)
  if (is.finite(scale)) {
    expect_true(all(is.finite(run$k) & is.finite(run$train)), info = scale)
  } else {
    expect_identical(run$k, rep(Inf, 3L))
    expect_equal(as.vector(run$train), rep(mean(range(y)), 3L * n))
  }
}
# k is 0 in one chain of two, in the forest that draws k, standing second
z <- rbinom(n, 1L, 0.5)
twoForests <- dbarts(
  x,
  y + z,
  forests = list(
    dbartsForests$forest(basis = ~ factor(z)),
    dbartsForests$forest()
  ),
  control = dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 1L,
    updateState = FALSE
  ),
  n.trees = 5L,
  leaf.prior = normal(chi(1.5, 2))
)
invisible(twoForests$run(3L, 1L))
twoForests$storeState()
zero <- twoForests$state
zero[[2L]]$forests[[2L]]$k <- 0
expect_true(twoForests$setState(zero))
trees <- twoForests$getTrees()
expect_error(
  twoForests$sampleLeafParametersFromPrior(),
  "cannot draw leaf values from their prior when k is 0",
  fixed = TRUE
)
expect_identical(twoForests$getTrees(), trees)
predictive <- samplePriorPredictive(
  make(leaf.prior = normal(chi(0.001, 2))),
  n.samples = 5L
)
expect_identical(dim(predictive), c(5L, n))
# a k drawn as 0 gives that draw infinite leaves, the limit
expect_true(any(!is.finite(predictive)))
