# A loop that draws the basis of a forest: a sampler of several forests predicts
# at new rows from its current trees and the basis in force, whose formula is
# read in the sampler's data and then where it was written.

source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

set.seed(12L)
n <- 60L
d <- data.frame(x1 = rnorm(n), x2 = runif(n, 1, 2), o = rnorm(n, 0, 0.3))
d$g <- factor(rep(c("a", "b"), length.out = n))
d$z <- rep(0:1, n / 2L)
d$y <- d$x1 * d$x2^2 + d$o + rnorm(n, 0, 0.2)
d$b <- as.integer(d$y > 0)
some <- c(9L, 3L, 3L, 40L)

samplerOf <- function(..., keepTrees = FALSE, n.samples = 1L) {
  control <- dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.samples = n.samples,
    keepTrees = keepTrees,
    updateState = FALSE,
    seed = 5L
  )
  dbarts(..., control = control, n.trees = 8L, verbose = FALSE)
}
# the last draw of a run at the training rows, rows x chains
lastDraw <- function(x) {
  x <- array(x, c(dim(x)[1L], length(x) %/% (2L * dim(x)[1L]), 2L))
  x[, dim(x)[2L], ]
}
atRows <- function(x) matrix(x, ncol = 2L)

# each family's loop: the values drawn for k do not matter here, only that each
# step's is another
for (family in c("gaussian", "probit", "logistic")) {
  for (keepTrees in c(FALSE, TRUE)) {
    info <- paste(family, if (keepTrees) "trees kept")
    formula <- y ~ forest(x1) + forest(x1 + x2, basis = I(x2^k)) + offset(o)
    if (family != "gaussian") {
      formula[[2L]] <- quote(b)
    }
    k <- 1
    s <- samplerOf(formula, d, family = family, keepTrees = keepTrees)
    # the same loop with no name read in the data
    outside <- samplerOf(formula, d, family = family, keepTrees = keepTrees)
    invisible(s$run(10L, 1L))
    invisible(outside$run(10L, 1L))
    gap <- numeric()
    same <- TRUE
    for (i in seq_len(30L)) {
      k <- 1 + i / 15
      proposed <- s$predict(
        d[some, ],
        d$o[some],
        bases = list(NULL, d$x2[some]^k),
        current = TRUE
      )
      s$setForestBasis(2L, ~ I(x2^k))
      outside$setForestBasis(2L, ~ I(d$x2^k))
      inForce <- s$predict(d[some, ], d$o[some], current = TRUE)
      same <- same && identical(inForce, proposed)
      r <- s$run(0L, 1L)
      same <- same && identical(r$train, outside$run(0L, 1L)$train)
      train <- lastDraw(r$train)[some, ]
      test <- atRows(s$predict(d[some, ], d$o[some], current = TRUE))
      gap <- c(gap, max(abs(train - test)))
      # numbers for the basis give the same
      byHand <- s$predict(d[some, ], d$o[some], 1L, d$x2[some]^k, TRUE)
      gap <- c(gap, max(abs(atRows(byHand) - train)))
    }
    expect_true(max(gap) < 1e-10, info = info)
    expect_true(same, info = info)
    if (keepTrees) {
      expect_error(s$predict(d), "use current = TRUE$", info = info)
    } else {
      expect_identical(s$predict(d, d$o), s$predict(d, d$o, current = TRUE))
    }
  }
}

# the sum by hand, from the sampler's parts and a basis typed out
k <- 2
s <- samplerOf(
  y ~ forest(x1) + forest(x1 + x2, basis = I(x2^k)) + forest(x2, basis = g),
  d
)
invisible(s$run(10L, 1L))
new <- data.frame(
  x1 = c(-1, 0.5, 2),
  x2 = c(1.5, 1, 1.25),
  g = c("b", "a", "b")
)
apart <- s$predictForests(new)
unit <- s$getLeafPrior(1L)
byHand <- sapply(1:2, function(chain) {
  a <- s$getForestAmplitudes()[, chain]
  f <- unit$response.scale * apart[,, 1L, chain]
  unit$response.shift +
    a[1L] * f[, 1L] +
    a[2L] * c(2.25, 1, 1.5625) * f[, 2L] +
    a[c(4L, 3L, 4L)] * f[, 3L]
})
expect_equal(atRows(s$predict(new)), byHand, tolerance = 1e-12)
expect_equal(
  atRows(s$predict(new, c(1, 2, 3))),
  byHand + 1:3,
  tolerance = 1e-12
)
# a forest that 'bases' leaves out keeps the basis in force
expect_equal(
  s$predict(new, bases = list(g = c("a", "a", "b"))),
  s$predict(transform(new, g = c("a", "a", "b")))
)
expect_equal(
  s$predict(new, bases = list(NULL, c(2.25, 1, 1.5625), new$g)),
  s$predict(new)
)
expect_error(s$predict(new, bases = 1:3), "exactly one forest carries a basis")
expect_error(s$predict(new["x1"]), "x2")
expect_error(s$predict(new, current = NA), "'current' must be TRUE or FALSE")
expect_equal(dim(s$predict(new[0L, ])), c(0L, 2L))
# a sampler's kept draws each with its own amplitudes, and a fit's alike
s <- samplerOf(
  y ~ forest(x1) + forest(x1, basis = I(x2^k)),
  d,
  keepTrees = TRUE,
  n.samples = 5L
)
r <- s$run(10L, 5L)
expect_equal(s$predict(d), r$train, tolerance = 1e-12)
expect_equal(s$predict(d, current = TRUE), r$train[, 5L, ])
expect_equal(
  s$predictForests(d, current = TRUE)[,, 1L, ],
  s$predictForests(d)[,, 5L, ]
)
# current asks the live trees of any sampler
one <- samplerOf(y ~ x1 + x2, d, keepTrees = TRUE, n.samples = 5L)
r <- one$run(10L, 5L)
expect_equal(one$predict(d, current = TRUE), r$train[, 5L, ])
expect_equal(one$predict(d), r$train)
expect_error(one$predict(d, bases = d$x2), "'bases' is for a sampler whose")
three <- samplerOf(
  as.matrix(d[c("x1", "x2")]),
  factor(rep(1:3, n / 3L)),
  family = "multinomial",
  keepTrees = TRUE
)
r <- three$run(10L, 1L)
expect_equal(three$predict(d[c("x1", "x2")], current = TRUE), r$train)

# the sampler's data are read before the caller's variables, which are read
# anew at each call, in a function's frame too
k <- 1.5
s <- samplerOf(y ~ forest(x1) + forest(x1, basis = I(x2^k)), d)
invisible(s$run(5L, 1L))
x2 <- rep(1, n)
basisOf <- function(s) model.frame(s$data)[["(basis.I(x2^k))"]]
s$setForestBasis(2L, ~ I(x2^k))
expect_equal(basisOf(s), d$x2^1.5)
local({
  k <- 3
  s$setForestBasis(2L, ~ I(x2^k))
})
expect_equal(basisOf(s), d$x2^3)
expect_equal(s$predict(d[some, ]), s$predict(d[some, ], bases = d$x2[some]^3))
# a predictor, a factor and a formula or a string held by a name
s$setForestBasis(2L, ~x1)
expect_equal(basisOf(s), d$x1)
held <- ~ I(x2 * 2)
s$setForestBasis(2L, ~held)
expect_equal(basisOf(s), d$x2 * 2)
expect_equal(s$predict(d[some, ]), s$predict(d[some, ], bases = d$x2[some] * 2))
column <- "x2"
s$setForestBasis(2L, ~column)
expect_equal(basisOf(s), d$x2)
expect_error(
  s$setForestBasis(2L, ~ I(x2 * nowhere)),
  "object 'nowhere' not found in 'data' or where the formula was made"
)
byLevels <- samplerOf(y ~ forest(x1) + forest(x1, basis = g), d)
invisible(byLevels$run(5L, 1L))
g <- factor(rep("a", n))
byLevels$setForestBasis(2L, ~g)
expect_equal(
  as.character(model.frame(byLevels$data)[["(basis.g)"]]),
  as.character(d$g)
)
other <- factor(rep(c("b", "a"), n / 2L))
byLevels$setForestBasis(2L, ~other)
expect_equal(
  byLevels$predict(d[some, ], bases = other[some]),
  byLevels$predict(transform(d, other = other)[some, ])
)
expect_error(byLevels$predict(d[some, ]), "missing variable 'other'")
# what only the workspace has is no part of the data
w <- runif(n, 1, 2)
s$setForestBasis(2L, ~w)
expect_equal(basisOf(s), w)
w <- w + 1
s$setForestBasis(2L, ~w)
expect_equal(basisOf(s), w)
# nor is a predictor or an offset that reads the workspace's
for (formula in c(
  y ~ forest(x1 + log(w)) + forest(x1, basis = w),
  y ~ forest(x1) + forest(x1, basis = w) + offset(log(w))
)) {
  s <- samplerOf(formula, d)
  w <- w + 1
  s$setForestBasis(2L, ~w)
  expect_equal(model.frame(s$data)[["(basis.w)"]], w)
}
# and with no 'data' everything is the workspace's, the offset's w too
x1 <- d$x1
y <- d$y
z <- d$z
bare <- samplerOf(
  y ~ forest(x1 + z) + forest(x1, basis = I(z * w)),
  offset = log(w)
)
invisible(bare$run(5L, 1L))
w <- w + 1
bare$setForestBasis(2L, ~ I(z * w))
held <- function() model.frame(bare$data)[["(basis.I(z * w))"]]
expect_equal(held(), z * w)
w <- w + 1
bare$setForestBasis(2L, ~ I(z * w))
expect_equal(held(), z * w)
# at() has the values that the basis read, not those that the offset did
expect_equal(
  bare$predict(at(z = list(0, 1)), 0)[, 2L, ],
  bare$predict(data.frame(x1 = x1, z = 1), 0, bases = w),
  check.attributes = FALSE
)

# at() at the training rows, after code and after values
s <- samplerOf(y ~ forest(x1) + forest(x1, basis = z), d)
invisible(s$run(10L, 1L))
byHand <- vapply(0:1, FUN.VALUE = matrix(0, n, 2L), function(z) {
  rows <- d
  rows$z <- z
  s$predict(rows, bases = rep(z, n))
})
# rows x chains x settings, and at() puts the settings after the rows
byHand <- aperm(byHand, c(1L, 3L, 2L))
expect_equal(
  as.vector(s$predict(at(z = list(0, 1)))),
  as.vector(byHand)
)
s$setForestBasis(2L, d$z)
expect_error(s$predict(at(z = list(0, 1))), "was given as values")
expect_error(s$predict(at(x1 = 0)), "was given as values")
expect_equal(
  as.vector(s$predict(at(z = list(0, 1)), bases = rep(0:1, each = n))),
  as.vector(byHand)
)
# one value for each training row stands in every setting
expect_equal(
  as.vector(s$predict(at(x1 = 0), bases = d$z)),
  as.vector(s$predict(transform(d, x1 = 0), bases = d$z))
)
# a basis that no setting changes is the rows' own
s <- samplerOf(y ~ forest(x1 + z) + forest(x1, basis = g), d)
invisible(s$run(5L, 1L))
expect_equal(
  as.vector(s$predict(at(z = 1))),
  as.vector(s$predict(transform(d, z = 1)))
)
# and one worked out from other rows
expect_equal(
  as.vector(s$predict(at(z = 1, data = d[some, ]))),
  as.vector(s$predict(transform(d[some, ], z = 1)))
)

# a copy and a reload have the basis in force
k <- 2.5
s <- samplerOf(y ~ forest(x1) + forest(x1, basis = I(x2^k)), d)
s$setForestBasis(2L, ~ I(x2^(k + 1)))
invisible(s$run(5L, 1L))
s$storeState()
k <- 7
for (other in list(s$copy(), reloadOf(s))) {
  expect_equal(other$predict(d[some, ]), s$predict(d[some, ]))
  other$setForestBasis(2L, ~ I(x2^2))
  expect_equal(
    other$predict(d[some, ]),
    s$predict(d[some, ], bases = d$x2[some]^2)
  )
}
# the model that made the sampler goes on fitting it
model <- samplerOf(y ~ forest(x1) + forest(x1, basis = I(x2^k)), d)$model
s <- samplerOf(y ~ forest(x1) + forest(x1, basis = I(x2^k)), d)
invisible(s$run(5L, 1L))
s$setForestBasis(2L, ~x1)
expect_silent(s$setModel(model))
expect_equal(s$predict(d[some, ]), s$predict(d[some, ], bases = d$x1[some]))
s$setForestBasis(2L, d$x2)
expect_silent(s$setModel(model))
