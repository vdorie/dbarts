# survival curves of a discrete-time hazard fit at horizons on and off
# the period grid, against the product of (1 - hazard) draws predict() gives
# for each period: a horizon on a grid point includes its own period, one
# between two grid points the last period it passed, one before the first
# period none

set.seed(5101L)
n <- 60L
x <- matrix(runif(n * 2L), n, 2L, dimnames = list(NULL, c("x1", "x2")))
time <- as.double(sample.int(3L, n, replace = TRUE))
status <- as.double(runif(n) < 0.7)
fit <- bart(
  x,
  cbind(time, status),
  family = "hazard",
  n.trees = 10L,
  n.burn = 20L,
  n.samples = 25L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  test = x[4:6, ],
  verbose = FALSE,
  seed = 3L
)
expect_equal(fit$periods, c(1, 2, 3))

xn <- x[1:3, ]
expected <- array(1, c(25L, 4L, 3L))
survival <- 1
for (k in 1:3) {
  survival <- survival * (1 - predict(fit, cbind(xn, period = k), type = "ev"))
  expected[, k + 1L, ] <- survival
}

# on the grid
expect_equal(
  predict(fit, xn, type = "survival", times = c(1, 2, 3)),
  expected[, 2:4, ]
)
# before the first period, and between grid points
expect_equal(
  predict(fit, xn, type = "survival", times = c(0.5, 1.5, 2.5, 4)),
  expected[, c(1L, 2L, 3L, 4L), ]
)

# horizons that stop before the last period give the values they have beside it,
# whatever goes with the subjects
missing <- replace(xn, cbind(2L, 2L), NA)
subjects <- list(
  new = list(xn),
  offset = list(xn, offset = c(-0.3, 0, 0.3)),
  training = list(),
  trainingOffset = list(offset = seq_len(n) / n),
  settings = list(at(data = xn, x1 = list(0.2, 0.8))),
  dropped = list(missing, na.action = na.omit),
  none = list(missing[2L, , drop = FALSE], na.action = na.exclude)
)
for (name in names(subjects)) {
  curves <- function(times) {
    arguments <- list(type = "survival", times = times)
    do.call(predict, c(list(fit), subjects[[name]], arguments))
  }
  all <- curves(c(0.5, 1, 2, 3))
  dims <- dim(all)
  dim(all) <- c(dims[1:2], prod(dims[-(1:2)]))
  for (at in list(1L, 2L, c(3L, 1L))) {
    some <- curves(c(0.5, 1, 2, 3)[at])
    expect_identical(dim(some), replace(dims, 2L, length(at)), info = name)
    expect_equal(c(some), c(all[, at, ]), info = name)
  }
}
stored <- extract(fit, type = "survival", sample = "test")
expect_equal(
  extract(fit, type = "survival", sample = "test", times = 2),
  stored[, 2L, , drop = FALSE]
)
expect_equal(stored, predict(fit, x[4:6, ], type = "survival"))

rm(fit, x, xn, time, status, n, expected, survival, k)
rm(missing, subjects, name, curves, all, dims, at, some, stored)
