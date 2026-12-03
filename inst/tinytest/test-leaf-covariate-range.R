# A linear or gp leaf covariate's center and scale over the whole double
# range: a column multiplied by a power of two is standardized to the same
# values bit for bit, its constants multiplied by that power exactly, and a
# column of denormals takes its sd on the denormal grid rather than the
# placeholder.

set.seed(20261203L, sample.kind = "Rejection")
n <- 200L
x1 <- runif(n)
z <- runif(n)
y <- x1 + z + rnorm(n, 0, 0.3)

controlWith <- function(...) {
  settings <- list(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 5L,
    n.burn = 5L,
    updateState = FALSE,
    seed = 11L
  )
  do.call(dbarts::dbartsControl, utils::modifyList(settings, list(...)))
}
make <- function(z, leaf.prior = dbartsPriors$linear("z")) {
  dbarts::dbarts(
    cbind(x1 = x1, z = z),
    y,
    leaf.prior = leaf.prior,
    sigest = 0.3,
    control = controlWith(),
    n.trees = 10L
  )
}
recordOf <- function(s) lapply(s$data@standardization[[1L]], unname)

# a column times 2^600 and times 2^-600 draws bit for bit what the column
# draws, under a linear and a gp leaf, its center and scale the column's
# times the same power and a gp leaf's lengthscale the column's
for (leaf.prior in list(dbartsPriors$linear("z"), dbartsPriors$gp("z"))) {
  base <- make(z, leaf.prior)
  draws <- base$run()
  for (power in c(600L, -600L)) {
    scaled <- make(z * 2^power, leaf.prior)
    expect_identical(scaled$run(), draws)
    expected <- recordOf(base)
    expected$center <- expected$center * 2^power
    expected$scale <- expected$scale * 2^power
    expect_identical(recordOf(scaled), expected)
  }
}

# a column at 2^-1070 holds denormals, multiples of 2^-1074: its scale is its
# sd on the denormal grid, the sd of the column times 2^1074 (taken in two
# steps, 2^1074 being past the largest double) rounded and brought back, not
# the placeholder
denormal <- z * 2^-1070
s <- make(denormal)
expect_identical(
  recordOf(s)$scale,
  round(sd(denormal * 2^537 * 2^537)) * 2^-537 * 2^-537
)
expect_true(recordOf(s)$scale > 0)
