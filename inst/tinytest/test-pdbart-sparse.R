# pdbart and pd2bart on a formula fit whose data hold sparse columns: each is a
# variable of the data as a dense one is, so it can be varied, and the rows
# averaged over have it. The curves are those of the same fit to dense columns.

if (!requireNamespace("Matrix", quietly = TRUE)) {
  exit_file("Matrix is not installed")
}

n <- 60L
set.seed(7)
stored <- sort(sample.int(n, 15L))
values <- as.numeric(replace(rnorm(n), -stored, 0))
dense <- data.frame(
  y = rnorm(n) + 2 * values,
  x1 = rnorm(n),
  x2 = rnorm(n),
  s = values,
  g = factor(rep_len(c("a", "a", "b", "c"), n)),
  time = rep_len(1:3, n),
  status = 1
)
sparse <- dense
sparse$s <- Matrix::sparseVector(values[stored], stored, n)
sparse$g <- dbarts::sparseFactor(dense$g)

# the data are given by name, which the fit's call then keeps
fitOf <- function(formula, data, ...) {
  do.call(
    dbarts::bart,
    list(
      formula,
      as.name(data),
      ...,
      n.trees = 5L,
      n.samples = 4L,
      n.burn = 2L,
      n.chains = 2L,
      n.threads = 1L,
      verbose = FALSE,
      seed = 3L,
      keepTrees = TRUE
    )
  )
}
curves <- function(fit, ...) {
  set.seed(5)
  dbarts::pdbart(fit, ..., pl = FALSE)[c("fd", "levs", "xlbs")]
}
surface <- function(fit, ...) {
  set.seed(5)
  dbarts::pd2bart(fit, ..., pl = FALSE)[c("fd", "levs", "xlbs")]
}

variables <- c("x1", "s", "g")
formula <- y ~ x1 + s + g + offset(x2)
names <- list(dense = "dense", sparse = "sparse")
fits <- lapply(names, function(data) fitOf(formula, data))
for (variable in variables) {
  expect_equal(
    curves(fits$sparse, xind = variable),
    curves(fits$dense, xind = variable),
    info = variable
  )
}
# with no xind every variable is varied, the sparse ones among them
all <- curves(fits$sparse)
expect_identical(all$xlbs, variables)
expect_identical(all$levs[[3L]], levels(dense$g))
expect_equal(all, curves(fits$dense))
expect_equal(
  curves(fits$sparse, xind = "s", n.average.rows = 10L),
  curves(fits$dense, xind = "s", n.average.rows = 10L)
)
expect_equal(
  curves(fits$sparse, xind = "s", newdata = sparse[1:20, ]),
  curves(fits$dense, xind = "s", newdata = dense[1:20, ])
)
expect_equal(
  surface(fits$sparse, xind = c("s", "g")),
  surface(fits$dense, xind = c("s", "g"))
)
expect_equal(surface(fits$sparse), surface(fits$dense))

# the rows are those the fit was made on
subsets <- lapply(names, function(data) {
  fitOf(y ~ x1 + s, data, subset = quote(x2 > 0))
})
for (variable in c("x1", "s")) {
  expect_equal(
    curves(subsets$sparse, xind = variable),
    curves(subsets$dense, xind = variable)
  )
}

# no dense predictor at all
only <- lapply(names, function(data) fitOf(y ~ s, data))
expect_equal(curves(only[[2L]]), curves(only[[1L]]))

# a hazard fit's period is no variable of its data
if (requireNamespace("survival", quietly = TRUE)) {
  surv <- survival::Surv(time, status) ~ x1 + s
  hazards <- lapply(names, function(data) {
    fitOf(surv, data, family = "hazard")
  })
  expect_equal(curves(hazards[[2L]]), curves(hazards[[1L]]))
  expect_error(curves(hazards[[2L]], xind = "period"), "time axis")
}

# a matrix of one column, dense or sparse, is a variable like any other, and
# one of more columns has no one value to set
matrices <- dense
matrices$dense1 <- matrix(dense$s)
matrices$sparse1 <- methods::as(
  Matrix::Matrix(dense$s, ncol = 1L, sparse = TRUE),
  "CsparseMatrix"
)
matrices$sparse2 <- methods::as(
  Matrix::Matrix(cbind(dense$s, rev(dense$s)), sparse = TRUE),
  "CsparseMatrix"
)
plain <- curves(fitOf(y ~ x1 + s, "matrices"), xind = "s")$fd
expect_equal(
  curves(fitOf(y ~ x1 + dense1, "matrices"), xind = "dense1")$fd,
  plain
)
expect_equal(
  curves(fitOf(y ~ x1 + sparse1, "matrices"), xind = "sparse1")$fd,
  plain
)
wide <- fitOf(y ~ x1 + sparse2, "matrices")
expect_error(curves(wide, xind = "sparse2"), "'sparse2' is a matrix of 2 col")
expect_equal(dim(curves(wide, xind = "x1")$fd[[1L]]), c(8L, 11L))
