# bart(), xbart() and rbart_vi() refuse a fit in which every predictor holds
# one value on the rows kept and no forest has a basis, naming the columns;
# dbarts() and new() take such a sampler, a fit with one splittable column or
# with a basis forest is fitted, and samplerOnly returns the sampler.

set.seed(23L)
n <- 40L
y <- rnorm(n)
cst <- rep(1, n)
x1 <- rnorm(n)
args <- list(
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
fitWith <- function(...) do.call(dbarts::bart, c(list(...), args))

# a matrix of constant columns, one or several, names reported
expect_error(fitWith(matrix(cst, ncol = 1L), y), "every predictor holds one")
cm <- cbind(a = cst, b = 2)
expect_error(fitWith(cm, y), "'a', 'b'")
expect_error(fitWith(y ~ cst, data.frame(y = y, cst = cst)), "'cst'")

# sparse storage: an all-zero column is one value
sp <- Matrix::sparseMatrix(
  i = integer(0),
  j = integer(0),
  x = numeric(0),
  dims = c(n, 2L)
)
expect_error(fitWith(sp, y), "every predictor holds one")

# one splittable column among constants is fitted
expect_inherits(fitWith(cbind(cst, x1), y), "bart")

# dense and sparse columns together: each constant, or only one that varies,
# wherever it stands
sparseColumn <- function(rows, value) {
  Matrix::sparseVector(x = rep(value, length(rows)), i = rows, length = n)
}
mixedFrame <- function(d, rows) {
  x <- data.frame(d = d)
  x$zero <- sparseColumn(integer(0L), 0)
  x$s <- sparseColumn(rows, 3)
  x
}
allConstant <- mixedFrame(cst, seq_len(n))
expect_inherits(
  dbarts:::dataPredictors(dbartsData(allConstant, y)),
  "dbartsMixedMatrix"
)
expect_error(fitWith(allConstant, y), "'d', 'zero', 's'")
expect_inherits(fitWith(mixedFrame(cst, 1:4), y), "bart")
expect_inherits(fitWith(mixedFrame(x1, seq_len(n)), y), "bart")

# the other doors
expect_error(
  dbarts::xbart(
    y ~ cst,
    data.frame(y = y, cst = cst),
    n.trees = 5L,
    n.reps = 2L,
    n.threads = 1L,
    verbose = FALSE
  ),
  "every predictor holds one"
)
expect_error(
  dbarts::rbart_vi(
    cm,
    y,
    group.by = factor(rep(1:4, length.out = n)),
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  "every predictor holds one"
)

# rows of weight 0 are not in the fit, so a predictor that varies in them alone
# is refused too, whether dense, sparse or a sparse factor; one row back in
# that differs is enough
out <- 1:6
w <- replace(rep(1, n), out, 0)
onlyOut <- replace(cst, out, 2:7)
expect_error(fitWith(cbind(a = onlyOut, b = 2), y, weights = w), "'a', 'b'")
expect_error(
  fitWith(y ~ onlyOut, data.frame(y = y, onlyOut = onlyOut), weights = w),
  "one value on the rows of positive weight ('onlyOut')",
  fixed = TRUE
)
expect_error(fitWith(mixedFrame(onlyOut, out), y, weights = w), "'zero', 's'")
expect_inherits(fitWith(mixedFrame(cst, 6:7), y, weights = w), "bart")
expect_inherits(
  fitWith(cbind(onlyOut), y, weights = replace(w, 1L, 1)),
  "bart"
)
# with fewer than two rows in, every row is read, as for the response's scale
for (rowsIn in 0:1) {
  expect_inherits(
    suppressWarnings(
      fitWith(cbind(onlyOut), y, weights = as.numeric(seq_len(n) <= rowsIn))
    ),
    "bart"
  )
}
expect_error(
  dbarts::xbart(
    cbind(onlyOut),
    y,
    weights = w,
    n.trees = 5L,
    n.reps = 2L,
    n.threads = 1L,
    verbose = FALSE
  ),
  "every predictor holds one"
)

# the sampler door keeps taking it, as does samplerOnly
sampler <- dbarts::dbarts(
  matrix(cst, ncol = 1L),
  y,
  n.trees = 5L,
  control = dbarts::dbartsControl(n.threads = 1L, verbose = FALSE)
)
expect_inherits(sampler, "dbartsSampler")
expect_inherits(
  fitWith(matrix(cst, ncol = 1L), y, samplerOnly = TRUE),
  "dbartsSampler"
)

# bartBT, the BayesTree-style door, refuses as bart does; sampleronly returns
legacy <- function(...) {
  dbarts::bartBT(
    matrix(cst, ncol = 1L),
    y,
    ntree = 5L,
    ndpost = 5L,
    nskip = 5L,
    verbose = FALSE,
    ...
  )
}
expect_error(legacy(), "every predictor holds one")
expect_inherits(legacy(sampleronly = TRUE), "dbartsSampler")

# the other response families refuse too
cats <- factor(rep(c("a", "b", "c"), length.out = n))
counts <- rpois(n, 3)
ordinal <- rep(1:3, length.out = n)
expect_error(
  fitWith(
    cats ~ cst,
    data.frame(cats = cats, cst = cst),
    family = "multinomial"
  ),
  "every predictor holds one"
)
expect_error(
  fitWith(
    ordinal ~ cst,
    data.frame(ordinal = ordinal, cst = cst),
    family = "ordinal"
  ),
  "every predictor holds one"
)
expect_error(
  fitWith(
    counts ~ cst,
    data.frame(counts = counts, cst = cst),
    family = "nbinom"
  ),
  "every predictor holds one"
)

# a sparse column holds its zero where it stores fewer entries than rows, so
# one stored value on some rows is two values; on every row it is one
some <- Matrix::sparseMatrix(i = 1:10, j = rep(1L, 10L), x = 1, dims = c(n, 1L))
expect_inherits(fitWith(some, y), "bart")
every <- Matrix::sparseMatrix(i = 1:n, j = rep(1L, n), x = 1, dims = c(n, 1L))
expect_error(fitWith(every, y), "every predictor holds one")

# a sparse factor holds its reference level there, its first or another
for (reference in c("p", "q")) {
  codes <- function(values) {
    x <- data.frame(d = cst)
    x$f <- sparseFactor(
      factor(values, levels = c("p", "q")),
      reference = reference
    )
    x
  }
  expect_error(fitWith(codes(rep("q", n)), y), "'d', 'f'")
  expect_inherits(fitWith(codes(rep(c("p", "q"), c(4L, n - 4L))), y), "bart")
}

# a missing value is a value of its own: one value and a missing one can split
withNA <- cst
withNA[1:5] <- NA
expect_inherits(fitWith(matrix(withNA, ncol = 1L), y), "bart")

# a fit with a basis forest is not refused, whatever its predictors hold
d <- data.frame(y = y, cst = cst, z = rnorm(n))
expect_inherits(fitWith(y ~ forest(cst) + forest(cst, basis = z), d), "bart")
