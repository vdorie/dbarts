# A variable that a formula drops, as z in y ~ . - z, is not one of the
# model's: pdbart, pd2bart, at() and new rows have no need of it.

set.seed(35L)
n <- 100L
d <- data.frame(
  a = rnorm(n),
  b = rnorm(n),
  z = rnorm(n),
  w = factor(sample(c("u", "v", "x"), n, TRUE))
)
d$y <- d$a + rnorm(n)
new <- d[1:5, c("a", "b")]

fit <- function(formula, ...) {
  set.seed(2L)
  bart(
    formula,
    d,
    ...,
    n.trees = 5L,
    n.burn = 5L,
    n.samples = 5L,
    n.chains = 1L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE
  )
}
# 'rows' hold what an offset or a basis reads
expectSame <- function(f, g, rows = new, info = NULL) {
  settings <- at(a = list(0, 1))
  expect_identical(predict(f, rows), predict(g, rows), info = info)
  expect_identical(predict(f, settings), predict(g, settings), info = info)
  expect_identical(
    pdbart(f, xind = "a", pl = FALSE)$fd,
    pdbart(g, xind = "a", pl = FALSE)$fd,
    info = info
  )
  expect_identical(
    pd2bart(f, xind = c("a", "b"), pl = FALSE)$fd,
    pd2bart(g, xind = c("a", "b"), pl = FALSE)$fd,
    info = info
  )
}

g <- fit(y ~ a + b)
# a number and a factor, both dropped
f <- fit(y ~ . - z - w)
expectSame(f, g)
# one variable dropped, the factor kept
expectSame(fit(y ~ . - z), fit(y ~ a + b + w), d[1:5, c("a", "b", "w")])

for (name in c("z", "w")) {
  settings <- do.call(at, setNames(list(1), name))
  expect_error(
    predict(f, settings),
    paste0("at() sets '", name, "', which this fit does not use"),
    fixed = TRUE
  )
  expect_error(
    pdbart(f, xind = name, pl = FALSE),
    paste0("unrecognized variables '", name, "'"),
    fixed = TRUE
  )
}

# dropped, and read by an offset or a basis all the same
rows <- d[1:5, c("a", "b", "z")]
expectSame(
  fit(y ~ . - z - w + offset(z)),
  fit(y ~ a + b + offset(z)),
  rows,
  "offset() term"
)
expectSame(
  fit(y ~ . - z - w, offset = z),
  fit(y ~ a + b, offset = z),
  rows,
  "offset argument"
)
expectSame(
  fit(y ~ forest(a + b - z) + forest(a, basis = z)),
  fit(y ~ forest(a + b) + forest(a, basis = z)),
  rows,
  "basis"
)

# model.frame() and model.matrix() of other rows: one with the dropped variable
# missing is dropped where the fit dropped it, and kept where it kept it
d$z[3L] <- NA
formula <- y ~ . - z - w
for (f in list(
  fit(formula),
  fit(formula, na.action = na.omit),
  fit(formula, na.action = function(object, ...) na.omit(object)),
  bartBT(formula, d, ntree = 3L, ndpost = 3L, nskip = 2L, verbose = FALSE)
)) {
  rows <- nrow(model.frame(f))
  expect_identical(nrow(model.frame(f, data = d)), rows)
  expect_identical(nrow(model.matrix(f, data = d)), rows)
  expect_identical(names(model.frame(f, data = d)), names(model.frame(f)))
  expect_identical(nrow(model.frame(f, data = d[c("y", "a", "b")])), n)
}

# the classes of the variables that are left when some are cut
d$z[3L] <- 0
f <- fit(y ~ a + offset(b) + z)
terms <- dbarts:::predictorAttr(f$fit$data, "terms")
expect_identical(
  names(attr(dbarts:::dropOffsetTerms(terms), "dataClasses")),
  c("y", "a", "z")
)

# the same for a fit made from vectors with no 'data'
va <- d$a
vy <- d$y
vz <- replace(d$z, 3L, NA)
f <- bart(
  vy ~ va + vz - vz,
  na.action = na.omit,
  n.trees = 3L,
  n.burn = 2L,
  n.samples = 2L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_identical(
  c(
    nrow(model.frame(f)),
    nrow(model.frame(f, subset = seq_len(n) > 0L)),
    nrow(model.frame(f, na.action = na.omit))
  ),
  rep(n - 1L, 3L)
)
