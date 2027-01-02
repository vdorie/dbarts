source(system.file("common", "probitData.R", package = "dbarts"), local = TRUE)
testX <- testData$X
colnames(testX) <- paste0("X.", seq_len(ncol(testX)))

# $setOffset says, once a session, that a test offset taken from the training
# one stays behind; the key is reset so each such call says it here
expectTestOffsetKept <- function(expr) {
  state <- dbarts:::onceWarnState
  state[["testOffsetKept"]] <- NULL
  expect_warning(
    expr,
    "changes the offset of the training rows only",
    class = "dbartsTestOffsetKeptWarning"
  )
}

# test that dbarts sampler correctly updates R test offsets only when applicable
set.seed(0L)
n <- nrow(testData$X)
control <- dbarts::dbartsControl(
  n.chains = 1L,
  updateState = FALSE
)

sampler <- dbarts::dbarts(Z ~ X, testData, testX, control = control)

sampler$setOffset(0.2)
expect_equal(model.offset(model.frame(sampler$data)), rep_len(0.2, n))
expect_null(sampler$data@offset.test)

sampler$setOffset(NULL)
expect_null(model.offset(model.frame(sampler$data)))
expect_null(sampler$data@offset.test)

sampler$setOffset(runif(n))
expect_null(sampler$data@offset.test)


sampler <- dbarts::dbarts(Z ~ X, testData, offset = 0.2, control = control)

expect_null(sampler$data@offset.test)

sampler$setOffset(-0.1)
expect_equal(model.offset(model.frame(sampler$data)), rep_len(-0.1, n))
expect_null(sampler$data@offset.test)


sampler <- dbarts::dbarts(
  Z ~ X,
  testData,
  testX,
  offset = 0.2,
  control = control
)

expectTestOffsetKept(sampler$setOffset(0.1))
expect_equal(model.offset(model.frame(sampler$data)), rep_len(0.1, n))
expect_equal(sampler$data@offset.test, rep_len(0.2, n))

sampler$setTestOffset(0.3)
expect_equal(sampler$data@offset.test, rep_len(0.3, n))
expect_equal(model.offset(model.frame(sampler$data)), rep_len(0.1, n))

sampler$setOffset(-0.1)
expect_equal(model.offset(model.frame(sampler$data)), rep_len(-0.1, n))
expect_equal(sampler$data@offset.test, rep_len(0.3, n))


sampler <- dbarts::dbarts(
  Z ~ X,
  testData,
  testX[-1, ],
  offset = 0.2,
  control = control
)

expect_equal(sampler$data@offset.test, rep_len(0.2, n - 1))

expectTestOffsetKept(sampler$setOffset(0.1))
expect_equal(model.offset(model.frame(sampler$data)), rep_len(0.1, n))
expect_equal(sampler$data@offset.test, rep_len(0.2, n - 1))

expectTestOffsetKept(sampler$setOffset(rep_len(-0.1, n)))
expect_equal(model.offset(model.frame(sampler$data)), rep_len(-0.1, n))
expect_equal(sampler$data@offset.test, rep_len(0.2, n - 1))

sampler <- dbarts::dbarts(
  Z ~ X,
  testData,
  testX,
  offset = 0.2,
  offset.test = -0.1,
  control = control
)
sampler$setOffset(0.3)

expect_equal(model.offset(model.frame(sampler$data)), rep_len(0.3, n))
expect_equal(sampler$data@offset.test, rep_len(-0.1, n))

rm(sampler, control, n)

rm(testData)


source(system.file("common", "probitData.R", package = "dbarts"), local = TRUE)

# test that dbarts sampler updates offsets in C++
control <- dbarts::dbartsControl(
  n.burn = 0L,
  n.samples = 1L,
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  verbose = FALSE
)
sampler <- dbarts::dbarts(
  Z ~ X,
  testData,
  testX[1L:200L, ],
  subset = 1L:200L,
  control = control
)

sampler$setOffset(0.5)
set.seed(0L)
samples <- sampler$run(25L, 1L)
expect_equal(as.double(samples$train - samples$test), rep_len(0.5, 200L))

sampler$setTestOffset(0.5)
samples <- sampler$run(0L, 1L)
expect_equal(samples$train, samples$test)

rm(samples, sampler, control, testData)

# NULL is the one way to say "no test offset"; an NA is refused on every
# sampler path that takes one, and a refused setTestOffset leaves the test
# offset and where it came from as they were
source(system.file("common", "probitData.R", package = "dbarts"), local = TRUE)
naX <- testData$X
naSampler <- dbarts::dbarts(
  naX,
  testData$Z,
  naX[1:3, , drop = FALSE],
  offset = 0.25,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    n.samples = 2L,
    n.burn = 0L,
    keepTrees = TRUE,
    verbose = FALSE
  )
)
invisible(naSampler$run())
expect_error(naSampler$predict(naX[1:3, ], NA_real_), "use NULL for no offset")
expect_error(
  naSampler$predict(naX[1L, , drop = FALSE], NA_real_),
  "use NULL for no offset"
)
expect_error(naSampler$setTestOffset(NA), "use NULL for no offset")
expect_identical(naSampler$data@offset.test, rep(0.25, 3L))
expect_identical(dbarts:::dataWritten(naSampler$data, "offset.test"), "offset")
expect_error(
  naSampler$setTestPredictorAndOffset(naX[1:3, ], c(0, NA, 0)),
  "use NULL for no offset"
)
expect_silent(naSampler$setTestOffset(NULL))
rm(naSampler, naX, testData)

# $setOffset(NULL) leaves no offset: what was written of it is gone too, from new
# rows, from at() rows and from pdbart. By hand, the trees' sums alone
set.seed(12)
n <- 30L
df <- data.frame(a = rnorm(n), b = rnorm(n))
df$y <- 2 * df$a + df$b + rnorm(n)
df$semi <- ifelse(df$b > 0, exp(df$y / 4), 0)
new <- data.frame(a = 1:2, b = 0)
atTwo <- dbarts::at(a = 2)
keepsTrees <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.burn = 0L,
  n.samples = 4L,
  keepTrees = TRUE,
  verbose = FALSE
)
written <- list(
  argument = quote(dbarts::dbarts(y ~ a + b, df, atTwo, offset = 2 * a)),
  term = quote(dbarts::dbarts(y ~ a + b + offset(2 * a), df, atTwo)),
  both = quote(dbarts::dbarts(y ~ b + offset(a), df, atTwo, offset = a)),
  matrix = quote(dbarts::dbarts(df["b"], df$y, offset = 2 * df$a))
)
for (name in names(written)) {
  call <- written[[name]]
  call[c("n.trees", "control")] <- list(3L, keepsTrees)
  sampler <- eval(call)
  invisible(sampler$run())
  sampler$setOffset(NULL)
  draws <- sampler$run()
  expect_null(dbarts:::dataWritten(sampler$data, "offset"))
  expect_null(model.offset(model.frame(sampler$data)))
  rows <- new[name != "matrix" | names(new) == "b"]
  trees <- sampler$predict(rows, offset.test = 0)
  expect_silent(expect_equal(sampler$predict(rows), trees))
  # a reload and a copy have none either
  reloaded <- unserialize(serialize(sampler, NULL))
  expect_equal(reloaded$predict(rows), trees)
  expect_equal(sampler$copy()$predict(rows), trees)
  if (name != "matrix") {
    trees <- sampler$predict(transform(df, a = 2), offset.test = 0)
    expect_equal(as.double(draws$test), as.double(trees))
    expect_null(sampler$data@offset.test)
  }
  if (name %in% c("argument", "term")) {
    expect_equal(unname(drop(sampler$predict(atTwo))), unname(trees))
  }
  key <- if (name %in% c("argument", "term")) "a" else "b"
  trees <- sampler$predict(replace(df, key, 2), offset.test = 0)
  pd <- dbarts::pdbart(sampler, xind = key, levs = list(2), pl = FALSE)
  expect_equal(pd$fd[[1L]][, 1L], unname(colMeans(trees)))
  # one set after is the rows' own, with nothing of the first
  sampler$setOffset(df$b)
  if (name != "matrix") {
    expect_equal(sampler$data@offset.test, df$b)
  }
  pd <- dbarts::pdbart(sampler, xind = key, levs = list(2), pl = FALSE)
  expect_equal(pd$fd[[1L]][, 1L], unname(colMeans(trees + df$b)))
}

# of a finished fit, and of each part of a hurdle fit
fitted <- function(call) {
  call[c("n.trees", "n.samples", "n.chains", "n.threads")] <- list(
    3L,
    4L,
    1L,
    1L
  )
  call[c("n.burn", "keepTrees", "verbose")] <- list(0L, TRUE, FALSE)
  eval(call)
}
fit <- fitted(quote(dbarts::bart(y ~ a + b + offset(a), df, offset = a)))
fit$fit$setOffset(NULL)
trees <- t(fit$fit$predict(new, offset.test = 0))
expect_equal(unname(predict(fit, new)), unname(trees))
fit <- fitted(quote(dbarts::bart(
  semi ~ a + b,
  df,
  family = "hurdle.lognormal",
  offset = list(zero = a, positive = 2 * a)
)))
fit$positive$fit$setOffset(NULL)
trees <- t(fit$positive$fit$predict(new, offset.test = 0))
expect_equal(unname(predict(fit, new, type = "bart")), unname(trees))
draws <- predict(fit, dbarts::at(a = 2), type = "bart")
trees <- t(fit$positive$fit$predict(transform(df, a = 2), offset.test = 0))
expect_equal(as.double(draws), as.double(trees))
fit$zero$fit$setOffset(NULL)
trees <- t(fit$zero$fit$predict(new, offset.test = 0))
expect_equal(unname(predict(fit, new, type = "prob")), unname(pnorm(trees)))
expect_null(model.offset(model.frame(fit)))
rm(n, df, new, atTwo, keepsTrees, written, name, call, sampler, draws, rows)
rm(trees, reloaded, key, pd, fitted, fit)
