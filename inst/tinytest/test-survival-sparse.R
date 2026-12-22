# The survival families take a sparse matrix of predictors. Its draws are those
# of the same columns held sparse in a data frame, which already fit, and agree
# with the dense matrix's to rounding.

if (!requireNamespace("survival", quietly = TRUE)) {
  exit_file("survival is not installed")
}
suppressMessages(library(Matrix))

set.seed(21)
n <- 80L
x1 <- ifelse(runif(n) < 0.5, rnorm(n), 0)
x2 <- ifelse(runif(n) < 0.2, rexp(n), 0)
y <- survival::Surv(rexp(n, exp(x1 / 2 + x2)), rbinom(n, 1L, 0.7))
dense <- cbind(x1 = x1, x2 = x2)
sparse <- methods::as(dense, "CsparseMatrix")
frame <- data.frame(x1 = x1)
frame$x1 <- methods::as(x1, "sparseVector")
frame$x2 <- methods::as(x2, "sparseVector")
test <- 1:7

for (family in c("aft", "hazard", "hazard.logistic")) {
  fit <- function(x, x.test, ...) {
    bart(
      x,
      y,
      test = x.test,
      family = family,
      n.trees = 5L,
      n.samples = 6L,
      n.burn = 3L,
      n.chains = 1L,
      n.threads = 1L,
      seed = 7L,
      verbose = FALSE,
      keepTrees = TRUE,
      ...
    )
  }
  a <- fit(sparse, sparse[test, ])
  b <- fit(frame, frame[test, ])
  d <- fit(dense, dense[test, ])
  # the sparse matrix stays sparse, the hazard's expanded one included
  expect_inherits(dbarts:::dataPredictors(a$fit$data), "dgCMatrix")
  expect_identical(unname(a$yhat.train), unname(b$yhat.train), info = family)
  expect_identical(unname(a$yhat.test), unname(b$yhat.test), info = family)
  expect_equal(unname(a$yhat.train), unname(d$yhat.train), info = family)
  expect_equal(unname(a$yhat.test), unname(d$yhat.test), info = family)
  if (family == "aft") {
    expect_identical(
      unname(predict(a, sparse[test, ])),
      unname(predict(b, frame[test, ]))
    )
  }
  curves <- function(object, ...) {
    unname(survivalProbabilities(object, ..., times = c(0.3, 1)))
  }
  expect_equal(curves(a), curves(d), info = family)
  expect_equal(
    curves(a, sparse[test, ]),
    curves(d, dense[test, ]),
    info = family
  )

  # dbarts() the same, with 'subset'
  run <- function(x, ...) {
    sampler <- dbarts(
      x,
      y,
      ...,
      family = family,
      control = dbartsControl(
        n.chains = 1L,
        n.threads = 1L,
        n.samples = 6L,
        seed = 7L
      ),
      n.trees = 5L
    )
    sampler$run(3L, 6L)$train
  }
  expect_identical(run(sparse), run(frame), info = family)
  expect_identical(
    run(sparse, subset = 1:60),
    run(frame, subset = 1:60),
    info = family
  )
}

# successes and failures beside a sparse matrix, as beside the frame
outcomes <- cbind(rpois(n, 2) + 1L, rpois(n, 2))
binomial <- function(x) {
  unname(
    bart(
      x,
      outcomes,
      family = "logistic",
      n.trees = 5L,
      n.samples = 6L,
      n.burn = 3L,
      n.chains = 1L,
      n.threads = 1L,
      seed = 7L,
      verbose = FALSE
    )$yhat.train
  )
}
expect_identical(binomial(sparse), binomial(frame))

# a multinomial fit says that it takes no sparse predictor, not that it takes
# only the matrix interface it was given
refused <- paste0(
  "family = \"multinomial\" does not take a sparse design matrix; give a ",
  "dense matrix or a data frame with dense columns"
)
labels <- factor(sample(c("a", "b", "c"), n, TRUE))
for (entry in list(bart, dbarts)) {
  for (predictors in list(sparse, frame)) {
    expect_error(
      entry(predictors, labels, family = "multinomial"),
      refused,
      fixed = TRUE
    )
  }
}

# dbarts(), which sends three labels to a multinomial fit, says with it that
# the sparse predictors it was given will not do there
dense.note <- "that fit needs a dense matrix or a data frame with dense columns"
for (predictors in list(sparse, frame)) {
  for (family in c("auto", "gaussian")) {
    message <- tryCatch(
      dbarts(predictors, labels, family = family),
      error = conditionMessage
    )
    expect_true(grepl(dense.note, message, fixed = TRUE))
    expect_true(grepl("multinomial", message, fixed = TRUE))
  }
}
message <- tryCatch(dbarts(sparse, labels), error = conditionMessage)
expect_true(grepl(
  "response is multinomial; fit it with",
  message,
  fixed = TRUE
))
message <- tryCatch(dbarts(dense, labels), error = conditionMessage)
expect_false(grepl(dense.note, message, fixed = TRUE))

# family = "auto" reads the response beside a sparse matrix as beside a dense
# one: an ordered factor is an ordinal fit, three unordered levels multinomial
ordinal <- function(x, ...) {
  bart(
    x,
    ordered(labels),
    ...,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 7L,
    verbose = FALSE
  )
}
a <- ordinal(sparse)
expect_inherits(a, "bartOrdinal")
b <- ordinal(sparse, family = "ordinal")
expect_identical(a$yhat.train, b$yhat.train)
expect_equal(a$yhat.train, ordinal(dense)$yhat.train)
for (response in list(labels, as.character(labels))) {
  expect_error(bart(sparse, response, verbose = FALSE), refused, fixed = TRUE)
}
