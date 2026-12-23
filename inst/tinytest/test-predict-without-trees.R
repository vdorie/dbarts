# A fit kept with its sampler and without its trees predicts new rows from the
# current trees, one evaluation a row. What is taken over a row's draws, an
# interval or a hurdle's or grouped fit's prediction, is refused by the
# argument that keeps them.

# rbart_vi's deprecation warning is pinned in test-rbart-port.R
onceState <- dbarts:::onceWarnState
onceState[["tombstone.rbart_vi"]] <- TRUE
rm(onceState)

set.seed(17, sample.kind = "Rejection")
n <- 60L
x <- cbind(a = runif(n), b = runif(n))
y <- x[, "a"] + rnorm(n)
x.new <- x[1:3, ]
fitWithoutTrees <- function(...) {
  bart(
    x,
    ...,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 3L,
    n.threads = 1L,
    keepSampler = TRUE,
    keepTrees = FALSE,
    verbose = FALSE,
    seed = 3L
  )
}

noInterval <- "'ci.level' requires the fit's saved trees; refit with keepTrees = TRUE"
fits <- list(
  gaussian = fitWithoutTrees(y, n.chains = 1L),
  probit = fitWithoutTrees(
    as.integer(y > 0.5),
    family = "probit",
    n.chains = 1L
  ),
  variance = fitWithoutTrees(
    y,
    variance = TRUE,
    n.chains = 1L
  ),
  chains = fitWithoutTrees(y, n.chains = 2L)
)
for (name in names(fits)) {
  types <- c("ev", "bart", "ppd", if (name == "variance") "sigma")
  for (type in types) {
    expect_error(
      predict(fits[[name]], x.new, type = type, ci.level = 0.9),
      noInterval,
      fixed = TRUE,
      info = paste(name, type)
    )
  }
  # the training rows' interval is over the draws the fit stored
  expect_identical(
    dim(predict(fits[[name]], ci.level = 0.9)),
    c(n, 3L),
    info = name
  )
}
# without an interval the current trees answer, a value a row
for (name in c("gaussian", "probit", "variance")) {
  expect_identical(length(predict(fits[[name]], x.new)), 3L, info = name)
}

# bartBT's spelling
oldDoor <- bartBT(
  x,
  y,
  ntree = 5L,
  ndpost = 6L,
  nskip = 3L,
  nchain = 1L,
  nthread = 1L,
  keepsampler = TRUE,
  keeptrees = FALSE,
  verbose = FALSE
)
expect_error(
  predict(oldDoor, x.new, ci.level = 0.9),
  "'ci.level' requires the fit's saved trees; refit with keeptrees = TRUE",
  fixed = TRUE
)

noPrediction <- "predict requires the fit's saved trees; refit with keepTrees = TRUE"
hurdle <- fitWithoutTrees(
  ifelse(runif(n) < 0.4, 0, exp(y)),
  family = "hurdle.lognormal",
  n.chains = 1L
)
for (type in c("ev", "ppd", "prob", "bart")) {
  expect_error(
    predict(hurdle, x.new, type = type),
    noPrediction,
    fixed = TRUE,
    info = type
  )
}
expect_identical(dim(predict(hurdle)), c(6L, n))

groups <- gl(6L, 10L)
for (n.chains in 1:2) {
  grouped <- rbart_vi(
    y ~ a + b,
    data.frame(x, y = y),
    group.by = groups,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = n.chains,
    n.threads = 1L,
    keepSampler = TRUE,
    keepTrees = FALSE,
    verbose = FALSE
  )
  for (type in c("ev", "bart", "ppd")) {
    expect_error(
      predict(grouped, data.frame(x.new), group.by = groups[1:3], type = type),
      noPrediction,
      fixed = TRUE,
      info = paste(n.chains, type)
    )
  }
  # the group effects are stored draws
  ranef <- predict(
    grouped,
    data.frame(x.new),
    group.by = groups[1:3],
    type = "ranef"
  )
  expect_true(all(is.finite(ranef)))
}
