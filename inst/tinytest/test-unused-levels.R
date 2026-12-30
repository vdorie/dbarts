# A level that no row has costs no splits, so a fit with a factor that keeps
# such levels is, bit for bit, the fit without them. sigest is given
# throughout, so that no difference in the last digits of lm's is read as one
# of the trees.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(21)
n <- 120L
used <- c("c", "e", "g", "k")
inUse <- rep_len(used, n)
a <- runif(n)
y <- 2 * a + c(c = -1, e = 0, g = 1.5, k = 0.5)[inUse] + rnorm(n, 0, 0.4)
frameOf <- function(levels = used, ordered = FALSE, g = inUse) {
  data.frame(a = a, g = factor(g, levels, ordered = ordered))
}
around <- c("a", "b", used, "x")
among <- letters[1:12]
many <- c(sprintf("p%02d", 1:40), used, sprintf("q%02d", 1:40))

fitTo <- function(x, ...) {
  bart(
    x,
    y,
    sigest = 0.5,
    n.trees = 15L,
    n.burn = 50L,
    n.samples = 50L,
    n.threads = 1L,
    seed = 5L,
    verbose = FALSE,
    ...
  )
}
expect_same_fit <- function(with, without, info) {
  for (channel in c("yhat.train", "sigma", "varcount", "s.train")) {
    expect_identical(with[[channel]], without[[channel]], info = info)
  }
}

# an unordered factor wherever its unused levels stand, past the 63 that a
# rule holds in itself among them, and an ordered one with them at its ends or
# evenly between
withGaps <- replace(inUse, seq(1L, n, 9L), NA)
for (values in list(inUse, withGaps)) {
  reference <- fitTo(frameOf(g = values), n.chains = 1L)
  expect_true(all(colSums(reference$varcount) > 0))
  for (levels in list(around, among, many)) {
    expect_same_fit(
      fitTo(frameOf(levels, g = values), n.chains = 1L),
      reference,
      paste("unordered,", length(levels), "levels")
    )
  }
  reference <- fitTo(frameOf(ordered = TRUE, g = values), n.chains = 1L)
  for (levels in list(
    around,
    many,
    c("a", "c", "d", "e", "f", "g", "h", "k")
  )) {
    expect_same_fit(
      fitTo(frameOf(levels, TRUE, values), n.chains = 1L),
      reference,
      paste("ordered,", length(levels), "levels")
    )
  }
}
# one level beside missing values is split from them by one cut
gaps <- frameOf("e", TRUE, ifelse(seq_len(n) %% 3L == 0L, NA, "e"))
alone <- fitTo(gaps, n.chains = 1L)
expect_true(sum(alone$varcount[, "g"]) > 0)
gaps$g <- factor(gaps$g, among, ordered = TRUE)
expect_same_fit(fitTo(gaps, n.chains = 1L), alone, "one level and missing")

sparse <- function(levels) {
  x <- frameOf(levels)
  x$g <- sparseFactor(x$g, reference = "e")
  x
}
expect_same_fit(
  fitTo(sparse(among), n.chains = 1L),
  fitTo(sparse(used), n.chains = 1L),
  "a sparse factor"
)

# beside each part of the model that chooses columns or rules
settings <- list(
  chains = list(n.chains = 2L),
  dart = list(n.chains = 1L, split.probs = quote(dart())),
  variance = list(
    n.chains = 1L,
    variance = quote(varianceForest(n.trees = 5L))
  ),
  grown = list(n.chains = 1L, n.grow.sweeps = 5L)
)
for (name in names(settings)) {
  for (ordered in c(FALSE, TRUE)) {
    expect_same_fit(
      do.call(fitTo, c(list(frameOf(around, ordered)), settings[[name]])),
      do.call(fitTo, c(list(frameOf(used, ordered)), settings[[name]])),
      name
    )
  }
}
samplerOf <- function(...) {
  dbarts(
    ...,
    sigest = 0.5,
    n.trees = 15L,
    control = dbartsControl(n.chains = 1L, n.threads = 1L, seed = 5L)
  )
}
z <- rep(c(0, 1), length.out = n)
for (ordered in c(FALSE, TRUE)) {
  one <- lapply(list(around, used), function(levels) {
    samplerOf(frameOf(levels, ordered), y)$run(50L, 50L)
  })
  expect_identical(one[[1L]], one[[2L]])
  two <- lapply(list(around, used), function(levels) {
    samplerOf(
      frameOf(levels, ordered),
      y,
      forests = list(forest(), forest(basis = z))
    )$run(50L, 50L)
  })
  expect_identical(two[[1L]], two[[2L]])
}
crossValidated <- function(x) {
  xbart(
    x,
    y,
    sigest = 0.5,
    n.samples = 20L,
    n.burn = c(20L, 10L),
    n.reps = 2L,
    n.trees = 10L,
    n.threads = 1L,
    seed = 5L
  )
}
expect_identical(crossValidated(frameOf(around)), crossValidated(frameOf()))

# a prediction at an unused level: past the last one used of an ordered factor
# it is that level's, on an unordered one the same for all of them, and at a
# used level it is the one of the fit without
at <- function(level, levels, ordered = FALSE) {
  data.frame(a = 0.5, g = factor(level, levels, ordered = ordered))
}
with <- fitTo(frameOf(around), n.chains = 1L, keepTrees = TRUE)
without <- fitTo(frameOf(), n.chains = 1L, keepTrees = TRUE)
expect_identical(
  predict(with, at(used, around)),
  predict(without, at(used, used))
)
unused <- predict(with, at(c("a", "b", "x"), around))
expect_true(all(is.finite(unused)))
expect_identical(unused[, 1L], unused[, 2L])
expect_identical(unused[, 1L], unused[, 3L])
with <- fitTo(frameOf(around, TRUE), n.chains = 1L, keepTrees = TRUE)
expect_identical(
  predict(with, at(c("a", "b", "x"), around, TRUE)),
  predict(with, at(c("c", "c", "k"), around, TRUE))
)

# a level is split on once setPredictor gives it rows: the response of those
# rows, which no other column tells apart, is fit
moved <- which(inUse == "c")[c(TRUE, FALSE)]
yMoved <- replace(y, moved, y[moved] + 5)
for (ordered in c(FALSE, TRUE)) {
  sampler <- samplerOf(frameOf(around, ordered), yMoved)
  seenIn <- function(sampler) sampler$data@levels.seen[[2L]]
  invisible(sampler$run(50L, 5L))
  sampler$setPredictor(
    factor(replace(inUse, moved, "x"), around, ordered = ordered),
    "g",
    forceUpdate = TRUE
  )
  expect_identical(seenIn(sampler), 3:7)
  means <- rowMeans(sampler$run(200L, 50L)$train)
  expect_true(mean(means[moved]) > mean(means[-moved]) + 3)

  # and stays so once no row has it: a copy, a reload and a sampler handed its
  # own data go on as the sampler does
  sampler$setPredictor(
    factor(inUse, around, ordered = ordered),
    "g",
    forceUpdate = TRUE
  )
  expect_identical(seenIn(sampler), 3:7)
  sampler$storeState()
  duplicate <- sampler$copy()
  reloaded <- reloadOf(sampler)
  handed <- sampler$copy()
  handed$setData(handed$data)
  draws <- duplicate$run(0L, 50L)
  expect_identical(reloaded$run(0L, 50L), draws)
  expect_equal(handed$run(0L, 50L), draws, tolerance = 1e-10)
  expect_equal(sampler$run(0L, 50L), draws, tolerance = 1e-10)

  # new data are read by their own rows, whatever table they come with
  sampler$setData(dbartsData(frameOf(used, ordered), y))
  expect_identical(seenIn(sampler), 3:6)
}

# another sampler's data bring its record: with the columns in another order
# it moves with them, and an entry that is in another level table is dropped
sampler <- samplerOf(frameOf(around), y)
donorOf <- function(levels, given) {
  donor <- samplerOf(frameOf(levels)[c("g", "a")], y)
  donor$setPredictor(factor(given, levels), "g", forceUpdate = TRUE)
  donor$data
}
sampler$setData(donorOf(used, rev(inUse)))
expect_identical(sampler$data@levels.seen, list(NULL, 3:6))
sampler$setData(donorOf(around, sub("k", "x", inUse)))
expect_identical(sampler$data@levels.seen, list(NULL, 3:7))

# an object that records nothing is read as its rows are, one saved before
# there was a record among them; a record that fits no data is refused
none <- dbartsData(frameOf(around), y)
expect_null(none@levels.seen)
draws <- samplerOf(none)$run(0L, 50L)
old <- none
attr(old, "levels.seen") <- NULL
expect_false(methods::.hasSlot(old, "levels.seen"))
expect_identical(samplerOf(old)$run(0L, 50L), draws)
none@levels.seen <- list(NULL)
expect_error(validObject(none), "'levels.seen' must be NULL or a list")
