# The engine pointer holds exactly the R vectors its store points into: a CSC
# build's @i and @x, which R must neither free nor change while a column
# quantizes from them, until every CSC column owns its values, and nothing
# for a dense build, so a saved dense sampler writes its data once. A
# finalizer on an environment a data object carries says when the object is
# freed.

if (!requireNamespace("Matrix", quietly = TRUE)) {
  exit_file("Matrix not available")
}

control <- dbartsControl(
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)

attachProbe <- function(data, counter) {
  probe <- new.env()
  reg.finalizer(probe, function(e) counter$freed <- counter$freed + 1L)
  attr(data, "probe") <- probe
  data
}

set.seed(7L)
n <- 120L
p <- 4L
x <- matrix(rnorm(n * p), n, p)
y <- x[, 1L] + rnorm(n, 0, 0.5)

# a saved dense sampler writes its data once: the pointer serializes without it
sampler <- dbarts(x, y, n.trees = 10L, control = control)
invisible(sampler$run())
expect_true(length(serialize(sampler$data, NULL)) > 1024L)
expect_true(length(serialize(sampler$pointer, NULL)) < 1024L)
sampler$setData(dbartsData(x + 0.01, y))
expect_true(length(serialize(sampler$pointer, NULL)) < 1024L)

# the data a dense sampler was created from is let go at its first $setData,
# while the sampler lives
counter <- new.env()
counter$freed <- 0L
sampler.created <- local(
  dbarts(
    attachProbe(dbartsData(x, y), counter),
    n.trees = 10L,
    control = control
  )
)
invisible(gc())
invisible(gc())
expect_equal(counter$freed, 0L)
sampler.created$setData(dbartsData(x + 0.01, y))
invisible(gc())
invisible(gc())
expect_equal(counter$freed, 1L)
rm(sampler.created)

# a CSC build points into its dgCMatrix's @i and @x for the store's life, so
# the pointer holds those two vectors, of a bare dgCMatrix and of a mixed
# container's sparse part alike. The two are measured serialized together, as
# the pointer writes them, so the stream header, whose length follows the
# locale's encoding name, is counted once on both sides.
slicesBytes <- function(sparse) {
  length(serialize(list(sparse@i, sparse@x), NULL))
}
x.dense <- matrix(0, n, p)
for (j in seq_len(p)) {
  nonzero <- runif(n) < 0.2
  x.dense[nonzero, j] <- 0.5 + runif(sum(nonzero))
}
y.sparse <- x.dense[, 1L] + rnorm(n, 0, 0.3)
sampler.sparse <- dbarts(
  methods::as(x.dense, "CsparseMatrix"),
  y.sparse,
  n.trees = 10L,
  control = control
)
expect_true(
  length(serialize(sampler.sparse$pointer, NULL)) >=
    slicesBytes(dbarts:::dataPredictors(sampler.sparse$data))
)
expect_true(
  length(serialize(sampler.sparse$pointer, NULL)) <
    slicesBytes(dbarts:::dataPredictors(sampler.sparse$data)) + 1024L
)

# a whole $setPredictor leaves every column owning its values, so the
# pointer lets the creation vectors go; later updates and a run read only
# what the store owns
x.next <- x.dense
x.next[x.next == 0] <- 7
sampler.sparse$setPredictor(x.next, forceUpdate = TRUE)
expect_true(length(serialize(sampler.sparse$pointer, NULL)) < 1024L)
invisible(gc(full = TRUE))
sampler.sparse$setPredictor(x.dense[, 2L], column = 2L, forceUpdate = TRUE)
expect_equal(
  as.matrix(dbarts:::dataPredictors(sampler.sparse$data))[, 2L],
  x.dense[, 2L]
)
expect_true(all(is.finite(sampler.sparse$run(0L, 5L)$sigma)))
rm(sampler.sparse)

set.seed(42L)
n.mixed <- 400L
x1 <- rnorm(n.mixed)
sv <- Matrix::sparseVector(
  x = 0.5 + runif(60L),
  i = sort(sample.int(n.mixed, 60L)),
  length = n.mixed
)
sm.dense <- matrix(0, n.mixed, 2L)
for (j in 1:2) {
  nonzero <- runif(n.mixed) < 0.1
  sm.dense[nonzero, j] <- 0.5 + runif(sum(nonzero))
}
x.frame <- data.frame(
  x1 = x1,
  f = factor(sample(c("a", "b", "c"), n.mixed, replace = TRUE))
)
x.frame$sv <- sv
x.frame$sm <- methods::as(sm.dense, "CsparseMatrix")
f.mixed <- 2 * as.double(sv) - 1.5 * x1 + 2 * sm.dense[, 2L]
y.mixed <- f.mixed + rnorm(n.mixed, 0, 0.3)
sampler.mixed <- dbarts(
  x.frame,
  y.mixed,
  n.trees = 10L,
  control = control,
  sigest = 1
)
creationBytes <- slicesBytes(dbarts:::dataPredictors(sampler.mixed$data)$sparse)
expect_true(length(serialize(sampler.mixed$pointer, NULL)) >= creationBytes)
expect_true(
  length(serialize(sampler.mixed$pointer, NULL)) < creationBytes + 1024L
)

# a CSC column's update splices a new sparse part into data@x, leaving the
# creation vectors to the pointer alone; a collection then must not free
# them, which the next column's first update reads (an R-loaded sanitizer
# build reports the read of a freed vector)
sv.new <- as.double(sv)
sv.new[sv.new != 0] <- sv.new[sv.new != 0] * 1.5
sv.new[c(1L, 2L)] <- c(0.9, 1.1)
sampler.mixed$setPredictor(sv.new, column = 3L, forceUpdate = TRUE)
invisible(gc(full = TRUE))
sm1.new <- sm.dense[, 1L] * 2
sampler.mixed$setPredictor(sm1.new, column = 4L, forceUpdate = TRUE)
invisible(gc(full = TRUE))
expect_true(length(serialize(sampler.mixed$pointer, NULL)) >= creationBytes)
# column 5 is the last CSC column still reading its creation slice; once the
# trees split on it, zeroing it is refused and rolled back to that slice,
# which the pointer then still holds
invisible(sampler.mixed$run(20L, 1L))
expect_false(
  sampler.mixed$setPredictor(numeric(n.mixed), column = 5L, forceUpdate = FALSE)
)
expect_true(length(serialize(sampler.mixed$pointer, NULL)) >= creationBytes)
# once column 5 owns its values the pointer holds nothing
sm2.new <- sm.dense[, 2L] + 0.5
sampler.mixed$setPredictor(sm2.new, column = 5L, forceUpdate = TRUE)
expect_true(length(serialize(sampler.mixed$pointer, NULL)) < 1024L)
invisible(gc(full = TRUE))
expect_equal(
  as.matrix(dbarts:::dataPredictors(sampler.mixed$data))[, 3L],
  sv.new
)
expect_equal(
  as.matrix(dbarts:::dataPredictors(sampler.mixed$data))[, 4L],
  sm1.new
)
expect_equal(
  as.matrix(dbarts:::dataPredictors(sampler.mixed$data))[, 5L],
  sm2.new
)
expect_true(all(is.finite(sampler.mixed$run(0L, 5L)$sigma)))
rm(sampler.mixed)

# of k data objects handed to $setData, every one replaced is freed while the
# sampler lives
counter <- new.env()
counter$freed <- 0L
k <- 4L
for (i in seq_len(k)) {
  local({
    data <- dbartsData(x + rnorm(n * p, 0, 1e-3), y)
    sampler$setData(attachProbe(data, counter))
  })
}
invisible(gc())
invisible(gc())
invisible(gc())
expect_true(counter$freed >= k - 1L)
rm(sampler)
invisible(gc())
invisible(gc())
expect_equal(counter$freed, k)

# $setData hands the pointer the vectors of the data it takes and lets go of
# those it held; what a sampler reads after a collection is those, and dense
# data leave nothing to hold. A refused call leaves the ones held
sampler <- dbarts(
  x.frame,
  y.mixed,
  leaf.prior = linear("x1"),
  n.trees = 10L,
  control = control
)
invisible(sampler$run())
x.later <- x.frame
sv.later <- numeric(n.mixed)
sv.later[seq(3L, n.mixed, by = 10L)] <- 2
x.later$sv <- methods::as(sv.later, "sparseVector")
sampler$setData(dbartsData(x.later, y.mixed))
laterBytes <- slicesBytes(dbarts:::dataPredictors(sampler$data)$sparse)
expect_true(laterBytes != creationBytes)
bytes <- length(serialize(sampler$pointer, NULL))
expect_true(bytes >= laterBytes && bytes < laterBytes + 1024L)
x.other <- x.frame
x.other$x1[5L] <- Inf
expect_error(sampler$setData(dbartsData(x.other, y.mixed)), "row 5")
expect_identical(length(serialize(sampler$pointer, NULL)), bytes)
rm(x.later)
invisible(gc(full = TRUE))
sampler$setCutPoints(list(c(0.5, 1, 1.5)), "sv")
expect_true(all(is.finite(sampler$run(0L, 5L)$sigma)))
sampler$setData(dbartsData(
  data.frame(x1 = x1, f = x.frame$f, sv = sv.later, sm = I(sm.dense)),
  y.mixed
))
expect_true(length(serialize(sampler$pointer, NULL)) < 1024L)
