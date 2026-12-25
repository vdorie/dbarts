# $setPredictor reads a data frame the same way with 'column' and without, and
# $setTestPredictor with 'column': its
# columns matched to the sampler's by name, factors coded by label, and a sparse
# column kept sparse.

if (!requireNamespace("Matrix", quietly = TRUE)) {
  exit_file("Matrix is not installed")
}

n <- 60L
set.seed(1L)
f <- factor(rep(c("a", "a", "a", "b", "c"), 12L))
s <- Matrix::sparseVector(rnorm(12L), sort(sample(n, 12L)), n)
y <- rnorm(n)
dense <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
sparse <- dense
sparse$s <- s
sparse$sf <- dbarts::sparseFactor(f)
sparse$f <- f
reversed <- function(data) {
  for (k in seq_along(data)) {
    data[[k]] <- if (methods::is(data[[k]], "sparseFactor")) {
      dbarts::sparseFactor(rev(f))
    } else if (methods::is(data[[k]], "sparseVector")) {
      data[[k]][n:1L]
    } else {
      rev(data[[k]])
    }
  }
  data
}
samplerOf <- function(data) {
  set.seed(4L)
  sampler <- dbarts::dbarts(
    data,
    y,
    n.trees = 5L,
    control = dbarts::dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 5L,
      verbose = FALSE,
      updateState = FALSE
    )
  )
  invisible(sampler$run(3L, 1L))
  sampler
}
predictors <- function(sampler) {
  dbarts:::dataPredictors(sampler$data)
}
values <- function(sampler) unname(as.matrix(predictors(sampler)))

# -- whole frames and several columns, in either order

for (data in list(dense, sparse)) {
  before <- values(samplerOf(data))
  new <- reversed(data)
  backward <- rev(names(new))
  whole <- samplerOf(data)
  whole$setPredictor(new)
  expect_equal(values(whole), before[n:1L, ])
  draws <- whole$run(0L, 2L)$train
  calls <- list(
    function(sampler) sampler$setPredictor(new[backward]),
    function(sampler) {
      sampler$setPredictor(new, column = names(new), forceUpdate = TRUE)
    },
    function(sampler) {
      sampler$setPredictor(new[backward], names(new), forceUpdate = TRUE)
    },
    function(sampler) {
      sampler$setPredictor(new, column = backward, forceUpdate = TRUE)
    }
  )
  for (call in calls) {
    sampler <- samplerOf(data)
    call(sampler)
    expect_equal(values(sampler), before[n:1L, ])
    expect_identical(sampler$run(0L, 2L)$train, draws)
  }
  # some of the columns, the others left as they were
  sampler <- samplerOf(data)
  some <- names(data)[2L:length(data)]
  sampler$setPredictor(new[some], column = some, forceUpdate = TRUE)
  expect_equal(values(sampler)[, 1L], before[, 1L])
  expect_equal(values(sampler)[, -1L], before[n:1L, -1L])
}

# a sparse column stays sparse, and goes into a dense one as its values
sampler <- samplerOf(sparse)
sampler$setPredictor(reversed(sparse))
expect_true(dbarts:::predictorColumnIsSparseBacked(predictors(sampler), 3L))
expect_true(dbarts:::predictorColumnIsSparseBacked(predictors(sampler), 4L))
filled <- dense
filled$s <- as.numeric(s)
sampler <- samplerOf(filled)
sampler$setPredictor(reversed(sparse[1L:3L]))
expect_equal(values(sampler)[, 3L], rev(filled$s))

# a sparse factor whose levels come in another order is coded by label
sampler <- samplerOf(sparse)
other <- sparse
other$sf <- dbarts::sparseFactor(factor(f, levels = c("c", "b", "a")))
sampler$setPredictor(other)
expect_equal(values(sampler), values(samplerOf(sparse)))
sampler$setPredictor(other["sf"], column = "sf", forceUpdate = TRUE)
expect_equal(values(sampler), values(samplerOf(sparse)))

# a matrix with column names is matched by them, dense or sparse, and one
# without is read by position
sampler <- samplerOf(dense)
swapped <- as.matrix(reversed(dense))[, 2:1]
sampler$setPredictor(swapped, column = c("x1", "x2"), forceUpdate = TRUE)
expect_equal(values(sampler), unname(swapped[, 2:1]))
sampler <- samplerOf(dense)
sampler$setPredictor(
  methods::as(swapped, "CsparseMatrix"),
  column = c("x1", "x2"),
  forceUpdate = TRUE
)
expect_equal(values(sampler), unname(swapped[, 2:1]))
sampler$setPredictor(unname(swapped), column = 1:2, forceUpdate = TRUE)
expect_equal(values(sampler), unname(swapped))
expect_error(
  sampler$setPredictor(cbind(k = y, x2 = y), column = c("x1", "x2")),
  paste0(
    "names that are not those of 'column': the columns given are 'k' and 'x2' ",
    "and 'column' asks for 'x1' and 'x2'; .* or give a matrix with no column ",
    "names"
  )
)
for (x in list(dense[0L], numeric())) {
  expect_error(sampler$setPredictor(x, column = integer()), "'column' is empty")
}

# -- the same of $setTestPredictor's columns

testValues <- function(sampler) unname(as.matrix(sampler$data@x.test))
twoFactors <- data.frame(
  p = f,
  q = factor(rev(as.character(f)), levels = levels(f))
)
for (data in list(dense, sparse, twoFactors)) {
  new <- reversed(data)
  if (identical(names(data), names(twoFactors))) {
    new <- data.frame(p = twoFactors$q, q = twoFactors$q)
    new$q[1:9] <- "b"
  }
  sampler <- samplerOf(data)
  sampler$setTestPredictor(new)
  whole <- testValues(sampler)
  for (given in list(new, new[rev(names(new))])) {
    sampler$setTestPredictor(data)
    sampler$setTestPredictor(given, column = names(new))
    expect_equal(testValues(sampler), whole)
  }
}
# the test rows keep their own storage, whatever the training rows have
sampler <- samplerOf(sparse[1:3])
sampler$setTestPredictor(filled)
sampler$setTestPredictor(reversed(sparse[1:3]), column = names(filled))
expect_equal(testValues(sampler), unname(as.matrix(filled))[n:1L, ])
sampler <- samplerOf(filled)
sampler$setTestPredictor(sparse[1:3])
sampler$setTestPredictor(reversed(sparse[1:3]), column = names(filled))
expect_equal(testValues(sampler), unname(as.matrix(filled))[n:1L, ])
expect_true(dbarts:::predictorColumnIsSparseBacked(sampler$data@x.test, 3L))
sampler <- samplerOf(dense)
sampler$setTestPredictor(dense)
sampler$setTestPredictor(swapped, column = c("x1", "x2"))
expect_equal(testValues(sampler), unname(swapped[, 2:1]))
expect_error(
  sampler$setTestPredictor(cbind(k = y, x2 = y), column = c("x1", "x2")),
  "\\$setTestPredictor: names that are not those of 'column'"
)
expect_error(
  sampler$setTestPredictor(dense, column = "x1"),
  "'x.test' must have 1 column(s)",
  fixed = TRUE
)

# one column given for one is taken whatever its name, its kind and labels
# still checked
one <- reversed(sparse)
sampler <- samplerOf(sparse)
sampler$setTestPredictor(sparse)
for (name in names(sparse)) {
  given <- one[name]
  names(given) <- "k"
  sampler$setPredictor(given, column = name, forceUpdate = TRUE)
  sampler$setTestPredictor(given, column = name)
}
expect_equal(values(sampler), before[n:1L, ])
expect_equal(testValues(sampler), before[n:1L, ])
for (given in list(
  cbind(k = y),
  Matrix::Matrix(cbind(k = y), sparse = TRUE),
  data.frame(k = y)
)) {
  sampler <- samplerOf(sparse)
  sampler$setTestPredictor(sparse)
  sampler$setPredictor(given, column = "x1", forceUpdate = TRUE)
  sampler$setTestPredictor(given, column = "x1")
  expect_equal(values(sampler)[, 1L], y)
  expect_equal(testValues(sampler)[, 1L], y)
}
# and a one-dimensional array is its vector, of numbers or of labels
sampler <- samplerOf(sparse)
sampler$setTestPredictor(sparse)
labels <- array(rev(as.character(f)), n)
sampler$setPredictor(array(y, n), column = "x1", forceUpdate = TRUE)
sampler$setPredictor(labels, column = "f", forceUpdate = TRUE)
sampler$setTestPredictor(array(y, n), column = "x1")
sampler$setTestPredictor(labels, column = "f")
for (held in list(values(sampler), testValues(sampler))) {
  expect_equal(held[, 1L], y)
  expect_equal(held[, 5L], before[n:1L, 5L])
}
for (set in list(sampler$setPredictor, sampler$setTestPredictor)) {
  expect_error(set(data.frame(k = f), column = "x1"), "'x1' is numeric")
  expect_error(set(data.frame(k = y), column = "f"), "'f' is categorical")
  expect_error(set(cbind(k = y), column = "f"), "'f' is categorical")
  unknown <- data.frame(k = factor(rep("z", n)))
  expect_error(set(unknown, column = "f"), "'f' has .*'z'")
}

# one column, row by row
sampler <- samplerOf(sparse)
installed <- sampler$setPredictor(
  reversed(sparse)["x1"],
  column = "x1",
  forceUpdate = "partial"
)
expect_equal(length(installed), n)
expect_equal(
  values(sampler)[, 1L],
  ifelse(installed, rev(dense$x1), dense$x1)
)

# -- what is refused, by column, the sampler left as it was

sampler <- samplerOf(sparse)
before <- values(sampler)
changed <- function(name, value) {
  data <- sparse
  data[[name]] <- value
  data
}
refused <- function(data, pattern) {
  expect_error(sampler$setPredictor(data), pattern)
  expect_error(sampler$setPredictor(data, column = names(sparse)), pattern)
}
refused(changed("s", f), "column 's' is numeric in the sampler")
refused(changed("x1", as.character(f)), "column 'x1' is numeric in the sampler")
refused(changed("sf", s), "column 'sf' is categorical; .*, not numbers")
refused(
  changed("f", as.numeric(f)),
  "column 'f' is categorical; .* not numbers"
)
z <- factor(rep(c("a", "b", "z"), 20L))
refused(
  changed("sf", dbarts::sparseFactor(z)),
  "column 'sf' has label 'z' not among its training levels"
)
refused(changed("f", z), "column 'f' has label 'z' not among its training")
renamed <- sparse
names(renamed)[3L] <- "q"
refused(renamed, "names that are not .*'q'.*name them as the sampler does$")
listed <- sparse
listed$x1 <- as.list(seq_len(n))
refused(listed, "column 'x1' cannot be converted to a predictor")
expect_error(
  sampler$setPredictor(sparse, column = c("x1", "q")),
  "column 'q' not found in current X"
)
expect_error(
  sampler$setPredictor(sparse[1L:3L], column = 1L:2L),
  "'x' must have 2 column(s)",
  fixed = TRUE
)
expect_error(
  sampler$setPredictor(sparse[1L:2L], column = c(1L, 9L)),
  "column '9' is out of range"
)
expect_identical(values(sampler), before)
