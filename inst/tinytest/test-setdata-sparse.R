# $setData reads new predictors as a creation does, whatever storage they and
# those they replace are held in. With each sparse column stored as codes (a
# density threshold of 0) the draws are those of the same values held dense, bit
# for bit; stored as rank bitmaps, sums run over the rows in another order, and
# the draws agree to rounding.

if (!requireNamespace("Matrix", quietly = TRUE)) {
  exit_file("Matrix not available")
}

control <- function(threshold, n.threads = 1L) {
  dbartsControl(
    n.chains = 2L,
    n.threads = n.threads,
    n.samples = 5L,
    seed = 11L,
    verbose = FALSE,
    updateState = FALSE,
    keepTrees = FALSE,
    sparseDensityThreshold = threshold
  )
}
draws <- function(sampler) {
  sampler$run(2L, 5L)[c("train", "test", "sigma", "varcount")]
}

# ---- one set of rows in each storage ----

# u is dense everywhere; v and w are mostly zero; f has uncommon levels
rowsOf <- function(n, seed) {
  set.seed(seed)
  zeros <- function(density) {
    ifelse(runif(n) < density, round(runif(n) + 0.1, 2), 0)
  }
  frame <- data.frame(
    u = round(runif(n), 2),
    v = zeros(0.15),
    w = zeros(0.5),
    f = factor(
      sample(letters[1:6], n, TRUE, c(10, 1, 1, 1, 1, 1)),
      levels = letters[1:6]
    )
  )
  frame$y <- 3 *
    (frame$v > 0) +
    2 * frame$w -
    2 * (frame$f %in% c("b", "e")) +
    rnorm(n, 0, 0.3)
  frame
}
predictors <- c("u", "v", "w", "f")
numbers <- c("u", "v", "w")

# how the same predictors are held
storages <- list(
  # a plain matrix, the oracle for a dgCMatrix
  matrix = function(rows) as.matrix(rows[numbers]),
  dgCMatrix = function(rows) {
    methods::as(
      Matrix::Matrix(as.matrix(rows[numbers]), sparse = TRUE),
      "dgCMatrix"
    )
  },
  # a data frame with every column dense, the oracle for one with sparse ones
  frame = function(rows) rows[predictors],
  mixed = function(rows) {
    x <- rows["u"]
    x$v <- methods::as(rows$v, "sparseVector")
    x$w <- methods::as(rows$w, "sparseVector")
    x$f <- sparseFactor(rows$f)
    x
  }
)
oracles <- c(dgCMatrix = "matrix", mixed = "frame")

before <- rowsOf(120L, 1L)
after <- list(
  same = rowsOf(120L, 2L),
  more = rowsOf(170L, 3L),
  fewer = rowsOf(70L, 4L)
)
tested <- rowsOf(15L, 5L)

expect_true(
  dbarts:::predictorSourceIsSparse(
    dbarts:::dataPredictors(dbartsData(storages$mixed(before), before$y))
  )
)

# ---- models ----

classOf <- function(y) {
  factor(
    c("a", "b", "c")[1L + (y > 0.2) + (y > 1.5)],
    levels = c("a", "b", "c")
  )
}
models <- list(
  gaussian = list(
    response = function(rows) rows$y,
    create = function(x, y, ...) {
      dbarts(x, y, sigest = 0.5, n.trees = 8L, control = control(...))
    }
  ),
  binary = list(
    response = function(rows) as.double(rows$y > 0.5),
    create = function(x, y, ...) {
      dbarts(x, y, n.trees = 8L, control = control(...))
    }
  ),
  multinomial = list(
    response = function(rows) classOf(rows$y),
    create = function(x, y, ...) {
      dbarts(
        x,
        y,
        family = "multinomial",
        n.trees = 6L,
        control = control(...)
      )
    }
  ),
  variance = list(
    response = function(rows) rows$y,
    create = function(x, y, ...) {
      dbarts(
        x,
        y,
        variance = varianceForest(n.trees = 4L),
        sigest = 0.5,
        n.trees = 8L,
        control = control(...)
      )
    }
  ),
  linear = list(
    response = function(rows) rows$y,
    create = function(x, y, ...) {
      dbarts(
        x,
        y,
        leaf.prior = linear("u"),
        sigest = 0.5,
        n.trees = 8L,
        control = control(...)
      )
    }
  )
)

# A sampler of `from` rows that has run, given `to` rows and run on. `test` is
# how test rows are held, NULL for none.
replaced <- function(model, from, to, rows, threshold, test = NULL) {
  y <- models[[model]]$response
  sampler <- models[[model]]$create(
    storages[[from]](before),
    y(before),
    threshold
  )
  first <- draws(sampler)
  sampler$setData(
    if (is.null(test)) {
      dbartsData(storages[[to]](rows), y(rows))
    } else {
      dbartsData(storages[[to]](rows), y(rows), storages[[test]](tested))
    }
  )
  list(first, draws(sampler))
}

for (model in names(models)) {
  for (sparse in names(oracles)) {
    dense <- oracles[[sparse]]
    # a linear leaf reads a dense column, which a dgCMatrix has none of
    if (model == "linear" && sparse == "dgCMatrix") {
      next
    }
    for (size in names(after)) {
      info <- paste(model, sparse, size)
      oracle <- replaced(model, dense, dense, after[[size]], 0)
      for (threshold in c(0, 1)) {
        agree <- if (threshold == 0) expect_identical else expect_equal
        # sparse for sparse, and into and out of sparse storage
        agree(
          replaced(model, sparse, sparse, after[[size]], threshold),
          oracle,
          info = paste(info, threshold)
        )
        agree(
          replaced(model, dense, sparse, after[[size]], threshold),
          oracle,
          info = paste(info, threshold, "from dense")
        )
        agree(
          replaced(model, sparse, dense, after[[size]], threshold),
          oracle,
          info = paste(info, threshold, "to dense")
        )
      }
    }
    # test rows held either way beside training rows held either way
    oracle <- replaced(model, dense, dense, after$more, 0, dense)
    expect_true(length(oracle[[2L]]$test) > 0L, info = info)
    for (to in c(sparse, dense)) {
      for (test in c(sparse, dense)) {
        info <- paste(model, sparse, "test", to, test)
        expect_identical(
          replaced(model, sparse, to, after$more, 0, test),
          oracle,
          info = info
        )
        expect_equal(
          replaced(model, sparse, to, after$more, 1, test),
          oracle,
          info = info
        )
      }
    }
  }
}

# ---- a sampler's own data change nothing, in any storage ----

stateOf <- function(sampler) {
  sampler$storeState()
  serialize(sampler$state, NULL)
}
for (model in names(models)) {
  y <- models[[model]]$response(before)
  for (storage in names(storages)) {
    if (model == "linear" && storage == "dgCMatrix") {
      next
    }
    for (threshold in c(0, 1)) {
      info <- paste(model, storage, threshold)
      made <- function() {
        sampler <- models[[model]]$create(
          storages[[storage]](before),
          y,
          threshold
        )
        # points no derivation gives, so that a call that derives them shows
        sampler$setCutPoints(list(c(0.35, 0.6)), "v")
        invisible(draws(sampler))
        sampler
      }
      sampler <- made()
      trees <- sampler$getTrees(current = TRUE)
      fits <- sampler$predict(storages[[storage]](tested))
      grid <- sampler$data@cutPoints
      sampler$setData(sampler$data)
      expect_identical(sampler$data@cutPoints, grid, info = info)
      expect_identical(
        sampler$getTrees(current = TRUE),
        trees,
        info = info
      )
      expect_equal(
        sampler$predict(storages[[storage]](tested)),
        fits,
        info = info
      )
      expect_equal(draws(sampler), draws(made()), info = info)
    }
  }
}

# ---- a sampler made on the new data takes the trees and draws the same ----

for (sparse in names(oracles)) {
  for (threshold in c(0, 1)) {
    sampler <- dbarts(
      storages[[sparse]](before),
      before$y,
      storages[[sparse]](tested),
      sigest = 0.5,
      n.trees = 8L,
      control = control(threshold)
    )
    invisible(draws(sampler))
    sampler$setData(
      dbartsData(
        storages[[sparse]](after$more),
        after$more$y,
        storages[[sparse]](tested)
      )
    )
    created <- sampler$copy()
    expect_identical(
      draws(sampler),
      draws(created),
      info = paste(sparse, threshold)
    )
  }
}

# ---- a factor's uncommon levels as indicator columns, stored sparse ----

indicators <- function(rows) {
  dbartsData(y ~ u + v + w + f, rows, factors = "indicators")
}
asDense <- function(data) {
  built <- dbarts:::resolveDataObject(data)
  dbartsData(as.matrix(built@x), built@y)
}
expect_true(
  dbarts:::predictorSourceIsSparse(
    dbarts:::resolveDataObject(indicators(before))@x
  )
)
throughIndicators <- function(as, threshold) {
  sampler <- dbarts(
    as(indicators(before)),
    sigest = 0.5,
    n.trees = 8L,
    control = control(threshold)
  )
  lapply(after, function(rows) {
    sampler$setData(as(indicators(rows)))
    draws(sampler)
  })
}
oracle <- throughIndicators(asDense, 0)
expect_identical(throughIndicators(identity, 0), oracle)
expect_equal(throughIndicators(identity, 1), oracle)

# ---- columns and levels are matched by name in the storage they have ----

given <- function(x, x.test, threshold) {
  sampler <- dbarts(
    storages$mixed(before),
    before$y,
    storages$mixed(tested),
    sigest = 0.5,
    n.trees = 8L,
    control = control(threshold)
  )
  invisible(draws(sampler))
  sampler$setData(dbartsData(x, after$more$y, x.test))
  list(draws(sampler), dbarts:::dataPredictors(sampler$data))
}
# another order of the columns, of the levels, and another reference level
rewritten <- function(rows, reference) {
  x <- storages$mixed(rows)[c("f", "w", "u", "v")]
  x$f <- sparseFactor(
    factor(as.character(rows$f), levels = c("d", "a", "f", "c", "b", "e")),
    reference = reference
  )
  x
}
for (threshold in c(0, 1)) {
  agree <- if (threshold == 0) expect_identical else expect_equal
  plain <- given(storages$mixed(after$more), storages$mixed(tested), threshold)
  # the training and the test rows name their references apart
  for (references in list(c("a", "a"), c("a", "e"), c("e", "a"))) {
    moved <- given(
      rewritten(after$more, references[1L]),
      rewritten(tested, references[2L]),
      threshold
    )
    info <- paste(c(threshold, references), collapse = " ")
    agree(moved[[1L]], plain[[1L]], info = info)
    expect_identical(
      as.data.frame(moved[[2L]]),
      as.data.frame(plain[[2L]]),
      info = info
    )
  }
}

# ---- data that declare fewer levels leave the sampler every level it had ----

# the draws after the call, those of a copy, and those after a level the data
# did not declare comes back
fewerLevels <- function(storage, threshold) {
  sampler <- dbarts(
    storages[[storage]](before),
    before$y,
    sigest = 0.5,
    n.trees = 8L,
    control = control(threshold)
  )
  invisible(draws(sampler))
  rows <- after$more[after$more$f %in% c("a", "c", "d"), ]
  rows$f <- factor(as.character(rows$f), levels = c("a", "d", "c"))
  sampler$setData(dbartsData(storages[[storage]](rows), rows$y))
  copied <- sampler$copy()
  first <- draws(sampler)
  expect_identical(draws(copied), first, info = paste(storage, threshold))
  rows$f <- factor(rep_len(c("a", "f"), nrow(rows)), levels = letters[1:6])
  sampler$setPredictor(rows$f, "f", forceUpdate = TRUE)
  list(first, draws(sampler))
}
oracle <- fewerLevels("frame", 0)
expect_identical(fewerLevels("mixed", 0), oracle)
expect_equal(fewerLevels("mixed", 1), oracle)

# ---- cut points kept, and missing values ----

keptGrid <- function(storage, threshold) {
  sampler <- dbarts(
    storages[[storage]](before),
    before$y,
    sigest = 0.5,
    n.trees = 8L,
    control = control(threshold)
  )
  invisible(draws(sampler))
  grid <- sampler$data@cutPoints
  missing <- after$more
  missing$v[c(2L, 9L)] <- NA
  sampler$setData(
    dbartsData(storages[[storage]](missing), missing$y),
    updateCutPoints = "none"
  )
  expect_identical(sampler$data@cutPoints, grid, info = storage)
  draws(sampler)
}
for (sparse in names(oracles)) {
  oracle <- keptGrid(oracles[[sparse]], 0)
  expect_identical(keptGrid(sparse, 0), oracle, info = sparse)
  expect_equal(keptGrid(sparse, 1), oracle, info = sparse)
}

# ---- a refused call leaves the sampler as it was ----

held <- dbarts(
  storages$mixed(before),
  before$y,
  leaf.prior = linear("u"),
  sigest = 0.5,
  n.trees = 8L,
  control = control(1)
)
twin <- held$copy()
invisible(draws(held))
invisible(draws(twin))
# what each refusal says, and the replacement's predictors and test predictors
x <- storages$mixed(after$more)
x.test <- storages$mixed(tested)
sparseLeaf <- function(x) {
  x$u <- methods::as(x$u, "sparseVector")
  x
}
otherLevels <- x
otherLevels$f <- sparseFactor(factor(rep(c("a", "zz"), length.out = nrow(x))))
otherType <- x
otherType$v <- factor(rep(c("a", "b"), length.out = nrow(x)))
refusals <- list(
  list("plain numeric columns, not sparse ones: 'u'", sparseLeaf(x), NULL),
  list("leaf covariate", x, sparseLeaf(x.test)),
  list("zz", otherLevels, NULL),
  list("same predictor types", otherType, NULL)
)
state <- stateOf(held)
data <- held$data
for (refusal in refusals) {
  expect_error(
    held$setData(dbartsData(refusal[[2L]], after$more$y, refusal[[3L]])),
    pattern = refusal[[1L]]
  )
  expect_identical(stateOf(held), state, info = refusal[[1L]])
  expect_identical(held$data, data, info = refusal[[1L]])
}
expect_identical(draws(held), draws(twin))
