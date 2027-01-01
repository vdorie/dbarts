# A row out of the likelihood, by the mask, by no trials or by a weight of 0,
# has no part in the value of a leaf that a change of the data merges, in a
# sampler or in its copy. Each merged leaf is held to the mean of the leaves it
# replaces weighted by their rows in, found here from the trees' own splits.
n <- 300L
set.seed(5)
x <- cbind(a = sort(runif(n)))
# a stretch in which two rows of three are out, so that they would tell
rowsIn <- x[, 1L] < 0.35 |
  x[, 1L] > 0.65 |
  rep_len(c(FALSE, FALSE, TRUE), n)
f <- 2 * sin(12 * x[, 1L])
y <- f + rnorm(n, sd = 0.3)
yBinary <- as.double(y > 0)
probs <- cbind(u = exp(f), v = 1, w = exp(-f))
counts <- t(apply(probs, 1L, function(p) rmultinom(1L, 5L, p)))
colnames(counts) <- colnames(probs)

control <- function(seed, n.chains = 1L) {
  dbartsControl(
    n.chains = n.chains,
    n.threads = 1L,
    updateState = FALSE,
    seed = seed
  )
}
fit <- function(seed, x, y, ...) {
  dbarts(x, y, ..., n.trees = 1L, control = control(seed))
}
masked <- function(sampler) {
  sampler$setActiveRows(as.double(rowsIn))
  sampler
}

# each tree's leaf values and cuts, both from left to right
treesOf <- function(sampler) {
  trees <- sampler$getTrees(current = TRUE)
  id <- paste(if (is.null(trees$forest)) 1L else trees$forest, trees$tree)
  lapply(split(trees, factor(id, unique(id))), function(tree) {
    isLeaf <- tree$var == -1L
    list(values = tree$value[isLeaf], cuts = sort(tree$value[!isLeaf]))
  })
}
# the merged leaves of the trees that have one, each with the means over the
# rows in and over all rows of the leaves it replaces, the rows being at 'x'
mergedLeaves <- function(before, after, x) {
  do.call(
    rbind,
    Map(
      function(b, a) {
        merged <- which(!(a$values %in% b$values))
        if (length(merged) != 1L) {
          return(NULL)
        }
        numLeaves <- length(b$values)
        replaced <- merged:(numLeaves - (length(a$values) - merged))
        leaf <- findInterval(x[, 1L], b$cuts, left.open = TRUE) + 1L
        meanOver <- function(leaf) {
          weights <- tabulate(leaf, numLeaves)[replaced]
          if (sum(weights) == 0L) {
            weights[] <- 1L
          }
          sum(weights * b$values[replaced]) / sum(weights)
        }
        c(
          value = a$values[merged],
          rowsIn = meanOver(leaf[rowsIn]),
          allRows = meanOver(leaf)
        )
      },
      before,
      after
    )
  )
}
# 'change' applied to a sampler and to its copy, over several seeds
checkMerges <- function(make, change, xAfter, info) {
  merged <- NULL
  for (seed in 1:20) {
    sampler <- make(seed)
    invisible(sampler$run(60L, 1L))
    copied <- sampler$copy()
    before <- treesOf(sampler)
    change(sampler)
    change(copied)
    after <- treesOf(sampler)
    expect_equal(treesOf(copied), after, tolerance = 1e-12, info = info)
    merged <- rbind(merged, mergedLeaves(before, after, xAfter))
  }
  expect_equal(
    merged[, "value"],
    merged[, "rowsIn"],
    tolerance = 1e-10,
    info = info
  )
  # and the rows out would have told in some of them
  expect_true(
    sum(abs(merged[, "rowsIn"] - merged[, "allRows"]) > 1e-3) >= 3L,
    info = info
  )
}

# --- rows out as the grid moves ------------------------------------------------
xNarrow <- 0.45 + 0.05 * x
multinomial <- list(
  mask = list(
    make = function(seed) masked(fit(seed, x, counts, family = "multinomial")),
    data = dbartsData(xNarrow, counts = counts)
  ),
  trials = list(
    make = function(seed) {
      suppressWarnings(fit(seed, x, counts * rowsIn, family = "multinomial"))
    },
    data = suppressWarnings(dbartsData(xNarrow, counts = counts * rowsIn))
  ),
  weights = list(
    make = function(seed) {
      fit(
        seed,
        x,
        counts,
        family = "multinomial",
        weights = as.double(rowsIn)
      )
    },
    data = dbartsData(xNarrow, counts = counts, weights = as.double(rowsIn))
  )
)
for (name in names(multinomial)) {
  case <- multinomial[[name]]
  changes <- list(
    setData = function(s) suppressWarnings(s$setData(case$data)),
    setPredictor = function(s) {
      s$setPredictor(xNarrow, forceUpdate = TRUE, updateCutPoints = "value")
    },
    setCutPoints = function(s) s$setCutPoints(c(0.45, 0.55), 1L)
  )
  for (change in names(changes)) {
    checkMerges(
      case$make,
      changes[[change]],
      x,
      paste("multinomial", name, change)
    )
  }
}

# --- new data that carry a mask, on the grid in force ---------------------------
# no new row is in (0.3, 0.6), so leaves there are emptied; the rows merged are
# the new ones
xVacated <- x
inside <- x[, 1L] > 0.3 & x[, 1L] < 0.6
xVacated[inside, 1L] <- x[inside, 1L] / 2
families <- list(
  gaussian = function(seed, x) fit(seed, x, y),
  probit = function(seed, x) fit(seed, x, yBinary, family = "probit"),
  multinomial = function(seed, x) fit(seed, x, counts, family = "multinomial")
)
for (name in names(families)) {
  carrying <- masked(families[[name]](1L, xVacated))$data
  checkMerges(
    function(seed) families[[name]](seed, x),
    function(s) {
      s$setData(carrying, updateCutPoints = "none", updateScale = FALSE)
    },
    xVacated,
    paste(name, "new data with a mask")
  )
}

# the mask is then the sampler's own, in every chain and beside a variance
# forest, and draws on as one set after the data
makers <- list(
  "two chains" = function(x) {
    dbarts(x, y, n.trees = 5L, control = control(3L, n.chains = 2L))
  },
  "variance forest" = function(x) {
    dbarts(
      x,
      y,
      variance = varianceForest(n.trees = 2L),
      n.trees = 5L,
      control = control(3L, n.chains = 2L)
    )
  }
)
for (name in names(makers)) {
  carrying <- masked(makers[[name]](xVacated))$data
  byData <- makers[[name]](x)
  bySetter <- makers[[name]](x)
  byData$setData(carrying, updateCutPoints = "value", updateScale = FALSE)
  bySetter$setData(dbartsData(xVacated, y))
  expect_identical(
    model.frame(byData$data)[["(active)"]],
    as.double(rowsIn),
    info = name
  )
  bySetter$setActiveRows(as.double(rowsIn))
  expect_identical(byData$run(0L, 3L), bySetter$run(0L, 3L), info = name)
}

# a mask that is not 0s and 1s is refused before anything moves
refused <- dbarts:::engineData(dbartsData(xVacated, y))
refused@active <- replace(as.double(rowsIn), 5L, 0.5)
sampler <- makers[["two chains"]](x)
twin <- makers[["two chains"]](x)
expect_error(sampler$setData(refused), "0 or 1")
expect_identical(sampler$run(0L, 3L), twin$run(0L, 3L))
