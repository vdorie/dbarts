# A state stored while a column held missing values sends them to a side of
# its rules. Once a forced setPredictor fills them the column holds none and
# can still hold one, so the forced update keeps the directions, and a forced
# setState, copy() and a reload install the state with them, merging the
# leaves the fill emptied as the forced update merged them; without force the
# state is declined where a leaf would merge and installed as stored where
# none would. A sampler built over the filled rows has never seen the columns
# missing: it declines the state and, forced, installs it with the directions
# dropped and a split of the missing values alone merged, and refuses it only
# where the state's own record says the column could not be missing.
source(
  system.file("common", "stateContinuation.R", package = "dbarts"),
  local = TRUE
)
source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)
source(
  system.file("common", "runUntil.R", package = "dbarts"),
  local = TRUE
)

set.seed(83)
n <- 200L
filled <- data.frame(
  x1 = rnorm(n),
  f = factor(sample(letters[1:4], n, replace = TRUE)),
  x2 = rnorm(n)
)
goneX <- seq_len(n) %in% sample(n, 60L)
goneF <- seq_len(n) %in% sample(n, 60L)
y <- ifelse(goneX, 3, filled$x1) +
  ifelse(goneF, -2, as.integer(filled$f) / 2) +
  rnorm(n, sd = 0.2)
holed <- filled
holed$x1[goneX] <- NA
holed$f[goneF] <- NA

control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 3L,
  keepTrees = TRUE,
  updateState = FALSE,
  seed = 17L
)
make <- function(data, seed = control@seed) {
  control@seed <- seed
  dbarts(y ~ x1 + f + x2, data, control = control, n.trees = 20L)
}
# both at once: a leaf one column's fill empties the other's can fill again,
# and a stored tree would then fit rows that an update in two steps merged for
fill <- function(sampler) {
  sampler$setPredictor(filled, forceUpdate = TRUE)
}
# per live tree of the one forest: its split variables, its split and leaf
# values, and whether each rule sends a missing value right
liveTrees <- function(state) {
  forest <- state[[1L]]$forests[[1L]]
  tree <- rep(seq_along(forest$tree.sizes), forest$tree.sizes)
  list(
    vars = split(forest$tree.vars, tree),
    values = split(forest$tree.values, rep(tree, each = 8L)),
    right = split(bitwAnd(as.integer(forest$tree.flags), 1L) == 1L, tree)
  )
}
treeValues <- function(state) {
  lapply(state, function(chain) chain$forests[[1L]]$tree.values)
}
sendsRight <- function(state) {
  flags <- lapply(state, function(chain) chain$forests[[1L]]$tree.flags)
  bitwAnd(as.integer(unlist(flags)), 1L) == 1L
}
savedFields <- c("saved.vars", "saved.values", "saved.sizes", "saved.flags")

sampler <- make(holed)
invisible(sampler$run(50L, 3L))
# on until the trees do not take the filled columns unforced: the fill empties a
# leaf
expect_true(runUntil(sampler, function() {
  !sampler$copy()$setPredictor(filled, forceUpdate = FALSE)
}))
sampler$storeState()
stale <- sampler$state
stored <- liveTrees(stale)
# both the ordinal and the categorical column send missing values right
for (column in 1:2) {
  expect_true(any(unlist(stored$right) & unlist(stored$vars) == column))
}
fill(sampler)

# copy() and a reload re-create over the filled predictors from the stale state
duplicate <- sampler$copy()
reloaded <- reloadOf(sampler)

sampler$storeState()
forced <- sampler$state
# the fill emptied a leaf, so the state is declined and the trees stay the
# forced update's
expect_silent(status <- sampler$setState(stale))
expect_identical(status, FALSE)
sampler$storeState()
expect_identical(sampler$state, forced)
expect_null(sampler$setState(stale, forceUpdate = TRUE))
expect_identical(dbarts:::dataMissingSeen(sampler$data), c(TRUE, TRUE, FALSE))
# rules on a factor column of `levels` levels, in a getTrees listing, that
# split its missing values alone: every level reaching one sent one way, and
# the missing values, which reach it, the other
aloneSplits <- function(trees, column, levels) {
  count <- 0L
  for (rows in split(seq_len(nrow(trees)), trees$tree)) {
    node <- 0L
    walk <- function(reaching, missingReaches) {
      node <<- node + 1L
      row <- trees[rows[node], ]
      if (row$var < 0L) {
        return(invisible())
      }
      if (row$var != column) {
        walk(reaching, missingReaches)
        walk(reaching, missingReaches)
        return(invisible())
      }
      sides <- strsplit(row$directions, "", fixed = TRUE)[[1L]]
      reached <- unique(sides[reaching])
      if (missingReaches && length(reached) == 1L && reached != row$missing) {
        count <<- count + 1L
      }
      walk(reaching & sides == "L", missingReaches && row$missing == "L")
      walk(reaching & sides == "R", missingReaches && row$missing == "R")
    }
    walk(rep(TRUE, levels), TRUE)
  }
  count
}
# a state from a sampler whose columns held missing values is declined for
# the directions the columns cannot route and, forced, installs with them
# dropped and every split of f's missing values alone merged into one leaf,
# whether it holds such a split or not; with its record saying f could not
# be missing, a state holding one contradicts the record and is refused.
# Which of the two a fit stores is its draws', so seeds are tried until each
# has been met
forcedValue <- list(value = NULL, visible = FALSE)
local({
  met <- c(alone = FALSE, none = FALSE)
  for (seed in 17:60) {
    source <- make(holed, seed)
    invisible(source$run(50L, 3L))
    source$storeState()
    stale <- source$state
    alone <- aloneSplits(source$getTrees(current = TRUE), 2L, nlevels(filled$f))
    arm <- if (alone > 0L) "alone" else "none"
    if (met[[arm]]) {
      next
    }
    met[[arm]] <- TRUE
    recipientOf <- function() {
      sampler <- make(filled, seed)
      invisible(sampler$run(5L, 1L))
      # a state does not bring its cut points, and the filled column derives
      # others than the holed one, so the state's are set by hand first
      sampler$setCutPoints(attr(stale, "cutPoints"))
      sampler
    }
    other <- recipientOf()
    expect_identical(
      withVisible(other$setState(stale)),
      list(value = FALSE, visible = TRUE),
      info = arm
    )
    if (arm == "alone") {
      # refused, the sampler left its twin that made no call: its state
      # field, the state its engine holds and its next draws
      contradicting <- stale
      attr(contradicting, "missing.columns")[2L] <- FALSE
      refusing <- recipientOf()
      twin <- recipientOf()
      field <- refusing$state
      for (force in c(FALSE, TRUE)) {
        expect_error(
          refusing$setState(contradicting, forceUpdate = force),
          "state is not consistent with this sampler",
          fixed = TRUE,
          info = arm
        )
      }
      expect_identical(refusing$state, field, info = arm)
      refusing$storeState()
      twin$storeState()
      expect_identical(refusing$state, twin$state, info = arm)
      expect_identical(refusing$run(0L, 3L), twin$run(0L, 3L), info = arm)
    }
    fill(source)
    source$storeState()
    expect_identical(
      withVisible(other$setState(stale, forceUpdate = TRUE)),
      forcedValue,
      info = arm
    )
    other$storeState()
    expect_false(any(sendsRight(other$state)), info = arm)
    expect_identical(
      other$state[[1L]]$forests[[1L]]$tree.vars,
      source$state[[1L]]$forests[[1L]]$tree.vars,
      info = arm
    )
    if (all(met)) {
      break
    }
  }
  expect_identical(met, c(alone = TRUE, none = TRUE))
})
for (route in list(sampler, duplicate, reloaded)) {
  route$storeState()
  statesAgree(route$state, forced)
  expect_identical(treeValues(route$state), treeValues(forced))
  expect_true(any(unlist(liveTrees(route$state)$right)))
  # the saved draws replay by value and keep the directions they were drawn with
  expect_identical(
    route$state[[1L]]$forests[[1L]][savedFields],
    stale[[1L]]$forests[[1L]][savedFields]
  )
  expect_true(all(is.finite(route$run(0L, 3L)$train)))
}

# a tree the fill left no empty leaf in is the stored tree, rule for rule,
# leaf for leaf and direction for direction
restored <- liveTrees(forced)
whole <- lengths(stored$vars) == lengths(restored$vars)
expect_true(any(vapply(stored$right[whole], any, NA)))
expect_identical(restored$vars[whole], stored$vars[whole])
expect_identical(restored$values[whole], stored$values[whole])
expect_identical(restored$right[whole], stored$right[whole])

# a column that still holds missing values keeps its directions too: the state
# reinstalls as it was stored, and draws the same from it each time
kept <- make(holed)
invisible(kept$run(50L, 3L))
kept$storeState()
held <- kept$state
expect_true(any(unlist(liveTrees(held)$right)))
invisible(kept$run(0L, 3L))
expect_true(kept$setState(held))
kept$storeState()
statesAgree(kept$state, held)
expect_identical(treeValues(kept$state), treeValues(held))
first <- kept$run(0L, 3L)
kept$setState(held)
expect_identical(kept$run(0L, 3L), first)

# two chains, and a sparse-backed column: the stale state restores through
# setState and copy() to the forced update's trees, and both then run
checkRestores <- function(sampler, fill, info) {
  invisible(sampler$run(50L, 3L))
  sampler$storeState()
  stale <- sampler$state
  expect_true(any(sendsRight(stale)), info = info)
  fill(sampler)
  duplicate <- sampler$copy()
  sampler$storeState()
  forced <- sampler$state
  expect_silent(status <- sampler$setState(stale), info = info)
  # the directions are kept, so the state goes in as stored unless the fill
  # emptied a leaf, which only a forced install merges
  treeSizes <- function(state) {
    lapply(state, function(chain) chain$forests[[1L]]$tree.sizes)
  }
  expect_identical(
    status,
    identical(treeSizes(stale), treeSizes(forced)),
    info = info
  )
  if (!status) {
    expect_identical(
      withVisible(sampler$setState(stale, forceUpdate = TRUE)),
      forcedValue,
      info = info
    )
  }
  for (route in list(sampler, duplicate)) {
    route$storeState()
    statesAgree(route$state, forced)
    expect_identical(treeValues(route$state), treeValues(forced), info = info)
    expect_true(any(sendsRight(route$state)), info = info)
    expect_true(all(is.finite(route$run(0L, 3L)$train)), info = info)
  }
  # its own fresh state is the stored one
  sampler$storeState()
  expect_true(sampler$setState(sampler$state), info = info)
  invisible(status)
}
twoChains <- control
twoChains@n.chains <- 2L
twoChains@n.threads <- 2L
checkRestores(
  dbarts(y ~ x1 + f + x2, holed, control = twoChains, n.trees = 20L),
  fill,
  "two chains"
)
if (requireNamespace("Matrix", quietly = TRUE)) {
  # mostly zero, so the column stays sparse-backed; its entries carry the holes
  thin <- cbind(ifelse(seq_len(n) %% 4L == 0L, filled$x1, 0), filled$x2)
  thinHoled <- thin
  thinHoled[goneX & thin[, 1L] != 0, 1L] <- NA
  yThin <- ifelse(is.na(thinHoled[, 1L]), 3, thin[, 1L]) + rnorm(n, sd = 0.2)
  # the fill empties a leaf under some seeds and none under others: both
  met <- c(installed = FALSE, declined = FALSE)
  for (seed in 17:60) {
    control@seed <- seed
    status <- checkRestores(
      dbarts(
        Matrix::Matrix(thinHoled, sparse = TRUE),
        yThin,
        control = control,
        sigest = 1,
        n.trees = 20L
      ),
      function(sampler) {
        sampler$setPredictor(
          Matrix::Matrix(thin, sparse = TRUE),
          forceUpdate = TRUE
        )
      },
      "sparse-backed column"
    )
    met[[if (status) "installed" else "declined"]] <- TRUE
    if (all(met)) {
      break
    }
  }
  expect_identical(met, c(installed = TRUE, declined = TRUE))
}
