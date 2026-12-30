# dbartsControl(freshLatentsAfterChange) on a logistic sampler whose rows, at weight
# 1,000 near log-odds 0, take the accept-or-keep step under the rule: a
# sampler nothing changes between sweeps steps; once changed between sweeps,
# no row steps at any sweep from then on; set off through $setControl, rows
# step again, as they do where it is set off at creation
# (test-flags-take-numbers.R refuses a value not TRUE or FALSE). Below, what a
# copy, a reload and a stored state carry of it.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

n <- 40L
x <- cbind((seq_len(n) - 1L) %% 4L / 4, (seq_len(n) - 1L) %% 5L / 5)
y <- as.double((seq_len(n) - 1L) %/% 20L)
w <- rep(1000, n)
latentControl <- function(fresh = TRUE) {
  dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    seed = 11L,
    freshLatentsAfterChange = fresh
  )
}
# at every fit's settings rows this large take no Polya-Gamma latent; the setting
# that has them take one is not carried by a copy or a reload
polyaGammaAlone <- function(sampler) {
  dbarts:::setGammaRowTestSettings(sampler, leastTotal = Inf)
  sampler
}
sampler <- polyaGammaAlone(dbarts::dbarts(
  x,
  y,
  weights = w,
  family = "logistic",
  n.trees = 5L,
  control = latentControl()
))
stepsOver <- function(sampler, sweeps = 8L) {
  before <- sampler$getLatentStepCounts()[1L, "steps"]
  for (i in seq_len(sweeps)) {
    invisible(sampler$run(0L, 1L))
  }
  unname(sampler$getLatentStepCounts()[1L, "steps"] - before)
}

invisible(sampler$run(1L, 1L))
expect_true(stepsOver(sampler) > 0)
sampler$setWeights(replace(w, 5L, 1001))
expect_identical(stepsOver(sampler), 0)
expect_identical(stepsOver(sampler), 0)
sampler$setControl(latentControl(fresh = FALSE))
expect_true(stepsOver(sampler) > 0)

# set off at creation, rows step after a change
off <- polyaGammaAlone(dbarts::dbarts(
  x,
  y,
  weights = w,
  family = "logistic",
  n.trees = 5L,
  control = latentControl(fresh = FALSE)
))
invisible(off$run(1L, 1L))
off$setWeights(replace(w, 5L, 1001))
expect_true(stepsOver(off) > 0)

# A row's size is read at each sweep, so rows too small to step do once a call
# makes them large, whichever call it is, and do not once another makes them
# small. An nbinom row's size is its count plus r, a binomial row's its trials.
# The counts and the shapes keep the log-odds near 0, where a large row steps:
# far out it takes a fresh draw of its own.
sized <- function(y, family, weights = NULL) {
  polyaGammaAlone(dbarts::dbarts(
    x,
    y,
    weights = weights,
    family = family,
    n.trees = 5L,
    control = latentControl(fresh = FALSE)
  ))
}
shaped <- function(shape) dbarts::dbartsFamilies$nbinom(shape = shape)
ones <- rep(1, n)
routes <- list(
  setWeights = list(
    sized(y, "logistic", ones),
    function(s) s$setWeights(w),
    function(s) s$setWeights(ones)
  ),
  setData = list(
    sized(y, "logistic", ones),
    function(s) s$setData(dbarts::dbartsData(x, y, weights = w)),
    function(s) s$setData(dbarts::dbartsData(x, y, weights = ones))
  ),
  trials = list(
    sized(cbind(y, 2 - y), "binomial"),
    function(s) s$setResponse(cbind(500 + y, 500 - y)),
    function(s) s$setResponse(cbind(y, 2 - y))
  ),
  counts = list(
    sized(y, shaped(300)),
    function(s) s$setResponse(1000 + y),
    function(s) s$setResponse(y)
  ),
  shape = list(
    sized(300 + y, shaped(300)),
    function(s) s$setModel(sized(300 + y, shaped(1000))$model),
    function(s) s$setModel(sized(300 + y, shaped(300))$model)
  )
)
for (route in names(routes)) {
  resized <- routes[[route]][[1L]]
  invisible(resized$run(1L, 1L))
  expect_identical(stepsOver(resized), 0, info = route)
  routes[[route]][[2L]](resized)
  expect_true(stepsOver(resized) > 0, info = route)
  routes[[route]][[3L]](resized)
  expect_identical(stepsOver(resized), 0, info = route)
}

# A copy, a reload and a new sampler given the state go on as the sampler does,
# changed between sweeps or not: over three sweeps of two chains at weights of
# 1,000 the fits agree but for rounding and each sweep steps the same rows. A
# sweep whose rescaling is accepted steps none, so what steps is summed over
# the three.
largeWeights <- rep(1000, n)
largeSampler <- function(fresh = TRUE, weights = largeWeights) {
  control <- latentControl(fresh)
  control@n.chains <- 2L
  polyaGammaAlone(dbarts::dbarts(
    x,
    y,
    weights = weights,
    family = "logistic",
    n.trees = 5L,
    control = control
  ))
}
continuations <- list(
  copy = function(sampler) polyaGammaAlone(sampler$copy()),
  reload = function(sampler) {
    sampler$storeState()
    polyaGammaAlone(reloadOf(sampler))
  },
  setState = function(sampler) {
    sampler$storeState()
    new <- largeSampler(
      sampler$control@freshLatentsAfterChange,
      dbarts:::dataWeights(sampler$data)
    )
    # no state carries the mask
    mask <- dbarts:::dataActive(sampler$data)
    if (!is.null(mask)) {
      new$setActiveRows(mask)
    }
    expect_true(new$setState(sampler$state))
    new
  }
)
sweepOf <- function(sampler) {
  before <- sampler$getLatentStepCounts()[, "steps"]
  fits <- sampler$run(0L, 1L)$train
  list(
    fits = fits,
    steps = unname(sampler$getLatentStepCounts()[, "steps"] - before)
  )
}
mask <- replace(rep(1, n), c(3L, 17L), 0)
changes <- list(
  none = function(sampler) NULL,
  setWeights = function(sampler) {
    sampler$setWeights(replace(largeWeights, 5L, 1001))
  },
  mask = function(sampler) NULL
)
for (fresh in c(TRUE, FALSE)) {
  for (change in names(changes)) {
    for (how in names(continuations)) {
      # copied right after the change; the state given to a new sampler also
      # after a sweep
      for (swept in c(FALSE, if (how == "setState") TRUE)) {
        original <- largeSampler(fresh)
        if (change == "mask") {
          original$setActiveRows(mask)
        }
        invisible(original$run(3L, 1L))
        changes[[change]](original)
        if (swept) {
          invisible(original$run(0L, 1L))
        }
        other <- continuations[[how]](original)
        label <- paste(fresh, change, how, swept)
        steps <- NULL
        for (sweep in 1:3) {
          a <- sweepOf(original)
          b <- sweepOf(other)
          expect_equal(b$fits, a$fits, tolerance = 1e-10, info = label)
          expect_identical(b$steps, a$steps, info = label)
          steps <- c(steps, a$steps)
        }
        # and the sampler itself steps as it should
        expect_identical(
          any(steps > 0),
          !fresh || change != "setWeights",
          info = label
        )
      }
    }
  }
}

# setState of an earlier state is a change, on a live sampler as on its copy or
# reload, which hold a state of their own: the same call on each, the same
# sweeps after it
for (fresh in c(TRUE, FALSE)) {
  for (how in c("copy", "reload")) {
    original <- largeSampler(fresh)
    invisible(original$run(3L, 1L))
    original$storeState()
    earlier <- original$state
    invisible(original$run(0L, 1L))
    other <- continuations[[how]](original)
    expect_true(original$setState(earlier))
    expect_true(other$setState(earlier))
    label <- paste(fresh, how, "setState")
    steps <- NULL
    for (sweep in 1:4) {
      a <- sweepOf(original)
      b <- sweepOf(other)
      expect_equal(b$fits, a$fits, tolerance = 1e-10, info = label)
      expect_identical(b$steps, a$steps, info = label)
      steps <- c(steps, a$steps)
    }
    # with the setting on no row of the original steps after it
    if (fresh) expect_identical(sum(steps), 0, info = label)
  }
}

# what the state holds, chain by chain: nothing before the first sweep, then
# whether the sampler was changed, and the rows marked, only where a row's
# weight is large enough to step
blocksOf <- function(sampler) {
  sampler$storeState()
  lapply(sampler$state, function(chain) {
    chain[c("latents.changed", "marked.rows")]
  })
}
held <- function(changed, rows) {
  rep(list(list(latents.changed = changed, marked.rows = rows)), 2L)
}
stored <- largeSampler()
expect_identical(blocksOf(stored), held(NULL, NULL))
invisible(stored$run(3L, 1L))
expect_identical(blocksOf(stored), held(FALSE, NULL))
stored$setWeights(replace(largeWeights, 5L, 1001))
expect_identical(blocksOf(stored), held(TRUE, 5L))
small <- largeSampler(weights = rep(50, n))
invisible(small$run(3L, 1L))
small$setWeights(replace(rep(50, n), 5L, 51))
expect_identical(blocksOf(small), held(TRUE, NULL))
# a binomial row's size is its trials, an nbinom row's its count plus r
counted <- function(size) {
  control <- latentControl()
  control@n.chains <- 2L
  list(
    dbarts::dbarts(
      x,
      cbind(y, size - y),
      family = "binomial",
      n.trees = 5L,
      control = control
    ),
    dbarts::dbarts(
      x,
      y,
      family = nbinom(shape = size),
      n.trees = 5L,
      control = control
    )
  )
}
for (size in c(50, 1000)) {
  for (sampler in counted(size)) {
    invisible(sampler$run(1L, 1L))
    sampler$setActiveRows(mask)
    marked <- if (size == 1000) c(3L, 17L)
    expect_identical(blocksOf(sampler), held(TRUE, marked))
  }
}

# with two rows out since before the first run, letting every row in is no
# change and the others step on; a mask that leaves a row out is one
for (active in list(NULL, replace(rep(1, n), 3L, 0))) {
  masked <- largeSampler()
  masked$setActiveRows(mask)
  invisible(masked$run(3L, 1L))
  masked$setActiveRows(active)
  expect_identical(blocksOf(masked), held(!is.null(active), c(3L, 17L)))
  steps <- rowSums(replicate(20L, sweepOf(masked)$steps))
  expect_identical(steps > 0, rep(is.null(active), 2L))
}

# a state stored without the blocks goes in with every row drawn fresh at the
# first sweep, and a malformed block is refused by name
invisible(stored$run(0L, 1L))
stored$storeState()
withBlocks <- function(...) {
  state <- stored$state
  blocks <- list(...)
  state[] <- lapply(state, function(chain) {
    chain[names(blocks)] <- blocks
    chain
  })
  state
}
older <- largeSampler(weights = replace(largeWeights, 5L, 1001))
state <- stored$state
state[] <- lapply(state, function(chain) {
  chain[setdiff(names(chain), c("latents.changed", "marked.rows"))]
})
expect_true(older$setState(state))
expect_identical(sweepOf(older)$steps, c(0, 0))
expect_true(all(rowSums(replicate(20L, sweepOf(older)$steps)) > 0))
for (changed in list(NA, 1, c(TRUE, TRUE))) {
  expect_error(
    older$setState(withBlocks(latents.changed = changed)),
    "'latents.changed' is malformed",
    fixed = TRUE
  )
}
for (rows in list(0L, n + 1L, NA_integer_, 5)) {
  expect_error(
    older$setState(withBlocks(marked.rows = rows)),
    "'marked.rows' is malformed",
    fixed = TRUE
  )
}

rm(n, x, y, w, latentControl, sampler, off, stepsOver, largeWeights)
rm(largeSampler, continuations, sweepOf, mask, changes, fresh, change, how)
rm(swept, original, other, label, sweep, a, b, blocksOf, held, stored, small)
rm(withBlocks, older, state, changed, rows, counted, size, marked)
rm(
  polyaGammaAlone,
  steps,
  active,
  masked,
  sized,
  shaped,
  ones,
  routes,
  route,
  resized
)
