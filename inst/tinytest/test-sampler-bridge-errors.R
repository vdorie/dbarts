# reachable Rf_error/stop paths in the sampler bridge and its R gate that no
# other test file exercises with expect_error: a test offset with no test
# predictors, and setControl attempts to change a creation-fixed count.

set.seed(1)
n <- 100L
x <- matrix(runif(n * 2L), n, 2L)
y <- 2 * x[, 1L] + rnorm(n, 0, 0.3)
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)

# a sampler with no test predictors refuses a test offset. The R method gates
# it first with a message about the NULL test matrix ...
sampler <- dbarts(y ~ x, control = control, n.trees = 10L)
expect_true(is.null(sampler$data@x.test))
expect_error(
  sampler$setTestOffset(rep(0.1, n)),
  pattern = "test offset must be as well"
)

# ... and reaching the bridge directly hits its own guard with the same intent
expect_error(
  .Call(
    dbarts:::C_dbarts_bartcore_setTestOffset,
    sampler$getPointer(),
    rep(0.1, 5L)
  ),
  pattern = "cannot set a test offset without test predictors"
)

# the test rows that take the training rows' offset are those rows, some number
# of times over, and what they add to it is one number for each
link <- function(sampler, change = NULL) {
  .Call(
    dbarts:::C_dbarts_bartcore_linkTestOffset,
    sampler$getPointer(),
    change
  )
}
expect_error(link(sampler), "must be those rows, once or more")
sampler$setTestPredictor(x[c(seq_len(n), 1L), ])
expect_error(link(sampler), "must be those rows, once or more")
sampler$setTestPredictor(rbind(x, x))
expect_error(link(sampler, rep(0.1, n)), "must equal number of test")
expect_null(link(sampler, rep(0.1, 2L * n)))
sampler$setTestPredictor(NULL)
rm(link)

# the controls below write the tree count and the rule on purpose, so that a
# written value which differs is refused; the warning that reads them is not
# what this test pins, and its keys are given back
onceState <- dbarts:::onceWarnState

# setControl cannot change counts fixed at creation: chains, trees, quantile
# use are all rejected
expect_error(
  suppressWarnings(sampler$setControl(dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.trees = 10L,
    updateState = FALSE
  ))),
  pattern = "'n.chains' is fixed when the sampler is created"
)
expect_error(
  suppressWarnings(sampler$setControl(dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 20L,
    updateState = FALSE
  ))),
  pattern = "changing 'n.trees'"
)
expect_error(
  suppressWarnings(sampler$setControl(dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 10L,
    useQuantiles = TRUE,
    updateState = FALSE
  ))),
  pattern = "changing 'useQuantiles'"
)

# retaining trees needs an explicit sample count
expect_error(
  suppressWarnings(sampler$setControl(dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 10L,
    keepTrees = TRUE,
    updateState = FALSE
  ))),
  pattern = "keepTrees requires 'n.samples'"
)
# while a fresh control that keeps no trees takes the sampler's draw count
samplesBefore <- sampler$control@n.samples
expect_false(is.na(samplesBefore))
expect_null(sampler$setControl(dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)))
expect_identical(sampler$control@n.samples, samplesBefore)
rm(samplesBefore)

# an n.thin set by hand to 0 is refused, and the sampler keeps its own
unthinned <- sampler$control
thinBefore <- unthinned@n.thin
attr(unthinned, "n.thin") <- 0L
expect_error(
  sampler$setControl(unthinned),
  "tree thinning rate must be greater than or equal to 1",
  fixed = TRUE
)
expect_identical(sampler$control@n.thin, thinBefore)
expect_true(all(sampler$run(0L, 2L)$sigma > 1e-8))
rm(thinBefore, unthinned)

# an active-row mask is 0/1 membership: the R method refuses a fractional
# value, and the bridge behind it refuses one below 1 as it does one above
expect_error(
  sampler$setActiveRows(c(0.5, rep(1, n - 1L))),
  pattern = "must be all 0 or 1"
)
for (value in c(0.5, -1, 2)) {
  expect_error(
    .Call(
      dbarts:::C_dbarts_bartcore_setActiveRows,
      sampler$getPointer(),
      c(value, rep(1, n - 1L)),
      FALSE,
      FALSE,
      NULL
    ),
    pattern = "exactly 0 or 1",
    info = format(value)
  )
}
rm(value)

# a creation from objects whose slots were written by hand is refused before a
# seed is drawn, so R's stream is where set.seed left it
refusedCreation <- function(
  data = list(),
  control = list(),
  from = sampler,
  family = ""
) {
  objects <- list(from$control, from$model, dbarts:::engineData(from$data))
  for (slot in names(control)) {
    attr(objects[[1L]], slot) <- control[[slot]]
  }
  for (slot in names(data)) {
    attr(objects[[3L]], slot) <- data[[slot]]
  }
  set.seed(1)
  text <- tryCatch(
    {
      .Call(
        dbarts:::C_dbarts_bartcore_create,
        objects[[1L]],
        objects[[2L]],
        objects[[3L]],
        family,
        NULL,
        NULL
      )
      "not refused"
    },
    error = conditionMessage
  )
  list(text, runif(1))
}
set.seed(1)
unmoved <- runif(1)
expect_identical(
  refusedCreation(data = list(y = replace(y, 1L, Inf))),
  list("sampler creation: the response must be finite", unmoved)
)
# a family that states what its response holds says so of such a value too
for (family in c("probit", "logistic", "ordinal", "nbinom")) {
  response <- if (family == "ordinal") {
    factor(rep_len(1:3, n), ordered = TRUE)
  } else {
    rep_len(c(0, 1), n)
  }
  own <- dbarts(
    x,
    response,
    family = family,
    control = control,
    n.trees = 10L
  )
  for (value in c(Inf, NaN)) {
    expect_true(
      startsWith(
        refusedCreation(
          data = list(y = replace(rep(1, n), 1L, value)),
          from = own,
          family = family
        )[[1L]],
        switch(
          family,
          ordinal = "sampler creation: an ordinal response must be an integer",
          nbinom = "sampler creation: family \"nbinom\" requires a non-negative",
          "sampler creation: a binary (probit/logistic) response must be coded"
        )
      ),
      info = paste(family, value)
    )
  }
}
rm(family, response, own, value)
expect_identical(
  refusedCreation(data = list(offset = replace(y, 1L, NaN))),
  list("sampler creation: offset contains non-finite values", unmoved)
)
expect_identical(
  refusedCreation(control = list(n.thin = 0L)),
  list("tree thinning rate must be greater than or equal to 1", unmoved)
)
expect_identical(
  refusedCreation(data = list(x.test = cbind(NA_real_, x[1:2, 2L]))),
  list(
    paste(
      "sampler creation: test column 0 (counted from 0) has missing values but",
      "the training column had none, so no rule routes them"
    ),
    unmoved
  )
)
# the parse's own words come ahead of the build's for the same value
unresolved <- refusedCreation(data = list(sigma = NA_real_))
expect_true(startsWith(
  unresolved[[1L]],
  "sampler creation: a gaussian or aft sampler calibrates its residual variance"
))
expect_identical(unresolved[[2L]], unmoved)
# an aft sampler reads the estimate as a gaussian one does; a probit one has no
# residual scale to start
survival <- dbarts(
  x,
  cbind(exp(y), rep_len(c(1, 0), n)),
  family = "aft",
  control = control,
  n.trees = 10L
)
binary <- dbarts(
  x,
  as.double(y > median(y)),
  family = "probit",
  control = control,
  n.trees = 10L
)
noSigma <- list(sigma = NA_real_)
expect_identical(
  refusedCreation(data = noSigma, from = survival, family = "aft"),
  unresolved
)
expect_identical(
  refusedCreation(data = noSigma, from = binary, family = "probit")[[1L]],
  "not refused"
)
rm(noSigma, unresolved)
# a survival status is aft's alone, at creation and beside a new response
statusRefusal <- "survival status supplied for a non-aft response family"
expect_identical(
  refusedCreation(data = list(status = rep(1, n))),
  list(statusRefusal, unmoved)
)
expect_error(
  .Call(
    dbarts:::C_dbarts_bartcore_setResponse,
    sampler$getPointer(),
    y,
    FALSE,
    rep(1, n)
  ),
  statusRefusal
)
rm(statusRefusal)
# the single-precision residual is a gaussian response's, whatever its errors:
# with Student-t ones it is built, and is not the double-precision sampler
expect_identical(
  refusedCreation(
    control = list(storage = "single"),
    from = binary,
    family = "probit"
  ),
  list(
    paste(
      "storage = \"single\" is currently supported only for gaussian models",
      "with constant leaves and no monotone constraint"
    ),
    unmoved
  )
)
studentFits <- lapply(c("double", "single"), function(storage) {
  dbarts(
    x,
    y,
    family = dbartsFamilies$student(5),
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      seed = 7L,
      storage = storage
    ),
    n.trees = 10L
  )$run(0L, 5L)$train
})
expect_true(all(is.finite(studentFits[[2L]])))
expect_false(identical(studentFits[[1L]], studentFits[[2L]]))
rm(binary, studentFits, survival)
# a refusal only the finished sampler can give comes in its own words too
expect_identical(
  refusedCreation(
    control = list(
      proposal.probs = c(
        birth_death = 0.5,
        swap = 0,
        change = 0.5,
        perturb = 0,
        rule_gibbs = 0,
        birth = 0.5
      )
    ),
    from = dbarts(x, y, control = control, n.trees = 10L, monotone = c(1, 0))
  )[[1L]],
  paste(
    "a monotone sampler proposes only birth and death moves: 'proposal.probs'",
    "must give swap, change, perturb and rule_gibbs zero probability"
  )
)
rm(refusedCreation, unmoved)

# a response range record handed to the bridge is two finite numbers that do
# not decrease, and on a count sampler, whose range is a center's window, do
# not agree either
counted <- dbarts(
  x,
  rep_len(c(0, 1, 3, 4), n),
  family = "nbinom",
  control = control,
  n.trees = 10L
)
anchor <- function(sampler, record) {
  .Call(dbarts:::C_dbarts_bartcore_anchor, sampler$getPointer(), record)
}
setRange <- function(sampler, record) {
  data <- dbarts:::engineData(sampler$data)
  data@response.range <- record
  .Call(
    dbarts:::C_dbarts_bartcore_setData,
    sampler$getPointer(),
    data,
    "none",
    "record",
    "keep",
    NULL,
    NULL
  )
}
rangeRefusal <- function(bound) {
  paste(
    "the data's response.range record must be two finite numbers, the second",
    bound,
    "the first"
  )
}
for (set in list(anchor, setRange)) {
  expect_error(set(counted, c(2, 2)), rangeRefusal("above"), fixed = TRUE)
  expect_error(set(sampler, c(2, 1)), rangeRefusal("not below"), fixed = TRUE)
  expect_silent(set(sampler, c(2, 2)))
}
rm(anchor, counted, rangeRefusal, set, setRange)

# an infinite test offset moves the test fits and nothing else
offsetTest <- dbarts(
  y ~ x,
  test = x[1:2, ],
  offset.test = c(Inf, -Inf),
  control = control,
  n.trees = 10L
)
expect_identical(c(offsetTest$run(1L, 1L)$test), c(Inf, -Inf))
rm(offsetTest)

# a NaN one, which only a slot written by hand still holds here, is refused at
# creation and by $setData, which leaves the sampler as it was
yBinary <- as.double(y > mean(y))
nanData <- dbartsData(x, yBinary, x[1:2, ], offset.test = c(0.1, 0.2))
binary <- dbarts(nanData, family = "probit", control = control, n.trees = 10L)
nanData@offset.test[2L] <- NaN
expect_error(
  dbarts(nanData, family = "probit", control = control, n.trees = 10L),
  "sampler creation: testOffset contains NaN values",
  fixed = TRUE
)
before <- binary$data
expect_error(
  binary$setData(nanData),
  "$setData: testOffset contains NaN values",
  fixed = TRUE
)
expect_identical(binary$data, before)
expect_false(anyNA(binary$run(1L, 1L)$test))
rm(yBinary, nanData, binary, before)

# a sparse test set is refused where a leaf covariate would be read from it,
# with the offset that came with it, and the test set in force stays
if (requireNamespace("Matrix", quietly = TRUE)) {
  linearLeaf <- dbarts(
    x,
    y,
    test = x[1:2, ],
    offset.test = c(0.1, 0.2),
    leaf.prior = linear(columns = 1L),
    control = control,
    n.trees = 3L
  )
  before <- linearLeaf$data
  sparseRows <- Matrix::sparseMatrix(
    i = 1:4,
    j = c(1L, 2L, 1L, 2L),
    x = c(0.2, 0.4, 0.6, 0.8),
    dims = c(50L, 2L)
  )
  expect_error(
    linearLeaf$setTestPredictorAndOffset(sparseRows, rep(0.5, 50L)),
    pattern = "leaf covariate column cannot be a sparse test column"
  )
  expect_identical(linearLeaf$data, before)
  expect_identical(dim(linearLeaf$run(0L, 1L)$test), c(2L, 1L))
  rm(linearLeaf, before, sparseRows)
}

rm(sampler, control, x, y, n)

for (key in c("tombstone.control.n.trees", "tombstone.control.useQuantiles")) {
  onceState[[key]] <- NULL
}
