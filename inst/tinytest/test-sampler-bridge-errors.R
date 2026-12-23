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
rm(unresolved)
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

rm(sampler, control, x, y, n)

for (key in c("tombstone.control.n.trees", "tombstone.control.useQuantiles")) {
  onceState[[key]] <- NULL
}
