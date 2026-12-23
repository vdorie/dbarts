source(
  system.file("common", "friedmanData.R", package = "dbarts"),
  local = TRUE
)

# test that fails with invalid inputs
x <- testData$x
y <- testData$y
expect_error(
  dbarts::xbart(y ~ x, method = "not-a-method"),
  "method must be in 'k-fold', 'random subsample'"
)
expect_error(
  dbarts::xbart(y ~ x, method = NULL),
  "method must be in 'k-fold', 'random subsample'"
)
expect_error(
  dbarts::xbart(y ~ x, method = NA_character_),
  "method must be in 'k-fold', 'random subsample'"
)

expect_error(
  dbarts::xbart(y ~ x, n.samples = 0L, n.threads = 1L),
  "'n.samples' must leave at least one draw after thinning"
)
expect_error(
  dbarts::xbart(y ~ x, n.samples = "not-a-integer"),
  "'n.samples' must be coercible to type: integer"
)
expect_error(
  dbarts::xbart(y ~ x, n.samples = NULL),
  "'n.samples' cannot be NULL"
)
expect_error(
  dbarts::xbart(y ~ x, n.samples = NA_integer_),
  "'n.samples' argument to xbart must be a non-negative integer"
)

expect_error(
  dbarts::xbart(y ~ x, method = "k-fold", n.test = 1),
  "for k-fold crossvalidation, 'n.test' must be an integer in"
)
expect_error(
  dbarts::xbart(y ~ x, method = "k-fold", n.test = length(testData$y) + 1),
  "for k-fold crossvalidation, 'n.test' must be an integer in"
)
expect_error(
  dbarts::xbart(y ~ x, method = "random subsample", n.test = 0),
  "for random subsample crossvalidation, 'n.test' must be in"
)
expect_error(
  dbarts::xbart(
    y ~ x,
    method = "random subsample",
    n.test = length(testData$y) + 1
  ),
  "for random subsample crossvalidation, 'n.test' must be in"
)
expect_error(
  dbarts::xbart(y ~ x, n.test = "not-a-numeric"),
  "'n.test' must be coercible to type: integer"
)
expect_error(dbarts::xbart(y ~ x, n.test = NULL), "'n.test' cannot be NULL")
expect_error(
  dbarts::xbart(y ~ x, n.test = NA_real_),
  "for k-fold crossvalidation, 'n.test' must be an integer in [2, ",
  fixed = TRUE
)

expect_error(
  dbarts::xbart(y ~ x, n.reps = 0L),
  "'n.reps' must be a positive integer"
)
expect_error(
  dbarts::xbart(y ~ x, n.reps = "not-a-integer"),
  "'n.reps' must be coercible to type: integer"
)
expect_error(dbarts::xbart(y ~ x, n.reps = NULL), "'n.reps' cannot be NULL")
expect_error(
  dbarts::xbart(y ~ x, n.reps = NA_integer_),
  "'n.reps' must be a positive integer"
)

expect_error(
  dbarts::xbart(y ~ x, n.burn = c(200L, -1L)),
  "'n.burn' must contain non-negative integers"
)
expect_error(
  dbarts::xbart(y ~ x, n.burn = "not-a-integer"),
  "'n.burn' must be coercible to type: integer"
)
expect_error(dbarts::xbart(y ~ x, n.burn = NULL), "'n.burn' cannot be NULL")
expect_error(
  dbarts::xbart(y ~ x, n.burn = NA_integer_),
  "'n.burn' must contain non-negative integers"
)

expect_equal(eval(formals(dbarts::xbart)$n.burn), c(200L, 150L))
# a length-3 (or longer) n.burn is refused by name instead of the third
# (and any further) element being silently dropped: man/xbart.Rd documents
# one or two, and 0.9-34's own three-element default honored the third as
# the per-replication burn-in, which a tombstone names
threeElementBurn <- function() {
  dbarts::xbart(
    y ~ x,
    method = "k-fold",
    n.reps = 1L,
    n.samples = 4L,
    n.burn = c(2L, 1L, 99L),
    n.test = 5,
    n.threads = 1L,
    seed = 0L
  )
}
expect_error(threeElementBurn(), "'n.burn' must be of length 1 or 2")
expect_error(threeElementBurn(), "per-replication burn-in")
rm(threeElementBurn)
# length-1 recycling is kept
expect_equal(
  dbarts::xbart(
    y ~ x,
    method = "k-fold",
    n.reps = 1L,
    n.samples = 4L,
    n.burn = 2L,
    n.test = 5,
    n.threads = 1L,
    seed = 0L
  ),
  dbarts::xbart(
    y ~ x,
    method = "k-fold",
    n.reps = 1L,
    n.samples = 4L,
    n.burn = c(2L, 2L),
    n.test = 5,
    n.threads = 1L,
    seed = 0L
  )
)

expect_error(
  dbarts::xbart(y ~ x, loss = "unknown-loss"),
  "loss must be in 'rmse', 'log', 'mcr', or a function"
)
expect_error(
  dbarts::xbart(y ~ x, loss = 2),
  "loss must be in 'rmse', 'log', 'mcr', or a function"
)
expect_error(
  dbarts::xbart(y ~ x, loss = function(x) x),
  "supplied loss function must take exactly three arguments"
)
expect_error(
  dbarts::xbart(y ~ x, loss = list(function(x, y) NULL, "not-an-environment")),
  "supplied loss function must take exactly three arguments"
)

expect_error(
  dbarts::xbart(y ~ x, n.threads = 0L),
  "'n.threads' must be a positive integer"
)
expect_error(
  dbarts::xbart(y ~ x, n.threads = NA_integer_),
  "'n.threads' must be a positive integer, not NA; leave it out"
)
expect_error(
  dbarts::xbart(y ~ x, n.threads = "not-a-integer"),
  "'n.threads' must be coercible to type: integer"
)
expect_error(
  dbarts::xbart(y ~ x, n.threads = NULL),
  "'n.threads' cannot be NULL"
)

expect_error(
  dbarts::xbart(y ~ x, n.trees = 0L),
  "'n.trees' must contain only positive integers"
)
expect_error(
  dbarts::xbart(y ~ x, n.trees = "not-a-integer"),
  "'n.trees' must be coercible to type: integer"
)
expect_error(dbarts::xbart(y ~ x, n.trees = NULL), "'n.trees' cannot be NULL")
expect_error(
  dbarts::xbart(y ~ x, n.trees = NA_integer_),
  "'n.trees' must contain only positive integers"
)

expect_error(
  dbarts::xbart(y ~ x, k = c(-0.5, 1)),
  "'k' must contain only positive values"
)
expect_error(
  dbarts::xbart(y ~ x, k = "not-a-numeric"),
  "'k' must be coercible to type: numeric"
)
expect_error(
  dbarts::xbart(y ~ x, k = NA_real_),
  "'k' must contain only positive values"
)
# the list form is refused entry by entry, on the same terms as the vector
expect_error(
  dbarts::xbart(y ~ x, k = list(2, -1)),
  "'k' must contain only positive values"
)
expect_error(
  dbarts::xbart(y ~ x, k = list(2, "not-a-numeric")),
  "'k' must be coercible to type: numeric"
)
# a list entry that is neither a number nor a hyperprior is named, rather
# than reaching the leaf model as something the leaf prior cannot read
expect_error(
  dbarts::xbart(y ~ x, k = list(2, chisq(3, 0.9))),
  "'k' must contain positive numbers and hyperprior specifications"
)
expect_error(dbarts::xbart(y ~ x, k = numeric(0)), "'k' must name at least")

expect_error(
  dbarts::xbart(y ~ x, power = c(0, 0.5)),
  "'power' must contain only positive values"
)
expect_error(
  dbarts::xbart(y ~ x, power = "not-a-numeric"),
  "'power' must be coercible to type: numeric"
)
expect_error(dbarts::xbart(y ~ x, power = NULL), "'power' cannot be NULL")
expect_error(
  dbarts::xbart(y ~ x, power = NA_real_),
  "'power' must contain only positive values"
)

expect_error(
  dbarts::xbart(y ~ x, base = c(0.5, 1)),
  "'base' must contain only values in"
)
expect_error(
  dbarts::xbart(y ~ x, base = "not-a-numeric"),
  "'base' must be coercible to type: numeric"
)
expect_error(dbarts::xbart(y ~ x, base = NULL), "'base' cannot be NULL")
expect_error(
  dbarts::xbart(y ~ x, base = NA_real_),
  "'base' must contain only values in"
)

expect_error(
  dbarts::xbart(y ~ x, verbose = "not-a-logical"),
  "'verbose' argument to xbart must be TRUE or FALSE"
)
expect_error(
  dbarts::xbart(y ~ x, verbose = NULL),
  "'verbose' argument to xbart must be TRUE or FALSE"
)
expect_error(
  dbarts::xbart(y ~ x, verbose = NA),
  "'verbose' argument to xbart must be TRUE or FALSE"
)

expect_error(
  dbarts::xbart(y ~ x, family = gaussian(sigma = 3)),
  "'sigma' must be a residual prior"
)

expect_error(
  dbarts::xbart(y ~ x, sigest = -1),
  "'sigest' argument to xbart must be positive"
)
expect_error(
  dbarts::xbart(y ~ x, sigest = "not-a-numeric"),
  "unknown 'sigest' rule \"not-a-numeric\"; use \"auto\", \"dense\" or",
  fixed = TRUE
)
expect_error(
  dbarts::xbart(y ~ x, sigest = 1i),
  "'sigest' argument to xbart must be coercible to numeric type"
)

# xbart builds the shared data handle directly rather than through a sampler,
# so a level code the store cannot hold has to be refused on that path too:
# it errors rather than cross-validating over a store whose later columns
# never got a grid
x.coded <- x
x.coded[, 1L] <- as.double(rep_len(0:3, nrow(x.coded)))
data.ok <- dbartsData(y ~ x.coded)
data.ok@varTypes[1L] <- 2L
expect_inherits(
  dbarts::xbart(
    data.ok,
    n.samples = 2L,
    n.reps = 1L,
    n.trees = 3L,
    n.burn = c(2L, 2L),
    n.threads = 1L
  ),
  "numeric"
)
x.coded[1L, 1L] <- 65534
data.over <- dbartsData(y ~ x.coded)
data.over@varTypes[1L] <- 2L
expect_error(
  dbarts::xbart(
    data.over,
    n.samples = 2L,
    n.reps = 1L,
    n.trees = 3L,
    n.burn = c(2L, 2L),
    n.threads = 1L
  ),
  "codes in \\[0, 65534\\)"
)
rm(x.coded, data.ok, data.over)

# method and loss are matched as match.arg matches one string, partially, as
# 'parallel' is on the same function
xbartSmall <- function(...) {
  dbarts::xbart(
    y ~ x,
    n.reps = 1L,
    n.samples = 4L,
    n.burn = 2L,
    n.trees = 3L,
    n.threads = 1L,
    seed = 0L,
    ...
  )
}
expect_identical(
  xbartSmall(method = "k", n.test = 5),
  xbartSmall(method = "k-fold", n.test = 5)
)
expect_identical(
  xbartSmall(method = "random", n.test = 0.2),
  xbartSmall(method = "random subsample", n.test = 0.2)
)
expect_identical(
  xbartSmall(loss = "r", n.test = 5),
  xbartSmall(loss = "rmse", n.test = 5)
)
expect_error(
  xbartSmall(method = c("random subsample", "k-fold")),
  "method must be in 'k-fold', 'random subsample'",
  fixed = TRUE
)
expect_error(
  xbartSmall(loss = c("rmse", "log")),
  "loss must be in 'rmse', 'log', 'mcr', or a function",
  fixed = TRUE
)
# a random subsample's n.test is a fraction or a whole count of rows
expect_error(
  xbartSmall(method = "random subsample", n.test = 1.5),
  paste0(
    "for random subsample crossvalidation, 'n.test' is a fraction in (0, 1) ",
    "or a whole number of test rows"
  ),
  fixed = TRUE
)
expect_error(
  xbartSmall(method = "random subsample", n.test = NA),
  "'n.test' is a fraction in (0, 1) or a whole number of test rows",
  fixed = TRUE
)
expect_true(is.numeric(xbartSmall(method = "random subsample", n.test = 2)))
expect_error(
  xbartSmall(method = "k-fold", n.test = NA),
  "for k-fold crossvalidation, 'n.test' must be an integer in [2, ",
  fixed = TRUE
)
expect_error(
  xbartSmall(drop = NA, n.test = 5),
  "'drop' must be TRUE or FALSE",
  fixed = TRUE
)

# a control whose slot was set by hand is checked as bart() checks one
edited <- function(slot, value) {
  control <- dbartsControl()
  attr(control, slot) <- value
  control
}
expect_error(
  xbartSmall(control = edited("sparseDensityThreshold", 2)),
  "'sparseDensityThreshold' must be a single number in [0, 1]",
  fixed = TRUE
)
expect_error(
  xbartSmall(control = edited("n.thin", 0L)),
  "'n.thin' must be a positive integer",
  fixed = TRUE
)
rm(edited, xbartSmall)

rm(testData)
