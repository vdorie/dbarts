# a bare number is not a category label: a multinomial response is a factor, a
# character vector or an n x K count matrix, and a numeric vector is refused
# at dbarts() with the message bart() gives, whatever its values - 1, 2, 3
# would otherwise build an empty category 0

set.seed(5901)
n <- 12L
x <- matrix(runif(n * 2L), n, 2L)
codes <- rep(c(0, 2, 1), 4L)
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  updateState = FALSE
)

errorMessage <- function(expr) {
  tryCatch(
    {
      expr
      NA_character_
    },
    error = function(e) conditionMessage(e)
  )
}

bartMessage <- errorMessage(bart(
  x,
  codes,
  family = "multinomial",
  n.samples = 5L,
  n.burn = 2L,
  n.trees = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
))
expect_identical(
  bartMessage,
  paste0(
    "family = \"multinomial\" requires a factor (or character) response, ",
    "or an n x K count matrix"
  )
)

refused.responses <- list(
  zero.based = codes,
  one.based = codes + 1,
  integer = as.integer(codes),
  with.NA = replace(codes, 3L, NA),
  all.NA = rep(NA_real_, n),
  zero.one = rep(c(0, 1), n / 2L),
  one.two = rep(c(1, 2), n / 2L),
  fractional = rep(c(0.5, 2, 1), 4L),
  negative = rep(c(-1, 2, 1), 4L),
  logical = rep(c(TRUE, FALSE), n / 2L)
)
for (label in names(refused.responses)) {
  expect_identical(
    errorMessage(dbarts(
      x,
      refused.responses[[label]],
      family = "multinomial",
      control = control,
      n.trees = 5L
    )),
    bartMessage,
    info = label
  )
}

# a count matrix, a factor and a character response stay accepted, and the
# last two give the counts the same labels do
expected <- outer(codes, 0:2, "==") * 1L
fromFactor <- dbarts(
  x,
  factor(codes),
  family = "multinomial",
  control = control,
  n.trees = 5L
)
expect_equal(unname(dbarts:::dataCounts(fromFactor$data)), expected)
expect_equal(colnames(dbarts:::dataCounts(fromFactor$data)), c("0", "1", "2"))
fromCharacter <- dbarts(
  x,
  as.character(codes),
  family = "multinomial",
  control = control,
  n.trees = 5L
)
expect_identical(
  dbarts:::dataCounts(fromCharacter$data),
  dbarts:::dataCounts(fromFactor$data)
)
fromMatrix <- dbarts(
  x,
  expected,
  family = "multinomial",
  control = control,
  n.trees = 5L
)
expect_equal(unname(dbarts:::dataCounts(fromMatrix$data)), expected)

# the other doors a numeric vector could reach: a data object's counts takes a
# matrix and refuses a vector by name, and a live multinomial sampler's
# $setResponse takes a matrix, or a factor where every row holds one trial, and
# refuses a vector of numbers, which does not say how a row's trials split
expect_error(
  dbartsData(x, rep(1, n), counts = codes),
  "'counts' must be a numeric matrix"
)
for (vector in list(codes, as.double(codes))) {
  expect_error(
    fromFactor$setResponse(vector),
    "a vector cannot say how each row's trials split among the categories",
    fixed = TRUE
  )
}
fromFactor$setResponse(factor(codes))
expect_equal(unname(dbarts:::dataCounts(fromFactor$data)), expected)
fromFactor$setResponse(as.character(codes))
expect_equal(unname(dbarts:::dataCounts(fromFactor$data)), expected)
expect_error(
  fromFactor$setResponse(matrix(codes, n, 2L)),
  "'counts' must have 3 categories"
)

# a formula never carries a multinomial response at dbarts()
d <- data.frame(y = codes, x1 = x[, 1L], x2 = x[, 2L])
expect_error(
  dbarts(
    y ~ x1 + x2,
    d,
    family = "multinomial",
    control = control,
    n.trees = 5L
  ),
  "multinomial fits currently use the matrix interface"
)

# the other families read a numeric response as they always did: 0/1 is binary
# under "auto", and ordinal keeps whole numbers as its ordered levels
expect_identical(
  dbarts(x, rep(c(0, 1), n / 2L), control = control, n.trees = 5L)$model@family,
  "probit"
)
expect_identical(
  dbarts(
    x,
    codes + 1,
    family = "ordinal",
    control = control,
    n.trees = 5L
  )$model@family,
  "ordinal"
)

rm(
  vector,
  fromMatrix,
  fromCharacter,
  fromFactor,
  d,
  expected,
  refused.responses,
  bartMessage,
  errorMessage,
  control,
  codes,
  x,
  n
)
