# 'subset' on the matrix interface gives the fit of the rows it keeps, passed
# alone, whatever is in the others

set.seed(77L)
n <- 60L
x <- cbind(x1 = rnorm(n), x2 = rnorm(n))
rownames(x) <- paste0("r", seq_len(n))
kept <- 4:n
events <- cbind(time = seq_len(n) %% 6 + 1, status = rep(0:1, n / 2))
fit <- function(...) {
  dbarts::bart(
    ...,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 11L,
    verbose = FALSE
  )
}
same <- function(a, b) {
  expect_identical(unname(a$yhat.train), unname(b$yhat.train))
}

# a survival fit refuses the subsets every other family refuses, as they do
for (family in c("aft", "hazard", "hazard.logistic")) {
  expect_error(
    fit(x, events, subset = "r1", family = family),
    "'subset' cannot use row names here; row names work only with a formula",
    fixed = TRUE
  )
  expect_error(
    fit(x, events, subset = 1:70, family = family),
    "'subset' selects rows outside the data, which has 60 rows",
    fixed = TRUE
  )
}

# a bad count, time or status in a row left out is not read, and one in a row
# kept is refused by its own number
pair <- cbind(rep(1:2, n / 2), rep(c(3L, 1L, 2L), n / 3))
triple <- cbind(a = rep(0:1, n / 2), b = 1L, c = rep(2:1, n / 2))
put <- function(response, row, value) {
  response[row, ] <- value
  response
}
for (value in list(c(-1, 2), c(0.5, 1), c(1, 2^40), c(Inf, 1))) {
  expect_silent(
    holds <- fit(x, put(pair, 2L, value), subset = kept, family = "binomial")
  )
  same(holds, fit(x[kept, ], pair[kept, ], family = "binomial"))
  expect_error(
    fit(x, put(pair, 5L, value), subset = kept, family = "binomial"),
    "whole numbers.*row\\(s\\) 5"
  )
  value <- c(value, 1)
  same(
    fit(x, put(triple, 2L, value), subset = kept, family = "multinomial"),
    fit(x[kept, ], triple[kept, ], family = "multinomial")
  )
  expect_error(
    fit(x, put(triple, 5L, value), subset = kept, family = "multinomial"),
    "whole numbers.*row\\(s\\) 5"
  )
}
for (family in c("aft", "hazard")) {
  for (value in list(c(-1, 1), c(Inf, 1), c(3, 7))) {
    bad <- put(events, 2L, value)
    same(
      fit(x, bad, subset = kept, family = family),
      fit(x[kept, ], events[kept, ], family = family)
    )
    same(
      fit(x, as.data.frame(bad), subset = -(1:3), family = family),
      fit(x[kept, ], events[kept, ], family = family)
    )
    expect_error(
      fit(x, bad, subset = 1:10, family = family),
      "survival (times|status) must be"
    )
  }
}
# a NULL subset is none
for (family in c("aft", "hazard")) {
  same(
    fit(x, events, subset = NULL, family = family),
    fit(x, events, family = family)
  )
}
fractions <- put(triple, 2L, 0.5)
expect_identical(
  dbarts::dbarts(x, fractions, subset = kept)$model@family,
  "multinomial"
)
expect_error(dbarts::dbarts(x, fractions), "negative, fractional")
tuned <- function(...) {
  dbarts::xbart(
    ...,
    family = "binomial",
    n.trees = 5L,
    n.samples = 4L,
    n.burn = c(3L, 1L),
    n.reps = 1L,
    n.threads = 1L,
    seed = 3L
  )
}
expect_identical(
  tuned(x, put(pair, 2L, -1), subset = kept),
  tuned(x[kept, ], pair[kept, ])
)
# a subset that draws its rows is one draw here too
set.seed(4L)
drawn <- sample(n, 40L)
set.seed(4L)
expect_identical(
  tuned(x, pair, subset = sample(n, 40L)),
  tuned(x[drawn, ], pair[drawn, ])
)

# a data frame's text brings only the values its kept rows have, as on a
# formula; a factor keeps its levels, and as indicators the columns they fill
frame <- data.frame(
  x1 = x[, 1L],
  text = rep(c("a", "b", "c"), c(20L, 20L, 20L)),
  level = factor(rep(c("a", "b", "c"), c(20L, 20L, 20L)))
)
y <- x[, 1L] + rep(c(0, 1, 2), each = 20L)
noC <- 1:40
levelsOf <- function(data) {
  attr(dbarts:::dataPredictors(data), "factor.levels")[2:3]
}
expected <- list(c("a", "b"), c("a", "b", "c"))
expect_equal(
  levelsOf(dbartsData(frame, y, subset = noC)),
  expected,
  check.attributes = FALSE
)
expect_equal(
  levelsOf(dbartsData(
    y ~ x1 + text + level,
    frame,
    subset = noC,
    keep.data = FALSE
  )),
  expected,
  check.attributes = FALSE
)
for (factors in c("categorical", "indicators")) {
  for (rows in list(noC, frame$text != "b", c(30:60, 30:35), -(1:25))) {
    same(
      fit(frame, y, subset = rows, factors = factors),
      fit(frame[rows, ], y[rows], factors = factors)
    )
  }
}
same(
  fit(frame, y, subset = noC),
  fit(y ~ x1 + text + level, frame, subset = noC)
)
# the rows the na.action drops bring none either
noResponse <- replace(y, 41:60, NA)
expect_equal(
  levelsOf(dbartsData(frame, noResponse)),
  expected,
  check.attributes = FALSE
)
expect_error(
  dbartsData(frame, y, test = frame[60L, ], subset = noC),
  "text"
)
# columns stored sparse are cut the same way, an NA in the subset included
stored <- frame["x1"]
stored$s <- methods::as(replace(numeric(n), c(3, 9, 50), 1:3), "sparseVector")
stored$k <- sparseFactor(frame$level)
stored$m <- methods::as(
  methods::as(
    Matrix::Matrix(diag(n)[, 1:2], sparse = TRUE),
    "generalMatrix"
  ),
  "CsparseMatrix"
)
expect_identical(
  as.matrix(dbartsData(stored, y, subset = c(2:9, NA, 50L))@x),
  as.matrix(dbartsData(stored, y, subset = c(2:9, 50L))@x)
)
expect_identical(
  as.matrix(dbartsData(stored$m, y, subset = c(2:9, NA, 50L))@x),
  as.matrix(dbartsData(stored$m, y, subset = c(2:9, 50L))@x)
)
# an infinite value in a row left out stops no hurdle fit
amounts <- pmax(y, 0)
hurdle <- function(...) fit(..., family = "hurdle.lognormal")
expect_equal(
  extract(hurdle(x, replace(amounts, 2L, Inf), subset = kept)),
  extract(hurdle(x[kept, ], amounts[kept]))
)
expect_error(hurdle(x, replace(amounts, 5L, Inf), subset = kept), "finite")
# a value missing in a sparse column counts as one
stored$s[4L] <- NA
expect_equal(
  length(dbartsData(stored, y, na.action = na.omit, keep.data = FALSE)@y),
  n - 1L
)
# xbart reads 'subset' once
reads <- 0L
invisible(dbarts::xbart(
  x,
  pair,
  subset = {
    reads <- reads + 1L
    kept
  },
  family = "binomial",
  n.trees = 5L,
  n.samples = 4L,
  n.burn = c(3L, 1L),
  n.reps = 1L,
  n.threads = 1L
))
expect_equal(reads, 1L)
