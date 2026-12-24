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
