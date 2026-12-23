# Each kind of bound the compiled argument checks take, at, under and over its
# limit, on an integer's value, a double's and a vector's length: what the bound
# says is taken, anything else is an error that names the argument and the
# limit.

holds <- list(
  GT = function(x, limit) x > limit,
  LT = function(x, limit) x < limit,
  GEQ = function(x, limit) x >= limit,
  LEQ = function(x, limit) x <= limit,
  EQ = function(x, limit) x == limit,
  NE = function(x, limit) x != limit
)
said <- c(
  GT = "greater than ",
  LT = "less than ",
  GEQ = "greater than or equal to ",
  LEQ = "less than or equal to ",
  EQ = "equal to ",
  NE = "equal "
)
# NULL where x is taken, and the message where it is refused
check <- function(x, bound, limit, of.length = FALSE) {
  tryCatch(
    .Call(dbarts:::C_dbarts_assertBound, x, bound, limit, of.length),
    error = conditionMessage
  )
}
expectBound <- function(taken, answer, bound, limit, info) {
  if (taken) {
    expect_null(answer, info = info)
  } else {
    expect_true(
      is.character(answer) &&
        startsWith(answer, "x ") &&
        grepl(said[[bound]], answer, fixed = TRUE) &&
        endsWith(answer, limit),
      info = paste0(info, ": ", answer)
    )
  }
}

for (bound in names(holds)) {
  for (limit in c(-3L, 0L, 5L)) {
    for (x in limit + (-1:1)) {
      expectBound(
        holds[[bound]](x, limit),
        check(x, bound, limit),
        bound,
        as.character(limit),
        paste("integer", x, bound, limit)
      )
    }
  }
  # the nearest doubles to the limit count as under and over it
  for (limit in c(-2.5, 1, 1e6)) {
    step <- abs(limit) * 2^-52
    for (x in limit + c(-1, -step, 0, step, 1)) {
      expectBound(
        holds[[bound]](x, limit),
        check(x, bound, limit),
        bound,
        sprintf("%f", limit),
        paste("double", format(x, digits = 17L), bound, limit)
      )
    }
  }
  for (x in list(integer(5L), numeric(5L))) {
    for (limit in 4:6) {
      expectBound(
        holds[[bound]](5L, limit),
        check(x, bound, limit, TRUE),
        bound,
        as.character(limit),
        paste("length of", typeof(x), bound, limit)
      )
    }
  }
}

# an infinite limit holds of every finite double or of none, the two orders
# that leave the limit out among them
for (bound in names(holds)) {
  for (limit in c(-Inf, Inf)) {
    for (x in c(-1e300, 0, 1e300)) {
      expect_identical(
        is.null(check(x, bound, limit)),
        holds[[bound]](x, limit),
        info = paste(x, bound, limit)
      )
    }
  }
}
for (limit in c(-Inf, Inf)) {
  expect_null(check(limit, "GEQ", limit))
  expect_null(check(limit, "LEQ", limit))
}
expect_true(is.character(check(Inf, "LEQ", 1)))
expect_true(is.character(check(-Inf, "GEQ", 1)))
