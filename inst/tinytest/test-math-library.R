# The C library's accuracy that the Polya-Gamma bounds assume, on this
# platform: each function the bounds call against 200-digit references
# (fixtures/mathlib-refs.csv, from the proof's gen_mathlib_refs.py), within
# 2^-51 relative at normal results, sin and cos within 2^-51 absolutely, exp
# within 2^-1074 below the normal range and +inf only next to overflow.

refs <- utils::read.csv(
  "fixtures/mathlib-refs.csv",
  colClasses = "character",
  stringsAsFactors = FALSE
)
for (column in c("x", "y", "hi", "lo")) {
  refs[[column]] <- as.numeric(refs[[column]])
}

values <- numeric(nrow(refs))
for (fn in unique(refs$fn)) {
  rows <- refs$fn == fn
  values[rows] <- .Call(
    dbarts:::C_dbarts_mathLibrary,
    fn,
    refs$x[rows],
    refs$y[rows]
  )
}

# the error against the double-double hi + lo, exact to its rounding
error <- (values - refs$hi) - refs$lo
largest <- .Machine$double.xmax
relative <- refs$check == "rel" |
  (refs$check == "overflow" & is.finite(values))
absolute <- refs$check == "abs"
overflow <- refs$check == "overflow" & !is.finite(values)
tolerance <- ifelse(
  refs$fn == "exp" & absolute,
  2^-1074,
  2^-51
)

# the worst row of a check, named in the failure's message
worst <- function(excess, rows) {
  i <- which(rows)[which.max(excess[rows])]
  sprintf("%s(%a): error %a", refs$fn[i], refs$x[i], error[i])
}

expect_true(all(is.finite(error[relative | absolute])))
excess <- ifelse(error == 0, 0, abs(error) / (2^-51 * abs(refs$hi)))
expect_true(all(excess[relative] <= 1), info = worst(excess, relative))
excess <- ifelse(error == 0, 0, abs(error) / tolerance)
expect_true(all(excess[absolute] <= 1), info = worst(excess, absolute))
expect_true(all(
  values[overflow] == Inf &
    refs$hi[overflow] >= (1 - 2^-51) * largest
))
