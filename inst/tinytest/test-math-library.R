# The C library's accuracy that the Polya-Gamma bounds assume, on this
# platform: each function the bounds call against 200-digit references
# (fixtures/mathlib-refs.csv, from the proof's gen_mathlib_refs.py), within
# 2^-51 relative at normal results, sin and cos within 2^-51 absolutely up to
# 2^16, the largest argument the bounds call them at, exp within 2^-1074 below
# the normal range and +inf only next to overflow.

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

# every row of a check that fails it, for the failure's message
failing <- function(passes, rows) {
  i <- which(rows & !(passes %in% TRUE))
  x <- ifelse(
    refs$fn[i] == "atan2",
    sprintf("%a, %a", refs$y[i], refs$x[i]),
    sprintf("%a", refs$x[i])
  )
  paste0(
    c(
      sprintf("%d of %d rows fail", length(i), sum(rows)),
      sprintf("%s(%s): value %a, error %a", refs$fn[i], x, values[i], error[i])
    ),
    collapse = "\n"
  )
}

# no finite value is near a reference past overflow, which is Inf
passes <- is.finite(refs$hi) & abs(error) <= 2^-51 * abs(refs$hi)
expect_true(all(passes[relative]), info = failing(passes, relative))
passes <- abs(error) <= tolerance
expect_true(all(passes[absolute]), info = failing(passes, absolute))
passes <- values == Inf & refs$hi >= (1 - 2^-51) * largest
expect_true(all(passes[overflow]), info = failing(passes, overflow))
