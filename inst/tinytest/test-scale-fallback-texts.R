# The warnings for too few rows in the likelihood to set a scale say what was
# read and no more, and every call that reads a scale again says so.

n <- 30L
set.seed(20261222L)
d <- data.frame(x1 = runif(n), x2 = runif(n), t = rnorm(n))
d$y <- d$x1 + rnorm(n)
one <- replace(numeric(n), 1L, 1)
five <- replace(numeric(n), 1:5, 1)
ctl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  updateState = FALSE
)
mk <- function(data = y ~ x1 + x2, frame = d, ...) {
  dbarts(data, frame, control = ctl, n.trees = 5L, seed = 3L, ...)
}
# the text of every warning a call raises
said <- function(expr) {
  text <- character()
  withCallingHandlers(expr, warning = function(w) {
    text <<- c(text, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  text
}
forest <- dbarts:::dbartsForests$forest
linear <- dbarts:::dbartsPriors$linear

# new() uses the numbers its data record. With the response's range recorded and
# a numeric basis's scale cleared, only the basis's scale is read.
two <- list(forest(), forest(basis = d$t))
full <- mk(forests = two)
again <- function(data, from = full) {
  new("dbartsSampler", from$control, from$model, data)
}
rows <- full$data
dbarts:::dataWeights(rows) <- one
expect_identical(said(again(rows)), character())
cleared <- rows
cleared@basis.scale <- NULL
expect_identical(
  said(again(cleared)),
  paste0(
    "fewer than two distinct values of the response are in the likelihood ",
    "(1 of 30 observations is in it), so the scale of forest \"d$t\"'s basis ",
    "is taken from all 30"
  )
)
# with the range cleared too, the text names it
unrecorded <- cleared
unrecorded@response.range <- NULL
expect_identical(
  said(again(unrecorded)),
  paste0(
    "fewer than two distinct values of the response are in the likelihood ",
    "(1 of 30 observations is in it), so the response's scale, the prior's ",
    "center and the scale of forest \"d$t\"'s basis are taken from all 30"
  )
)
# enough rows in, and a basis whose sd is stated: nothing to say
enough <- cleared
dbarts:::dataWeights(enough) <- five
expect_identical(said(again(enough)), character())
stated <- mk(forests = list(forest(), forest(basis = d$t, sd = 0.3)))
statedRows <- stated$data
dbarts:::dataWeights(statedRows) <- one
expect_identical(said(again(statedRows, stated)), character())

# setData with rows switched off says what a creation from the same data says,
# apart from the starting sigma, which it keeps
masked <- function(active, ...) {
  s <- mk(...)
  s$setActiveRows(active)
  s$data
}
lead <- paste0(
  "fewer than two distinct values of the response are in the likelihood ",
  "(1 of 30 observations is in it), so the response's scale"
)
text <- paste0(lead, " and the prior's center are taken from all 30")
oneRow <- masked(one)
expect_identical(
  said(dbarts(oneRow, control = ctl, n.trees = 5L, seed = 3L)),
  paste0(
    lead,
    ", the prior's center and the starting sigma are taken from all 30"
  )
)
s <- mk()
expect_identical(said(s$setData(oneRow, updateScale = TRUE)), text)
expect_identical(
  dbarts:::dataResponseRange(s$data),
  range(d$y)
)
# the next call that keeps the scale says so
kept <- paste0(
  "fewer than two distinct values of the response are in the likelihood, so ",
  "the response's scale and the prior's center are kept as they were (said ",
  "once per sampler)"
)
expect_identical(said(s$setResponse(3 * d$y, updateScale = TRUE)), kept)

# the other calls that read the scale again keep it, and say so; without
# updateScale they read nothing and say nothing
doors <- list(
  setResponse = function(s, u) s$setResponse(d$y + 1, updateScale = u),
  setOffset = function(s, u) s$setOffset(d$x2, updateScale = u),
  setWeights = function(s, u) s$setWeights(rep(1, n), updateScale = u),
  setActiveRows = function(s, u) s$setActiveRows(one, updateScale = u)
)
for (door in names(doors)) {
  for (rowsIn in list(one, five)) {
    for (u in c(TRUE, FALSE)) {
      s <- mk()
      s$setActiveRows(rowsIn)
      if (door == "setActiveRows") {
        call <- function() s$setActiveRows(rowsIn, updateScale = u)
      } else {
        call <- function() doors[[door]](s, u)
      }
      expect_identical(
        said(call()),
        if (u && sum(rowsIn) == 1) kept else character(),
        info = paste(door, sum(rowsIn), u)
      )
    }
  }
}

# setData quiet: enough rows in, nothing read again, or the data's own record
expect_identical(
  said(mk()$setData(masked(five), updateScale = TRUE)),
  character()
)
expect_identical(
  said(mk()$setData(oneRow, updateScale = FALSE)),
  character()
)
expect_identical(said(mk()$setData(oneRow)), character())

# a leaf covariate read from every row, the scale kept: the rows are out by the
# mask, not by a weight
leafed <- function(...) mk(leaf.prior = linear("x2"), ...)
leafRows <- masked(one, leaf.prior = linear("x2"))
for (u in list(FALSE, NULL)) {
  s <- leafed()
  expect_identical(
    said(s$setData(leafRows, updateScale = u, updateStandardization = TRUE)),
    paste0(
      "one observation is in the likelihood (1 of 30 is kept by the ",
      "active-row mask), so the center and scale of \"x2\" are taken from all 30"
    )
  )
}
# five rows in holding one response value: the response is the cause
flat <- d
flat$y[1:5] <- 2
flatRows <- masked(five, frame = flat, leaf.prior = linear("x2"))
expect_identical(
  said(
    leafed()$setData(
      flatRows,
      updateScale = TRUE,
      updateStandardization = TRUE
    )
  ),
  paste0(
    "fewer than two distinct values of the response are in the likelihood ",
    "(5 of 30 observations are in it), so the response's scale, the prior's ",
    "center and the center and scale of \"x2\" are taken from all 30"
  )
)

# a count fit reads its response too, and its rows go out the same way
d$count <- rpois(n, 3)
s <- mk(count ~ x1 + x2, family = "nbinom")
s$setActiveRows(one)
expect_identical(
  said(mk(count ~ x1 + x2, family = "nbinom")$setData(
    s$data,
    updateScale = TRUE
  )),
  text
)

# its weights are counts, and it reads every row at its count, however it came
# by them: a creation says so as setData does, whatever the leaf
counted <- 3 * one
atCounts <- paste0(
  "fewer than two distinct values of the response are in the likelihood ",
  "(1 of 30 observations is in it), so the response's scale and the prior's ",
  "center are taken from all 30 at their weights' counts, a weight of 0 read ",
  "as 1"
)
creation <- said(
  s <- mk(count ~ x1 + x2, family = "nbinom", weights = counted)
)
# the other warning says that a row of weight 0 stays in the fit
expect_identical(
  creation[!grepl("^rows with 'weights' of 0", creation)],
  atCounts
)
data <- s$data
data@response.range <- NULL
expect_identical(
  said(mk(count ~ x1 + x2, family = "nbinom")$setData(
    data,
    updateScale = TRUE
  )),
  atCounts
)
atOnes <- replace(counted, counted == 0, 1)
expect_equal(
  dbarts:::dataResponseRange(s$data)[[1L]],
  log(sum(atOnes * d$count) / sum(atOnes)),
  tolerance = 1e-14
)

# ten rows of positive weight, one of them kept by the mask: every row is read,
# as the text says and as a creation from the same data reads
ten <- replace(numeric(n), 1:10, 1)
for (family in c("gaussian", "nbinom")) {
  form <- if (family == "gaussian") y ~ x1 + x2 else count ~ x1 + x2
  both <- mk(form, family = family, weights = ten)
  both$setActiveRows(one)
  data <- both$data
  data@response.range <- NULL
  s <- mk(form, family = family)
  expect_identical(
    said(s$setData(data, updateScale = TRUE)),
    text,
    info = family
  )
  read <- dbarts:::dataResponseRange(s$data)
  everyRow <- if (family == "gaussian") {
    range(d$y)
  } else {
    log(mean(d$count)) + 0:1
  }
  expect_equal(read, everyRow, tolerance = 1e-14, info = family)
  creation <- said(
    created <- dbarts(
      data,
      control = ctl,
      n.trees = 5L,
      seed = 3L,
      family = family
    )
  )
  expect_true(
    grepl("the response's scale.* are taken from all 30$", creation),
    info = family
  )
  expect_identical(
    read,
    dbarts:::dataResponseRange(created$data),
    info = family
  )
}

# a creation names the mask under every family that reads no response, and the
# weight where the weights are what leave the rows out
d$o <- factor(rep_len(1:3, n), ordered = TRUE)
d$b <- rep_len(0:1, n)
lead <- "one observation is in the likelihood (1 of 30 "
tail <- "), so the center and scale of \"x2\" are taken from all 30"
formulas <- list(
  probit = b ~ x1 + x2,
  logistic = b ~ x1 + x2,
  ordinal = o ~ x1 + x2
)
for (family in names(formulas)) {
  s <- leafed(formulas[[family]], family = family)
  data <- s$data
  data@standardization <- NULL
  dbarts:::dataWeights(data) <- one
  expect_identical(
    said(again(data, s)),
    paste0(lead, "has a positive weight", tail),
    info = family
  )
  s$setActiveRows(one)
  data <- s$data
  data@standardization <- NULL
  expect_identical(
    said(again(data, s)),
    paste0(lead, "is kept by the active-row mask", tail),
    info = family
  )
}

# weights and the mask each leaving rows out: the text names what did it. The
# weights keep ten rows; the mask keeps one of them, or none of them
eleventh <- replace(numeric(n), 11L, 1)
only <- function(outBy, count = "one observation is", rowsIn = "1") {
  paste0(count, " in the likelihood (", rowsIn, " of 30 ", outBy, "), so ")
}
both <- only("has a positive weight and is kept by the active-row mask")
none <- only(
  "have a positive weight and are kept by the active-row mask",
  "no observation is",
  "0"
)
cases <- list(
  # a mask that drops only rows of weight 0 leaves them to the weights
  list(one, one, only("has a positive weight")),
  list(one, five, only("has a positive weight")),
  list(ten, one, both),
  list(ten, eleventh, none)
)
covariate <- "the center and scale of \"x2\" are taken from all 30"
weighted <- function(sampler, weights, active) {
  data <- sampler$data
  dbarts:::dataWeights(data) <- weights
  s <- again(data, sampler)
  s$setActiveRows(active)
  data <- s$data
  data@standardization <- NULL
  data
}
for (family in c(names(formulas), "gaussian")) {
  form <- if (family == "gaussian") y ~ x1 + x2 else formulas[[family]]
  base <- leafed(form, family = family)
  for (case in cases) {
    data <- weighted(base, case[[1L]], case[[2L]])
    info <- paste(family, sum(case[[1L]]), sum(case[[2L]]), case[[3L]])
    # setData keeps a gaussian sampler's range, so its text counts the rows
    s <- leafed(form, family = family)
    expect_identical(
      said(s$setData(data, updateScale = FALSE, updateStandardization = TRUE)),
      paste0(case[[3L]], covariate),
      info = info
    )
    # a creation from data with a gaussian range recorded names the response
    if (family != "gaussian") {
      expect_identical(
        said(again(data, base)),
        paste0(case[[3L]], covariate),
        info = info
      )
    }
  }
}

# a numeric basis's scale, under a family that reads no response
d$dose <- d$t
for (family in c("probit", "logistic")) {
  s <- mk(
    b ~ x1 + x2,
    family = family,
    forests = list(forest(), forest(basis = d$dose))
  )
  scale <- "the scale of forest \"d$dose\"'s basis is taken from all 30"
  for (case in c(
    list(list(NULL, one, only("is kept by the active-row mask"))),
    cases
  )) {
    data <- s$data
    if (!is.null(case[[1L]])) {
      dbarts:::dataWeights(data) <- case[[1L]]
    }
    made <- again(data, s)
    made$setActiveRows(case[[2L]])
    data <- made$data
    data@basis.scale <- NULL
    expect_identical(
      said(again(data, s)),
      paste0(case[[3L]], scale),
      info = paste(family, case[[3L]])
    )
  }
}
