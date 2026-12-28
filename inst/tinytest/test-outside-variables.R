# A formula may use a variable that is not a column of the fit's data. New rows
# that have a column of its name are read there. Where they have none, a value
# for each training row is refused, and one value for all rows is the fit's.

set.seed(71L)
n <- 40L
d <- data.frame(x1 = rnorm(n), g = rep(1:4, 10L), h = gl(8L, 5L))
v <- rnorm(n)
k <- 2
d$y <- d$x1 + 2 * v + rnorm(n, 0, 0.2)
d$z <- as.integer(d$y > 0)
d$semi <- ifelse(d$z == 1L, exp(d$y / 4), 0)
d$count <- rep(1:3, length.out = n)
# the same fits with every variable a column, to compare with
whole <- cbind(d, v = v)

args <- list(
  n.trees = 5L,
  n.samples = 6L,
  n.burn = 4L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
settings <- c(args, list(keepTrees = TRUE, seed = 3L))
# the other arguments stay as they are written
fitTo <- function(formula, data = d, ...) {
  written <- as.list(substitute(list(...)))[-1L]
  call <- as.call(c(quote(bart), list(formula, data), written, settings))
  suppressMessages(suppressWarnings(eval(call, parent.frame())))
}
# as many new rows as training rows, and fewer: the number decides nothing
newRows <- list(
  data.frame(x1 = rnorm(n), g = rev(d$g), h = d$h, v = rnorm(n)),
  data.frame(x1 = rnorm(9L), g = d$g[1:9], h = d$h[1:9], v = rnorm(9L))
)
without <- function(rows) rows[setdiff(names(rows), "v")]
lacking <- "'v' is not a column of the fit's data .* add a column 'v'"

# every door -----------------------------------------------------------------

groups <- rep(1:4, each = 10L)
byGroup <- function(formula, data, ...) {
  suppressWarnings(do.call(
    rbart_vi,
    c(list(formula, data, group.by = groups, ...), settings)
  ))
}
doors <- list(
  term = list(y ~ x1 + poly(v, 2), list()),
  offset = list(y ~ x1 + offset(v), list()),
  hurdle = list(semi ~ x1 + v, list(family = "hurdle.lognormal")),
  multinomial = list(factor(count) ~ x1 + v, list(family = "multinomial"))
)
for (name in names(doors)) {
  door <- doors[[name]]
  outside <- do.call(fitTo, c(list(door[[1L]], d), door[[2L]]))
  inside <- do.call(fitTo, c(list(door[[1L]], whole), door[[2L]]))
  for (rows in newRows) {
    expect_equal(predict(outside, rows), predict(inside, rows), info = name)
    expect_error(predict(outside, without(rows)), lacking, info = name)
  }
}
for (rows in newRows) {
  tested <- function(data) fitTo(y ~ x1 + v, data, test = rows)$yhat.test
  expect_equal(tested(d), tested(whole))
  expect_error(fitTo(y ~ x1 + v, test = without(rows)), lacking)
  expect_error(
    fitTo(y ~ x1 + offset(v), test = without(rows)),
    lacking
  )
}

outside <- byGroup(y ~ x1 + v, d)
inside <- byGroup(y ~ x1 + v, whole)
for (rows in newRows) {
  of <- groups[seq_len(nrow(rows))]
  expect_equal(
    predict(outside, rows, group.by = of),
    predict(inside, rows, group.by = of)
  )
  expect_error(predict(outside, without(rows), group.by = of), lacking)
}

control <- dbartsControl(n.chains = 1L, n.threads = 1L)
samplerOf <- function(data) {
  dbarts(y ~ x1 + v, data, n.trees = 5L, control = control, sigest = 1)
}
outside <- samplerOf(d)
inside <- samplerOf(whole)
for (rows in newRows) {
  expect_equal(outside$predict(rows), inside$predict(rows))
  expect_error(outside$predict(without(rows)), lacking)
  outside$setTestPredictor(rows)
  expect_equal(unname(outside$data@x.test[, "v"]), rows$v)
  expect_error(outside$setTestPredictor(without(rows)), lacking)
}

if (requireNamespace("survival", quietly = TRUE)) {
  d$time <- rep(c(1, 2, 3, 3), 10L)
  d$status <- rep(c(1, 1, 0, 1, 1), 8L)
  hazardOf <- function(data) {
    fitTo(survival::Surv(time, status) ~ x1 + v, data)
  }
  outside <- hazardOf(d)
  curveAt <- function(fit) {
    pdbart(fit, xind = "x1", levs = list(c(-1, 1)), times = 1, pl = FALSE)$fd
  }
  inside <- hazardOf(cbind(d, v = v))
  expect_equal(curveAt(outside), curveAt(inside))
  for (rows in newRows) {
    expect_equal(
      predict(outside, rows, type = "survival", times = 1:2),
      predict(inside, rows, type = "survival", times = 1:2)
    )
    expect_error(
      predict(outside, without(rows), type = "survival", times = 1:2),
      lacking
    )
  }
}

# the offset argument and the weights -----------------------------------------

outside <- fitTo(y ~ x1, offset = v / 2)
inside <- fitTo(y ~ x1, whole, offset = v / 2)
for (rows in newRows) {
  expect_equal(predict(outside, rows), predict(inside, rows))
  expect_error(
    predict(outside, without(rows)),
    "'v/2', which has one value for each training row"
  )
}
expect_error(
  fitTo(y ~ x1, offset = v / 2, test = without(newRows[[1L]])),
  "'v/2', which has one value for each training row"
)

# the weights of a predictive draw are read as the weights of a column are, and
# at 1 where the new rows have none
u <- rep_len(1:3, n) / 2
few <- data.frame(x1 = d$x1[1:4], u = c(0, 1, 2, 0))
known <- cbind(d, u = u)
groups <- rep_len(1:4, n)
response <- d$y
x1 <- d$x1
varying <- function(formula, ..., door = bart) {
  suppressMessages(eval(substitute(
    door(
      formula,
      weights = u / 2,
      n.trees = 5L,
      n.samples = 4L,
      n.burn = 2L,
      n.chains = 1L,
      n.threads = 1L,
      keepTrees = TRUE,
      verbose = FALSE,
      seed = 3L,
      ...
    )
  )))
}
fits <- list(
  varying(y ~ x1, d),
  varying(y ~ x1, d, door = rbart_vi, group.by = groups, n.thin = 1L),
  varying(response ~ x1)
)
insides <- list(
  varying(y ~ x1, known),
  varying(y ~ x1, known, door = rbart_vi, group.by = groups, n.thin = 1L),
  varying(y ~ x1, known)
)
draws <- function(fit, rows) {
  set.seed(8)
  if (inherits(fit, "rbart")) {
    predict(fit, rows, group.by = 1:4, type = "ppd")
  } else {
    predict(fit, rows, type = "ppd")
  }
}
for (i in seq_along(fits)) {
  for (rows in list(few, as.list(few))) {
    expect_silent(own <- draws(fits[[i]], rows))
    expect_equal(unname(is.na(own[1L, ])), few$u == 0, info = i)
    expect_equal(own, draws(insides[[i]], rows), info = i)
    expect_warning(
      none <- draws(fits[[i]], rows["x1"]),
      "assume weight 1; add the column 'u' to 'newdata'",
      info = i
    )
    expect_false(anyNA(none), info = i)
  }
}
# a test sample's too: the training rows' values are not its own
expect_equal(varying(y ~ x1, d, test = few)$weights.test, few$u / 2)
expect_null(varying(y ~ x1, d, test = d["x1"])$weights.test)

# model.frame and model.matrix ------------------------------------------------

outside <- fitTo(y ~ x1 + v)
rows <- cbind(newRows[[2L]], y = 0)
expect_equal(model.frame(outside, data = rows)$v, rows$v)
expect_equal(unname(model.matrix(outside, data = rows)[, "v"]), rows$v)
expect_error(model.frame(outside, data = without(rows)), lacking)
expect_error(model.matrix(outside, data = without(rows)), lacking)
# the fit's own rows have the fit's values
expect_equal(model.frame(outside)$v, v)
expect_equal(model.frame(outside, subset = 1:5)$v, v[1:5])
outside <- fitTo(y ~ x1, weights = abs(v), offset = v)
expect_error(model.frame(outside, data = without(rows)), "one value|no value")
expect_equal(
  model.frame(outside, data = rows)[["(offset)"]],
  rows$v
)

response <- d$y
outside <- fitTo(response ~ x1)
expect_error(model.frame(outside, data = rows), "response 'response'")
expect_equal(
  model.frame(outside, data = cbind(rows, response = 5))$response,
  rep(5, nrow(rows))
)
outside <- fitTo(log(exp(y) + k) ~ x1)
expect_equal(
  model.frame(outside, data = d[1:7, ])[[1L]],
  log(exp(d$y[1:7]) + k)
)

# one value for all rows, or a table that a column indexes --------------------

knots <- c(-0.5, 0.5)
table <- c(3, 1, 4, 1.5)
state <- setNames(rnorm(8L), levels(d$h))
constant <- fitTo(
  y ~ I(x1 * k) + splines::ns(x1, knots = knots) + table[g] + state[h]
)
fixed <- fitTo(
  y ~
    I(x1 * 2) +
    splines::ns(x1, knots = c(-0.5, 0.5)) +
    table[g] +
    state[h]
)
for (rows in newRows) {
  expect_equal(predict(constant, rows), predict(fixed, rows))
}
# the table has as many values as the fit has rows
long <- rnorm(n)
short <- long[1:4]
expect_equal(
  predict(fitTo(y ~ x1, offset = long[g]), newRows[[2L]]),
  predict(fitTo(y ~ x1, offset = short[g]), newRows[[2L]])
)
# a column of that name in the new rows is read, as lm reads it
rows <- cbind(newRows[[2L]], k = 5)
sampler <- dbarts(y ~ I(x1 * k), d, n.trees = 5L, control = control, sigest = 1)
sampler$setTestPredictor(rows)
expect_equal(as.vector(sampler$data@x.test), rows$x1 * 5)
sampler$setTestPredictor(newRows[[2L]])
expect_equal(as.vector(sampler$data@x.test), rows$x1 * 2)

# a term is evaluated as written, where it was written ------------------------

rates <- list(v = v)
settingsList <- list(k = 3)
inList <- function() {
  v <- numeric(n)
  k <- 100
  list(
    fitTo(y ~ x1 + with(rates, v)),
    dbarts(
      y ~ with(settingsList, x1 * k),
      d,
      n.trees = 5L,
      control = control,
      sigest = 1
    )
  )
}
fits <- inList()
expect_error(predict(fits[[1L]], newRows[[1L]]), "fit again")
fits[[2L]]$setTestPredictor(newRows[[2L]])
expect_equal(as.vector(fits[[2L]]$data@x.test), newRows[[2L]]$x1 * 3)

# rates$v has no name a column could have, on as many rows or on others
held <- "'rates\\$v' is not a column .* add it to the data .* fit again"
for (formula in list(y ~ x1 + rates$v, y ~ rates$v)) {
  outside <- fitTo(formula)
  for (rows in newRows) {
    expect_error(predict(outside, rows), held)
  }
}
expect_error(predict(fitTo(y ~ v), without(newRows[[2L]])), lacking)
expect_error(
  predict(fitTo(y ~ x1 + offset(rates$v)), newRows[[1L]]),
  "fit again"
)
# the training rows need nothing
expect_equal(predict(outside), extract(outside, sample = "train"))

# which rows a value is of -----------------------------------------------------

# what new rows need for a term, NULL for nothing and NA for a term they cannot
# have
neededBy <- function(term, rows = d) {
  formula <- reformulate(term, "y", env = parent.frame())
  sampler <- dbarts(formula, rows, control = control, sigest = 1)
  needs <- attr(dbarts:::predictorAttr(sampler$data, "terms"), "needs")
  if (length(needs$held) > 0L) {
    NA
  } else if (length(needs$outside) > 0L) {
    needs$outside
  }
}
nested <- list(a = list(v = v, one = rep(1, n)))
place <- new.env()
place$v <- v
across <- rbind(a = v)
model <- lm(y ~ x1, d)
config <- list(k = 2, ids = seq_len(n))
block <- rep(0:1, c(16, 24))
ones <- rep(1, n)
rare <- replace(numeric(n), which.min(d$x1), 1)
noLabels <- NULL

# an array of three dimensions
layers <- array(rnorm(2 * n), c(n, 2L, 1L))
expect_identical(neededBy("layers[, 1, 1]"), "layers")
expect_null(neededBy("layers[g, 1, 1]"))
expect_null(neededBy("layers[g, 1, 1]", as.list(d)))
expect_error(
  predict(fitTo(y ~ x1, offset = layers[, 2, 1]), newRows[[1L]]),
  "one value for each training row"
)
# one row that holds a value for each row
for (data in list(d, as.list(d))) {
  outside <- fitTo(y ~ x1, data, offset = t(v))
  for (rows in newRows) {
    expect_equal(
      predict(outside, rows),
      predict(fitTo(y ~ x1, whole, offset = v + 0), rows)
    )
    expect_error(
      predict(outside, without(rows)),
      "'t\\(v\\)', which has one value for each training row"
    )
  }
}
# in a list of any depth, an environment, a matrix or the code itself
for (term in c(
  "ifelse(x1 > 0, nested$a$v, 0)",
  "ifelse(x1 > 0, nested$a$one, 0)",
  "ifelse(x1 > 0, place$v, 0)",
  "ifelse(x1 > 0, across['a', ], 0)",
  "ifelse(x1 > 0, resid(model), 0)",
  paste0("ifelse(x1 > 0, ", deparse1(v), ", 0)")
)) {
  expect_identical(neededBy(term), NA, info = term)
}
# with values that repeat, in blocks or one alone
expect_identical(neededBy("ifelse(x1 > 0, block, 0)"), "block")
expect_identical(neededBy("ifelse(x1 > 0, ones, 0)"), "ones")
expect_identical(neededBy("ifelse(x1 > 0, rare, 0)"), "rare")
# or read for another row than their own
expect_identical(neededBy("ones[rev(seq_along(x1))]"), "ones")
expect_identical(neededBy("nested$a$one[rev(seq_along(x1))]"), NA)
# read in the order of the rows
expect_identical(neededBy("cumsum(v)"), "v")
expect_identical(neededBy("I(v - mean(v))"), "v")
# and gives the right value where the new rows have it
outside <- fitTo(y ~ x1 + cumsum(v))
inside <- fitTo(y ~ x1 + cumsum(v), whole)
for (rows in newRows) {
  expect_equal(predict(outside, rows), predict(inside, rows))
  expect_error(predict(outside, without(rows)), lacking)
}
# a term that uses all rows, beside what has room for a value for each
for (term in c(
  "I((x1 - mean(x1)) * coef(model)[2])",
  "I(x1 - mean(x1) + config$k)",
  "I(x1 - mean(x1) + long[g])",
  "I(x1 - mean(v))",
  "I(cumsum(x1) * k)",
  "cut(x1, c(-Inf, 0, Inf), labels = noLabels)"
)) {
  expect_null(neededBy(term), info = term)
}
# a generic that attaching a package makes of a base function, as Matrix does of
# mean, is that function still
local({
  methods::setGeneric("mean", where = environment())
  for (term in c(
    "I(cumsum(x1 - mean(x1)))",
    "I(vapply(seq_along(x1), function(i) mean(x1[max(1, i - 2):i]), 0))"
  )) {
    expect_null(neededBy(term), info = term)
  }
  centered <- function(x) cumsum(x - mean(x))
  outside <- fitTo(y ~ forest(x1) + forest(x1, basis = centered(x1)))
  inside <- fitTo(
    y ~ forest(x1) + forest(x1, basis = I(cumsum(x1 - base::mean(x1))))
  )
  expect_equal(predict(outside, newRows[[2L]]), predict(inside, newRows[[2L]]))
})
# a function written out in a term, or a NULL, has no value for a row, whether or
# not R kept the function's source; what the function reads is read by name
missingPart <- list(k = 2, u = NULL)
cuts <- c(-Inf, 0, Inf)
written <- c(
  "I(vapply(seq_along(x1), function(i) mean(x1[max(1, i - 2):i]), 0))",
  "I(Reduce(function(a, b) .8 * a + .2 * b, x1, accumulate = TRUE))",
  "I(ave(x1, g, FUN = function(z) cumsum(z)))",
  "cut(cumsum(x1), cuts, labels = NULL)",
  "I(cumsum(x1) * missingPart$k)",
  "I(sapply(x1, function(z) z * k))",
  "I(sapply(x1, \\(z) z * k))",
  "I(vapply(x1, function(z) min(z, k), 0))",
  "I(sapply(x1, function(z, m = k) z * m))",
  "I(sapply(x1, function(z, m = k * s) { s <- 3; z * m }))"
)
previousOptions <- options(keep.source = TRUE)
for (keep in c(TRUE, FALSE)) {
  options(keep.source = keep)
  readTerm <- function(term) {
    # str2lang() never keeps the source
    parse(text = paste("y ~ g +", term), keep.source = keep)[[1L]]
  }
  for (term in written) {
    formula <- eval(readTerm(term))
    column <- function(rows) {
      value <- eval(formula[[3L]][[3L]], rows)
      cbind(rows, term = if (is.factor(value)) value else as.numeric(value))
    }
    outside <- fitTo(formula)
    inside <- fitTo(y ~ g + term, column(d))
    for (rows in newRows) {
      expect_equal(
        predict(outside, without(rows)),
        predict(inside, column(rows)),
        info = paste(term, keep)
      )
    }
  }
  outside <- fitTo(eval(readTerm(
    "I(vapply(seq_along(x1), function(i) v[i], 0))"
  )))
  expect_error(predict(outside, without(newRows[[1L]])), lacking)
  # an argument is no variable of that name
  outside <- fitTo(eval(readTerm("I(sapply(x1, function(v) v * 2))")))
  expect_equal(dim(predict(outside, without(newRows[[2L]]))), c(6L, 9L))
}
options(previousOptions)

# values that the code itself makes for these very rows are those rows' own, on
# as many rows as on fewer
levelsOf <- c(0.2, 0.9)
for (term in c(
  "x1 + rep(0:1, each = 20)",
  "x1 + rep(0:1, 20)",
  "x1 + 1:40",
  "x1 * seq_len(n)",
  "x1 + rep(levelsOf, c(10, 30))",
  "x1 + v + rep(0:1, each = 20)",
  "ifelse(1:40 > 20, x1, 0)",
  "x1 + rep(0:1, each = 4 * 5)",
  "x1 + rep(1:2^3, 5)",
  "rep(x1[1:20], 2)",
  "x1 + seq(0.1, 4, 0.1)",
  "x1 + seq(0.1, 4, by = 1 / 10)",
  "ifelse(x1 > 0, 1:40, 0)",
  "ifelse(x1 > 0, seq_len(n), 0)",
  "ifelse(x1 > 0, seq(0.1, 4, 0.1), 0)"
)) {
  expect_identical(neededBy(sprintf("I(%s)", term)), NA, info = term)
  expect_identical(neededBy(sprintf("x1 + offset(%s)", term)), NA, info = term)
}
made <- "one value for each training row"
offsetFit <- fitTo(y ~ x1, offset = x1 + rep(0:1, each = 20))
basisFit <- fitTo(
  y ~ forest(x1) + forest(x1, basis = I(x1 + rep(0:1, each = 20)))
)
weightsFit <- fitTo(y ~ x1, weights = exp(x1) + rep(0:1, each = 20))
responseFit <- fitTo(y + rep(0:1, each = 20) ~ x1)
for (rows in newRows) {
  expect_error(predict(offsetFit, rows), made)
  expect_error(predict(basisFit, rows), "fit again")
  expect_warning(predict(weightsFit, rows, type = "ppd"), "no weights")
  expect_error(
    model.frame(responseFit, data = cbind(rows, y = 0)),
    "have no value for the fit's response"
  )
}
# a table written out in a term holds for any rows, however long it is
for (term in c(
  "findInterval(x1, seq(-3, 3, 0.05))",
  "approx(seq(-5, 5, 0.1), seq(-5, 5, 0.1)^2, x1)$y",
  "I(g %in% seq(2, 200, 2))",
  "I(c(5, 1, 3, 2)[g])",
  "I(rep(1:4, 10)[g])"
)) {
  expect_null(neededBy(term), info = term)
}
# what follows the rows, in their order or by their number, goes on
for (term in c(
  "I(c(0, head(x1, -1)) * k)",
  "I(x1 + rep(0:1, length.out = length(x1)))",
  "I(ave(x1, g))",
  "I(sin(2 * pi * cumsum(x1) / 365))"
)) {
  expect_null(neededBy(term), info = term)
}
for (rows in newRows) {
  outside <- fitTo(y ~ forest(x1) + forest(x1, basis = I(cumsum(x1) * k)))
  inside <- fitTo(y ~ forest(x1) + forest(x1, basis = I(cumsum(x1) * 2)))
  expect_equal(predict(outside, rows), predict(inside, rows))
}
# a level that only one row has, or each of the first, middle and last
for (at in list(1L, n, c(1L, n %/% 2L + 1L, n))) {
  lone <- cbind(d, lone = letters[replace(d$g, at, 4L + seq_along(at))])
  labels <- 1:20
  for (term in c(
    sprintf("factor(lone, labels = labels[1:%d])", 4L + length(at)),
    "relevel(factor(lone), ref = 'e')",
    "I(x1 * tapply(x1, lone, mean)[['e']])"
  )) {
    expect_null(neededBy(term, lone), info = paste(term, at[1L]))
  }
}
# a value for each row beside a table with as many rows
states <- cbind(d, state = rev(state.name[seq_len(n)]))
areas <- list(name = state.name[seq_len(n)], area = state.area[seq_len(n)])
stateNames <- areas$name
stateAreas <- areas$area
for (term in c(
  "I(v + sapply(state, function(s) stateAreas[stateNames == s]))",
  "I(v * unlist(lapply(state, function(s) stateAreas[[match(s, stateNames)]])))",
  "I(v + stateAreas[match(state, stateNames)])",
  "I(cumsum(v) * stateAreas[[40]])"
)) {
  expect_identical(neededBy(term, states), "v", info = term)
}
# a table in another order, where one row less leaves a state with no value
shuffled <- rev(seq_len(n))
shuffledNames <- stateNames[shuffled]
sizes <- log(stateAreas[shuffled])
sizeOf <- quote(sapply(state, function(s) sizes[shuffledNames == s]))
tabled <- cbind(states, size = unname(eval(sizeOf, states)))
expect_null(neededBy(deparse1(sizeOf), states))
fitsOf <- function(size, data) {
  eval(bquote(list(
    fitTo(y ~ x1 + .(size), data),
    fitTo(y ~ x1, data, offset = .(size)),
    fitTo(y ~ forest(x1) + forest(x1, basis = .(size)), data)
  )))
}
outside <- fitsOf(sizeOf, states)
inside <- fitsOf(quote(size), tabled)
rows <- cbind(tabled[7:1, c("state", "size")], x1 = rnorm(7L))
for (i in seq_along(outside)) {
  expect_equal(predict(outside[[i]], rows), predict(inside[[i]], rows))
}
for (few in 2:3) {
  rows <- d[seq_len(few), ]
  beside <- v[seq_len(few)]
  expect_identical(neededBy("cbind(x1, beside)", rows), "beside")
  expect_null(neededBy("I(x1 * k)", rows))
  expect_null(neededBy("log(x1^2)", rows))
  expect_null(neededBy("I(cumsum(x1))", rows))
  expect_identical(neededBy("I(x1 + seq_len(few))", rows), NA)
}

# a column with the name of a function that a term calls is not asked for
named <- cbind(d, c = rnorm(n), cut = rnorm(n), ifelse = rnorm(n))
for (term in c(
  "cut(x1, c(-Inf, 0, Inf))",
  "I(ifelse(get('g') > 2, x1, 0))",
  "I(c(1, 2)[1 + (x1 > 0)])"
)) {
  outside <- fitTo(reformulate(c("g", term), "y"), named)
  inside <- fitTo(reformulate(c("g", term), "y"))
  expect_equal(
    predict(outside, newRows[[2L]]),
    predict(inside, newRows[[2L]]),
    info = term
  )
}
# a function of the user's may assign outside itself
calls <- 0
counted <- function(x) {
  calls <<- calls + 1
  x * 2
}
outside <- fitTo(y ~ forest(x1) + forest(x1, basis = counted(x1)))
inside <- fitTo(y ~ forest(x1) + forest(x1, basis = I(x1 * 2)))
expect_equal(predict(outside, newRows[[2L]]), predict(inside, newRows[[2L]]))

# seeing which leaves the random stream as it was
set.seed(4L)
before <- .Random.seed
invisible(neededBy("I(jitter(x1) * mean(v))"))
drawn <- .Random.seed
set.seed(4L)
invisible(neededBy("I(jitter(x1) * 2)"))
expect_identical(.Random.seed, drawn)

outside <- fitTo(y ~ x1, offset = ifelse(x1 > 0, nested$a$v, 0))
expect_error(predict(outside, newRows[[1L]]), "one value for each training row")
outside <- fitTo(y ~ cut(x1, c(-Inf, 0, Inf), labels = noLabels) + g)
inside <- fitTo(y ~ cut(x1, c(-Inf, 0, Inf), labels = NULL) + g)
expect_equal(predict(outside, newRows[[2L]]), predict(inside, newRows[[2L]]))
# without data every variable is outside, and a table among many is no column
local({
  x1 <- d$x1
  g <- d$g
  y <- d$y
  w1 <- w2 <- w3 <- rnorm(n)
  terms <- dbarts:::predictorAttr(
    dbartsData(y ~ I(long[g] + w1 + w2 + w3 + v + x1)),
    "terms"
  )
  expect_identical(
    sort(dbarts:::columnsRead(terms)),
    c("g", "v", "w1", "w2", "w3", "x1")
  )
})

# a list or an environment as the data may hold a constant --------------------

for (data in list(c(as.list(whole), k = 2), list2env(c(whole, k = 2)))) {
  expect_equal(
    predict(fitTo(y ~ x1 + I(v * k), data), newRows[[2L]]),
    predict(fitTo(y ~ x1 + I(v * 2), whole), newRows[[2L]])
  )
}

# and in either, or in a data frame, a column may be read by a name that is
# computed
columnName <- "v"
for (data in list(whole, as.list(whole), list2env(whole))) {
  for (term in c(
    "I(x1 + 5 * get(columnName))",
    "I(x1 + mget(columnName, inherits = TRUE)[[1L]])",
    "I(x1 + eval(as.name(columnName)))"
  )) {
    expect_null(neededBy(term, data), info = term)
  }
  outside <- list(
    fitTo(y ~ x1, data, offset = x1 + get(columnName)),
    fitTo(y ~ forest(x1) + forest(x1, basis = I(x1 + get(columnName))), data)
  )
  inside <- list(
    fitTo(y ~ x1, whole, offset = x1 + v),
    fitTo(y ~ forest(x1) + forest(x1, basis = I(x1 + v)), whole)
  )
  response <- fitTo(y + get(columnName) ~ x1, data)
  for (rows in newRows) {
    for (i in 1:2) {
      expect_equal(predict(outside[[i]], rows), predict(inside[[i]], rows))
    }
    expect_equal(
      model.frame(response, data = cbind(rows, y = 0))[[1L]],
      rows$v
    )
  }
}

# a variable outside the data read by a computed name is asked for by its own
constantName <- "k"
for (term in c(
  "I(x1 + get(columnName))",
  "ifelse(x1 > 0, get(columnName), 0)",
  "ifelse(x1 > 0, get('v'), 0)",
  "I(x1 + eval(as.name(columnName)))",
  "I(x1 + eval(str2lang('v * 2')))"
)) {
  expect_identical(neededBy(term), "v", info = term)
}
expect_null(neededBy("I(x1 * get(constantName))"))
for (rows in newRows) {
  outside <- list(
    fitTo(y ~ x1, offset = ifelse(x1 > 0, get(columnName), 0)),
    fitTo(
      y ~
        forest(x1) + forest(x1, basis = ifelse(x1 > 0, get(columnName), 0))
    )
  )
  inside <- list(
    fitTo(y ~ x1, whole, offset = ifelse(x1 > 0, v, 0)),
    fitTo(
      y ~ forest(x1) + forest(x1, basis = ifelse(x1 > 0, v, 0)),
      whole
    )
  )
  for (i in 1:2) {
    expect_equal(predict(outside[[i]], rows), predict(inside[[i]], rows))
    expect_error(
      predict(outside[[i]], without(rows)),
      "for new rows|for the rows|'v'"
    )
  }
}
# and not one that a function of its name is found past
for (written in expression(
  sapply(x1, "abs"),
  sapply(x1, abs),
  vapply(x1, FUN = abs, 0)
)) {
  outside <- fitsOf(written, cbind(d, abs = rnorm(n)))
  inside <- fitsOf(quote(abs(x1)), d)
  for (i in seq_along(outside)) {
    expect_equal(
      unname(predict(outside[[i]], newRows[[2L]])),
      unname(predict(inside[[i]], newRows[[2L]])),
      info = deparse1(written)
    )
  }
}
# while one that is read is asked for
for (written in expression(I(x1 * mean), I(x1 + mean(mean)))) {
  for (fit in fitsOf(written, cbind(d, mean = v))) {
    expect_error(predict(fit, newRows[[2L]]), "'mean'|, which cannot be eval")
  }
}
# what a term reads before it assigns a value of its own to the name
asks <- c(
  lacking,
  "which has one value for each training row",
  "'newdata' is missing variable 'v'"
)
for (written in expression(
  {
    v <- 2 * v
    v + x1
  },
  local({
    v <- v * 2
    x1 + v
  }),
  {
    x1 <- x1 + 2 * v
    x1
  }
)) {
  outside <- fitsOf(written, d)
  inside <- fitsOf(quote(I(x1 + 2 * v)), whole)
  for (i in seq_along(outside)) {
    for (rows in newRows) {
      expect_equal(
        unname(predict(outside[[i]], rows)),
        unname(predict(inside[[i]], rows)),
        info = i
      )
      expect_error(predict(outside[[i]], without(rows)), asks[i])
    }
  }
}
# what a term assigns, itself or beyond it, is no column either
last <- NULL
for (term in c("{ own <- x1; own * 2 }", "{ last <<- x1; last * 2 }")) {
  outside <- fitTo(reformulate(c("g", term), "y"))
  inside <- fitTo(reformulate(c("g", "I(x1 * 2)"), "y"))
  expect_equal(
    unname(predict(outside, newRows[[2L]])),
    unname(predict(inside, newRows[[2L]]))
  )
}

# a variable found by a name that is put together, or in an attached table ---

assign("dbartsTestValues", v, envir = globalenv())
assign("dbartsTestConstant", 2, envir = globalenv())
attach(list(attachedValues = v, attachedConstant = 2), name = "dbartsTestTable")
withDoors <- function(term, check) {
  term <- str2lang(term)
  check(fitTo(eval(bquote(y ~ x1 + .(term)))))
  check(fitTo(eval(bquote(y ~ x1 + offset(.(term))))))
  check(eval(bquote(fitTo(y ~ x1, offset = .(term)))))
  check(fitTo(eval(bquote(y ~ forest(x1) + forest(x1, basis = .(term))))))
}
for (term in c(
  "I(x1 + get(paste0('dbartsTest', 'Values')))",
  "ifelse(x1 > 0, get(paste0('dbartsTest', 'Values')), 0)",
  "ifelse(x1 > 0, get(sprintf('dbartsTest%s', 'Values')), 0)",
  "ifelse(x1 > 0, eval(str2lang(paste0('dbartsTest', 'Values'))), 0)",
  "ifelse(x1 > 0, attachedValues, 0)",
  "ifelse(x1 > 0, get('attachedValues'), 0)",
  "ifelse(x1 > 0, get(paste0('attached', 'Values')), 0)"
)) {
  name <- if (grepl("attached", term)) "attachedValues" else "dbartsTestValues"
  withDoors(term, function(fit) {
    for (rows in newRows) {
      expect_error(predict(fit, rows), "one value|missing", info = term)
      rows[[name]] <- rows$v
      expect_equal(length(predict(fit, rows)), 6L * nrow(rows), info = term)
    }
  })
}
withDoors(
  "ifelse(x1 > 0, as.environment('dbartsTestTable')$attachedValues, 0)",
  function(fit) expect_error(predict(fit, newRows[[1L]]), "one value")
)
# as a response and as weights
for (written in expression(
  I(y + get(paste0("dbartsTest", "Values"))),
  ifelse(y > 0, get(paste0("dbartsTest", "Values")), 0),
  ifelse(y > 0, get("attachedValues"), 0)
)) {
  outside <- fitTo(eval(bquote(.(written) ~ x1)))
  for (rows in newRows) {
    expect_error(
      model.frame(outside, data = cbind(rows, y = rows$x1)),
      "have no value for the fit's response"
    )
  }
}
outside <- fitTo(y ~ x1, weights = exp(get("attachedValues")))
expect_warning(
  predict(outside, newRows[[1L]], type = "ppd"),
  "add the column 'attachedValues'"
)
# a constant is used, with no message
for (term in c(
  "I(x1 * get(paste0('dbartsTest', 'Constant')))",
  "I(x1 * attachedConstant)",
  "I(x1 * get('attachedConstant'))"
)) {
  inside <- list()
  withDoors("I(x1 * 2)", function(fit) inside[[length(inside) + 1L]] <<- fit)
  door <- 0L
  withDoors(term, function(fit) {
    door <<- door + 1L
    for (rows in newRows) {
      expect_silent(result <- predict(fit, rows))
      expect_equal(result, predict(inside[[door]], rows), info = term)
    }
  })
}
# a function of the user's that finds them so, reads an option or makes them
options(dbarts.test.values = v, dbarts.test.constant = 2)
valuesName <- "dbartsTestValues"
constantName <- "dbartsTestConstant"
own <- list(
  function(x) ifelse(x > 0, get("dbartsTestValues"), 0),
  function(x) ifelse(x > 0, get(paste0("dbartsTest", "Values")), 0),
  function(x) ifelse(x > 0, get("attachedValues"), 0),
  function(x) ifelse(x > 0, getOption("dbarts.test.values"), 0),
  function(x) ifelse(x > 0, options()$dbarts.test.values, 0),
  function(x) ifelse(x > 0, seq(0.1, 4, 0.1), 0),
  # by a name or code that is not written in it
  function(x) ifelse(x > 0, get(valuesName), 0),
  function(x) ifelse(x > 0, base::get0(valuesName), 0),
  function(x) ifelse(x > 0, eval(as.name(valuesName)), 0),
  function(x) ifelse(x > 0, do.call("get", list(valuesName)), 0),
  function(x) ifelse(x > 0, lapply(valuesName, get)[[1L]], 0),
  function(x) ifelse(x > 0, getOption(paste0("dbarts.test.", "values")), 0),
  function(x) {
    from <- c("dbarts", "test", "values")
    ifelse(x > 0, getOption(paste(from, collapse = ".")), 0)
  },
  # from all the options, or beside a change of one
  function(x) {
    all <- base::options()
    ifelse(x > 0, all$dbarts.test.values, 0)
  },
  function(x) ifelse(x > 0, base::options()["dbarts.test.values"][[1L]], 0),
  function(x) ifelse(x > 0, base::options("dbarts.test.values")[[1L]], 0),
  function(x) {
    old <- base::options(digits = 4)
    on.exit(base::options(old))
    ifelse(x > 0, getOption("dbarts.test.values"), 0)
  }
)
for (ownFunction in own) {
  outside <- fitTo(y ~ forest(x1) + forest(x1, basis = ownFunction(x1)))
  weighted <- fitTo(y ~ x1, weights = 1 + abs(ownFunction(x1)))
  for (rows in newRows) {
    expect_error(
      predict(outside, rows),
      "fit again",
      info = deparse1(body(ownFunction))
    )
    expect_warning(
      predict(weighted, rows, type = "ppd"),
      "for the training rows alone",
      info = deparse1(body(ownFunction))
    )
  }
}
# and one that reads or makes nothing of the kind; in a test file options() is
# tinytest's own
own <- list(
  function(x) x * getOption("dbarts.test.constant"),
  function(x) x * getOption("dbarts.test.none", 2),
  function(x) {
    old <- base::options(digits = 4)
    on.exit(base::options(old))
    x * 2
  },
  function(x) {
    old <- base::options()
    on.exit(base::options(old))
    base::options(digits = 4)
    x * 2
  },
  function(x) x * base::options("dbarts.test.constant")[[1L]],
  function(x, options = list(k = 2)) x * options$k
)
inside <- fitTo(y ~ forest(x1) + forest(x1, basis = I(x1 * 2)))
for (ownFunction in own) {
  outside <- fitTo(y ~ forest(x1) + forest(x1, basis = ownFunction(x1)))
  weighted <- fitTo(y ~ x1, weights = exp(ownFunction(x1)))
  for (rows in newRows) {
    expect_equal(predict(outside, rows), predict(inside, rows))
    expect_silent(predict(weighted, rows, type = "ppd"))
  }
}
# a constant found by a name that is not written, in a basis
own <- list(
  function(x) x * get(constantName),
  function(x) x * eval(as.name(constantName)),
  function(x) get("identity")(x) * 2
)
for (ownFunction in own) {
  outside <- fitTo(y ~ forest(x1) + forest(x1, basis = ownFunction(x1)))
  for (rows in newRows) {
    expect_equal(predict(outside, rows), predict(inside, rows))
  }
}
# a name handed to it as text
readsText <- function(x, name) ifelse(x > 0, get(name), 0)
outside <- fitTo(
  y ~ forest(x1) + forest(x1, basis = readsText(x1, "dbartsTestValues"))
)
expect_error(predict(outside, newRows[[1L]]), "fit again")
options(dbarts.test.values = NULL, dbarts.test.constant = NULL)
detach("dbartsTestTable", character.only = TRUE)
rm("dbartsTestValues", "dbartsTestConstant", envir = globalenv())

# a table that has the name of a function, with its column a variable too
df <- data.frame(v = v)
for (term in c(
  "ifelse(x1 > 0, with(df, v), 0)",
  "ifelse(x1 > 0, eval(quote(v), df), 0)"
)) {
  withDoors(term, function(fit) {
    for (rows in newRows) {
      expect_error(predict(fit, rows), "one value", info = term)
    }
  })
}
# of which one number is taken
inside <- fitTo(y ~ forest(x1) + forest(x1, basis = x1))
outside <- fitTo(y ~ forest(x1) + forest(x1, basis = I(x1 * nrow(df) / 40)))
expect_equal(predict(outside, newRows[[2L]]), predict(inside, newRows[[2L]]))
rm(df)

# a forest's basis ------------------------------------------------------------

b <- rep(c(-1, 1), length.out = n)
outside <- fitTo(y ~ forest(x1) + forest(x1, basis = b))
inside <- fitTo(y ~ forest(x1) + forest(x1, basis = b), cbind(d, b = b))
for (rows in newRows) {
  rows$b <- rep(c(1, 1, -1), length.out = nrow(rows))
  expect_equal(predict(outside, rows), predict(inside, rows))
  expect_error(
    predict(outside, rows[setdiff(names(rows), "b")]),
    "'b'"
  )
}
# a basis that names no variable
for (written in expression(
  rep(0:1, each = 20),
  factor(rep(1:2, 20)),
  get("b")
)) {
  outside <- fitTo(eval(bquote(
    y ~ forest(x1) + forest(x1, basis = .(written))
  )))
  expect_error(predict(outside, newRows[[1L]]), "one value|'b'")
}
# what a function of the user's reads is not a column of any name, whether it
# reads it itself, by a default, or through another that calls it in turn
positive <- function(x) ifelse(x > 0, v, 0)
byDefault <- function(x, values = v) ifelse(x > 0, values, 0)
inTurn <- function(x, again = TRUE) if (again) inTurn(x, FALSE) else positive(x)
enclosed <- local({
  own <- v
  function(x) ifelse(x > 0, own, 0)
})
fromWorkspace <- function(x) ifelse(x > 0, globalenv()$dbartsTestValues, 0)
assign("dbartsTestValues", v, envir = globalenv())
for (written in expression(
  positive(x1),
  positive(x1) * k,
  byDefault(x1),
  inTurn(x1),
  enclosed(x1),
  fromWorkspace(x1),
  ifelse(x1 > 0, .GlobalEnv$dbartsTestValues, 0),
  ifelse(x1 > 0, get("dbartsTestValues", envir = .GlobalEnv), 0)
)) {
  outside <- fitTo(eval(bquote(
    y ~ forest(x1) + forest(x1, basis = I(.(written)))
  )))
  for (rows in newRows) {
    expect_error(
      predict(outside, rows),
      "fit again",
      info = deparse1(written)
    )
  }
}
outside <- fitTo(positive(y) ~ x1)
expect_error(
  model.frame(outside, data = cbind(newRows[[1L]], y = 1)),
  "have no value for the fit's response"
)
outside <- fitTo(y ~ x1, weights = exp(positive(x1)))
expect_error(
  model.frame(outside, data = cbind(newRows[[1L]], y = 1)),
  "have no value for the fit's weights"
)
expect_identical(
  neededBy("I(ifelse(x1 > 0, .GlobalEnv$dbartsTestValues, 0))"),
  NA
)
expect_error(
  predict(
    fitTo(y ~ x1, offset = ifelse(x1 > 0, .GlobalEnv$dbartsTestValues, 0)),
    newRows[[1L]]
  ),
  "one value for each training row"
)
rm("dbartsTestValues", envir = globalenv())
# one that reads none of them answers, whatever the order of the rows does
lagged <- function(x) c(0, x[-length(x)])
twice <- function(x, depth = 1) if (depth > 0) twice(x * 2, depth - 1) else x
curve <- splinefun(seq_len(n), rnorm(n))
for (terms in list(
  expression(lagged(x1), c(0, x1[-length(x1)])),
  expression(lagged(x1) * k, c(0, x1[-length(x1)]) * 2),
  expression(twice(x1), x1 * 2),
  expression(curve(g), curve(g) + 0)
)) {
  fits <- lapply(terms, function(written) {
    fitTo(eval(bquote(y ~ forest(x1) + forest(x1, basis = I(.(written))))))
  })
  for (rows in newRows) {
    expect_equal(
      predict(fits[[1L]], rows),
      predict(fits[[2L]], rows),
      info = deparse1(terms[[1L]])
    )
  }
}
# a function that writes down what it is given has the rows as they are
noted <- NULL
notes <- new.env()
note <- function(x) {
  noted <<- x
  notes$last <- x
  x * 2
}
outside <- fitTo(y ~ forest(x1) + forest(x1, basis = note(x1)))
expect_identical(noted, d$x1)
expect_identical(notes$last, d$x1)
notes$last <- NULL
outside <- fitTo(
  y ~ I({
    notes$last <- x1
    x1 * k
  })
)
expect_identical(notes$last, d$x1)

groupList <- list(b = b)
outside <- fitTo(
  y ~ forest(x1) + forest(x1, basis = ifelse(x1 > 0, groupList$b, 0))
)
expect_error(predict(outside, newRows[[1L]]), "fit again")

# partial dependence is of the fit's own rows, or of those given --------------

plotted <- function(data, xind) {
  curve <- pdbart(
    fitTo(y ~ x1 + v, data),
    xind = xind,
    levs = list(c(-1, 1)),
    pl = FALSE
  )
  curve$fd[[1L]]
}
expect_equal(plotted(d, "x1"), plotted(whole, "x1"))
expect_equal(plotted(d, "v"), plotted(whole, "v"))

# the training rows' values are the fit's, whatever the variables are now
curveOf <- function(fit) {
  pdbart(fit, xind = "x1", levs = list(c(-1, 1)), pl = FALSE)$fd[[1L]]
}
inFunction <- function(formula, ...) {
  own <- v
  parts <- list(own = v)
  multiplier <- b
  environment(formula) <- environment()
  fitTo(formula, ...)
}
outside <- inFunction(y ~ x1 + own)
expect_equal(curveOf(outside), plotted(whole, "x1"))
expect_equal(
  pd2bart(outside, xind = c("x1", "own"), pl = FALSE)$fd,
  pd2bart(fitTo(y ~ x1 + v, whole), xind = c("x1", "v"), pl = FALSE)$fd
)
expect_equal(
  model.frame(outside, subset = d$x1 > 0)$own,
  v[d$x1 > 0]
)
expect_equal(
  dim(model.matrix(outside, subset = d$x1 > 0)),
  c(sum(d$x1 > 0), 3L)
)
expect_equal(curveOf(inFunction(y ~ x1 + parts$own)), plotted(whole, "x1"))
expect_equal(
  curveOf(inFunction(y ~ forest(x1) + forest(x1, basis = multiplier))),
  curveOf(fitTo(y ~ forest(x1) + forest(x1, basis = b), cbind(d, b = b)))
)
# a basis that names no column of the data has a table as long as the data cut
# by no subset, and is asked for what it was at the fit
position <- rev(seq_len(n))
inside <- NULL
for (written in expression(long[position], I(b - mean(long)))) {
  asColumn <- cbind(d, value = eval(written))
  outside <- fitTo(
    eval(bquote(y ~ forest(x1) + forest(x1, basis = .(written)))),
    subset = c(TRUE, FALSE, TRUE, TRUE)
  )
  inside <- fitTo(
    y ~ forest(x1) + forest(x1, basis = value),
    asColumn,
    subset = c(TRUE, FALSE, TRUE, TRUE)
  )
  expect_equal(curveOf(outside), curveOf(inside), info = deparse1(written))
}
passing <- b
outside <- fitTo(y ~ forest(x1) + forest(x1, basis = passing))
passing <- 7
expect_error(predict(outside, newRows[[1L]][1L, ]), "'passing'")
changing <- v
outside <- fitTo(y ~ x1 + changing, offset = changing + 0)
inside <- fitTo(y ~ x1 + v, whole, offset = v + 0)
changing <- v[-1L] + 3
expect_equal(curveOf(outside), curveOf(inside))
rm(changing)
expect_equal(curveOf(outside), curveOf(inside))
# and kept once
record <- dbarts:::dataWritten(outside$fit$data, "offset")
expect_identical(names(record$training), character())

# no path with new rows reads them
spoil <- function(fit) {
  held <- fit$fit$dataHeld
  held@layout$coding$outside.values$v <- "not a number"
  fit$fit$dataHeld <- held
  fit
}
outside <- fitTo(y ~ x1 + v)
spoiled <- spoil(fitTo(y ~ x1 + v))
expect_error(curveOf(spoiled), "give the rows as 'newdata'")
for (rows in list(d, d[1:7, ])) {
  given <- cbind(rows, v = rev(rows$x1))
  expect_error(predict(spoiled, rows), "'v' is not a column")
  expect_error(spoiled$fit$predict(rows), "'v' is not a column")
  expect_error(spoiled$fit$setTestPredictor(rows), "'v' is not a column")
  expect_error(model.frame(spoiled, data = rows), "'v' is not a column")
  expect_error(
    pdbart(spoiled, xind = "x1", newdata = rows, pl = FALSE),
    "'v' is not a column"
  )
  expect_equal(predict(spoiled, given), predict(outside, given))
  expect_equal(spoiled$fit$predict(given), outside$fit$predict(given))
  expect_equal(
    model.frame(spoiled, data = given),
    model.frame(outside, data = given)
  )
}

# they go when the predictors are replaced, and change with the data
outside <- fitTo(y ~ x1 + v)
outside$fit$setPredictor(rev(v), "v", forceUpdate = TRUE)
expect_error(curveOf(outside), "'v' at the fit's rows, which are not kept once")
expect_error(model.frame(outside, subset = d$x1 > 0), "have been changed")
outside <- fitTo(y ~ x1 + v)
inside <- fitTo(y ~ x1 + v, whole)
other <- transform(whole, v = rev(v))
# one row's value is enough
outside <- fitTo(y ~ x1 + v)
installed <- outside$fit$setPredictor(v + 1e-8, "v", forceUpdate = "partial")
expect_true(any(installed))
expect_error(curveOf(outside), "'v' at the fit's rows, which are not kept once")
expect_error(model.frame(outside, subset = d$x1 > 0), "have been changed")
outside <- fitTo(y ~ x1 + v)
outside$fit$setData(local({
  v <- rev(v)
  dbartsData(y ~ x1 + v, d)
}))
inside$fit$setData(dbartsData(y ~ x1 + v, other))
expect_equal(
  pdbart(outside, xind = "x1", levs = list(c(-1, 1)), pl = FALSE)$fd,
  pdbart(
    inside,
    xind = "x1",
    levs = list(c(-1, 1)),
    newdata = other,
    pl = FALSE
  )$fd
)
outside$fit$setData(dbartsData(whole[c("x1", "v")], d$y))
expect_null(dbarts:::predictorAttr(outside$fit$data, "outside.values"))
outside <- fitTo(y ~ forest(x1) + forest(x1, basis = b))
outside$fit$setPredictor(rev(d$x1), "x1", forceUpdate = TRUE)
expect_error(curveOf(outside), "'b' at the fit's rows, which are not kept once")
# but not where a basis is, and put back
outside <- fitTo(y ~ forest(x1) + forest(x1, basis = b))
before <- curveOf(outside)
outside$fit$setForestBasis(2, -b)
expect_error(curveOf(outside), "basis of forest \"b\" was replaced")
outside$fit$setForestBasis(2, b)
expect_equal(curveOf(outside), before)
# a joint update of several samplers drops them where it installs a value, and
# not where every row is refused, as each is alone in a leaf
atTwo <- data.frame(x1 = c(-1, 1), y = c(-3, 3))
ofTwo <- c(2, 5)
pair <- lapply(1:2, function(i) fitTo(y ~ x1 + ofTwo, atTwo, sigest = 1))
samplers <- lapply(pair, `[[`, "fit")
installed <- updatePredictorPerObservationJointly(samplers, c(5, 2), "ofTwo")
expect_false(any(installed))
before <- list(ofTwo = ofTwo)
for (fit in pair) {
  expect_equal(dbarts:::predictorAttr(fit$fit$data, "outside.values"), before)
}
installed <- updatePredictorPerObservationJointly(samplers, c(2, 5.5), "ofTwo")
expect_true(any(installed))
for (fit in pair) {
  expect_null(dbarts:::predictorAttr(fit$fit$data, "outside.values"))
}
# a fit that needs none of them still has its curve
outside <- fitTo(y ~ forest(x1) + forest(x1, basis = I(x1 * k)))
before <- curveOf(outside)
outside$fit$setPredictor(d$x1, "x1", forceUpdate = "partial")
expect_equal(curveOf(outside), before)

# a variable that no training row makes a term read --------------------------

source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

# New rows that do read it have the fit's value of a constant or a table; one
# with a value for each training row stops the call there, whatever the fit's
# caller has of its name, unless the new rows have a column for it.
full <- data.frame(x1 = d$x1, x2 = rnorm(n), s = "Ohio", y = d$y)
gaps <- data.frame(x1 = rnorm(n), x2 = rnorm(n), s = "Ohio")
gaps$x1[1:3] <- NA
gaps$s[4L] <- "Texas"
filler <- 0.7
rate <- c(Ohio = 1, Texas = 2, Iowa = 3)
kept <- list(v = v)
fitAs <- function(place, term, data = full) {
  term <- str2lang(term)
  switch(
    place,
    term = fitTo(eval(bquote(y ~ x2 + .(term))), data),
    `offset()` = fitTo(eval(bquote(y ~ x2 + offset(.(term)))), data),
    basis = fitTo(
      eval(bquote(y ~ forest(x2) + forest(x2, basis = .(term)))),
      data
    ),
    offset = eval(bquote(fitTo(y ~ x2, .(data), offset = .(term)))),
    weights = eval(bquote(fitTo(y ~ x2, .(data), weights = abs(.(term)) + 1)))
  )
}
onRows <- function(place, fit, rows) {
  set.seed(8L)
  predict(fit, rows, type = if (place == "weights") "ppd" else "ev")
}
places <- c("term", "offset()", "basis", "offset", "weights")
for (place in places) {
  # the same fit with the term's values a column
  expectSame <- function(term, rows) {
    asColumn <- function(rows) {
      transform(rows, t = unname(eval(str2lang(term), rows)))
    }
    expect_equal(
      onRows(place, fitAs(place, term), rows),
      onRows(place, fitAs(place, "t", asColumn(full)), asColumn(rows)),
      info = paste(place, term)
    )
  }
  expectSame("ifelse(is.na(x1), filler, x1)", gaps)
  expectSame("ifelse(is.na(x1), x2 * k, x1)", gaps)
  expectSame("ifelse(s == 'Texas', rate[['Texas']], x2)", gaps)
  withV <- cbind(gaps, v = seq_len(n) / n)
  noGaps <- transform(gaps, x1 = x2)
  for (term in c(
    "ifelse(is.na(x1), v, x1)",
    "ifelse(is.na(x1), get('v'), x1)"
  )) {
    expectSame(term, withV)
    # rows that do not read it need none
    expectSame(term, noGaps)
    fit <- fitAs(place, term)
    again <- reloadOf(fit)
    wanted <- if (place == "offset") "no column 'v'" else "add a column 'v'"
    for (rows in list(gaps, gaps[1:9, ])) {
      for (x in list(fit, fit, again)) {
        expect_error(onRows(place, x, rows), wanted, info = paste(place, term))
      }
    }
  }
  # one that no column can stand for
  expect_error(
    onRows(place, fitAs(place, "ifelse(is.na(x1), kept$v, x1)"), gaps),
    if (place == "offset") {
      "cannot be evaluated"
    } else {
      "make what is used of it a variable"
    },
    info = place
  )
  # a column of the data is asked for, one with a function's name too
  named <- cbind(full, df = rnorm(n))
  fit <- fitAs(place, "ifelse(is.na(x1), df, x1)", named)
  if (place == "weights") {
    set.seed(8L)
    expect_warning(predict(fit, noGaps, type = "ppd"), "add the column 'df'")
  } else {
    expect_error(onRows(place, fit, noGaps), "'df'", info = place)
  }
}

# Values for each training row in any part of an object are known for such, read
# by the training rows or not.
Slotted <- methods::setClass(
  "dbartsTestSlotted",
  representation(v = "ANY"),
  where = environment()
)
Referred <- methods::setRefClass(
  "dbartsTestReferred",
  fields = list(v = "numeric"),
  where = environment()
)
inList <- list(1, list(a = list(v = v)))
oneEach <- as.list(v)
inEnv <- list2env(list(.v = v))
inEnv$outer <- list2env(list(inner = inEnv))
slotted <- Slotted(v = list(inEnv))
referred <- Referred$new(v = v)
beside <- structure(list2env(list(k = 2)), v = structure(1, v = v))
across <- rbind(a = v, b = 1)
layered <- array(rep(v, each = 2L), c(2L, n, 1L))
days <- as.POSIXlt(as.Date("2020-01-01") + seq_len(n))
inCode <- list(expression(1), as.call(list(as.name("c"), v)))
inFunction <- list(f = function() v)
closed <- list(
  f = local({
    own <- v
    function() own
  })
)
made <- list(f = splinefun(seq_len(n), v))
# a binding or a size that cannot be had hides none of the others
failing <- list2env(list(v = v, k = 2))
makeActiveBinding("open", function() stop("not open yet"), failing)
Closed <- methods::setClass(
  "dbartsTestClosed",
  representation(k = "numeric"),
  where = environment()
)
methods::setMethod(
  "dim",
  "dbartsTestClosed",
  function(x) stop("not open yet"),
  where = environment()
)
closedFile <- list(Closed(k = 2), v = v)
parts <- c(
  "inList[[2]]$a$v",
  "unlist(oneEach)",
  "inEnv$.v",
  "inEnv$outer$inner$outer$inner$.v",
  "slotted@v[[1]]$.v",
  "referred$v",
  "attr(attr(beside, 'v'), 'v')",
  "across['a', ]",
  "layered[1, , 1]",
  "days$yday + days$year",
  "eval(inCode[[2]])",
  "inFunction$f()",
  "closed$f()",
  "made$f(seq_along(x1))",
  "failing$v",
  "closedFile$v"
)
filled <- fitAs("term", "x1")
for (place in places) {
  for (part in parts) {
    info <- paste(place, part)
    fit <- fitAs(place, paste0("ifelse(is.na(x1), ", part, ", x1)"))
    if (place == "weights" && part %in% c("inFunction$f()", "closed$f()")) {
      # weights that call a function of the user's are judged by what it reads
      expect_warning(predict(fit, gaps, type = "ppd"), "training rows alone")
      next
    }
    for (rows in list(gaps, gaps[1:9, ])) {
      expect_error(
        onRows(place, fit, rows),
        if (place == "offset") {
          "cannot be evaluated"
        } else {
          "for the training rows|for each training row"
        },
        info = info
      )
    }
    expect_equal(dim(onRows(place, fit, noGaps[1:9, ]))[2L], 9L, info = info)
    fit <- fitAs(place, paste0("I(x1 + ", part, ")"))
    if (place == "weights") {
      expect_warning(
        predict(fit, noGaps, type = "ppd"),
        "training rows alone|add the column 'days'",
        info = info
      )
    } else {
      expect_error(
        onRows(place, fit, noGaps),
        "one value for each training row|missing variable 'days'",
        info = info
      )
    }
  }
}
# one that has none answers, whatever stops beside it
failing <- list2env(list(k = 2))
makeActiveBinding("open", function() stop("not open yet"), failing)
closedFile <- Closed(k = 2)
methods::setClass(
  "dbartsTestUnsized",
  representation(k = "numeric"),
  where = environment()
)
methods::setMethod(
  "dim",
  "dbartsTestUnsized",
  function(x) c(NA_integer_, 3L),
  where = environment()
)
unsized <- methods::new("dbartsTestUnsized", k = 2)
expected <- predict(fitAs("term", "ifelse(is.na(x1), 2, x1)"), gaps)
for (part in c("failing$k", "closedFile@k", "unsized@k")) {
  fit <- fitAs("term", paste0("ifelse(is.na(x1), ", part, ", x1)"))
  expect_equal(predict(fit, gaps), expected, info = part)
}
# a method that many objects share is gone over for each of them
sharing <- lapply(seq_len(20L), function(i) {
  own <- if (i == 20L) v else i
  function() own
})
fit <- fitAs("term", "ifelse(is.na(x1), sharing[[20]](), x1)")
expect_error(predict(fit, gaps), "'sharing' has values for the training rows")

# a value of the global environment or an option is the training rows' where it
# has one for each, and what is read there by no written name is held
assign("dbartsTestValues", v, envir = globalenv())
assign("dbartsTestConstant", 2, envir = globalenv())
previous <- options(dbartsTestValues = v, dbartsTestConstant = 2)
for (part in c(
  "globalenv()$dbartsTestValues",
  "get('dbartsTestValues', envir = .GlobalEnv)",
  "get('dbartsTestValues', globalenv())",
  "globalenv()[['dbartsTestValues']]",
  "with(globalenv(), dbartsTestConstant)",
  "getOption('dbartsTestValues')",
  "getOption('noSuchOption', getOption('dbartsTestValues'))",
  "base::options()$dbartsTestValues",
  "getOption(paste0('dbartsTest', 'Constant'))"
)) {
  term <- paste0("ifelse(is.na(x1), ", part, ", x1)")
  for (place in setdiff(places, "weights")) {
    fit <- fitAs(place, term)
    expect_error(
      onRows(place, fit, gaps),
      "one value for each training row",
      info = paste(place, part)
    )
  }
  expect_warning(
    predict(fitAs("weights", term), gaps, type = "ppd"),
    "training rows alone",
    info = part
  )
}
for (part in c(
  "globalenv()$dbartsTestConstant",
  ".GlobalEnv[['dbartsTestConstant']]",
  "get('dbartsTestConstant', globalenv())",
  "get('dbartsTestConstant', envir = .GlobalEnv)",
  "getOption('dbartsTestConstant')",
  "base::getOption('noSuchOption', 2)",
  "base::options()$dbartsTestConstant"
)) {
  for (term in c("x1 * PART", "ifelse(is.na(x1), PART, x1)")) {
    rows <- if (startsWith(term, "x1")) noGaps else gaps
    for (place in places) {
      expect_equal(
        onRows(
          place,
          fitAs(place, paste0("I(", sub("PART", part, term), ")")),
          rows
        ),
        onRows(
          place,
          fitAs(place, paste0("I(", sub("PART", "2", term), ")")),
          rows
        ),
        info = paste(place, part, term)
      )
    }
  }
}
# a longer one read row by row
assign("dbartsTestValues", c(v, v), envir = globalenv())
fit <- fitAs("term", "I(x1 + globalenv()$dbartsTestValues[seq_along(x1)])")
expect_error(predict(fit, noGaps), "one value for each training row")
assign("dbartsTestValues", list2env(list(v = c(v, v))), envir = globalenv())
fit <- fitAs("term", "I(x1 + globalenv()$dbartsTestValues$v[seq_along(x1)])")
expect_error(predict(fit, noGaps), "one value for each training row")
# weights that call a function of the user's too
ownWeights <- function(x) abs(x) + 1
drawn <- function(weights) {
  set.seed(8L)
  fit <- eval(bquote(fitTo(y ~ x2, full, weights = .(str2lang(weights)))))
  set.seed(8L)
  predict(fit, noGaps, type = "ppd")
}
for (part in c(
  "globalenv()$dbartsTestConstant",
  "getOption('digits')"
)) {
  expect_equal(
    drawn(paste("ownWeights(x1) *", part)),
    drawn(paste("ownWeights(x1) *", eval(str2lang(part)))),
    info = part
  )
}
expect_warning(
  drawn("ownWeights(x1) + abs(getOption('dbartsTestValues'))"),
  "training rows alone"
)
options(previous)
rm("dbartsTestValues", "dbartsTestConstant", envir = globalenv())
fit <- fitAs("term", "round(x1, getOption('digits'))")
expect_equal(predict(fit, noGaps), predict(filled, noGaps), tolerance = 1e-6)
# a class whose elements are of its own class
start <- strptime("2020-01-01", "%Y-%m-%d", tz = "UTC")
since <- cbind(full, at = as.POSIXct(start) + seq_len(n) * 86400)
fit <- fitAs("term", "as.numeric(difftime(at, start, units = 'days'))", since)
expect_equal(
  predict(fit, since),
  predict(
    fitAs("term", "t", cbind(full, t = seq_len(n))),
    data.frame(
      x2 = full$x2,
      t = seq_len(n)
    )
  )
)

# the other readers of a fit
term <- "ifelse(is.na(x1), v, x1)"
expect_error(
  fitTo(eval(bquote(y ~ x2 + .(str2lang(term)))), full, test = gaps),
  "add a column 'v'"
)
outside <- fitAs("term", term)
expect_error(model.frame(outside, data = cbind(gaps, y = 0)), "a column 'v'")
expect_equal(model.frame(outside)[[3L]], full$x1)
for (what in c("offset", "weights")) {
  expect_error(
    model.frame(fitAs(what, term), data = cbind(gaps, y = 0)),
    "'v'",
    info = what
  )
}
# partial dependence sets a value in the training rows, which have theirs
high <- "ifelse(x1 > 50, v, x2)"
asColumn <- cbind(full, v = v)
for (place in setdiff(places, "weights")) {
  curves <- lapply(list(full, asColumn), function(data) {
    pdbart(
      fitAs(place, high, data),
      xind = "x2",
      levs = list(c(-1, 1)),
      pl = FALSE
    )$fd
  })
  expect_equal(curves[[1L]], curves[[2L]], info = place)
}
high <- y ~ x2 + x1 + ifelse(x1 > 50, v, x2)
curves <- lapply(list(full, asColumn), function(data) {
  pdbart(fitTo(high, data), xind = "x1", levs = list(c(0, 60)), pl = FALSE)$fd
})
expect_equal(curves[[1L]], curves[[2L]])

# where another term looks values up in it, or calls a function of its name, it
# is asked for
table <- sample.int(n)
outside <- fitTo(y ~ x2 + v[table[1:4]][g] + ifelse(is.na(x1), v, x1), {
  cbind(full, g = d$g)
})
expect_error(predict(outside, cbind(noGaps, g = 1)), "add a column 'v'")
c <- rnorm(n)
outside <- fitTo(y ~ x2 + I(x1 * c(2, 3)[g]) + ifelse(is.na(x1), c, x1), {
  cbind(full, g = d$g)
})
expect_error(predict(outside, cbind(noGaps, g = 1)), "add a column 'c'")
expect_equal(dim(predict(outside, cbind(noGaps, g = 1, c = 1))), c(6L, n))
rm(c)

# an offset says which column of the data its new rows lack
outside <- fitTo(y ~ x1, full, offset = {
  x2 <- x2 * 2
  x2
})
expect_error(predict(outside, gaps["x1"]), "as they have no column 'x2'; give")

# a basis that has its column by a string -------------------------------------

pick <- "x2"
beside <- "v"
for (basis in c(
  "get('x2')",
  "get(pick)",
  "eval(as.name(pick))",
  "eval(str2lang('x2 + 1'))",
  "mget(pick, inherits = TRUE)[[1]]"
)) {
  asColumn <- function(rows) transform(rows, t = eval(str2lang(basis), rows))
  for (place in places) {
    expect_equal(
      onRows(place, fitAs(place, basis), noGaps),
      onRows(place, fitAs(place, "t", asColumn(full)), asColumn(noGaps)),
      info = paste(place, basis)
    )
  }
}
outside <- fitAs("basis", "eval(str2lang(paste0('x', 2)))")
inside <- fitAs("basis", "x2")
expect_equal(predict(outside, noGaps), predict(inside, noGaps))
# and one that has a variable outside the data beside it
outside <- fitAs("basis", "mget(c(pick, beside), inherits = TRUE)[[2]]")
expect_error(predict(outside, gaps), "is missing variable 'v'")
inside <- fitAs("basis", "v", cbind(full, v = v))
expect_equal(predict(outside, withV), predict(inside, withV))

# a function written out in a term calls those of the packages attached -------

for (term in c(
  "sapply(seq_along(x1), function(i) median(x1[max(1, i - 2):i]))",
  "sapply(x1, function(z, w = sd(c(1, 2))) sum(dnorm(z, rate, w)))",
  "sapply(x1, function(z) sapply(z, median))",
  "sapply(x1, function(sd) dnorm(sd) + sd)"
)) {
  asColumn <- function(rows) transform(rows, t = eval(str2lang(term), rows))
  for (place in places) {
    expect_equal(
      onRows(place, fitAs(place, term), noGaps[1:9, ]),
      onRows(place, fitAs(place, "t", asColumn(full)), asColumn(noGaps[1:9, ])),
      info = paste(place, term)
    )
  }
}

# a basis keeps a constant's value from the fit, as a predictor does ----------

# the constants that `fitting` finds beside it, changed once it has fitted
scaledBy <- function(formula, ..., data = full) {
  size <- 2
  levelSizes <- c(1, 3, 2, 5)
  timesTen <- function(x) x * 10
  environment(formula) <- environment()
  fit <- fitTo(formula, data, ...)
  size <- 50
  levelSizes <- c(7, 7, 8, 8)
  timesTen <- function(x) x * 700
  fit
}
curves <- function(fit) {
  pdbart(fit, xind = "x2", levs = list(c(-1, 0, 1)), pl = FALSE)$fd
}
full$g <- d$g
several <- data.frame(x1 = rnorm(9L), x2 = rnorm(9L), g = c(4:1, 1:4, 2L))
outsideData <- rnorm(n)
severalOutside <- cbind(several, outsideData = rnorm(9L))
bases <- list(
  "I(x1 * size)" = quote(I(x1 * 2)),
  "I(x1 * get('size'))" = quote(I(x1 * 2)),
  "levelSizes[g]" = quote(c(1, 3, 2, 5)[g]),
  "timesTen(x1)" = quote(I(x1 * 10)),
  "sapply(x1, timesTen)" = quote(I(x1 * 10)),
  "sapply(x1, 'timesTen')" = quote(I(x1 * 10)),
  # that name no column of the data
  "I(outsideData * size)" = quote(I(outsideData * 2)),
  "I(outsideData * get('size'))" = quote(I(outsideData * 2)),
  "timesTen(outsideData)" = quote(I(outsideData * 10))
)
for (basis in names(bases)) {
  asBasis <- function(term) {
    eval(bquote(y ~ forest(x2) + forest(x2, basis = .(term))))
  }
  outside <- scaledBy(asBasis(str2lang(basis)))
  inside <- fitTo(asBasis(bases[[basis]]), full)
  expected <- predict(inside, severalOutside)
  expect_equal(predict(outside, severalOutside), expected, info = basis)
  expect_equal(curves(outside), curves(inside), info = basis)
  expect_equal(
    predict(reloadOf(outside), severalOutside),
    expected,
    info = basis
  )
  # with the fit's own record and with the sampler's
  outside <- scaledBy(asBasis(str2lang(basis)), keepFits = FALSE)
  expect_equal(predict(outside, severalOutside), expected, info = basis)
  outside$fit <- outside$fit$copy()
  expect_equal(predict(outside, severalOutside), expected, info = basis)
  expect_equal(
    predict(reloadOf(outside), severalOutside),
    expected,
    info = basis
  )
}

# a variable that is gone is not looked for
removed <- local({
  gone <- 2
  fit <- fitTo(y ~ forest(x2) + forest(x2, basis = I(x1 * gone)), full)
  rm(gone)
  fit
})
inside <- fitTo(y ~ forest(x2) + forest(x2, basis = I(x1 * 2)), full)
expect_equal(predict(removed, several), predict(inside, several))
# and a column of its name in the new rows is read, as for a predictor
expect_equal(
  predict(removed, cbind(several, gone = 3)),
  predict(inside, several, bases = list(NULL, several$x1 * 3))
)

# several bases of one variable, and a hazard fit's
outside <- scaledBy(
  y ~ forest(x2) +
    forest(x2, basis = I(x1 * size)) +
    forest(x1, basis = I(x2 / size))
)
inside <- fitTo(
  y ~ forest(x2) +
    forest(x2, basis = I(x1 * 2)) +
    forest(x1, basis = I(x2 / 2)),
  full
)
expect_equal(predict(outside, several), predict(inside, several))
expect_equal(curves(outside), curves(inside))
if (requireNamespace("survival", quietly = TRUE)) {
  periods <- cbind(full, time = rep(1:4, 10L), status = rep(1:0, c(30L, 10L)))
  outside <- scaledBy(
    survival::Surv(time, status) ~ forest(x2) +
      forest(x2, basis = I(x1 * size)),
    family = "hazard",
    data = periods
  )
  inside <- fitTo(
    survival::Surv(time, status) ~ forest(x2) + forest(x2, basis = I(x1 * 2)),
    periods,
    family = "hazard"
  )
  rows <- cbind(several, period = 1L)
  expect_equal(predict(outside, rows), predict(inside, rows))
}

# two fits of one formula have each its own, and a refit reads it anew
perFit <- y ~ forest(x2) + forest(x2, basis = I(x1 * perUnit))
perUnit <- 2
first <- fitTo(perFit, full)
perUnit <- 5
second <- fitTo(perFit, full)
perUnit <- 9
expect_equal(
  predict(first, several),
  predict(first, several, bases = list(NULL, several$x1 * 2))
)
expect_equal(
  predict(second, several),
  predict(second, several, bases = list(NULL, several$x1 * 5))
)

# what a function of the user's finds outside itself is read at the call
perCall <- 2
timesPerCall <- function(x) x * perCall
outside <- fitTo(
  y ~ forest(x2) + forest(x2, basis = timesPerCall(x1)),
  full
)
perCall <- 3
expect_equal(
  predict(outside, several),
  predict(outside, several, bases = list(NULL, several$x1 * 3))
)

# A live sampler's basis stays through its other updates. $setForestBasis reads
# its formula when it is called, and new rows then need that basis given; put
# back, it reads its code's constants as the fit had them.
for (keepFits in c(TRUE, FALSE)) {
  perUnit <- 2
  outside <- fitTo(
    y ~ forest(x2) +
      forest(x2, basis = I(x1 * perUnit)) +
      forest(x1, basis = I(x2 * perUnit)),
    full,
    keepFits = keepFits
  )
  perUnit <- 3
  atSize <- function(second, third) {
    bases <- list(NULL, several$x1 * second, several$x2 * third)
    predict(outside, several, bases = bases)
  }
  outside$fit$setPredictor(full$x2, "x2", forceUpdate = TRUE)
  expect_equal(predict(outside, several), atSize(2, 2))
  outside$fit$setForestBasis(2, ~ I(full$x1 * perUnit))
  expect_equal(
    as.double(model.frame(outside$fit$data)[["(basis.I(x1 * perUnit))"]]),
    full$x1 * 3
  )
  expect_error(predict(outside, several), "was replaced")
  outside$fit$setForestBasis(2, full$x1 * 2)
  expect_equal(predict(outside, several), atSize(2, 2))
}

# calls that have no training values in them ---------------------------------

# the weight each new row was drawn at, beside a fit weighted by a column
drawsAt <- function(term, data, rows) {
  asWeight <- eval(str2lang(term), rows)
  data$own <- eval(str2lang(term), data)
  outside <- eval(bquote(fitTo(y ~ x1, .(data), weights = .(str2lang(term)))))
  inside <- eval(bquote(fitTo(y ~ x1, .(data), weights = own)))
  draw <- function(fit, newdata) {
    set.seed(5L)
    predict(fit, newdata, type = "ppd")
  }
  expect_silent(got <- draw(outside, rows), info = term)
  expect_equal(got, draw(inside, cbind(rows, own = asWeight)), info = term)
}

# a level that has the name of a variable, in the workspace or an attached table
study <- data.frame(
  x1 = d$x1,
  arm = rep(c("treated", "control"), 20L),
  y = d$y
)
atArms <- data.frame(x1 = rnorm(5L), arm = study$arm[c(1L, 2L, 2L, 1L, 1L)])
ipw <- function(a) ifelse(a == "treated", 25, 16)
fromTable <- function(a) {
  sizes <- data.frame(arm = c("control", "treated"), size = 1:2)
  sizes$size[match(a, sizes$arm)]
}
treated <- rep(0:1, 20L)
drawsAt("ipw(arm)", study, atArms)
drawsAt("fromTable(arm)", study, atArms)
rm(treated)
attach(data.frame(treated = rep(0:1, 20L), mean = v), name = "studyTable")
drawsAt("ipw(arm)", study, atArms)
drawsAt("fromTable(arm)", study, atArms)
centerBy <- function(x, how = "mean") abs(x - match.fun(how)(c(-1, 1))) + 1
drawsAt("centerBy(x1)", study, atArms)
# while one that the code reads by its name is the training rows'
byText <- list(
  function(x) abs(ifelse(x > 9, do.call("get", list("treated")), x)) + 1,
  function(x) abs(x) + fitted(lm(as.formula("x ~ treated"))) * 0 + 1
)
for (readsText in byText) {
  outside <- fitTo(y ~ x1, study, weights = readsText(x1))
  expect_warning(
    predict(outside, atArms, type = "ppd"),
    "has values for the training rows alone"
  )
}
detach("studyTable", character.only = TRUE)
# a function that is given by its name is judged by what it reads
someRows <- function(x) ifelse(x > 0, v, 0)
handed <- function(x) do.call("someRows", list(x)) + 5
outside <- fitTo(y ~ x1, study, weights = handed(x1))
expect_warning(
  predict(outside, atArms, type = "ppd"),
  "has values for the training rows alone"
)
outside <- fitTo(y ~ forest(x1) + forest(x1, basis = handed(x1)))
expect_error(predict(outside, atArms), "for each training row")

# a grid that is not of as many values as there are rows
smoothed <- function(x, at = seq(-3, 3, 0.05)) rowMeans(outer(x, at, dnorm))
averaged <- function(x) {
  each <- function(z) {
    u <- seq(0, 1, 0.01)
    mean(u * abs(z)) + 1
  }
  vapply(x, each, 0)
}
drawsAt("smoothed(x1)", study, atArms)
drawsAt("averaged(x1)", study, atArms)
# in a term that depends on the order of the rows too
for (term in c(
  "cumsum(findInterval(x1, seq(-3, 3, 0.1)))",
  "ave(findInterval(x1, seq(-3, 3, 0.1)), g, FUN = cumsum)",
  "rank(findInterval(x1, -30:30 / 10), ties.method = 'first')",
  "as.numeric(!duplicated(findInterval(x1, (0:100) / 10 - 5)))",
  "c(0, diff(approx(seq(-10, 10, 0.1), (0:200)^0.5, x1)$y))"
)) {
  rows <- data.frame(x1 = rnorm(9L), x2 = rnorm(9L), g = d$g[1:9])
  asColumn <- function(rows) cbind(rows, t = eval(str2lang(term), rows))
  for (place in setdiff(places, "weights")) {
    expect_equal(
      onRows(place, fitAs(place, term), rows),
      onRows(place, fitAs(place, "t", asColumn(full)), asColumn(rows)),
      info = paste(place, term)
    )
  }
}
# a factor that the code makes for the training rows
for (place in setdiff(places, "weights")) {
  outside <- fitAs(place, "ifelse(x1 > 0, gl(2, 20) == 1, 0)")
  expect_error(onRows(place, outside, rows), "for each training row")
}

# what a fit keeps ------------------------------------------------------------

termsSize <- function(formula, data) {
  terms <- dbarts:::predictorAttr(dbartsData(formula, data), "terms")
  length(serialize(terms, NULL))
}
wide <- function(rows) {
  data.frame(x1 = seq_len(rows) / rows, y = rep(0:1, length.out = rows))
}
# weights that are the training rows' alone keep no more than their code, though
# a function of the caller's makes them
weighted <- local({
  beside <- numeric(1e5)
  ownWeights <- function(x) rep_len(1:2, 50L)
  dbartsData(y ~ x1, wide(50L), weights = ownWeights(x1) + seq_len(50L))
})
record <- dbarts:::dataWritten(weighted, "weights")
expect_identical(record$needs$held, "weights")
expect_true(length(serialize(record, NULL)) < 5000)
u <- seq_len(5000L) / 5000
inData <- termsSize(y ~ x1 + v, cbind(wide(5000L), v = u))
expect_equal(inData, termsSize(y ~ x1 + v, cbind(wide(50L), v = 1:50 / 50)))
# nor the values of one that is not
expect_true(termsSize(y ~ x1 + u, wide(5000L)) < inData + 1000)
