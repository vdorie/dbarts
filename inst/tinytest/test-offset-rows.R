# Whose rows an offset belongs to. A vector that is not a column of the data
# holds one value for each training row, so a route that takes other rows -
# 'test', or predict's 'newdata' - asks for theirs, whatever their number; one
# number, an offset() term or an expression in the data's columns is evaluated
# there. After creation the two offsets of a sampler are separate.

set.seed(41)
n <- 40L
d <- data.frame(a = rnorm(n), b = rnorm(n), o = 5 + rnorm(n))
d$y <- d$a + d$o + rnorm(n, 0, 0.3)
d$z <- as.integer(d$a + rnorm(n) > 0)
d$count <- rpois(n, exp(d$a / 2))
d$level <- factor(
  cut(d$a, c(-Inf, -0.5, 0.5, Inf), labels = c("l", "m", "h")),
  ordered = TRUE
)
d$kind <- factor(rep(c("p", "q", "r"), length.out = n))
d$amount <- ifelse(d$z == 1L, exp(d$a), 0)
d$wins <- rbinom(n, 5L, 0.5)
x <- as.matrix(d[c("a", "b")])
# other people, as many as the training rows and fewer
xs <- list(x[n:1, ], x[6:1, ])
te <- data.frame(a = d$a[n:1], b = d$b[n:1], o = 20 + seq_len(n) / n)
tes <- list(te, te[1:6, ])
v <- d$o - 5

fitWith <- function(...) {
  call <- sys.call()
  call[[1L]] <- quote(dbarts::bart)
  settings <- list(
    n.trees = 4L,
    n.samples = 3L,
    n.burn = 1L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 5L,
    verbose = FALSE,
    keepTrees = TRUE
  )
  call[names(settings)] <- settings
  eval(call, parent.frame())
}
control <- dbarts::dbartsControl(
  n.samples = 3L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)

forTest <- paste0(
  "'offset' was given as 'v', which has one value for each training row and ",
  "none for the rows of 'test'; give 'offset.test' for them, or ",
  "offset.test = offset if they are the training rows"
)
forNewdata <- function(caller = "predict") {
  paste0(
    "the fit's 'offset' was given as 'v', which has one value for each ",
    "training row and none for the rows of 'newdata'; give ",
    caller,
    " an 'offset' for them, or leave 'newdata' out if they are the training ",
    "rows"
  )
}

# ---- test rows, by route

for (i in 1:2) {
  xt <- xs[[i]]
  tt <- tes[[i]]
  refused <- list(
    dbartsData = quote(dbarts::dbartsData(x, d$y, xt, offset = v)),
    dbartsData.formula = quote(
      dbarts::dbartsData(y ~ a + b, d, tt, offset = v)
    ),
    dbartsData.subset = quote(
      dbarts::dbartsData(y ~ a + b, d, tt, subset = 1:20, offset = v)
    ),
    # beside an offset() term, which the test frame can answer for
    dbartsData.term = quote(
      dbarts::dbartsData(y ~ a + offset(o), d, tt, offset = v)
    ),
    dbarts = quote(dbarts::dbarts(x, d$y, xt, offset = v, control = control)),
    dbartsSpec = quote(
      dbarts::dbartsSpec(dbarts::dbartsData(x, d$y, xt, offset = v), control)
    ),
    bart = quote(fitWith(x, d$y, xt, offset = v)),
    bart.formula = quote(fitWith(y ~ a + b, d, tt, offset = v)),
    probit = quote(fitWith(x, d$z, xt, offset = v)),
    logistic = quote(fitWith(x, d$z, xt, offset = v, family = "logistic")),
    binomial = quote(fitWith(
      x,
      cbind(d$wins, 5L - d$wins),
      xt,
      offset = v,
      family = "binomial"
    )),
    ordinal = quote(fitWith(x, d$level, xt, offset = v)),
    nbinom = quote(fitWith(x, d$count, xt, offset = v, family = "nbinom")),
    hurdle = quote(
      fitWith(x, d$amount, xt, offset = v, family = "hurdle.lognormal")
    ),
    rbart_vi = quote(dbarts::rbart_vi(
      y ~ a + b,
      d,
      tt,
      offset = v,
      group.by = rep(1:4, 10L),
      group.by.test = rep(1:4, 10L)[seq_len(nrow(tt))],
      n.trees = 4L,
      n.samples = 3L,
      n.burn = 1L,
      n.thin = 1L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ))
  )
  for (route in names(refused)) {
    expect_error(
      suppressWarnings(eval(refused[[route]])),
      forTest,
      fixed = TRUE,
      info = paste(route, nrow(xt))
    )
  }
  # the zero part of a hurdle fit has an offset of its own
  expect_error(
    fitWith(
      x,
      d$amount,
      xt,
      offset = list(zero = v),
      family = "hurdle.lognormal"
    ),
    paste0(
      "the zero part's 'offset' was given as 'v', which has one value for ",
      "each training row and none for the rows of 'test'; give offset.test = ",
      "list(zero = , positive = ) for them, or offset.test = offset if they ",
      "are the training rows"
    ),
    fixed = TRUE,
    info = nrow(xt)
  )
  # bartBT has no argument for the test rows' offset
  expect_error(
    dbarts::bartBT(x, d$z, xt, binaryOffset = v, verbose = FALSE),
    paste0(
      "'binaryOffset' has no values for the rows of 'x.test', and bartBT has ",
      "no argument for them; use bart(), with 'offset' for the training rows ",
      "and 'offset.test' for the test rows"
    ),
    fixed = TRUE,
    info = nrow(xt)
  )
}
rm(refused, route, xt, tt, i)

# d$v counts as the vector, as does one through a wrapper's dots, one handed
# over by do.call, and one beside a column
testOffset <- function(...) dbarts::dbartsData(...)@offset.test
expect_error(testOffset(y ~ a, d, te, offset = d$o), "as 'd$o'", fixed = TRUE)
expect_error(testOffset(x, d$y, xs[[1L]], offset = v), forTest, fixed = TRUE)
expect_error(
  do.call(dbarts::dbartsData, list(x, d$y, xs[[1L]], offset = v)),
  "'offset' was given as a numeric vector, which has one value for each",
  fixed = TRUE
)
# a vector of the training rows' length is theirs however a column indexes it
for (indexed in list(
  quote(v[seq_along(a)]),
  quote(v[order(a)] + 0 * a),
  quote(list(v)[[1]][seq_along(a)]),
  quote(a - mean(a)),
  quote(jitter(a)),
  quote(vapply(seq_along(a), function(i) a[i] * v[i], 0))
)) {
  expect_error(
    eval(bquote(testOffset(y ~ a, d, te, offset = .(indexed)))),
    paste0(
      "'offset' was given as '",
      deparse1(indexed),
      "', which has one value for each training row"
    ),
    fixed = TRUE
  )
}
for (rows in list(1:40, 1:6, rep(1:40, 2L))) {
  expect_error(
    testOffset(y ~ a, d, te[rows, ], offset = v + a),
    "'offset' was given as 'v + a', which has one value for each training row",
    fixed = TRUE
  )
}

# what belongs to every row, or is read from the test rows, is taken there
table <- c(-1, 0, 1)
d$g <- rep(1:3, length.out = n)
te$g <- rep(3:1, length.out = n)
expect_identical(testOffset(x, d$y, xs[[2L]], offset = 0.5), rep(0.5, 6L))
expect_identical(testOffset(y ~ a, d, te, offset = o), te$o)
expect_identical(testOffset(y ~ a + offset(o), d, te), te$o)
expect_equal(testOffset(y ~ a, d, te, offset = o - mean(v)), te$o - mean(v))
# a vector of another length that a column indexes is a table, read there
expect_identical(testOffset(y ~ a, d, te, offset = table[g]), table[te$g])
expect_identical(
  testOffset(y ~ a, d, te, offset = table[g] + a),
  table[te$g] + te$a
)
expect_equal(
  testOffset(y ~ a, d, te, offset = mean(d$o)),
  rep(mean(d$o), n)
)
# asking draws nothing from the caller's stream
set.seed(3)
before <- .Random.seed
invisible(testOffset(y ~ a, d, te, offset = o * length(v)))
expect_identical(.Random.seed, before)
# a test frame without the offset's column is told so
expect_error(
  testOffset(y ~ a, d, te[c("a", "b")], offset = o),
  paste0(
    "'offset' was given as 'o', which cannot be evaluated on the rows of ",
    "'test' as they have no column 'o'; give 'offset.test' for them"
  ),
  fixed = TRUE
)

# offset.test = offset says the rows are the training rows, and an offset.test
# or a NULL answers for them
expect_identical(
  testOffset(x, d$y, x, offset = v, offset.test = offset),
  v
)
expect_identical(
  testOffset(x, d$y, xs[[2L]], offset = v, offset.test = 1:6 / 6),
  1:6 / 6
)
expect_null(testOffset(x, d$y, x, offset = v, offset.test = NULL))
expect_error(
  testOffset(x, d$y, xs[[2L]], offset = v, offset.test = offset),
  "'offset.test' must have the same number of rows as 'test'",
  fixed = TRUE
)
expect_identical(
  fitWith(x, d$y, x, offset = v, offset.test = offset)$offset.test,
  v
)
expect_equal(
  dbarts::bartBT(
    x,
    d$z,
    xs[[2L]],
    binaryOffset = 0.5,
    ntree = 4L,
    ndpost = 2L,
    nskip = 1L,
    verbose = FALSE
  )$offset.test,
  rep(0.5, 6L)
)

# a hurdle fit's parts
hurdleTest <- function(...) {
  dots <- function(...) {
    fitWith(x, d$amount, x, ..., family = "hurdle.lognormal")
  }
  fit <- dots(...)
  # the positive part predicts the training rows ahead of the test rows
  positive <- fit$positive$fit$data@offset.test
  list(
    zero = fit$zero$offset.test,
    positive = if (length(positive) > n) positive[-seq_len(n)] else positive
  )
}
expect_identical(
  hurdleTest(offset = list(zero = v, positive = 2 * v), offset.test = offset),
  list(zero = v, positive = 2 * v)
)
expect_identical(
  hurdleTest(offset = list(zero = v), offset.test = offset)$zero,
  v
)
expect_null(
  hurdleTest(offset = list(zero = v, positive = v), offset.test = NULL)$zero
)
# a part left out of an offset.test list takes its part's default, and one
# written as NULL has none (the positive part, which also predicts the training
# rows beside their offset, holds 0 at the test rows)
expect_identical(
  hurdleTest(
    offset = list(zero = 0.5, positive = 2),
    offset.test = list(zero = 1:n / n)
  ),
  list(zero = 1:n / n, positive = rep(2, n))
)
expect_identical(
  hurdleTest(offset = 2, offset.test = list(zero = 1:n / n))$positive,
  rep(2, n)
)
expect_identical(
  hurdleTest(
    offset = list(zero = 0.5, positive = 2),
    offset.test = list(positive = 1:n / n)
  ),
  list(zero = rep(0.5, n), positive = 1:n / n)
)
expect_identical(
  hurdleTest(
    offset = list(zero = 0.5, positive = 2),
    offset.test = list(zero = NULL, positive = NULL)
  ),
  list(zero = NULL, positive = rep(0, n))
)
# each part's vector asks in its part's words
# (a list handed through a wrapper's dots arrives as values)
forPart <- function(part) {
  paste0(
    "the ",
    part,
    " part's 'offset' was given as a numeric vector, which has one value for each training row and none for the rows of ",
    "'test'; give offset.test = list(zero = , positive = ) for them, or ",
    "offset.test = offset if they are the training rows"
  )
}
expect_error(
  hurdleTest(
    offset = list(zero = 0.5, positive = v),
    offset.test = list(zero = 1:n / n)
  ),
  forPart("positive"),
  fixed = TRUE
)
expect_error(
  hurdleTest(offset = list(zero = 0.5, positive = v)),
  forPart("positive"),
  fixed = TRUE
)
expect_error(
  hurdleTest(offset = list(zero = v, positive = 0.5)),
  forPart("zero"),
  fixed = TRUE
)
# and a list written in the call names its element
expect_error(
  fitWith(
    x,
    d$amount,
    x,
    offset = list(zero = 0.5, positive = v),
    family = "hurdle.lognormal"
  ),
  "the positive part's 'offset' was given as 'v', which has one value",
  fixed = TRUE
)

# ---- a category offset: 'test' asks, by every route to a multinomial fit

M <- matrix(rnorm(3L * n), n, dimnames = list(NULL, levels(d$kind)))
counts <- t(rmultinom(n, 3L, c(1, 1, 1)))
colnames(counts) <- colnames(M)
matrixForTest <- paste0(
  "'offset' was given as a matrix, which has one row for each training row ",
  "and none for the rows of 'test'; give 'offset.test' for them, or ",
  "offset.test = offset if they are the training rows"
)
categoryTest <- function(fit) fit$fit$data@offset.category.test
for (xt in xs) {
  expect_error(fitWith(x, d$kind, xt, offset = M), matrixForTest, fixed = TRUE)
  expect_error(
    fitWith(x, counts, xt, offset = M, family = "multinomial"),
    matrixForTest,
    fixed = TRUE
  )
  expect_error(
    dbarts::dbartsData(x, counts = counts, test = xt, offset = M),
    matrixForTest,
    fixed = TRUE
  )
  expect_error(
    dbarts::dbarts(
      x,
      d$kind,
      xt,
      offset = M,
      family = "multinomial",
      control = control
    ),
    matrixForTest,
    fixed = TRUE
  )
}
expect_equivalent(
  categoryTest(fitWith(x, d$kind, x, offset = M, offset.test = offset)),
  M
)
expect_equivalent(
  categoryTest(fitWith(
    x,
    counts,
    x,
    offset = M,
    offset.test = offset + 1,
    family = "multinomial"
  )),
  M + 1
)
expect_equivalent(
  dbarts::dbartsData(
    x,
    counts = counts,
    test = x,
    offset = M,
    offset.test = offset
  )@offset.category.test,
  M
)
expect_null(
  categoryTest(fitWith(x, d$kind, x, offset = M, offset.test = NULL))
)
# the training rows as the na.action left them
x.na <- x
x.na[3L, 1L] <- NA
expect_equivalent(
  categoryTest(fitWith(
    x.na,
    d$kind,
    x[-3L, ],
    offset = M,
    offset.test = offset,
    na.action = na.omit
  )),
  M[-3L, ]
)
# with no 'offset' the name finds stats::offset
offset <- stats::offset
expect_error(
  fitWith(x, d$kind, x, offset.test = offset),
  "cannot find test offset 'offset'",
  fixed = TRUE
)

# ---- predict on other rows, by class

predicted <- list(
  bart = fitWith(x, d$y, offset = v),
  ordinal = fitWith(x, d$level, offset = v),
  nbinom = fitWith(x, d$count, offset = v, family = "nbinom")
)
for (class in names(predicted)) {
  fit <- predicted[[class]]
  for (xt in xs) {
    expect_error(
      predict(fit, xt),
      forNewdata(),
      fixed = TRUE,
      info = paste(class, nrow(xt))
    )
  }
  # an offset given for the rows stands in for the fit's, added to no copy of
  # it, so a row predicts the same whoever is beside it
  expect_equal(
    predict(fit, xs[[1L]], offset = 0.5, type = "bart")[, 35:40],
    predict(fit, xs[[2L]], offset = 0.5, type = "bart"),
    info = class
  )
  # the training rows keep their own
  expect_equal(
    unname(predict(fit, type = "bart")),
    unname(predict(fit, x, offset = v, type = "bart")),
    info = class
  )
}
hurdle <- fitWith(x, d$amount, offset = v, family = "hurdle.lognormal")
expect_error(predict(hurdle, xs[[1L]]), forNewdata(), fixed = TRUE)
grouped <- suppressWarnings(dbarts::rbart_vi(
  y ~ a + b,
  d,
  offset = v,
  group.by = rep(1:4, 10L),
  n.trees = 4L,
  n.samples = 3L,
  n.burn = 1L,
  n.thin = 1L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
))
expect_error(
  predict(grouped, te, group.by = rep(1:4, 10L)),
  forNewdata(),
  fixed = TRUE
)
for (type in c("ev", "bart")) {
  expect_equal(
    predict(grouped, te, rep(1:4, 10L), offset = 1, type = type)[, 1:4],
    predict(grouped, te[1:4, ], 1:4, offset = 1, type = type)
  )
}

# ---- partial dependence follows predict on 'newdata', and takes each row's
# own offset on the fit's rows

pd <- function(fit, ...) {
  dbarts::pdbart(fit, xind = 1L, levs = list(c(-1, 1)), pl = FALSE, ...)$fd
}
writeColumn <- paste0(
  "which has one value for each training row and none for the rows of ",
  "'newdata'; fit with a formula and the offset as a column of 'data'"
)
expect_error(pd(predicted$bart, newdata = xs[[1L]]), writeColumn, fixed = TRUE)
expect_error(pd(hurdle, newdata = xs[[1L]]), writeColumn, fixed = TRUE)
atValue <- function(fit, value, offset, rows = seq_len(n)) {
  at <- x[rows, ]
  at[, 1L] <- value
  rowMeans(predict(fit, at, offset = offset))
}
expect_equal(
  pd(predicted$bart)[[1L]],
  cbind(atValue(predicted$bart, -1, v), atValue(predicted$bart, 1, v))
)
weights <- rep(c(1, 0), n / 2L)
kept <- which(weights > 0)
expect_equal(
  pd(predicted$bart, average.weights = weights)[[1L]][, 1L],
  atValue(predicted$bart, -1, v[kept], kept)
)
# a vector beside a column is evaluated with the variable at its value
mixed <- fitWith(y ~ a + b, d, offset = v + a)
at <- transform(d, a = -1)
expect_equal(
  dbarts::pdbart(mixed, xind = "a", levs = list(c(-1, 1)), pl = FALSE)$fd[[
    1L
  ]][, 1L],
  rowMeans(predict(mixed, at, offset = v - 1))
)
expect_equal(
  pd(hurdle)[[1L]][, 1L],
  atValue(hurdle, -1, v)
)

# ---- a survival fit's test rows and its curves

if (requireNamespace("survival", quietly = TRUE)) {
  time <- exp(d$a)
  period <- rep(1:3, length.out = n)
  event <- rep(c(1, 1, 0, 1), n / 4L)
  surv <- survival::Surv(time, rep(1, n))
  discrete <- survival::Surv(period, event)
  d$period <- period
  d$event <- event
  Surv <- survival::Surv
  for (i in 1:2) {
    expect_error(
      fitWith(x, surv, xs[[i]], offset = v),
      forTest,
      fixed = TRUE
    )
    expect_error(
      fitWith(x, discrete, xs[[i]], offset = v, family = "hazard"),
      forTest,
      fixed = TRUE
    )
    expect_error(
      fitWith(
        Surv(period, event) ~ a + b,
        d,
        tes[[i]],
        offset = v,
        family = "hazard"
      ),
      forTest,
      fixed = TRUE
    )
  }
  # each subject's offset at every period
  hazardTest <- function(test, ...) {
    fitWith(x, discrete, test, ..., family = "hazard")$offset.test
  }
  expect_equal(hazardTest(xs[[2L]], offset = 0.5), rep(0.5, 18L))
  expect_equal(hazardTest(x, offset = v, offset.test = offset), rep(v, 3L))
  expect_equal(
    hazardTest(xs[[2L]], offset = v, offset.test = 1:6 / 6),
    rep(1:6 / 6, 3L)
  )
  expect_null(hazardTest(x, offset = v, offset.test = NULL))
  expect_error(
    hazardTest(x, offset.test = offset),
    "cannot find test offset 'offset'",
    fixed = TRUE
  )
  aft <- fitWith(x, surv, offset = v)
  hazard <- fitWith(x, discrete, offset = v, family = "hazard")
  for (fit in list(aft, hazard)) {
    for (xt in xs) {
      expect_error(
        predict(fit, xt, type = "survival", times = 1),
        forNewdata("predict"),
        fixed = TRUE
      )
    }
    expect_error(
      pd(fit, newdata = xs[[1L]], times = 1, type = "survival"),
      writeColumn,
      fixed = TRUE
    )
    # each subject's own offset on the fit's rows
    at <- x
    at[, 1L] <- -1
    expect_equal(
      as.vector(pd(fit, times = 1, type = "survival")[[1L]])[1:3],
      rowMeans(predict(fit, at, type = "survival", times = 1, offset = v)),
      check.attributes = FALSE
    )
  }
  rm(time, period, event, surv, discrete, aft, hazard, hazardTest, fit, i, at)
}

# ---- after creation the two offsets are separate

resetWarning <- function() {
  state <- dbarts:::onceWarnState
  state[["testOffsetKept"]] <- NULL
}
stays <- paste0(
  "$setOffset changes the offset of the training rows only, and the test ",
  "rows keep theirs; in dbarts 0.9-x it changed both. Use $setTestOffset to ",
  "change the test rows' offset. Shown once per session."
)
warningsOf <- function(expr) {
  result <- NULL
  withCallingHandlers(expr, warning = function(w) {
    result <<- c(result, list(w))
    invokeRestart("muffleWarning")
  })
  result
}
make <- function(...) {
  dbarts::dbarts(x, d$y, ..., n.trees = 4L, control = control)
}
setOffset <- function(sampler, offset) {
  warningsOf(sampler$setOffset(offset, updateScale = FALSE))
}

linked <- list(
  number = quote(make(xs[[2L]], offset = 0.5)),
  named = quote(make(x, offset = v, offset.test = offset)),
  column = quote(dbarts::dbarts(
    y ~ a + b,
    d,
    d,
    offset = o,
    n.trees = 4L,
    control = control
  )),
  # a column read on other rows, which 0.9-x linked as well
  other = quote(dbarts::dbarts(
    y ~ a + b,
    d,
    te,
    offset = o,
    n.trees = 4L,
    control = control
  ))
)
for (form in names(linked)) {
  resetWarning()
  sampler <- eval(linked[[form]])
  held <- sampler$data@offset.test
  said <- setOffset(sampler, v + 1)
  expect_equal(length(said), 1L, info = form)
  expect_identical(conditionMessage(said[[1L]]), stays, info = form)
  expect_inherits(said[[1L]], "dbartsTestOffsetKeptWarning", info = form)
  expect_identical(sampler$data@offset.test, held, info = form)
  expect_equal(dbarts:::dataOffset(sampler$data), v + 1, info = form)
  # the engine's test fits keep it too: the recorded fits less the forest's
  set.seed(8)
  draws <- sampler$run(0L, 1L)
  expect_equal(
    as.vector(draws$test),
    as.vector(sampler$predict(sampler$data@x.test, held)),
    info = form
  )
  # once per session, and nothing is left to say of a removed offset
  expect_null(setOffset(sampler, NULL), info = form)
  expect_identical(sampler$data@offset.test, held, info = form)
}

# no warning where nothing 0.9-x would have moved stays behind
quiet <- list(
  own = quote(make(xs[[2L]], offset = v, offset.test = 1:6 / 6)),
  none = quote(make(xs[[2L]])),
  no.test = quote(make(offset = v)),
  null = quote(make(x, offset = v, offset.test = NULL))
)
for (form in names(quiet)) {
  resetWarning()
  sampler <- eval(quiet[[form]])
  held <- sampler$data@offset.test
  expect_null(setOffset(sampler, v + 1), info = form)
  expect_identical(sampler$data@offset.test, held, info = form)
}
resetWarning()
sampler <- make(xs[[2L]], offset = 0.5)
# the offset it has already
expect_null(setOffset(sampler, 0.5))
# a copy carries what its original knows
expect_equal(length(setOffset(sampler$copy(), 1)), 1L)
resetWarning()
# a setter of the test offset makes it the caller's own
sampler$setTestOffset(1:6 / 6)
expect_null(setOffset(sampler, 1))
expect_equal(sampler$data@offset.test, 1:6 / 6)
sampler <- make(xs[[2L]], offset = 0.5)
sampler$setTestPredictorAndOffset(x, v)
expect_null(setOffset(sampler, 1))
expect_identical(sampler$data@offset.test, v)
# new test rows leave the test offset alone, and predict takes its own
sampler <- make(xs[[2L]], offset = 0.5)
sampler$setTestPredictor(x[7:12, ])
expect_identical(sampler$data@offset.test, rep(0.5, 6L))
expect_error(
  sampler$setTestPredictor(x),
  "set the predictors and offset together"
)
sampler <- make(offset = v)
sampler$setTestPredictor(x)
expect_null(sampler$data@offset.test)
expect_warning(sampler$run(0L, 1L), "the test draws leave it out")
expect_equal(
  sampler$predict(x, v),
  sampler$predict(x) + v,
  check.attributes = FALSE
)
resetWarning()

# rbart_vi sets the training offset at every sweep and says nothing of it
expect_equal(
  length(Filter(
    function(w) grepl("setOffset", conditionMessage(w)),
    warningsOf(dbarts::rbart_vi(
      y ~ a + b,
      d,
      d,
      offset = 0.5,
      group.by = rep(1:4, 10L),
      group.by.test = rep(1:4, 10L),
      n.trees = 4L,
      n.samples = 3L,
      n.burn = 1L,
      n.thin = 1L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ))
  )),
  0L
)
resetWarning()

# new test rows with no offset are said to be without one by the next run that
# makes test draws, once a sampler, where the training rows have one
said <- function(expr) {
  seen <- list()
  withCallingHandlers(expr, warning = function(w) {
    seen[[length(seen) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  seen
}
missingSaid <- function(seen) {
  sum(vapply(seen, inherits, NA, "dbartsTestOffsetMissingWarning"))
}
# what the next run says of a missing test offset
saidAtRun <- function(sampler) missingSaid(said(sampler$run(0L, 1L)))
control <- dbartsControl(n.chains = 1L, n.threads = 1L, updateState = FALSE)
build <- function(...) {
  dbarts::dbarts(y ~ a + b, d, ..., n.trees = 3L, control = control)
}
rows <- d[1:6, ]
for (made in list(
  quote(build(offset = v)),
  quote(build(offset = 0.5)),
  quote(build(offset = o)),
  quote(dbarts::dbarts(
    y ~ a + b + offset(o),
    d,
    n.trees = 3L,
    control = control
  ))
)) {
  info <- deparse1(made)
  sampler <- eval(made)
  # the setter is silent
  expect_silent(sampler$setTestPredictor(rows))
  expect_null(sampler$data@offset.test, info = info)
  expect_equal(nrow(sampler$data@x.test), 6L, info = info)
  # burn-in alone makes no test draws
  expect_equal(missingSaid(said(sampler$run(1L, 0L))), 0L, info = info)
  expect_equal(saidAtRun(sampler), 1L, info = info)
  # once a sampler, whatever brings the rows
  sampler$setTestPredictor(rows)
  expect_equal(saidAtRun(sampler), 0L, info = info)
  # a copy is a sampler of its own
  copied <- sampler$copy()
  copied$setTestPredictor(rows)
  expect_equal(saidAtRun(copied), 1L, info = info)
}
# turned into an error, the warning comes before anything is drawn
twin <- function() {
  set.seed(3)
  sampler <- build(offset = v)
  invisible(sampler$run(2L, 1L))
  sampler$setTestPredictor(rows)
  sampler
}
stopped <- twin()
kept <- twin()
seed <- .Random.seed
old <- options(warn = 2)
expect_error(stopped$run(0L, 2L), "the test draws leave it out")
options(old)
expect_identical(.Random.seed, seed)
after <- stopped$run(0L, 2L)
set.seed(3)
invisible(build(offset = v)$run(2L, 1L))
invisible(said(expected <- kept$run(0L, 2L)))
expect_identical(after, expected)

expect_equal(
  conditionMessage(
    said({
      sampler <- build(offset = v)
      sampler$setTestPredictor(rows)
      sampler$run(0L, 1L)
    })[[1L]]
  ),
  paste0(
    "the training rows have an offset and the test rows have none, so the ",
    "test draws leave it out. Give the test rows' offset with ",
    "$setTestOffset() or $setTestPredictorAndOffset(), or NULL if they have ",
    "none. Shown once per sampler."
  )
)
# a copy made before the run says it too, and so does the original
for (shallow in c(FALSE, TRUE)) {
  sampler <- build(offset = v)
  sampler$setTestPredictor(rows)
  copied <- sampler$copy(shallow)
  expect_equal(saidAtRun(copied), 1L, info = shallow)
  expect_equal(saidAtRun(sampler), 1L, info = shallow)
}
# a run that keeps no draws, by its argument or the control's, or that is
# refused says nothing and leaves the warning to a later one
sampler <- build(offset = v)
sampler$setTestPredictor(rows)
none <- sampler$control
none@n.samples <- 0L
sampler$setControl(none)
expect_equal(missingSaid(said(sampler$run(1L))), 0L)
expect_equal(
  missingSaid(said(expect_error(
    sampler$run(0L, -1L),
    "number of samples must be greater than or equal to 0"
  ))),
  0L
)
expect_equal(saidAtRun(sampler), 1L)
# predictors alone through the other setter
sampler <- build(offset = v)
expect_silent(sampler$setTestPredictorAndOffset(rows))
expect_equal(saidAtRun(sampler), 1L)
# the offset given after the rows, as 0.9-x was called: nothing to say
sampler <- build(offset = v)
expect_silent(sampler$setTestPredictor(rows))
sampler$setTestOffset(v[1:6])
expect_equal(saidAtRun(sampler), 0L)
# an offset given to the sampler after its creation or after the rows
for (sampler in list(build(), build(test = rows))) {
  sampler$setOffset(v)
  sampler$setTestPredictor(rows)
  expect_equal(saidAtRun(sampler), 1L)
}
sampler <- build()
sampler$setTestPredictor(rows)
sampler$setOffset(v)
expect_equal(saidAtRun(sampler), 1L)
# a column update brings no new rows
sampler <- build(test = rows)
sampler$setOffset(v)
sampler$setTestPredictor(rows$a, 1L)
expect_equal(saidAtRun(sampler), 0L)
# a zero offset says nothing, and a later one still does
sampler <- build(offset = numeric(n))
sampler$setTestPredictor(rows)
expect_equal(saidAtRun(sampler), 0L)
sampler$setOffset(numeric(n))
sampler$setTestPredictor(rows)
expect_equal(saidAtRun(sampler), 0L)
sampler$setOffset(v)
sampler$setTestPredictor(rows)
expect_equal(saidAtRun(sampler), 1L)

# nothing is said where there is no offset, a test offset, or NULL for it
quiet <- list(
  none = quote(build()),
  zero = quote(build(offset = 0)),
  null = quote(build(offset = v, offset.test = NULL)),
  set.null = quote({
    sampler <- build(offset = v)
    sampler$setTestOffset(NULL)
    sampler
  }),
  both.null = quote({
    sampler <- build(offset = v)
    sampler$setTestPredictorAndOffset(rows, NULL)
    sampler
  }),
  given = quote({
    sampler <- build(offset = v)
    sampler$setTestPredictorAndOffset(rows, v[1:6])
    sampler
  }),
  removed.offset = quote({
    sampler <- build(offset = v)
    sampler$setOffset(NULL)
    sampler
  })
)
for (form in names(quiet)) {
  sampler <- eval(quiet[[form]])
  sampler$setTestPredictor(rows)
  expect_equal(saidAtRun(sampler), 0L, info = form)
}
# removing the rows drops the NULL given for them, by either setter
remove <- list(
  predictors = function(s) s$setTestPredictor(NULL),
  both = function(s) s$setTestPredictorAndOffset(NULL, NULL),
  alone = function(s) s$setTestPredictorAndOffset(NULL)
)
for (form in names(remove)) {
  sampler <- build(offset = v)
  sampler$setTestPredictorAndOffset(rows, NULL)
  remove[[form]](sampler)
  expect_null(dbarts:::dataWritten(sampler$data, "offset.test"), info = form)
  expect_equal(saidAtRun(sampler), 0L, info = form)
  sampler$setTestPredictor(rows)
  expect_equal(saidAtRun(sampler), 1L, info = form)
}
# $predict() with 'offset.test' left out says the same of its rows, once a
# sampler with what run() says, after an answer that is unchanged
control@keepTrees <- TRUE
fitted <- function(...) {
  sampler <- build(...)
  invisible(sampler$run(1L, 2L))
  sampler
}
sampler <- fitted(offset = v)
seen <- said(answer <- sampler$predict(rows))
expect_equal(missingSaid(seen), 1L)
expect_equal(
  conditionMessage(seen[[1L]]),
  paste0(
    "the training rows have an offset and none is given for 'x.test', so the ",
    "predictions leave it out. Give the offset of the rows of 'x.test' as ",
    "'offset.test', or NULL if they have none. Shown once per sampler."
  )
)
expect_silent(again <- sampler$predict(rows))
expect_identical(again, answer)
expect_silent(written <- fitted(offset = v)$predict(rows, offset.test = NULL))
expect_equal(dim(written), dim(answer))
sampler$setTestPredictor(rows)
expect_equal(saidAtRun(sampler), 0L)
sampler <- fitted(offset = v)
sampler$setTestPredictor(rows)
expect_equal(saidAtRun(sampler), 1L)
expect_silent(sampler$predict(rows))
for (form in list(
  quote(fitted()$predict(rows)),
  quote(fitted(offset = numeric(n))$predict(rows)),
  quote(fitted(offset = v)$predict(rows, v[1:6])),
  quote(fitted(offset = v)$predict(rows, NULL))
)) {
  expect_silent(eval(form), info = deparse1(form))
}
# a refused call leaves it to a later one
sampler <- fitted(offset = v)
expect_equal(
  missingSaid(said(expect_error(sampler$predict(rows["a"]), "no column"))),
  0L
)
expect_equal(missingSaid(said(sampler$predict(rows))), 1L)
# the package's own calls for the trees' part say nothing
sampler <- fitted(offset = 0.5)
expect_equal(
  missingSaid(said(dbarts::pdbart(
    sampler,
    xind = "a",
    levs = list(c(0.2, 0.6)),
    pl = FALSE
  ))),
  0L
)
control@keepTrees <- FALSE

# a fit's burn-in takes the test rows out and puts them back, which gives
# nothing as NULL
for (n.burn in c(0L, 2L)) {
  fit <- dbarts::bart(
    y ~ a + b,
    d,
    test = rows,
    n.burn = n.burn,
    n.samples = 2L,
    n.trees = 3L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    keepSampler = TRUE
  )
  expect_null(dbarts:::dataWritten(fit$fit$data, "offset.test"), info = n.burn)
  fit$fit$setOffset(v)
  fit$fit$setTestPredictor(d[1:3, ])
  expect_equal(saidAtRun(fit$fit), 1L, info = n.burn)
  # and keeps a NULL that was given
  fit <- dbarts::bart(
    y ~ a + b,
    d,
    test = rows,
    offset = v,
    offset.test = NULL,
    n.burn = n.burn,
    n.samples = 2L,
    n.trees = 3L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    keepSampler = TRUE
  )
  fit$fit$setTestPredictor(d[1:3, ])
  expect_equal(saidAtRun(fit$fit), 0L, info = n.burn)
}

# a multinomial sampler's offset is its category matrix
categories <- matrix(rnorm(3L * n), n, 3L)
categorical <- function(...) {
  dbarts::dbarts(
    x,
    d$kind,
    offset = categories,
    family = "multinomial",
    n.trees = 3L,
    control = control,
    ...
  )
}
sampler <- categorical()
sampler$setTestPredictor(x)
seen <- said(sampler$run(0L, 1L))
expect_equal(missingSaid(seen), 1L)
expect_true(grepl(
  "$setCategoryTestOffset()",
  conditionMessage(seen[[1L]]),
  fixed = TRUE
))
sampler <- categorical(offset.test = NULL)
sampler$setTestPredictor(x)
expect_equal(saidAtRun(sampler), 0L)
sampler <- categorical()
sampler$setCategoryTestOffset(NULL)
sampler$setTestPredictor(x)
expect_equal(saidAtRun(sampler), 0L)
sampler <- categorical()
sampler$setTestPredictor(x)
sampler$setCategoryTestOffset(categories)
expect_equal(saidAtRun(sampler), 0L)

# pdbart adds the rows' offset to the draws itself, so it says nothing, of its
# own rows or of rows the caller had put in before it
sampler <- build(offset = v)
invisible(sampler$run(0L, 1L))
sampler$setTestPredictor(rows)
expect_equal(
  missingSaid(said(dbarts::pdbart(sampler, xind = "a", pl = FALSE))),
  0L
)
expect_equal(
  missingSaid(said(dbarts::pd2bart(sampler, xind = c("a", "b"), pl = FALSE))),
  0L
)
expect_equal(saidAtRun(sampler), 0L)

# model.frame() of a data object gives one number for every row kept, as the
# data hold it
holes <- d
holes$a[3L] <- NA
half <- 0.5
objects <- list(
  number = dbartsData(y ~ a + b, holes, offset = 0.5),
  variable = dbartsData(y ~ a + b, holes, offset = half),
  subset = dbartsData(y ~ a + b, holes, offset = 0.5, subset = 2:9),
  test = dbartsData(y ~ a + b, holes, holes[1:4, ], offset = 0.5),
  term = dbartsData(y ~ a + b + offset(o), holes, offset = 0.5),
  one.row = dbartsData(y ~ a + b, holes, offset = t(rep(0.5, n)))
)
half <- 9
for (form in names(objects)) {
  frame <- model.frame(objects[[form]])
  kept <- if (form == "subset") 2:9 else seq_len(n)
  expect_identical(row.names(frame), as.character(kept), info = form)
  expect_identical(
    as.vector(frame[["(offset)"]]),
    rep(0.5, length(kept)),
    info = form
  )
}
expect_identical(model.offset(model.frame(objects$term)), d$o + 0.5)
