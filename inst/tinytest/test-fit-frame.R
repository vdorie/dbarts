# terms(), model.frame(), model.matrix() and formula() of a fit answer as they
# do of an lm fit on the same data: the rows and variables the fit used, from
# the sampler it kept or else from its stored call, and the two are the same.

if (
  !requireNamespace("survival", quietly = TRUE) ||
    !requireNamespace("Matrix", quietly = TRUE)
) {
  exit_file("needs survival and Matrix")
}

set.seed(11L)
n <- 60L
d <- data.frame(
  a = runif(n),
  b = runif(n),
  g = factor(rep(letters[1:3], n / 3L)),
  two = rep(c("u", "v"), n / 2L),
  flag = rep(c(TRUE, FALSE, FALSE), n / 3L),
  w = 1 + runif(n),
  o = runif(n),
  z = rbinom(n, 1L, 0.5),
  count = rpois(n, 3),
  time = rep(1:4, n / 4L),
  row.names = paste0("r", seq_len(n)),
  stringsAsFactors = FALSE
)
d$y <- 5 * d$a + rnorm(n)
d$positive <- ifelse(d$z == 1L, exp(d$a), 0)
d$level <- cut(d$a, 3L, labels = c("low", "mid", "high"), ordered_result = TRUE)
X <- as.matrix(d[c("a", "b")])
missing <- d
missing$b[3L] <- NA
missing$y[7L] <- NA

run <- list(
  n.trees = 3L,
  n.samples = 10L,
  n.burn = 0L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
runBT <- list(ntree = 3L, ndpost = 10L, nskip = 0L, verbose = FALSE)
# a fit kept with its sampler, or without, its call as written
fitOf <- function(call, keep) {
  call <- as.call(c(
    as.list(call),
    if (identical(call[[1L]], quote(bartBT))) {
      c(runBT, keeptrees = keep)
    } else {
      c(run, keepTrees = keep, keepSampler = keep)
    }
  ))
  suppressWarnings(eval(call, parent.frame()))
}
answers <- function(fit) {
  list(
    frame = model.frame(fit),
    terms = terms(fit),
    formula = formula(fit),
    matrix = tryCatch(model.matrix(fit), error = conditionMessage)
  )
}
# what the two ways give, compared, and one of them
both <- function(call, info = deparse(call)[1L]) {
  kept <- fitOf(call, TRUE)
  called <- fitOf(call, FALSE)
  expect_false(is.null(dbarts:::pdbart.rowSampler(kept)), info = info)
  expect_null(dbarts:::pdbart.rowSampler(called), info = info)
  held <- answers(kept)
  expect_equal(answers(called), held, info = info)
  expect_identical(nrow(held$frame), as.integer(nobs(kept)), info = info)
  expect_identical(attr(held$frame, "terms"), held$terms, info = info)
  held
}
expectLikeLm <- function(held, fit, info) {
  theirs <- model.frame(fit)
  expect_identical(names(held$frame), names(theirs), info = info)
  expect_identical(
    lapply(held$frame, class),
    lapply(theirs, class),
    info = info
  )
  expect_equal(as.list(held$frame), as.list(theirs), info = info)
  expect_identical(case.names(held$frame), case.names(theirs), info = info)
  expect_equal(
    as.vector(held$matrix),
    as.vector(model.matrix(fit)),
    info = info
  )
  expect_identical(dimnames(held$matrix), dimnames(model.matrix(fit)))
  expect_identical(
    attr(held$terms, "term.labels"),
    attr(terms(fit), "term.labels"),
    info = info
  )
  expect_identical(format(held$formula), format(formula(fit)), info = info)
}

# --- a formula, as lm's -----------------------------------------------------
expectLikeLm(
  both(quote(bart(y ~ log(a) + g + two + flag, d, weights = w))),
  lm(y ~ log(a) + g + two + flag, d, weights = w),
  "bart"
)
expectLikeLm(
  both(quote(bart(y ~ poly(a, 2) + b, d, subset = a > 0.2, offset = o))),
  lm(y ~ poly(a, 2) + b, d, subset = a > 0.2, offset = o),
  "subset and offset"
)
expectLikeLm(
  both(quote(bart(y ~ . - w, d[c("y", "a", "g", "w")]))),
  lm(y ~ a + g, d),
  "."
)
# a design of indicators, which bartBT and rbart_vi always make, shows the
# factor, the text and the logical it was made from
expectLikeLm(
  both(quote(bart(y ~ g + two + flag + a, d, factors = "indicators"))),
  lm(y ~ g + two + flag + a, d),
  "indicators"
)
expectLikeLm(
  both(quote(bartBT(y ~ a + g + two + b, missing, weights = missing$w))),
  lm(y ~ a + g + two + b, missing, weights = w),
  "bartBT"
)
expectLikeLm(
  both(quote(rbart_vi(y ~ a + two + b, d, group.by = g))),
  lm(y ~ a + two + b, d),
  "rbart_vi"
)
# a level no row has is still the factor's
unused <- d
unused$g[unused$g == "b"] <- "a"
held <- both(quote(bart(y ~ g + a, unused, factors = "indicators")))
expect_identical(held$frame$g, unused$g)

# offset() terms are the one column (offset), and the formula keeps them
held <- both(quote(bart(y ~ a + offset(o) + g, d, offset = w)))
expect_identical(names(held$frame), c("y", "a", "g", "(offset)"))
expect_equal(unname(model.offset(held$frame)), d$o + d$w)
expect_identical(colnames(held$matrix), c("(Intercept)", "a", "gb", "gc"))
expect_identical(format(held$formula), "y ~ a + offset(o) + g")
held <- both(quote(bart(y ~ . + offset(o), d[c("y", "a", "b", "o")])))
expect_identical(format(held$formula), "y ~ a + b + o + offset(o)")

# rows with a missing predictor stay in, those with a missing response do not
held <- both(quote(bart(y ~ a + b, missing)))
expect_identical(rownames(held$frame), rownames(d)[-7L])
expect_identical(names(attr(held$frame, "na.action")), "r7")
expect_true(is.na(held$frame["r3", "b"]))
filled <- function(frame) {
  frame$b[is.na(frame$b)] <- 0
  na.omit(frame)
}
held <- both(quote(bart(y ~ a + b, missing, na.action = filled)))
expect_identical(held$frame["r3", "b"], 0)
expect_identical(nrow(held$frame), n - 1L)

# --- the matrix interface ---------------------------------------------------
for (call in list(
  quote(bart(X, d$y)),
  quote(bartBT(X, d$y)),
  quote(rbart_vi(X, d$y, group.by = d$g))
)) {
  held <- both(call)
  expect_identical(names(held$frame), c("y", "x"))
  expect_identical(held$frame$x, X)
  expect_equal(unname(model.response(held$frame)), d$y)
  expect_identical(format(held$formula), "y ~ x")
  expect_identical(colnames(held$matrix), c("(Intercept)", "xa", "xb"))
}
held <- both(quote(bart(d[c("a", "g")], d$y, weights = d$w, subset = 1:20)))
expect_identical(names(held$frame), c("y", "a", "g", "(weights)"))
expect_identical(rownames(held$frame), rownames(d)[1:20])
expect_identical(format(held$formula), "y ~ a + g")

# --- the other families -----------------------------------------------------
held <- both(quote(bart(g ~ a + b, d, family = "multinomial")))
expect_equal(unname(model.response(held$frame)), d$g)
held <- both(quote(bart(X, d$g, family = "multinomial")))
expect_equal(unname(model.response(held$frame)), d$g)
held <- both(quote(bart(cbind(z, count, time) ~ a, d, family = "multinomial")))
expect_equal(
  unname(model.response(held$frame)),
  unname(as.matrix(d[c("z", "count", "time")]))
)
held <- both(quote(bart(level ~ a + b, d)))
expect_equal(unname(model.response(held$frame)), d$level)
held <- both(quote(bart(count ~ a + b, d, family = "nbinom")))
expect_equal(unname(model.response(held$frame)), d$count)
held <- both(quote(bart(factor(z) ~ a + b, d)))
expect_equal(unname(model.response(held$frame)), factor(d$z))
held <- both(quote(bart(cbind(count, time) ~ a, d, family = binomial())))
expect_identical(dim(model.response(held$frame)), c(n, 2L))
for (call in list(
  quote(bart(positive ~ a + g, d, family = "hurdle.lognormal")),
  quote(bart(X, d$positive, family = "hurdle.lognormal"))
)) {
  expect_equal(unname(model.response(both(call)$frame)), d$positive)
}
Surv <- survival::Surv
held <- both(quote(bart(Surv(time, z) ~ a + b, d, family = "aft")))
expect_identical(
  unname(unclass(model.response(held$frame))[, 1:2]),
  unname(unclass(with(d, Surv(time, z)))[, 1:2])
)
# a hazard fit's rows are its subjects' periods, which nobs() counts; its
# formula is the one it was given
held <- both(quote(bart(
  Surv(time, z) ~ .,
  d[c("time", "z", "a", "g")],
  family = "hazard"
)))
expect_identical(names(held$frame), c("z", "a", "g", "period"))
expect_identical(nrow(held$frame), sum(d$time))
expect_identical(format(held$formula), "Surv(time, z) ~ a + g")

# several forests: every variable, and the formula with its forest() terms
held <- both(quote(bart(y ~ forest(a + b) + forest(a + g, basis = z), d)))
expect_identical(names(held$frame), c("y", "a", "b", "g", "(basis.z)"))
expect_identical(
  format(held$formula),
  "y ~ forest(a + b) + forest(a + g, basis = z)"
)

# a sparse column is given sparse, and has no place in a model matrix
sparse <- d
sparse$s <- methods::as(d$z * d$a, "sparseVector")
held <- both(quote(bart(y ~ a + s, sparse)))
expect_true(isS4(held$frame$s))
expect_identical(as.vector(held$frame$s), d$z * d$a)
expect_identical(format(held$formula), "y ~ a + s")
expect_identical(
  held$matrix,
  paste0(
    "model.matrix() cannot read the sparse column 's'; model.frame() gives it ",
    "as it is"
  )
)
expect_identical(
  names(
    both(quote(bart(Matrix::Matrix(X * (X > 0.5), sparse = TRUE), d$y)))$frame
  ),
  c("y", "x")
)
# indicators the engine holds sparse are the factor all the same
wide <- data.frame(y = rnorm(400L), f = factor(rep(1:40, 10L)))
held <- both(quote(bart(y ~ f, wide, factors = "indicators")))
expect_identical(held$frame$f, wide$f)

# --- what cannot be answered ------------------------------------------------
refusal <- function(expr) tryCatch(expr, error = conditionMessage)
local({
  own <- d
  fit <- fitOf(quote(bart(y ~ a + b, own)), FALSE)
  # read where it is called from, as update() reads it
  expect_identical(dim(model.matrix(fit)), c(n, 3L))
  gone <<- fit
})
expect_identical(
  refusal(model.frame(gone)),
  paste0(
    "the data of this fit cannot be read again from its call: object 'own' ",
    "not found"
  )
)
expect_identical(refusal(terms(gone)), refusal(model.frame(gone)))
expect_identical(format(formula(gone)), "y ~ a + b")
bare <- fitOf(quote(bart(y ~ a + b, d, keepCall = FALSE)), FALSE)
for (generic in list(model.frame, terms, formula, model.matrix)) {
  expect_identical(
    refusal(generic(bare)),
    paste0(
      "this fit kept neither its call nor its sampler, so its data cannot be ",
      "read; fit with keepCall = TRUE or keepSampler = TRUE"
    )
  )
}
bare <- fitOf(quote(bart(y ~ a + b, d, keepCall = FALSE)), TRUE)
expect_identical(format(formula(bare)), "y ~ a + b")
bare <- fitOf(
  quote(bart(y ~ forest(a) + forest(b, basis = z), d, keepCall = FALSE)),
  TRUE
)
expect_identical(names(model.frame(bare)), c("y", "a", "b", "(basis.z)"))
expect_error(formula(bare), "formula of a fit of several forests")
# rows drawn at random are not drawn again, and the stream stays where it was
drawn <- fitOf(quote(bart(y ~ a + b, d, subset = runif(n) > 0.3)), FALSE)
stream <- .Random.seed
expect_error(model.frame(drawn), "draws random numbers for its data")
expect_identical(.Random.seed, stream)
seeded <- function() {
  set.seed(4L)
  d$a <- rnorm(n)
  d
}
fit <- fitOf(quote(bart(y ~ a + b, seeded())), FALSE)
expect_identical(model.frame(fit)$a, seeded()$a)
# other rows are not the fit's
fit <- fitOf(quote(bart(y ~ a + b, d)), FALSE)
expect_identical(
  refusal(model.frame(fit, data = d[1:5, ])),
  paste0(
    "'data' cannot be given to model.frame() of a fit, which answers for the ",
    "rows the fit used"
  )
)
expect_error(model.matrix(fit, data = d), "'data' cannot be given to")
# data changed since the fit are the data shown
before <- d
d <- d[1:20, ]
d$a <- 1:20
expect_equal(model.frame(fit)$a, 1:20)
d <- before

# --- update() reads the same formula ----------------------------------------
fit <- fitOf(quote(bartBT(y ~ a + b, d)), FALSE)
fewer <- update(fit, . ~ . - b)
expect_identical(format(formula(fewer)), "y ~ a")
expect_identical(names(model.frame(fewer)), c("y", "a"))
fit <- fitOf(quote(bart(y ~ ., d[c("y", "a", "b")])), FALSE)
expect_identical(format(formula(update(fit, . ~ . - b))), "y ~ a")
expect_error(
  update(fitOf(quote(bart(X, d$y)), FALSE), . ~ . - a),
  "not made from a formula"
)

# --- names a user's column shares with the frame's own -----------------------
taken <- data.frame(
  y = runif(n),
  `(active)` = runif(n),
  `(basis.z)` = runif(n),
  a = runif(n),
  check.names = FALSE
)
fit <- fitOf(quote(bart(taken, d$y)), TRUE)
frame <- model.frame(fit)
expect_identical(names(frame), c("y.1", names(taken)))
expect_identical(as.list(frame)[-1L], as.list(taken))
# lm fits every predictor, y among them
expect_silent(other <- lm(frame))
expect_identical(other$rank, 5L)
sampler <- fit$fit
sampler$setActiveRows(rep(1:0, n / 2L))
for (s in list(sampler, sampler$copy())) {
  frame <- model.frame(s$data)
  expect_identical(names(frame), c("y.1", names(taken), "(active).1"))
  expect_equal(frame[["(active).1"]], rep(c(1, 0), n / 2L))
  expect_identical(frame[["(active)"]], taken[["(active)"]])
}
# a response of the offset's name keeps it, and the offset is beside it
renamed <- d
names(renamed)[names(renamed) == "y"] <- "(offset)"
sampler <- dbarts::dbarts(
  `(offset)` ~ a + b,
  renamed,
  control = dbartsControl(n.chains = 1L, n.threads = 1L, verbose = FALSE)
)
sampler$setOffset(rep(9, n))
frame <- model.frame(sampler$data)
expect_equal(frame[["(offset)"]], d$y)
expect_identical(frame[["(offset).1"]], rep(9, n))
expect_equal(unname(model.response(frame)), d$y)

# --- the terms of a frame name its own columns ------------------------------
# a constant the indicators drop is not in the terms
d$one <- 3
frame <- model.frame(
  dbarts::dbarts(
    y ~ a + one + g,
    d,
    factors = "indicators",
    control = dbartsControl(n.chains = 1L, n.threads = 1L, verbose = FALSE)
  )$data
)
expect_identical(attr(terms(frame), "term.labels"), c("a", "g"))
expect_identical(dim(model.matrix(terms(frame), frame)), c(n, 5L))
held <- both(quote(bart(y ~ a + one + g, d, factors = "indicators")))
expect_identical(attr(held$terms, "term.labels"), c("a", "g"))
# a data object of the x/y interface gives its frame terms, as a sampler does
for (object in list(dbartsData(X, d$y), dbartsData(d[c("a", "b")], d$y))) {
  frame <- model.frame(object)
  expect_identical(format(formula(frame)), "y ~ a + b")
  expect_equal(unname(model.response(frame)), d$y)
}
expect_identical(names(model.frame(dbartsData(taken, d$y)))[1L], "y.1")
