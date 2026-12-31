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
  expect_equal(attr(held$frame, "terms"), held$terms, info = info)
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

# a sparse column is given sparse, and written out in a model matrix
sparse <- d
sparse$s <- methods::as(d$z * d$a, "sparseVector")
held <- both(quote(bart(y ~ a + s, sparse)))
expect_true(isS4(held$frame$s))
expect_identical(as.vector(held$frame$s), d$z * d$a)
expect_identical(format(held$formula), "y ~ a + s")
expect_equal(
  held$matrix,
  model.matrix(~ a + s, data.frame(a = d$a, s = d$z * d$a)),
  check.attributes = FALSE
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
expect_error(formula(bare), "formula of a fit with several forests")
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
# --- other data, read as an lm fit reads them ---------------------------------
fit <- fitOf(
  quote(bart(y ~ poly(a, 2) + g + offset(o), d, weights = w)),
  FALSE
)
theirs <- lm(y ~ poly(a, 2) + g + offset(o), d, weights = w)
other <- d[d$a > 0.4 & d$g != "b", ]
expect_equal(model.frame(fit, data = other), model.frame(theirs, data = other))
expect_equal(
  model.matrix(fit, data = other),
  model.matrix(theirs, data = other)
)
expect_equal(
  as.list(model.frame(fit, subset = 1:9)),
  as.list(model.frame(theirs, subset = 1:9))
)
expect_equal(coef(lm(fit, other)), coef(lm(theirs, other)))
expect_equal(model.offset(model.frame(fit, data = other)), other$o)
fit <- fitOf(quote(bart(level ~ a, d)), FALSE)
expect_identical(
  levels(model.frame(fit, data = d[d$level != "high", ])$level),
  c("low", "mid")
)
gap <- other
gap$a[2L] <- NA
fit <- fitOf(quote(bartBT(y ~ a + b, d)), TRUE)
expect_identical(nrow(model.frame(fit, data = gap)), nrow(gap) - 1L)
expect_identical(
  nrow(model.frame(fit, data = gap, na.action = na.pass)),
  nrow(gap)
)
expect_equal(coef(lm(fit, other)), coef(lm(y ~ a + b, other)))

# --- a missing value in other data is answered as the fit's was -----------------
# a missing predictor in r3, a missing factor in r5 and a missing response in r7
holed <- d
holed$a[3L] <- NA
holed$g[5L] <- NA
holed$y[7L] <- NA
holed$positive[7L] <- NA
holed$positive[3L] <- 1
holed$level[7L] <- NA
filled <- function(frame) {
  frame$a[is.na(frame$a)] <- 0
  na.omit(frame)
}
# one that adds a level to a factor
leveled <- function(frame) {
  levels(frame$g) <- c(levels(frame$g), "none")
  frame$g[is.na(frame$g)] <- "none"
  na.omit(frame)
}
dropped <- function(rows) row.names(d)[-rows]
omitting <- dbartsData(y ~ a + g, holed, na.action = na.omit)
for (case in list(
  list(quote(bart(y ~ a + g, holed)), 7L),
  list(quote(bart(y ~ a + g, holed, variance = TRUE)), 7L),
  list(quote(bart(y ~ forest(a) + forest(g), holed)), 7L),
  list(quote(bart(y ~ a + g + offset(o), holed, weights = w)), 7L),
  list(quote(bart(y ~ a + g, holed, factors = "indicators")), 7L),
  list(quote(bart(level ~ a + g, holed)), 7L),
  list(quote(bart(positive ~ a + g, holed, family = "hurdle.lognormal")), 7L),
  list(quote(bart(dbartsData(y ~ a + g, holed))), 7L),
  list(quote(bart(omitting)), c(3L, 5L, 7L)),
  list(quote(bart(y ~ a + g, holed, na.action = na.omit)), c(3L, 5L, 7L)),
  list(quote(bart(y ~ a + g, holed, na.action = "na.exclude")), c(3L, 5L, 7L)),
  list(quote(bart(y ~ a + g, holed, na.action = filled)), c(5L, 7L)),
  list(quote(bart(y ~ a + g, holed, na.action = leveled)), c(3L, 7L)),
  list(quote(bartBT(y ~ a + g, holed)), c(3L, 5L, 7L))
)) {
  info <- deparse1(case[[1L]])
  for (keep in c(TRUE, FALSE)) {
    fit <- fitOf(case[[1L]], keep)
    own <- model.frame(fit)
    again <- model.frame(fit, data = holed)
    expect_identical(row.names(again), dropped(case[[2L]]), info = info)
    expect_equal(model.offset(again), model.offset(own), info = info)
    # an offset() term is the column (offset) of the fit's own frame
    columns <- setdiff(names(own), "(offset)")
    expect_equal(
      lapply(again[columns], as.vector),
      lapply(own[columns], as.vector),
      info = info
    )
    expect_identical(
      lapply(again[columns], levels),
      lapply(own[columns], levels),
      info = info
    )
    expect_identical(
      nrow(model.matrix(fit, data = holed)),
      nrow(own),
      info = info
    )
    # what the call says decides
    expect_identical(
      row.names(model.frame(fit, data = holed, na.action = na.omit)),
      dropped(c(3L, 5L, 7L)),
      info = info
    )
    expect_identical(
      row.names(model.frame(fit, data = holed, na.action = na.pass)),
      row.names(d),
      info = info
    )
  }
}
# an na.action of NULL is none
fit <- fitOf(quote(bart(y ~ a + g, holed[-7L, ], na.action = NULL)), TRUE)
expect_identical(row.names(model.frame(fit, data = holed)), row.names(d))
# the fit's own rows, chosen again
fit <- fitOf(quote(bart(y ~ a + g, holed)), TRUE)
expect_identical(
  row.names(model.frame(fit, subset = 1:10)),
  row.names(d)[setdiff(1:10, 7L)]
)
# row by row with predict() and the survival curves, where a response is there
present <- holed[-7L, ]
expect_identical(
  row.names(model.frame(fit, data = present)),
  colnames(predict(fit, present))
)
expect_identical(
  row.names(model.frame(fit, data = holed, na.action = na.pass)),
  colnames(predict(fit, holed))
)
fit <- fitOf(quote(bart(Surv(time, z) ~ a + g, holed, family = "hazard")), TRUE)
expect_identical(nrow(model.frame(fit, data = holed)), n)
expect_identical(
  row.names(model.frame(fit, data = holed)),
  dimnames(predict(fit, holed, type = "survival"))[[3L]]
)
fit <- fitOf(quote(rbart_vi(y ~ a + g, d, group.by = two)), TRUE)
expect_identical(
  row.names(model.frame(fit, data = holed)),
  dropped(c(3L, 5L, 7L))
)

for (name in c("weights", "offset")) {
  expect_error(
    do.call(model.frame, c(list(fit), structure(list(d$w), names = name))),
    paste0("'", name, "' cannot be given to model.frame() of a fit"),
    fixed = TRUE
  )
}
expect_error(
  model.matrix(fitOf(quote(bart(X, d$y)), TRUE), data = d),
  "'data' can be given to model.matrix() only for a fit made from a formula",
  fixed = TRUE
)
expect_error(
  model.frame(
    fitOf(quote(bart(y ~ a, d, keepCall = FALSE)), TRUE),
    subset = 1:5
  ),
  "did not keep its call"
)

# a fit made from a data object has no formula in its call, so its rows are not
# looked up among the caller's variables: 'data' says where they are
local({
  y <- c(100, 200)
  a <- c(1, 2)
  b <- c(3, 4)
  for (keep in c(TRUE, FALSE)) {
    fit <- fitOf(quote(bart(dbartsData(y ~ a + b, d[1:30, ]))), keep)
    for (given in list(list(subset = 1:2), list(na.action = na.omit))) {
      expect_identical(
        refusal(do.call(model.frame, c(list(fit), given))),
        paste0(
          "to use '",
          names(given),
          "' with model.frame() of this fit, also give 'data': the fit was ",
          "made from a data object"
        )
      )
    }
    expect_identical(nrow(model.frame(fit, data = d, subset = 1:5)), 5L)
  }
})
# a formula handed through a function's argument is gone once it returns, and
# the message does not call the fit one of a data object
local({
  wrapped <- function(fo) fitOf(quote(bart(fo, d)), TRUE)
  fit <- wrapped(y ~ a + b)
  for (given in list(list(subset = 1:4), list(na.action = na.omit))) {
    expect_identical(
      refusal(do.call(model.frame, c(list(fit), given))),
      paste0(
        "to use '",
        names(given),
        "' with model.frame() of this fit, also give 'data': the formula in ",
        "its call cannot be read now"
      )
    )
  }
})
# a formula fit made without 'data' reads them there, as lm does
local({
  y <- d$y
  a <- d$a
  fit <- fitOf(quote(bart(y ~ a)), FALSE)
  expect_equal(
    as.list(model.frame(fit, subset = 1:5)),
    as.list(model.frame(lm(y ~ a), subset = 1:5))
  )
})
# the fit's contrasts and orderings go with other rows, as lm's do
coded <- d
contrasts(coded$g) <- contr.sum(3L)
asText <- d
asText$level <- as.character(d$level)
fit <- fitOf(quote(bart(y ~ g + level + a, coded)), FALSE)
theirs <- lm(y ~ g + level + a, coded)
for (given in list(
  list(data = d),
  list(data = asText),
  list(subset = 1:12)
)) {
  expect_equal(
    do.call(model.matrix, c(list(fit), given)),
    do.call(model.matrix, c(list(theirs), given))
  )
}
own <- list(g = "contr.treatment")
expect_identical(
  colnames(model.matrix(fit, data = coded, contrasts.arg = own))[2:3],
  c("gb", "gc")
)

fit <- fitOf(quote(bart(y ~ a + b, d)), FALSE)
# data changed since the fit are the data shown
before <- d
d <- d[1:20, ]
d$a <- 1:20
expect_equal(model.frame(fit)$a, 1:20)
d <- before

# --- a formula the call names, which may be another by now -------------------
named <- y ~ a
fit <- fitOf(quote(bart(named, d)), TRUE)
expect_identical(formula(fit), named)
timed <- Surv(time, z) ~ a
hazard <- fitOf(quote(bart(timed, d, family = "hazard")), TRUE)
shifted <- positive ~ a + offset(o)
hurdle <- fitOf(quote(bart(shifted, d, family = "hurdle.lognormal")), TRUE)
split <- y ~ forest(a) + forest(b, basis = z)
several <- fitOf(quote(bart(split, d)), TRUE)
expect_identical(formula(several), split)
withSparse <- d
withSparse$s <- methods::as(d$z * d$a, "sparseVector")
mixed <- y ~ a + s
beside <- fitOf(quote(bart(mixed, withSparse)), TRUE)
named <- y ~ b + g
timed <- Surv(time, z) ~ b
shifted <- positive ~ b
mixed <- y ~ a
expect_identical(format(formula(fit)), "y ~ a")
expect_identical(format(formula(hazard)), "Surv(time, z) ~ a")
expect_identical(format(formula(hurdle)), "positive ~ a + offset(o)")
expect_identical(format(formula(beside)), "y ~ a + s")
changed <- update(fit, . ~ . + g)
expect_identical(format(formula(changed)), "y ~ a + g")
expect_identical(names(model.frame(changed)), c("y", "a", "g"))
# the forests' own arguments are in the call alone
lost <- "formula of a fit with several forests"
for (now in list(
  y ~ forest(b) + forest(a, basis = z),
  y ~ forest(a) + forest(b, basis = o),
  y ~ forest(a) + forest(a + b, basis = z),
  y ~ forest(a, n.trees = 50) + forest(b, basis = z),
  y ~ forest(a, base = 0.5) + forest(b, basis = z),
  y ~ a + b
)) {
  split <- now
  expect_error(formula(several), lost)
  expect_error(update(several, . ~ . + g), lost)
}
# one forest() with settings is not rebuilt from the terms either
ofLone <- function(now, keepCall = TRUE) {
  alone <- y ~ forest(a, base = b0, power = 1)
  b0 <- 0.5
  fit <- fitOf(quote(bart(alone, d, keepCall = keepCall)), TRUE)
  alone <- now(alone)
  list(
    formula = refusal(formula(fit)),
    update = refusal(format(formula(update(fit, . ~ .))))
  )
}
expect_identical(
  lapply(ofLone(identity), format),
  list(
    formula = "y ~ forest(a, base = b0, power = 1)",
    update = "y ~ forest(a, base = b0, power = 1)"
  )
)
for (now in list(
  function(f) y ~ a,
  function(f) y ~ forest(a),
  function(f) y ~ forest(a, base = 0.7, power = 1),
  function(f) y ~ forest(b, base = 0.5, power = 1),
  function(f) NULL
)) {
  answered <- ofLone(now)
  info <- deparse1(body(now))
  expect_true(
    grepl("settings in forest()", answered$formula, fixed = TRUE),
    info
  )
  expect_identical(answered$update, answered$formula, info = info)
}
expect_true(
  grepl(
    "settings in forest()",
    ofLone(identity, keepCall = FALSE)$formula,
    fixed = TRUE
  )
)
# the call's n.trees divided among the blocks is read again with them
halves <- y ~ forest(
  a + b,
  blocks = blocks(list("a", "b"), trees.per.group = c(2, 1))
)
expect_identical(formula(fitOf(quote(bart(halves, d)), TRUE)), halves)
# the call holds the formula itself
b0 <- 0.5
fit <- fitOf(quote(bart(y ~ forest(a, base = b0), d)), TRUE)
b0 <- 0.7
expect_identical(format(formula(fit)), "y ~ forest(a, base = b0)")
# a forest() with no settings is as the plain terms
alone <- y ~ forest(a)
fit <- fitOf(quote(bart(alone, d)), TRUE)
expect_identical(formula(fit), alone)
alone <- y ~ b
expect_identical(format(formula(fit)), "y ~ a")
expect_identical(format(formula(update(fit, . ~ . + g))), "y ~ a + g")

# gone, or no formula now
rm(named)
expect_identical(format(formula(fit)), "y ~ a")
named <- X
expect_identical(format(formula(update(fit, . ~ . + b))), "y ~ a + b")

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

# --- a column's class, whatever the engine made of it -------------------------
kinds <- d
kinds$day <- as.Date("2020-01-01") + seq_len(n)
kinds$as.is <- I(d$b)
kinds$text.as.is <- I(d$two)
contrasts(kinds$g) <- contr.sum(3L)
for (factors in c("categorical", "indicators")) {
  expectLikeLm(
    both(bquote(bart(
      y ~ level + g + day + as.is + text.as.is + two + flag,
      kinds,
      factors = .(factors)
    ))),
    lm(y ~ level + g + day + as.is + text.as.is + two + flag, kinds),
    factors
  )
}
given <- kinds[c("level", "g", "day", "as.is", "two", "flag")]
for (call in list(
  quote(bart(given, d$y)),
  quote(bart(given, d$y, factors = "indicators")),
  quote(bartBT(given, d$y))
)) {
  expect_equal(as.list(both(call)$frame)[-1L], as.list(given))
}
# values that are no longer of the class are given as they are
fit <- fitOf(quote(bart(given, d$y)), TRUE)
fit$fit$setPredictor(d$a, "flag", forceUpdate = TRUE)
expect_equal(model.frame(fit)$flag, d$a)
expect_identical(model.frame(fit)$day, given$day)
# a missing value set as NaN is missing in the class of the column as NA is
fit <- fitOf(quote(bart(y ~ flag + g, d, factors = "indicators")), TRUE)
fit$fit$setPredictor(replace(as.double(d$flag), 3L, NaN), "flag")
expect_identical(model.frame(fit)$flag, replace(d$flag, 3L, NA))
levelColumns <- outer(as.integer(d$g), 1:3, `==`) + 0
levelColumns[5L, ] <- NaN
fit$fit$setPredictor(levelColumns, paste0("g.", levels(d$g)))
expect_identical(model.frame(fit)$g, replace(d$g, 5L, NA))
# a row with a missing factor
holes <- d
holes$g[c(2L, 9L)] <- NA
for (call in list(
  quote(bart(y ~ g + a, holes, factors = "indicators")),
  quote(bart(holes[c("g", "a")], d$y, factors = "indicators"))
)) {
  expect_identical(both(call)$frame$g, holes$g)
}
# repeated and empty names are told apart, and every column has a term
twins <- setNames(d[c("a", "b", "g")], c("a", "a", ""))
for (factors in c("categorical", "indicators")) {
  held <- both(bquote(bart(twins, d$y, factors = .(factors))))
  expect_identical(names(held$frame), c("y", "a", "a.1", "V3"))
  expect_identical(format(held$formula), "y ~ a + a.1 + V3")
  expect_identical(
    colnames(held$matrix),
    c("(Intercept)", "a", "a.1", "V3b", "V3c")
  )
}

# --- arguments of the call ------------------------------------------------------
# a hurdle fit's offset is the amounts', however it was given
for (call in list(
  quote(bart(positive ~ a, d, family = "hurdle.lognormal", offset = o)),
  quote(bart(X, d$positive, family = "hurdle.lognormal", offset = d$o)),
  quote(bart(
    positive ~ a,
    d,
    family = "hurdle.lognormal",
    offset = list(zero = w, positive = o)
  ))
)) {
  expect_equal(unname(model.offset(both(call)$frame)), d$o)
}
expect_null(model.offset(
  both(quote(bart(
    positive ~ a,
    d,
    family = "hurdle.lognormal",
    offset = list(zero = w)
  )))$frame
))
held <- both(quote(bartBT(z ~ a + b, d, binaryOffset = d$o)))
expect_equal(unname(model.offset(held$frame)), d$o)
# bartBT() and rbart_vi() code indicators, which drop a constant
for (call in list(
  quote(bartBT(y ~ a + one, d)),
  quote(rbart_vi(y ~ a + one, d, group.by = g))
)) {
  expect_identical(names(both(call)$frame), c("y", "a"))
}
# a forest that states its number of trees
trees <- function(keep) {
  suppressWarnings(bart(
    y ~ forest(a + b, n.trees = 4),
    d,
    n.samples = 5L,
    n.burn = 0L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    keepTrees = keep
  ))
}
expect_equal(answers(trees(FALSE)), answers(trees(TRUE)))
expect_identical(names(model.frame(trees(FALSE))), c("y", "a", "b"))
# contrasts are model.matrix()'s own argument
expect_equal(
  as.vector(model.matrix(
    fitOf(quote(bart(y ~ a + g, d)), FALSE),
    contrasts.arg = list(g = "contr.sum")
  )),
  as.vector(model.matrix(y ~ a + g, d, contrasts.arg = list(g = "contr.sum")))
)

# --- a '.' ------------------------------------------------------------------------
few <- d[c("y", "a", "b")]
held <- both(quote(bart(y ~ forest(.), few)))
expect_identical(format(held$formula), "y ~ forest(.)")
held <- both(quote(bart(y ~ . - 1, few)))
expect_identical(format(held$formula), "y ~ a + b - 1")
expect_identical(colnames(held$matrix), c("a", "b"))
local({
  dotted <- y ~ .
  for (keep in c(TRUE, FALSE)) {
    fit <- fitOf(quote(bart(dotted, few)), keep)
    expect_identical(environment(formula(fit)), environment(dotted))
  }
})

# --- reading the call again says nothing the fit has said ----------------------------
# expect_silent() lets a message pass
saidIn <- function(expr) {
  said <- character()
  withCallingHandlers(expr, message = function(m) {
    said <<- c(said, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  said
}
once <- dbarts:::onceWarnState
key <- dbarts:::frontDoorDefaultsKey
noted <- once[[key]]
fit <- fitOf(quote(bart(X, d$y)), FALSE)
once[[key]] <- NULL
expect_identical(saidIn(model.frame(fit)), character())
# left for the user's own first call to give
expect_null(once[[key]])
once[[key]] <- noted
# the package's own warnings and messages, given at the fit
flat <- d
flat$y[1:20] <- 1
flat$w <- rep(1:0, c(20L, n - 20L))
expect_warning(
  bart(
    y ~ a,
    flat,
    weights = w,
    n.trees = 3L,
    n.samples = 5L,
    n.burn = 0L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  "fewer than two distinct values of the response",
  class = "dbartsWarning"
)
fit <- fitOf(quote(bart(y ~ a, flat, weights = w)), FALSE)
expect_silent(model.frame(fit))
fit <- suppressMessages(
  fitOf(quote(bart(g ~ a, d, family = "ordinal")), FALSE)
)
expect_identical(saidIn(model.frame(fit)), character())

# a sampler 0.9-x saved is refused as everywhere
fit <- fitOf(quote(bart(y ~ a + b, d)), TRUE)
old <- fit$fit$data
attr(old, "counts") <- NULL
fit$fit <- list2env(list(data = old))
expect_error(model.frame(fit), "0.9")

# --- other data in a plain list, whose columns may be matrices ---------------
beside <- data.frame(a = rnorm(30L), b = rnorm(30L), w = 1:30 / 10)
beside$y <- beside$a + rnorm(30L)
beside$s <- rep_len(c(0, 0, 2), 30L)
stored <- beside
stored$s <- methods::as(beside$s, "sparseVector")
for (own in list(beside, stored)) {
  fit <- fitOf(quote(bart(y ~ s + a, own, weights = w)), TRUE)
  plain <- model.frame(fit, data = beside[1:9, ])
  for (name in c("w", "a", "s", "y")) {
    rows <- as.list(beside[1:9, ])
    rows[[name]] <- matrix(rows[[name]], 1L)
    rows <- c(rows[name], rows[names(rows) != name], list(other = 1:2))
    expect_equal(model.frame(fit, data = rows), plain, info = name)
    rows <- beside[1:9, ]
    rows[[name]] <- matrix(rows[[name]], ncol = 1L)
    if (name == "s") {
      expect_equal(
        as.vector(model.frame(fit, data = rows)$s),
        beside$s[1:9]
      )
    }
  }
}

# a response that goes by the other rows is made of the rows given
fit <- bart(
  y - mean(y) ~ a,
  d,
  n.trees = 3L,
  n.samples = 2L,
  n.burn = 0L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
expect_equal(
  as.vector(model.frame(fit, data = d[1:5, ])[[1L]]),
  d$y[1:5] - mean(d$y[1:5])
)

# a response that carries values of the fit's, as scale() does, is worked out
# on other rows with those, as lm's is
for (form in list(
  scale(y) ~ a,
  scale(y, center = FALSE) ~ scale(a),
  scale(y) ~ poly(a, 2)
)) {
  lmFit <- lm(form, d)
  for (keep in c(FALSE, TRUE)) {
    fit <- fitOf(call("bart", form, quote(d)), keep)
    expect_equal(
      as.vector(model.frame(fit, data = d[1:5, ])[[1L]]),
      as.vector(model.frame(lmFit, data = d[1:5, ])[[1L]]),
      info = deparse1(form)
    )
    # and its terms keep them, read by themselves
    expect_equal(
      as.vector(model.frame(terms(fit), d[1:5, ])[[1L]]),
      as.vector(model.frame(lmFit, data = d[1:5, ])[[1L]]),
      info = deparse1(form)
    )
  }
}
# positions given to scale() are the fit's too, where lm's own reading stops
fit <- fitOf(quote(bart(scale(y, 2, 3) ~ a, d)), TRUE)
expect_equal(
  as.vector(model.frame(fit, data = d[1:5, ])[[1L]]),
  (d$y[1:5] - 2) / 3
)

# --- the contrasts of other rows are the fit's -------------------------------
coded <- data.frame(y = rnorm(40L), x = rnorm(40L), l = rep_len(0:1, 40L) > 0)
coded$g <- factor(rep_len(c("u", "v", "w"), 40L))
coded$h <- as.character(coded$g)
coded$o <- factor(coded$g, ordered = TRUE)
contrasts(coded$g) <- "contr.sum"
fit <- fitOf(quote(bart(y ~ x + g + h + o + l, coded)), TRUE)
expect_identical(
  attr(model.matrix(fit, data = coded[1:5, ]), "contrasts"),
  attr(model.matrix(fit), "contrasts")
)
expect_equal(
  model.matrix(fit, data = coded[1:5, ])[,],
  model.matrix(fit)[1:5, ]
)
