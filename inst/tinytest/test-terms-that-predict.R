# What a formula fits, it predicts: a term or a basis whose value in a row
# depends on the other rows stops at the fit.

n <- 60L
set.seed(12L)
d <- data.frame(
  x = runif(n, 0, 10),
  w = exp(rnorm(n)),
  z = rep(0:1, n / 2L),
  likert = rep(1:5, n / 5L),
  sex = rep(c("f", "m", "m"), n / 3L),
  g = rep(letters[1:4], n / 4L),
  day = as.Date("2020-01-01") + seq_len(n)
)
d$gaps <- replace(d$x, c(3L, 20L, 41L), NA)
d$y <- d$x + rnorm(n, 0, 0.1)
d$id <- replace(seq_len(n), 9L, 6L)
d$zeros <- pmax(0, d$x - 4)
d$rare <- replace(numeric(n), 7L, 1)
d$code <- replace(as.character(d$likert), 4L, "n/a")
control <- dbartsControl(n.chains = 1L, n.threads = 1L)
samplerOf <- function(formula, data = d, ...) {
  dbarts(formula, data, n.trees = 3L, control = control, sigest = 1, ...)
}
asTerm <- function(term, place) {
  text <- if (place == "term") {
    paste("y ~ likert +", term)
  } else {
    paste("y ~ forest(likert) + forest(likert, basis =", term, ")")
  }
  as.formula(text, env = parent.frame())
}
stops <- "' can't be used with new rows; add it to 'data' as a column instead"

centered <- function(x) x - mean(x)
for (term in c(
  "I(x - mean(x))",
  "I(x/max(x))",
  "I(x - min(x))",
  "I(x > median(x))",
  "I((x - quantile(x, 0.25))^2)",
  "I(z - mean(z))",
  "I(x * mean(w))",
  "I(x/max(w))",
  "I(likert > median(likert))",
  "rank(x)",
  "cut(x, 4)",
  "cumsum(x)",
  "ave(x, g)",
  "I(x/x[1])",
  "seq_along(x)",
  "as.numeric(factor(sex))",
  "as.numeric(factor(g))",
  "ifelse(is.na(gaps), mean(gaps, na.rm = TRUE), gaps)",
  "I(as.numeric(day - min(day)))",
  "log(scale(x) + 9)",
  "ave(id, id, FUN = length)",
  "as.numeric(table(g)[g])",
  "duplicated(id)",
  "log(zeros + min(zeros[zeros > 0]))",
  "resid(lm(x ~ sex))",
  "jitter(x)",
  "kmeans(x, 3)$cluster"
)) {
  for (place in c("term", "basis")) {
    expect_error(
      samplerOf(asTerm(term, place)),
      paste0("'", term, stops),
      fixed = TRUE,
      info = paste(place, term)
    )
  }
}
expect_error(
  samplerOf(asTerm("centered(x)", "basis")),
  paste0("'centered(x)", stops),
  fixed = TRUE
)

# one that does not gives part of the fit's rows the values that they had
half <- function(x) x / 2
k <- 2
knots <- c(3, 6)
area <- c(a = 3, b = 1, c = 4, d = 1.5)
some <- which(d$x > 4 & d$g != "a")
rowsOf <- function(x) unname(if (is.matrix(x)) x[some, ] else x[some])
expectFollows <- function(term, place) {
  sampler <- samplerOf(asTerm(term, place))
  invisible(sampler$run(2L, 1L))
  fitted <- sampler$predict(d, current = TRUE)
  expect_equal(
    sampler$predict(d[some, ], current = TRUE),
    fitted[some],
    info = paste(place, term)
  )
}
both <- c(
  "log(x + 1)",
  "scale(x)",
  "scale(x, 4, 2)",
  "scale(x, TRUE, FALSE)",
  "I(x * k)",
  "cut(x, c(-1, 4, 11))",
  "factor(sex)",
  "area[g]",
  "is.na(gaps)",
  "as.numeric(day)",
  "sapply(x, function(u) sum(u > knots))"
)
for (term in both) {
  expectFollows(term, "term")
  expectFollows(term, "basis")
}
for (term in c(
  "poly(x, 2)",
  "poly(likert, 3)",
  "factor(g)",
  "relevel(factor(g), ref = 'd')"
)) {
  expectFollows(term, "term")
}
if (requireNamespace("splines", quietly = TRUE)) {
  expectFollows("splines::ns(x, 3)", "term")
  expectFollows("splines::bs(x, knots = knots)", "term")
}
expectFollows("half(x)", "basis")
# and one of a variable outside the data
own <- d$x
sampler <- samplerOf(y ~ g + forest(x, basis = scale(own, 4, 2)))
invisible(sampler$run(2L, 1L))
withOwn <- cbind(d, own = own)
expect_equal(
  sampler$predict(withOwn[some, ], current = TRUE),
  sampler$predict(withOwn, current = TRUE)[some]
)

# as does one that stops by itself on the part of the rows
expect_silent(samplerOf(y ~ x + factor(rare, labels = c("no", "yes"))))

# a term's own warning comes once
warned <- character()
withCallingHandlers(
  samplerOf(y ~ x + as.numeric(code)),
  warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
expect_equal(warned, "NAs introduced by coercion")

# whichever rows the fit keeps, and from wherever it reads them
for (data in list(d, as.list(d), list2env(d))) {
  expect_error(samplerOf(y ~ cut(x, 4), data), stops, fixed = TRUE)
  expect_error(
    samplerOf(y ~ x + rank(w), data, subset = z == 1),
    stops,
    fixed = TRUE
  )
}
withMissing <- replace(d, "y", list(replace(d$y, 1:9, NA)))
expect_error(samplerOf(y ~ rank(x), withMissing), stops, fixed = TRUE)
filled <- function(object) {
  object[["gaps"]][is.na(object[["gaps"]])] <- 5
  object
}
expect_silent(samplerOf(y ~ gaps + log(x + 1), na.action = filled))
expect_error(
  samplerOf(y ~ gaps + rank(x), na.action = filled),
  stops,
  fixed = TRUE
)
local({
  x <- d$x
  y <- d$y
  expect_error(dbartsData(y ~ rank(x)), stops, fixed = TRUE)
  expect_error(
    dbarts(y ~ forest(x) + forest(x, basis = centered(x)), control = control),
    stops,
    fixed = TRUE
  )
})

# every door
few <- list(
  n.trees = 3L,
  n.samples = 2L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
fits <- list(
  gaussian = quote(bart(y ~ cut(x, 4), d)),
  multinomial = quote(bart(factor(g) ~ cut(x, 4), d, family = "multinomial")),
  hurdle = quote(bart(I(z * w) ~ cut(x, 4), d, family = "hurdle.lognormal")),
  grouped = quote(rbart_vi(y ~ cut(x, 4), d, group.by = d$g, n.thin = 1L)),
  data = quote(dbartsData(y ~ cut(x, 4), d))
)
for (name in names(fits)) {
  call <- fits[[name]]
  if (name != "data") {
    call <- as.call(c(as.list(call), few))
  }
  expect_error(
    suppressWarnings(eval(call)),
    paste0("'cut(x, 4)", stops),
    fixed = TRUE,
    info = name
  )
}
if (requireNamespace("survival", quietly = TRUE)) {
  expect_error(
    samplerOf(survival::Surv(ceiling(x / 3), z) ~ cut(w, 4), family = "hazard"),
    stops,
    fixed = TRUE
  )
}

# a sampler's setters
sampler <- samplerOf(y ~ forest(likert) + forest(likert, basis = x))
expect_error(sampler$setForestBasis(2L, ~ centered(x)), stops, fixed = TRUE)
expect_error(
  sampler$setForestBasis(2L, ~ I(x - mean(x))),
  stops,
  fixed = TRUE
)
sampler$setForestBasis(2L, ~ half(x))
expect_error(
  sampler$setData(dbartsData(y ~ likert + rank(x), d)),
  stops,
  fixed = TRUE
)

# the generator is left as the fit alone would have left it
set.seed(3L)
before <- .Random.seed
invisible(dbartsData(y ~ log(x + 1) + scale(w), d))
expect_identical(.Random.seed, before)

# a column of the data is one whatever its kind, a data frame or a list -------

d$nest <- data.frame(low = rnorm(n), high = rnorm(n))
d$codes <- lapply(rpois(n, 2) + 1L, seq_len)
k <- 2
rates <- list(v = rnorm(n))
tab <- data.frame(v = rnorm(n))
fitOf <- function(term, place) {
  call <- quote(bart(
    y ~ likert,
    d,
    n.trees = 3L,
    n.samples = 2L,
    n.burn = 1L,
    n.chains = 1L,
    n.threads = 1L,
    keepTrees = TRUE,
    seed = 1L,
    verbose = FALSE
  ))
  if (place == "term") {
    call[[2L]] <- asTerm(term, place)
  } else {
    call$offset <- str2lang(term)
  }
  eval(call)
}
for (place in c("term", "offset")) {
  for (term in c("I(nest$low * k)", "rowSums(nest)", "I(lengths(codes) * k)")) {
    fit <- fitOf(term, place)
    expect_equal(
      predict(fit, d[5:20, ]),
      predict(fit)[, 5:20],
      check.attributes = FALSE,
      info = paste(place, term)
    )
  }
  for (term in c("tab$v", "with(tab, v)", "I(nest$low * rates$v)")) {
    expect_error(
      predict(fitOf(term, place), d),
      "one value for each training row and none for",
      info = paste(place, term)
    )
  }
}
for (term in c(
  "I(nest$low - mean(nest$low))",
  "I(lengths(codes) - mean(lengths(codes)))"
)) {
  expect_error(fitOf(term, "term"), paste0("'", term, stops), fixed = TRUE)
  expect_error(
    predict(fitOf(term, "offset"), d),
    "one value for each training row and none for"
  )
}

# a data frame beside the columns of a list or an environment is a table
sites <- data.frame(id = rev(seq_len(n)), beds = rnorm(n))
terms <- list(
  y ~ x + sites$beds[match(id, sites$id)],
  y ~ x + I(x / nrow(sites))
)
for (data in list(
  c(as.list(d[c("x", "id", "y")]), list(sites = sites)),
  local({
    x <- d$x
    id <- d$id
    y <- d$y
    environment()
  })
)) {
  for (term in terms) {
    sampler <- samplerOf(term, data)
    fitted <- sampler$run(2L, 1L)$train
    expect_equal(
      sampler$predict(d[5:20, ], current = TRUE),
      fitted[5:20, ],
      check.attributes = FALSE,
      info = deparse(term)
    )
  }
}
