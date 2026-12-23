# A column may have any name: the fit reads it as it reads a plain one, so the
# draws under an odd name are the draws under "v".

library(dbarts)

set.seed(1)
n <- 60L
d <- data.frame(v = runif(n, 1, 2), w = runif(n), y = rnorm(n))
d$y <- d$y + d$v

odd <- c(space = "the x", tick = "a`b", slash = "a\\b", newline = "a\nb")
renamed <- function(name, data = d) {
  names(data)[names(data) == "v"] <- name
  data
}
two <- function(name) call("+", as.name(name), quote(w))
asFormula <- function(response, rhs) {
  as.formula(call("~", response, rhs), env = globalenv())
}

fit <- function(formula, data, ...) {
  bart(
    formula,
    data,
    ...,
    n.trees = 5L,
    n.samples = 4L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE,
    seed = 2L
  )
}
draws <- function(model, newdata) {
  unname(list(model$yhat.train, predict(model, newdata)))
}

# ---- a formula naming the column ----
formulaDraws <- function(name) {
  data <- renamed(name)
  draws(fit(asFormula(quote(y), two(name)), data), data)
}
dotDraws <- function(name) {
  data <- renamed(name)
  draws(fit(y ~ ., data), data)
}
monotoneDraws <- function(name) {
  data <- renamed(name)
  model <- fit(
    asFormula(quote(y), two(name)),
    data,
    monotone = stats::setNames(1, name)
  )
  draws(model, data)
}
forestDraws <- function(name) {
  data <- renamed(name)
  formula <- asFormula(
    quote(y),
    call("+", quote(w), call("forest", as.name(name), basis = quote(w)))
  )
  draws(fit(formula, data), data)
}
multinomialDraws <- function(name) {
  data <- renamed(name)
  data$y <- gl(3L, 1L, n)
  draws(fit(asFormula(quote(y), two(name)), data), data)
}
sparseDraws <- function(name) {
  data <- renamed(name)
  data$s <- Matrix::sparseVector(x = c(1, 2), i = c(3L, 9L), length = n)
  draws(fit(y ~ ., data), data)
}
# a data frame given as 'x' has no terms: its columns are read by name
frameDraws <- function(name) {
  x <- renamed(name)[c(name, "w")]
  draws(fit(x, d$y), x)
}
for (read in list(
  formulaDraws,
  dotDraws,
  monotoneDraws,
  forestDraws,
  multinomialDraws,
  sparseDraws,
  frameDraws
)) {
  plain <- read("v")
  for (name in odd) {
    expect_identical(read(name), plain, info = encodeString(name))
  }
}

# names that read as code are names on a data frame given as 'x'
for (name in c("(v)", "a:b", "a - b", "1")) {
  expect_identical(frameDraws(name), frameDraws("v"), info = name)
}

# ---- pdbart finds the column, by its name or as written ----
for (name in odd) {
  data <- renamed(name)
  model <- fit(asFormula(quote(y), two(name)), data)
  byName <- pdbart(model, xind = name)
  written <- eval(call("pdbart", quote(model), xind = as.name(name)))
  expect_identical(written$fd, byName$fd, info = encodeString(name))
  expect_identical(length(byName$fd), 1L)
}

# ---- the response's name, on a fit keeping no data ----
for (name in c("the y", "a`b", "a - b")) {
  data <- d
  names(data)[3L] <- name
  formula <- asFormula(as.name(name), quote(v + w))
  records <- lapply(c(TRUE, FALSE), function(keep) {
    frame <- model.frame(dbartsData(
      formula,
      data,
      keep.data = keep,
      factors = "categorical"
    ))
    list(names(frame), attr(frame, "terms"))
  })
  expect_identical(records[[2L]][[1L]], c(name, "v", "w"), info = name)
  # the record names the response as lm's does, not as code it might read as
  reference <- terms(lm(formula, data))
  expect_identical(
    attr(records[[2L]][[2L]], "variables"),
    attr(reference, "variables"),
    info = name
  )
  expect_identical(
    rownames(attr(records[[2L]][[2L]], "factors")),
    rownames(attr(reference, "factors")),
    info = name
  )
}

# ---- a hazard fit's response is its events column ----
data <- d
data$t <- rep_len(1:3, n)
data[["the s"]] <- rep_len(c(1, 0), n)
formula <- asFormula(call("Surv", quote(t), as.name("the s")), quote(v + w))
formula[[2L]][[1L]] <- quote(survival::Surv)
sampler <- dbarts(
  formula,
  data,
  family = "hazard",
  control = dbartsControl(n.chains = 1L, n.threads = 1L),
  n.trees = 5L,
  verbose = FALSE
)
frame <- model.frame(sampler$data)
expect_identical(names(frame)[1L], "the s")
expect_identical(
  attr(attr(frame, "terms"), "variables")[[2L]],
  as.name("the s")
)
