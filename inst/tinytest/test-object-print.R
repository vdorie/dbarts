# print() of a data, control or model object gives a short summary; str() lists
# the slots. Every expected line is written out here.

forest <- dbartsForests$forest
varianceForest <- dbartsForests$varianceForest
interactions <- dbartsForests$interactions

oldOptions <- options(width = 80L)

set.seed(20261229)
n <- 50L
d <- data.frame(
  y = rnorm(n),
  u = runif(n),
  v = runif(n),
  z = rep(0:1, n %/% 2L),
  g = factor(rep_len(c("a", "b", "c"), n))
)
control <- dbartsControl(n.chains = 1L, n.threads = 1L)

printed <- function(x) capture.output(print(x))
last <- "  model.frame() gives the data, str() every slot"
dataLines <- function(header, response, held, ...) {
  c(header, response, held, ..., last)
}
none <- "  no weights, offset or test set"
uvg <- "dbarts data: 50 observations, 3 predictors (u, v, g)"

## data: a formula, keeping its frame and not, and a sampler's
expect_identical(
  printed(dbartsData(y ~ u + v + g, d)),
  dataLines(uvg, "  response: y", none)
)
expect_identical(
  printed(dbartsData(y ~ u + v + g, d, keep.data = FALSE)),
  dataLines(uvg, "  response: numeric", none)
)
sampler <- dbarts(y ~ u + v + g, d, control = control)
expect_identical(
  printed(sampler$data),
  dataLines(uvg, "  response: y", none)
)
# autoprint is print()
expect_identical(capture.output(show(sampler$data)), printed(sampler$data))

## weights, an offset and a test set; factors as indicators
expect_identical(
  printed(dbartsData(
    y ~ u + v + g,
    d,
    test = d[1:5, ],
    weights = rep(1, n),
    offset = u,
    factors = "indicators"
  )),
  dataLines(
    "dbarts data: 50 observations, 5 predictors (u, v, g.a, g.b, g.c)",
    "  response: y",
    "  with weights, an offset and a test set of 5 rows"
  )
)

## matrices, with and without column names; one predictor and many
m <- as.matrix(d[c("u", "v")])
expect_identical(
  printed(dbartsData(m, d$y)),
  dataLines(
    "dbarts data: 50 observations, 2 predictors (u, v)",
    "  response: numeric",
    none
  )
)
expect_identical(
  printed(dbartsData(unname(m), d$y, offset = rep(1, n))),
  dataLines(
    "dbarts data: 50 observations, 2 predictors",
    "  response: numeric",
    "  with an offset"
  )
)
expect_identical(
  printed(dbartsData(m[, 1L, drop = FALSE], d$y))[1L],
  "dbarts data: 50 observations, 1 predictor (u)"
)
many <- matrix(runif(n * 200L), n, dimnames = list(NULL, paste0("x", 1:200)))
manyData <- dbartsData(many, d$y)
expect_identical(
  printed(manyData)[1L],
  "dbarts data: 50 observations, 200 predictors (x1, x2, x3, x4, x5, x6, x7, ...)"
)
options(width = 60L)
expect_identical(
  printed(manyData)[1L],
  "dbarts data: 50 observations, 200 predictors (x1, x2, ...)"
)
options(width = 80L)
unnamed <- dbarts(unname(m), d$y, control = control)
expect_identical(
  printed(unnamed$data),
  dataLines(
    "dbarts data: 50 observations, 2 predictors",
    "  response: y",
    none
  )
)

## rows left out, for a missing response or by setActiveRows()
missingY <- d
missingY$y[1:3] <- NA
expect_identical(
  printed(dbartsData(y ~ u, missingY)),
  dataLines(
    "dbarts data: 47 observations, 1 predictor (u)",
    "  response: y",
    none,
    "  3 rows left out for missing values"
  )
)
sampler$setActiveRows(rep(c(TRUE, FALSE), c(45L, 5L)))
expect_identical(
  printed(sampler$data),
  dataLines(uvg, "  response: y", none, "  5 rows switched off (setActiveRows)")
)

## responses that are not plain numbers
uvData <- "dbarts data: 50 observations, 2 predictors (u, v)"
counts <- matrix(rep(1:3, each = n), n, dimnames = list(NULL, c("a", "b", "c")))
expect_identical(
  printed(dbartsData(m, counts = counts)),
  dataLines(
    uvData,
    "  response: counts in 3 columns (a, b, c), 300 trials in all",
    none
  )
)
trials <- data.frame(s = rep(1:2, n %/% 2L), f = 2L, u = d$u)
binomial <- dbarts(
  cbind(s, f) ~ u,
  trials,
  control = control,
  family = "binomial"
)
expect_identical(
  printed(binomial$data)[2L],
  "  response: cbind(s, f), counts in 2 columns (s, f), 175 trials in all"
)
multinomial <- dbarts(m, d$g, control = control, family = "multinomial")
expect_identical(
  printed(multinomial$data),
  dataLines(uvData, "  response: y, a factor with levels a, b, c", none)
)
ordinal <- dbarts(
  d[c("u", "v")],
  factor(rep_len(1:3, n), ordered = TRUE),
  control = control,
  family = "ordinal"
)
expect_identical(
  printed(ordinal$data)[2L],
  "  response: y, an ordered factor with levels 1, 2, 3"
)
d$positive <- d$y > 0
d$answer <- ifelse(d$positive, "yes", "no")
expect_identical(
  printed(dbartsData(positive ~ u, d))[2L],
  "  response: positive, logical"
)
expect_identical(
  printed(dbartsData(answer ~ u, d))[2L],
  "  response: answer, text with values no, yes"
)

## a factor and a sparse column
sparse <- d[c("y", "u")]
sparse$s <- sparseFactor(factor(rep_len(c("a", "b"), n)))
sparseLines <- dataLines(
  "dbarts data: 50 observations, 2 predictors (u, s)",
  "  response: y",
  none
)
expect_identical(printed(dbartsData(y ~ u + s, sparse)), sparseLines)
expect_identical(
  printed(dbarts(y ~ u + s, sparse, control = control)$data),
  sparseLines
)

## survival: how many rows are censored
if (requireNamespace("survival", quietly = TRUE)) {
  Surv <- survival::Surv
  times <- data.frame(
    time = rexp(n),
    status = rep_len(c(0, 1, 1, 1, 1), n),
    u = d$u
  )
  uOnly <- "dbarts data: 50 observations, 1 predictor (u)"
  named <- "  response: Surv(time, status), 10 of 50 censored"
  expect_identical(
    printed(dbartsData(Surv(time, status) ~ u, times)),
    dataLines(uOnly, named, none)
  )
  expect_identical(
    printed(dbartsData(Surv(time, status) ~ u, times, keep.data = FALSE))[2L],
    "  response: survival times, 10 of 50 censored"
  )
  aft <- dbarts(
    Surv(time, status) ~ u,
    times,
    control = control,
    family = "aft"
  )
  expect_identical(printed(aft$data), dataLines(uOnly, named, none))
  rm(Surv)
}

## several forests
forests <- dbarts(
  y ~ forest(u + v, n.trees = 20L) + forest(v, basis = z, sd = 1),
  d,
  control = control
)
expect_identical(
  printed(forests$data),
  dataLines(uvData, "  response: y", none, "  2 forests, 1 with a basis (z)")
)

## control
expect_identical(
  printed(dbartsControl(n.chains = 2L, n.threads = 1L)),
  c(
    "dbarts control",
    "  n.chains: 2, n.trees: 75, n.threads: 1",
    "  n.burn: 200, n.thin: 1",
    "  str() gives every slot"
  )
)
kept <- dbarts(
  y ~ u,
  d,
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.thin = 2L,
    seed = 99L,
    keepTrees = TRUE
  )
)
expect_identical(
  printed(kept$control),
  c(
    "dbarts control",
    "  n.chains: 1, n.trees: 75, n.threads: 1",
    "  n.burn: 200, kept draws (per chain): 800, n.thin: 2",
    "  seed: 99",
    "  not at default: keepTrees = TRUE",
    "  str() gives every slot"
  )
)
changed <- dbartsControl(
  n.threads = 1L,
  treeShift = "never",
  keepTrees = TRUE,
  printEvery = 7L,
  storage = "single"
)
expect_identical(
  printed(changed)[4L],
  paste0(
    "  not at default: treeShift = \"never\", keepTrees = TRUE, ",
    "storage = \"single\", ..."
  )
)
expect_identical(
  printed(forests$control)[2L],
  "  n.chains: 1, n.threads: 1"
)

## model
modelLines <- function(
  family = "gaussian",
  split = "  split.probs: every predictor alike",
  leaf = "normal(k = 2)",
  sigma = "  sigma = chisq(3, 0.9)",
  more = NULL
) {
  c(
    paste0("dbarts model: family = ", family),
    "  tree prior: power = 2, base = 0.95",
    split,
    paste0("  leaf.prior = ", leaf),
    sigma,
    more,
    "  str() gives every slot"
  )
}
noSigma <- "  sigma: none, this family has no residual variance"
build <- function(...) dbarts(y ~ u + v, d, control = control, ...)$model

expect_identical(printed(build()), modelLines())
expect_identical(
  printed(binomial$model),
  modelLines("logistic", leaf = "normal(k = chi(1.5, 2))", sigma = noSigma)
)
expect_identical(
  printed(ordinal$model),
  modelLines("ordinal", sigma = noSigma)
)
expect_identical(
  printed(multinomial$model),
  modelLines("multinomial", sigma = noSigma)
)
expect_identical(
  printed(build(family = dbartsFamilies$student()))[1L],
  "dbarts model: family = student, df drawn"
)
expect_identical(
  printed(build(
    leaf.prior = linear("v"),
    split.probs = c(u = 2, v = 1)
  )),
  modelLines(
    split = "  split.probs = c(u = 0.6667, v = 0.3333)",
    leaf = "linear(columns = 2, k = 2)"
  )
)
expect_identical(
  printed(build(split.probs = dart(), leaf.prior = normal(sd = 0.3))),
  modelLines(split = "  split.probs = dart()", leaf = "normal(sd = 0.3)")
)
inverseChi <- dbarts(
  y ~ u + v,
  d,
  control = control,
  leaf.prior = normal(sd = invchi(3, 1))
)
expect_identical(
  printed(inverseChi$model),
  modelLines(leaf = "normal(sd = invchi(3, 1))")
)
inverseChi$setLeafPrior(normal(k = 3))
expect_identical(printed(inverseChi$model), modelLines(leaf = "normal(k = 3)"))

expect_identical(
  printed(forests$model),
  modelLines(
    more = c(
      "  forests:",
      "    1 forest1: n.trees = 20, base = 0.95, power = 2",
      paste0(
        "    2 z: basis = z, sd = 1, n.trees = 50, base = 0.25, power = 3, ",
        "vars: 1 column"
      )
    )
  )
)
expect_identical(
  printed(build(variance = varianceForest())),
  modelLines(
    more = c(
      "  variance = varianceForest(n.trees = 40, base = 0.95, power = 2)"
    )
  )
)
expect_identical(
  printed(build(
    monotone = c(u = 1),
    interactions = interactions(max.order = 1L)
  )),
  modelLines(
    more = "  constraints: monotone, interactions"
  )
)

options(oldOptions)
