# dbartsSpec(active = ) switches rows out before sigma is first estimated, and
# the sampler made from the list keeps them out.

set.seed(41)
n <- 200L
out <- 1:20
x <- matrix(runif(n * 3L), n, 3L, dimnames = list(NULL, c("x1", "x2", "x3")))
y <- x[, 1L] + rnorm(n, 0, 0.5)
y[out] <- 999
mask <- rep(1, n)
mask[out] <- 0
ctl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 20L,
  n.burn = 0L,
  seed = 3L,
  verbose = FALSE
)
specOf <- function(data, ...) dbartsSpec(data, ctl, ..., n.trees = 10L)
made <- function(spec) {
  new("dbartsSampler", spec$control, spec$model, spec$data)
}
draws <- function(s) s$run(0L, 20L)
kept <- function(s) dbarts:::dataActive(s$data)
said <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, said = messages)
}

# --- the estimate and the draws -------------------------------------------------
switched <- said(specOf(dbartsData(x, y), active = mask))
zeroed <- specOf(dbartsData(x, y, weights = mask))
dropped <- specOf(dbartsData(x[-out, ], y[-out]))
expect_identical(switched$said, character())
expect_identical(switched$value$data@sigma, zeroed$data@sigma)
expect_equal(switched$value$data@sigma, dropped$data@sigma, tolerance = 1e-10)
expect_identical(dbarts:::dataActive(switched$value$data), mask)

built <- said(made(switched$value))
expect_identical(built$said, character())
maskedSampler <- built$value
zeroedSampler <- made(zeroed)
expect_identical(kept(maskedSampler), mask)
# the response's range and a linear leaf's center and scale are the rows in's
expect_identical(
  dbarts:::dataResponseRange(maskedSampler$data),
  range(y[-out])
)
expect_identical(draws(maskedSampler)$sigma, draws(zeroedSampler)$sigma)

a <- made(specOf(dbartsData(x, y), active = mask, leaf.prior = linear("x2")))
b <- made(specOf(dbartsData(x, y, weights = mask), leaf.prior = linear("x2")))
expect_identical(a$data@standardization, b$data@standardization)
expect_identical(draws(a), draws(b))

dose <- runif(n)
dose[out] <- 50
forests <- quote(list(forest(), forest(basis = dose)))
a <- made(specOf(dbartsData(x, y), active = mask, forests = eval(forests)))
b <- made(specOf(dbartsData(x, y, weights = mask), forests = eval(forests)))
expect_identical(a$data@basis.scale, b$data@basis.scale)
expect_identical(draws(a), draws(b))

# a stated estimate stands
stated <- specOf(dbartsData(x, y), active = mask, sigest = 0.7)
expect_identical(stated$data@sigma, 0.7)
expect_identical(made(stated)$data@sigma, 0.7)

# --- the argument and the data's own mask ---------------------------------------
# NULL leaves what the data carry; an argument replaces it, all ones clearing it
held <- maskedSampler$data
expect_identical(dbarts:::dataActive(specOf(held)$data), mask)
expect_identical(dbarts:::dataActive(specOf(held, active = NULL)$data), mask)
other <- rep(1, n)
other[21:60] <- 0
replaced <- specOf(held, active = other)
expect_identical(dbarts:::dataActive(replaced$data), other)
expect_identical(
  replaced$data@sigma,
  specOf(dbartsData(x, y, weights = other))$data@sigma
)
expect_null(dbarts:::dataActive(specOf(held, active = rep(1, n))$data))
expect_null(dbarts:::dataActive(
  specOf(dbartsData(x, y), active = rep(1, n))$data
))
# a logical mask is read as 0/1
expect_identical(
  dbarts:::dataActive(specOf(dbartsData(x, y), active = mask == 1)$data),
  mask
)

# --- what is refused ------------------------------------------------------------
s <- made(zeroed)
for (case in list(
  list(mask[-1L], "'active' must have the same length as 'y'"),
  list(replace(mask, 1L, NA), "'active' cannot be NA"),
  list(replace(mask, 1L, 2), "'active' must be all 0 or 1")
)) {
  expect_error(
    specOf(dbartsData(x, y), active = case[[1L]]),
    case[[2L]],
    fixed = TRUE
  )
  expect_error(s$setActiveRows(case[[1L]]), case[[2L]], fixed = TRUE)
}
# new() no longer takes the mask, and says where it goes
expect_error(
  new(
    "dbartsSampler",
    zeroed$control,
    zeroed$model,
    zeroed$data,
    active = mask
  ),
  "dbartsSpec(active = )",
  fixed = TRUE
)

# --- too few rows in ------------------------------------------------------------
for (rows in list(rep(0, n), replace(rep(0, n), 25L, 1))) {
  few <- said(specOf(dbartsData(x, y), active = rows))
  expect_identical(length(few$said), 1L)
  expect_true(grepl("the starting sigma", few$said))
  expect_identical(said(made(few$value))$said, character())
}

# a linear leaf or a numeric forest reads every row as well, and new() warns
# once more for its numbers
one <- replace(rep(0, n), 25L, 1)
for (arguments in list(
  list(leaf.prior = dbartsPriors$linear("x2")),
  list(
    forests = list(dbartsForests$forest(), dbartsForests$forest(basis = dose))
  )
)) {
  data <- dbartsData(x, y)
  few <- said(do.call(specOf, c(list(data, active = one), arguments)))
  expect_identical(length(few$said), 1L)
  expect_identical(length(said(made(few$value))$said), 1L)
}

# --- families with no residual scale, and aft -----------------------------------
z <- as.numeric(x[, 2L] + rnorm(n) > 0.5)
counts <- rpois(n, 2 + 3 * x[, 1L])
counts[out] <- 999L
categories <- factor(sample(c("a", "b", "c"), n, TRUE))
cases <- list(
  probit = list(z, "probit"),
  logistic = list(z, "logistic"),
  ordinal = list(ordered(cut(y, c(-Inf, 0.3, 0.7, Inf))), "ordinal"),
  nbinom = list(counts, dbartsFamilies$nbinom(shape = 3)),
  multinomial = list(categories, "multinomial")
)
for (label in names(cases)) {
  response <- cases[[label]][[1L]]
  family <- cases[[label]][[2L]]
  a <- made(specOf(dbartsData(x, response), active = mask, family = family))
  b <- made(specOf(dbartsData(x, response, weights = mask), family = family))
  expect_identical(kept(a), mask, info = label)
  # a multinomial's masked row and its row of weight 0 agree to rounding
  check <- if (label == "multinomial") expect_equal else expect_identical
  check(a$run(0L, 5L), b$run(0L, 5L), info = label)
}

# the engine is created under the mask, in every chain, and nothing installs it
# again: what the rows out hold moves no draw of the rows in
installed <- FALSE
namespace <- asNamespace("dbarts")
# every install from R calls this symbol
entry <- "C_dbarts_bartcore_setActiveRows"
symbol <- get(entry, namespace)
unlockBinding(entry, namespace)
delayedAssign(
  entry,
  {
    installed <- TRUE
    symbol
  },
  assign.env = namespace
)
twoChains <- ctl
twoChains@n.chains <- 2L
madeOver <- function(response, dose, ..., family = "gaussian") {
  made(dbartsSpec(
    dbartsData(x, response),
    twoChains,
    active = mask,
    family = family,
    ...,
    n.trees = 5L
  ))
}
swappedCategories <- categories
swappedCategories[out] <- "a"
swappedDose <- replace(dose, out, -7)
twins <- list(
  gaussian = list(
    madeOver(y),
    madeOver(replace(y, out, -50))
  ),
  forests = list(
    madeOver(y, forests = list(forest(), forest(basis = dose))),
    madeOver(
      replace(y, out, -50),
      forests = list(forest(), forest(basis = swappedDose))
    )
  ),
  multinomial = list(
    madeOver(categories, family = "multinomial"),
    madeOver(swappedCategories, family = "multinomial")
  )
)
for (label in names(twins)) {
  fits <- lapply(twins[[label]], function(s) {
    train <- s$run(0L, 5L)$train
    matrix(train, nrow = n)[-out, ]
  })
  expect_identical(fits[[1L]], fits[[2L]], info = label)
}
expect_false(installed)
twins$gaussian[[1L]]$setActiveRows(mask)
expect_true(installed)
assign(entry, symbol, namespace)
lockBinding(entry, namespace)
# a mask written into the data by hand is held to the values a mask takes
byHand <- specOf(dbartsData(x, y), active = mask)
dbarts:::dataActive(byHand$data) <- replace(mask, 1L, 0.5)
expect_error(made(byHand), "active rows must be exactly 0 or 1", fixed = TRUE)
# one of all ones is no mask of the sampler made
dbarts:::dataActive(byHand$data) <- rep(1, n)
expect_null(kept(made(byHand)))

# aft takes no weights: the estimate is that of the rows in
logTime <- x[, 1L] + rnorm(n, 0, 0.5)
logTime[out] <- 999
status <- rbinom(n, 1L, 0.8)
a <- specOf(
  dbartsData(x, logTime),
  active = mask,
  family = "aft",
  survival = status
)
b <- specOf(
  dbartsData(x[-out, ], logTime[-out]),
  family = "aft",
  survival = status[-out]
)
expect_equal(a$data@sigma, b$data@sigma, tolerance = 1e-10)
s <- made(a)
expect_identical(kept(s), mask)
expect_identical(dbarts:::dataResponseRange(s$data), range(logTime[-out]))
