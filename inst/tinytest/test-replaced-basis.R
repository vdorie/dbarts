# A basis changed with $setForestBasis while the sampler keeps draws ends the
# predictions of those draws at new rows, for good and at every door, and the
# message names the current trees. A change made while none are kept ends nothing.

source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

set.seed(77L)
n <- 40L
d <- data.frame(x1 = rnorm(n), x2 = runif(n, 1, 2))
d$arm <- factor(rep(c("a", "b"), length.out = n))
d$y <- d$x1 * d$x2 + rnorm(n, 0, 0.2)
rows <- data.frame(x1 = rnorm(5L), x2 = runif(5L, 1, 2))
rows$arm <- factor(c("a", "b", "b", "a", "b"))
k <- 1
fitTo <- function(formula, data = d, ...) {
  settings <- list(
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    keepTrees = TRUE,
    seed = 3L
  )
  asked <- modifyList(settings, list(...))
  suppressMessages(do.call(bart, c(list(formula, data), asked)))
}
wasChanged <- paste0(
  "the basis of forest \"I(x2^k)\" was changed with $setForestBasis while the ",
  "sampler kept draws, so its saved draws cannot predict at new rows; for the ",
  "current trees use "
)
curve <- function(fit, ...) {
  grid <- list(c(-1, 1))
  pdbart(fit, xind = "x1", levs = grid, pl = FALSE, ...)$fd
}
stops <- function(call, info, how = "fit$fit$predict(rows, current = TRUE)") {
  expect_error(call, paste0(wasChanged, how), fixed = TRUE, info = info)
}

for (keepFits in c(TRUE, FALSE)) {
  fit <- fitTo(
    y ~ forest(x1 + x2) + forest(x1, basis = I(x2^k)),
    keepFits = keepFits
  )
  own <- predict(fit, rows)
  apart <- predict(fit, rows, type = "forest")
  expect_equal(fit$fit$predict(rows), t(own), check.attributes = FALSE)
  # an update that stops changes nothing
  expect_error(fit$fit$setForestBasis(2L, letters[1:2]), "multiplies numbers")
  expect_equal(predict(fit, rows), own)

  fit$fit$setForestBasis(2L, ~ I(x2^2))
  everyDoor <- function(fit, info) {
    info <- paste(info, "keepFits", keepFits)
    stops(predict(fit, rows), info)
    stops(predict(fit, rows, type = "ppd"), info)
    stops(predict(fit, rows, bases = rows$x2), info)
    stops(predict(fit, at(x1 = 0)), info)
    stops(curve(fit), info)
    stops(curve(fit, newdata = d), info)
    stops(pd2bart(fit, xind = c("x1", "x2"), pl = FALSE), info)
    stops(fit$fit$predict(rows), info, "current = TRUE")
    stops(fit$fit$predict(at(x1 = 0)), info, "current = TRUE")
    expect_equal(length(fit$fit$predict(rows, current = TRUE)), 5L, info = info)
  }
  everyDoor(fit, "changed")
  copied <- fit
  copied$fit <- fit$fit$copy()
  everyDoor(copied, "a copy")
  fit$fit$storeState()
  everyDoor(reloadOf(fit), "a reload")
  # no basis is in the forests apart
  expect_equal(predict(fit, rows, type = "forest"), apart)
  # the values as they were, and draws made with them, end nothing
  fit$fit$setForestBasis(2L, ~ I(x2^k))
  everyDoor(fit, "put back")
  invisible(fit$fit$run(0L, 6L))
  everyDoor(fit, "run again")
  # draws put in another sampler bring no mark
  other <- fitTo(y ~ forest(x1 + x2) + forest(x1, basis = I(x2^k)), seed = 4L)
  fit$fit$storeState()
  expect_true(other$fit$setState(fit$fit$state))
  expect_silent(predict(other, rows))
}

# what a fit stores is of its own draws
fit <- fitTo(y ~ forest(x1 + x2) + forest(x1, basis = I(x2^k)))
stored <- list(
  predict(fit),
  extract(fit),
  extract(fit, type = "forest", contribution = TRUE),
  fitted(fit),
  predict(fit, bases = d$x2^2)
)
fit$fit$setForestBasis(2L, d$x2^2)
expect_identical(
  list(
    predict(fit),
    extract(fit),
    extract(fit, type = "forest", contribution = TRUE),
    fitted(fit),
    predict(fit, bases = d$x2^2)
  ),
  stored
)

# a change made before the first kept draw is the sampler's own
s <- dbarts(
  y ~ forest(x1) + forest(x1, basis = I(x2^k)),
  d,
  n.trees = 5L,
  verbose = FALSE,
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 3L,
    keepTrees = TRUE
  )
)
s$setForestBasis(2L, ~ I(x2^3))
draws <- s$run(4L, 3L)$train
expect_equal(s$predict(d), draws)
expect_equal(s$copy()$predict(d), draws)
s$setForestBasis(2L, ~ I(x2^3))
stops(s$predict(d), "given again", "current = TRUE")
# a sampler that keeps no draws any more has none to stop
s$setControl(dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 3L,
  keepTrees = FALSE
))
expect_equal(s$predict(d), s$predict(d, current = TRUE))

# two forests at once, and a bare value that the doors ask for by name
fit <- fitTo(
  y ~ forest(x1) + forest(x1, basis = arm) + forest(x2, basis = x2)
)
own <- predict(fit, rows)
expect_equal(predict(fit, rows, bases = list(arm = rows$arm)), own)
expect_equal(
  predict(fit, rows, bases = list(arm = rows$arm, x2 = rows$x2)),
  own
)
fit$fit$setForestBasis("x2", d$x1)
expect_error(predict(fit, rows), "^the basis of forest \"x2\" was changed")
fit$fit$setForestBasis("arm", d$arm)
expect_error(
  predict(fit, rows),
  "^the bases of forest \"arm\" and forest \"x2\" were changed"
)

# a hazard fit's curves, at new subjects and at the fit's own, replay the trees
if (requireNamespace("survival", quietly = TRUE)) {
  subjects <- cbind(d, time = rep(1:4, 10L), status = rep(1:0, c(30L, 10L)))
  fit <- fitTo(
    survival::Surv(time, status) ~ forest(x1) + forest(x1, basis = I(x2^k)),
    subjects,
    family = "hazard"
  )
  hazards <- extract(fit)
  # x2 is no predictor: the data keep one value of it for each subject
  copied <- fit$fit$copy()
  copied$setForestBasis(2L, ~ I(x2^3))
  periods <- model.frame(copied$data)
  expect_equal(
    periods[["(basis.I(x2^k))"]],
    subjects$x2[cumsum(periods$period == 1)]^3
  )
  invisible(predict(fit, rows, type = "survival"))
  held <- model.frame(fit$fit$data)[["(basis.I(x2^k))"]]
  fit$fit$setForestBasis(2L, held * 3)
  stops(predict(fit, rows, type = "survival"), "new subjects")
  stops(extract(fit, type = "survival"), "the fit's subjects")
  stops(curve(fit, type = "survival", times = 2), "a curve")
  stops(predict(fit, cbind(rows, period = 1L)), "periods")
  expect_identical(extract(fit), hazards)
}
