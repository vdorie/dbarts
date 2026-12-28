# Once a forest's basis has been replaced by other values, the code of its
# formula no longer says what it is, and each call that combines the forests at
# rows other than the fit's stops, names the forest and asks for 'bases'. The
# fit's own values put back end that, once no draw it keeps was made with other
# ones.

source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

set.seed(77L)
n <- 40L
d <- data.frame(x1 = rnorm(n), x2 = runif(n, 1, 2))
d$y <- d$x1 * d$x2 + rnorm(n, 0, 0.2)
rows <- data.frame(x1 = rnorm(5L), x2 = runif(5L, 1, 2))
perUnit <- 1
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
fitTo <- function(formula, data = d, ...) {
  asked <- modifyList(settings, list(...))
  suppressMessages(do.call(bart, c(list(formula, data), asked)))
}
scaled <- y ~ forest(x1 + x2) + forest(x1, basis = I(x2 * perUnit))
madeWithOther <- "sampler keeps were made with other values of the basis of"
isReplaced <- "basis of forest \"I\\(x2 \\* perUnit\\)\" was replaced"
curve <- function(fit, ...) {
  grid <- list(c(-1, 1))
  pdbart(fit, xind = "x1", levs = grid, pl = FALSE, ...)$fd
}

# what the basis is replaced by, and its values at the new rows
replacements <- list(
  "the formula's code" = list(~ I(d$x2 * perUnit), rows$x2 * 3),
  "other code" = list(~ I(d$x2^2), rows$x2^2),
  numbers = list(d$x2 * 3, rows$x2 * 3)
)
for (keepFits in c(TRUE, FALSE)) {
  for (name in names(replacements)) {
    given <- replacements[[name]][[1L]]
    atRows <- replacements[[name]][[2L]]
    info <- paste("keepFits", keepFits, name)
    perUnit <- 1
    fit <- fitTo(scaled, keepFits = keepFits)
    own <- predict(fit, rows)
    ownCurve <- curve(fit)
    perUnit <- 3

    # before a run the draws are those of the fit's own basis
    fit$fit$setForestBasis(2L, given)
    expect_error(predict(fit, rows), isReplaced, info = info)
    expect_error(predict(fit, rows), "give them through 'bases ='", info = info)
    expect_error(predict(fit, rows, type = "ppd"), isReplaced, info = info)
    expect_error(curve(fit), isReplaced, info = info)
    expect_error(curve(fit), "use predict\\(\\) with 'bases ='", info = info)
    expect_error(curve(fit, newdata = d), isReplaced, info = info)
    expect_error(
      pd2bart(fit, xind = c("x1", "x2"), pl = FALSE),
      isReplaced,
      info = info
    )
    # where the code of the formula and not the new rows' lack is the matter
    expect_error(predict(fit, rows["x1"]), "x2", info = info)
    expect_equal(
      predict(fit, rows, bases = list(NULL, rows$x2)),
      own,
      info = info
    )

    # put back, as after a proposal that was not taken, the fit is as it was
    fit$fit$setForestBasis(2L, d$x2)
    expect_equal(predict(fit, rows), own, info = info)
    expect_equal(curve(fit), ownCurve, info = info)

    # after a run they are those of the new one
    fit$fit$setForestBasis(2L, given)
    run <- fit$fit$run(0L, 6L)
    expect_error(predict(fit, rows), isReplaced, info = info)
    given <- predict(fit, rows, bases = list(NULL, atRows))
    # the forests apart have no basis in them
    apart <- predict(fit, rows, type = "forest")
    expect_equal(dim(apart), c(6L, 5L, 2L), info = info)
    shift <- fit$fit$getLeafPrior(1L)$response.shift
    byHand <- shift +
      run$glue[1L, ] * apart[,, 1L] +
      run$glue[2L, ] * apart[,, 2L] * rep(atRows, each = 6L)
    expect_equal(given, byHand, check.attributes = FALSE, info = info)

    # a copy and a reload keep it
    copied <- fit
    for (shallow in c(TRUE, FALSE)) {
      copied$fit <- fit$fit$copy(shallow = shallow)
      expect_error(predict(copied, rows), isReplaced, info = info)
    }
    fit$fit$storeState()
    reloaded <- reloadOf(fit)
    expect_error(predict(reloaded, rows), isReplaced, info = info)
    expect_equal(
      predict(reloaded, rows, bases = list(NULL, atRows)),
      given,
      info = info
    )
    # and put back in either, the draws are still those of the other values,
    # until as many have been made with the fit's own
    reloaded$fit$setForestBasis(2L, d$x2)
    expect_error(predict(reloaded, rows), madeWithOther, info = info)
    expect_error(curve(reloaded), madeWithOther, info = info)
    expect_equal(
      predict(reloaded, rows, bases = list(NULL, atRows)),
      given,
      info = info
    )
    invisible(reloaded$fit$run(0L, 6L))
    expect_silent(predict(reloaded, rows))
    expect_error(predict(fit, rows), isReplaced, info = info)
  }
}

# the draws made with other values stop a prediction until the last of them has
# gone, in a copy, a reload and a state put on another sampler too
perUnit <- 1
fit <- fitTo(scaled)
fit$fit$setForestBasis(2L, d$x2 * 3)
invisible(fit$fit$run(0L, 2L))
fit$fit$setForestBasis(2L, d$x2)
expect_error(predict(fit, rows), "\\$run\\(0, 6\\), or fit again")
invisible(fit$fit$run(0L, 5L))
expect_error(predict(fit, rows), madeWithOther)
expect_error(predict(fit, rows, type = "ppd"), madeWithOther)
fit$fit$storeState()
copied <- fit
copied$fit <- fit$fit$copy()
given <- fitTo(scaled, seed = 4L)
expect_true(given$fit$setState(fit$fit$state))
for (other in list(copied, reloadOf(fit), given)) {
  expect_error(predict(other, rows), madeWithOther)
  expect_silent(predict(other, rows, bases = list(NULL, rows$x2)))
  invisible(other$fit$run(0L, 1L))
  expect_silent(predict(other, rows))
}
expect_error(predict(fit, rows), madeWithOther)
# a copy and a reload made while the basis is replaced note it of their own runs
for (remake in list(
  function(fit) {
    fit$fit <- fit$fit$copy()
    fit
  },
  function(fit) {
    fit$fit$storeState()
    reloadOf(fit)
  }
)) {
  fit <- fitTo(scaled)
  fit$fit$setForestBasis(2L, d$x2 * 3)
  other <- remake(fit)
  invisible(other$fit$run(0L, 2L))
  other$fit$setForestBasis(2L, d$x2)
  expect_error(predict(other, rows), madeWithOther)
}
# a proposal that is not taken, with no run between, leaves them as they are
fit <- fitTo(scaled)
fit$fit$setForestBasis(2L, d$x2 * 3)
fit$fit$setForestBasis(2L, d$x2)
invisible(fit$fit$run(0L, 2L))
expect_silent(predict(fit, rows))

# a second replacement is not the first one put back, and the training rows'
# draws are the fit's throughout
perUnit <- 1
fit <- fitTo(scaled)
stored <- predict(fit)
fit$fit$setForestBasis(2L, d$x2 * 3)
fit$fit$setForestBasis(2L, d$x2 * 2)
expect_error(predict(fit, rows), isReplaced)
fit$fit$setForestBasis(2L, d$x2 * 3)
expect_error(predict(fit, rows), isReplaced)
expect_equal(predict(fit), stored)
expect_equal(fitted(fit), colMeans(stored), check.attributes = FALSE)
expect_silent(extract(fit, type = "forest"))
# the values that are in force, installed again, replace nothing
fit <- fitTo(scaled)
fit$fit$setForestBasis(2L, ~ I(d$x2 * perUnit))
expect_silent(predict(fit, rows))
# nor does an update that stops
expect_error(fit$fit$setForestBasis(2L, letters[1:2]), "multiplies numbers")
expect_silent(predict(fit, rows))

# levels, put back in another order, and two forests at once
d$arm <- factor(rep(c("a", "b"), length.out = n))
rows$arm <- factor(c("a", "b", "b", "a", "b"))
fit <- fitTo(
  y ~ forest(x1) +
    forest(x1, basis = arm) +
    forest(x2, basis = x2)
)
own <- predict(fit, rows)
swapped <- factor(rep(c("b", "a"), length.out = n))
fit$fit$setForestBasis("arm", swapped)
expect_error(predict(fit, rows), "basis of forest \"arm\" was replaced")
expect_error(predict(fit, rows), "a length-3 list")
fit$fit$setForestBasis("x2", d$x1)
expect_error(
  predict(fit, rows),
  "forest \"arm\" and forest \"x2\" were replaced"
)
# one given does not answer for the other
expect_error(
  predict(fit, rows, bases = list(arm = rows$arm)),
  "forest \"x2\" carries a basis"
)
expect_equal(
  predict(fit, rows, bases = list(arm = rows$arm, x2 = rows$x2)),
  own
)
fit$fit$setForestBasis("arm", factor(d$arm, levels = c("b", "a")))
expect_error(predict(fit, rows), "basis of forest \"x2\" was replaced")
fit$fit$setForestBasis("x2", d$x2)
expect_equal(predict(fit, rows), own)

# a hazard fit's curves, at new subjects and at the fit's own, which replay the
# trees
if (requireNamespace("survival", quietly = TRUE)) {
  subjects <- cbind(d, time = rep(1:4, 10L), status = rep(1:0, c(30L, 10L)))
  for (keepFits in c(TRUE, FALSE)) {
    perUnit <- 1
    fit <- fitTo(
      survival::Surv(time, status) ~ forest(x1) +
        forest(x1, basis = I(x2 * perUnit)),
      subjects,
      family = "hazard",
      keepFits = keepFits
    )
    ownNew <- predict(fit, rows, type = "survival")
    ownTraining <- extract(fit, type = "survival")
    offset <- c(NA, seq_len(39L) / 40)
    ownOffset <- extract(
      fit,
      type = "survival",
      offset = offset,
      na.action = na.omit
    )
    held <- model.frame(fit$fit$data)[["(basis.I(x2 * perUnit))"]]
    fit$fit$setForestBasis(2L, held * 3)
    expect_error(predict(fit, rows, type = "survival"), isReplaced)
    expect_error(extract(fit, type = "survival"), isReplaced)
    expect_error(extract(fit, type = "survival"), "the training subjects")
    # extract() takes no 'bases', so it names the call that does
    expect_error(
      extract(fit, type = "survival"),
      "give them through predict(fit, type = \"survival\", bases = )",
      fixed = TRUE
    )
    expect_error(curve(fit, type = "survival", times = 2), isReplaced)
    expect_error(predict(fit, cbind(rows, period = 1L)), isReplaced)
    expect_equal(
      predict(fit, rows, type = "survival", bases = list(NULL, rows$x2)),
      ownNew
    )
    expect_equal(
      predict(fit, type = "survival", bases = list(NULL, subjects$x2)),
      ownTraining
    )
    expect_equal(
      predict(
        fit,
        type = "survival",
        bases = subjects$x2,
        offset = offset,
        na.action = na.omit
      ),
      ownOffset
    )
    fit$fit$setForestBasis(2L, held)
    expect_equal(predict(fit, rows, type = "survival"), ownNew)
    expect_equal(extract(fit, type = "survival"), ownTraining)
  }
}
