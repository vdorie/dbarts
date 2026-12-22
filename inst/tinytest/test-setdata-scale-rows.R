# setData(updateScale = TRUE) takes the response's scale and the prior's center
# from the rows a creation on the same data takes them from: those of positive
# weight that the mask keeps, or every row where they hold fewer than two
# values. The warning is there exactly where every row was read.

n <- 30L
set.seed(20261223L)
# rows 1 to 5 span 2, rows 1 to 10 span 4 and all of them 8, so that every
# range is a power of two and sigma is rescaled without rounding
sixtyFourths <- function(count, half) round(runif(count, -half, half) * 64) / 64
d <- data.frame(
  x1 = runif(n),
  x2 = runif(n),
  y = c(
    c(-1, 1, sixtyFourths(3L, 1)),
    c(-2, 2, sixtyFourths(3L, 2)),
    c(-4, 4, sixtyFourths(18L, 4))
  ),
  off = sixtyFourths(n, 1),
  count = c(0, 3, rpois(28L, 3))
)
d$shifted <- d$y + d$off
d$flat <- replace(d$y, 1:5, 0.5)

rows <- function(i, value = 1) replace(numeric(n), i, value)
weightSets <- list(
  none = NULL,
  ten = rows(1:10),
  half = rows(1:10, 0.5),
  two = rows(1:10, 2)
)
masks <- list(
  none = NULL,
  five = rows(1:5),
  one = rows(1L),
  zero = rows(integer()),
  # a row of weight 0, so none is in under the weights
  outside = rows(20L)
)
fits <- list(
  gaussian = list(y ~ x1 + x2, weights = c("none", "ten", "half")),
  frequency = list(
    y ~ x1 + x2,
    weights = "two",
    args = list(weights.type = "frequency")
  ),
  offset = list(
    shifted ~ x1 + x2,
    weights = "ten",
    args = list(offset = d$off)
  ),
  flat = list(flat ~ x1 + x2, weights = c("none", "ten")),
  student = list(
    y ~ x1 + x2,
    weights = "ten",
    args = list(family = "student")
  ),
  linear = list(
    y ~ x1 + x2,
    weights = "ten",
    args = list(leaf.prior = dbarts:::dbartsPriors$linear("x2"))
  ),
  nbinom = list(
    count ~ x1 + x2,
    weights = c("none", "ten"),
    args = list(family = "nbinom")
  )
)
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 4L,
  updateState = FALSE
)
said <- function(expr) {
  text <- character()
  withCallingHandlers(expr, warning = function(w) {
    text <<- c(text, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  text
}
# the center and the width of what the response's scale is taken from, by the
# rule and not by the package
expectedRange <- function(response, weights, active, family) {
  isIn <- rep(TRUE, n)
  if (!is.null(weights)) {
    isIn <- isIn & weights > 0
  }
  if (!is.null(active)) {
    isIn <- isIn & active == 1
  }
  fellBack <- !all(isIn) && length(unique(response[isIn])) < 2L
  if (fellBack) {
    isIn[] <- TRUE
  }
  range <- if (family == "nbinom") {
    center <- log(sum(response[isIn]) / sum(isIn))
    c(center, center + 1)
  } else {
    range(response[isIn])
  }
  list(range = range, fellBack = fellBack)
}

for (name in names(fits)) {
  fit <- fits[[name]]
  family <- if (name == "nbinom") "nbinom" else "gaussian"
  args <- c(
    list(fit[[1L]], d, control = control, n.trees = 5L, seed = 3L, sigest = 1),
    fit$args
  )
  response <- d[[all.vars(fit[[1L]])[1L]]]
  if (name == "offset") {
    response <- response - d$off
  }
  for (weightsName in fit$weights) {
    for (maskName in names(masks)) {
      weights <- weightSets[[weightsName]]
      active <- masks[[maskName]]
      info <- paste(name, weightsName, maskName)
      made <- args
      made$weights <- weights
      suppressWarnings(source <- do.call(dbarts, made))
      source$setActiveRows(active)
      data <- source$data
      # a creation takes the numbers from the rows; a record would supply them
      data@response.range <- NULL
      data@standardization <- NULL

      anew <- args
      anew[[1L]] <- data
      anew[[2L]] <- NULL
      anew$offset <- NULL
      suppressWarnings(created <- do.call(dbarts, anew))
      replaced <- do.call(dbarts, args)
      text <- said(replaced$setData(data, updateScale = TRUE))

      expected <- expectedRange(response, weights, active, family)
      range <- dbarts:::dataResponseRange(replaced$data)
      expect_equal(range, expected$range, tolerance = 1e-14, info = info)
      expect_identical(
        range,
        dbarts:::dataResponseRange(created$data),
        info = info
      )
      expect_identical(
        grepl("the response's scale.* taken from all 30", text),
        if (expected$fellBack) TRUE else logical(),
        info = info
      )
      for (part in c("prior.mean", "k.scale", "response.scale")) {
        expect_identical(
          replaced$getLeafPrior()[[part]],
          created$getLeafPrior()[[part]],
          info = paste(info, part)
        )
      }
      expect_identical(
        replaced$data@standardization,
        created$data@standardization,
        info = info
      )
      expect_identical(
        suppressWarnings(replaced$run(2L, 4L)),
        suppressWarnings(created$run(2L, 4L)),
        info = info
      )
    }
  }
}

# a sampler of more rows, and one asked to keep its scale, which reads no row
made <- list(y ~ x1 + x2, d, control = control, n.trees = 5L, seed = 3L)
suppressWarnings(
  source <- do.call(dbarts, c(made, list(weights = weightSets$ten)))
)
source$setActiveRows(masks$one)
data <- source$data
longer <- made
longer[[2L]] <- transform(rbind(d, d), y = 2 * y)
replaced <- do.call(dbarts, longer)
text <- said(replaced$setData(data, updateScale = FALSE))
expect_identical(text, character())
expect_identical(dbarts:::dataResponseRange(replaced$data), c(-8, 8))
text <- said(replaced$setData(data, updateScale = TRUE))
expect_true(grepl("taken from all 30", text))
expect_identical(dbarts:::dataResponseRange(replaced$data), c(-4, 4))
# the mask is in force after it, and a call that reads again keeps the scale
expect_identical(dbarts:::dataActive(replaced$data), masks$one)
text <- said(replaced$setResponse(3 * d$y, updateScale = TRUE))
expect_true(grepl("are kept as they were", text))
expect_identical(dbarts:::dataResponseRange(replaced$data), c(-4, 4))
