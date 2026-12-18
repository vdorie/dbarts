# A linear or gp leaf covariate's center and scale over the whole double
# range: a column multiplied by a power of two is standardized to the same
# values bit for bit, its constants multiplied by that power exactly, and a
# column of denormals takes its sd on the denormal grid rather than the
# placeholder. Values that do not gather to a finite value on every row, an
# infinite one or one whose distance from the center overflows under the
# scale, are refused wherever values or constants are installed, the sampler
# refusing them drawing on as a twin that never saw the call; a
# re-derivation they would break keeps the numbers in force.

set.seed(20261203L, sample.kind = "Rejection")
n <- 200L
x1 <- runif(n)
z <- runif(n)
y <- x1 + z + rnorm(n, 0, 0.3)

controlWith <- function(...) {
  settings <- list(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 5L,
    n.burn = 5L,
    updateState = FALSE,
    seed = 11L
  )
  do.call(dbarts::dbartsControl, utils::modifyList(settings, list(...)))
}
fit <- function(z, leaf.prior = dbartsPriors$linear("z"), ...) {
  dbarts::dbarts(
    cbind(x1 = x1, z = z),
    y,
    leaf.prior = leaf.prior,
    control = controlWith(),
    n.trees = 10L,
    ...
  )
}
make <- function(z, leaf.prior = dbartsPriors$linear("z")) {
  fit(z, leaf.prior, sigest = 0.3)
}
recordOf <- function(s) lapply(s$data@standardization[[1L]], unname)

# a column times 2^600 and times 2^-600 draws bit for bit what the column
# draws, under a linear and a gp leaf, its center and scale the column's
# times the same power and a gp leaf's lengthscale the column's
for (leaf.prior in list(dbartsPriors$linear("z"), dbartsPriors$gp("z"))) {
  base <- make(z, leaf.prior)
  draws <- base$run()
  for (power in c(600L, -600L)) {
    scaled <- make(z * 2^power, leaf.prior)
    expect_identical(scaled$run(), draws)
    expected <- recordOf(base)
    expected$center <- expected$center * 2^power
    expected$scale <- expected$scale * 2^power
    expect_identical(recordOf(scaled), expected)
  }
}

# a column at 2^-1070 holds denormals, multiples of 2^-1074: its scale is its
# sd on the denormal grid, the sd of the column times 2^1074 (taken in two
# steps, 2^1074 being past the largest double) rounded and brought back, not
# the placeholder
denormal <- z * 2^-1070
s <- make(denormal)
expect_identical(
  recordOf(s)$scale,
  round(sd(denormal * 2^537 * 2^537)) * 2^-537 * 2^-537
)
expect_true(recordOf(s)$scale > 0)

# --- an infinite value ---

# the message a call is refused with, NA where it is not; the note that rows
# of weight 0 stay in the fit, which a fit with one gives, is not the subject
refusal <- function(expr) {
  tryCatch(
    withCallingHandlers(
      {
        expr
        NA_character_
      },
      warning = function(w) {
        if (grepl("weights' of 0", conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    ),
    error = conditionMessage
  )
}
# the refusal of an infinite value, as each door words it
infiniteText <- function(row, gp = FALSE, prefix = "") {
  paste0(
    prefix,
    'the leaf covariate "z" holds an infinite value (row ',
    row,
    "), which a ",
    if (gp) "gp" else "linear",
    " leaf cannot center and scale; drop it from ",
    if (gp) "gp()" else "linear()",
    ", or replace its infinite values"
  )
}
overflowText <- function(row, prefix = "") {
  paste0(
    prefix,
    'the leaf covariate "z" holds a value (row ',
    row,
    ") whose distance from its center, divided by its scale, overflows a ",
    "double; drop it from linear(), or rescale it"
  )
}
zInf <- z
zInf[n] <- Inf

# at creation, under a linear leaf, a gp leaf and a gp leaf stating its
# lengthscale, the text the same with 'sigest' and without, so the starting
# sigma's regression never asks for 'sigest' in its place
for (case in list(
  list(dbartsPriors$linear("z"), FALSE),
  list(dbartsPriors$gp("z"), TRUE),
  list(dbartsPriors$gp("z", lengthscale = 1), TRUE)
)) {
  expect_identical(
    refusal(fit(zInf, case[[1L]], sigest = 0.3)),
    infiniteText(n, case[[2L]])
  )
  expect_identical(refusal(fit(zInf, case[[1L]])), infiniteText(n, case[[2L]]))
}
# on a row of weight 0, which a mask, a weight or a fold can bring back in
expect_identical(
  refusal(fit(zInf, weights = c(rep(1, n - 1L), 0))),
  infiniteText(n)
)
# in the second of two leaf covariates, without 'sigest', so the starting
# sigma's regression never meets it
expect_identical(
  refusal(fit(zInf, dbartsPriors$linear(c("x1", "z")))),
  infiniteText(n)
)
# -Inf, the first such row named
zBoth <- zInf
zBoth[3L] <- -Inf
expect_identical(refusal(fit(zBoth)), infiniteText(3L))
# the engine's text where a fit reaches it through a data object directly,
# its standardization derived
base <- make(z)
infiniteData <- dbarts:::engineData(base$data)
infiniteData@x[n, "z"] <- Inf
infiniteData@standardization <- NULL
expect_identical(
  refusal(dbarts:::dbartsSampler$new(base$control, base$model, infiniteData)),
  infiniteText(n)
)
# xbart, with no 'sigest' and with a 'sigest' function
xbartOf <- function(...) {
  xbart(
    cbind(x1 = x1, z = zInf),
    y,
    leaf.prior = dbartsPriors$linear("z"),
    n.samples = 5L,
    n.burn = c(5L, 5L),
    n.reps = 1L,
    n.trees = 5L,
    n.threads = 1L,
    seed = 1L,
    ...
  )
}
expect_identical(refusal(xbartOf()), infiniteText(n))
expect_identical(
  refusal(xbartOf(sigest = function(x, y, weights, offset) 0.3)),
  infiniteText(n)
)
# NA is a missing value
zMissing <- z
zMissing[n] <- NA_real_
expect_true(all(is.finite(make(zMissing)$run()$train)))

# at every door of a sampler: refused before anything moves, the sampler
# drawing on as its twin that never saw the call does
expectRefused <- function(call, text) {
  s <- make(z)
  twin <- make(z)
  s$run()
  twin$run()
  expect_identical(refusal(call(s)), text)
  expect_identical(s$run(), twin$run())
}
infiniteX <- cbind(x1 = x1, z = zInf)
for (update in c(TRUE, FALSE)) {
  expectRefused(
    function(s) {
      s$setData(dbartsData(infiniteX, y), updateStandardization = update)
    },
    infiniteText(n, prefix = "$setData: ")
  )
  expectRefused(
    function(s) s$setPredictor(infiniteX, updateStandardization = update),
    infiniteText(n, prefix = "$setPredictor: ")
  )
  expectRefused(
    function(s) s$setPredictor(zInf, "z", updateStandardization = update),
    infiniteText(n, prefix = "$setPredictor: ")
  )
}
# supplied: the data object carries the sampler's record
expectRefused(
  function(s) {
    supplied <- dbartsData(infiniteX, y)
    supplied@standardization <- s$data@standardization
    s$setData(supplied)
  },
  infiniteText(n, prefix = "$setData: ")
)
expectRefused(
  function(s) s$setPredictor(zInf, "z", forceUpdate = "partial"),
  infiniteText(n, prefix = "$setPredictor: ")
)
expectRefused(
  function(s) {
    other <- make(z)
    other$run()
    updatePredictorPerObservationJointly(list(other, s), zInf, "z")
  },
  infiniteText(n, prefix = "updatePredictorPerObservationJointly(): ")
)
# the refusal is the refusing sampler's: a normal leaf, taking no covariate,
# beside a gp leaf that takes the column, which the normal leaf's data hold
# first, so a refusal named in the wrong data object names "x1"
normalOf <- function() {
  dbarts::dbarts(
    cbind(z = z, x1 = x1),
    y,
    leaf.prior = dbartsPriors$normal(),
    sigest = 0.3,
    control = controlWith(),
    n.trees = 10L
  )
}
normal <- normalOf()
normalTwin <- normalOf()
gp <- make(z, dbartsPriors$gp("z"))
gpTwin <- make(z, dbartsPriors$gp("z"))
for (s in list(normal, normalTwin, gp, gpTwin)) {
  invisible(s$run())
}
expect_identical(
  refusal(updatePredictorPerObservationJointly(list(normal, gp), zInf, "z")),
  infiniteText(
    n,
    gp = TRUE,
    prefix = "updatePredictorPerObservationJointly(): "
  )
)
expect_identical(normal$run(), normalTwin$run())
expect_identical(gp$run(), gpTwin$run())

# --- a value whose distance from the center overflows under the scale ---

# rows in of a tiny spread beside a row of weight 0 far away: a finite
# column, its range a double, that no scale taken over the rows in gathers
zFar <- runif(n) * 1e-150
zFar[n] <- 1e160
farWeights <- c(rep(1, n - 1L), 0)
expect_identical(
  refusal(fit(zFar, sigest = 0.3, weights = farWeights)),
  overflowText(n)
)
# two values at -1.5e308 and 1.5e308: the scale is finite, a defect fixed,
# but the one row above a center near the other value lies more than the
# largest double from it
zEdge <- rep(-1.5e308, n)
zEdge[seq_len(n / 2L)] <- 1.5e308
expect_true(is.finite(recordOf(make(zEdge))$scale))
zEdge <- rep(-1.5e308, n)
zEdge[n] <- 1.5e308
expect_identical(refusal(make(zEdge)), overflowText(n))
# frequency counts whose total is barely above 1, over a range of 1e305: the
# scale itself overflows
zWide <- runif(n)
zWide[1L:2L] <- c(0, 1e305)
expect_identical(
  refusal(fit(
    zWide,
    sigest = 0.3,
    weights = c(0.5, 0.5 + 1e-10, rep(0, n - 2L)),
    weights.type = "frequency"
  )),
  paste0(
    'the leaf covariate "z" holds values whose scale overflows a double; ',
    "drop it from linear(), or rescale it"
  )
)
# 199 zeros and one value at the smallest denormal: the sd, under it, is 0
expect_identical(
  refusal(make(c(rep(0, n - 1L), 2^-1074))),
  paste0(
    'the leaf covariate "z" holds values whose scale underflows a double; ',
    "drop it from linear(), or rescale it"
  )
)
# a recorded standardization whose scale a row cannot be gathered under, the
# remedy the call that takes the center and scale from the data instead: at
# creation the record set to NULL, at a setData updateStandardization = TRUE
recorded <- dbartsData(cbind(x1 = x1, z = z), y)
recorded@standardization <- list(list(
  center = c(z = 0.5),
  scale = c(z = 1e-310)
))
recordText <- function(remedy, prefix = "") {
  sub(
    "rescale it",
    remedy,
    overflowText(which(!is.finite((z - 0.5) / 1e-310))[1L], prefix),
    fixed = TRUE
  )
}
expect_identical(
  refusal(dbarts::dbarts(
    recorded,
    leaf.prior = dbartsPriors$linear("z"),
    sigest = 0.3,
    control = controlWith(),
    n.trees = 10L
  )),
  recordText(paste0(
    "set the data's 'standardization' record to NULL to take its center ",
    "and scale from the data"
  ))
)
expectRefused(
  function(s) s$setData(recorded),
  recordText(
    paste0(
      "pass updateStandardization = TRUE to take its center and scale from ",
      "the data"
    ),
    "$setData: "
  )
)
# each remedy takes the record's place
unrecorded <- recorded
unrecorded@standardization <- NULL
expect_true(is.finite(
  recordOf(dbarts::dbarts(
    unrecorded,
    leaf.prior = dbartsPriors$linear("z"),
    sigest = 0.3,
    control = controlWith(),
    n.trees = 10L
  ))$scale
))
s <- make(z)
s$setData(recorded, updateStandardization = TRUE)
expect_true(is.finite(recordOf(s)$scale))
# a gp sampler holding saved draws takes no center and scale from the data,
# so the record it holds is refused with the values' remedies alone: a value
# far from the center, under the sampler's own record
gpSaved <- dbarts::dbarts(
  cbind(x1 = x1, z = z),
  y,
  leaf.prior = dbartsPriors$gp("z"),
  sigest = 0.3,
  control = controlWith(keepTrees = TRUE),
  n.trees = 10L
)
invisible(gpSaved$run())
held <- dbarts:::engineData(gpSaved$data)
held@x[5L, "z"] <- 1e308
expect_identical(
  refusal(gpSaved$setData(held)),
  paste0(
    '$setData: the leaf covariate "z" holds a value (row 5) whose distance ',
    "from its center, divided by its scale, overflows a double; drop it ",
    "from gp(), or rescale it; a sampler with gp leaves that holds saved ",
    "draws cannot take its center and scale from the data again"
  )
)
# a record stating x1 alone under a leaf taking x1 and z: z's center and scale
# are the sampler's, taken from the data, so a row that breaks under them
# names the sampler's remedy, at creation and at a setData that takes the
# record
zOneFar <- rep(-1.5e308, n)
zOneFar[n] <- 1.5e308
partial <- dbartsData(cbind(x1 = x1, z = zOneFar), y)
partial@standardization <- list(list(
  center = c(x1 = 0.5),
  scale = c(x1 = 0.3)
))
bothCovariates <- dbartsPriors$linear(c("x1", "z"))
expect_identical(
  refusal(dbarts::dbarts(
    partial,
    leaf.prior = bothCovariates,
    sigest = 0.3,
    control = controlWith(),
    n.trees = 10L
  )),
  overflowText(n)
)
s <- dbarts::dbarts(
  cbind(x1 = x1, z = z),
  y,
  leaf.prior = bothCovariates,
  sigest = 0.3,
  control = controlWith(),
  n.trees = 10L
)
expect_identical(refusal(s$setData(partial)), overflowText(n, "$setData: "))
# a value moved far from the center in force: refused keeping the numbers,
# taken where the update derives them again, under which it gathers
zMoved <- z
zMoved[5L] <- 1e308
expectRefused(
  function(s) s$setPredictor(zMoved, "z", updateStandardization = FALSE),
  overflowText(5L, "$setPredictor: ")
)
s <- make(z)
expect_true(s$setPredictor(zMoved, "z", updateStandardization = TRUE))
expect_true(is.finite(recordOf(s)$scale))
# a re-derivation that would break a row keeps the numbers in force, with
# the keep warning: every row in takes a scale that gathers the far row, the
# far row switched out leaves one that cannot
s <- make(zFar)
held <- recordOf(s)
caught <- list()
withCallingHandlers(
  s$setWeights(farWeights, updateStandardization = TRUE),
  warning = function(w) {
    caught[[length(caught) + 1L]] <<- w
    invokeRestart("muffleWarning")
  }
)
expect_identical(length(caught), 1L)
expect_true(inherits(caught[[1L]], "dbartsScaleFallbackWarning"))
expect_identical(
  conditionMessage(caught[[1L]]),
  paste0(
    'over the rows in the likelihood, the leaf covariate "z" holds one value, ',
    "no observed value, values whose spread about their center is under 64 ",
    "times machine precision of their size (||z - center|| < 64 * ",
    ".Machine$double.eps * ||z||), or values a scale taken there cannot ",
    "standardize, so its center and scale are kept as they were (said once ",
    "per sampler)"
  )
)
expect_identical(recordOf(s), held)
expect_true(all(is.finite(s$run()$train)))

# a long column name is not cut short where a refusal is thrown through the
# engine rather than raised by R
longName <- strrep("z", 700L)
longX <- cbind(x1 = x1, z = z)
colnames(longX)[2L] <- longName
s <- dbarts::dbarts(
  longX,
  y,
  leaf.prior = dbartsPriors$linear(longName),
  sigest = 0.3,
  control = controlWith(),
  n.trees = 10L
)
expect_identical(
  refusal(s$setPredictor(zInf, longName)),
  sub(
    '"z"',
    paste0('"', longName, '"'),
    infiniteText(n, prefix = "$setPredictor: "),
    fixed = TRUE
  )
)
