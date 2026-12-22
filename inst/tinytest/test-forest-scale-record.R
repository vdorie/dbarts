# A numeric multiplier's default is one unit of the response's scale for one
# standard deviation of its column (dec-B291), that standard deviation taken
# once, by the engine, over the rows in the likelihood when the sampler is
# first created (dec-B303), and recorded with the data: every later creation
# is handed the record and takes nothing again, so no swap, copy, reload or
# change of the weights or the mask moves the prior. Fewer than two rows in
# read it over every row under every family (dec-B488). A column with no
# standard deviation over those rows is refused where a default would need
# one, and created with an sd stated (dec-B307).

forest <- dbartsForests$forest
fixed <- dbartsPriors$fixed

set.seed(20261019)
n <- 150L
x1 <- runif(n)
x2 <- runif(n)
z <- as.double(seq_len(n) %in% sample(n, 60L))
zf <- factor(z)
dose <- rnorm(n, 0.05, 0.02)
age <- rnorm(n, 50, 17)
w <- rep(1, n)
out <- seq(5L, n, length.out = 10L)
w[out] <- 0
# the rows of weight zero hold a dose far from the rest
dose[out] <- 5
y <- 3 +
  2 * sin(3 * x1) +
  z * (1 + x2) +
  20 * dose * (dose < 1) +
  rnorm(n, sd = 0.6)
y[out] <- y[out] + 40
yb <- as.double(y > median(y))
d <- data.frame(y, yb, x1, x2, zf, dose, age, w)
x <- cbind(x1 = x1, x2 = x2)

recordControl <- function(...) {
  dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 10L,
    n.burn = 0L,
    updateState = FALSE,
    seed = 53L,
    ...
  )
}
unitOf <- function(sampler) {
  sampler$data@forest.calibration[["unit"]]
}
recordOf <- function(sampler, f = 2L) dbarts:::dataBasisScale(sampler$data)[[f]]
# what each path is held to: the record, the reader's sd and the forest's own
# scale, which is the sd over the half-normal median where it is drawn
readingOf <- function(sampler, f = 2L) {
  prior <- sampler$getLeafPrior(f)
  list(record = recordOf(sampler, f), sd = prior$sd, k.scale = prior$k.scale)
}
expectRule <- function(sampler, scale, f = 2L, info = NULL) {
  prior <- sampler$getLeafPrior(f)
  expect_equal(recordOf(sampler, f), scale, tolerance = 1e-12, info = info)
  expect_equal(unname(prior$basis.scale), scale, tolerance = 1e-12, info = info)
  expect_equal(
    unname(prior$sd),
    unitOf(sampler) / scale,
    tolerance = 1e-12,
    info = info
  )
  expect_equal(
    prior$k.scale,
    unname(prior$sd),
    tolerance = 1e-12,
    info = info
  )
}
numWarnings <- 0L
counted <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (inherits(w, "dbartsScaleFallbackWarning")) {
      numWarnings <<- numWarnings + 1L
    }
    invokeRestart("muffleWarning")
  })
}

# --- which rows: subset, a dropped missing response, the weights; never a
# mask set after creation ---
keep <- seq_len(n) != 2L
missingY <- y
missingY[7L] <- NA
d$missingY <- missingY
kept <- keep & !is.na(missingY) & w > 0
held <- keep & !is.na(missingY)
for (numForests in 2:3) {
  forests <- if (numForests == 2L) {
    list(forest(), forest(basis = ~dose))
  } else {
    list(forest(), forest(basis = ~dose), forest(basis = ~zf))
  }
  numWarnings <- 0L
  sampler <- counted(dbarts(
    missingY ~ x1 + x2,
    d,
    subset = keep,
    weights = w,
    forests = forests,
    control = recordControl()
  ))
  info <- paste(numForests, "forests")
  expect_identical(numWarnings, 0L, info = info)
  expect_equal(
    recordOf(sampler),
    sd(dose[kept]),
    tolerance = 1e-12,
    info = info
  )
  expect_true(sd(dose[held]) > 10 * sd(dose[kept]), info = info)
  expect_equal(unitOf(sampler), sd(missingY[kept]), tolerance = 1e-12)
  expectRule(sampler, sd(dose[kept]), info = info)
  expect_identical(names(sampler$getLeafPrior(2L)$sd), "dose", info = info)
  before <- readingOf(sampler)
  sampler$setWeights(rep(1, sum(held)))
  expect_identical(readingOf(sampler), before, info = info)
  sampler$setActiveRows(rep(c(TRUE, FALSE), length.out = sum(held)))
  expect_identical(readingOf(sampler), before, info = info)
}
# created with every weight zero: one warning, and every row read
numWarnings <- 0L
none <- counted(dbarts(
  y ~ x1 + x2,
  d,
  weights = rep(0, n),
  forests = list(forest(), forest(basis = ~dose)),
  control = recordControl()
))
expect_identical(numWarnings, 1L)
expect_equal(recordOf(none), sd(dose), tolerance = 1e-12)
expect_warning(
  dbarts(
    y ~ x1 + x2,
    d,
    weights = rep(0, n),
    forests = list(forest(), forest(basis = ~dose)),
    control = recordControl()
  ),
  "fewer than two distinct values of the response are in the likelihood (0 of 150 observations are in it), so the response's scale, the prior's center, the starting sigma and the scale of forest \"dose\"'s basis are taken from all 150",
  fixed = TRUE
)
# a value far from the rest on rows of weight zero is no part of the scale,
# nor of the largest value a near-constant column is judged against
d$wild <- ifelse(w > 0, dose, 1e9)
wild <- dbarts(
  y ~ x1 + x2,
  d,
  weights = w,
  forests = list(forest(), forest(basis = ~wild)),
  control = recordControl()
)
expect_equal(recordOf(wild), sd(dose[w > 0]), tolerance = 1e-12)
# nor does it move the forest: the rows of positive weight stay in, and the
# draws are those of the same column with an ordinary value on the rows out.
# A fit at a row out is read back through a residual the size of its
# multiplier rounds, so the fits are compared at the rows in
sentinelDraws <- function(column) {
  sampler <- dbarts(
    y ~ x1 + x2,
    d,
    weights = w,
    forests = list(forest(), forest(basis = column)),
    control = recordControl()
  )
  samples <- sampler$run()
  list(
    sigma = samples$sigma,
    varcount = samples$varcount,
    fits = sampler$getForestFits()[w > 0, , , drop = FALSE],
    amplitudes = sampler$getForestAmplitudes()
  )
}
expect_identical(sentinelDraws(d$wild), sentinelDraws(d$dose))
# a dose constant over the rows of positive weight, varying over the others:
# refused, an sd stated or not, the sd 2 per unit of the 0.25 written as 0.5
d$flat <- ifelse(w > 0, 0.25, dose)
expect_error(
  dbarts(
    y ~ x1 + x2,
    d,
    weights = w,
    forests = list(forest(), forest(basis = ~flat)),
    control = recordControl()
  ),
  "forest \"flat\"'s basis is constant (0.25 on every row in the likelihood)",
  fixed = TRUE
)
expect_error(
  dbarts(
    y ~ x1 + x2,
    d,
    weights = w,
    forests = list(forest(), forest(basis = ~flat, sd = 2)),
    control = recordControl()
  ),
  "Write it with none, as forest(sd = 0.5)",
  fixed = TRUE
)

# under probit the rows in are the ones the 0/1 weights keep, which ride the
# data object
latent <- dbarts(
  yb ~ x1 + x2,
  d,
  weights = w,
  family = "probit",
  forests = list(forest(), forest(basis = ~dose)),
  control = recordControl()
)
expectRule(latent, sd(dose[w > 0]), info = "probit")
expect_identical(model.weights(model.frame(latent$data)), w)
expect_null(dbarts:::dataActive(latent$data))
latentBefore <- readingOf(latent)
latent$setActiveRows(rep(TRUE, n))
expect_identical(readingOf(latent), latentBefore)
numWarnings <- 0L
latentNone <- counted(dbarts(
  yb ~ x1 + x2,
  d,
  weights = rep(0, n),
  family = "probit",
  forests = list(forest(), forest(basis = ~dose)),
  control = recordControl()
))
expect_identical(numWarnings, 1L)
expect_equal(recordOf(latentNone), sd(dose), tolerance = 1e-12)
expect_warning(
  dbarts(
    yb ~ x1 + x2,
    d,
    weights = rep(0, n),
    family = "probit",
    forests = list(forest(), forest(basis = ~dose)),
    control = recordControl()
  ),
  "no observation is in the likelihood (0 of 150 have a positive weight), so the scale of forest \"dose\"'s basis is taken from all 150",
  fixed = TRUE
)
# fewer than two rows in read the column over every row under every family
# (dec-B488), under one warning counting them: one row in under probit,
# through dbarts() and bart(), under gaussian in the response's text, and
# under logistic, whose weights leave no row out, by a mask handed to new(),
# in the mask's words; two rows in are read, and refused at one value
fallbackTexts <- function(expr) {
  caught <- character()
  value <- withCallingHandlers(
    expr,
    dbartsScaleFallbackWarning = function(w) {
      caught <<- c(caught, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = caught)
}
oneIn <- c(1, rep(0, n - 1L))
oneRowBasis <- paste0(
  "one observation is in the likelihood (1 of 150 has a positive weight), ",
  "so the scale of forest \"dose\"'s basis is taken from all 150"
)
made <- fallbackTexts(dbarts(
  yb ~ x1 + x2,
  d,
  weights = oneIn,
  family = "probit",
  forests = list(forest(), forest(basis = ~dose)),
  control = recordControl()
))
expect_identical(made$warnings, oneRowBasis)
expectRule(made$value, sd(dose), info = "probit, one row in")
viaBart <- fallbackTexts(bart(
  yb ~ forest(x1 + x2) + forest(x1 + x2, basis = dose),
  d,
  family = "probit",
  weights = oneIn,
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 2L,
  n.burn = 0L,
  n.trees = 5L,
  verbose = FALSE
))
expect_identical(viaBart$warnings, oneRowBasis)
made <- fallbackTexts(dbarts(
  y ~ x1 + x2,
  d,
  weights = oneIn,
  forests = list(forest(), forest(basis = ~dose)),
  control = recordControl()
))
expect_identical(
  made$warnings,
  paste0(
    "fewer than two distinct values of the response are in the likelihood ",
    "(1 of 150 observations is in it), so the response's scale, the prior's ",
    "center, the starting sigma and the scale of forest \"dose\"'s basis are ",
    "taken from all 150"
  )
)
expect_equal(recordOf(made$value), sd(dose), tolerance = 1e-12)
logisticFit <- dbarts(
  yb ~ x1 + x2,
  d,
  family = "logistic",
  forests = list(forest(), forest(basis = ~dose)),
  control = recordControl()
)
unrecorded <- logisticFit$data
unrecorded@basis.scale <- NULL
made <- fallbackTexts(new(
  "dbartsSampler",
  logisticFit$control,
  logisticFit$model,
  dbarts:::`dataActive<-`(unrecorded, value = oneIn)
))
expect_identical(
  made$warnings,
  sub(
    "has a positive weight",
    "is kept by the active-row mask",
    oneRowBasis,
    fixed = TRUE
  )
)
expect_equal(recordOf(made$value), sd(dose), tolerance = 1e-12)
twoIn <- c(1, 1, rep(0, n - 2L))
made <- fallbackTexts(dbarts(
  yb ~ x1 + x2,
  d,
  weights = twoIn,
  family = "probit",
  forests = list(forest(), forest(basis = ~dose)),
  control = recordControl()
))
expect_identical(made$warnings, character())
expect_equal(recordOf(made$value), sd(dose[1:2]), tolerance = 1e-12)
d$twoFlat <- ifelse(twoIn == 1, 0.25, dose)
expect_error(
  dbarts(
    yb ~ x1 + x2,
    d,
    weights = twoIn,
    family = "probit",
    forests = list(forest(), forest(basis = ~twoFlat)),
    control = recordControl()
  ),
  "forest \"twoFlat\"'s basis is constant (0.25 on every row in the likelihood)",
  fixed = TRUE
)
# a store of two rows with one in reads both
pairData <- data.frame(
  yb = c(1, 0),
  x1 = c(0.2, 0.7),
  x2 = c(0.4, 0.1),
  dose = c(0.3, 1.1)
)
made <- fallbackTexts(dbarts(
  yb ~ x1 + x2,
  pairData,
  weights = c(1, 0),
  family = "probit",
  forests = list(forest(), forest(basis = ~dose)),
  control = recordControl()
))
expect_identical(
  made$warnings,
  paste0(
    "one observation is in the likelihood (1 of 2 has a positive weight), so ",
    "the scale of forest \"dose\"'s basis is taken from all 2"
  )
)
expect_equal(recordOf(made$value), sd(pairData$dose), tolerance = 1e-12)
# a column constant over every row, read because too few are in, says so
d$allFlat <- 0.3
for (weights in list(oneIn, rep(0, n))) {
  expect_error(
    suppressWarnings(dbarts(
      yb ~ x1 + x2,
      d,
      weights = weights,
      family = "probit",
      forests = list(forest(), forest(basis = ~allFlat)),
      control = recordControl()
    )),
    paste0(
      "forest \"allFlat\"'s basis is constant (0.3 on ",
      "every row, read because too few are in the likelihood)"
    ),
    fixed = TRUE,
    info = paste(sum(weights), "rows in")
  )
}
expect_error(
  dbarts(
    yb ~ x1 + x2,
    d,
    weights = w,
    family = "probit",
    forests = list(forest(), forest(basis = ~flat)),
    control = recordControl()
  ),
  "'s basis is constant (0.25 on every row",
  fixed = TRUE
)

# --- once: a swap, a copy, a reload and a sampler made again from its own
# control, model and data take nothing again ---
twoDose <- function(...) {
  dbarts(
    y ~ x1 + x2,
    d,
    weights = w,
    forests = list(forest(), forest(basis = ~dose, ...)),
    control = recordControl()
  )
}
original <- twoDose()
original$run()
created <- readingOf(original)
amplitudes <- original$getForestAmplitudes()
original$setForestBasis(2L, dose / 10)
expect_identical(readingOf(original), created)
expect_identical(original$getForestAmplitudes(), amplitudes)
original$storeState()
file <- tempfile(fileext = ".rds")
saveRDS(original, file)
reloaded <- readRDS(file)
unlink(file)
invisible(reloaded$run(0L, 1L))
again <- new("dbartsSampler", original$control, original$model, original$data)
for (path in list(original$copy(), reloaded, again)) {
  expect_identical(readingOf(path), created)
}
# with the record cleared by hand, a creation takes the column in force
cleared <- original$data
cleared@basis.scale <- NULL
fresh <- new("dbartsSampler", original$control, original$model, cleared)
expect_equal(recordOf(fresh), sd(dose[w > 0]) / 10, tolerance = 1e-12)

# --- other data: a declaration that replaces a forest's basis takes its
# scale from the new column; a forests list and a control carry none ---
bigDose <- 100 * dose
replaced <- dbartsSpec(
  original$data,
  recordControl(),
  forests = list(forest(), forest(basis = bigDose))
)
replacedSampler <- new(
  "dbartsSampler",
  replaced$control,
  replaced$model,
  replaced$data
)
expect_equal(
  recordOf(replacedSampler),
  sd(100 * dose[w > 0]),
  tolerance = 1e-12
)
other <- d
other$dose <- 3 * age
otherFit <- dbarts(
  y ~ x1 + x2,
  other,
  weights = w,
  forests = list(forest(), forest(basis = ~dose)),
  control = original$control
)
expect_equal(recordOf(otherFit), sd(3 * age[w > 0]), tolerance = 1e-12)
handed <- dbartsData(x, y, weights = w)
handedForests <- list(forest(), do.call(forest, list(basis = dose)))
first <- dbarts(handed, forests = handedForests, control = recordControl())
second <- dbarts(handed, forests = handedForests, control = recordControl())
expect_identical(recordOf(first), recordOf(second))
expect_null(dbarts:::dataBasisScale(handed))

# --- carried and wrong: the record is checked where it is handed on, to a
# forest that states no sd, and nowhere else ---
wrongData <- original$data
wrongData@basis.scale <- list(NULL, c(0.1, 0.2))
expect_error(
  new("dbartsSampler", original$control, original$model, wrongData),
  "'basis.scale' entry 2 must hold one positive finite number for each column of that forest's basis: it has 2 and the basis 1 column",
  fixed = TRUE
)
wrongData@basis.scale <- list(NULL, 0)
expect_error(
  new("dbartsSampler", original$control, original$model, wrongData),
  "'basis.scale' entry 2 must hold one positive finite number"
)
statedOriginal <- twoDose(sd = 30)
statedData <- statedOriginal$data
statedData@basis.scale <- list(NULL, c(0.1, 0.2))
expect_true(inherits(
  new(
    "dbartsSampler",
    statedOriginal$control,
    statedOriginal$model,
    statedData
  ),
  "dbartsSampler"
))

# --- stated, then put back: a write leaves the record ---
written <- twoDose()
written$setForest(2, sd = 0.5)
written$storeState()
file <- tempfile(fileext = ".rds")
saveRDS(written, file)
writtenReloaded <- readRDS(file)
unlink(file)
for (path in list(written, written$copy(), writtenReloaded)) {
  prior <- path$getLeafPrior(2L)
  expect_identical(unname(prior$sd), 0.5)
  expect_true(prior$sd.stated)
  expect_identical(recordOf(path), created$record)
}

# --- not a path: new rows, a state and the response setters ---
fit <- bart(
  y ~ forest(x1 + x2) + forest(x1, basis = dose),
  d,
  weights = w,
  n.samples = 8L,
  n.burn = 4L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 59L,
  keepTrees = TRUE,
  verbose = FALSE
)
nNew <- 20L
newRows <- data.frame(
  x1 = runif(nNew),
  x2 = runif(nNew),
  dose = 1000 * rnorm(nNew, 0.05, 0.02)
)
shift <- fit$fit$getLeafPrior(1L)$response.shift
glueForest <- attr(fit$glue, "forest")
source(
  system.file("common", "recombine.R", package = "dbarts"),
  local = TRUE
)
expect_equal(
  predict(fit, newRows),
  recombine(
    predict(fit, newRows, type = "forest"),
    list(NULL, matrix(newRows$dose)),
    nNew
  ),
  tolerance = 1e-12,
  check.attributes = FALSE
)
donor <- dbarts(
  y ~ x1 + x2,
  other,
  weights = w,
  forests = list(forest(), forest(basis = ~dose)),
  control = recordControl()
)
donor$run()
donor$storeState()
recipient <- twoDose()
recipientBefore <- readingOf(recipient)
recipient$setState(donor$state)
expect_identical(readingOf(recipient), recipientBefore)
setters <- twoDose()
settersBefore <- readingOf(setters)
setters$setResponse(y + 1)
setters$setOffset(rep(0.2, n))
setters$setWeights(rep(1, n))
setters$setPredictor(x2 / 2, 2L)
setters$setActiveRows(rep(c(TRUE, FALSE), length.out = n))
expect_identical(readingOf(setters), settersBefore)

# --- a column with no scale: refused at four doors, sd stated or not, naming
# the spelling with no basis ---
constants <- list(
  ones = rep(1, n),
  tenth = rep(0.1, n),
  odd = rep(61.7, n),
  large = rep(1e8 + 0.1, n)
)
d$kept <- seq_len(n) <= 100L
constantDoors <- list(
  term = function(column, ...) {
    d$col <- column
    formula <- if (length(list(...)) == 0L) {
      y ~ forest(x1 + x2) + forest(x1, basis = col)
    } else {
      y ~ forest(x1 + x2) + forest(x1, basis = col, sd = 2)
    }
    dbarts(formula, d, control = recordControl())
  },
  list.formula = function(column, ...) {
    d$col <- column
    dbarts(
      y ~ x1 + x2,
      d,
      forests = list(forest(), forest(basis = ~col, ...)),
      control = recordControl()
    )
  },
  list.matrix = function(column, ...) {
    dbarts(
      x,
      y,
      forests = list(forest(), forest(basis = column, ...)),
      control = recordControl()
    )
  },
  object = function(column, ...) {
    dbarts(
      dbartsData(x, y),
      forests = list(forest(), forest(basis = column, ...)),
      control = recordControl()
    )
  }
)
for (name in names(constants)) {
  column <- constants[[name]]
  value <- format(column[1L], digits = 15L)
  for (door in names(constantDoors)) {
    info <- paste(name, "at", door)
    expect_error(
      constantDoors[[door]](column),
      paste0(
        "'s basis is constant (",
        value,
        " on every row in the likelihood): a forest multiplied by a constant ",
        "is a forest with no basis. Write it with none, as forest("
      ),
      fixed = TRUE,
      info = info
    )
    expect_error(
      constantDoors[[door]](column, sd = 2),
      "'s basis is constant (",
      fixed = TRUE,
      info = info
    )
  }
}
# the spelling it names keeps what the forest states
expect_error(
  constantDoors$term(rep(1, n), sd = 2),
  "Write it with none, as forest(x1, sd = 2)",
  fixed = TRUE
)
expect_error(
  constantDoors$term(rep(1, n)),
  "Write it with none, as forest(x1)",
  fixed = TRUE
)
expect_error(
  constantDoors$object(rep(1, n)),
  "Write it with none, as forest()",
  fixed = TRUE
)
# a forest naming no predictors spells its drawn form with none
expect_error(
  constantDoors$object(rep(3, n), sd = 2),
  paste0(
    "as forest(sd = 6); for a drawn coefficient, forest(sd = 6, ",
    "amplitude = normal())"
  ),
  fixed = TRUE
)
# a stated sd is per unit of the column, so with no column it is the column's
# size times it, whatever the column's sign, and the amplitude is written as it
# was given
student <- dbartsPriors$student
amplitudeTexts <- c(
  "",
  ", amplitude = fixed()",
  ", amplitude = normal()",
  ", amplitude = student()",
  ", amplitude = student(3)"
)
sizedColumns <- list(
  list(column = rep(3, n), sd = "6"),
  list(column = rep(-3, n), sd = "6"),
  list(column = rep(0.25, n), sd = "0.5"),
  list(column = rep(-1e8 - 0.1, n), sd = "200000000.2")
)
spelled <- function(column, sdText, amplitudeText) {
  d$col <- column
  tryCatch(
    dbarts(
      stats::as.formula(paste0(
        "y ~ forest(x1 + x2) + forest(x1, basis = col",
        sdText,
        amplitudeText,
        ")"
      )),
      d,
      control = recordControl()
    ),
    error = function(e) conditionMessage(e)
  )
}
for (case in sizedColumns) {
  for (amplitudeText in amplitudeTexts) {
    info <- paste(case$column[1L], amplitudeText)
    expect_true(
      endsWith(
        spelled(case$column, ", sd = 2", amplitudeText),
        paste0(
          "as forest(x1, sd = ",
          case$sd,
          amplitudeText,
          ")",
          # with no prior stated the refusal also names the spelling that draws
          if (!nzchar(amplitudeText)) {
            paste0(
              "; for a drawn coefficient, forest(x1, sd = ",
              case$sd,
              ", amplitude = normal())"
            )
          }
        )
      ),
      info = info
    )
    expect_true(
      endsWith(
        spelled(case$column, "", amplitudeText),
        paste0("as forest(x1", amplitudeText, ")")
      ),
      info = info
    )
  }
}
# and the spelling is the model the call stated: a column swapped in after
# creation, which stays taken, runs under the size the spelling states, and with
# the coefficient held and the trees alike the same draws
for (amplitudeText in amplitudeTexts[1:3]) {
  for (value in c(3, -3)) {
    swapped <- dbarts(
      stats::as.formula(paste0(
        "y ~ forest(x1 + x2) + forest(x1, basis = dose, sd = 2",
        amplitudeText,
        ")"
      )),
      d,
      control = recordControl()
    )
    swapped$setForestBasis(2L, rep(value, n))
    offered <- dbarts(
      stats::as.formula(paste0(
        "y ~ forest(x1 + x2) + forest(x1, sd = 6",
        amplitudeText,
        ")"
      )),
      d,
      control = recordControl()
    )
    expect_equal(
      unname(swapped$getLeafPrior(2L)$sd) * abs(value),
      unname(offered$getLeafPrior(2L)$sd),
      info = paste(value, amplitudeText)
    )
  }
}
heldTrees <- ", amplitude = fixed(), n.trees = 75, base = 0.95, power = 2"
# the starting sigma stated in both, as the estimate reads the basis creation
# was given, which the swap replaces
swapped <- dbarts(
  stats::as.formula(paste0(
    "y ~ forest(x1 + x2) + forest(x1, basis = dose, sd = 2",
    heldTrees,
    ")"
  )),
  d,
  sigest = 1,
  control = recordControl()
)
swapped$setForestBasis(2L, rep(3, n))
offered <- dbarts(
  stats::as.formula(paste0(
    "y ~ forest(x1 + x2) + forest(x1, sd = 6",
    heldTrees,
    ")"
  )),
  d,
  sigest = 1,
  control = recordControl()
)
expect_equal(swapped$run()$train, offered$run()$train, tolerance = 1e-10)
# a held coefficient, and the other fitting function
d$col <- rep(1, n)
expect_error(
  dbarts(
    y ~ forest(x1 + x2) +
      forest(x1, basis = col, sd = 2, amplitude = dbartsPriors$fixed()),
    d,
    control = recordControl()
  ),
  "'s basis is constant (1 on every row in the likelihood)",
  fixed = TRUE
)
expect_error(
  bart(
    y ~ forest(x1 + x2) + forest(x1, basis = col, sd = 2),
    d,
    n.samples = 2L,
    n.burn = 0L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  "'s basis is constant (1 on every row in the likelihood)",
  fixed = TRUE
)
spec <- tryCatch(
  dbartsSpec(
    dbartsData(x, y),
    recordControl(),
    forests = list(forest(), forest(basis = rep(1, n), sd = 2))
  ),
  error = function(e) conditionMessage(e)
)
expect_true(
  is.character(spec) && grepl("'s basis is constant (1 ", spec, fixed = TRUE)
)
# not a numeric column's: a factor of one level and a logical column at one
# value, and a column of zeros, keep their own refusals, sd stated or not
d$oneLevel <- factor(rep("a", n))
d$oneValue <- rep(TRUE, n)
d$allZero <- rep(0, n)
expect_error(
  dbarts(
    y ~ forest(x1 + x2) + forest(x1, basis = oneLevel, sd = 2),
    d,
    control = recordControl()
  ),
  "a 'basis' factor must have at least two levels",
  fixed = TRUE
)
expect_error(
  dbarts(
    y ~ forest(x1 + x2) + forest(x1, basis = oneValue, sd = 2),
    d,
    control = recordControl()
  ),
  "would be multiplied by a constant",
  fixed = TRUE
)
expect_error(
  dbarts(
    y ~ forest(x1 + x2) + forest(x1, basis = allZero, sd = 2),
    d,
    control = recordControl()
  ),
  "a 'basis' column of all zeros contributes nothing to a forest",
  fixed = TRUE
)
# a column zero over the rows in but not over the rest is constant over them
d$zeroOverIn <- ifelse(d$kept, 0, dose)
expect_error(
  dbarts(
    y ~ forest(x1 + x2) + forest(x1, basis = zeroOverIn, sd = 2),
    d,
    subset = kept,
    control = recordControl()
  ),
  "a 'basis' column of all zeros contributes nothing to a forest",
  fixed = TRUE
)
expect_error(
  dbarts(
    y ~ forest(x1 + x2) + forest(x1, basis = zeroOverIn, sd = 2),
    d,
    weights = as.double(kept),
    control = recordControl()
  ),
  paste0(
    "'s basis is 0 on every row in the likelihood, so it contributes ",
    "nothing to a forest; drop the forest"
  ),
  fixed = TRUE
)
# constant only over the rows a subset or a weight of zero leaves, sd stated
d$subsetFlat <- ifelse(d$kept, 2.5, dose)
expect_error(
  dbarts(
    y ~ forest(x1 + x2) + forest(x1, basis = subsetFlat, sd = 2),
    d,
    subset = kept,
    control = recordControl()
  ),
  "forest \"subsetFlat\"'s basis is constant (2.5 on every row in the",
  fixed = TRUE
)
expect_error(
  dbarts(
    y ~ forest(x1 + x2) + forest(x1, basis = subsetFlat, sd = 2),
    d,
    weights = as.double(d$kept),
    control = recordControl()
  ),
  "forest \"subsetFlat\"'s basis is constant (2.5 on every row in the",
  fixed = TRUE
)
# a later swap stays taken, its copy and a stated forest's reload with it, and
# a sampler assembled by hand from such a data object is that same creation
live <- dbarts(
  y ~ forest(x1 + x2) + forest(x1, basis = dose, sd = 2),
  d,
  control = recordControl()
)
live$setForestBasis(2L, rep(1, n))
expect_true(inherits(live$copy(), "dbartsSampler"))
live$storeState()
liveFile <- tempfile(fileext = ".rds")
saveRDS(live, liveFile)
liveReloaded <- readRDS(liveFile)
unlink(liveFile)
expect_true(inherits(liveReloaded, "dbartsSampler"))
expect_silent(liveReloaded$run(0L, 1L))
expect_true(inherits(
  new("dbartsSampler", live$control, live$model, live$data),
  "dbartsSampler"
))
# constant on the rows subset keeps, varying over the rest
expect_error(
  dbarts(
    y ~ x1 + x2,
    d,
    subset = kept,
    forests = list(forest(), forest(basis = ~subsetFlat)),
    control = recordControl()
  ),
  "forest \"subsetFlat\"'s basis is constant (2.5 on",
  fixed = TRUE
)
# and the same through a creation from a data object whose record is cleared
for (name in names(constants)) {
  edited <- dbarts:::engineData(original$data)
  edited@bases[[2L]] <- matrix(constants[[name]], ncol = 1L)
  edited@basis.scale <- NULL
  expect_error(
    new("dbartsSampler", original$control, original$model, edited),
    "states no sd and its basis is constant",
    info = name
  )
}
# constant to rounding, and a column far from zero that varies
wiggle <- 61.7 + 1e-9 * sin(seq_len(n))
expect_error(
  constantDoors$list.matrix(wiggle),
  "'s basis is constant to rounding (its standard deviation is",
  fixed = TRUE
)
expect_error(
  constantDoors$list.matrix(wiggle, sd = 2),
  "'s basis is constant to rounding (its standard deviation is",
  fixed = TRUE
)
far <- 1e7 + seq_len(n)
expect_equal(
  recordOf(constantDoors$list.matrix(far)),
  sd(far),
  tolerance = 1e-12
)

# R's rounding threshold is the engine's, 2^-26 of the column's largest value:
# a column a tenth under it is refused at creation and again by the engine's
# creation from a record-less data object, and one a tenth over it is taken by
# both, at the sd it has
alternating <- rep(c(-1, 1), length.out = n)
tied <- function(times) 1 + times * 2^-26 * alternating
for (times in c(0.9, 1.1)) {
  column <- tied(times)
  edited <- dbarts:::engineData(original$data)
  edited@bases[[2L]] <- matrix(column, ncol = 1L)
  edited@basis.scale <- NULL
  if (times < 1) {
    expect_error(
      constantDoors$list.matrix(column),
      "'s basis is constant to rounding (its standard deviation is",
      fixed = TRUE,
      info = times
    )
    expect_error(
      new("dbartsSampler", original$control, original$model, edited),
      "states no sd and its basis is constant",
      info = times
    )
  } else {
    expect_equal(
      recordOf(constantDoors$list.matrix(column)),
      sd(column),
      tolerance = 1e-12,
      info = times
    )
    expect_equal(
      recordOf(new("dbartsSampler", original$control, original$model, edited)),
      sd(column[w > 0]),
      tolerance = 1e-12,
      info = times
    )
  }
}

# fewer than two distinct response values in the likelihood read the scale from
# every row, and so does this check: a column flat over the two rows in and
# varying over the rest is taken, with the fallback's one warning, and one flat
# over two rows that tell two responses apart is not
twoIn <- as.double(seq_len(n) <= 2L)
d$sameY <- y
d$sameY[1:2] <- 1.5
d$flatIn <- c(7, 7, dose[-(1:2)])
for (statedText in c("", ", sd = 2")) {
  numWarnings <- 0L
  fellBack <- counted(dbarts(
    stats::as.formula(paste0(
      "sameY ~ forest(x1 + x2) + forest(x1, basis = flatIn",
      statedText,
      ")"
    )),
    d,
    weights = twoIn,
    control = recordControl()
  ))
  expect_true(inherits(fellBack, "dbartsSampler"), info = statedText)
  expect_identical(numWarnings, 1L, info = statedText)
  expect_error(
    dbarts(
      stats::as.formula(paste0(
        "y ~ forest(x1 + x2) + forest(x1, basis = flatIn",
        statedText,
        ")"
      )),
      d,
      weights = twoIn,
      control = recordControl()
    ),
    "'s basis is constant (7 on every row in the likelihood)",
    fixed = TRUE,
    info = statedText
  )
}

# --- a basis of levels left with one by the weights is refused at creation, as
# the subset's sibling and a numeric column are, sd stated or not, and at no
# later swap or weight; two levels in the likelihood are taken ---
d$fk <- factor(d$kept)
d$lk <- d$kept
levelWeights <- as.double(d$kept)
levelDoors <- list(
  term = function(column, response, family, stated) {
    d$col <- column
    dbarts(
      stats::as.formula(paste0(
        response,
        " ~ forest(x1 + x2) + forest(x1, basis = col",
        if (stated) ", sd = 2",
        ")"
      )),
      d,
      weights = levelWeights,
      family = family,
      control = recordControl()
    )
  },
  list.formula = function(column, response, family, stated) {
    d$col <- column
    dbarts(
      stats::as.formula(paste(response, "~ x1 + x2")),
      d,
      weights = levelWeights,
      family = family,
      forests = list(
        forest(),
        if (stated) forest(basis = ~col, sd = 2) else forest(basis = ~col)
      ),
      control = recordControl()
    )
  },
  list.matrix = function(column, response, family, stated) {
    dbarts(
      x,
      d[[response]],
      weights = levelWeights,
      family = family,
      forests = list(
        forest(),
        if (stated) forest(basis = column, sd = 2) else forest(basis = column)
      ),
      control = recordControl()
    )
  },
  object = function(column, response, family, stated) {
    dbarts(
      dbartsData(x, d[[response]], weights = levelWeights),
      family = family,
      forests = list(
        forest(),
        if (stated) forest(basis = column, sd = 2) else forest(basis = column)
      ),
      control = recordControl()
    )
  }
)
oneLevelText <- paste0(
  "'s basis is \"TRUE\" on every row in the likelihood, so its other level ",
  "has no observations there and the forest would be multiplied by a constant"
)
for (family in c("gaussian", "probit")) {
  response <- if (family == "gaussian") "y" else "yb"
  for (stated in c(FALSE, TRUE)) {
    for (door in names(levelDoors)) {
      info <- paste(family, stated, door)
      expect_error(
        levelDoors[[door]](d$fk, response, family, stated),
        oneLevelText,
        fixed = TRUE,
        info = info
      )
      expect_true(
        inherits(
          levelDoors[[door]](d$zf, response, family, stated),
          "dbartsSampler"
        ),
        info = info
      )
    }
    expect_error(
      levelDoors$term(d$lk, response, family, stated),
      oneLevelText,
      fixed = TRUE,
      info = paste(family, stated, "logical")
    )
  }
}
# no spelling is offered, and the subset's sibling keeps its own refusal
expect_false(grepl(
  "Write it",
  tryCatch(
    levelDoors$term(d$fk, "y", "gaussian", TRUE),
    error = conditionMessage
  ),
  fixed = TRUE
))
expect_error(
  dbarts(
    y ~ forest(x1 + x2) + forest(x1, basis = fk, sd = 2),
    d,
    subset = kept,
    control = recordControl()
  ),
  "a 'basis' factor must have at least two levels",
  fixed = TRUE
)
# a later weight, swap or copy is taken, creation being the only check
levelLive <- dbarts(
  y ~ forest(x1 + x2) + forest(x1, basis = zf, sd = 2),
  d,
  control = recordControl()
)
expect_silent(levelLive$setWeights(z))
expect_silent(levelLive$setForestBasis(2L, zf))
expect_silent(levelLive$setForestBasis(
  2L,
  factor(rep("1", n), levels = levels(zf))
))
expect_true(inherits(levelLive$copy(), "dbartsSampler"))

# --- several forests, one prior-predictive door shut by name ---
expect_error(
  samplePriorPredictive(original),
  "samplePriorPredictive does not support a sampler of several forests: their coefficients are not drawn from the prior here",
  fixed = TRUE
)
