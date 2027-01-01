# predict's na.action (dec-B34, dec-A89), on every predict method and
# its type = "survival". Column 'a' carries training NAs, so its missing
# values have a learned route; column 'b' carries none, so its missing values
# are unroutable. The default predicts the first kind and refuses the second;
# na.pass returns NA for the second; the other functions act on any missing
# value, and na.exclude pads what it dropped back as NA. A missing value in a
# per-row offset or weights (dec-A89) has no route of its own, so it joins
# the unroutable set under every na.action; a length-one (recycled) offset
# or weight is out of scope and a lone NA there always refuses.

set.seed(31)
n <- 40L
trainNames <- paste0("r", seq_len(n))
x <- matrix(
  rnorm(n * 2L),
  n,
  2L,
  dimnames = list(trainNames, c("a", "b"))
)
x[1:6, "a"] <- NA
y <- ifelse(is.na(x[, "a"]), 0, x[, "a"]) + rnorm(n, 0, 0.3)

newX <- x[7:12, ]
rownames(newX) <- paste0("t", 1:6)
newX[2L, "a"] <- NA # routable
newX[4L, "b"] <- NA # unroutable
newNames <- rownames(newX)
complete <- c(1L, 3L, 5L, 6L)
routable <- c(1L, 2L, 3L, 5L, 6L)

quick <- function(...) {
  suppressWarnings(do.call(
    bart,
    list(
      ...,
      n.samples = 8L,
      n.burn = 4L,
      n.trees = 5L,
      n.chains = 2L,
      keepTrees = TRUE,
      verbose = FALSE
    )
  ))
}
lastNames <- function(x) {
  if (is.null(dim(x))) names(x) else dimnames(x)[[length(dim(x))]]
}
# the rows a padded result keeps, along margin 'margin'
rowsOf <- function(x, keep, margin) {
  if (is.null(dim(x))) {
    return(x[keep])
  }
  indices <- rep(list(quote(expr = )), length(dim(x)))
  indices[[margin]] <- keep
  do.call(`[`, c(list(x), indices, list(drop = FALSE)))
}
seeded <- function(expr) {
  set.seed(5)
  expr
}

fit <- quick(x, y)

# --- the default, NULL and names ---

expect_error(predict(fit, newX), "'b'.*na.pass.*na.omit")
# a fit's own test rows take no na.action, so their refusal sends one to predict
expect_error(
  quick(x, y, newX),
  "keepTrees = TRUE and call predict\\(fit, newdata, na.action = na.pass\\)"
)
expect_error(predict(fit, newX), "or use na.action = na.pass")
# in each fitting function's own arguments; a sampler has no fit to name
testNA <- newX[4L, , drop = FALSE]
advised <- function(keepTrees, given = "fit, newdata") {
  paste0(
    "Leave them out, or fit with ",
    keepTrees,
    " = TRUE and call predict(",
    given,
    ", na.action = na.pass) to give NA for them"
  )
}
legacy <- function(...) {
  bartBT(
    x[7:n, ],
    y[7:n],
    ...,
    ntree = 3L,
    ndpost = 6L,
    nskip = 2L,
    verbose = FALSE
  )
}
expect_error(legacy(testNA), advised("keeptrees"), fixed = TRUE)
expect_true(all(is.na(
  predict(legacy(keeptrees = TRUE), testNA, na.action = na.pass)
)))
# a hazard fit's test rows are subjects, which its curves alone are for
hazardFit <- function(...) {
  quick(
    survival::Surv(rep_len(1:3, n), rep_len(c(1, 1, 0), n)) ~ a + b,
    data.frame(x),
    ...,
    family = "hazard.probit"
  )
}
expect_error(
  hazardFit(test = data.frame(testNA)),
  advised("keepTrees", "fit, newdata, type = \"survival\""),
  fixed = TRUE
)
expect_true(all(is.na(predict(
  hazardFit(),
  data.frame(testNA),
  type = "survival",
  na.action = na.pass
))))
bare <- "so these rows cannot be predicted. Leave them out$"
expect_error(dbarts(x, y, newX), bare)
expect_error(dbartsData(x, y, newX), bare)
# nor does a sampler asked of a fitting function
expect_error(quick(x, y, newX, samplerOnly = TRUE), bare)
expect_error(legacy(testNA, sampleronly = TRUE), bare)
quiet <- dbartsControl(n.chains = 1L, n.threads = 1L, verbose = FALSE)
sampler <- dbarts(x, y, n.trees = 3L, control = quiet)
expect_error(sampler$predict(newX), bare)
expect_error(sampler$setTestPredictor(newX), bare)
expect_error(predict(fit, newX, na.action = NULL), "'b'")
routed <- predict(fit, newX[routable, ])
expect_identical(lastNames(routed), newNames[routable])
expect_identical(predict(fit, newX[routable, ], na.action = NULL), routed)

# --- na.pass and na.exclude: positions, names and kept-row identity ---

for (type in c("ev", "ppd", "bart")) {
  for (combine in c(TRUE, FALSE)) {
    margin <- if (combine) 2L else 3L
    passed <- seeded(predict(
      fit,
      newX,
      type,
      combineChains = combine,
      na.action = na.pass
    ))
    expect_identical(lastNames(passed), newNames, info = type)
    expect_true(all(is.na(rowsOf(passed, 4L, margin))), info = type)
    expect_identical(
      rowsOf(passed, routable, margin),
      seeded(predict(fit, newX[routable, ], type, combineChains = combine)),
      info = type
    )
    excluded <- seeded(predict(
      fit,
      newX,
      type,
      combineChains = combine,
      na.action = na.exclude
    ))
    expect_identical(lastNames(excluded), newNames, info = type)
    expect_true(all(is.na(rowsOf(excluded, c(2L, 4L), margin))), info = type)
    expect_identical(
      rowsOf(excluded, complete, margin),
      seeded(predict(fit, newX[complete, ], type, combineChains = combine)),
      info = type
    )
    expect_identical(
      seeded(predict(
        fit,
        newX,
        type,
        combineChains = combine,
        na.action = na.omit
      )),
      seeded(predict(fit, newX[complete, ], type, combineChains = combine)),
      info = type
    )
  }
}
# the interval's rows are its first margin
band <- predict(fit, newX, ci.level = 0.9, na.action = na.exclude)
expect_identical(rownames(band), newNames)
expect_true(all(is.na(band[c(2L, 4L), ])))
expect_identical(
  band[complete, ],
  predict(fit, newX[complete, ], ci.level = 0.9)
)
expect_identical(
  predict(fit, newX, ci.level = 0.9, na.action = "na.omit"),
  predict(fit, newX[complete, ], ci.level = 0.9)
)
expect_null(attr(band, "na.action"))

# --- na.fail and a custom function ---

expect_error(
  predict(fit, newX, na.action = na.fail),
  "'a', 'b', which na.action = na.fail"
)
expect_identical(
  predict(fit, newX[complete, ], na.action = na.fail),
  predict(fit, newX[complete, ])
)

# --- a caller's own function ---

# it is given the predictors, and what it returns is predicted
seen <- NULL
fillHalf <- function(object, ...) {
  seen <<- object
  for (name in names(object)) {
    column <- object[[name]]
    if (is.factor(column)) {
      column[is.na(column)] <- levels(column)[1L]
    } else {
      column[is.na(column)] <- 0.5
    }
    object[[name]] <- column
  }
  object
}
filledX <- newX
filledX[is.na(newX)] <- 0.5
expect_identical(
  predict(fit, newX, na.action = fillHalf),
  predict(fit, filledX)
)
expect_identical(names(seen), c("a", "b"))
expect_identical(rownames(seen), newNames)
# with nothing missing too, as lm() calls it
expect_identical(
  predict(fit, newX[complete, ], na.action = function(object, ...) {
    object$a <- object$a + 1
    object
  }),
  predict(fit, newX[complete, ] + rep(c(1, 0), each = 4L))
)
dropIncomplete <- function(object, ...) {
  object[complete.cases(object), , drop = FALSE]
}
expect_identical(
  predict(fit, newX, na.action = dropIncomplete),
  predict(fit, newX[complete, ])
)
expect_identical(
  predict(fit, newX, na.action = function(object, ...) na.exclude(object)),
  predict(fit, newX, na.action = na.exclude)
)
# in the order returned, and what it leaves missing meets the default's refusal
expect_identical(
  predict(fit, newX, na.action = function(object, ...) object[6:5, ]),
  predict(fit, newX[6:5, ])
)
expect_error(
  predict(fit, newX, na.action = function(object, ...) object[-2L, ]),
  "'b'"
)
expect_error(
  predict(fit, newX, na.action = function(object, ...) object["a"]),
  "'na.action' must return the columns it is given, but it left out 'b'"
)
# the offset and the weights, where they have a value for each row
expect_identical(
  seeded(predict(
    fit,
    newX,
    "ppd",
    offset = c(1:5, NA),
    weights = c(NA, 1:5),
    na.action = fillHalf
  )),
  seeded(predict(
    fit,
    filledX,
    "ppd",
    offset = c(1:5, 0.5),
    weights = c(0.5, 1:5)
  ))
)
expect_identical(names(seen), c("a", "b", "(offset)", "(weights)"))

# a formula's terms, not the variables that they are made of
frame <- data.frame(
  y = y,
  u = exp(x[, "b"]),
  g = factor(rep(c("s", "t"), length.out = n)),
  o = x[, "b"] / 10,
  w = rep(1:2, length.out = n)
)
logs <- quick(y ~ log(u) + g + offset(o), frame, weights = quote(w))
newFrame <- frame[7:12, ]
newFrame$u[2L] <- -1
newFrame$g[3L] <- NA
newFrame$o[4L] <- NA
filledFrame <- newFrame
filledFrame$u[2L] <- exp(0.5)
filledFrame$g[3L] <- "s"
filledFrame$o[4L] <- 0.5
expect_equal(
  suppressWarnings(predict(logs, newFrame, na.action = fillHalf)),
  predict(logs, filledFrame),
  tolerance = 1e-14
)
expect_identical(names(seen), c("log(u)", "g", "offset(o)"))
expect_identical(
  suppressWarnings(predict(
    logs,
    newFrame,
    "ppd",
    na.action = function(object, ...) {
      seen <<- object
      object[0L, ]
    }
  )),
  predict(logs, newFrame[0L, ], "ppd")
)
expect_identical(names(seen), c("log(u)", "g", "offset(o)", "(weights)"))

# every class, its result put back on the rows by na.exclude too
frame$class <- factor(rep(c("p", "q", "r"), length.out = n))
frame$rank <- factor(frame$class, ordered = TRUE)
frame$count <- rep(0:3, length.out = n)
frame$amount <- pmax(y, 0)
frame$status <- rep(1L, n)
classes <- list(
  quick(class ~ u + g, frame),
  quick(rank ~ u + g, frame),
  quick(count ~ u + g, frame, family = "nbinom"),
  quick(amount ~ u + g, frame, family = "hurdle.lognormal"),
  quick(cbind(count, 4 - count) ~ u + g, frame, family = "logistic")
)
newFrame$u[2L] <- NA
filledFrame$u[2L] <- 0.5
for (one in classes) {
  for (type in c("ev", "ppd")) {
    expect_identical(
      seeded(predict(one, newFrame, type, na.action = fillHalf)),
      seeded(predict(one, filledFrame, type)),
      info = paste(class(one), type)
    )
    expect_identical(
      seeded(predict(
        one,
        newFrame,
        type,
        na.action = function(object, ...) na.exclude(object)
      )),
      seeded(predict(one, newFrame, type, na.action = na.exclude)),
      info = paste(class(one), type)
    )
  }
}
expect_identical(names(seen), c("u", "g", "(trials)"))
hurdle <- classes[[4L]]
expect_identical(
  predict(
    hurdle,
    newFrame,
    offset = list(zero = c(NA, 1:5), positive = c(1:5, NA)),
    na.action = fillHalf
  ),
  predict(
    hurdle,
    filledFrame,
    offset = list(zero = c(0.5, 1:5), positive = c(1:5, 0.5))
  )
)
expect_identical(
  names(seen),
  c("u", "g", "(offset.zero)", "(offset.positive)")
)

# survival curves, whose rows are subjects
for (family in c("aft", "hazard.probit")) {
  curves <- quick(
    survival::Surv(count + 1, status) ~ u + g,
    frame,
    family = family
  )
  expect_identical(
    predict(curves, newFrame, "survival", times = 1:3, na.action = fillHalf),
    predict(curves, filledFrame, "survival", times = 1:3),
    info = family
  )
  expect_identical(names(seen), c("u", "g"))
}

# at() changes the rows of each setting, all of which are to come back
expect_equal(
  predict(
    classes[[3L]],
    at(data = newFrame, g = list("s", "t")),
    na.action = function(object, ...) {
      object$u[is.na(object$u)] <- 0.5
      object
    }
  ),
  predict(classes[[3L]], at(data = filledFrame, g = list("s", "t"))),
  tolerance = 1e-10
)
expect_error(
  predict(
    classes[[3L]],
    at(data = newFrame, g = "s"),
    na.action = dropIncomplete
  ),
  "use na.action = na.pass"
)

# with no newdata, the offset and the weights are all there is to answer
trainOffset <- replace(rep(0, n), 3L, NA)
expect_identical(
  predict(fit, offset = trainOffset, na.action = fillHalf),
  predict(fit, offset = replace(trainOffset, 3L, 0.5))
)
expect_identical(names(seen), "(offset)")
expect_identical(
  predict(fit, offset = trainOffset, na.action = function(object, ...) {
    object[c(5L, 1L), , drop = FALSE]
  }),
  predict(fit, offset = trainOffset, na.action = na.omit)[, c(4L, 1L)]
)
expect_identical(
  predict(
    hurdle,
    offset = list(zero = trainOffset, positive = 1),
    na.action = fillHalf
  ),
  predict(
    hurdle,
    offset = list(zero = replace(trainOffset, 3L, 0.5), positive = 1)
  )
)

# --- an rbart_vi fit ---

grouped <- data.frame(frame[7:n, ], id = rep_len(letters[1:4], n - 6L))
fitGrouped <- function(...) {
  suppressWarnings(rbart_vi(
    y ~ u + g,
    grouped,
    ...,
    group.by = id,
    n.samples = 6L,
    n.burn = 4L,
    n.thin = 1L,
    n.trees = 3L,
    n.threads = 1L,
    verbose = FALSE
  ))
}
expect_error(
  fitGrouped(test = newFrame, group.by.test = rep("a", 6L), n.chains = 1L),
  advised("keepTrees", "fit, newdata, group.by"),
  fixed = TRUE
)
newGroups <- c("a", "b", "c", "zz", NA, "d")
fullGroups <- replace(newGroups, 5L, "a")
for (n.chains in 1:2) {
  effects <- fitGrouped(n.chains = n.chains, keepTrees = TRUE)
  for (type in c("ev", "ppd", "bart")) {
    result <- function(rows, groups, ...) {
      suppressWarnings(seeded(predict(effects, rows, groups, type = type, ...)))
    }
    info <- paste(n.chains, type)
    expect_error(result(newFrame, fullGroups), "use na.action = na.pass")
    # row 4 misses an 'o' that the fit does not read; the plain component
    # reads no group
    kept <- if (type == "bart") c(1L, 4L, 5L, 6L) else c(1L, 4L, 6L)
    omitted <- result(newFrame, newGroups, na.action = na.omit)
    expect_identical(
      omitted,
      result(newFrame[kept, ], newGroups[kept]),
      info = info
    )
    for (action in list(na.pass, na.exclude)) {
      padded <- result(newFrame, newGroups, na.action = action)
      expect_equal(dim(padded), c(n.chains * 6L, 6L), info = info)
      expect_true(all(is.na(padded[, -kept])), info = info)
      expect_identical(
        c(padded[, kept]),
        c(omitted),
        info = info
      )
      expect_identical(attr(padded, "ranef"), attr(omitted, "ranef"))
    }
    expect_identical(
      result(newFrame, fullGroups, na.action = fillHalf),
      result(filledFrame, fullGroups),
      info = info
    )
    expect_identical(names(seen), c("u", "g", "(group.by)"))
    expect_identical(
      result(newFrame, newGroups, na.action = dropIncomplete),
      result(newFrame[c(1L, 4L, 6L), ], newGroups[c(1L, 4L, 6L)]),
      info = info
    )
  }
  expect_error(
    predict(effects, filledFrame, newGroups),
    "'group.by' has missing values"
  )
  # a new group on a row that is left out draws no effect
  expect_silent(predict(
    effects,
    newFrame[c(1L, 2L), ],
    c("a", "zz"),
    na.action = na.omit
  ))
  expect_identical(
    dim(predict(effects, newFrame[2L, ], "a", na.action = na.omit)),
    c(n.chains * 6L, 0L)
  )
}

# --- no surviving row, and zero-row newdata ---

seedState <- function() {
  if (exists(".Random.seed", globalenv())) {
    get(".Random.seed", globalenv())
  }
}
for (hadSeed in c(TRUE, FALSE)) {
  if (hadSeed) {
    set.seed(9)
  } else if (exists(".Random.seed", globalenv())) {
    rm(".Random.seed", envir = globalenv())
  }
  before <- seedState()
  omitted <- predict(fit, newX[4L, , drop = FALSE], "ppd", na.action = na.omit)
  expect_identical(dim(omitted), c(16L, 0L))
  padded <- predict(
    fit,
    newX[c(2L, 4L), ],
    "ppd",
    combineChains = FALSE,
    na.action = na.exclude
  )
  expect_identical(dim(padded), c(2L, 8L, 2L))
  expect_identical(lastNames(padded), newNames[c(2L, 4L)])
  expect_true(all(is.na(padded)))
  empty <- predict(fit, newX[0L, ], ci.level = 0.9)
  expect_identical(dim(empty), c(0L, 3L))
  expect_identical(seedState(), before, info = hadSeed)
}
expect_identical(dim(predict(fit, newX[0L, ], "bart")), c(16L, 0L))

# --- per-row channels ---

expect_identical(
  predict(fit, newX, offset = 0.5, na.action = na.omit),
  predict(fit, newX[complete, ], offset = 0.5)
)
offsetNew <- seq_len(6L) / 10
expect_identical(
  predict(fit, newX, offset = offsetNew, na.action = na.omit),
  predict(fit, newX[complete, ], offset = offsetNew[complete])
)
expect_error(
  predict(fit, newX, offset = 1:3, na.action = na.omit),
  "'offset' must have the same number of rows"
)
expect_identical(
  seeded(predict(fit, newX, "ppd", weights = 1:6, na.action = na.omit)),
  seeded(predict(fit, newX[complete, ], "ppd", weights = (1:6)[complete]))
)
expect_error(
  predict(fit, newX[complete, ], offset = c(0.1, NA, 0.2, 0.3)),
  "'offset' has missing values"
)
expect_error(
  predict(fit, newX[complete, ], "ppd", weights = c(1, 1, NA, 1)),
  "'weights' has missing values"
)
# a lone NA would recycle to all-NA rows, or on one row read as no offset:
# refused the same way, even when no row survives na.action
expect_error(
  predict(fit, newX[complete, ], offset = NA),
  "'offset' has missing values"
)
# a named-vector newdata is one row matched by name, refused the same way
expect_error(
  predict(fit, newX[1L, ], offset = NA_real_),
  "'offset' has missing values"
)
expect_error(
  predict(fit, newX[4L, ], offset = NA, na.action = na.omit),
  "'offset' has missing values"
)
expect_error(
  predict(fit, newX[complete, ], "ppd", weights = NA),
  "'weights' has missing values"
)

# a missing per-row offset or weight marks its row incomplete, exactly as a
# missing predictor does (dec-A89), so it joins the same union: na.omit and
# na.exclude drop every row with ANY missing predictor (routable or not,
# 'complete's rule) or a missing channel; na.pass drops only the unroutable
# ones (row 4) or a missing channel, keeping a routable predictor NA (row 2)
offsetNA <- c(0.1, 0.2, 0.3, 0.4, 0.5, NA) # row 6, otherwise complete
keptOmit <- c(1L, 3L, 5L) # 'complete' minus the offset's own NA row
keptPass <- c(1L, 2L, 3L, 5L) # 'routable' minus the offset's own NA row
expect_identical(
  predict(fit, newX, offset = offsetNA, na.action = na.omit),
  predict(fit, newX[keptOmit, ], offset = offsetNA[keptOmit])
)
excludedOffset <- predict(fit, newX, offset = offsetNA, na.action = na.exclude)
expect_true(all(is.na(excludedOffset[, c(2L, 4L, 6L)])))
expect_identical(
  excludedOffset[, keptOmit],
  predict(fit, newX[keptOmit, ], offset = offsetNA[keptOmit])
)
passedOffset <- predict(fit, newX, offset = offsetNA, na.action = na.pass)
expect_true(all(is.na(passedOffset[, c(4L, 6L)])))
expect_identical(
  passedOffset[, keptPass],
  predict(fit, newX[keptPass, ], offset = offsetNA[keptPass])
)
weightsNA <- c(1, 1, 1, 1, NA, 1) # row 5, otherwise complete
keptOmitWeights <- c(1L, 3L, 6L) # 'complete' minus the weights' own NA row
expect_identical(
  seeded(predict(fit, newX, "ppd", weights = weightsNA, na.action = na.omit)),
  seeded(predict(
    fit,
    newX[keptOmitWeights, ],
    "ppd",
    weights = weightsNA[keptOmitWeights]
  ))
)
expect_error(
  predict(
    fit,
    newX[complete, ],
    offset = c(0.1, NA, 0.3, 0.4),
    na.action = na.fail
  ),
  "'offset' has missing values, which na.action = na.fail refuses"
)
expect_error(
  predict(fit, newX, offset = offsetNA, na.action = na.fail),
  "'a', 'b'; 'offset' has missing values, which na.action = na.fail"
)
# two channels join with "and" and take the plural, predictors absent
expect_error(
  predict(
    fit,
    newX[complete, ],
    "ppd",
    offset = c(0.1, NA, 0.3, 0.4),
    weights = c(1, 1, NA, 1),
    na.action = na.fail
  ),
  "'offset' and 'weights' have missing values, which na.action = na.fail",
  fixed = TRUE
)

# --- a positional newdata is read in the fit's order with no message ---

countWarnings <- function(expr) {
  count <- 0L
  withCallingHandlers(
    expr,
    warning = function(w) {
      count <<- count + grepl("by position", conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  count
}
expect_identical(
  countWarnings(predict(fit, unname(newX), na.action = na.exclude)),
  0L
)

# --- a formula fit with a factor, and the unseen-level fix ---

df <- data.frame(
  y = y,
  a = x[, "a"],
  b = x[, "b"],
  g = factor(rep(c("u", "v", "w"), length.out = n)),
  row.names = trainNames
)
fitF <- quick(y ~ a + b + g, df)
newDf <- data.frame(newX, g = factor(c("u", "v", "w", "u", NA, "v")))
expect_identical(
  predict(fitF, newDf, na.action = na.omit),
  predict(fitF, newDf[c(1L, 3L, 6L), ])
)
passedF <- predict(fitF, newDf, na.action = na.pass)
expect_true(all(is.na(passedF[, c(4L, 5L)])))
# an unseen level is refused, even beside a missing value in its column
unseen <- newDf
unseen$g <- factor(c("u", "z", "w", "u", NA, "v"))
expect_error(
  predict(fitF, unseen, na.action = na.pass),
  "factor 'g' in 'newdata' has a level not present in the training data: 'z'"
)
# and in a container coded on its own level table
expect_error(
  predict(
    fitF,
    dbarts:::makeCategoricalModelMatrix(unseen[c("a", "b", "g")]),
    na.action = na.pass
  ),
  "factor 'g' in 'newdata' has a level not present in the training data: 'z'"
)

# --- sparse newdata ---

if (requireNamespace("Matrix", quietly = TRUE)) {
  xSparse <- Matrix::Matrix(x, sparse = TRUE)
  fitS <- quick(xSparse, y)
  newSparse <- Matrix::Matrix(newX, sparse = TRUE)
  passedS <- predict(fitS, newSparse, na.action = na.pass)
  expect_identical(lastNames(passedS), newNames)
  expect_true(all(is.na(passedS[, 4L])))
  expect_identical(
    passedS[, routable],
    predict(fitS, newSparse[routable, ])
  )
}

# --- the amplitude arms ---

z <- rep(c(0, 1), length.out = n)
dfZ <- data.frame(y = y + z, a = x[, "a"], b = x[, "b"], z = z)
fitZ <- quick(y ~ a + b + forest(a + b, basis = ~z), dfZ)
newZ <- data.frame(newX, z = rep(c(1, 0), 3L))
forestPad <- predict(fitZ, newZ, "forest", na.action = na.exclude)
expect_identical(dimnames(forestPad)[[2L]], newNames)
expect_true(all(is.na(forestPad[, c(2L, 4L), ])))
expect_identical(
  forestPad[, complete, , drop = FALSE],
  predict(fitZ, newZ[complete, ], "forest")
)
blendPad <- predict(fitZ, newZ, "bart", na.action = na.exclude)
expect_identical(
  blendPad[, complete],
  predict(fitZ, newZ[complete, ], "bart")
)
# a caller's own bases are checked against newdata, then cut to the kept rows
basesZ <- list(NULL, newZ$z)
expect_identical(
  predict(fitZ, newZ, "bart", bases = basesZ, na.action = na.omit),
  predict(fitZ, newZ[complete, ], "bart", bases = list(NULL, newZ$z[complete]))
)
expect_identical(
  dim(predict(fitZ, newZ[4L, ], "bart", na.action = na.omit)),
  c(16L, 0L)
)

# --- the other classes ---

category <- factor(rep(c("u", "v", "w"), length.out = n))
fitM <- quick(x, category, family = "multinomial")
for (type in c("ev", "ppd")) {
  margin <- if (type == "ev") 2L else 2L
  excludedM <- seeded(predict(fitM, newX, type, na.action = na.exclude))
  expect_identical(dimnames(excludedM)[[2L]], newNames)
  expect_identical(
    rowsOf(excludedM, complete, margin),
    seeded(predict(fitM, newX[complete, ], type)),
    info = type
  )
}
classM <- predict(fitM, newX, "class", na.action = na.exclude)
expect_identical(names(classM), newNames)
expect_true(all(is.na(classM[c(2L, 4L)])))
expect_identical(levels(classM), levels(category))
bandM <- predict(fitM, newX, ci.level = 0.9, na.action = na.exclude)
expect_identical(dimnames(bandM)[[1L]], newNames)
expect_identical(dim(predict(fitM, newX[0L, ])), c(16L, 0L, 3L))
expect_error(
  predict(fitM, newX[complete, ], offset = NA),
  "'offset' has missing values"
)
# an n x K category offset's own missing row joins the incomplete set too
offsetMatNA <- matrix(0, 6L, 3L)
offsetMatNA[5L, ] <- NA
keptOmitM <- c(1L, 3L, 6L) # 'complete' minus the offset's own NA row
expect_identical(
  predict(fitM, newX, offset = offsetMatNA, na.action = na.omit),
  predict(fitM, newX[keptOmitM, ], offset = offsetMatNA[keptOmitM, ])
)
# a single missing cell in an offset row is enough to mark the row
# incomplete, not just a row that is entirely NA
offsetMatOneCell <- matrix(0, 6L, 3L)
offsetMatOneCell[5L, 2L] <- NA
expect_identical(
  predict(fitM, newX, offset = offsetMatOneCell, na.action = na.omit),
  predict(fitM, newX[keptOmitM, ], offset = offsetMatOneCell[keptOmitM, ])
)

fitO <- quick(x, factor(category, ordered = TRUE), family = "ordinal")
expect_identical(
  predict(fitO, newX, "bart", na.action = na.omit),
  predict(fitO, newX[complete, ], "bart")
)
classO <- predict(fitO, newX, "class", na.action = na.pass)
expect_true(is.na(classO[[4L]]))
expect_identical(classO[-4L], predict(fitO, newX[-4L, ], "class"))
expect_identical(
  seeded(predict(fitO, newX, "ppd", na.action = na.exclude))[, complete],
  seeded(predict(fitO, newX[complete, ], "ppd"))
)

counts <- rpois(n, 3)
fitN <- quick(x, counts, family = "nbinom")
ppdN <- seeded(predict(fitN, newX, "ppd", na.action = na.exclude))
expect_true(is.integer(ppdN) || is.double(ppdN))
expect_true(all(is.na(ppdN[, c(2L, 4L)])))
expect_identical(
  ppdN[, complete],
  seeded(predict(fitN, newX[complete, ], "ppd"))
)
expect_identical(
  predict(fitN, newX, offset = offsetNew, na.action = na.omit),
  predict(fitN, newX[complete, ], offset = offsetNew[complete])
)
# a genuinely missing value in the offset vector itself, not just a row
# na.omit already drops for the predictors
expect_identical(
  predict(fitN, newX, offset = offsetNA, na.action = na.omit),
  predict(fitN, newX[keptOmit, ], offset = offsetNA[keptOmit])
)

positive <- ifelse(seq_len(n) %% 3L == 0L, 0, exp(y))
fitH <- quick(x, positive, family = "hurdle.lognormal")
expect_error(predict(fitH, newX), "'b'")
ppdH <- seeded(predict(fitH, newX, "ppd", na.action = na.exclude))
expect_identical(lastNames(ppdH), newNames)
expect_identical(
  ppdH[, complete],
  seeded(predict(fitH, newX[complete, ], "ppd"))
)
expect_identical(
  countWarnings(predict(fitH, unname(newX), na.action = na.omit)),
  0L
)
expect_identical(dim(predict(fitH, newX[0L, ])), c(16L, 0L))

# --- type = "survival" ---

if (requireNamespace("survival", quietly = TRUE)) {
  time <- rexp(n, 1)
  status <- rep(c(1, 1, 0), length.out = n)
  fitA <- quick(x, survival::Surv(time, status), family = "aft")
  expect_error(predict(fitA, newX, type = "survival", times = 1), "'b'")
  survA <- predict(
    fitA,
    newX,
    type = "survival",
    times = c(0.5, 1),
    na.action = na.pass
  )
  expect_identical(lastNames(survA), newNames)
  expect_true(all(is.na(survA[,, 4L])))
  expect_identical(
    survA[,, routable],
    predict(fitA, newX[routable, ], type = "survival", times = c(0.5, 1))
  )
  expect_identical(
    dim(predict(fitA, newX[0L, ], type = "survival", times = 1)),
    c(16L, 1L, 0L)
  )

  hazardTime <- rep(c(2.5, 0.5, 1.5), length.out = n)
  fitZH <- quick(
    x,
    survival::Surv(hazardTime, status),
    family = quote(hazard(breaks = c(0, 1, 2, 3)))
  )
  expect_error(predict(fitZH, newX, type = "survival"), "'b'")
  survZ <- predict(fitZH, newX, type = "survival", na.action = na.exclude)
  expect_identical(lastNames(survZ), newNames)
  expect_true(all(is.na(survZ[,, c(2L, 4L)])))
  # every period of the same subjects goes down a tree at once where none is
  # left out, which moves the rounding
  expect_equal(
    survZ[,, complete],
    predict(fitZH, newX[complete, ], type = "survival"),
    tolerance = 1e-10
  )
  expect_equal(
    predict(fitZH, newX, type = "survival", na.action = na.omit),
    predict(fitZH, newX[complete, ], type = "survival"),
    tolerance = 1e-10
  )
  emptyZ <- predict(
    fitZH,
    newX[4L, , drop = FALSE],
    type = "survival",
    na.action = na.exclude
  )
  expect_identical(dim(emptyZ), c(16L, 3L, 1L))
  expect_true(all(is.na(emptyZ)))

  # fit time: a formula-path hazard fit restates its subject-level record
  # over the person-period rows the dropped subject had, as the matrix path,
  # which expands first, records them
  hazardX <- x[7:12, ]
  hazardX[4L, "b"] <- NA
  hazardFrame <- data.frame(
    time = hazardTime[1:6],
    status = status[1:6],
    a = hazardX[, "a"],
    b = hazardX[, "b"],
    row.names = rownames(hazardX)
  )
  for (action in list(na.exclude, na.omit)) {
    fitMatrix <- quick(
      hazardX,
      survival::Surv(hazardTime[1:6], status[1:6]),
      na.action = action,
      family = quote(hazard(breaks = c(0, 1, 2, 3)))
    )
    fitFormula <- quick(
      survival::Surv(time, status) ~ a + b,
      hazardFrame,
      na.action = action,
      family = quote(hazard(breaks = c(0, 1, 2, 3)))
    )
    expect_identical(fitFormula$na.action, fitMatrix$na.action)
    expect_identical(fitFormula$row.names.train, fitMatrix$row.names.train)
    expect_identical(names(fitted(fitFormula)), names(fitted(fitMatrix)))
  }
  expect_identical(names(fitMatrix$na.action), c("r10", "r10.1", "r10.2"))

  # the default grid comes from the kept subjects on both paths: the dropped
  # subject's time, the only 3.5, adds no period
  hazardFrame$time[4L] <- 3.5
  fitMatrix <- quick(
    hazardX,
    survival::Surv(hazardFrame$time, status[1:6]),
    na.action = na.exclude,
    family = "hazard"
  )
  fitFormula <- quick(
    survival::Surv(time, status) ~ a + b,
    hazardFrame,
    na.action = na.exclude,
    family = "hazard"
  )
  expect_identical(fitMatrix$periods, c(0.5, 1.5, 2.5))
  expect_identical(fitFormula$periods, fitMatrix$periods)
  expect_identical(fitFormula$na.action, fitMatrix$na.action)
  expect_identical(names(fitted(fitFormula)), names(fitted(fitMatrix)))
}
