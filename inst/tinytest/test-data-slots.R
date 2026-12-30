# What only the package reads of a data object, a model or a control is a
# declared slot of it: the object carries no other attribute, and neither does
# what its slots hold, but for the short list here. And each such slot survives
# a copy, a save and reload, $setData() with the sampler's own data and a new
# sampler made on them, with the same draws after.

n <- 60L
set.seed(4)
d <- data.frame(
  y = rnorm(n),
  x1 = rnorm(n),
  x2 = runif(n),
  f = factor(sample(letters[1:3], n, TRUE)),
  o = factor(sample(letters[1:3], n, TRUE), ordered = TRUE),
  w = runif(n) + 0.5,
  off = rnorm(n) / 10,
  time = rexp(n) + 0.1,
  period = sample(1:4, n, TRUE),
  event = rep(0:1, length.out = n)
)
d$sp <- Matrix::rsparsematrix(n, 1L, 0.3)
d$M <- matrix(rnorm(2L * n), n)
X <- cbind(a = d$x1, b = d$x2)
Xs <- Matrix::Matrix(X * (X > 0.5), sparse = TRUE)
counts <- t(rmultinom(n, 3L, c(a = 0.2, b = 0.3, c = 0.5)))
wide <- data.frame(
  y = rnorm(300L),
  g = factor(rep(1:150, 2L)),
  z = rnorm(300L)
)
ctl <- dbarts::dbartsControl(
  n.samples = 4L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
make <- function(...) {
  suppressMessages(dbarts::dbarts(
    ...,
    control = ctl,
    n.trees = 4L,
    seed = 11L
  ))
}
full <- y ~
  x1 + f + o + poly(x2, 2) + splines::ns(x1, df = 3) + scale(x2) + M + sp
surv <- survival::Surv(time, event) ~ x1 + poly(x2, 2)

objects <- list(
  matrix = dbarts::dbartsData(X, d$y),
  "matrix, test, cuts" = dbarts::dbartsData(
    X,
    d$y,
    X[1:5, ],
    weights = d$w,
    offset = d$off,
    offset.test = 0,
    n.cuts = 7L,
    useQuantiles = TRUE
  ),
  "cuts alone" = dbarts::dbartsData(X, d$y, n.cuts = 7L, useQuantiles = TRUE),
  sparse = dbarts::dbartsData(Xs, d$y),
  counts = dbarts::dbartsData(X, counts = counts),
  frame = dbarts::dbartsData(full, d, d[1:7, ], weights = w, offset = off),
  "frame, not kept" = dbarts::dbartsData(
    full,
    d,
    d[1:7, ],
    weights = w,
    offset = off,
    keep.data = FALSE
  ),
  indicators = dbarts::dbartsData(
    y ~ x1 + f,
    d,
    factors = "indicators",
    keep.data = FALSE
  ),
  "sparse indicators" = dbarts::dbartsData(
    y ~ g + z,
    wide,
    factors = "indicators",
    keep.data = FALSE
  ),
  Surv = dbarts::dbartsData(surv, d),
  "Surv, not kept" = dbarts::dbartsData(surv, d, keep.data = FALSE)
)
samplers <- list(
  matrix = make(
    X,
    d$y,
    X[1:5, ],
    weights = d$w,
    offset = d$off,
    offset.test = 0,
    n.cuts = 5L
  ),
  "cuts alone" = make(objects[["cuts alone"]]),
  sparse = make(Xs, d$y),
  frame = make(full, d, d[1:7, ], weights = w, offset = off),
  indicators = make(y ~ x1 + f, d, factors = "indicators"),
  "sparse indicators" = make(y ~ g + z, wide, factors = "indicators"),
  quantiles = make(y ~ x1, d, useQuantiles = TRUE),
  probit = make(event ~ x1 + x2, d),
  aft = make(surv, d),
  "aft matrix" = make(X, survival::Surv(d$time, d$event)),
  hazard = make(
    survival::Surv(period, event) ~ x1 + poly(x2, 2),
    d,
    offset = off,
    family = "hazard"
  ),
  ordinal = make(o ~ x1 + x2, d, family = "ordinal"),
  counts = make(X, counts, family = "multinomial"),
  forests = make(
    y ~ x1 + x2 + f,
    d,
    forests = list(
      mu = forest(),
      tau = forest(basis = event),
      groups = forest(basis = factor(event))
    )
  ),
  mask = make(y ~ x1 + x2, d)
)
invisible(samplers$mask$setActiveRows(d$event))

# --- no attribute outside this list --------------------------------------------
# R's own, which any value may have
structural <- c("names", "dim", "dimnames", "class", "levels", "row.names")
# the coding record: what reads new rows as the training rows were read, on a
# matrix or container of predictors
coding <- c(
  "term.labels",
  "terms",
  "factor.levels",
  "varTypes",
  "drop",
  "indicator.levels"
)
# and all that s$data@x, which stands for one, keeps of it
standIn <- c("term.labels", "drop")
# what poly(), ns() and scale() record on the column they make
terms <- c(
  "coefs",
  "degree",
  "knots",
  "Boundary.knots",
  "intercept",
  "scaled:center",
  "scaled:scale"
)
allowedAt <- function(path, xAllows) {
  c(
    structural,
    if (identical(path, "x")) xAllows,
    if (grepl("^(x\\.test|build\\$coding\\$x)$", path)) coding,
    if (grepl("^cutPoints\\$", path)) "mass",
    if (grepl("^model\\.frame\\$", path)) terms
  )
}
unlisted <- function(value, path, xAllows) {
  # a prior or a forest's record inside a model
  if (isS4(value) && identical(attr(class(value), "package"), "dbarts")) {
    found <- strays(value)
    return(if (length(found) > 0L) paste0(path, "@", found) else character())
  }
  # a formula's, a terms object's and a Matrix's attributes are their own
  if (
    is.null(value) ||
      is.environment(value) ||
      is.function(value) ||
      is.language(value) ||
      isS4(value)
  ) {
    return(character())
  }
  held <- attributes(value)
  own <- setdiff(names(held), allowedAt(path, xAllows))
  found <- if (length(own) > 0L) paste0(path, "@", own)
  if (is.list(value)) {
    value <- unclass(value)
    labels <- names(value)
    if (is.null(labels)) {
      labels <- seq_along(value)
    }
    for (i in seq_along(value)) {
      found <- c(
        found,
        unlisted(value[[i]], paste0(path, "$", labels[i]), xAllows)
      )
    }
  }
  as.character(found)
}
strays <- function(object, xAllows = coding) {
  slots <- methods::slotNames(object)
  loose <- setdiff(names(attributes(object)), c("class", slots))
  held <- lapply(slots, function(name) {
    unlisted(methods::slot(object, name), name, xAllows)
  })
  c(loose, unlist(held))
}
for (shape in names(objects)) {
  expect_identical(strays(objects[[shape]]), character(), info = shape)
}
for (shape in names(samplers)) {
  s <- samplers[[shape]]
  expect_identical(strays(s$data, standIn), character(), info = shape)
  expect_identical(strays(s$dataHeld, standIn), character(), info = shape)
  expect_identical(strays(s$copy()$data, standIn), character(), info = shape)
}
# a fit's: the two parts of a hurdle fit, and a fit with varying intercepts
fitted <- function(fitter, ...) {
  suppressMessages(fitter(
    ...,
    n.samples = 3L,
    n.burn = 1L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 4L,
    verbose = FALSE,
    keepTrees = TRUE
  ))
}
d$amount <- ifelse(d$event == 1L, exp(d$y), 0)
hurdle <- fitted(
  dbarts::bart,
  amount ~ x1 + poly(x2, 2),
  d,
  family = "hurdle.lognormal",
  offset = off
)
varying <- fitted(
  dbarts::rbart_vi,
  y ~ x1 + poly(x2, 2),
  d,
  group.by = f,
  n.thin = 1L
)
fits <- list(zero = hurdle$zero, positive = hurdle$positive, varying = varying)
for (part in names(fits)) {
  fit <- fits[[part]]$fit
  for (sampler in if (is.list(fit)) fit else list(fit)) {
    expect_identical(strays(sampler$data, standIn), character(), info = part)
  }
}
expect_identical(names(hurdle$zero$fit$data@term.templates), "poly(x2, 2)")
expect_identical(hurdle$positive$fit$data@written$offset$text, "off")
expect_null(hurdle$zero$fit$data@written$offset)

# the walk finds one put on the object, on a slot's value and inside one
stray <- objects[["frame, not kept"]]
attr(stray, "loose") <- 1
attr(stray@x, "layout") <- list()
attr(stray@written$offset, "mark") <- TRUE
expect_identical(strays(stray), c("loose", "x@layout", "written$offset@mark"))

# --- s$data@x carries what code written for 0.9-34 reads, and no more ---------
# 0.9-34's x was a matrix, so it had dim and dimnames; the stand-in has a class
old <- data.frame(
  u = d$x1,
  f = factor(d$f, levels = c("a", "b", "c", "none")),
  constant = 1,
  flag = d$event == 1L
)
oldFits <- list(
  "data frame" = old,
  matrix = dbarts::makeModelMatrixFromDataFrame(old)
)
for (from in names(oldFits)) {
  fit <- dbarts::bartBT(
    oldFits[[from]],
    d$y,
    ntree = 4L,
    ndpost = 4L,
    nskip = 1L,
    keeptrees = TRUE,
    verbose = FALSE
  )
  expect_identical(
    sort(names(attributes(fit$fit$data@x))),
    c("class", "drop", "term.labels"),
    info = from
  )
  # embarcadero's line, by which it finds the predictors the design kept
  expect_identical(
    names(which(unlist(attr(fit$fit$data@x, "drop")) == FALSE)),
    c("u", "f4", "flag"),
    info = from
  )
  expect_identical(
    attr(fit$fit$data@x, "term.labels"),
    c("u", "f", "constant", "flag"),
    info = from
  )
}
# a design that leaves factors whole drops no column and has no such record,
# and a plain matrix has neither
expect_identical(
  sort(names(attributes(samplers$frame$data@x))),
  c("class", "term.labels")
)
expect_identical(names(attributes(samplers$matrix$data@x)), "class")

# the rest answers from where it moved, a new matrix of predictors pending or
# not, and the predictors made for the engine carry all of it as the object's
# own do
recorded <- function(data, which) dbarts:::predictorAttr(data, which)
for (shape in c("frame, not kept", "indicators", "sparse indicators")) {
  object <- objects[[shape]]
  held <- make(object)$data
  expect_identical(
    attributes(dbarts:::dataPredictors(held))[coding],
    attributes(object@x)[coding],
    info = shape
  )
  for (name in setdiff(coding, "varTypes")) {
    expect_identical(
      recorded(held, name),
      attr(object@x, name, exact = TRUE),
      info = paste(shape, name)
    )
  }
}
pending <- make(y ~ x1 + f + o, d)
before <- recorded(pending$data, "factor.levels")
expect_identical(before, list(NULL, levels(d$f), levels(d$o)))
invisible(pending$setPredictor(d[60:1, c("x1", "f", "o")]))
expect_false(is.null(pending$dataHeld@pending$whole))
expect_identical(recorded(pending$dataHeld, "factor.levels"), before)
expect_identical(model.frame(pending$data)$f, d$f[60:1])
# and the frame holds the new codes as the factor again, not as numbers
expect_identical(pending$data@model.frame$f, d$f[60:1])
# a matrix of codes written by hand is held whole, and its levels are read
# where any other design's are: a plot of its trees, partial dependence and the
# joint row-by-row update take its labels, as $setPredictor() does
codes <- cbind(x1 = d$x1, f = as.integer(d$f) - 1)
attr(codes, "varTypes") <- 0:1
attr(codes, "factor.levels") <- list(NULL, levels(d$f))
byHand <- dbarts:::withCodedPredictors(make(codes, d$y))
expect_identical(
  recorded(byHand$data, "factor.levels"),
  list(NULL, levels(d$f))
)
expect_error(
  dbarts::updatePredictorPerObservationJointly(list(byHand), codes[, 2L], "f"),
  "column 'f' is categorical",
  fixed = TRUE
)
expect_identical(
  length(dbarts::updatePredictorPerObservationJointly(list(byHand), d$f, "f")),
  n
)

# --- the records are where they are said to be ---------------------------------
block <- objects[["frame, not kept"]]
expect_identical(
  names(block@term.templates),
  c("poly(x2, 2)", "splines::ns(x1, df = 3)", "scale(x2)", "M", "o")
)
expect_identical(samplers$frame$data@term.templates, block@term.templates)
expect_null(objects$frame@term.templates)
expect_identical(block@written$offset$text, "off")
expect_identical(block@written$weights$formula[[2L]], quote(w))
expect_identical(samplers$frame$data@written$offset, block@written$offset)
expect_identical(samplers$frame$data@written$weights, block@written$weights)
expect_identical(objects[["matrix, test, cuts"]]@written$n.cuts, 7L)
expect_null(samplers$matrix$data@written$n.cuts)
expect_identical(samplers$frame$data@written$useQuantiles, NA)
expect_null(samplers$quantiles$data@written$useQuantiles)
# with nothing in it the slot is NULL, the one count a sampler has read among
# them, and a fit saved by 0.9-x, whose data have no such slot, reads NULL
expect_null(objects$matrix@written)
expect_identical(objects[["cuts alone"]]@written, list(n.cuts = 7L))
expect_null(samplers[["cuts alone"]]$data@written)
given <- make(X, d$y, useQuantiles = TRUE)
invisible(given$setData(objects[["cuts alone"]]))
expect_null(given$data@written)
unwritten <- dbarts:::stateDataRule(make(X, d$y)$data, FALSE)
expect_null(unwritten@written)
older <- objects[["frame, not kept"]]
attr(older, "written") <- NULL
expect_false(methods::.hasSlot(older, "written"))
expect_null(dbarts:::dataWritten(older, "offset"))
expect_true(objects[["sparse indicators"]]@sparse.from.indicators)
expect_true(samplers[["sparse indicators"]]$data@sparse.from.indicators)
expect_false(objects$indicators@sparse.from.indicators)
expect_false(samplers$sparse$data@sparse.from.indicators)
expect_identical(
  objects[["Surv, not kept"]]@survival,
  list(status = as.double(d$event), time = d$time)
)
expect_null(objects$Surv@survival)
expect_null(samplers$aft$data@survival)
# a fit of the object, as it is and reloaded, is the fit of the formula
timesFit <- make(surv, d)$run()
for (shape in c("Surv", "Surv, not kept")) {
  object <- objects[[shape]]
  reloaded <- unserialize(serialize(object, NULL))
  expect_identical(reloaded@survival, object@survival, info = shape)
  expect_identical(make(object)$run(), timesFit, info = shape)
  expect_identical(make(reloaded)$run(), timesFit, info = shape)
}
for (shape in c("aft", "aft matrix")) {
  expect_identical(
    model.frame(samplers[[shape]]$data)[[1L]],
    survival::Surv(d$time, d$event),
    info = shape
  )
}
expect_true(samplers$ordinal$data@ordinal.codes)
expect_false(samplers$frame$data@ordinal.codes)
for (shape in names(samplers)) {
  expect_false(is.null(samplers[[shape]]$data@layout), info = shape)
}

# --- they survive a copy, a save, $setData() and a new sampler -----------------
records <- c(
  "layout",
  "term.templates",
  "sparse.from.indicators",
  "survival",
  "ordinal.codes",
  "written"
)
recordsOf <- function(data) {
  sapply(records, function(name) methods::slot(data, name), simplify = FALSE)
}
expectRecords <- function(after, before, info) {
  for (name in records) {
    expect_identical(after[[name]], before[[name]], info = paste(info, name))
  }
}
# $setData() is refused on these: what they fix at creation it cannot replace
refusesData <- c("aft", "aft matrix", "forests")
samplers[["frame, dense"]] <- make(
  update(full, . ~ . - sp),
  d,
  d[1:7, ],
  weights = w,
  offset = off
)
for (shape in names(samplers)) {
  s <- samplers[[shape]]
  before <- recordsOf(s$data)
  # the terms of each keep the functions they call in an environment of their own
  frame <- model.frame(s$data)
  made <- methods::new("dbartsSampler", s$control, s$model, s$data)
  expectRecords(recordsOf(made$data), before, paste(shape, "new"))
  expect_equal(
    model.frame(made$data),
    frame,
    tolerance = 0,
    info = paste(shape, "new")
  )
  draws <- s$run()
  # rows turned off after creation are off at the new sampler's
  if (shape != "mask") {
    expect_identical(made$run(), draws, info = paste(shape, "new"))
  }

  invisible(s$state)
  reloaded <- unserialize(serialize(s, NULL))
  ways <- list(copy = s$copy(), "save and reload" = reloaded)
  # both start at the state, whose residuals are summed again; the sampler
  # itself goes on from its own, equal but for rounding
  draws <- ways$copy$run()
  expect_identical(reloaded$run(), draws, info = shape)
  expect_equal(s$run(), draws, info = shape)
  # read after the run, which is what rebuilds a reloaded sampler
  for (way in names(ways)) {
    info <- paste(shape, way)
    expectRecords(recordsOf(ways[[way]]$data), before, info)
    expect_equal(
      model.frame(ways[[way]]$data),
      frame,
      tolerance = 0,
      info = info
    )
  }

  if (shape %in% refusesData) {
    expect_error(
      s$setData(s$data),
      "fix the censoring|carries forest amplitudes",
      info = shape
    )
    next
  }
  # the trees are drawn anew over the data, so beside the same data reloaded
  ways <- list(s$copy(), s$copy())
  own <- ways[[1L]]
  invisible(own$setData(own$data))
  invisible(ways[[2L]]$setData(unserialize(serialize(s$data, NULL))))
  for (other in ways) {
    info <- paste(shape, "setData")
    expectRecords(recordsOf(other$data), before, info)
    expect_equal(model.frame(other$data), frame, tolerance = 0, info = info)
  }
  expect_identical(own$run(), ways[[2L]]$run(), info = paste(shape, "setData"))
}

# --- a model's and a control's -------------------------------------------------
constraints <- list(
  student = make(X, d$y, family = student(df = 5)),
  monotone = make(X, d$y, monotone = c(1, -1)),
  pairs = make(X, d$y, interactions = interactions(forbid = list(c("a", "b")))),
  blocks = make(X, d$y, blocks = blocks(list("a", "b"))),
  "one column" = make(X, d$y, forests = list(forest("a"))),
  "variance forest" = make(X, d$y, variance = TRUE),
  "bart, own control" = fitted(
    dbarts::bart,
    X,
    d$y,
    control = samplers$matrix$control
  )$fit,
  rbart_vi = varying$fit[[1L]]
)
# the slots each sets beside the family's, which every one does
ownRecords <- list(
  student = "resid.df",
  monotone = c("monotone", "monotone.prior"),
  pairs = c("interaction.max.order", "interaction.forbidden"),
  blocks = c("block.of.column", "block.tree.counts"),
  "one column" = "forest.columns"
)
modelRecords <- function(sampler) {
  names <- unlist(ownRecords, use.names = FALSE)
  sapply(names, function(name) methods::slot(sampler$model, name))
}
plainClass <- class(dbarts::dbartsControl())
all <- c(samplers, constraints)
for (shape in names(all)) {
  s <- all[[shape]]
  for (each in list(s, s$copy(), unserialize(serialize(s, NULL)))) {
    expect_identical(strays(each$model), character(), info = shape)
    expect_identical(strays(each$control), character(), info = shape)
    expect_identical(class(each$control), plainClass, info = shape)
    expect_identical(modelRecords(each), modelRecords(s), info = shape)
    expect_null(each$control@n.cuts, info = shape)
    expect_identical(each$control@mirror, s$control@mirror, info = shape)
    expect_true(methods::validObject(each$control), info = shape)
    expect_true(methods::validObject(each$model), info = shape)
  }
  set <- names(Filter(Negate(is.null), modelRecords(s)))
  expect_identical(set, as.character(ownRecords[[shape]]), info = shape)
}
# a fresh control's one attribute is the mark on each setting its caller left
# out, which tells an assignment of the same value from none
marked <- paste0(c("keepFits", "keepTrees"), "@dbarts.unwritten")
expect_identical(strays(ctl), marked)
# the walk finds one put back on either
stray <- constraints$monotone$model
attr(stray, "monotone.kind") <- 1
attr(stray@tree.prior, "mark") <- 1
expect_identical(strays(stray), c("monotone.kind", "tree.prior@mark"))
stray <- constraints$monotone$control
attr(stray, "dbarts.stated") <- "n.trees"
expect_identical(strays(stray), "dbarts.stated")

# --- a damaged record stops, and so does a lost one ----------------------------
# at $setModel(), at a new sampler, where a reload makes the engine again and in
# the bridge, which a C caller reaches with no check in R before it
createdAlone <- function(sampler, model) {
  .Call(
    dbarts:::C_dbarts_bartcore_create,
    sampler$control,
    model,
    dbarts:::engineData(sampler$data),
    "gaussian",
    NULL,
    NULL
  )
}
reloadedWith <- function(sampler, field, value) {
  invisible(sampler$state)
  saved <- unserialize(serialize(sampler, NULL))
  assign(field, value, envir = as.environment(saved))
  saved
}
# each row: the sampler, the slot, what is written there and the words
for (row in list(
  list("student", "resid.df", c(1, 2), "'resid.df' must be"),
  list("monotone", "monotone.prior", NULL, "must be set together"),
  list("monotone", "monotone", NULL, "must be set together"),
  list("monotone", "monotone.prior", "flat", "\"leaf\" or \"joint\""),
  list("monotone", "monotone", c(2L, 0L), "must be -1, 0, or 1"),
  list("pairs", "interaction.max.order", 1:2, "max order"),
  list("pairs", "interaction.max.order", NULL, "must be set together"),
  list("pairs", "interaction.forbidden", NULL, "must be set together"),
  list("pairs", "interaction.forbidden", matrix(1L), "in \\(a, b\\) pairs"),
  list("blocks", "block.of.column", 1:2, "index out of range"),
  list("blocks", "block.of.column", NULL, "must be set together"),
  list("blocks", "block.tree.counts", NULL, "must be set together"),
  list("one column", "forest.columns", 0L, "index out of range")
)) {
  s <- constraints[[row[[1L]]]]
  model <- s$model
  methods::slot(model, row[[2L]]) <- row[[3L]]
  info <- paste(row[[2L]], format(row[3L]))
  # $setModel() may name the structure it will not change instead
  words <- paste0(row[[4L]], "|cannot change|(is|are) fixed")
  expect_error(s$setModel(model), words, info = info)
  creation <- quote(methods::new("dbartsSampler", s$control, model, s$data))
  expect_error(eval(creation), row[[4L]], info = info)
  saved <- reloadedWith(s, "modelHeld", model)
  expect_error(saved$run(), row[[4L]], info = info)
  expect_error(saved$setState(s$state), row[[4L]], info = info)
  expect_error(createdAlone(s, model), row[[4L]], info = info)
}
expect_inherits(createdAlone(s, s$model), "externalptr")
# one forest's blocks of several
s <- samplers$forests
model <- s$model
model@forests[[1L]]@blocks <- list(block.tree.counts = 4L)
expect_error(createdAlone(s, model), "must be set together")
# a development build of 1.0-0 kept these as attributes, so what it saved lacks
# the slots
without <- function(object, names) {
  for (name in names) {
    attr(object, name) <- NULL
  }
  object
}
s <- constraints$monotone
damaged <- list(s$control, s$control)
damaged[[1L]]@mirror <- list(n.trees = 4L)
damaged[[2L]]@mirror$n.trees <- "a"
for (row in list(
  list(damaged[[1L]], "what a sampler wrote"),
  list(damaged[[2L]], "what a sampler wrote"),
  list(without(s$control, "mirror"), "control was saved by a development build")
)) {
  control <- row[[1L]]
  for (door in expression(
    s$setControl(control),
    dbarts::dbarts(X, d$y, control = control),
    dbarts::bart(X, d$y, control = control),
    dbarts::xbart(X, d$y, control = control),
    methods::new("dbartsSampler", control, s$model, s$data)
  )) {
    expect_error(eval(door), row[[2L]], info = deparse(door)[1L])
  }
}
saved <- reloadedWith(s, "control", damaged[[1L]])
expect_error(saved$run(), "what a sampler wrote")
# each slot is enough, since an attribute that was set reads as the slot of its
# name; a sampler holding such a model takes no new model or control either
for (name in c("family.spec", unlist(ownRecords))) {
  old <- without(s$model, name)
  words <- "was saved by a development build of dbarts 1.0-0"
  expect_error(s$setModel(old), paste("model", words), info = name)
  creation <- quote(methods::new("dbartsSampler", s$control, old, s$data))
  expect_error(eval(creation), paste("model", words), info = name)
  saved <- reloadedWith(s, "modelHeld", old)
  expect_error(saved$setModel(s$model), paste("model", words), info = name)
  expect_error(saved$setControl(s$control), paste("model", words), info = name)
  expect_error(saved$run(), paste("sampler", words), info = name)
  if (name != "family.spec") {
    slot <- paste0("no '", name, "' slot")
    expect_error(createdAlone(s, old), slot, info = name)
  }
}

# --- a control of a user's own class -------------------------------------------
# made from a control, it keeps the records and is read as that control is
methods::setClass(
  "ownControl",
  contains = "dbartsControl",
  slots = list(tag = "character")
)
written <- suppressWarnings(dbarts::dbartsControl(
  n.cuts = 7L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
))
own <- methods::new("ownControl", written, tag = "x")
expect_identical(own@supplied, written@supplied)
expect_identical(own@n.cuts, 7L)
fromOwn <- suppressWarnings(dbarts::dbarts(X, d$y, control = own))
expect_identical(fromOwn$data@n.cuts, rep.int(7L, 2L))
methods::removeClass("ownControl")
