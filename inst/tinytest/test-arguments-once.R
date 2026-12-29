# Each argument of a fitting function is evaluated once, however it reaches the
# function: written in the call, forwarded through a wrapper's dots, or as a
# wrapper's own argument. The tables below hold one entry for every argument of
# every function, so an argument added to one fails here until it is listed.

here <- environment()

n <- 20L
d <- data.frame(x1 = (1:20) / 20, x2 = rep((1:5) / 5, 4L))
d$y <- d$x1 + rep(c(-0.5, 0.25, 0.25, 0, 0.1), 4L)
d$z <- rep(0:1, 10L)
d$semi <- ifelse(d$z == 1, exp(d$y), 0)
d$g <- rep(1:4, 5L)
d$w <- rep(c(1, 2), 10L)
d$o <- rep(c(0.25, 0.5), 10L)
x <- as.matrix(d[c("x1", "x2")])
dTest <- d[1:4, ]
xTest <- x[1:4, ]

# Each argument has a counter of its own, so that one call counts many. It is
# code of base functions alone: an offset's expression is stored with the fit,
# which refuses a function from no package. The counters are an option, since an
# environment written into an expression may hold a value for each row, which
# has the expression evaluated again to see.
counter <- new.env()
previousOptions <- options(dbarts.test.counter = counter)
counted <- function(argument, value) {
  bquote({
    assign(
      .(argument),
      get0(
        .(argument),
        getOption("dbarts.test.counter"),
        ifnotfound = 0L
      ) +
        1L,
      envir = getOption("dbarts.test.counter")
    )
    .(value)
  })
}

# How many times `name`, called with `base` and `values`, evaluates each of
# the values, by each way in: a matrix of an argument a row, NA where the call
# fails. 'formalValues' replaces the values a wrapper's own argument is given;
# a formula beside other arguments is written in the wrapper, whose arguments
# it could not find otherwise, and is not counted there.
isFormula <- function(expr) {
  is.call(expr) && identical(expr[[1L]], as.name("~"))
}
doors <- c("direct", "dots", "dots twice", "formal")
countEvaluations <- function(name, base, values, formalValues = list()) {
  arguments <- names(values)
  base <- base[setdiff(names(base), arguments)]
  given <- function(values) {
    structure(Map(counted, arguments, values), names = arguments)
  }
  makeFunction <- function(formals, arguments) {
    result <- eval(call(
      "function",
      as.pairlist(formals),
      as.call(c(as.name(name), arguments))
    ))
    environment(result) <- here
    result
  }
  one <- makeFunction(alist(... = ), quote(...))
  two <- function(...) one(...)
  inWrapper <- if (length(values) > 1L && isFormula(values$formula)) "formula"
  passed <- setdiff(arguments, inWrapper)
  own <- paste0("own.", passed)
  formal <- makeFunction(
    structure(rep(alist(own = ), length(own)), names = own),
    c(
      base,
      values[inWrapper],
      structure(lapply(own, as.name), names = passed)
    )
  )
  replaced <- intersect(names(formalValues), passed)
  formalGiven <- given(replace(values, replaced, formalValues[replaced]))
  calls <- list(
    as.call(c(as.name(name), base, given(values))),
    as.call(c(one, base, given(values))),
    as.call(c(two, base, given(values))),
    as.call(c(formal, structure(formalGiven[passed], names = own)))
  )
  messages <- character()
  result <- vapply(
    calls,
    function(call) {
      for (argument in arguments) {
        assign(argument, 0L, envir = counter)
      }
      failed <- tryCatch(
        {
          utils::capture.output(
            suppressMessages(suppressWarnings(eval(call, here)))
          )
          NULL
        },
        error = conditionMessage
      )
      if (!is.null(failed)) {
        messages <<- c(messages, failed)
        return(rep(NA_integer_, length(arguments)))
      }
      vapply(arguments, get, 0L, envir = counter)
    },
    integer(length(arguments))
  )
  structure(
    matrix(result, ncol = 4L, dimnames = list(arguments, doors)),
    failed = messages
  )
}

# Checks a function's table, given as the calls that count its arguments.
# `counts` holds the arguments whose count is not one by every way in, and
# `listed` the ones of `...` that the calls also name.
checkTable <- function(
  name,
  base,
  calls,
  counts = list(),
  formalValues = list(),
  listed = character()
) {
  expect_equal(
    sort(unique(setdiff(unlist(lapply(calls, names)), listed))),
    sort(argumentsOf(name)),
    info = paste0("the arguments listed for ", name)
  )
  for (values in calls) {
    observed <- countEvaluations(name, base, values, formalValues)
    expected <- array(1L, dim(observed), dimnames(observed))
    for (argument in intersect(names(counts), names(values))) {
      expected[argument, ] <- counts[[argument]]
    }
    if (length(values) > 1L && isFormula(values$formula)) {
      expected["formula", "formal"] <- 0L
    }
    differs <- rowSums(is.na(observed) | observed != expected) > 0L
    expect_equal(
      observed[differs, , drop = FALSE],
      expected[differs, , drop = FALSE],
      info = paste(c(name, attr(observed, "failed")), collapse = "; ")
    )
  }
}

# as.list(quote(f(...))) keeps the values as code
code <- function(...) as.list(substitute(list(...)))[-1L]
argumentsOf <- function(name) {
  setdiff(names(formals(get(name, asNamespace("dbarts")))), "...")
}
# the values of the arguments `name` has, less those of `without`
valuesFor <- function(name, values, without = list()) {
  values[setdiff(intersect(names(values), argumentsOf(name)), names(without))]
}

small <- code(
  n.trees = 2L,
  n.samples = 2L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
rowsFor <- list(
  formula = code(
    formula = y ~ x1 + x2,
    data = d,
    test = dTest,
    subset = x1 > 0.1,
    weights = w * 2,
    offset = o + 0.5,
    offset.test = rep(0, 4)
  ),
  matrix = code(
    formula = x,
    data = d$y,
    test = xTest,
    subset = d$x1 > 0.1,
    weights = d$w * 2,
    offset = d$o + 0.5,
    offset.test = rep(0, 4)
  )
)
# outside a call to the package, a prior is written with its list and a column
# with its frame
qualified <- code(
  leaf.prior = dbartsPriors$normal(2),
  node.prior = dbartsPriors$normal(2),
  tree.prior = dbartsPriors$cgm(2, 0.9),
  interactions = dbartsForests$interactions(max.order = 1L),
  blocks = dbartsForests$blocks(list("x1", "x2")),
  variance = dbartsForests$varianceForest(n.trees = 2L),
  forests = list(dbartsForests$forest(vars = "x1")),
  subset = d$x1 > 0.1,
  weights = d$w * 2,
  offset = d$o + 0.5
)

# What is not one. An offset's expression is read again on two parts of the rows,
# and where it is steps in braces on all of them too, as these are when they are
# counted; the weights' on these, on all of them and on the test rows.
rowCounts <- list(
  formula = list(weights = c(6L, 6L, 6L, 1L), offset = c(4L, 4L, 4L, 1L))
)

general <- code(
  sigest = 1,
  k = 2,
  power = 2,
  base = 0.9,
  split.probs = c(0.5, 0.5),
  n.trees = 2L,
  n.samples = 2L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  combineChains = TRUE,
  n.cuts = 5L,
  useQuantiles = FALSE,
  n.thin = 1L,
  keepTrainingFits = TRUE,
  printEvery = 100L,
  printCutoffs = 0L,
  verbose = FALSE,
  keepTrees = TRUE,
  keepCall = TRUE,
  seed = 12L,
  interactions = interactions(max.order = 1L),
  blocks = blocks(list("x1", "x2")),
  keepSampler = TRUE,
  factors = "indicators",
  family = "gaussian",
  weights.type = "precision",
  na.action = stats::na.omit,
  storage = "double",
  updateState = TRUE,
  keepFits = TRUE,
  keepForestFits = TRUE
)
# the arguments that exclude one of the above, or each other
constrained <- code(monotone = c(x1 = 1), warm.start = NULL)
varying <- code(variance = varianceForest(n.trees = 2L))
priors <- code(leaf.prior = normal(2), samplerOnly = FALSE)
control <- code(
  control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L)
)

# bart ------------------------------------------------------------------------

callback <- c(
  list(callback = quote(.Call(dbarts:::C_dbarts_testFitCallback, "mean"))),
  code(n.callback.values = 1L, callback.channels = "train")
)
retired <- code(sigdf = 3, sigquant = 0.9, rngSeed = 12L)
for (iface in names(rowsFor)) {
  rows <- rowsFor[[iface]]
  checkTable(
    "bart",
    c(rows[c("formula", "data")], small),
    list(
      c(rows, valuesFor("bart", general)),
      c(priors, code(n.grow.sweeps = 1L), callback),
      c(constrained, control),
      c(varying, retired),
      rows["formula"]
    ),
    counts = rowCounts[[iface]],
    formalValues = qualified,
    listed = names(retired)
  )
}

# dbarts and dbartsData -------------------------------------------------------

proposals <- code(
  proposal.probs = c(birth_death = 0.6, swap = 0, change = 0.4, birth = 0.5)
)
for (iface in names(rowsFor)) {
  rows <- rowsFor[[iface]]
  checkTable(
    "dbarts",
    c(rows[c("formula", "data")], code(n.trees = 2L)),
    list(
      c(rows, valuesFor("dbarts", c(general, control), code(k = 2))),
      code(node.prior = normal(2), tree.prior = cgm(2, 0.9), sigma = 1),
      c(
        valuesFor("dbarts", c(priors, proposals)),
        code(forests = list(forest(vars = "x1")))
      ),
      valuesFor("dbarts", constrained),
      varying,
      rows["formula"]
    ),
    counts = rowCounts[[iface]],
    formalValues = qualified
  )
  checkTable(
    "dbartsData",
    rows[c("formula", "data")],
    list(
      c(
        rows,
        valuesFor("dbartsData", general),
        code(counts = NULL, keep.data = TRUE)
      ),
      rows["formula"]
    ),
    counts = rowCounts[[iface]],
    formalValues = qualified
  )
}

# dbartsControl ---------------------------------------------------------------

checkTable(
  "dbartsControl",
  list(),
  list(c(
    valuesFor("dbartsControl", general),
    proposals,
    code(
      treeShift = "auto",
      rescaleTrees = TRUE,
      categoricalExhaustiveCap = 10L,
      testFitParallelCutoff = 65536L,
      predictParallelCutoff = 50000L,
      sparseDensityThreshold = 0.2,
      n.perturb.cuts = 1L,
      freshLatentsAfterChange = TRUE
    )
  ))
)

# xbart -----------------------------------------------------------------------

folds <- code(
  n.burn = c(1L, 1L),
  n.reps = 1L,
  method = "random subsample",
  n.test = 0.2,
  loss = "rmse",
  drop = TRUE,
  parallel = "auto",
  cl = NULL
)
for (iface in names(rowsFor)) {
  rows <- valuesFor("xbart", rowsFor[[iface]])
  checkTable(
    "xbart",
    c(
      rows[c("formula", "data")],
      folds[1:4],
      code(n.trees = 2L, n.samples = 2L, n.threads = 1L)
    ),
    list(
      c(rows, valuesFor("xbart", general, folds), folds),
      valuesFor("xbart", c(priors, code(sigma = 1))),
      code(sd = 0.5),
      constrained["monotone"],
      control,
      rows["formula"]
    ),
    # it takes no test rows
    counts = if (iface == "formula") {
      list(weights = c(5L, 5L, 5L, 1L), offset = c(4L, 4L, 4L, 1L))
    },
    formalValues = qualified
  )
}

# rbart_vi --------------------------------------------------------------------

groups <- code(
  group.by = d$g,
  group.by.test = d$g[1:4],
  subset = rep(TRUE, 20),
  n.samples = 5L,
  n.burn = 5L
)
for (iface in names(rowsFor)) {
  rows <- rowsFor[[iface]]
  checkTable(
    "rbart_vi",
    list(),
    list(c(
      rows[setdiff(names(rows), names(groups))],
      groups,
      valuesFor("rbart_vi", general, groups),
      code(
        prior = "cauchy",
        sigdf = 3,
        sigquant = 0.9,
        keepTestFits = TRUE,
        callback = NULL
      )
    )),
    counts = rowCounts$formula[iface == "formula"],
    formalValues = qualified[c("weights", "offset")]
  )
}

# bartBT ----------------------------------------------------------------------

checkTable(
  "bartBT",
  list(),
  list(code(
    x.train = x,
    y.train = d$y,
    ntree = 2L,
    ndpost = 2L,
    nskip = 1L,
    verbose = FALSE,
    x.test = xTest,
    sigest = 1,
    sigdf = 3,
    sigquant = 0.9,
    k = 2,
    power = 2,
    base = 0.9,
    splitprobs = c(0.5, 0.5),
    binaryOffset = 0,
    weights = d$w,
    printevery = 100L,
    keepevery = 1L,
    keeptrainfits = TRUE,
    usequants = FALSE,
    numcut = 5L,
    printcutoffs = 0L,
    nchain = 1L,
    nthread = 1L,
    combinechains = TRUE,
    keeptrees = TRUE,
    keepcall = TRUE,
    sampleronly = FALSE,
    seed = 12L,
    proposalprobs = c(birth_death = 0.6, swap = 0, change = 0.4, birth = 0.5),
    keepsampler = TRUE
  ))
)

# pdbart and pd2bart ----------------------------------------------------------

# the arguments passed on to bart that these two functions read as well
passedOn <- c(
  code(offset = rep(c(0, 0.25), 10)),
  general[c("seed", "family", "power", "keepTrees", "keepSampler", "k")]
)
for (name in c("pdbart", "pd2bart")) {
  grid <- if (name == "pdbart") {
    code(xind = "x1", levs = list(c(0, 1)))
  } else {
    code(xind = c("x1", "x2"), levs = list(c(0, 1), c(0, 1)))
  }
  for (iface in names(rowsFor)) {
    rows <- rowsFor[[iface]]
    passedRows <- rows[c("subset", "weights")]
    checkTable(
      name,
      c(rows[c("formula", "data")], grid, small, code(pl = FALSE)),
      list(
        c(
          rows[c("formula", "data")],
          grid,
          passedRows,
          passedOn,
          code(pl = FALSE, plquants = c(0.05, 0.95), type = "ev", times = NULL)
        ),
        c(
          code(
            levs = NULL,
            levquants = c(0.1, 0.9),
            n.average.rows = 10L,
            average.weights = rep(1, 20)
          )
        ),
        c(
          if (iface == "formula") code(newdata = d) else code(newdata = x),
          code(leaf.prior = normal(2))
        )
      ),
      # the quantiles are the plot's; an offset is read again on a matrix fit's
      # rows of the grid's settings, as predict reads it
      counts = list(
        plquants = 0L,
        offset = if (iface == "formula") 1L else c(3L, 3L, 3L, 1L),
        weights = if (iface == "formula") c(5L, 5L, 5L, 1L) else 1L
      ),
      formalValues = qualified[setdiff(names(qualified), "offset")],
      listed = c(names(passedOn), names(passedRows), "leaf.prior")
    )
  }
}

# A hurdle fit is two calls to bart, which share each argument ----------------

hurdleArguments <- c(
  "power",
  "base",
  "split.probs",
  "k",
  "n.trees",
  "n.samples",
  "n.burn",
  "n.chains",
  "n.cuts",
  "verbose",
  "keepTrees",
  "keepCall",
  "combineChains",
  "seed",
  "interactions",
  "blocks"
)
for (iface in names(rowsFor)) {
  first <- if (iface == "formula") {
    code(formula = semi ~ x1 + x2, data = d)
  } else {
    code(formula = x, data = d$semi)
  }
  rows <- if (iface == "formula") {
    code(subset = x1 > 0.1, weights = z^0, offset = o + 0.5)
  } else {
    code(subset = d$x1 > 0.1, weights = d$z^0, offset = d$o + 0.5)
  }
  base <- c(first, small, code(family = "hurdle.lognormal"))
  calls <- list(
    c(first, rows, general[hurdleArguments]),
    code(leaf.prior = normal(2), n.grow.sweeps = 1L),
    c(code(monotone = c(x1 = 1)), control),
    c(rows, code(na.action = stats::na.omit))
  )
  for (values in calls) {
    expected <- matrix(1L, length(values), 3L)
    if (iface == "formula" && "offset" %in% names(values)) {
      # one forwarded is also read for a list of the two parts' offsets
      expected[names(values) == "offset", ] <- c(4L, 5L, 5L)
      expected[names(values) == "weights", ] <- 5L
    }
    expect_equal(
      unname(countEvaluations("bart", base, values)[, 1:3, drop = FALSE]),
      expected,
      info = paste("hurdle:", toString(names(values)))
    )
  }
}

# An argument that draws random numbers ---------------------------------------

fit <- function(...) {
  dbarts::bart(
    ...,
    n.trees = 2L,
    n.samples = 3L,
    n.burn = 1L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )
}

# the draw is the caller's stream's, taken once and before the fit's seed is
# set, and the fit is the one made with the value
seedFor <- function(expr) {
  set.seed(5L)
  force(expr)
}
drawnRows <- seedFor(sample.int(20L, 15L))
afterRows <- sample.int(1000L, 1L)
expected <- fit(y ~ x1 + x2, d, subset = drawnRows, seed = 7L)$yhat.train
expect_identical(
  seedFor(fit(
    y ~ x1 + x2,
    d,
    subset = sample.int(20L, 15L),
    seed = 7L
  ))$yhat.train,
  expected
)
expect_identical(sample.int(1000L, 1L), afterRows)
expect_identical(
  seedFor(fit(x, d$y, subset = sample.int(20L, 15L), seed = 7L))$yhat.train,
  fit(x, d$y, subset = drawnRows, seed = 7L)$yhat.train
)
drawnSeed <- seedFor(sample.int(1000000L, 1L))
expect_identical(
  seedFor(dbarts::bart(
    y ~ x1 + x2,
    d,
    seed = sample.int(1000000L, 1L),
    n.trees = 2L,
    n.samples = 3L,
    n.burn = 1L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ))$yhat.train,
  fit(y ~ x1 + x2, d, seed = drawnSeed)$yhat.train
)

# The rows an expression is read on -------------------------------------------

# An offset or weights expression has the value it has in the data for the
# fit, and is evaluated again on other rows, however it comes by a column: by
# name, inside a function it calls, or through get().
newRows <- d[c(20:11, 1:5), ]
newRows$o <- newRows$o + 3
rownames(newRows) <- NULL
columnName <- "o"
multiplier <- 2
readings <- list(
  quote(o * multiplier),
  quote(x1 + get("o")),
  quote(x1 + get(columnName)),
  quote(x1 + (function() o)()),
  quote(o + sapply(o, function(z) mean(z))),
  quote(x1 + Reduce(`+`, lapply(1:2, function(j) o * j))),
  quote(x1 + sapply(seq_along(x1), function(i) o[i])),
  quote({
    ownName <- o
    ownName * 2 + 1
  }),
  quote(
    x1 +
      local({
        ownName <- 1
        ownName * 2
      })
  )
)
dataThroughDots <- function(...) dbarts::dbartsData(..., keep.data = FALSE)
fitReading <- function(...) {
  fit(y ~ x1 + x2, ..., keepTrees = TRUE, seed = 3L)
}
checkReadings <- function(readings) {
  for (reading in readings) {
    atTraining <- as.double(eval(reading, d, here))
    atNew <- as.double(eval(reading, newRows, here))
    info <- deparse1(reading)
    for (door in list(quote(dbarts::dbartsData), dataThroughDots)) {
      kept <- if (is.function(door)) list() else list(keep.data = FALSE)
      for (argument in c("offset", "weights")) {
        built <- eval(
          as.call(c(
            door,
            code(formula = y ~ x1 + x2, data = d, test = newRows),
            structure(list(reading), names = argument),
            kept
          )),
          here
        )
        test <- paste0(argument, ".test")
        expect_equal(
          as.double(methods::slot(built, argument)),
          atTraining,
          info = info
        )
        expect_equal(as.double(methods::slot(built, test)), atNew, info = info)
      }
    }
    # predict reads it as the fit with the values in a column
    held <- cbind(d, v = atTraining)
    expect_equal(
      predict(
        eval(
          as.call(c(
            quote(fitReading),
            code(data = d),
            list(offset = reading)
          )),
          here
        ),
        newRows
      ),
      predict(fitReading(data = held, offset = v), cbind(newRows, v = atNew)),
      info = info
    )
  }
}
checkReadings(readings)
# a variable of the column's name is not the column
o <- rep(100, 15L)
checkReadings(readings[2:7])
expect_equal(
  dataThroughDots(
    y ~ x1 + x2,
    d,
    test = newRows,
    offset = o,
    offset.test = sapply(1:15, function(i) o[i])
  )@offset.test,
  newRows$o
)
rm(o)

# A wrapper that writes the formula itself: the expression is its caller's, and
# may bind names of its own
ownFormula <- function(...) {
  dbarts::dbartsData(y ~ x1 + x2, d, ..., keep.data = FALSE)
}
forwardedRows <- function() {
  rowsKept <- function(...) {
    formula <- y ~ x1 + x2
    ncol(fit(formula, d, ...)$yhat.train)
  }
  other <- data.frame(v = 1:20)
  from <- 5
  last <- 11:20
  expect_equal(rowsKept(subset = x1 > 0.5), 10L)
  expect_equal(rowsKept(subset = last), 10L)
  expect_equal(rowsKept(subset = other$v > from), 15L)
  expect_equal(
    rowsKept(
      subset = local({
        a <- other$v
        a > 5
      })
    ),
    15L
  )
  expect_equal(
    rowsKept(subset = {
      k <- 5
      other$v > k
    }),
    15L
  )
  expect_equal(ownFormula(weights = x1 + from)@weights, d$x1 + 5)
  expect_equal(ownFormula(weights = with(other, v + 0))@weights, 1:20)
  expect_equal(ownFormula(offset = other$v + o)@offset, 1:20 + d$o)

  # a place that fails after drawing leaves no trace on the random numbers:
  # 'kept' is this function's, so a formula made elsewhere fails to read it
  kept <- 12L
  apart <- y ~ x1 + x2
  environment(apart) <- globalenv()
  drawnOnce <- function(argument, reading, call = quote(ownFormula())) {
    call[[argument]] <- reading
    set.seed(5)
    value <- eval(reading)
    after <- runif(1L)
    set.seed(5)
    built <- eval(call)
    expect_identical(runif(1L), after, info = argument)
    if (argument == "subset") {
      expect_identical(built@y, d$y[value], info = argument)
    } else {
      expect_equal(methods::slot(built, argument), value, info = argument)
    }
  }
  rows <- quote(sample(20L)[seq_len(kept)])
  values <- quote(abs(rnorm(20L)) * kept + 1)
  drawnOnce("subset", rows)
  drawnOnce("weights", values)
  drawnOnce("offset", values)
  drawnOnce("offset", values, quote(dbarts::dbartsData(apart, d)))

  # where every place fails, the error is that of the caller's own place
  bad <- function(z) stop("the user's own error")
  need <- "text"
  for (argument in c("subset", "weights", "offset")) {
    for (case in list(
      list(quote(bad(1)), "the user's own error"),
      list(quote(log(need)), "non-numeric argument")
    )) {
      for (call in list(
        quote(ownFormula()),
        quote(dbarts::dbartsData(y ~ x1 + x2, d))
      )) {
        call[[argument]] <- case[[1L]]
        expect_error(eval(call), case[[2L]], info = argument)
      }
    }
  }
}
forwardedRows()

# rbart_vi's groups are read in the data, then the formula's environment
groupsOf <- function(...) {
  fit <- suppressWarnings(dbarts::rbart_vi(
    ...,
    n.trees = 2L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ))
  as.integer(as.character(fit$group.by))
}
elsewhere <- (function() {
  held <- data.frame(h = rep(1:2, each = 10L))
  y ~ x1 + x2
})()
grouped <- suppressWarnings(dbarts::rbart_vi(
  elsewhere,
  d,
  group.by = with(held, h),
  n.trees = 2L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
))
expect_equal(as.integer(as.character(grouped$group.by)), rep(1:2, each = 10L))
g <- rep(4:1, 5L)
expect_equal(groupsOf(y ~ x1 + x2, d, group.by = g), d$g)
expect_equal(groupsOf(y ~ x1 + x2, d, group.by = g + 1L), d$g + 1L)
rm(g)

# The stored call, errors and unused arguments --------------------------------

one <- 1L
stored <- dbarts::bart(
  y ~ x1 + x2,
  d,
  power = one + 1,
  seed = one + 6L,
  subset = x1 > 0.1,
  weights = w * 2,
  n.trees = one + 1L,
  n.samples = 3L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = !TRUE
)
expect_identical(stored$call$power, quote(one + 1))
expect_identical(stored$call$seed, quote(one + 6L))
expect_identical(stored$call$subset, quote(x1 > 0.1))
expect_identical(stored$call$weights, quote(w * 2))
expect_identical(stored$call$n.trees, quote(one + 1L))
expect_identical(stored$call$verbose, quote(!TRUE))
expect_identical(update(stored)$yhat.train, stored$yhat.train)
sampler <- dbarts::dbarts(
  y ~ x1 + x2,
  d,
  sigest = one + 0.5,
  n.samples = one + 1L,
  n.trees = 2L
)
expect_identical(sampler$control@call$sigest, quote(one + 0.5))
expect_identical(sampler$control@call$n.samples, quote(one + 1L))
forwarded <- fit(y ~ x1 + x2, d, seed = one + 6L, leaf.prior = normal(one + 1))
expect_identical(forwarded$call$seed, quote(one + 6L))
expect_identical(forwarded$call$leaf.prior, quote(normal(one + 1)))

# an error in an argument is the argument's own
expect_error(fit(x, d$y, seed = noSuchObject + 1), "object 'noSuchObject'")
expect_error(
  fit(y ~ x1, d, subset = noSuchObject > 1),
  "object 'noSuchObject'"
)
# the call shown is the caller's code, not where the value is held
shown <- tryCatch(
  dbarts::bart(x, d$y, n.samples = stop("mine"), verbose = FALSE),
  error = conditionCall
)
expect_identical(shown$n.samples, quote(stop("mine")))
warned <- function(expr) {
  conditions <- list()
  tryCatch(
    withCallingHandlers(expr, warning = function(w) {
      conditions <<- c(conditions, list(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) NULL
  )
  conditions
}
warnings <- warned(dbarts::bart(
  x,
  d$y,
  n.samples = as.integer(c("2", "mine"))[1L],
  n.trees = 2L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
))
expect_equal(length(warnings), 1L)
expect_identical(
  conditionCall(warnings[[1L]])$n.samples,
  quote(as.integer(c("2", "mine"))[1L])
)
# one that fails is not started again
expect_equal(length(warned(fit(y ~ x1, d, offset = noSuchObject + 2))), 0L)
# a check that needs less comes first, and an unused argument is not evaluated
expect_error(
  dbarts::bart(x, d$y, n.trees = NULL, seed = stop("evaluated")),
  "'n.trees'"
)

# Through a wrapper's dots every argument that holds rows is read as lm reads
# one written directly, in the data and the formula's environment, and failing
# that where it was written.
beside <- local({
  times <- 10
  y ~ x1 + x2
})
local({
  times <- 20
  read <- dataThroughDots(
    beside,
    d,
    dTest,
    weights = w * times,
    offset = o * times,
    subset = seq_len(n) <= times
  )
  expected <- lm(beside, d, weights = w * times, offset = o * times)
  expect_equal(read@weights, unname(expected$weights)[1:10])
  expect_equal(read@offset, expected$offset[1:10])
  expect_equal(read@offset.test, dTest$o * 10)
  expect_equal(read@weights.test, dTest$w * 10)
})
# weights that only the frame they were written in can read are the test rows'
# too, and predict's
local({
  onlyHere <- 2
  read <- dataThroughDots(y ~ x1 + x2, d, dTest, weights = w * onlyHere)
  expect_equal(read@weights, d$w * 2)
})
weightsHeld <- function(formula, ...) {
  onlyHere <- 2
  forwarding <- function(...) dbarts::bart(...)
  forwarding(
    formula,
    d,
    dTest,
    weights = w * onlyHere,
    n.trees = 5L,
    n.samples = 4L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    ...
  )
}
for (formula in list(y ~ x1 + x2, factor(g) ~ x1 + x2)) {
  fit <- weightsHeld(formula, keepTrees = TRUE)
  expect_equal(fit$weights.test, dTest$w * 2)
  expect_silent(predict(fit, dTest, type = "ppd"))
}

# an offset that makes a variable of its own is read on other rows whatever
# holds that name outside
own <- 3
sd <- 5
for (offset in expression(
  {
    own <- o
    own * 2
  },
  {
    sd <- o
    sd + sd
  }
)) {
  read <- eval(bquote(
    dbarts::dbartsData(y ~ x1 + x2, d, dTest, offset = .(offset))
  ))
  expect_equal(read@offset.test, dTest$o * 2)
}
rm(own, sd)

# an offset only the caller can read has its values there on the test rows too
twice <- data.frame(x = ppoints(20L), o = 1:20 / 10)
twice$y <- twice$x
beside <- y ~ x
only <- local({
  scale <- 3
  dbarts::dbartsData(
    beside,
    twice,
    twice[4:6, ],
    offset = o * scale,
    keep.data = FALSE
  )
})
expect_equal(only@offset.test, twice$o[4:6] * 3)
# weights that make a variable of their own name the columns alone
twice$w <- rep(1:2, 10L)
weighted <- dbarts::bart(
  y ~ x,
  twice,
  weights = {
    a <- w
    a * 2
  },
  n.trees = 3L,
  n.samples = 3L,
  n.burn = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  keepTrees = TRUE
)
expect_silent(predict(weighted, twice[1:3, ], type = "ppd"))
expect_warning(
  predict(weighted, twice[1:3, "x", drop = FALSE], type = "ppd"),
  "add the column 'w'"
)

options(previousOptions)
