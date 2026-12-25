# A warm start from a sampler or a fit reads the donor's columns by name: its
# splits go onto the recipient's column of the same name, an unordered
# factor's levels and an ordered factor's cut points by label, and linear
# slopes onto the covariate of the same name. A split the recipient cannot
# hold - on a column it lacks, an ordered cut with no single place among its
# labels, an unordered one that keeps one side only of the levels both have -
# declines the unforced call and, forced, is cut back to a leaf. A level the
# donor never had takes a drawn side. A raw state carries no names and is
# read by position.

source(
  system.file("common", "runUntil.R", package = "dbarts"),
  local = TRUE
)

set.seed(53L, sample.kind = "Rejection")
n <- 200L
frame <- data.frame(
  a = runif(n),
  b = runif(n),
  f = factor(sample(letters[1L:5L], n, TRUE)),
  o = factor(sample(1L:4L, n, TRUE), ordered = TRUE)
)
y <- 2 *
  frame$a +
  frame$b +
  (frame$f %in% c("a", "b")) +
  as.integer(frame$o) / 2 +
  rnorm(n, 0, 0.3)
control <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  n.burn = 0L,
  keepTrees = TRUE,
  verbose = FALSE
)
make <- function(data = frame, response = y, ...) {
  dbarts::dbarts(response ~ ., data, n.trees = 20L, control = control, ...)
}
donor <- make()
invisible(donor$run(60L, 5L))
stateOf <- function(sampler) {
  .Call(dbarts:::C_dbarts_bartcore_storeState, sampler$getPointer())
}
lineOf <- function(sampler, donor) {
  dbarts:::warmStartLine(
    dbarts:::installDonorTrees(sampler, donor, NULL, TRUE)
  )
}
# the rows of `data` each node of the live trees routes, which matches
# between two samplers holding the same trees on columns of one name
routesOf <- function(sampler, data) {
  sampler$getTrees(current = TRUE, newdata = data)$n
}
mapsOf <- function(sampler, donor) {
  dbarts:::warmStartMaps(
    sampler,
    donor,
    dbarts:::warmStartState(donor),
    c("'donor'", "sampler")
  )
}
# the donor as the recipient of its own order takes it
inOrder <- make()
expect_true(inOrder$installTrees(donor))
taken <- "warm start: 20 of 20 donor trees taken"

# ---- what is read by position ------------------------------------------------

expect_null(mapsOf(make(), donor))
expect_null(mapsOf(make(), stateOf(donor)))
# a donor sharing no column name with the recipient is refused, from bart
# and installTrees alike
renamed <- frame
names(renamed) <- toupper(names(frame))
expect_error(
  make(renamed)$installTrees(donor),
  "'donor' has no column names in common with this sampler",
  fixed = TRUE
)
expect_error(
  dbarts::bart(
    as.matrix(frame[, c("a", "b")]),
    y,
    n.trees = 5L,
    n.samples = 1L,
    n.burn = 0L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    warm.start = dbarts::dbarts(
      as.matrix(renamed[, c("A", "B")]),
      y,
      n.trees = 5L,
      control = control
    )
  ),
  "'warm.start' has no column names in common with this fit",
  fixed = TRUE
)

# a column an unordered factor on one side alone is read as one the recipient
# lacks: unforced, the donor is declined as for a missing column and the
# sampler is as it was; forced, its splits are pruned and the call goes on,
# with a message (not a warning) naming the column and both kinds. A raw
# state is read by position and keeps the engine's refusal.
numericF <- frame[, c("f", "a", "b", "o")]
numericF$f <- as.numeric(numericF$f)
recipient <- make(numericF)
before <- stateOf(recipient)
expect_false(recipient$installTrees(donor))
expect_identical(stateOf(recipient), before)
kindMessage <- function(expr) {
  messages <- character(0L)
  warnings <- character(0L)
  result <- withCallingHandlers(
    expr,
    message = function(m) {
      if (inherits(m, "dbartsWarmStartMessage")) {
        messages <<- c(messages, conditionMessage(m))
      }
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(result = result, messages = messages, warnings = warnings)
}
recipient <- make(numericF)
forced <- kindMessage(recipient$installTrees(donor, forceUpdate = TRUE))
expect_null(forced$result)
expect_identical(
  forced$messages,
  paste0(
    "warm start: the donor's column 'f' is an unordered factor and this ",
    "sampler's numeric, so splits on it are pruned\n"
  )
)
expect_identical(forced$warnings, character(0L))
expect_false(any(stateOf(recipient)[[1L]]$forests[[1L]]$tree.vars < -1L))
# a donor with no split on the column has nothing to prune, and says nothing
unsplit <- make(split.probs = c(a = 1, b = 1, o = 1, f = 0))
invisible(unsplit$run(60L, 5L))
expect_identical(
  kindMessage(make(numericF)$installTrees(
    unsplit,
    forceUpdate = TRUE
  ))$messages,
  character(0L)
)
# an unforced call says nothing
expect_identical(
  kindMessage(make(numericF)$installTrees(donor))$messages,
  character(0L)
)
# bart goes on, the message in its default output; verbose = FALSE silences it
bartWarm <- function(data, ...) {
  dbarts::bart(
    y ~ .,
    data,
    n.trees = 20L,
    n.samples = 1L,
    n.burn = 0L,
    n.chains = 1L,
    n.threads = 1L,
    warm.start = donor,
    ...
  )
}
shown <- kindMessage(capture.output(
  fit <- bartWarm(numericF, verbose = TRUE)
))
expect_inherits(fit, "bart")
expect_identical(
  shown$messages,
  paste0(
    "warm start: the donor's column 'f' is an unordered factor and this ",
    "fit's numeric, so splits on it are pruned\n"
  )
)
expect_identical(shown$warnings, character(0L))
expect_identical(
  kindMessage(bartWarm(numericF, verbose = FALSE))$messages,
  character(0L)
)
expect_identical(
  kindMessage(capture.output(bartWarm(frame, verbose = TRUE)))$messages,
  character(0L)
)
expect_error(
  make(numericF[, c("a", "b", "f", "o")])$installTrees(stateOf(donor)),
  "warm-start donor's column 3 is an unordered factor and this sampler's numeric",
  fixed = TRUE
)
# an ordered factor is named as one, on either side, and an ordered donor
# column into an unordered recipient is pruned the same
orderedF <- frame
orderedF$f <- factor(orderedF$f, ordered = TRUE)
expect_false(make(orderedF)$installTrees(donor))
expect_identical(
  kindMessage(make(orderedF)$installTrees(donor, forceUpdate = TRUE))$messages,
  paste0(
    "warm start: the donor's column 'f' is an unordered factor and this ",
    "sampler's an ordered factor, so splits on it are pruned\n"
  )
)
unorderedO <- frame
unorderedO$o <- factor(unorderedO$o, ordered = FALSE)
expect_false(make(unorderedO)$installTrees(donor))
expect_identical(
  kindMessage(make(unorderedO)$installTrees(
    donor,
    forceUpdate = TRUE
  ))$messages,
  paste0(
    "warm start: the donor's column 'o' is an ordered factor and this ",
    "sampler's an unordered factor, so splits on it are pruned\n"
  )
)

# a donor factor that held missing values, into a recipient of the same
# columns that holds none: its split of the missing values alone is cut
# back, and the donor reads the same in either order of the columns. Its
# state goes in by setState the same way: declined, the sampler as it was,
# and forced, that split merged into one leaf, the trees the forced warm
# start's; refused only where the state's record says f could not be
# missing, on the sampler's grid or across grids
local({
  set.seed(4L, sample.kind = "Rejection")
  n <- 200L
  noMissing <- data.frame(
    a = runif(n),
    f = factor(sample(letters[1L:4L], n, TRUE))
  )
  withMissing <- noMissing
  withMissing$f[sample(n, 60L)] <- NA
  y <- noMissing$a + is.na(withMissing$f) * 2 + rnorm(n, 0, 0.2)
  control <- dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 3L,
    n.burn = 0L,
    keepTrees = TRUE,
    verbose = FALSE
  )
  make <- function(data) {
    dbarts::dbarts(y ~ ., data, n.trees = 30L, control = control)
  }
  donor <- make(withMissing)
  invisible(donor$run(80L, 3L))
  expect_true(runUntil(donor, function() {
    any(grepl("pruned", lineOf(make(noMissing), donor), fixed = TRUE))
  }))
  outcome <- function(columns) {
    list(
      make(noMissing[, columns])$installTrees(donor),
      lineOf(make(noMissing[, columns]), donor)
    )
  }
  inOrder <- outcome(c("a", "f"))
  expect_false(inOrder[[1L]])
  expect_true(grepl("pruned", inOrder[[2L]], fixed = TRUE))
  expect_identical(outcome(c("f", "a")), inOrder)

  donor$storeState()
  st <- donor$state
  expect_identical(attr(st, "missing.columns"), c(FALSE, TRUE))
  # built twice the same way, two recipients are the same sampler
  recipientOf <- function() {
    dbarts::dbarts(
      y ~ .,
      noMissing,
      n.trees = 30L,
      control = control,
      seed = 5L
    )
  }
  declined <- list(value = FALSE, visible = TRUE)
  forced <- list(value = NULL, visible = FALSE)
  inconsistent <- "state is not consistent with this sampler"
  recipient <- recipientOf()
  twin <- recipientOf()
  field <- recipient$state
  expect_identical(withVisible(recipient$setState(st)), declined)
  expect_identical(recipient$state, field)
  expect_identical(stateOf(recipient), stateOf(twin))
  expect_identical(recipient$run(0L, 3L), twin$run(0L, 3L))
  expect_identical(
    withVisible(recipient$setState(st, forceUpdate = TRUE)),
    forced
  )
  expect_true(recipient$setState(recipient$state))
  # the donor's last kept draw, its live trees, which the state holds
  warm <- recipientOf()
  expect_null(warm$installTrees(donor, samples = 3L, forceUpdate = TRUE))
  expect_equal(
    recipient$getTrees(current = TRUE),
    warm$getTrees(current = TRUE)
  )

  # the answers of an unforced and then a forced setState of a state into a
  # sampler `build` makes, or the error of each; after an error the sampler
  # is its twin that made no call: its state field, the state its engine
  # holds and its next draws
  answersOf <- function(state, build = recipientOf) {
    sampler <- build()
    field <- sampler$state
    answers <- lapply(c(FALSE, TRUE), function(force) {
      tryCatch(
        withVisible(sampler$setState(state, forceUpdate = force)),
        error = conditionMessage
      )
    })
    if (identical(answers[[1L]], inconsistent)) {
      twin <- build()
      expect_identical(sampler$state, field)
      expect_identical(stateOf(sampler), stateOf(twin))
      expect_identical(sampler$run(0L, 3L), twin$run(0L, 3L))
    }
    answers
  }
  recordedAs <- function(record) {
    state <- st
    attr(state, "missing.columns") <- record
    state
  }
  expect_identical(
    answersOf(recordedAs(c(TRUE, FALSE))),
    list(inconsistent, inconsistent)
  )
  expect_identical(
    answersOf(recordedAs(c(FALSE, TRUE))),
    list(declined, forced)
  )
  expect_identical(answersOf(recordedAs(NULL)), list(declined, forced))

  # across grids: the sampler's points on a are three of its own, and not
  # every threshold the state holds on a is one of them
  coarseOf <- function() {
    sampler <- recipientOf()
    points <- attr(stateOf(sampler), "cutPoints")[[1L]][c(25L, 50L, 75L)]
    sampler$setCutPoints(points, 1L)
    sampler
  }
  forest <- st[[1L]]$forests[[1L]]
  values <- readBin(forest$tree.values, "double", length(forest$tree.vars))
  coarse <- attr(stateOf(coarseOf()), "cutPoints")[[1L]]
  expect_identical(length(coarse), 3L)
  expect_false(all(values[forest$tree.vars == 1L] %in% coarse))
  expect_identical(
    answersOf(recordedAs(c(FALSE, FALSE)), coarseOf),
    list(inconsistent, inconsistent)
  )
  expect_identical(answersOf(st, coarseOf), list(declined, forced))
})

# ---- columns -----------------------------------------------------------------

reordered <- frame[, c("o", "f", "b", "a")]
recipient <- make(reordered)
expect_true(recipient$installTrees(donor))
expect_identical(routesOf(recipient, reordered), routesOf(inOrder, frame))
expect_identical(lineOf(make(reordered), donor), taken)
# a column the recipient adds is no change
wider <- cbind(frame, c = runif(n))
recipient <- make(wider)
expect_true(recipient$installTrees(donor))
expect_identical(routesOf(recipient, wider), routesOf(inOrder, frame))
# a column the recipient lacks: declined, the sampler as it was; forced, each
# topmost split on it cut back, the line naming the column
narrower <- frame[, c("a", "f", "o")]
recipient <- make(narrower)
before <- stateOf(recipient)
expect_false(recipient$installTrees(donor))
expect_identical(stateOf(recipient), before)
line <- lineOf(make(narrower), donor)
expect_true(grepl("pruned", line, fixed = TRUE))
expect_true(grepl("; donor columns not in this fit: b$", line))
recipient <- make(narrower)
expect_null(recipient$installTrees(donor, forceUpdate = TRUE))
expect_false(any(stateOf(recipient)[[1L]]$forests[[1L]]$tree.vars < -1L))

# ---- an unordered factor -----------------------------------------------------

# levels in another order and one the donor never had, which no row holds:
# clean, every row routed as the donor routes it
relabeled <- frame
relabeled$f <- factor(
  as.character(frame$f),
  levels = c("e", "z", "d", "c", "b", "a")
)
recipient <- make(relabeled)
expect_true(recipient$installTrees(donor))
expect_identical(routesOf(recipient, relabeled), routesOf(inOrder, frame))
maps <- mapsOf(recipient, donor)
expect_identical(maps$levels[[3L]], c(6L, 5L, 4L, 3L, 1L))
expect_identical(maps$unseen[[3L]], 2L)
# the new level's side is drawn from the chain's generator: the same seed,
# the same sides
sidesOf <- function(seed) {
  set.seed(seed)
  recipient <- make(relabeled)
  recipient$installTrees(donor)
  stateOf(recipient)[[1L]]$forests[[1L]]$tree.values
}
expect_identical(sidesOf(3L), sidesOf(3L))
# and over seeds it falls on both sides ("z" is the recipient's second level)
unseenSides <- unlist(lapply(1L:4L, function(seed) {
  set.seed(seed)
  recipient <- make(relabeled)
  recipient$installTrees(donor)
  trees <- recipient$getTrees(current = TRUE)
  substr(trees$directions[!is.na(trees$directions)], 2L, 2L)
}))
expect_true(all(c("L", "R") %in% unseenSides))
# donor levels the recipient lacks: a split that parts the levels both have
# stays, and one that keeps them on one side is cut back. One shared level,
# "a", beside one the donor never had: every split on the factor is cut back
fewer <- frame
fewer$f <- factor(ifelse(frame$f == "a", "a", "q"))
line <- lineOf(make(fewer), donor)
expect_true(grepl("pruned", line, fixed = TRUE))
expect_false(make(fewer)$installTrees(donor))
recipient <- make(fewer)
expect_null(recipient$installTrees(donor, forceUpdate = TRUE))
expect_false(any(stateOf(recipient)[[1L]]$forests[[1L]]$tree.vars == 3L))
# "e" merged into "d": clean where every node of the donor holds a row once the
# rows of "e" go where those of "d" do, so no split on the factor is left with
# one side, and declined where a node is left with none
merged <- frame
merged$f <- factor(sub("e", "d", as.character(frame$f)))
asDonors <- merged
asDonors$f <- factor(as.character(merged$f), levels = levels(frame$f))
holdsMerged <- function(sampler) all(routesOf(sampler, asDonors) > 0)
expect_identical(make(merged)$installTrees(donor), holdsMerged(inOrder))
# a donor of a few trees with no such node: one chain can keep a split that
# parts "d" from "e", so each try is a new one
liveOnly <- control
liveOnly@keepTrees <- FALSE
makeFew <- function(data) {
  dbarts::dbarts(y ~ ., data, n.trees = 3L, control = liveOnly)
}
isClean <- FALSE
for (try in 1L:100L) {
  liveOnly@seed <- try
  clean <- makeFew(frame)
  invisible(clean$run(60L, 1L))
  isClean <- any(clean$getTrees(current = TRUE)$var == 3L) && holdsMerged(clean)
  if (isClean) {
    break
  }
}
expect_true(isClean)
expect_true(makeFew(merged)$installTrees(clean))

# a pooled factor, its levels reversed: clean, every row routed alike
pooled <- data.frame(
  a = runif(n),
  g = factor(
    sample(sprintf("L%02d", 1L:80L), n, TRUE),
    sprintf("L%02d", 1L:80L)
  )
)
yPooled <- pooled$a + as.integer(pooled$g) %% 3L + rnorm(n, 0, 0.3)
pooledDonor <- make(pooled, yPooled)
invisible(pooledDonor$run(60L, 5L))
inOrderPooled <- make(pooled, yPooled)
expect_true(inOrderPooled$installTrees(pooledDonor))
reversed <- pooled[, c("g", "a")]
reversed$g <- factor(as.character(reversed$g), rev(levels(pooled$g)))
recipient <- make(reversed, yPooled)
expect_true(recipient$installTrees(pooledDonor))
expect_identical(
  routesOf(recipient, reversed),
  routesOf(inOrderPooled, pooled)
)

# a donor's factor of codes, which the recipient lacks, is cut back at the
# level count its engine recorded, not the codes its data holds now
codes <- cbind(
  u = runif(n),
  v = as.numeric(sample(0L:69L, n, TRUE)),
  w = as.numeric(sample(0L:69L, n, TRUE))
)
attr(codes, "varTypes") <- c(0L, 1L, 1L)
yCodes <- codes[, "u"] + (codes[, "v"] %% 3) / 2 + rnorm(n, 0, 0.2)
codesDonor <- dbarts::dbarts(codes, yCodes, n.trees = 20L, control = control)
invisible(codesDonor$run(40L, 5L))
codesDonor$setPredictor(pmin(codes[, "v"], 39), 2L)
lacking <- codes[, c("u", "w")]
attr(lacking, "varTypes") <- c(0L, 1L)
expect_true(grepl(
  "; donor columns not in this fit: v$",
  lineOf(
    dbarts::dbarts(lacking, yCodes, n.trees = 20L, control = control),
    codesDonor
  )
))

# ---- an ordered factor -------------------------------------------------------

# a level added below the donor's: every cut has one place, clean
lower <- frame
lower$o <- factor(as.integer(frame$o), levels = 0L:4L, ordered = TRUE)
recipient <- make(lower)
expect_true(recipient$installTrees(donor))
expect_identical(routesOf(recipient, lower), routesOf(inOrder, frame))
# the labels in another order: a cut that parts them otherwise has no place
backward <- frame
backward$o <- factor(
  as.character(frame$o),
  c("2", "1", "3", "4"),
  ordered = TRUE
)
expect_identical(
  mapsOf(make(backward), donor)$cuts[[4L]],
  c(NA, 2L, 3L)
)

# ---- linear leaves -----------------------------------------------------------

linearOn <- function(data, columns) {
  make(data, leaf.prior = linear(columns = columns))
}
linearDonor <- linearOn(frame, c("a", "b"))
invisible(linearDonor$run(40L, 5L))
slopesOf <- function(sampler) {
  matrix(stateOf(sampler)[[1L]]$forests[[1L]]$tree.params, 2L)
}
inOrderLinear <- linearOn(frame, c("a", "b"))
expect_true(inOrderLinear$installTrees(linearDonor))
recipient <- linearOn(reordered, c("b", "a"))
expect_true(recipient$installTrees(linearDonor))
expect_identical(slopesOf(recipient), slopesOf(inOrderLinear)[2L:1L, ])
expect_identical(
  lineOf(linearOn(reordered, "a"), linearDonor),
  paste0(taken, "; slopes left behind")
)
expect_false(linearOn(reordered, "a")$installTrees(linearDonor))

# ---- DART --------------------------------------------------------------------

dartOn <- function(data) {
  make(data, split.probs = dart())
}
dartDonor <- dartOn(frame)
invisible(dartDonor$run(20L, 5L))
# the weights follow their columns
dartWeightsOf <- function(sampler) {
  stateOf(sampler)[[1L]]$dart.probabilities
}
inOrderDart <- dartOn(frame)
expect_true(inOrderDart$installTrees(dartDonor))
recipient <- dartOn(reordered)
expect_true(recipient$installTrees(dartDonor))
expect_identical(
  dartWeightsOf(recipient),
  dartWeightsOf(inOrderDart)[match(names(reordered), names(frame))]
)
expect_identical(
  lineOf(dartOn(wider), dartDonor),
  paste0(taken, "; DART weights started fresh")
)
# weights over another set of columns start fresh, a narrower one's too
expect_true(grepl(
  "; DART weights started fresh",
  lineOf(dartOn(narrower), dartDonor),
  fixed = TRUE
))

# ---- bart --------------------------------------------------------------------

fit <- dbarts::bart(
  y ~ .,
  data.frame(y = y, frame),
  n.trees = 20L,
  n.samples = 5L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L,
  keepSampler = TRUE,
  verbose = FALSE
)
said <- capture.output(
  refit <- dbarts::bart(
    y ~ .,
    data.frame(y = y, narrower),
    n.trees = 20L,
    n.samples = 5L,
    n.burn = 10L,
    n.chains = 1L,
    n.threads = 1L,
    warm.start = fit,
    verbose = TRUE
  )
)
expect_true(any(grepl("donor columns not in this fit: b", said, fixed = TRUE)))

# ---- the other families ------------------------------------------------------

# ordinal, nbinom and hurdle.lognormal take a donor and grow from the root;
# multinomial grows from the root and refuses a donor before it builds its
# forests, one a category
xFamily <- as.matrix(frame[, c("a", "b")])
familyArgs <- function(..., verbose = FALSE) {
  list(
    n.trees = 5L,
    n.samples = 3L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = verbose,
    ...
  )
}
familyDonor <- do.call(
  dbarts::bart,
  c(list(xFamily, y), familyArgs(keepSampler = TRUE))
)
responses <- list(
  ordinal = cut(y, 3L, labels = FALSE, ordered_result = TRUE),
  nbinom = rpois(n, exp(frame$a)),
  hurdle.lognormal = ifelse(frame$b > 0.3, exp(frame$a), 0),
  multinomial = factor(sample(c("p", "q", "r"), n, TRUE)),
  multinomial = t(rmultinom(n, 3L, c(0.2, 0.3, 0.5)))
)
fitsOf <- function(fit) {
  if (inherits(fit, "bartHurdle")) {
    list(fit$zero$yhat.train, fit$positive$yhat.train)
  } else {
    fit$yhat.train
  }
}
# each start differs from the cold fit of its seed and repeats under it; a
# donor's trees go in, as the verbose line says
for (k in seq_along(responses)) {
  family <- names(responses)[k]
  fitWith <- function(...) {
    do.call(
      dbarts::bart,
      c(
        list(xFamily, responses[[k]], family = family),
        familyArgs(seed = 11L, ...)
      )
    )
  }
  cold <- fitsOf(fitWith())
  grown <- fitsOf(fitWith(n.grow.sweeps = 2L))
  expect_false(isTRUE(all.equal(grown, cold)), info = family)
  expect_identical(grown, fitsOf(fitWith(n.grow.sweeps = 2L)), info = family)
  if (family == "multinomial") {
    expect_error(
      fitWith(warm.start = familyDonor),
      "'warm.start' does not support a multi-forest sampler: this one carries 3 forests",
      fixed = TRUE,
      info = family
    )
    next
  }
  said <- capture.output(
    warm <- fitWith(warm.start = familyDonor, verbose = TRUE)
  )
  expect_true(
    any(grepl("^warm start: 5 of 5 donor trees taken", said)),
    info = family
  )
  expect_false(isTRUE(all.equal(fitsOf(warm), cold)), info = family)
  expect_identical(
    fitsOf(warm),
    fitsOf(fitWith(warm.start = familyDonor)),
    info = family
  )
}
# a hurdle donor gives each part its own; outside a hurdle fit it is refused
hurdleDonor <- do.call(
  dbarts::bart,
  c(
    list(xFamily, responses$hurdle.lognormal, family = "hurdle.lognormal"),
    familyArgs(keepSampler = TRUE)
  )
)
said <- capture.output(
  hurdleFit <- do.call(
    dbarts::bart,
    c(
      list(xFamily, responses$hurdle.lognormal, family = "hurdle.lognormal"),
      familyArgs(warm.start = hurdleDonor, verbose = TRUE)
    )
  )
)
expect_identical(sum(grepl("^warm start: 5 of 5 donor trees taken", said)), 2L)
expect_identical(class(hurdleFit), "bartHurdle")
# each part starts from the donor's part of its own kind: the fit is, part by
# part, the one that part's sampler gives as the donor of both
partsFrom <- function(donor) {
  fit <- do.call(
    dbarts::bart,
    c(
      list(xFamily, responses$hurdle.lognormal, family = "hurdle.lognormal"),
      familyArgs(warm.start = donor, seed = 7L)
    )
  )
  list(zero = fit$zero$yhat.train, positive = fit$positive$yhat.train)
}
byPart <- partsFrom(hurdleDonor)
expect_identical(byPart$zero, partsFrom(hurdleDonor$zero)$zero)
expect_identical(byPart$positive, partsFrom(hurdleDonor$positive)$positive)
# each part's call names the user's donor, so update() refits that part
called <- dbarts::bart(
  xFamily,
  responses$hurdle.lognormal,
  family = "hurdle.lognormal",
  n.trees = 5L,
  n.samples = 3L,
  n.burn = 2L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  warm.start = hurdleDonor
)
expect_identical(called$zero$call$warm.start, quote(hurdleDonor$zero))
expect_identical(called$positive$call$warm.start, quote(hurdleDonor$positive))
expect_true(is.list(update(called$positive, n.samples = 2L)))
called <- update(called, warm.start = hurdleDonor$positive)
expect_identical(called$zero$call$warm.start, quote(hurdleDonor$positive))
expect_identical(called$positive$call$warm.start, quote(hurdleDonor$positive))
expect_error(
  do.call(
    dbarts::bart,
    c(list(xFamily, y), familyArgs(warm.start = hurdleDonor))
  ),
  "'warm.start' is a hurdle fit, which holds two samplers; give its $zero or $positive part",
  fixed = TRUE
)
expect_true(
  is.list(do.call(
    dbarts::bart,
    c(list(xFamily, y), familyArgs(warm.start = hurdleDonor$positive))
  ))
)
