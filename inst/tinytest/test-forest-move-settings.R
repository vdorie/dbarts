# A forest's own proposal.probs, n.perturb.cuts and treeShift: each one stated
# governs its forest and each one left out takes the control's, which
# setControl changes on the forests that state none. Twins pin each path
# bitwise: a forest stating X under a control holding Y draws what the
# control holding X draws.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(17L)
n <- 60L
x <- matrix(runif(n * 3L), n, 3L, dimnames = list(NULL, c("a", "b", "c")))
dat <- data.frame(x, z = factor(sample(c("t", "c"), n, TRUE)))
dat$y <- sin(3 * dat$a) + dat$b - dat$c + 0.3 * rnorm(n)
labels <- cut(dat$a + 0.2 * rnorm(n), 3L, labels = FALSE)
counts <- sapply(1:3, function(k) as.integer(labels == k))

shipped <- c(birth_death = 0.6, change = 0.4)
moving <- c(
  birth_death = 0.4,
  swap = 0.1,
  change = 0.2,
  perturb = 0.2,
  rule_gibbs = 0.1,
  birth = 0.45
)
# rule_gibbs does nothing on the variance forest's leaves, which refuses it
varianceMoving <- c(birth_death = 0.5, swap = 0.1, change = 0.2, perturb = 0.2)
frozen <- c(birth_death = 0, swap = 0, change = 0, perturb = 0, rule_gibbs = 0)

forest <- dbarts::dbartsForests$forest
varianceForest <- dbarts::dbartsForests$varianceForest
ctl <- function(...) {
  dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.burn = 0L,
    n.samples = 3L,
    updateState = FALSE,
    ...
  )
}
# `mean` states the first forest's settings, `second` the basis forest's and
# `variance` the variance forest's; NULL is not stated
build <- function(
  kind,
  control,
  mean = list(),
  second = mean,
  variance = list(),
  n.trees = 4L
) {
  set.seed(23L)
  first <- forest(
    proposal.probs = mean$proposal.probs,
    n.perturb.cuts = mean$n.perturb.cuts,
    treeShift = mean$treeShift
  )
  switch(
    kind,
    one = dbarts::dbarts(
      y ~ a + b + c,
      dat,
      forests = list(first),
      control = control,
      n.trees = n.trees
    ),
    hetero = dbarts::dbarts(
      y ~ a + b + c,
      dat,
      forests = list(first),
      variance = varianceForest(
        n.trees = 3L,
        proposal.probs = variance$proposal.probs,
        n.perturb.cuts = variance$n.perturb.cuts
      ),
      control = control,
      n.trees = n.trees
    ),
    two = dbarts::dbarts(
      y ~ a + b + c,
      dat,
      forests = list(
        first,
        forest(
          a + b,
          basis = z,
          proposal.probs = second$proposal.probs,
          n.perturb.cuts = second$n.perturb.cuts,
          treeShift = second$treeShift
        )
      ),
      control = control,
      n.trees = n.trees
    ),
    multi = dbarts::dbarts(
      dbarts::dbartsData(x, counts = counts),
      family = "multinomial",
      forests = list(first),
      control = control,
      n.trees = n.trees
    ),
    dart = dbarts::dbarts(
      y ~ a + b + c,
      dat,
      forests = list(first),
      split.probs = dart(),
      control = control,
      n.trees = n.trees
    )
  )
}
# a run, then the live sampler's continuation, which its copy and its reload
# after storeState run as well, the two re-created ones bitwise and the live
# one to its fits' reassociation; `setup` acts between the run and the rest
draws <- function(sampler, setup = NULL) {
  set.seed(29L)
  first <- sampler$run(20L, 3L)
  if (!is.null(setup)) {
    setup(sampler)
  }
  sampler$storeState()
  duplicate <- sampler$copy()
  reloaded <- reloadOf(sampler)
  continued <- lapply(list(sampler, duplicate, reloaded), function(s) {
    set.seed(31L)
    s$run(0L, 3L)
  })
  expect_identical(continued[[3L]], continued[[2L]])
  expect_equal(continued[[2L]], continued[[1L]])
  sampler$storeState()
  list(first = first, continued = continued, state = sampler$state)
}
# the control's three settings set from `args`, the rest kept
restate <- function(sampler, args) {
  given <- do.call(ctl, args)
  control <- sampler$control
  control@proposal.probs <- given@proposal.probs
  control@n.perturb.cuts <- given@n.perturb.cuts
  control@levelGibbs <- given@levelGibbs
  sampler$setControl(control)
}
restated <- function(sampler, args) {
  restate(sampler, args)
  sampler
}

# ---- cross-twins: a forest's own is the control's, on every path ----

cases <- list(
  mixture = list(
    x = list(proposal.probs = moving),
    y = list(proposal.probs = shipped)
  ),
  window3 = list(
    x = list(n.perturb.cuts = 3),
    y = list(proposal.probs = moving, n.perturb.cuts = 1)
  ),
  windowInf = list(
    x = list(n.perturb.cuts = Inf),
    y = list(proposal.probs = moving, n.perturb.cuts = 1)
  ),
  always = list(x = list(treeShift = "always"), y = list(treeShift = "never")),
  never = list(x = list(treeShift = "never"), y = list(treeShift = "always")),
  frozenAlways = list(
    x = list(proposal.probs = frozen, treeShift = "always"),
    y = list(proposal.probs = shipped, treeShift = "never")
  ),
  frozenNever = list(
    x = list(proposal.probs = frozen, treeShift = "never"),
    y = list(proposal.probs = shipped, treeShift = "always")
  )
)
for (kind in c("one", "hetero", "two", "multi")) {
  for (case in names(cases)) {
    X <- cases[[case]]$x
    Y <- cases[[case]]$y
    # a control's written setting that every forest taking it states its own
    # of is refused at creation, so the control holds the default there
    # (shipped is the default mixture, 1 the default window); the variance
    # forest reads the control's mixture and window where it states none, and
    # takes no treeShift
    unread <- names(X)
    if (kind == "hetero") {
      unread <- intersect(unread, "treeShift")
    }
    held <- Y[setdiff(names(Y), unread)]
    stated <- draws(build(kind, do.call(ctl, held), mean = X))
    info <- paste(kind, case)
    # the twin's variance forest states what the control held
    twin <- build(
      kind,
      do.call(ctl, modifyList(Y, X)),
      variance = Y[setdiff(names(X), "treeShift")]
    )
    expect_identical(stated, draws(twin), info = info)
    expect_false(
      identical(stated, draws(build(kind, do.call(ctl, Y)))),
      info = info
    )
  }
}
# the variance forest's, against a twin whose mean forest states the control's
cases$mixture$x <- list(proposal.probs = varianceMoving)
for (case in c("mixture", "window3", "windowInf")) {
  X <- cases[[case]]$x
  Y <- cases[[case]]$y
  stated <- draws(build("hetero", do.call(ctl, Y), variance = X))
  twin <- build("hetero", do.call(ctl, modifyList(Y, X)), mean = Y[names(X)])
  expect_identical(stated, draws(twin), info = case)
  expect_false(
    identical(stated, draws(build("hetero", do.call(ctl, Y)))),
    info = case
  )
}

# a stated "auto" is not an unstated one: on a forest frozen by its own
# mixture it takes the step under a control's "never", which the second forest
# reads
autoFrozen <- list(proposal.probs = frozen, treeShift = "auto")
besideShipped <- function(control, mean) {
  draws(build(
    "two",
    control,
    mean = mean,
    second = list(proposal.probs = shipped)
  ))
}
expect_identical(
  besideShipped(ctl(treeShift = "never"), autoFrozen),
  besideShipped(ctl(), autoFrozen)
)
expect_false(identical(
  besideShipped(ctl(treeShift = "never"), autoFrozen),
  besideShipped(ctl(treeShift = "never"), autoFrozen["proposal.probs"])
))
rm(besideShipped)

# ---- forests apart ----

meanShape <- function(sampler) {
  trees <- sampler$getTrees()
  trees$value[trees$var == -1L] <- NA
  trees
}
varianceShape <- function(sampler) {
  sampler$storeState()
  chainState <- sampler$state[[1L]]
  splits <- chainState$variance.vars >= 0L
  list(
    chainState$variance.vars,
    chainState$variance.sizes,
    matrix(chainState$variance.values, 8L)[, splits, drop = FALSE]
  )
}
sweepsMoved <- function(sampler, shapeOf) {
  at <- shapeOf(sampler)
  moved <- 0L
  for (sweep in seq_len(15L)) {
    invisible(sampler$run(0L, 1L))
    moved <- moved + !identical(shapeOf(sampler), at)
  }
  moved
}
# a control frozen after some sweeps holds the forest that states no mixture
# and leaves the one that states its own moving
apart <- build(
  "hetero",
  ctl(),
  variance = list(proposal.probs = varianceMoving)
)
invisible(apart$run(20L, 1L))
restate(apart, list(proposal.probs = frozen))
expect_identical(sweepsMoved(apart, meanShape), 0L)
expect_true(sweepsMoved(apart, varianceShape) > 0L)
apart <- build("hetero", ctl(), mean = list(proposal.probs = moving))
invisible(apart$run(20L, 1L))
restate(apart, list(proposal.probs = frozen))
expect_true(sweepsMoved(apart, meanShape) > 0L)
expect_identical(sweepsMoved(apart, varianceShape), 0L)
# a second forest frozen by its own stays stumps while the first grows
apart <- build("two", ctl(), second = list(proposal.probs = frozen))
invisible(apart$run(20L, 1L))
trees <- apart$getTrees()
expect_true(all(trees$var[trees$forest == 2L] == -1L))
expect_true(any(trees$var[trees$forest == 1L] != -1L))
rm(apart, trees)

# ---- setControl reaches exactly the forests that state none ----

changes <- list(
  mixture = list(
    x = list(proposal.probs = moving),
    y = list(),
    z = list(proposal.probs = frozen)
  ),
  window = list(
    x = list(n.perturb.cuts = 3),
    y = list(proposal.probs = moving),
    z = list(proposal.probs = moving, n.perturb.cuts = Inf)
  ),
  treeShift = list(
    x = list(treeShift = "never"),
    y = list(),
    z = list(treeShift = "always")
  )
)
for (change in names(changes)) {
  X <- changes[[change]]$x
  Y <- changes[[change]]$y
  Z <- changes[[change]]$z
  # before any run: the first forest states X, the other takes Z
  expect_identical(
    draws(restated(
      build("two", do.call(ctl, Y), mean = X, second = list()),
      Z
    )),
    draws(build("two", do.call(ctl, Y), mean = X, second = Z[names(X)])),
    info = change
  )
  # created under Y, then given Z, as created under Z
  for (kind in c("one", "hetero", "two", "multi", "dart")) {
    expect_identical(
      draws(restated(build(kind, do.call(ctl, Y)), Z)),
      draws(build(kind, do.call(ctl, Z))),
      info = paste(kind, change)
    )
  }
  if (change != "treeShift") {
    expect_identical(
      draws(restated(build("hetero", do.call(ctl, Y), mean = X), Z)),
      draws(build("hetero", do.call(ctl, Y), mean = X, variance = Z[names(X)])),
      info = change
    )
  }
  # one entry states every category forest's, which setControl then leaves:
  # a setting that no forest would take is refused, naming $setForest
  multi <- build("multi", do.call(ctl, Y), mean = X)
  expect_error(
    restate(multi, Z),
    paste0("$setForest(", names(X), " = )"),
    fixed = TRUE,
    info = change
  )
  expect_identical(
    draws(multi),
    draws(build("multi", do.call(ctl, Y), mean = X)),
    info = change
  )
}
# a control equal to the one in force, or one stating no mixture, passes where
# every forest states its own; so does a mixture one forest would take
stated <- build(
  "two",
  ctl(),
  mean = list(proposal.probs = moving),
  second = list(proposal.probs = moving)
)
stated$setControl(stated$control)
expect_identical(stated$control@proposal.probs, ctl()@proposal.probs)
noMixture <- ctl()
noMixture@n.samples <- 4L
stated$setControl(noMixture)
expect_identical(stated$control@n.samples, 4L)
# a written mixture differing from the one in force: refused before anything
# changes, with one forest stating none the second takes it
expect_error(
  stated$setControl(ctl(proposal.probs = frozen)),
  "$setForest(forest, proposal.probs = )",
  fixed = TRUE
)
expect_identical(stated$control@proposal.probs, ctl()@proposal.probs)
partly <- build(
  "two",
  ctl(),
  mean = list(proposal.probs = moving),
  second = list()
)
partly$setControl(ctl(proposal.probs = frozen))
expect_identical(unname(partly$control@proposal.probs[["birth_death"]]), 0)
rm(stated, partly)
# creation refuses the same case: a control's written setting that every
# forest states its own of, and takes one forest leaving it to the control
expect_error(
  build(
    "two",
    ctl(proposal.probs = frozen),
    mean = list(proposal.probs = moving)
  ),
  "'proposal.probs' is given to the control and every forest states its own",
  fixed = TRUE
)
expect_error(
  build(
    "one",
    ctl(proposal.probs = frozen),
    mean = list(proposal.probs = moving)
  ),
  "every forest states its own",
  fixed = TRUE
)
expect_error(
  build("one", ctl(n.perturb.cuts = 3L), mean = list(n.perturb.cuts = 2L)),
  "'n.perturb.cuts' is given to the control and every forest states its own",
  fixed = TRUE
)
# the default's own value, written on the control, is refused as any other
# value is, as 'n.trees' and 'power' are; a control stating no setting passes
expect_error(
  build(
    "two",
    ctl(proposal.probs = ctl()@proposal.probs),
    mean = list(proposal.probs = moving),
    second = list(proposal.probs = moving)
  ),
  "'proposal.probs' is given to the control and every forest states its own",
  fixed = TRUE
)
expect_error(
  build(
    "one",
    ctl(n.perturb.cuts = ctl()@n.perturb.cuts),
    mean = list(n.perturb.cuts = 2L)
  ),
  "'n.perturb.cuts' is given to the control and every forest states its own",
  fixed = TRUE
)
expect_silent(build(
  "one",
  ctl(),
  mean = list(proposal.probs = moving, n.perturb.cuts = 2L)
))
# the variance forest reads the control where it states none
expect_silent(build(
  "hetero",
  ctl(proposal.probs = frozen),
  mean = list(proposal.probs = moving)
))
expect_silent(build(
  "two",
  ctl(proposal.probs = frozen),
  mean = list(proposal.probs = moving),
  second = list()
))
expect_silent(build("one", ctl(), mean = list(proposal.probs = moving)))
# a moving mixture and treeShift changed together take the prior install,
# which installs the mode with them
for (kind in c("one", "hetero")) {
  expect_identical(
    draws(restated(
      build(kind, ctl(treeShift = "never")),
      list(proposal.probs = moving, treeShift = "always")
    )),
    draws(build(kind, ctl(proposal.probs = moving, treeShift = "always"))),
    info = kind
  )
}
# a DART sampler takes a change after some sweeps, its copy and its reload
# running what it runs
dartSampler <- build("dart", ctl())
invisible(draws(dartSampler, function(s) {
  expect_null(restate(s, list(proposal.probs = moving, treeShift = "always")))
}))
expect_identical(dartSampler$control@proposal.probs, moving)
expect_true(dartSampler$control@levelGibbs)
rm(dartSampler)

# treeShift alone takes the move install, which leaves a sigma a host wrote
# to the engine alone; with the mixture the prior install puts the model's
# fixed value back
fixedSigma <- function(args) {
  sampler <- dbarts::dbarts(
    y ~ a + b + c,
    dat,
    family = gaussian(sigma = fixed(1)),
    control = ctl()
  )
  .Call(dbarts:::C_dbarts_bartcore_setSigma, sampler$getPointer(), 0.3)
  restate(sampler, args)
  sampler$run(0L, 1L)$sigma
}
expect_equal(fixedSigma(list(treeShift = "always")), 0.3)
expect_equal(fixedSigma(list(treeShift = "always", proposal.probs = moving)), 1)

# ---- no partial writes ----

# three entries, for a sampler of one forest
wrongCount <- function(sampler) {
  model <- sampler$model
  record <- model@forests[[1L]]
  record@moves <- list(
    proposal.probs = moving,
    n.perturb.cuts = 3,
    levelGibbs = TRUE
  )
  model@forests <- rep(list(record), 3L)
  model
}
handed <- build("hetero", ctl())
expect_error(
  .Call(
    dbarts:::C_dbarts_bartcore_setMoveSettings,
    handed$getPointer(),
    handed$control,
    wrongCount(handed)
  ),
  "do not match this sampler's forests"
)
model <- wrongCount(handed)
model@tree.prior@power <- 3
expect_error(
  .Call(
    dbarts:::C_dbarts_bartcore_setModel,
    handed$getPointer(),
    model,
    handed$data,
    handed$control
  ),
  "do not match this sampler's forests"
)
expect_identical(draws(handed), draws(build("hetero", ctl())))
rm(handed, model)
# a refused install through setControl rolls the stored control back
handed <- build("one", ctl())
recorded <- handed$model
# records stating only the mode, so that a forest would take the mixture and
# the engine's refusal is the one reached
wrongRecords <- wrongCount(handed)
for (position in seq_along(wrongRecords@forests)) {
  wrongRecords@forests[[position]]@moves <- list(levelGibbs = TRUE)
}
handed$model <- wrongRecords
expect_error(
  restate(handed, list(proposal.probs = frozen)),
  "do not match this sampler's forests"
)
expect_identical(
  unname(handed$control@proposal.probs),
  c(0.6, 0, 0.4, 0, 0, 0.5)
)
handed$model <- recorded
expect_identical(draws(handed), draws(build("one", ctl())))
rm(handed, recorded)

# ---- the prior installs keep a forest's own ----

all3 <- list(proposal.probs = moving, n.perturb.cuts = 3, treeShift = "always")
expect_identical(
  draws(build("one", ctl(), mean = all3), function(s) s$setModel(s$model)),
  draws(build("one", ctl(), mean = all3))
)
newHyperprior <- function(s) s$setLeafPrior(normal(k = chi(df = 2, scale = 3)))
expect_identical(
  draws(build("one", ctl(), mean = all3), newHyperprior),
  draws(build("one", do.call(ctl, all3)), newHyperprior)
)

# ---- refusals ----

refusals <- list(
  list(
    list(proposal.probs = c(birth_death = 0.9, change = 0.4)),
    "'proposal.probs'"
  ),
  list(
    list(proposal.probs = c(birth_death = 0.9, change = 0.1, birth = 2)),
    "'proposal.probs'"
  ),
  list(list(proposal.probs = c(walk = 1)), "'proposal.probs'"),
  list(list(n.perturb.cuts = 0), "'n.perturb.cuts'"),
  list(list(n.perturb.cuts = 1.5), "'n.perturb.cuts'"),
  list(list(n.perturb.cuts = 70000), "'n.perturb.cuts'"),
  list(list(n.perturb.cuts = "3"), "'n.perturb.cuts'"),
  list(list(treeShift = "sometimes"), "'treeShift'"),
  list(list(treeShift = TRUE), "'treeShift'")
)
for (refusal in refusals) {
  bad <- refusal[[1L]]
  expect_error(
    build("two", ctl(), second = bad),
    paste0("forest \"z\"'s ", refusal[[2L]]),
    fixed = TRUE
  )
  expect_error(
    dbarts::dbarts(
      y ~ forest(
        a + b,
        n.perturb.cuts = bad$n.perturb.cuts,
        treeShift = bad$treeShift,
        proposal.probs = bad$proposal.probs
      ) +
        forest(a, basis = z),
      dat,
      control = ctl()
    ),
    paste0("forest 1's ", refusal[[2L]]),
    fixed = TRUE
  )
}
expect_error(
  dbarts::dbarts(
    y ~ a + b + c,
    dat,
    forests = list(
      main = forest(n.perturb.cuts = 0),
      modifier = forest(a, basis = z)
    ),
    control = ctl()
  ),
  "forest \"main\"'s 'n.perturb.cuts'",
  fixed = TRUE
)
expect_error(
  build("hetero", ctl(), variance = list(proposal.probs = moving)),
  "varianceForest()'s 'proposal.probs' gives 'rule_gibbs' a positive share",
  fixed = TRUE
)
expect_error(
  build("hetero", ctl(), variance = list(n.perturb.cuts = -1)),
  "varianceForest()'s 'n.perturb.cuts'",
  fixed = TRUE
)
expect_error(varianceForest(treeShift = "always"), "unused argument")
# a monotone forest's stated mixture is never rewritten, the package
# default's included
for (stated in list(moving, shipped)) {
  expect_error(
    dbarts::dbarts(
      y ~ a + b + c,
      dat,
      monotone = monotone(c(a = 1)),
      forests = list(forest(proposal.probs = stated)),
      control = ctl()
    ),
    "forest 1's 'proposal.probs' proposes other moves",
    fixed = TRUE
  )
}

# ---- a fit's control handed on, and the verbose summary ----

# the record rides the model; a control handed on carries none
stated <- build("two", ctl(), mean = list(proposal.probs = moving))
statesMoves <- function(sampler) {
  !all(vapply(sampler$model@forests, function(r) is.null(r@moves), NA))
}
expect_true(statesMoves(stated))
expect_false(statesMoves(build("two", ctl())))
# ...and no tree count: the next fit takes the default, and is told
handedOn <- NULL
expect_warning(
  handedOn <- build("two", stated$control, n.trees = NULL),
  "the control's n.trees (4) is not used",
  fixed = TRUE
)
expect_false(statesMoves(handedOn))
expect_identical(draws(handedOn), draws(build("two", ctl(), n.trees = NULL)))
rm(stated, handedOn)

printed <- capture.output(invisible(
  build(
    "two",
    ctl(verbose = TRUE),
    second = list(
      proposal.probs = moving,
      n.perturb.cuts = 4,
      treeShift = "never"
    )
  )$run(0L, 1L)
))
expect_true(any(grepl("^\\s*level fiber gibbs step: auto", printed)))
expect_true(any(grepl(
  "^\\s*proposal probabilities: .*; birth 0.50; perturb window 1$",
  printed
)))
expect_true(any(grepl(
  "forest 2: level fiber gibbs step: false",
  printed,
  fixed = TRUE
)))
expect_true(any(grepl(
  "forest 2: proposal probabilities: birth/death 0.40, swap 0.10, change 0.20, perturb 0.20, rule_gibbs 0.10; birth 0.45; perturb window 4",
  printed,
  fixed = TRUE
)))
# forest 1's own mode and window, and a forest differing from it only in its
# window
printed <- capture.output(invisible(
  build(
    "two",
    ctl(verbose = TRUE),
    mean = list(n.perturb.cuts = 5, treeShift = "always"),
    second = list(n.perturb.cuts = 4, treeShift = "always")
  )$run(0L, 1L)
))
expect_true(any(grepl("^\\s*level fiber gibbs step: true", printed)))
expect_true(any(grepl(
  "^\\s*proposal probabilities: .*; perturb window 5$",
  printed
)))
expect_true(any(grepl(
  "^\\s*forest 2: proposal probabilities: .*; perturb window 4$",
  printed
)))

# ---- a rule_gibbs share nothing can use ----

# a share is refused where no forest taking it can use it: linear and gp leaves,
# and the variance forest, which is all that reads the control's share where the
# mean forest states its own mixture
gibbs <- c(birth_death = 0.5, change = 0.3, rule_gibbs = 0.2)
noGibbs <- c(birth_death = 0.5, change = 0.5)
onLinear <- paste0(
  "'rule_gibbs' does nothing with linear leaves; give it 0 and its share to ",
  "another move"
)
onGP <- paste0(
  "'rule_gibbs' does nothing with Gaussian-process leaves; give it 0 and its ",
  "share to another move"
)
onVariance <- paste0(
  "'rule_gibbs' does nothing on the variance forest, which alone would take ",
  "the control's share; give it 0 on the control and its share to another move"
)
# one fitting call per leaf, since dbarts() reads the leaf prior as written
linearFit <- function(control = ctl(), ...) {
  dbarts::dbarts(
    y ~ a + b + c,
    dat,
    leaf.prior = linear("a"),
    control = control,
    n.trees = 3L,
    ...
  )
}
gpFit <- function(control = ctl(), ...) {
  dbarts::dbarts(
    y ~ a + b + c,
    dat,
    leaf.prior = gp("a"),
    control = control,
    n.trees = 3L,
    ...
  )
}
constantFit <- function(control) {
  dbarts::dbarts(y ~ a + b + c, dat, control = control, n.trees = 3L)
}
for (case in list(list(linearFit, onLinear), list(gpFit, onGP))) {
  leafFit <- case[[1L]]
  message <- case[[2L]]
  info <- message
  expect_error(leafFit(ctl(proposal.probs = gibbs)), message, fixed = TRUE)
  expect_error(
    leafFit(forests = list(forest(proposal.probs = gibbs))),
    message,
    fixed = TRUE
  )
  sampler <- leafFit()
  before <- sampler$control
  expect_error(
    sampler$setControl(ctl(proposal.probs = gibbs)),
    message,
    fixed = TRUE,
    info = info
  )
  expect_identical(sampler$control, before, info = info)
  expect_error(
    sampler$setForest(1L, proposal.probs = gibbs),
    message,
    fixed = TRUE,
    info = info
  )
  expect_identical(sampler$getForest(1L)$proposal.probs, before@proposal.probs)
  expect_error(
    new(
      "dbartsSampler",
      ctl(proposal.probs = gibbs),
      sampler$model,
      sampler$data
    ),
    message,
    fixed = TRUE,
    info = info
  )
  record <- sampler$model
  record@forests[[1L]]@moves <- list(
    proposal.probs = dbarts::dbartsControl(
      proposal.probs = gibbs
    )@proposal.probs
  )
  expect_error(sampler$setModel(record), message, fixed = TRUE, info = info)
}
expect_error(
  dbarts::xbart(
    y ~ a + b + c,
    dat,
    leaf.prior = linear("a"),
    control = ctl(proposal.probs = gibbs),
    n.reps = 2L,
    n.trees = 3L,
    n.threads = 1L
  ),
  onLinear,
  fixed = TRUE
)

# the variance forest inherits the control's share: refused only where no mean
# forest does
expect_error(
  build(
    "hetero",
    ctl(proposal.probs = gibbs),
    mean = list(proposal.probs = noGibbs)
  ),
  onVariance,
  fixed = TRUE
)
expect_error(
  build(
    "hetero",
    ctl(proposal.probs = gibbs),
    mean = list(proposal.probs = gibbs)
  ),
  onVariance,
  fixed = TRUE
)
expect_silent(build("hetero", ctl(proposal.probs = gibbs)))
# a variance forest with its own mixture leaves the share to the mean forest
expect_silent(build(
  "hetero",
  ctl(proposal.probs = gibbs),
  variance = list(proposal.probs = noGibbs)
))
expect_silent(build("hetero", ctl(), mean = list(proposal.probs = gibbs)))
# constant leaves and an all-factor design keep the share
expect_silent(constantFit(ctl(proposal.probs = gibbs)))
expect_silent(dbarts::dbarts(
  y ~ z,
  dat,
  control = ctl(proposal.probs = gibbs),
  n.trees = 3L
))
# at the live doors: setForest may not leave the share to the variance forest
# alone, and setControl may not write one there
following <- build("hetero", ctl(proposal.probs = gibbs))
expect_error(
  following$setForest(1L, proposal.probs = noGibbs),
  onVariance,
  fixed = TRUE
)
expect_identical(
  following$getForest(1L)$proposal.probs,
  following$control@proposal.probs
)
apart <- build("hetero", ctl(), mean = list(proposal.probs = noGibbs))
expect_error(
  apart$setControl(ctl(proposal.probs = gibbs)),
  onVariance,
  fixed = TRUE
)
expect_identical(apart$control@proposal.probs, ctl()@proposal.probs)
rm(linearFit, gpFit, constantFit, leafFit, following, apart)

# ---- the remedy each refusal names, at each door that prints it ----

# "give it 0 and its share to another move": birth_death takes it
zeroed <- c(birth_death = 0.7, change = 0.3, rule_gibbs = 0)
for (leaf in c("linear", "gp")) {
  fit <- function(control = ctl(), ...) {
    args <- list(
      y ~ a + b + c,
      dat,
      leaf.prior = if (leaf == "linear") quote(linear("a")) else quote(gp("a")),
      control = control,
      n.trees = 3L,
      ...
    )
    do.call(dbarts::dbarts, args)
  }
  expect_silent(fit(ctl(proposal.probs = zeroed)))
  expect_silent(fit(forests = list(forest(proposal.probs = zeroed))))
  sampler <- fit()
  expect_silent(sampler$setControl(ctl(proposal.probs = zeroed)))
  expect_silent(sampler$setForest(1L, proposal.probs = zeroed))
  expect_silent(new(
    "dbartsSampler",
    ctl(proposal.probs = zeroed),
    fit()$model,
    sampler$data
  ))
  record <- sampler$model
  record@forests[[1L]]@moves <- list(
    proposal.probs = dbarts::dbartsControl(
      proposal.probs = zeroed
    )@proposal.probs
  )
  expect_silent(sampler$setModel(record))
}
expect_silent(invisible(dbarts::xbart(
  y ~ a + b + c,
  dat,
  leaf.prior = linear("a"),
  control = ctl(proposal.probs = zeroed),
  n.reps = 2L,
  n.trees = 3L,
  n.threads = 1L
)))
rm(fit, record, sampler)

# the variance forest's own share, given the same way
expect_silent(build("hetero", ctl(), variance = list(proposal.probs = zeroed)))
own <- build("hetero", ctl())
expect_silent(own$setVarianceForest(proposal.probs = zeroed))
rm(own)

# "give it 0 on the control", at creation, $setControl, new(), $setForest and
# $setModel
stating <- list(proposal.probs = noGibbs)
expect_silent(build("hetero", ctl(proposal.probs = zeroed), mean = stating))
apart <- build("hetero", ctl(), mean = stating)
expect_silent(apart$setControl(ctl(proposal.probs = zeroed)))
expect_silent(new(
  "dbartsSampler",
  ctl(proposal.probs = zeroed),
  apart$model,
  apart$data
))
following <- build("hetero", ctl(proposal.probs = gibbs))
following$setControl(ctl(proposal.probs = zeroed))
expect_silent(following$setForest(1L, proposal.probs = noGibbs))
following <- build("hetero", ctl(proposal.probs = gibbs))
record <- following$model
record@forests[[1L]]@moves <- list(
  proposal.probs = dbarts::dbartsControl(
    proposal.probs = noGibbs
  )@proposal.probs
)
expect_error(following$setModel(record), onVariance, fixed = TRUE)
following$setControl(ctl(proposal.probs = zeroed))
expect_silent(following$setModel(record))
rm(apart, following, record, stating)

# ---- a treeShift nothing reads ----

said <- function(expr) tryCatch(expr, error = conditionMessage)
stating <- list(treeShift = "never")
for (kind in c("one", "hetero", "two", "multi")) {
  # the variance forest takes no treeShift, so it neither reads the control's
  # nor is named; a sampler of one mean forest is named no forest
  at <- if (kind == "two") "forest, " else ""
  every <- if (kind == "hetero") "every mean forest" else "every forest"
  unread <- paste0(
    "'treeShift' on a control changes no forest: ",
    every,
    " states its own; change one forest's with $setForest("
  )
  given <- paste0(
    "'treeShift' is given to the control and ",
    every,
    " states its own, so no forest would read the control's; give it in one ",
    "place"
  )
  sampler <- build(kind, ctl(), mean = stating)
  expect_identical(
    said(sampler$setControl(ctl(treeShift = "always"))),
    paste0(unread, at, "treeShift = )"),
    info = kind
  )
  expect_identical(sampler$control@levelGibbs, NA, info = kind)
  sampler$setControl(sampler$control)
  # the remedy, for each forest the call takes
  if (kind == "two") {
    expect_silent(sampler$setForest(1L, treeShift = "always"))
    expect_silent(sampler$setForest(2L, treeShift = "always"))
  } else {
    expect_silent(sampler$setForest(treeShift = "always"))
  }
  # creation refuses it too, a written default included; given in either
  # place alone it passes
  for (value in c("always", "auto")) {
    expect_identical(
      said(build(kind, ctl(treeShift = value), mean = stating)),
      given,
      info = kind
    )
  }
  expect_silent(build(kind, ctl(), mean = stating))
  expect_silent(build(kind, ctl(treeShift = "never")))
}
partly <- build(
  "two",
  ctl(treeShift = "never"),
  mean = stating,
  second = list()
)
partly$setControl(ctl(treeShift = "always"))
expect_true(partly$control@levelGibbs)

# a mixture's or a window's: the variance forest's setter is named only where
# there is one, and each named call passes
for (kind in c("one", "hetero", "two", "multi")) {
  for (name in c("proposal.probs", "n.perturb.cuts")) {
    info <- paste(kind, name)
    own <- list(
      proposal.probs = if (name == "proposal.probs") noGibbs,
      n.perturb.cuts = if (name == "n.perturb.cuts") 2L
    )
    value <- if (name == "proposal.probs") frozen else 3L
    sampler <- build(kind, ctl(), mean = own, variance = own)
    message <- said(sampler$setControl(do.call(
      ctl,
      stats::setNames(list(value), name)
    )))
    at <- if (kind == "two") "forest, " else ""
    expect_identical(
      message,
      paste0(
        "'",
        name,
        "' on a control changes no forest: every forest states its own; ",
        "change one forest's with $setForest(",
        at,
        name,
        " = )",
        if (kind == "hetero") {
          paste0(
            " or the variance forest's with $setVarianceForest(",
            name,
            " = )"
          )
        }
      ),
      info = info
    )
    change <- stats::setNames(list(value), name)
    forests <- if (kind == "two") list(1L, 2L) else list(NULL)
    for (index in forests) {
      expect_silent(do.call(sampler$setForest, c(index, change)))
    }
    if (kind == "hetero") {
      expect_silent(do.call(sampler$setVarianceForest, change))
    }
    # "give it in one place"
    expect_silent(build(kind, ctl(), mean = own, variance = own))
    expect_silent(build(kind, do.call(ctl, change)))
  }
}
rm(partly, sampler, said, stating, every, given, unread)
