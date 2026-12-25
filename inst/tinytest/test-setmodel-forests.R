# The fitting function's level on a live sampler of several forests or a
# multinomial one: $setModel, $setTreePrior and $setLeafPrior. The main oracle
# is the twin: a write before any run leaves the records and, on two chains,
# the next draws of a sampler created with what the write leaves. Every case
# is named, an error in one is a failed expectation carrying that name, and
# the file runs to its end.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

forest <- dbartsForests$forest
varianceForest <- dbartsForests$varianceForest
student <- dbartsPriors$student
fixed <- dbartsPriors$fixed
normal <- dbartsPriors$normal
chi <- dbartsPriors$chi

set.seed(23L)
n <- 60L
z <- rbinom(n, 1L, 0.5)
dose <- runif(n, 1, 5)
x <- data.frame(x1 = runif(n), x2 = runif(n))
y <- x$x1 + z * x$x2 + 0.2 * dose + rnorm(n, 0, 0.3)
yBinary <- as.double(y > stats::median(y))
category <- factor(sample(c("a", "b", "c"), n, TRUE))

ctl <- function(...) {
  dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 4L,
    n.burn = 0L,
    seed = 5L,
    updateState = FALSE,
    verbose = FALSE,
    ...
  )
}
factorBasis <- list(basis = ~ factor(z), n.trees = 6L)

# a sampler of the forests `entries`, each a list of forest()'s arguments,
# with the fitting function's `...`
build <- function(entries, ..., response = y, n.trees = 8L) {
  dbarts(
    x,
    response,
    forests = lapply(entries, function(arguments) do.call(forest, arguments)),
    n.trees = n.trees,
    control = ctl(),
    ...
  )
}
buildMultinomial <- function(stated = list(), ...) {
  dbarts(
    x,
    category,
    family = "multinomial",
    forests = list(do.call(forest, stated)),
    n.trees = 8L,
    control = ctl(),
    ...
  )
}
buildVariance <- function(mean = list(), variance = list(), ...) {
  dbarts(
    x,
    y,
    forests = list(do.call(forest, mean)),
    variance = do.call(varianceForest, variance),
    n.trees = 8L,
    control = ctl(),
    ...
  )
}
draws <- function(sampler) {
  sampler$run(5L, 5L)[c("sigma", "train")]
}
# a model's records with what a formula holds of its frame left out
modelOf <- function(sampler) {
  model <- sampler$model
  for (index in seq_along(model@forests)) {
    model@forests[[index]]@basis.term <- NULL
  }
  model
}
reloaded <- function(sampler) {
  sampler$storeState()
  reloadOf(sampler)
}
refusal <- function(expr) {
  tryCatch(
    {
      expr
      "taken"
    },
    error = conditionMessage
  )
}
caseName <- ""
same <- function(current, target, ...) {
  expect_identical(current, target, info = paste(caseName, ...))
}
case <- function(name, body) {
  caseName <<- name
  tryCatch(
    body,
    error = function(e) {
      expect_true(
        FALSE,
        info = paste0(name, " stopped: ", conditionMessage(e))
      )
    }
  )
  invisible(NULL)
}
expectFound <- function(text, pattern, ...) {
  expect_true(
    grepl(pattern, text, fixed = TRUE),
    info = paste0(paste(caseName, ...), ": ", text)
  )
}
# the sampler, after a write, records and draws as `twin`
expectTwin <- function(live, twin, ...) {
  same(modelOf(live), modelOf(twin), ..., "records")
  same(draws(live), draws(twin), ..., "draws")
}
# a refused or inert write leaves the records and the next draws
expectUntouched <- function(sampler, untouched, ...) {
  same(modelOf(sampler), modelOf(untouched), ..., "records")
  same(draws(sampler), draws(untouched), ..., "draws")
}
# a copy and a reload continue as the live sampler does: bitwise alike, and
# the live sampler to the reassociation of its fits a state install leaves
expectContinues <- function(live, ...) {
  copied <- live$copy()
  loaded <- reloaded(live)
  liveDraws <- draws(live)
  copyDraws <- draws(copied)
  same(draws(loaded), copyDraws, ..., "reload as copy")
  expect_equal(
    liveDraws,
    copyDraws,
    tolerance = 1e-10,
    info = paste(caseName, ..., "copy as live")
  )
}
depthOf <- function(sampler, index, name) {
  sampler$getForest(index)[[name]]
}

threeSharers <- list(mu1 = list(), mu2 = list(power = 3), mu3 = list())
oneCandidate <- function(...) list(mu = list(...), tau = factorBasis)

## --- the level's depth on three sharers, one stating power -------------------
case("three sharers: $setTreePrior's power", {
  live <- build(threeSharers)
  expect_null(live$setTreePrior(power = 2.5))
  twin <- build(threeSharers, power = 2.5)
  same(depthOf(live, 1L, "power"), 2.5, "forest 1 follows")
  same(depthOf(live, 3L, "power"), 2.5, "forest 3 follows")
  same(depthOf(live, 2L, "power"), 3, "forest 2 keeps its own")
  expectTwin(live, twin)
  expectContinues(live)
})
case("three sharers: $setModel's power", {
  live <- build(threeSharers)
  model <- live$model
  model@tree.prior@power <- 2.5
  live$setModel(model)
  twin <- build(threeSharers, power = 2.5)
  expectTwin(live, twin)
  expectContinues(live)
})
case("three sharers: $setTreePrior and $setModel agree", {
  viaDoor <- build(threeSharers)
  viaModel <- build(threeSharers)
  viaDoor$setTreePrior(base = 0.8, power = 2.5)
  model <- viaModel$model
  model@tree.prior@power <- 2.5
  model@tree.prior@base <- 0.8
  viaModel$setModel(model)
  same(modelOf(viaDoor), modelOf(viaModel), "records")
  same(draws(viaDoor), draws(viaModel), "draws")
})
case("three sharers: a level change leaves the forests following", {
  live <- build(threeSharers)
  live$setTreePrior(power = 2.5)
  live$setTreePrior(power = 1.5)
  same(depthOf(live, 1L, "power"), 1.5, "forest 1 still follows")
  same(depthOf(live, 3L, "power"), 1.5, "forest 3 still follows")
  same("power" %in% live$model@forests[[1L]]@stated, FALSE, "not stated")
  twin <- build(threeSharers, power = 1.5)
  expectTwin(live, twin)
})
case("three sharers: mid-run, a copy and a reload continue", {
  live <- build(threeSharers)
  invisible(draws(live))
  live$setTreePrior(power = 2.5)
  expectContinues(live)
})
case("every candidate stating its own: refused by name", {
  entries <- list(
    mu1 = list(power = 3),
    mu2 = list(power = 2.5),
    tau = factorBasis
  )
  live <- build(entries)
  untouched <- build(entries)
  message <- refusal(live$setTreePrior(power = 1.5))
  expectFound(message, "reaches no forest")
  expectFound(message, "forest \"mu1\" and forest \"mu2\"")
  expectFound(message, "$setForest(\"mu1\", power = 1.5)")
  expectUntouched(live, untouched)
  # a model stating forest 1's own power is that forest's door (dec-B652)
  given <- build(list(
    mu1 = list(power = 1.5),
    mu2 = list(power = 2.5),
    tau = factorBasis
  ))
  live$setModel(given$model)
  untouched$setForest("mu1", power = 1.5)
  expectTwin(live, untouched, "$setModel")
})
case("$setTreePrior: NULL and a left-out name change nothing", {
  live <- build(threeSharers, power = 1.5, base = 0.8)
  untouched <- build(threeSharers, power = 1.5, base = 0.8)
  expect_null(live$setTreePrior(power = NULL))
  live$setTreePrior(base = NULL)
  live$setTreePrior()
  live$setTreePrior(power = 1.5)
  expectUntouched(live, untouched)
})
case("three sharers: the residual prior", {
  live <- build(threeSharers)
  model <- live$model
  model@resid.prior <- dbartsPriors$chisq(10, 0.5)
  live$setModel(model)
  twin <- build(
    threeSharers,
    family = gaussian(sigma = dbartsPriors$chisq(10, 0.5))
  )
  # the twin states its family, where the live model states the prior alone
  same(live$model@resid.prior, twin$model@resid.prior, "the prior")
  same(draws(live), draws(twin), "draws")
})
case("$setTreePrior: a value that is not one is refused", {
  live <- build(threeSharers)
  expectFound(refusal(live$setTreePrior(base = 1)), "'base' must be")
  expectFound(refusal(live$setTreePrior(power = -1)), "'power' must be")
})

## --- the later write wins (dec-B523) -----------------------------------------
case("a lone forest stating power", {
  live <- dbarts(
    x,
    y,
    forests = list(forest(power = 3)),
    n.trees = 8L,
    control = ctl()
  )
  live$setTreePrior(power = 2.5)
  same(live$getForest(1L)$power, 2.5, "written")
  twin <- dbarts(x, y, n.trees = 8L, control = ctl(), power = 2.5)
  same(draws(live), draws(twin), "draws")
  live$setForest(1L, power = 3)
  same(live$getForest(1L)$power, 3, "written back")
})
case("the one candidate stating power", {
  live <- build(oneCandidate(power = 3))
  live$setTreePrior(power = 2.5)
  same(depthOf(live, 1L, "power"), 2.5, "written")
  twin <- build(oneCandidate(), power = 2.5)
  same(draws(live), draws(twin), "draws")
  live$setForest(1L, power = 3)
  same(depthOf(live, 1L, "power"), 3, "written back")
  model <- live$model
  model@tree.prior@power <- 2
  live$setModel(model)
  same(depthOf(live, 1L, "power"), 2, "$setModel writes it")
})
case("the one candidate stating sd: $setLeafPrior writes it", {
  live <- build(oneCandidate(sd = 1.2))
  live$setLeafPrior(normal(k = 3))
  same(live$model@forests[[1L]]@sd, NA_real_, "the record's sd goes")
  same(live$getLeafPrior(1L)$sd.stated, FALSE, "the reader")
  twin <- build(oneCandidate(), leaf.prior = normal(k = 3))
  expectTwin(live, twin)
  live$setForest(1L, sd = 1.2)
  same(live$model@forests[[1L]]@sd, 1.2, "written back")
  same(live$getLeafPrior(1L)$sd, 1.2, "the reader after")
})
case("probit forest(sd = 2): normal() returns k to drawn", {
  live <- build(oneCandidate(sd = 2), response = yBinary)
  spread <- live$getLeafPrior(1L)$sd
  live$setLeafPrior(normal())
  same(live$model@forests[[1L]]@sd, NA_real_, "the record's sd goes")
  prior <- live$getLeafPrior(1L)
  same(is(prior$leaf.prior@k, "dbartsChiHyperprior"), TRUE, "drawn")
  # from the spread in force, call 8's exemption
  expect_equal(
    prior$k.scale / live$getK(1L),
    rep(spread, 2L),
    info = paste(caseName, "the start")
  )
  expectContinues(live)
})

## --- the one candidate that draws a coefficient (dec-B540, dec-B550) ---------
dfEntries <- oneCandidate(amplitude = student(3))
for (written in list(
  list(name = "sd", spec = normal(sd = 0.9)),
  list(name = "k", spec = normal(k = 3)),
  list(name = "chi", spec = normal(k = chi(3, 2)))
)) {
  case(paste("the df candidate:", written$name), {
    live <- build(dfEntries)
    created <- build(dfEntries, leaf.prior = written$spec)
    target <- created$getLeafPrior(1L)$sd
    coefficient <- live$getForestAmplitudes()
    k <- live$getK(1L)
    live$setLeafPrior(written$spec)
    prior <- live$getLeafPrior(1L)
    same(prior$sd, target, "the sd creation's reading gives")
    expect_equal(
      unname(prior$k.scale),
      unname(target),
      tolerance = 1e-12,
      info = paste(caseName, "k.scale")
    )
    same(prior$amplitude, student(3), "the df kept")
    same(live$getK(1L), k, "no k")
    same(live$getForestAmplitudes(), coefficient, "the coefficient unmoved")
    same(live$model@forests[[1L]]@sd, NA_real_, "no sd stated")
    stated <- build(dfEntries)
    stated$setForest(1L, sd = target)
    same(draws(live), draws(stated), "draws as $setForest(1, sd = )")
    expectContinues(live)
  })
}
case("the df candidate stating sd: the statement goes", {
  live <- build(oneCandidate(amplitude = student(3), sd = 1.2))
  live$setLeafPrior(normal(k = 3))
  same(live$model@forests[[1L]]@sd, NA_real_, "the record's sd")
  same(live$getLeafPrior(1L)$sd.stated, FALSE, "the reader")
  target <- build(dfEntries, leaf.prior = normal(k = 3))$getLeafPrior(1L)$sd
  same(live$getLeafPrior(1L)$sd, target, "the sd")
})
case("the df candidate: after $setResponse, creation's scale", {
  live <- build(dfEntries)
  target <- live$getLeafPrior(1L)$k.scale
  live$setResponse(10 * y)
  live$setLeafPrior(normal(k = 3))
  expect_equal(
    live$getLeafPrior(1L)$sd,
    target * 2 / 3,
    info = paste(caseName, "the scale creation set over k")
  )
  live$setLeafPrior(normal(k = 4))
  expect_equal(
    live$getLeafPrior(1L)$sd,
    target * 2 / 4,
    info = paste(caseName, "a second write")
  )
})

## --- the group's leaf prior ---------------------------------------------------
sharerEntries <- list(mu1 = list(), mu2 = list(), tau = factorBasis)
for (written in list(
  list(name = "held", spec = normal(k = 3)),
  list(name = "sd", spec = normal(sd = 0.8))
)) {
  case(paste("the group:", written$name), {
    live <- build(sharerEntries)
    live$setLeafPrior(written$spec)
    twin <- build(sharerEntries, leaf.prior = written$spec)
    k <- live$getK()
    same(k[1L, ], k[2L, ], "every sharer's k equal")
    expectTwin(live, twin)
    viaModel <- build(sharerEntries)
    model <- viaModel$model
    model@leaf.prior <- twin$model@leaf.prior
    model@leaf.hyperprior <- twin$model@leaf.hyperprior
    model@prior.scale <- twin$model@prior.scale
    viaModel$setModel(model)
    expectTwin(
      viaModel,
      build(sharerEntries, leaf.prior = written$spec),
      "$setModel"
    )
  })
}
case("the group: drawn from the k in force", {
  live <- build(sharerEntries)
  k <- live$getK()
  live$setLeafPrior(normal(k = chi(3, 2)))
  same(live$getK(), k, "the k in force")
  expectContinues(live)
})
case("the group: unequal counts keep their own leaf scales", {
  entries <- list(
    mu1 = list(n.trees = 38L),
    mu2 = list(n.trees = 37L),
    tau = factorBasis
  )
  live <- build(entries, n.trees = NULL)
  live$setLeafPrior(normal(k = 3))
  twin <- build(entries, leaf.prior = normal(k = 3), n.trees = NULL)
  same(live$getLeafPrior(1L)$sd, twin$getLeafPrior(1L)$sd, "forest 1")
  same(live$getLeafPrior(2L)$sd, twin$getLeafPrior(2L)$sd, "forest 2")
  same(draws(live), draws(twin), "draws")
})
case("the group: a forest that states sd unmoved", {
  entries <- list(mu1 = list(), mu2 = list(), mu3 = list(sd = 0.5))
  live <- build(entries)
  live$setLeafPrior(normal(k = 3))
  same(live$getLeafPrior(3L)$sd, 0.5, "its own")
  expectTwin(live, build(entries, leaf.prior = normal(k = 3)))
})
case("the lone sharer: a held 2 restated is inert", {
  live <- build(oneCandidate())
  untouched <- build(oneCandidate())
  live$setLeafPrior(normal(k = 2))
  expectUntouched(live, untouched)
})
case("the lone sharer: a held 3 draws as creation, and back", {
  live <- build(oneCandidate())
  live$setLeafPrior(normal(k = 3))
  expectTwin(live, build(oneCandidate(), leaf.prior = normal(k = 3)))
  back <- build(oneCandidate())
  back$setLeafPrior(normal(k = 3))
  back$setLeafPrior(normal(k = 2))
  created <- build(oneCandidate())
  # the default restated reads as a number, where creation's reads as written
  same(
    back$model@leaf.hyperprior,
    created$model@leaf.hyperprior,
    "the hyperprior"
  )
  same(back$getK(), created$getK(), "getK")
  same(draws(back), draws(created), "draws")
})
case("several candidates all stating sd: the default only", {
  entries <- list(mu1 = list(sd = 0.5), mu2 = list(sd = 0.6))
  live <- build(entries)
  untouched <- build(entries)
  live$setLeafPrior(normal(k = 2))
  live$setLeafPrior(normal())
  message <- refusal(live$setLeafPrior(normal(k = 3)))
  expectFound(message, "no forest of this sampler takes")
  expectFound(message, "$setForest(\"mu1\", sd = v)")
  expectUntouched(live, untouched)
})
case("every forest with a basis: the default only", {
  entries <- list(tau = factorBasis, gamma = list(basis = ~dose, n.trees = 6L))
  live <- dbarts(
    x,
    y,
    forests = lapply(entries, function(a) do.call(forest, a)),
    control = ctl()
  )
  message <- refusal(live$setLeafPrior(normal(k = 3)))
  expectFound(message, "every forest having a basis")
  expectFound(refusal(live$setTreePrior(power = 3)), "every forest of")
})

## --- a multinomial sampler ----------------------------------------------------
case("multinomial: the level's depth and k", {
  live <- buildMultinomial()
  live$setTreePrior(power = 2.5)
  live$setLeafPrior(normal(k = 3))
  twin <- buildMultinomial(power = 2.5, leaf.prior = normal(k = 3))
  expectTwin(live, twin)
})
case("multinomial: its one entry stating power is written", {
  live <- buildMultinomial(list(power = 3))
  live$setTreePrior(power = 2.5)
  same(live$model@tree.prior@power, 2.5, "written")
  same(draws(live), draws(buildMultinomial(power = 2.5)), "draws")
})

## --- refused by name, the sampler untouched ---------------------------------
case("$setModel: a hand edit of a stating record is installed", {
  live <- build(threeSharers)
  untouched <- build(threeSharers)
  model <- live$model
  model@forests[[2L]]@power <- 1.5
  model@forests[[1L]]@stated <- c(model@forests[[1L]]@stated, "power")
  live$setModel(model)
  same(depthOf(live, 2L, "power"), 1.5, "a statement's value is installed")
  same(
    "power" %in% live$model@forests[[1L]]@stated,
    TRUE,
    "a statement at the value in force is recorded"
  )
  untouched$setForest("mu2", power = 1.5)
  same(draws(live), draws(untouched), "draws")
  # the recorded statement leaves forest 1 out of the level's reach
  live$setTreePrior(power = 2.5)
  same(depthOf(live, 1L, "power"), 2, "forest 1 its own")
  same(depthOf(live, 3L, "power"), 2.5, "forest 3 the level")
})

## --- a forest's own number the model states (dec-B652) ----------------------
statedKinds <- list(
  sd = list(sd = 0.7),
  power = list(power = 2),
  base = list(base = 0.5),
  all = list(sd = 0.7, power = 2, base = 0.5)
)
for (kind in names(statedKinds)) {
  case(paste("$setModel as $setForest: tau's", kind), {
    stated <- statedKinds[[kind]]
    live <- build(oneCandidate())
    door <- build(oneCandidate())
    given <- build(list(mu = list(), tau = c(factorBasis, stated)))
    live$setModel(given$model)
    do.call(door$setForest, c(list("tau"), stated))
    expectTwin(live, door)
    expectContinues(live)
  })
}
case("$setModel as $setForest: the one candidate's power and sd", {
  for (stated in list(list(power = 3), list(sd = 1.2), list(base = 0.8))) {
    live <- build(oneCandidate())
    door <- build(oneCandidate())
    live$setModel(build(do.call(oneCandidate, stated))$model)
    do.call(door$setForest, c(list("mu"), stated))
    expectTwin(live, door, names(stated))
  }
})
case("$setModel: a stated sd equal to the one in force is recorded", {
  # the door drops a value equal to the one in force; a model's statement is
  # recorded whatever its value (dec-B739), as creation from the model holds
  # it, and a later leaf prior then leaves the forest
  live <- build(oneCandidate())
  inForce <- live$getForest("mu")$sd
  given <- build(oneCandidate(sd = inForce))
  live$setModel(given$model)
  same(live$model@forests[[1L]]@sd, inForce, "stated")
  expectTwin(live, given)
  live <- build(oneCandidate())
  live$setModel(given$model)
  door <- build(oneCandidate())
  door$setForest("mu", sd = inForce)
  same(draws(live), draws(door), "draws as the door's")
})
case("$setModel: a stated sd the level would resize is kept", {
  # the sampler's leaf prior is k = 3 and the model's the default, so the
  # level resizes mu, and its sd stated at mu's size before the call stays
  live <- build(oneCandidate(), leaf.prior = normal(k = 3))
  inForce <- live$getForest("mu")$sd
  given <- build(oneCandidate(sd = inForce))
  live$setModel(given$model)
  same(live$getForest("mu")$sd, inForce, "its own")
  expectTwin(live, given)
})
case("the one candidate stating sd: its own model, another leaf prior", {
  # the leaf prior reaches the one candidate whatever it states, and the sd
  # the model states is then recorded and installed over it (dec-B739), as
  # $setLeafPrior then $setForest leave it
  live <- build(oneCandidate(sd = 1.2))
  door <- build(oneCandidate(sd = 1.2))
  model <- live$model
  restated <- build(oneCandidate(), leaf.prior = normal(k = 3))$model
  model@leaf.prior <- restated@leaf.prior
  model@leaf.hyperprior <- restated@leaf.hyperprior
  model@prior.scale <- restated@prior.scale
  live$setModel(model)
  door$setLeafPrior(normal(k = 3))
  door$setForest("mu", sd = 1.2)
  same(live$model@forests[[1L]]@sd, 1.2, "the sd stays")
  expectTwin(live, door)
})
case("$setModel as $setForest: a sharer's own power", {
  live <- build(threeSharers)
  door <- build(threeSharers)
  stated <- list(mu1 = list(), mu2 = list(power = 3), mu3 = list(base = 0.8))
  live$setModel(build(stated)$model)
  door$setForest("mu3", base = 0.8)
  expectTwin(live, door)
  same("base" %in% live$model@forests[[3L]]@stated, TRUE, "stated")
  # the later write wins, and the level no longer reaches it
  live$setTreePrior(base = 0.9)
  door$setTreePrior(base = 0.9)
  same(depthOf(live, 3L, "base"), 0.8, "its own")
  expectTwin(live, door, "after the level")
})
# a forest stating the sampler's own value keeps it where the level moves the
# others: one model runs one way, at creation and through $setModel
followers <- list(mu1 = list(), mu2 = list(), mu3 = list())
for (name in c("power", "base")) {
  case(paste("$setModel: a stated depth equal to the sampler's,", name), {
    stated <- followers
    stated$mu2 <- stats::setNames(list(if (name == "power") 2 else 0.95), name)
    level <- stats::setNames(list(if (name == "power") 3 else 0.5), name)
    given <- do.call(build, c(list(stated), level))
    live <- build(followers)
    doors <- build(followers)
    live$setModel(given$model)
    do.call(doors$setTreePrior, level)
    do.call(doors$setForest, c(list("mu2"), stated$mu2))
    same(live$getForest("mu2")[[name]], stated$mu2[[name]], "its own")
    same(name %in% live$model@forests[[2L]]@stated, TRUE, "stated")
    same(draws(live), draws(do.call(build, c(list(stated), level))), "creation")
    live <- build(followers)
    live$setModel(given$model)
    expectTwin(live, doors, "the doors")
  })
}
case("$setModel: the level, then a forest's own", {
  live <- build(threeSharers)
  given <- build(
    list(mu1 = list(power = 1.5), mu2 = list(power = 3), mu3 = list()),
    power = 2.5
  )
  live$setModel(given$model)
  same(depthOf(live, 1L, "power"), 1.5, "forest 1 its own")
  same(depthOf(live, 3L, "power"), 2.5, "forest 3 the level")
  expectTwin(live, given)
})
case("$setModel: a sharer's sd stated live goes over", {
  live <- build(threeSharers)
  door <- build(threeSharers)
  door$setForest("mu1", sd = 0.5)
  live$setModel(door$model)
  expectTwin(live, door)
  expectContinues(live)
})
case("$setModel: a sharer's sd stated at creation, other parts: kept", {
  # the parts are derived, never stated, and stay the sampler's (dec-B745)
  live <- build(threeSharers)
  door <- build(threeSharers)
  given <- build(list(
    mu1 = list(sd = 0.5),
    mu2 = list(power = 3),
    mu3 = list()
  ))
  suppressMessages(live$setModel(given$model))
  door$setForest("mu1", sd = 0.5)
  same(live$model@forests[[2L]]@share, 1 / 3, "a part kept")
  expectTwin(live, door)
  expectContinues(live)
})
case("$setModel: a statement the model does not make is left", {
  entries <- list(
    mu1 = list(),
    mu2 = list(power = 3),
    tau = c(factorBasis, sd = 0.5)
  )
  bare <- list(mu1 = list(), mu2 = list(), tau = factorBasis)
  live <- build(entries)
  untouched <- build(entries)
  live$setModel(build(bare)$model)
  expectUntouched(live, untouched)
  live <- build(entries)
  live$setModel(build(bare, power = 2.5)$model)
  same(depthOf(live, 1L, "power"), 2.5, "forest 1 follows the level")
  same(depthOf(live, 2L, "power"), 3, "forest 2 keeps its own")
  same(live$getForest(3L)$sd, 0.5, "tau keeps its own")
  expectTwin(live, build(entries, power = 2.5))
})

case("split.probs on several forests", {
  live <- build(threeSharers)
  untouched <- build(threeSharers)
  expectFound(
    refusal(live$setTreePrior(split.probs = c(0.7, 0.3))),
    "does not support 'split.probs'"
  )
  model <- live$model
  model@tree.prior@splitProbabilities <- c(0.7, 0.3)
  expectFound(refusal(live$setModel(model)), "does not support 'split.probs'")
  live$setTreePrior(split.probs = c(0.5, 0.5))
  expectUntouched(live, untouched)
})

## --- inert ---------------------------------------------------------------------
inertKinds <- list(
  sharers = function() build(threeSharers),
  candidate = function() build(oneCandidate(sd = 1.2, power = 3)),
  student = function() build(dfEntries),
  bases = function() {
    dbarts(
      x,
      y,
      forests = list(
        forest(basis = ~ factor(z), n.trees = 6L),
        forest(basis = ~dose, n.trees = 6L)
      ),
      control = ctl()
    )
  },
  multinomial = function() buildMultinomial(list(power = 3)),
  variance = function() buildVariance(variance = list(power = 3))
)
for (kind in names(inertKinds)) {
  case(paste("$setModel(s$model) inert:", kind), {
    live <- inertKinds[[kind]]()
    untouched <- inertKinds[[kind]]()
    live$setModel(live$model)
    expectUntouched(live, untouched)
  })
}
case("$setModel(s$model) inert, then $setForest as before", {
  live <- build(threeSharers)
  untouched <- build(threeSharers)
  live$setModel(live$model)
  live$setForest(1L, power = 1.5)
  untouched$setForest(1L, power = 1.5)
  expectUntouched(live, untouched)
})

## --- carried pins --------------------------------------------------------------
case("student(3): a new depth leaves the coefficient", {
  live <- build(dfEntries)
  invisible(draws(live))
  amplitude <- live$getForest(1L)$amplitude
  coefficient <- live$getForestAmplitudes()
  live$setTreePrior(power = 2.5)
  same(live$getForest(1L)$amplitude, amplitude, "the reader's amplitude")
  same(live$getForestAmplitudes(), coefficient, "the coefficient")
  expectContinues(live)
})
case("a basis scale restated, then $setModel(s$model)", {
  entries <- list(mu = list(), gamma = list(basis = ~dose, n.trees = 6L))
  live <- build(entries)
  invisible(draws(live))
  live$setForestBasis(2L, dose * 2, updateBasisScale = TRUE)
  sd <- live$getLeafPrior(2L)$sd
  live$setModel(live$model)
  same(live$getLeafPrior(2L)$sd, sd, "the reader's sd")
  expectContinues(live)
})

## --- the variance forest (dec-B524) -------------------------------------------
for (stated in list(list(), list(power = 3))) {
  case(paste("the variance forest stays:", length(stated)), {
    live <- buildVariance(variance = stated)
    before <- live$getVarianceForest()
    live$setTreePrior(power = 2.5)
    same(live$getVarianceForest(), before, "$setTreePrior")
    model <- live$model
    model@tree.prior@power <- 1.5
    live$setModel(model)
    same(live$getVarianceForest(), before, "$setModel")
    twin <- buildVariance(
      mean = list(),
      variance = list(power = before$power),
      power = 1.5
    )
    same(draws(live), draws(twin), "draws")
    live$setVarianceForest(power = 2)
    same(live$getVarianceForest()$power, 2, "its door")
  })
}
case("the variance forest: a hand edit of a value alone is left", {
  live <- buildVariance()
  untouched <- buildVariance()
  model <- live$model
  model@variance@power <- 1.5
  live$setModel(model)
  expectUntouched(live, untouched)
})

## --- the variance forest's stated depth (dec-B652) ------------------------------
for (stated in list(
  list(power = 4),
  list(base = 0.8),
  list(power = 4, base = 0.8)
)) {
  case(paste("the variance forest: $setModel as its door,", names(stated)), {
    live <- buildVariance()
    door <- buildVariance()
    invisible(draws(live))
    invisible(draws(door))
    live$setModel(buildVariance(variance = stated)$model)
    do.call(door$setVarianceForest, stated)
    same(
      live$model@variance@stated,
      intersect(c("power", "base"), names(stated)),
      "stated"
    )
    expectTwin(live, door)
    expectContinues(live)
  })
}
case("the variance forest: a copied depth is left", {
  live <- buildVariance()
  spec <- dbartsSpec(
    dbartsData(x, y),
    power = 2.5,
    n.trees = 8L,
    variance = varianceForest()
  )
  same(spec$model@variance@power, 2.5, "the copy")
  live$setModel(spec$model)
  same(live$getVarianceForest()$power, 2, "left")
  same(live$model@tree.prior@power, 2.5, "the mean depth moves")
  twin <- buildVariance(variance = list(power = 2), power = 2.5)
  same(draws(live), draws(twin), "draws")
})
case("the variance forest: a stated depth at the value in force", {
  # recorded as a statement whatever its value (dec-B739), nothing installed
  live <- buildVariance()
  untouched <- buildVariance()
  inForce <- live$getVarianceForest()$power
  live$setModel(buildVariance(variance = list(power = inForce))$model)
  same("power" %in% live$model@variance@stated, TRUE, "stated")
  same(draws(live), draws(untouched), "draws")
})
case("the variance forest: another tree count is refused, untouched", {
  live <- buildVariance()
  untouched <- buildVariance()
  given <- buildVariance(variance = list(n.trees = 20L, power = 4))
  message <- refusal(live$setModel(given$model))
  expectFound(message, "the variance forest's tree count")
  expectUntouched(live, untouched)
})
case("the variance forest: its door's write is stated and goes over", {
  source <- buildVariance()
  source$setVarianceForest(power = 3)
  same(source$model@variance@stated, "power", "stated")
  live <- buildVariance()
  live$setModel(source$model)
  same(live$getVarianceForest()$power, 3, "installed")
})
case("the variance forest: the later write wins", {
  live <- buildVariance()
  door <- buildVariance()
  live$setModel(buildVariance(variance = list(power = 4))$model)
  live$setVarianceForest(power = 3)
  door$setVarianceForest(power = 3)
  expectTwin(live, door)
  live$setModel(buildVariance(variance = list(power = 4))$model)
  door$setVarianceForest(power = 4)
  expectTwin(live, door, "and back")
})

## --- a size the leaf prior cannot give ------------------------------------------
case("the df candidate: no size, refused by name", {
  live <- build(dfEntries)
  untouched <- build(dfEntries)
  message <- refusal(live$setLeafPrior(normal(k = Inf)))
  expectFound(message, "gives no positive finite size")
  expectFound(message, "$setForest(\"mu\", sd = v)")
  expectUntouched(live, untouched)
})

## --- $setTreePrior's split probabilities on one forest --------------------------
dartControl <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  n.samples = 4L,
  n.burn = 6L,
  seed = 5L,
  updateState = FALSE,
  verbose = FALSE
)
buildDart <- function(...) {
  dbarts(x, y, n.trees = 8L, control = dartControl, ...)
}
case("DART: dart(a = 0.7) fills the update delay as creation does", {
  live <- buildDart(split.probs = dart())
  live$setTreePrior(split.probs = dart(a = 0.7))
  twin <- buildDart(split.probs = dart(a = 0.7))
  same(live$model@tree.prior@update.delay, 3, "half the burn-in")
  expectTwin(live, twin)
})
case("DART: a bare dart fills the update delay as creation does", {
  live <- buildDart(split.probs = dart(a = 0.7))
  live$setTreePrior(split.probs = dart)
  expectTwin(live, buildDart(split.probs = dart()))
})
case("$setTreePrior: a NULL through a wrapper or a variable", {
  live <- dbarts(x, y, n.trees = 8L, control = ctl(), split.probs = c(0.2, 0.8))
  untouched <- dbarts(
    x,
    y,
    n.trees = 8L,
    control = ctl(),
    split.probs = c(0.2, 0.8)
  )
  wrapper <- function(sp = NULL) live$setTreePrior(split.probs = sp)
  wrapper()
  sp <- NULL
  live$setTreePrior(split.probs = sp)
  expectUntouched(live, untouched)
})
case("$setTreePrior: a zero split probability names the door", {
  live <- dbarts(x, y, n.trees = 8L, control = ctl())
  invisible(live$run(0L, 30L))
  message <- refusal(live$setTreePrior(split.probs = c(0, 1)))
  same(
    startsWith(message, "$setTreePrior cannot give split probability zero"),
    TRUE,
    message
  )
})

## --- what the review found unpinned -----------------------------------------------
case("$setModel: a leaf scale other than the sampler's", {
  live <- build(threeSharers)
  untouched <- build(threeSharers)
  model <- build(threeSharers, leaf.prior = normal(k = 3), power = 2.5)$model
  model@leaf.scale <- 2
  expectFound(
    refusal(live$setModel(model)),
    "cannot change the leaf scale of a sampler of several forests"
  )
  expectUntouched(live, untouched)
})
case("the group created at k = 3: a bare normal() gives the default", {
  live <- build(threeSharers, leaf.prior = normal(k = 3))
  live$setLeafPrior(normal())
  expectTwin(live, build(threeSharers))
})
case("the probit group after a run: drawn to drawn keeps the k in force", {
  live <- build(threeSharers, response = yBinary)
  invisible(draws(live))
  k <- live$getK()
  live$setLeafPrior(normal(k = chi(3, 2)))
  same(live$getK(), k, "the k in force")
  expectContinues(live)
})
case("$setModel(twin$model): a forest's own move settings", {
  moves <- c(
    birth_death = 0.5,
    swap = 0,
    change = 0.5,
    perturb = 0,
    rule_gibbs = 0,
    birth = 0.5
  )
  withMoves <- list(
    mu1 = list(proposal.probs = moves),
    mu2 = list(power = 3),
    mu3 = list()
  )
  live <- build(threeSharers)
  live$setModel(build(withMoves)$model)
  twin <- build(withMoves)
  same(
    live$getForest(1L)$proposal.probs,
    twin$getForest(1L)$proposal.probs,
    "the reader"
  )
  expectTwin(live, twin)
})
for (entries in list(
  list(mu1 = list(), mu2 = list(sd = 0.5), tau = factorBasis),
  list(mu1 = list(), mu2 = list(sd = 0.5))
)) {
  case(paste("a lone sharer of", length(entries), "forests: normal(sd = )"), {
    live <- build(entries)
    live$setLeafPrior(normal(sd = 0.8))
    expectTwin(live, build(entries, leaf.prior = normal(sd = 0.8)))
  })
}

## --- a coefficient's prior the model states (dec-B744) ------------------------
# each as $setForest writes it; a record stating none is left (dec-B652)
studentTau <- list(mu = list(), tau = c(factorBasis, amplitude = student(4)))
normalTau <- list(mu = list(), tau = c(factorBasis, amplitude = normal()))
drawnMu <- oneCandidate(amplitude = normal())
coefficientCases <- list(
  list("tau's student(4)", oneCandidate(), studentTau, "tau", student(4)),
  list(
    "tau's fixed()",
    oneCandidate(),
    list(mu = list(), tau = c(factorBasis, amplitude = fixed())),
    "tau",
    fixed()
  ),
  list(
    "tau's normal() over student(4)",
    studentTau,
    normalTau,
    "tau",
    normal()
  ),
  list("mu's normal()", oneCandidate(), drawnMu, "mu", normal()),
  list(
    "mu's fixed() over normal()",
    drawnMu,
    oneCandidate(amplitude = fixed()),
    "mu",
    fixed()
  )
)
for (entry in coefficientCases) {
  case(paste("$setModel as $setForest:", entry[[1L]]), {
    live <- build(entry[[2L]])
    door <- build(entry[[2L]])
    suppressMessages(live$setModel(build(entry[[3L]])$model))
    door$setForest(entry[[4L]], amplitude = entry[[5L]])
    expectTwin(live, door)
    expectContinues(live)
  })
}
# normal() on a forest with a basis is its default: stated or not it draws
# the same, and a model stating it records the statement
for (basis in list(factorBasis, list(basis = ~dose, n.trees = 6L))) {
  case(
    paste("a basis forest's normal(), stated or not:", deparse(basis$basis)),
    {
      bare <- build(list(mu = list(), tau = basis))
      stating <- build(list(mu = list(), tau = c(basis, amplitude = normal())))
      same(stating$model@forests[[2L]]@amplitude.df, Inf, "recorded")
      same(stating$getForest("tau")$amplitude, normal(), "read back")
      same(draws(bare), draws(stating), "draws")
      live <- build(list(mu = list(), tau = basis))
      live$setModel(stating$model)
      same(live$model@forests[[2L]]@amplitude.df, Inf, "$setModel records it")
      same(
        live$getLeafPrior("tau")$amplitude,
        stating$getLeafPrior("tau")$amplitude,
        "the engine's reader after $setModel"
      )
      expectTwin(
        live,
        build(list(mu = list(), tau = c(basis, amplitude = normal()))),
        "$setModel"
      )
    }
  )
}
case("$setModel as $setForest: a coefficient and an sd in one call", {
  live <- build(oneCandidate())
  door <- build(oneCandidate())
  live$setModel(build(oneCandidate(amplitude = student(3), sd = 0.8))$model)
  door$setForest("mu", amplitude = student(3), sd = 0.8)
  expectTwin(live, door)
  expectContinues(live)
})
case("$setModel: a coefficient the door refuses, nothing written", {
  # drawn on a forest sharing the total with others and stating no sd: the
  # check runs against the model the call plans, before any write
  live <- build(threeSharers)
  untouched <- build(threeSharers)
  model <- live$model
  model@tree.prior@power <- 2.5
  model@forests[[1L]]@amplitude.df <- Inf
  expectFound(refusal(live$setModel(model)), "share one total")
  expectUntouched(live, untouched)
})

## --- what $setModel keeps, said once per session (dec-B730) -----------------------
onceState <- dbarts:::onceWarnState
keptKey <- "setModel.kept"
keptMessages <- function(expr) {
  texts <- character()
  withCallingHandlers(
    expr,
    dbartsSetModelKeptMessage = function(condition) {
      texts <<- c(texts, conditionMessage(condition))
      invokeRestart("muffleMessage")
    }
  )
  texts
}
case("$setModel: a level-only model, a forest stating its sd", {
  # the documented level-only use: taken, the sd and the parts kept
  stating <- list(mu1 = list(sd = 0.5), mu2 = list(), mu3 = list())
  live <- build(stating)
  door <- build(stating)
  given <- build(followers, power = 2.5)
  onceState[[keptKey]] <- NULL
  texts <- keptMessages(live$setModel(given$model))
  door$setTreePrior(power = 2.5)
  expectTwin(live, door)
  same(length(texts), 1L, "one message")
  expectFound(texts, "forest \"mu1\": sd 0.5 (new: set by leaf.prior)\n")
  expectFound(
    texts,
    "forest \"mu2\": 1/2 of the prior total (new: 1/3)"
  )
  # once per session: a second kept number says nothing
  live <- build(threeSharers)
  same(length(keptMessages(live$setModel(given$model))), 0L, "once")
})
case("$setModel: a kept power is named with its door", {
  live <- build(threeSharers)
  onceState[[keptKey]] <- NULL
  texts <- keptMessages(live$setModel(build(followers, power = 2.5)$model))
  expectFound(
    texts,
    paste0(
      "$setModel kept these settings; a new sampler made from the model would ",
      "differ:\n  forest \"mu2\": power 3 (new: 2.5); to change it, ",
      "$setForest(\"mu2\", power = 2.5)\n"
    )
  )
  same(depthOf(live, 2L, "power"), 3, "kept")
})
case("$setModel: an unstated coefficient is kept and named", {
  # the level-only model states no coefficient: tau keeps student(4)
  live <- build(studentTau)
  door <- build(studentTau)
  onceState[[keptKey]] <- NULL
  texts <- keptMessages(live$setModel(build(oneCandidate(), power = 2.5)$model))
  door$setTreePrior(power = 2.5)
  expectTwin(live, door)
  expectFound(
    texts,
    paste0(
      "forest \"tau\": amplitude student(4) (new: normal()); to change it, ",
      "$setForest(\"tau\", amplitude = normal())\n"
    )
  )
  # mu keeps normal(), its record as creation writes it
  live <- build(drawnMu)
  door <- build(drawnMu)
  suppressMessages(live$setModel(build(oneCandidate(), power = 2.5)$model))
  door$setTreePrior(power = 2.5)
  same(live$model@forests[[1L]]@held.amplitude, FALSE, "mu drawn")
  same(live$model@forests[[1L]]@amplitude.df, Inf, "mu's normal()")
  expectTwin(live, door, "mu")
  # one of three forests with no basis keeps its normal() and its sd
  stating <- list(
    mu1 = list(amplitude = normal(), sd = 0.5),
    mu2 = list(),
    mu3 = list()
  )
  live <- build(stating)
  door <- build(stating)
  suppressMessages(live$setModel(build(followers, power = 2.5)$model))
  door$setTreePrior(power = 2.5)
  same(live$model@forests[[1L]]@amplitude.df, Inf, "mu1's normal()")
  same(live$model@forests[[1L]]@sd, 0.5, "mu1's sd")
  expectTwin(live, door, "three forests")
})
case("$setModel: a basis forest's kept sd, named where it differs", {
  # a sampler created from a model stating no sd runs the default, which a
  # forest stating it keeps silently and one stating another names with it
  plain <- build(list(mu = list(), tau = factorBasis))
  unit <- plain$getForest(2L)$sd
  atDefault <- build(list(mu = list(), tau = c(factorBasis, list(sd = unit))))
  onceState[[keptKey]] <- NULL
  same(length(keptMessages(atDefault$setModel(plain$model))), 0L, "default")
  apart <- build(list(mu = list(), tau = c(factorBasis, list(sd = 0.7))))
  onceState[[keptKey]] <- NULL
  texts <- keptMessages(apart$setModel(plain$model))
  same(length(texts), 1L, "one message")
  stated <- dbarts:::exactNumber(unit)
  same(as.double(stated), unit, "the number in the message is the default")
  expectFound(
    texts,
    paste0(
      "forest \"tau\": sd 0.7 (new: ",
      stated,
      "); to change it, $setForest(\"tau\", sd = ",
      stated,
      ")\n"
    )
  )
  same(apart$getForest(2L)$sd, 0.7, "kept")
  # the call the message suggests states the default itself
  apart$setForest("tau", sd = as.double(stated))
  same(apart$getForest(2L)$sd, unit, "the suggested call")
})
case("$setModel: nothing kept that differs, no message", {
  onceState[[keptKey]] <- NULL
  live <- build(threeSharers)
  same(length(keptMessages(live$setModel(live$model))), 0L, "its own model")
  live <- build(oneCandidate(sd = 1.2))
  same(
    length(keptMessages(live$setModel(build(oneCandidate())$model))),
    0L,
    "the one candidate's sd goes with the leaf prior"
  )
  onceState[[keptKey]] <- NULL
  live <- build(threeSharers)
  caught <- tryCatch(
    live$setModel(build(followers, power = 2.5)$model),
    message = function(condition) class(condition)
  )
  same(
    caught,
    c("dbartsSetModelKeptMessage", "dbartsMessage", "message", "condition"),
    "its class, which suppressMessages silences"
  )
  onceState[[keptKey]] <- NULL
})

## --- the refusals' words -----------------------------------------------------------
case("a forest stating nothing: no statement is claimed", {
  live <- build(threeSharers)
  model <- live$model
  model@forests[[3L]]@power <- 2.5
  message <- refusal(live$setModel(model))
  expectFound(
    message,
    "forest \"mu3\"'s 'power': change it with $setForest(\"mu3\", power = 2.5)"
  )
  entries <- list(tau = factorBasis, gamma = list(basis = ~dose, n.trees = 6L))
  live <- dbarts(
    x,
    y,
    forests = lapply(entries, function(a) do.call(forest, a)),
    control = ctl()
  )
  untouched <- dbarts(
    x,
    y,
    forests = lapply(entries, function(a) do.call(forest, a)),
    control = ctl()
  )
  # the tree prior is forest 1's, which states no power here
  model <- live$model
  model@tree.prior@power <- 2.5
  live$setModel(model)
  expectUntouched(live, untouched)
  expectFound(
    refusal(live$setTreePrior(power = 3)),
    paste0(
      "'power' given to $setTreePrior reaches no forest: every forest of ",
      "this sampler has a basis; change one with ",
      "$setForest(\"tau\", power = 3)"
    )
  )
})
case("multinomial: split probabilities in creation's words", {
  live <- buildMultinomial()
  words <- "a multinomial (softmax) model does not support 'split.probs'"
  expectFound(refusal(live$setTreePrior(split.probs = c(0.2, 0.8))), words)
  model <- live$model
  model@tree.prior@splitProbabilities <- c(0.2, 0.8)
  expectFound(refusal(live$setModel(model)), words)
})

# a binary family draws k by default, which a model whose every forest with no
# basis states its size does not: its own model, and a model stating a size,
# are taken as they are on a gaussian fit
for (family in c("probit", "logistic")) {
  case(paste(family, "several forests: stated sizes"), {
    own <- build(
      list(list(sd = 0.5), factorBasis),
      response = yBinary,
      family = family
    )
    expectFound(
      refusal(own$setModel(own$model)),
      "taken",
      "its own model"
    )
    live <- build(
      list(list(), factorBasis),
      response = yBinary,
      family = family
    )
    twin <- build(
      list(list(sd = 0.5), factorBasis),
      response = yBinary,
      family = family
    )
    expectFound(refusal(live$setModel(twin$model)), "taken", "a stated size")
    expectTwin(live, twin, "a stated size")
  })
}
