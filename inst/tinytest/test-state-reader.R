# A saved state is read by one reader, whether it is restored (setState, a copy,
# a reload) or a warm start's donor (installTrees). Here each kind of forest and
# family that writes a block of its own goes round both ways, with and without
# the "kind" its forests name, and every block a state can hold is damaged in
# turn: the refusal names the block and leaves the sampler as it was. What only
# a restore takes is not read from a donor, so damage there does not stop a warm
# start.

student <- dbartsFamilies$student
nbinom <- dbartsFamilies$nbinom
forest <- dbartsForests$forest

set.seed(20261228L)
n <- 90L
# x1 is on six points unevenly spaced, so its cut points are weighted
x <- cbind(x1 = (seq_len(n) %% 6L)^2, x2 = runif(n), x3 = runif(n))
f <- 2.5 * x[, 2L] - 1.2
y <- f + rnorm(n, sd = 0.3 + 0.5 * x[, 3L])
z <- rep(c(0, 1), length.out = n)
binary <- as.double(rbinom(n, 1L, plogis(2 * f)))
ordered <- cut(y, c(-Inf, -0.4, 0.5, Inf), labels = FALSE)
counts <- as.double(rnbinom(n, size = 3, mu = exp(0.6 * f + 1)))
# a factor of 80 levels keeps its splits in a channel beside the trees
wide <- data.frame(g = factor(rep_len(1:80, n), levels = 1:80), x)

kinds <- list(
  gaussian = list(x, y),
  drawnK = list(x, y, leaf.prior = quote(normal(k = chi(1.5, 2)))),
  dart = list(x, y, split.probs = quote(dart())),
  linear = list(x, y, leaf.prior = quote(linear(columns = 2L))),
  monotone = list(x, y, monotone = c(x2 = 1)),
  student = list(x, y, family = student()),
  probit = list(x, binary, family = "probit"),
  logistic = list(x, binary, family = "logistic"),
  ordinal = list(x, ordered, family = "ordinal"),
  nbinom = list(x, counts, family = nbinom()),
  variance = list(x, y, variance = quote(varianceForest(n.trees = 4L))),
  factor = list(wide, y),
  factorVariance = list(
    wide,
    y,
    variance = quote(varianceForest(n.trees = 4L))
  ),
  twoForests = list(x, y, forests = list(forest(), forest(basis = ~z))),
  largeTotals = list(x, counts, family = nbinom(shape = 500))
)
# the blocks each kind is here for, one of them a forest's own where it has a
# name in both lists
ownBlocks <- list(
  gaussian = c("tree.vars", "saved.vars", "sigma", "rng.state", "kind"),
  drawnK = "k",
  dart = c("dart.log.weights", "dart.alpha", "dart.updates.skipped"),
  linear = c(
    "tree.params",
    "saved.params",
    "leaf.covariate.center",
    "leaf.covariate.scale"
  ),
  student = c("latents", "resid.df"),
  probit = "latents",
  logistic = c("latents", "latents.changed"),
  ordinal = "thresholds",
  nbinom = "shape",
  variance = c("variance.vars", "variance.saved.vars"),
  factor = c("tree.masks", "saved.masks"),
  factorVariance = c("variance.masks", "variance.saved.masks"),
  twoForests = "glue",
  largeTotals = c("latents", "backward")
)
# what a warm start does not read
restoreOnly <- c(
  "latents",
  "latents.changed",
  "marked.rows",
  "rng.state",
  "resid.df",
  "thresholds",
  "shape",
  "leaf.covariate.center",
  "leaf.covariate.scale",
  "backward"
)

make <- function(kind, seed = 72L, run = TRUE) {
  control <- dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 3L,
    keepTrees = TRUE,
    updateState = FALSE,
    seed = seed,
    verbose = FALSE
  )
  sampler <- do.call(
    dbarts,
    c(kinds[[kind]], list(control = control, n.trees = 6L))
  )
  if (run) {
    sampler$run(10L, 3L)
  }
  sampler
}
stored <- function(sampler) {
  sampler$storeState()
  sampler$state
}
present <- function(blocks) names(blocks)[!vapply(blocks, is.null, NA)]
# the state with a block of its second chain, or of that chain's last forest,
# replaced, NULL taking it out
withBlock <- function(state, name, value, inForest = FALSE) {
  if (inForest) {
    last <- length(state[[2L]]$forests)
    state[[2L]]$forests[[last]][[name]] <- value
  } else {
    state[[2L]][[name]] <- value
  }
  state
}
withoutKinds <- function(state) {
  for (chain in seq_along(state)) {
    for (entry in seq_along(state[[chain]]$forests)) {
      state[[chain]]$forests[[entry]]$kind <- NULL
    }
  }
  state
}
# the message an install stops with, NA where it goes through; a sampler that
# refuses stores the bytes it stored before
answer <- function(sampler, install, info) {
  before <- serialize(stored(sampler), NULL)
  message <- tryCatch(
    {
      install(sampler)
      NA_character_
    },
    error = conditionMessage
  )
  if (!is.na(message)) {
    expect_identical(serialize(stored(sampler), NULL), before, info = info)
  }
  message
}
restore <- function(state) function(sampler) sampler$setState(state)
start <- function(state) function(sampler) sampler$installTrees(state)

for (kind in names(kinds)) {
  state <- stored(make(kind, 71L))
  chainBlocks <- setdiff(present(state[[2L]]), "forests")
  lastForest <- state[[2L]]$forests[[length(state[[2L]]$forests)]]
  forestBlocks <- present(lastForest)
  expect_true(
    all(ownBlocks[[kind]] %in% c(chainBlocks, forestBlocks)),
    info = kind
  )
  expect_true(any(lastForest$tree.vars > 0L), info = kind)
  for (chain in state) {
    for (entry in chain$forests) {
      expect_identical(entry$kind, "mean", info = kind)
    }
  }

  # --- round trips ---
  # restored, a sampler that has not run stores what it was given and goes on
  # as one given the state without its kinds does
  restored <- make(kind, run = FALSE)
  unnamed <- make(kind, run = FALSE)
  expect_true(restored$setState(state), info = kind)
  expect_identical(stored(restored), state, info = kind)
  expect_true(unnamed$setState(withoutKinds(state)), info = kind)
  expect_identical(restored$run(0L, 2L), unnamed$run(0L, 2L), info = kind)
  startable <- kind != "twoForests"
  if (startable) {
    started <- make(kind)
    unnamed <- make(kind)
    expect_true(started$installTrees(state), info = kind)
    # the chains start from the first and the fourth of the six kept draws
    slot <- seq_len(state[[1L]]$forests[[1L]]$saved.sizes[1L])
    expect_identical(
      stored(started)[[1L]]$forests[[1L]]$tree.vars[slot],
      state[[1L]]$forests[[1L]]$saved.vars[slot],
      info = kind
    )
    unnamed$installTrees(withoutKinds(state))
    expect_identical(started$run(0L, 2L), unnamed$run(0L, 2L), info = kind)
  }

  # --- every block, damaged ---
  sampler <- make(kind)
  required <- c("tree.vars", "tree.values", "tree.sizes", "fit.scale")
  for (name in c(chainBlocks, forestBlocks)) {
    info <- paste(kind, name)
    inForest <- name %in% forestBlocks
    # a list is what no block is, a wrong type for every one
    damaged <- withBlock(state, name, list(1), inForest)
    malformed <- paste0("block '", name, "' is malformed")
    expect_identical(
      answer(sampler, restore(damaged), info),
      paste("sampler state", malformed),
      info = info
    )
    if (startable) {
      expect_identical(
        answer(make(kind), start(damaged), info),
        if (name %in% restoreOnly) {
          NA_character_
        } else {
          paste("warm-start donor", malformed)
        },
        info = info
      )
    }
    if (name %in% required) {
      missing <- withBlock(state, name, NULL, inForest)
      absent <- paste0("is missing required block '", name, "'")
      expect_identical(
        answer(sampler, restore(missing), info),
        paste("sampler state", absent),
        info = info
      )
      if (startable) {
        expect_identical(
          answer(sampler, start(missing), info),
          paste("warm-start donor", absent),
          info = info
        )
      }
    }
  }
}

# --- wrong lengths and values ---
# each names the block that is wrong, in both forms
refusedBy <- function(kind, damage, block, warm = TRUE) {
  sampler <- make(kind)
  damaged <- damage(stored(make(kind, 71L)))
  malformed <- paste0("block '", block, "' is malformed")
  info <- paste(kind, block)
  expect_identical(
    answer(sampler, restore(damaged), info),
    paste("sampler state", malformed),
    info = info
  )
  if (warm) {
    expect_identical(
      answer(sampler, start(damaged), info),
      paste("warm-start donor", malformed),
      info = info
    )
  }
}
shorten <- function(name, inForest = FALSE) {
  function(state) {
    blocks <- if (inForest) state[[2L]]$forests[[1L]] else state[[2L]]
    withBlock(state, name, blocks[[name]][-1L], inForest)
  }
}
for (block in c("tree.values", "tree.sizes", "tree.flags", "saved.sizes")) {
  refusedBy("gaussian", shorten(block, TRUE), block)
}
refusedBy("linear", shorten("tree.params", TRUE), "tree.params")
refusedBy("linear", shorten("saved.params", TRUE), "saved.params")
refusedBy("factor", shorten("tree.masks", TRUE), "tree.masks")
for (block in c("variance.values", "variance.sizes", "variance.saved.flags")) {
  refusedBy("variance", shorten(block), block)
}
refusedBy("factorVariance", shorten("variance.masks"), "variance.masks")
refusedBy("gaussian", shorten("fit.scale"), "fit.scale")
refusedBy("twoForests", shorten("glue"), "glue", warm = FALSE)
for (glue in list(c(1e300, 1), c(1, 1e300, 1, 1), c(0, 1), c(1.5, 1, 1, 1))) {
  refusedBy(
    "twoForests",
    function(state) withBlock(state, "glue", glue),
    "glue",
    warm = FALSE
  )
}
refusedBy(
  "dart",
  function(state) withBlock(state, "dart.updates.skipped", -1L),
  "dart.updates.skipped"
)
# a restore alone reads the generator. A plain build that lets an empty one by
# installs it and keeps the sampler's own stream; one under the
# undefined-behavior sanitizer stops there, on a copy from a null pointer
refusedBy(
  "gaussian",
  function(state) withBlock(state, "rng.state", integer()),
  "rng.state",
  warm = FALSE
)
refusedBy(
  "drawnK",
  function(state) withBlock(state, "k", c(1, 2), TRUE),
  "k"
)
# a node on a column the state has not, and one on none
for (column in c(4L, 0L, NA)) {
  refusedBy(
    "gaussian",
    function(state) {
      state[[2L]]$forests[[1L]]$tree.vars[1L] <- column
      state
    },
    "tree.vars"
  )
}
# a chain whose leaves are not the other's
linearState <- stored(make("linear", 71L))
mixed <- stored(make("gaussian", 71L))
mixed[[2L]] <- linearState[[2L]]
expect_identical(
  answer(make("gaussian"), start(mixed), "mixed leaves"),
  "warm-start donor block 'tree.params' is malformed"
)

# --- refusals that name no block ---
state <- stored(make("gaussian", 71L))
withAttribute <- function(name, value) {
  attr(state, name) <- value
  state
}
grid <- attr(state, "cutPoints")
said <- list(
  "%s holds a forest of kind 'scale', which this version of dbarts cannot read" = withBlock(
    state,
    "kind",
    "scale",
    TRUE
  ),
  "%s was written by a later version of dbarts (encoding version 2; this one reads up to 1); update dbarts to use it" = withAttribute(
    "formatVersion",
    2L
  ),
  "%s chain holds no forests" = withBlock(state, "forests", list()),
  "%s is missing required block 'forests'" = withBlock(state, "forests", NULL),
  "malformed cut points in %s" = withAttribute("cutPoints", NULL),
  "malformed cut points in %s" = withAttribute("cutPoints", c(1, 2, 3)),
  "malformed cut points in %s" = withAttribute(
    "cutPoints",
    c(grid[-1L], list("a"))
  ),
  "malformed cut points in %s" = withAttribute(
    "cutPoints",
    c(grid[-1L], list(double()))
  ),
  "%s was fit to 2 predictors and this sampler holds 3" = withAttribute(
    "cutPoints",
    grid[-1L]
  ),
  "malformed sample number in %s" = withAttribute("currentSampleNum", -1L),
  "malformed recorded draw count in %s" = withAttribute("recordedDraws", 3),
  "malformed missing-value columns in %s" = withAttribute(
    "missing.columns",
    c(FALSE, NA, FALSE)
  )
)
sampler <- make("gaussian")
for (i in seq_along(said)) {
  for (form in c("sampler state", "warm-start donor")) {
    install <- if (form == "sampler state") restore else start
    expect_identical(
      answer(sampler, install(said[[i]]), names(said)[i]),
      sprintf(names(said)[i], form)
    )
  }
}
# a chain that is no list holds no blocks
notLists <- state
notLists[[2L]] <- c(forests = 1)
expect_identical(
  answer(sampler, restore(notLists), "chain"),
  "sampler state is missing required block 'forests'"
)
# an old encoding, as which no version or a damaged one reads, and an object of
# the class that is no list
for (install in list(restore, start)) {
  for (version in list(NULL, 0L, -1L, NA_integer_, 1, integer(), c(1L, 1L))) {
    old <- withAttribute("formatVersion", version)
    expect_true(
      grepl(
        "encoding version 0 (written by dbarts ",
        answer(sampler, install(old), "version"),
        fixed = TRUE
      ),
      info = deparse(version)
    )
  }
  expect_true(grepl(
    "must be a sampler's stored state",
    answer(sampler, install(structure(1, class = "bartcoreState")), "class"),
    fixed = TRUE
  ))
}
# the weights of the cut points, which a warm start does not read
unweighted <- withAttribute("cutMass", list(1))
expect_true(is.list(attr(state, "cutMass")))
expect_identical(
  answer(sampler, restore(unweighted), "weights"),
  "malformed cut weights in sampler state"
)
expect_identical(
  answer(sampler, start(unweighted), "weights"),
  NA_character_
)
