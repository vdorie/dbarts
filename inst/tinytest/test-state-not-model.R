# A saved state holds the chain, not the model. It carries trees, leaf
# values, the quantities the sampler draws, the generator and a record of the
# response mapping it was read under; it carries no prior parameter and no
# value the sampler holds fixed. An install - setState, copy, a reload, a warm
# start - never changes the sampler's model, its response mapping included,
# and converts nothing: the state's numbers are on the internal scale and are
# read against the recipient's mapping. The oracles: a store, write, restore
# matches a twin that wrote and restored its own state, reader and draws; a
# state carrying a block for a value the recipient holds fixed installs as
# one without it; and a state from another mapping reads back as stored, its
# fits the donor's once each is taken back through its own mapping.

# the vocabularies, for argument lists built ahead of the call
for (name in c("normal", "chi", "invchi", "linear", "gp", "dart", "fixed")) {
  assign(name, dbartsPriors[[name]])
}
student <- dbartsFamilies$student
nbinom <- dbartsFamilies$nbinom
gaussian <- dbartsFamilies$gaussian
forest <- dbartsForests$forest

set.seed(61)
n <- 80L
p <- 3L
x <- matrix(runif(n * p), n, p)
colnames(x) <- paste0("x", seq_len(p))
z <- rbinom(n, 1L, 0.5)
y <- 4 * sin(pi * x[, 1L]) + 2 * x[, 2L] + rnorm(n, sd = 0.3)
counts <- rpois(n, exp(0.5 + x[, 1L]))
# a response whose range is symmetric about zero, exactly, so a stretch of it
# moves the range and leaves the shift, the midpoint, at zero to the last bit
centered <- y - (min(y) + max(y)) / 2
centered[which.min(centered)] <- -max(centered)

stateControl <- function(...) {
  dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 4L,
    updateState = FALSE,
    seed = 17L,
    ...
  )
}
make <- function(..., response = y, control = stateControl()) {
  set.seed(5L)
  sampler <- dbarts(x, response, control = control, n.trees = 12L, ...)
  invisible(sampler$run(10L, 0L))
  sampler
}
stored <- function(sampler) {
  sampler$storeState()
  sampler$state
}
sweeps <- function(sampler) sampler$run(0L, 3L)
# the units a sampler's numbers are in, the sampler's transform
units <- function(sampler) stored(sampler)[[1L]]$fit.scale
# a state's numbers, less its record of the mapping it was read under and of
# whether an nbinom sampler was changed, as an install changes one. A gp
# leaf's parameters are its per-observation fits; the values its flat trees
# carry are reporting means, formed again at each read, and are dropped where
# 'means' is FALSE; the read-back compares them as doubles to rounding.
unlabeled <- function(state, means = TRUE) {
  for (chain in seq_along(state)) {
    state[[chain]]$fit.scale <- NULL
    state[[chain]]$latents.changed <- NULL
    if (!means) {
      for (f in seq_along(state[[chain]]$forests)) {
        state[[chain]]$forests[[f]]$tree.values <- NULL
      }
    }
  }
  state
}
# response-scale values taken back to the sampler's internal scale
internal <- function(sampler, values) {
  prior <- sampler$getLeafPrior()
  if (is.null(prior[["response.scale"]])) {
    prior <- prior[[1L]]
  }
  (values - prior$response.shift) / prior$response.scale
}

# --- store, write, restore: the write stands, and the reader and the next
# draws are those of a twin that wrote and restored its own state ---
storeWriteRestore <- function(label, build, write) {
  a <- build()
  twin <- build()
  before <- stored(a)
  write(a)
  a$setState(before)
  write(twin)
  twin$setState(stored(twin))
  expect_identical(a$getLeafPrior(), twin$getLeafPrior(), info = label)
  expect_identical(a$getK(), twin$getK(), info = label)
  expect_identical(a$getSigmas(), twin$getSigmas(), info = label)
  expect_identical(sweeps(a), sweeps(twin), info = label)
}
storeWriteRestore("k", function() make(), function(s) {
  s$setLeafPrior(normal(k = 5))
})
storeWriteRestore(
  "named sd",
  function() make(leaf.prior = normal(sd = 1)),
  function(s) s$setLeafPrior(normal(sd = 0.3))
)
storeWriteRestore("sd hyperprior", function() make(), function(s) {
  s$setLeafPrior(normal(sd = invchi(3, 0.5)))
})
storeWriteRestore(
  "fixed sigma",
  function() {
    make(family = gaussian(sigma = fixed(1)))
  },
  function(s) s$setSigma(2)
)
storeWriteRestore(
  "forest spread",
  function() make(forests = list(forest(), forest(basis = ~ factor(z)))),
  function(s) {
    s$setForest(1, sd = 0.35)
    s$setForest(2, sd = 0.6)
  }
)

# a sigma written to a sampler that holds it fixed is recorded on the model,
# so a copy keeps it with no state stored at all
fixedSigma <- make(family = gaussian(sigma = fixed(1)))
fixedSigma$setSigma(2)
expect_equal(fixedSigma$model@resid.prior@value, 4)
expect_equal(unname(fixedSigma$copy()$getSigmas()), c(2, 2))

# --- a state carrying a block for a value the recipient holds fixed, as one
# written before did, installs as one without it ---
withBlocks <- function(label, build, edit) {
  a <- build()
  state <- stored(a)
  plain <- build()
  plain$setState(state)
  edited <- build()
  edited$setState(edit(state))
  expect_identical(edited$getLeafPrior(), plain$getLeafPrior(), info = label)
  expect_identical(sweeps(edited), sweeps(plain), info = label)
}
editChains <- function(state, f) {
  for (chain in seq_along(state)) {
    state[[chain]] <- f(state[[chain]])
  }
  state
}
withBlocks("k and leaf scale", function() make(), function(state) {
  editChains(state, function(chain) {
    chain$forests[[1L]]$k <- 4
    chain$forests[[1L]]$leaf.scale <- 0.01
    chain
  })
})
withBlocks(
  "sigma",
  function() {
    make(family = gaussian(sigma = fixed(1)))
  },
  function(state) {
    editChains(state, function(chain) {
      chain$sigma <- 3
      chain
    })
  }
)
withBlocks("df", function() make(family = student(df = 3)), function(state) {
  editChains(state, function(chain) {
    chain$resid.df <- 30
    chain
  })
})
withBlocks(
  "shape",
  function() {
    make(response = counts, family = nbinom(shape = 5))
  },
  function(state) {
    editChains(state, function(chain) {
      chain$shape <- 20
      chain
    })
  }
)
withBlocks(
  "concentration",
  function() {
    make(
      split.probs = dart(alpha = 0.5, update.alpha = FALSE, update.delay = 0L)
    )
  },
  function(state) {
    editChains(state, function(chain) {
      chain$dart.alpha <- 5
      chain
    })
  }
)
# the glue is [K, q_1..q_K, amplitudes, K prior variances]: forest 2 holds a
# fixed variance in one build and fixed amplitudes in the other
twoFixed <- function(...) {
  make(forests = list(forest(), forest(basis = ~ factor(z), ...)))
}
withBlocks(
  "fixed amplitude variance",
  function() {
    twoFixed()
  },
  function(state) {
    editChains(state, function(chain) {
      chain$glue[[length(chain$glue)]] <- 50
      chain
    })
  }
)
withBlocks(
  "fixed amplitudes",
  function() {
    twoFixed(amplitude = dbartsPriors$fixed())
  },
  function(state) {
    editChains(state, function(chain) {
      chain$glue[5:6] <- c(3, -2)
      chain
    })
  }
)
# none of those blocks is written where the value is fixed
expect_null(stored(make(family = gaussian(sigma = fixed(1))))[[1L]]$sigma)
expect_null(stored(make(family = student(df = 3)))[[1L]]$resid.df)
expect_null(
  stored(make(response = counts, family = nbinom(shape = 5)))[[1L]]$shape
)
expect_null(
  stored(make(split.probs = dart(alpha = 0.5, update.alpha = FALSE)))[[
    1L
  ]]$dart.alpha
)
expect_null(stored(make())[[1L]]$forests[[1L]]$k)

# --- drawn values still install ---
drawn <- make(leaf.prior = normal(k = chi(1.5, 2)), family = student())
state <- editChains(stored(drawn), function(chain) {
  chain$sigma <- 0.7
  chain$forests[[1L]]$k <- 3.5
  chain$resid.df <- 10
  chain
})
recipient <- make(leaf.prior = normal(k = chi(1.5, 2)), family = student())
recipient$setState(state)
# a stored sigma is the chain's internal one
expect_identical(
  unname(recipient$getSigmas()),
  rep(0.7 * recipient$getLeafPrior()$response.scale, 2L)
)
expect_identical(recipient$getK(), c(3.5, 3.5))
expect_identical(stored(recipient)[[2L]]$resid.df, 10)
drawnShape <- make(response = counts, family = nbinom())
shapeState <- editChains(stored(drawnShape), function(chain) {
  chain$shape <- 30
  chain
})
drawnShape$setState(shapeState)
expect_identical(drawnShape$getShape(), c(30, 30))
drawnAlpha <- make(split.probs = dart())
alphaState <- editChains(stored(drawnAlpha), function(chain) {
  chain$dart.alpha <- 0.25
  chain
})
drawnAlpha$setState(alphaState)
expect_identical(stored(drawnAlpha)[[1L]]$dart.alpha, 0.25)

# a gaussian state leaves a probit sampler's sigma, pinned at 1, where it is
yb <- as.double(y > median(y))
probit <- make(response = yb, family = "binomial")
probit$setState(stored(make()))
expect_identical(unname(probit$getSigmas()), c(1, 1))

# --- a state from one model under another: the recipient's reader stands ---
underAnother <- function(label, recipientArgs, donorArgs) {
  recipient <- do.call(make, recipientArgs)
  priorBefore <- recipient$getLeafPrior()
  recipient$setState(stored(do.call(make, donorArgs)))
  expect_identical(recipient$getLeafPrior(), priorBefore, info = label)
}
underAnother(
  "k",
  list(leaf.prior = normal(k = 2)),
  list(leaf.prior = normal(k = chi(1.5, 2)))
)
underAnother(
  "sd",
  list(leaf.prior = normal(sd = 0.5)),
  list(leaf.prior = normal(sd = 2))
)
underAnother(
  "df",
  list(family = student(df = 10)),
  list(family = student())
)
withDf <- make(family = student(df = 10))
withDf$setState(stored(make(family = student())))
expect_true(all(withDf$run(0L, 2L)$resid.df == 10))
withShape <- make(response = counts, family = nbinom(shape = 10))
withShape$setState(stored(make(response = counts, family = nbinom())))
expect_identical(withShape$getShape(), c(10, 10))

# --- the anchor, and installs as stored ---

# the reader is the recipient's across an install from a sampler on another
# response, under another mapping, for every naming and leaf model; nothing
# is converted, so the install is clean and the state read back is the
# installed one but for its records of the mapping and of a change
rescaled <- 3 * y + 10
stretched <- 3 * centered # another range, the same shift
acrossUnits <- function(
  label,
  args,
  response = rescaled,
  base = y,
  means = TRUE
) {
  recipient <- do.call(make, c(args, list(response = base)))
  priorBefore <- recipient$getLeafPrior()
  unitsBefore <- units(recipient)
  donor <- do.call(make, c(args, list(response = response)))
  expect_false(identical(units(donor), unitsBefore), info = label)
  installed <- stored(donor)
  expect_true(recipient$setState(installed), info = label)
  expect_identical(recipient$getLeafPrior(), priorBefore, info = label)
  expect_identical(units(recipient), unitsBefore, info = label)
  expect_identical(
    unlabeled(stored(recipient), means),
    unlabeled(installed, means),
    info = label
  )
  if (!means) {
    doubles <- function(state, f) {
      raw <- state[[1L]]$forests[[f]]$tree.values
      readBin(raw, "double", length(raw) %/% 8L)
    }
    for (f in seq_along(installed[[1L]]$forests)) {
      expect_equal(
        doubles(stored(recipient), f),
        doubles(installed, f),
        tolerance = 1e-15,
        info = label
      )
    }
  }
}
acrossUnits("k-named", list())
acrossUnits("sd-named", list(leaf.prior = normal(sd = 1)))
acrossUnits("drawn k", list(leaf.prior = normal(k = chi(1.5, 2))))
acrossUnits("sd hyperprior", list(leaf.prior = normal(sd = invchi(3, 1))))
acrossUnits("linear", list(leaf.prior = linear("x2")))
acrossUnits("monotone", list(monotone = c(1L, 0L, 0L)))
acrossUnits("gp", list(leaf.prior = gp("x2")), stretched, centered, FALSE)
acrossUnits("gp, another shift", list(leaf.prior = gp("x2")), means = FALSE)
acrossUnits(
  "forests with amplitudes",
  list(forests = list(forest(), forest(basis = ~ factor(z))))
)
acrossUnits("variance forest", list(variance = TRUE))
acrossUnits("count", list(family = nbinom()), 2L * counts, counts)

# a constant response's transform is units too, the window of width 1
# centered on its value, recorded as (c, c): a
# sampler on one keeps them across an install from a normal response, a state
# stored in them goes into a normal recipient as stored, and its own state is
# untouched
makeConstant <- function(...) {
  sampler <- NULL
  expect_warning(
    sampler <- make(response = rep(2, n), ...),
    "indistinguishable"
  )
  sampler
}
constantRecipient <- makeConstant()
constantPrior <- constantRecipient$getLeafPrior()
constantRecipient$setState(stored(make()))
expect_identical(constantRecipient$getLeafPrior(), constantPrior)
expect_identical(units(constantRecipient), c(2, 2))
keepConstant <- stateControl(keepTrees = TRUE)
constantDonor <- makeConstant(control = keepConstant)
invisible(constantDonor$run(0L, 3L))
normalRecipient <- make(control = keepConstant)
normalRecipient$setState(stored(constantDonor))
# absolute: a constant response's internal fits sit at zero
expect_true(
  max(abs(
    internal(normalRecipient, normalRecipient$predict(x)) -
      internal(constantDonor, constantDonor$predict(x))
  )) <
    1e-12
)
constantSelf <- makeConstant()
constantState <- stored(constantSelf)
constantSelf$setState(constantState)
constantTwin <- makeConstant()
constantTwin$setState(constantState)
expect_identical(sweeps(constantSelf), sweeps(constantTwin))
# a stored (c, c) read back is the window centered on c: a sampler made on a
# constant and given a varying response under the pinned transform still
# records (2, 2), and a reload, which re-creates on the varying response and
# installs the stored pair, reports it, shifts by 2 and continues as the
# sampler it was saved from (a pair read as c to c + 1 put the shift at 2.5)
pinnedConstant <- makeConstant()
pinnedConstant$setResponse(y, updateScale = FALSE)
invisible(pinnedConstant$run(5L, 0L))
expect_identical(units(pinnedConstant), c(2, 2))
expect_identical(pinnedConstant$getLeafPrior()$response.shift, 2)
pinnedFits <- pinnedConstant$getFitsWithoutOffset()
pinnedFile <- tempfile(fileext = ".rds")
saveRDS(pinnedConstant, pinnedFile)
pinnedReloaded <- readRDS(pinnedFile)
unlink(pinnedFile)
expect_identical(units(pinnedReloaded), c(2, 2))
expect_identical(pinnedReloaded$getLeafPrior()$response.shift, 2)
expect_equal(
  pinnedReloaded$getFitsWithoutOffset(),
  pinnedFits,
  tolerance = 1e-12
)
# the same streams, to the last digits a state install keeps
expect_equal(
  sweeps(pinnedReloaded),
  sweeps(pinnedConstant),
  tolerance = 1e-12
)

# a record that is not a transform is refused when a re-creation reads it: a
# non-finite or decreasing pair anywhere, and an equal one on the count family
withRecord <- function(sampler, record) {
  sampler$dataHeld@response.range <- record
  sampler
}
for (record in list(c(NaN, NaN), c(2, 1))) {
  expect_error(
    withRecord(make(), record)$copy(),
    "'response.range' record must be two finite numbers"
  )
}
expect_error(
  withRecord(make(response = counts, family = nbinom()), c(1, 1))$copy(),
  "the second above the first"
)

# prior-only draws are at the recipient's anchor after it, not the donor's
priorRecipient <- make()
priorRecipient$setState(stored(make(response = rescaled)))
lp <- priorRecipient$getLeafPrior()
set.seed(9)
priorDraws <- vapply(
  seq_len(300L),
  function(draw) {
    priorRecipient$sampleTreesFromPrior(updateState = FALSE)
    priorRecipient$sampleLeafParametersFromPrior(updateState = FALSE)
    priorRecipient$predict(x[1L, , drop = FALSE])[[1L]]
  },
  numeric(1L)
)
spread <- lp$k.scale / priorRecipient$getK()[[1L]]
expect_true(abs(mean(priorDraws) - lp$prior.mean) < 4 * spread / sqrt(300))
expect_true(abs(sd(priorDraws) / spread - 1) < 0.15)

# a state from another mapping goes in as stored, kept draws and live fit
# both: read on the recipient's scale they are not the donor's function, and
# taken back through each sampler's own mapping they are the same numbers; a
# gp leaf's replay solves its kernel system again, so its rounding is the
# solve's
asStored <- function(
  label,
  args,
  response = rescaled,
  base = y,
  tolerance = 1e-12,
  predicts = TRUE
) {
  control <- stateControl(keepTrees = TRUE)
  donor <- do.call(make, c(args, list(response = response, control = control)))
  invisible(donor$run(0L, 4L))
  recipient <- do.call(make, c(args, list(response = base, control = control)))
  expect_true(recipient$setState(stored(donor)), info = label)
  expect_false(identical(units(donor), units(recipient)), info = label)
  expect_false(
    isTRUE(all.equal(
      recipient$getFitsWithoutOffset(),
      donor$getFitsWithoutOffset()
    )),
    info = label
  )
  if (predicts) {
    expect_equal(
      internal(recipient, recipient$predict(x)),
      internal(donor, donor$predict(x)),
      tolerance = tolerance,
      info = label
    )
  }
  expect_equal(
    internal(recipient, recipient$getFitsWithoutOffset()),
    internal(donor, donor$getFitsWithoutOffset()),
    tolerance = tolerance,
    info = label
  )
  recipient
}
invisible(asStored("constant", list()))
invisible(asStored("monotone", list(monotone = c(1L, 0L, 0L))))
invisible(asStored("linear", list(leaf.prior = linear("x2"))))
invisible(asStored(
  "gp, equal shift",
  list(leaf.prior = gp("x2")),
  stretched,
  centered,
  tolerance = 1e-11
))
# no leaf model refuses another shift: a gp leaf and forests with amplitudes
# take the state as every other does
invisible(asStored(
  "gp, another shift",
  list(leaf.prior = gp("x2")),
  tolerance = 1e-11
))
# (a sampler whose forests carry amplitudes has no combined test fit)
invisible(asStored(
  "forests with amplitudes",
  list(forests = list(forest(), forest(basis = ~ factor(z)))),
  predicts = FALSE
))
invisible(asStored("count", list(family = nbinom()), 2L * counts, counts))
# a variance forest's factors go in as stored too, so the variance read on
# the recipient's scale is the donor's by the square of the two multipliers
varianceDonor <- make(response = rescaled, variance = TRUE)
varianceRecipient <- make(variance = TRUE)
expect_true(varianceRecipient$setState(stored(varianceDonor)))
expect_equal(
  varianceRecipient$getVariance() /
    varianceRecipient$getLeafPrior()$response.scale^2,
  varianceDonor$getVariance() / varianceDonor$getLeafPrior()$response.scale^2,
  tolerance = 1e-12
)
# a drawn sigma likewise: the internal value, so three times the donor's on a
# response a third as wide read back the other way
sigmaDonor <- make(response = rescaled)
sigmaRecipient <- make()
sigmaRecipient$setState(stored(sigmaDonor))
expect_equal(
  sigmaRecipient$getSigmas() / sigmaRecipient$getLeafPrior()$response.scale,
  sigmaDonor$getSigmas() / sigmaDonor$getLeafPrior()$response.scale,
  tolerance = 1e-14
)
expect_equal(sigmaRecipient$getSigmas(), sigmaDonor$getSigmas() / 3)

# a supplied gp lengthscale is the sampler's: saved draws made under another
# are refused, and without saved draws the state installs and the sampler
# keeps its own
keep <- stateControl(keepTrees = TRUE)
shortScale <- make(leaf.prior = gp("x2", lengthscale = 0.5), control = keep)
invisible(shortScale$run(0L, 4L))
longScale <- make(leaf.prior = gp("x2", lengthscale = 2), control = keep)
longBefore <- stored(longScale)
expect_error(
  longScale$setState(stored(shortScale)),
  "other lengthscales than"
)
expect_identical(stored(longScale), longBefore)
liveOnly <- make(leaf.prior = gp("x2", lengthscale = 2))
liveOnly$setState(stored(make(leaf.prior = gp("x2", lengthscale = 0.5))))
expect_identical(stored(liveOnly)[[1L]]$forests[[1L]]$leaf.lengthscales, 2)
# nor does a sampler that keeps no draws refuse them: it takes none
keepsNone <- make(leaf.prior = gp("x2", lengthscale = 2))
expect_true(keepsNone$setState(stored(shortScale)))
expect_identical(stored(keepsNone)[[1L]]$forests[[1L]]$leaf.lengthscales, 2)

# chains from two samplers on different ranges, combined into one state, go
# in as stored under the sampler's one mapping and run as one posterior: weak
# data, so a chain left under its own mapping would run under its own prior
# and show it
set.seed(4L)
nWeak <- 25L
xWeak <- matrix(runif(nWeak * 2L), nWeak, 2L)
yWeak <- 2 * xWeak[, 1L] + rnorm(nWeak, sd = 3)
weak <- function() {
  set.seed(5L)
  dbarts(
    xWeak,
    yWeak,
    control = dbartsControl(
      n.chains = 2L,
      n.threads = 1L,
      n.samples = 1500L,
      n.burn = 500L,
      updateState = FALSE,
      seed = 71L
    ),
    n.trees = 15L
  )
}
own <- weak()
invisible(own$run(2L, 2L))
other <- weak()
other$setResponse(3 * yWeak + 10, updateScale = TRUE)
invisible(other$run(2L, 2L))
other$setResponse(yWeak, updateScale = FALSE)
invisible(other$run(20L, 2L))
combined <- stored(own)
combined[[2L]] <- stored(other)[[2L]]
expect_false(identical(combined[[1L]]$fit.scale, combined[[2L]]$fit.scale))
pooled <- weak()
pooled$setState(combined)
expect_identical(pooled$getLeafPrior(), own$getLeafPrior())
reference <- weak()
reference$setState(stored(own))
pooledRun <- pooled$run(500L, 1500L)
referenceRun <- reference$run(500L, 1500L)
rowSpread <- function(run, chain) sd(rowMeans(run$train[,, chain]))
expect_true(
  abs(mean(pooledRun$train[,, 2L]) - mean(referenceRun$train[,, 2L])) < 0.05
)
expect_true(
  abs(rowSpread(pooledRun, 2L) / rowSpread(referenceRun, 2L) - 1) < 0.3
)

# a re-creation after a swap without the scale update: with its state, a
# reload is bitwise the live sampler's own restore; without one, a copy runs
# under the saver's prior, anchored where its model records
frozen <- make(leaf.prior = normal(sd = 1))
frozen$setResponse(rescaled, updateScale = FALSE)
invisible(frozen$run(0L, 2L))
frozenState <- stored(frozen)
reloaded <- unserialize(serialize(frozen, NULL))
expect_identical(sweeps(reloaded), sweeps(frozen$copy()))
expect_identical(reloaded$getLeafPrior(), frozen$getLeafPrior())
stateless <- make()
stateless$setResponse(rescaled, updateScale = FALSE)
expect_null(stateless$state)
copied <- stateless$copy()
expect_identical(copied$getLeafPrior(), stateless$getLeafPrior())
expect_identical(units(copied), units(stateless))

# a copy and a reload whose stored state predates a re-anchor: the re-created
# sampler is put at the recorded, re-anchored mapping, and the state goes in
# as stored, its internal fits read against that mapping
anchored <- make()
anchored$storeState()
heldInternal <- internal(anchored, anchored$getFitsWithoutOffset())
heldShift <- anchored$getLeafPrior()$response.shift
anchored$setResponse(rescaled, updateScale = TRUE)
expect_true(anchored$getLeafPrior()$response.shift != heldShift)
reanchoredCopy <- anchored$copy()
expect_identical(reanchoredCopy$getLeafPrior(), anchored$getLeafPrior())
expect_identical(units(reanchoredCopy), units(anchored))
expect_equal(
  internal(reanchoredCopy, reanchoredCopy$getFitsWithoutOffset()),
  heldInternal,
  tolerance = 1e-12
)
reanchoredReload <- unserialize(serialize(anchored, NULL))
expect_identical(reanchoredReload$getLeafPrior(), anchored$getLeafPrior())
expect_equal(
  internal(reanchoredReload, reanchoredReload$getFitsWithoutOffset()),
  heldInternal,
  tolerance = 1e-12
)

# the rollback: a re-anchor is a model change a restore does not undo, so a
# rejected re-anchoring proposal is rolled back by re-anchoring to the old
# response and then restoring, which leaves reader and draws as a twin's that
# never proposed. A restore across the re-anchor alone is legal and clean,
# and puts the stored numbers in under the proposal's mapping.
proposer <- make()
untouched <- make()
saved <- stored(proposer)
proposer$setResponse(rescaled, updateScale = TRUE)
invisible(proposer$run(0L, 2L))
expect_true(proposer$setState(saved))
expect_false(identical(proposer$getLeafPrior(), untouched$getLeafPrior()))
proposer$setResponse(y, updateScale = TRUE)
expect_true(proposer$setState(saved))
expect_true(untouched$setState(saved))
expect_identical(proposer$getLeafPrior(), untouched$getLeafPrior())
# the two re-anchors carry the sigma prior out and back, which need not
# return to its last bit
expect_equal(sweeps(proposer), sweeps(untouched), tolerance = 1e-8)

# a warm start from a donor on another range seeds the donor's trees and
# leaf values as stored, read against the recipient's own mapping
warmDonor <- make(response = rescaled)
warmed <- make()
warmBefore <- warmed$getLeafPrior()
warmed$installTrees(warmDonor)
expect_identical(warmed$getLeafPrior(), warmBefore)
expect_equal(
  internal(warmed, warmed$getFitsWithoutOffset()),
  internal(warmDonor, warmDonor$getFitsWithoutOffset()),
  tolerance = 1e-12
)
