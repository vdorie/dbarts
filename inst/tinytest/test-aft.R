# AFT log-normal survival family on the bartcore engine (src/bartcore/),
# through a two-column (time, status) response. The exact-posterior gate lives
# in benchmarks/R/aft-exact.R.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(21L)
n <- 200L
p <- 3L
x <- matrix(runif(n * p), n, p)
f <- 1.5 * sin(pi * x[, 1L]) + x[, 2L] - 0.5 * x[, 3L]
sigma.true <- 0.5
log.t <- f + sigma.true * rnorm(n)

# a seeded control makes each chain's Mersenne twister deterministic, so the
# reduction below can compare bitwise
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 271L
)

# y is a log time; the sampler logs exp(y) itself, which need not return y
# bitwise, so exact comparisons read the sampler's own data@y
aftSampler <- function(y, status, weights = NULL) {
  dbarts(
    x,
    cbind(exp(y), status),
    weights = weights,
    family = "aft",
    control = control,
    n.trees = 50L
  )
}

# ---- reduction: all-uncensored aft == gaussian on log T, bitwise ----

bc.a <- aftSampler(log.t, rep(1, n)) # every observation an event
expect_identical(bc.a$model@family, "aft")
res.a <- bc.a$run(100L, 200L)

samp.g <- dbarts(
  x,
  dbarts:::dataResponse(bc.a$data),
  control = control,
  n.trees = 50L
)
expect_identical(samp.g$model@family, "gaussian")
res.g <- samp.g$run(100L, 200L)
# the engine's own family: aft imputes a latent log-time per row, all of them
# observed here, where a gaussian engine keeps none
expect_identical(bc.a$getLatents(), dbarts:::dataResponse(bc.a$data))
expect_null(samp.g$getLatents())

expect_identical(res.g$train, res.a$train)
expect_identical(res.g$sigma, res.a$sigma)

# ---- recovery under censoring, and the naive downward bias corrected ----

recover <- function(censor.rate) {
  set.seed(11L)
  # censor by an independent time chosen to hit the target rate in expectation
  cens.time <- f +
    quantile(sigma.true * rnorm(2000L), 1 - censor.rate) +
    sigma.true * rnorm(n)
  status <- as.numeric(log.t <= cens.time)
  obs.log.t <- ifelse(status == 1, log.t, cens.time)

  bc <- aftSampler(obs.log.t, status)
  res <- bc$run(200L, 400L)
  fit.aft <- rowMeans(res$train)

  # ignoring the censoring underestimates the mean log-time
  samp.naive <- dbarts(x, obs.log.t, control = control, n.trees = 50L)
  res.naive <- samp.naive$run(200L, 400L)
  list(
    rate = mean(status == 0),
    cor = cor(fit.aft, f),
    sigma = mean(res$sigma),
    mean.aft = mean(fit.aft),
    mean.naive = mean(rowMeans(res.naive$train)),
    lat = bc$getLatents(),
    status = status,
    obs = dbarts:::dataResponse(bc$data)
  )
}

for (rate in c(0.2, 0.5)) {
  r <- recover(rate)
  # fit still tracks the signal
  expect_true(r$cor > 0.8)
  # sigma stays in a sane band around the truth (loose at test scale)
  expect_true(r$sigma > 0.3 && r$sigma < 0.8)
  # AFT recovers a higher mean log-time than the censoring-ignoring fit,
  # correcting its downward bias (the model extrapolates the censored tail)
  expect_true(r$mean.aft > r$mean.naive)
  # censored latents sit at or above their observed censoring time; events
  # keep their observed log event time exactly
  cens <- r$status == 0
  expect_true(all(r$lat[cens] >= r$obs[cens] - 1e-8))
  expect_equal(r$lat[!cens], r$obs[!cens])
}

# ---- setResponse under censoring keeps status; the sweeps draw the latents ----

set.seed(3L)
cens.time <- f + 0.3 + sigma.true * rnorm(n)
status <- as.numeric(log.t <= cens.time)
obs.log.t <- ifelse(status == 1, log.t, cens.time)
bc.mut <- aftSampler(obs.log.t, status)
invisible(bc.mut$run(100L, 1L))
# shift every log-time up by 1; the fit should move up with it
obs.log.t <- dbarts:::dataResponse(bc.mut$data)
bc.mut$setResponse(obs.log.t + 1)
res.mut <- bc.mut$run(20L, 20L)
expect_equal(dim(res.mut$train), c(n, 20L))
lat.mut <- bc.mut$getLatents()
expect_true(all(lat.mut[status == 0] >= obs.log.t[status == 0] + 1 - 1e-8))
expect_equal(lat.mut[status == 1], obs.log.t[status == 1] + 1)

# ---- refusals: weights and post-creation setData on an AFT sampler ----

expect_error(
  aftSampler(log.t, rep(1, n), weights = runif(n) + 0.5),
  "weight"
)
expect_error(
  bc.a$setData(samp.g$data),
  "aft"
)

# ---- public surface: Surv / two-column ingestion, predict, and the
# ---- survival curves of predict and extract ----

set.seed(8L)
cens <- f + 0.4 + sigma.true * rnorm(n)
status.s <- as.numeric(log.t <= cens)
time.s <- exp(ifelse(status.s == 1, log.t, cens)) # observed time (not logged)

# two-column (time, status) matrix with family = "aft"
fit.2col <- bart(
  x,
  cbind(time.s, status.s),
  family = "aft",
  n.trees = 50L,
  n.burn = 100L,
  n.samples = 200L,
  n.chains = 1L,
  verbose = FALSE,
  seed = 7L,
  keepTrees = TRUE
)
expect_identical(fit.2col[["family"]], "aft")
# aft carries sigma and returns the linear predictor E[log T | x] (no
# probability transform), so it tracks the signal on the log scale
expect_false(is.null(fit.2col[["sigma"]]))
expect_true(cor(fitted(fit.2col), f) > 0.8)

# a Surv-like object (built without importing survival) auto-dispatches to
# aft and gives an identical fit
surv <- structure(
  cbind(time = time.s, status = status.s),
  class = "Surv",
  type = "right"
)
fit.surv <- bart(
  x,
  surv,
  n.trees = 50L,
  n.burn = 100L,
  n.samples = 200L,
  n.chains = 1L,
  verbose = FALSE,
  seed = 7L,
  keepTrees = TRUE
)
expect_identical(fit.surv[["family"]], "aft")
expect_equal(fitted(fit.2col), fitted(fit.surv))

# predict returns log-scale linear-predictor draws; median time is exp of it
x.new <- matrix(runif(5L * p), 5L, p)
pr <- predict(fit.2col, x.new)
expect_equal(ncol(pr), 5L)

# type = "survival" returns DRAWS (draws x times x observations); the
# posterior-mean curve is monotone decreasing in [0, 1]
times <- c(0.5, 1, 2, 4)
sp <- predict(fit.2col, x.new, type = "survival", times = times)
n.draws <- nrow(fit.2col$yhat.train)
expect_equal(dim(sp), c(n.draws, length(times), 5L))
expect_true(all(sp >= 0 & sp <= 1))
sp.mean <- apply(sp, c(2L, 3L), mean)
expect_true(all(apply(sp.mean, 2L, function(curve) all(diff(curve) <= 1e-8))))
# every individual draw's curve is monotone too (each is an exact normal tail)
expect_true(all(sp[, -1L, ] <= sp[, -length(times), ] + 1e-8))

# refusals through the public surface
expect_error(dbarts(x, log.t, family = "aft"), "two-column|Surv")
expect_error(
  bart(x, cbind(c(-1, time.s[-1]), status.s), family = "aft", n.chains = 1L),
  "positive"
)
# the training-fit path (no newdata) spans the training observations
sp.train <- extract(fit.2col, type = "survival", times = times)
expect_equal(dim(sp.train), c(n.draws, length(times), n))

# an explicitly conflicting family with a Surv response errors instead of
# silently becoming aft
expect_error(
  bart(x, surv, family = "gaussian", n.chains = 1L, verbose = FALSE),
  "aft"
)
expect_error(
  dbarts(x, surv, family = "probit"),
  "aft"
)

# a factor status: survival::Surv codes it as multi-state ("mright"), which
# is detected with a hint; a data.frame factor status hints the same way
surv.mright <- structure(
  cbind(time = time.s, status = status.s + 1),
  class = "Surv",
  type = "mright"
)
expect_error(dbarts(x, surv.mright, family = "aft"), "factor")
expect_error(
  dbarts(
    x,
    data.frame(time = time.s, status = factor(status.s)),
    family = "aft"
  ),
  "factor"
)

# the formula interface takes a Surv left-hand side directly (dec-B97): a
# plain response never wrapped in Surv() is refused for lack of one, not for
# the interface itself
surv.df <- data.frame(
  t = time.s,
  s = status.s,
  x1 = x[, 1L],
  x2 = x[, 2L],
  x3 = x[, 3L]
)
expect_error(dbarts(t ~ x1, surv.df, family = "aft"), "survival::Surv")
# a Surv-like response (built without importing survival, above) through the
# formula path with family = "auto" auto-dispatches to aft, exactly as the
# direct-response form does (Decision 2)
fit.auto.formula <- dbarts(y ~ x1, data = list(y = surv, x1 = x[, 1L]))
expect_identical(fit.auto.formula$model@family, "aft")

# as a survreg user would type them, with the real survival package: formula
# vs matrix bitwise-identical (both "auto" and explicit family = "aft"),
# subset via formula bitwise-identical to hand-subsetting
if (requireNamespace("survival", quietly = TRUE)) {
  surv.df$surv <- survival::Surv(time.s, status.s)

  fitFormula <- function(formula, data, family, subset = NULL) {
    args <- list(
      formula,
      data,
      n.trees = 50L,
      n.burn = 100L,
      n.samples = 200L,
      n.chains = 1L,
      verbose = FALSE,
      seed = 7L,
      keepTrees = TRUE
    )
    if (!missing(family)) {
      args$family <- family
    }
    if (!is.null(subset)) {
      args$subset <- subset
    }
    do.call(bart, args)
  }

  # explicit family = "aft"
  fit.formula.aft <- fitFormula(surv ~ x1 + x2 + x3, surv.df, family = "aft")
  expect_identical(fit.formula.aft[["family"]], "aft")
  expect_identical(unname(fit.formula.aft$yhat.train), fit.2col$yhat.train)

  # family = "auto" dispatches identically
  fit.formula.autoFit <- fitFormula(surv ~ x1 + x2 + x3, surv.df)
  expect_identical(fit.formula.autoFit[["family"]], "aft")
  expect_identical(
    unname(fit.formula.autoFit$yhat.train),
    fit.2col$yhat.train
  )

  # 'subset' via the formula honors the same rows a hand-subsetted matrix
  # fit would use, bitwise
  sub <- seq.int(1L, n, by = 2L)
  fit.formula.sub <- fitFormula(
    surv ~ x1 + x2 + x3,
    surv.df,
    family = "aft",
    sub
  )
  fit.matrix.sub <- bart(
    x[sub, , drop = FALSE],
    survival::Surv(time.s[sub], status.s[sub]),
    family = "aft",
    n.trees = 50L,
    n.burn = 100L,
    n.samples = 200L,
    n.chains = 1L,
    verbose = FALSE,
    seed = 7L,
    keepTrees = TRUE
  )
  expect_identical(
    unname(fit.formula.sub$yhat.train),
    fit.matrix.sub$yhat.train
  )

  # the matrix interface's own 'subset' argument (dbarts()'s aft block,
  # which subsets the status vector alongside dbartsData()'s own x/y
  # subsetting) matches the same hand-subsetted fit bitwise
  fit.matrix.subsetArg <- bart(
    x,
    survival::Surv(time.s, status.s),
    family = "aft",
    subset = sub,
    n.trees = 50L,
    n.burn = 100L,
    n.samples = 200L,
    n.chains = 1L,
    verbose = FALSE,
    seed = 7L,
    keepTrees = TRUE
  )
  expect_identical(fit.matrix.subsetArg$yhat.train, fit.matrix.sub$yhat.train)

  # a PRE-BUILT dbartsData object carrying the same Surv attributes
  # (dbartsData(Surv(...) ~ ., data), called directly) is a legitimate
  # explicit family = "aft" request too, not the unsupported-interface
  # case the matrix-interface guards otherwise refuse - identical to the
  # same object's own family = "auto" dispatch
  dataObj <- dbartsData(surv ~ x1 + x2 + x3, surv.df)
  fit.dataObj.auto <- do.call(
    bart,
    c(
      list(dataObj),
      list(
        n.trees = 50L,
        n.burn = 100L,
        n.samples = 200L,
        n.chains = 1L,
        verbose = FALSE,
        seed = 7L,
        keepTrees = TRUE
      )
    )
  )
  expect_identical(fit.dataObj.auto[["family"]], "aft")
  fit.dataObj.explicit <- do.call(
    bart,
    c(
      list(dataObj, family = "aft"),
      list(
        n.trees = 50L,
        n.burn = 100L,
        n.samples = 200L,
        n.chains = 1L,
        verbose = FALSE,
        seed = 7L,
        keepTrees = TRUE
      )
    )
  )
  expect_identical(fit.dataObj.explicit[["family"]], "aft")
  expect_identical(fit.dataObj.explicit$yhat.train, fit.dataObj.auto$yhat.train)
  # the same route with NO Surv attributes still refuses an explicit "aft"
  dataObjPlain <- dbartsData(x1 ~ x2, surv.df)
  expect_error(
    bart(dataObjPlain, family = "aft", verbose = FALSE),
    "matrix interface"
  )

  # a plain formula with family = "aft" and no Surv response
  expect_error(
    dbarts(survival::Surv(t, s) ~ x1, surv.df, family = "gaussian"),
    "aft"
  )
}

# a fit that is neither aft nor hazard has no survival curves
fit.gauss <- bart(
  x,
  log.t,
  n.trees = 25L,
  n.burn = 50L,
  n.samples = 50L,
  n.chains = 1L,
  verbose = FALSE,
  seed = 7L
)
expect_error(
  extract(fit.gauss, type = "survival", times = 1),
  "type must be in"
)

# multi-chain conventions: combineChains collapses the chain margin
fit.chains <- bart(
  x,
  cbind(time.s, status.s),
  family = "aft",
  n.trees = 25L,
  n.burn = 50L,
  n.samples = 50L,
  n.chains = 2L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 7L
)
sp.comb <- extract(fit.chains, type = "survival", times = times)
expect_equal(dim(sp.comb), c(100L, length(times), n))
sp.unc <- extract(
  fit.chains,
  type = "survival",
  times = times,
  combineChains = FALSE
)
expect_equal(dim(sp.unc), c(2L, 50L, length(times), n))
# the combined result is the uncombined one with chains stacked sample-major
expect_equal(sp.comb[1:50, , ], sp.unc[1L, , , ])
expect_equal(sp.comb[51:100, , ], sp.unc[2L, , , ])

# ground truth: a fit packaged uncombined (same seed, so identical draws)
# carries yhat.train and sigma with explicit chain margins; the probability
# at any (chain, sample, time, obs) is the exact normal upper tail, which
# pins the sigma-to-draw alignment
fit.chains2 <- bart(
  x,
  cbind(time.s, status.s),
  family = "aft",
  n.trees = 25L,
  n.burn = 50L,
  n.samples = 50L,
  n.chains = 2L,
  n.threads = 1L,
  combineChains = FALSE,
  verbose = FALSE,
  seed = 7L
)
sp.unc2 <- extract(
  fit.chains2,
  type = "survival",
  times = times,
  combineChains = FALSE
)
expect_equal(sp.unc, sp.unc2)
expect_equal(
  sp.unc2[2L, 17L, 3L, 5L],
  pnorm(
    (log(times[3L]) - fit.chains2$yhat.train[2L, 17L, 5L]) /
      fit.chains2$sigma[2L, 17L],
    lower.tail = FALSE
  )
)

# ---- the censoring status is settable between draws ----

set.seed(5L)
cens.set <- f + 0.25 + sigma.true * rnorm(n)
status.set <- as.numeric(log.t <= cens.set)
obs.set <- ifelse(status.set == 1, log.t, cens.set)
all.events <- rep(1, n)
expect_true(sum(status.set == 0) > 10L)

# creation parity, bitwise: nothing advances a generator when the target
# status leaves no censored row, so a sampler created all-events and one
# created censored and then set to all events at the same response draw the
# same chain
r5.control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  seed = 271L
)
r5.aft <- function(status) {
  dbarts(
    x,
    cbind(exp(obs.set), status),
    family = "aft",
    control = r5.control,
    n.trees = 50L
  )
}
s.created <- r5.aft(all.events)
s.set <- r5.aft(status.set)
s.set$setResponse(dbarts:::dataResponse(s.set$data), status = all.events)
# the mirror the re-creation path reads, written only after the engine accepts
expect_equal(dbarts:::dataStatus(s.set$data), all.events)
run.created <- s.created$run(50L, 50L)
run.set <- s.set$run(50L, 50L)
expect_identical(run.created$train, run.set$train)
expect_identical(run.created$sigma, run.set$sigma)

# y and status in one call: the bounds follow the NEW response
s.joint <- r5.aft(status.set)
status.joint <- as.numeric(seq_len(n) %% 3L != 0L)
s.joint$setResponse(
  dbarts:::dataResponse(s.joint$data) + 0.75,
  status = status.joint
)
lat.joint <- s.joint$getLatents()
y.joint <- dbarts:::dataResponse(s.joint$data)
expect_equal(lat.joint[status.joint == 1], y.joint[status.joint == 1])
expect_true(all(lat.joint[status.joint == 0] >= y.joint[status.joint == 0]))

# ---- refusals: the status is validated before anything installs ----

s.gauss <- dbarts(x, log.t, control = r5.control, n.trees = 50L)
expect_error(s.gauss$setResponse(log.t, status = all.events), "non-aft")
expect_error(
  s.set$setResponse(
    dbarts:::dataResponse(s.set$data),
    status = all.events[-1L]
  ),
  "length"
)
bad.value <- status.set
bad.value[3L] <- 2
expect_error(
  s.set$setResponse(dbarts:::dataResponse(s.set$data), status = bad.value),
  "0 .*1"
)
bad.na <- status.set
bad.na[3L] <- NA_real_
expect_error(
  s.set$setResponse(dbarts:::dataResponse(s.set$data), status = bad.na),
  "cannot be NA"
)
# a refusal installs nothing: the response and the mirror are the ones in force
expect_equal(dbarts:::dataStatus(s.set$data), all.events)
expect_equal(s.set$getLatents(), dbarts:::dataResponse(s.set$data))
# the R5 method coerces, so an integer status reaches the engine as doubles;
# the bridge still refuses a non-real vector from a raw caller, which it would
# otherwise read as doubles
expect_silent(s.set$setResponse(
  dbarts:::dataResponse(s.set$data),
  status = rep(1L, n)
))
expect_error(
  .Call(
    dbarts:::C_dbarts_bartcore_setResponse,
    s.set$getPointer(),
    dbarts:::dataResponse(s.set$data),
    FALSE,
    rep(1L, n)
  ),
  "numeric"
)

# ---- the state handshake: a status change after the state was stored ----

set.seed(13L)
cens.hs <- f + 0.1 + sigma.true * rnorm(n)
status.hs <- as.numeric(log.t <= cens.hs)
obs.hs <- ifelse(status.hs == 1, log.t, cens.hs)
status.hs2 <- as.numeric(log.t <= cens.hs + 0.5)
freed <- status.hs == 0 & status.hs2 == 1
newly <- status.hs == 1 & status.hs2 == 0
expect_true(any(freed))
status.hs2[which(status.hs == 1)[1L:5L]] <- 0
newly <- status.hs == 1 & status.hs2 == 0
expect_true(any(newly))

hs.control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  seed = 909L
)
s.hs <- dbarts(
  x,
  cbind(exp(obs.hs), status.hs),
  family = "aft",
  control = hs.control,
  n.trees = 25L
)
invisible(s.hs$run(50L, 10L))
expect_inherits(s.hs$state, "bartcoreState")
# the mutators store nothing without an explicit TRUE, so the saved state is
# the one the OLD censoring structure shaped
s.hs$setResponse(dbarts:::dataResponse(s.hs$data), status = status.hs2)
s.reloaded <- reloadOf(s.hs)
# getPointer re-creates the engine from the CURRENT status and installs the
# stored state into it
lat.hs <- s.reloaded$getLatents()
y.hs <- dbarts:::dataResponse(s.hs$data)
# a row censored when the state was stored and an event after it keeps its
# observed log event time: the state has no business overwriting data
expect_equal(lat.hs[status.hs2 == 1], y.hs[status.hs2 == 1])
# and a row that is an event in the state and censored here comes back at
# its bound, the install drawing nothing; the next sweep draws it above
expect_equal(lat.hs[newly], y.hs[newly])
expect_true(all(lat.hs[status.hs2 == 0] >= y.hs[status.hs2 == 0]))
expect_silent(invisible(s.reloaded$run(0L, 1L)))
expect_true(all(s.reloaded$getLatents()[newly] > y.hs[newly]))

# a survival formula writes its response with Surv(); cbind() on the left is
# refused under an explicit survival family, naming Surv()
d.cbind <- data.frame(x1 = x[, 1L], time = exp(log.t), status = rep(1, n))
for (family in c("aft", "hazard")) {
  expect_error(
    bart(cbind(time, status) ~ x1, data = d.cbind, family = family),
    pattern = paste0(
      "family = \"",
      family,
      "\" takes a formula response written survival::Surv\\(time, status\\)"
    )
  )
}
rm(d.cbind, family)

# ---- an offset fit's curves carry its offset: the training rows read the
# stored channel, which carries it, and newdata the one given for it
set.seed(41L)
o.aft <- rep(c(-1, 1), n / 2L)
status.aft <- rbinom(n, 1L, 0.7)
fit.aftOff <- bart(
  x,
  cbind(exp(log.t + o.aft), status.aft),
  family = "aft",
  offset = o.aft,
  n.trees = 10L,
  n.burn = 10L,
  n.samples = 20L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
sp.aftOff <- extract(fit.aftOff, type = "survival", times = c(0.5, 1))
expect_equal(
  predict(fit.aftOff, x, type = "survival", times = c(0.5, 1), offset = o.aft),
  sp.aftOff,
  tolerance = 1e-12
)
expect_equal(
  unname(predict(
    fit.aftOff,
    x[1:3, ],
    type = "survival",
    times = c(0.5, 1),
    offset = o.aft[1:3]
  )),
  unname(sp.aftOff[,, 1:3]),
  tolerance = 1e-12
)
expect_error(
  predict(fit.aftOff, x[1:3, ], type = "survival", times = 1),
  "give predict an 'offset' for them",
  fixed = TRUE
)
# a non-numeric offset is refused by name, not coerced: FALSE given where
# combineChains was before offset took its place is not an offset of 0
expect_error(
  predict(fit.aftOff, x[1:3, ], type = "survival", times = 1, offset = FALSE),
  "'offset' must be numeric",
  fixed = TRUE
)
expect_error(
  predict(fit.aftOff, x[1:3, ], offset = TRUE),
  "'offset' must be numeric",
  fixed = TRUE
)
rm(o.aft, status.aft, fit.aftOff, sp.aftOff)

# ---- sample = "test": the test subjects' stored draws, with no trees; no
# ---- newdata is always the training subjects ----
set.seed(44L)
n.test.aft <- 15L
x.test.aft <- matrix(runif(n.test.aft * p), n.test.aft, p)
o.train.aft <- rep(c(-0.5, 0.5), length.out = n)
o.test.aft <- runif(n.test.aft, -0.5, 0.5)
fit.aftT <- bart(
  x,
  cbind(time.s, status.s),
  test = x.test.aft,
  family = "aft",
  offset = o.train.aft,
  offset.test = o.test.aft,
  n.trees = 10L,
  n.burn = 10L,
  n.samples = 20L,
  n.chains = 2L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
fit.aftT.bare <- fit.aftT
fit.aftT.bare$fit <- NULL
times.aft <- c(0.5, 1, 2)
sp.aftT <- extract(
  fit.aftT,
  type = "survival",
  times = times.aft,
  sample = "test"
)
expect_equal(dim(sp.aftT), c(40L, 3L, n.test.aft))
# the call at newdata = the test rows, where the offset is the one given
expect_equal(
  sp.aftT,
  predict(
    fit.aftT,
    x.test.aft,
    type = "survival",
    times = times.aft,
    offset = o.test.aft
  ),
  tolerance = 1e-12
)
# with no trees at all, the chains split too
expect_identical(
  extract(fit.aftT.bare, type = "survival", times = times.aft, sample = "test"),
  sp.aftT
)
expect_equal(
  dim(extract(
    fit.aftT.bare,
    type = "survival",
    times = times.aft,
    sample = "test",
    combineChains = FALSE
  )),
  c(2L, 20L, 3L, n.test.aft)
)
# a test set leaves the call with no newdata at the training subjects (at
# newdata the one given stands in for the fit's, a vector of the training rows)
sp.aftT.train <- extract(fit.aftT, type = "survival", times = times.aft)
expect_equal(dim(sp.aftT.train), c(40L, 3L, n))
expect_equal(
  sp.aftT.train,
  predict(
    fit.aftT,
    x,
    type = "survival",
    times = times.aft,
    offset = o.train.aft
  ),
  tolerance = 1e-12
)
expect_identical(
  extract(
    fit.aftT.bare,
    type = "survival",
    times = times.aft,
    sample = "train"
  ),
  sp.aftT.train
)
# an offset replaces the offset of the subjects asked for, one value or one
# per subject of that set
o.new.test <- runif(n.test.aft, -1, 1)
o.new.train <- runif(n, -1, 1)
for (given in list(o.new.test, 0.7)) {
  expect_equal(
    extract(
      fit.aftT,
      type = "survival",
      times = times.aft,
      offset = given,
      sample = "test"
    ),
    predict(
      fit.aftT,
      x.test.aft,
      type = "survival",
      times = times.aft,
      offset = given
    ),
    tolerance = 1e-12
  )
  expect_equal(
    extract(
      fit.aftT.bare,
      type = "survival",
      times = times.aft,
      offset = given,
      sample = "test"
    ),
    predict(
      fit.aftT,
      x.test.aft,
      type = "survival",
      times = times.aft,
      offset = given
    ),
    tolerance = 1e-12
  )
}
for (given in list(o.new.train, -0.2)) {
  expect_equal(
    predict(fit.aftT, type = "survival", times = times.aft, offset = given),
    predict(fit.aftT, x, type = "survival", times = times.aft, offset = given),
    tolerance = 1e-12
  )
}
# the offset of each set is its own: the test subjects' is not the training
# subjects', and the fit's own given back changes nothing
expect_equal(
  extract(
    fit.aftT,
    type = "survival",
    times = times.aft,
    offset = o.test.aft,
    sample = "test"
  ),
  sp.aftT,
  tolerance = 1e-12
)
expect_equal(
  predict(fit.aftT, type = "survival", times = times.aft, offset = o.train.aft),
  sp.aftT.train,
  tolerance = 1e-12
)
expect_identical(
  tryCatch(
    extract(
      fit.aftT,
      type = "survival",
      times = times.aft,
      offset = 1:3,
      sample = "test"
    ),
    error = conditionMessage
  ),
  "'offset' must be one number or one per test row (15)"
)
expect_identical(
  tryCatch(
    predict(fit.aftT, type = "survival", times = times.aft, offset = 1:3),
    error = conditionMessage
  ),
  "'offset' must be one number or one per training row (200)"
)
# a missing value in an offset given with no newdata is its subject's
# na.action to answer, as it is at newdata and as predict answers the training
# rows' (dec-B482): the default and na.fail refuse in newdata's words, na.pass
# and na.exclude return the subject with NA curves, and na.omit drops it
missingAt <- list(train = c(3L, 150L), test = c(2L, 11L))
offsetsFor <- list(train = o.new.train, test = o.new.test)
for (set in names(missingAt)) {
  given <- offsetsFor[[set]]
  given[missingAt[[set]]] <- NA
  here <- function(object = fit.aftT, ...) {
    extract(
      object,
      type = "survival",
      times = times.aft,
      offset = given,
      sample = set,
      ...
    )
  }
  there <- function(...) {
    predict(
      fit.aftT,
      if (set == "train") x else x.test.aft,
      type = "survival",
      times = times.aft,
      offset = given,
      ...
    )
  }
  messageOf <- function(expr) tryCatch(expr, error = conditionMessage)
  expect_identical(
    messageOf(here()),
    "'offset' has missing values; use na.action = na.pass to return NA for them, or na.omit to drop them"
  )
  expect_identical(messageOf(here()), messageOf(there()), info = set)
  expect_identical(
    messageOf(here(na.action = na.fail)),
    messageOf(there(na.action = na.fail)),
    info = set
  )
  expect_identical(
    messageOf(here(na.action = na.fail)),
    "'offset' has missing values, which na.action = na.fail refuses"
  )
  for (name in c("pass", "omit", "exclude")) {
    action <- get(paste0("na.", name), asNamespace("stats"))
    info <- paste(set, name)
    expect_equal(
      here(na.action = action),
      there(na.action = action),
      tolerance = 1e-12,
      info = info
    )
    # with no trees, and with the chains split
    expect_equal(
      here(fit.aftT.bare, na.action = action),
      there(na.action = action),
      tolerance = 1e-12,
      info = info
    )
    expect_equal(
      here(na.action = action, combineChains = FALSE),
      there(na.action = action, combineChains = FALSE),
      tolerance = 1e-12,
      info = info
    )
    kept <- here(na.action = action)
    if (name == "omit") {
      expect_equal(dim(kept)[3L], length(given) - 2L, info = info)
      expect_false(anyNA(kept), info = info)
    } else {
      expect_equal(dim(kept)[3L], length(given), info = info)
      expect_identical(
        unname(which(apply(is.na(kept), 3L, any))),
        missingAt[[set]],
        info = info
      )
    }
  }
  # the subjects kept are the curves of the offsets that are given
  complete <- seq_along(given)[-missingAt[[set]]]
  expect_equal(
    here(na.action = na.omit),
    extract(
      fit.aftT,
      type = "survival",
      times = times.aft,
      offset = replace(given, missingAt[[set]], 0),
      sample = set
    )[,, complete],
    tolerance = 1e-12,
    check.attributes = FALSE
  )
  # every subject set aside: NA curves for all of them, or none
  allMissing <- rep(NA_real_, length(given))
  pass <- extract(
    fit.aftT,
    type = "survival",
    times = times.aft,
    offset = allMissing,
    sample = set,
    na.action = na.pass
  )
  expect_equal(dim(pass)[3L], length(given))
  expect_true(all(is.na(pass)))
  expect_equal(
    dim(extract(
      fit.aftT,
      type = "survival",
      times = times.aft,
      offset = allMissing,
      sample = set,
      na.action = na.omit
    )),
    c(dim(pass)[1L], 3L, 0L)
  )
  # a lone NA has no subject for na.action to answer
  expect_error(
    extract(
      fit.aftT,
      type = "survival",
      times = times.aft,
      offset = NA_real_,
      sample = set,
      na.action = na.pass
    ),
    "'offset' has missing values"
  )
}
# the subjects answered keep their names on the curves, cut under na.omit and
# padded under na.pass and na.exclude, as newdata's do; and a call that gives
# newdata is answered by predict alone, even when newdata has as many rows as
# the training set and the offset has a missing value (answering it again would
# cut subjects twice)
x.named <- x
rownames(x.named) <- paste0("s", seq_len(n))
fit.aftN <- bart(
  x.named,
  cbind(time.s, status.s),
  family = "aft",
  n.trees = 10L,
  n.burn = 10L,
  n.samples = 20L,
  n.chains = 2L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
o.named <- runif(n, -1, 1)
o.named[c(3L, 150L)] <- NA
x.named.na <- x.named
x.named.na[5L, 1L] <- NA
for (action in list(na.pass, na.omit, na.exclude)) {
  here <- predict(
    fit.aftN,
    type = "survival",
    times = times.aft,
    offset = o.named,
    na.action = action
  )
  there <- predict(
    fit.aftN,
    x.named,
    type = "survival",
    times = times.aft,
    offset = o.named,
    na.action = action
  )
  expect_identical(dimnames(here)[[3L]], dimnames(there)[[3L]])
  expect_identical(
    dimnames(here)[[3L]],
    if (identical(action, na.omit)) {
      rownames(x.named)[-c(3L, 150L)]
    } else {
      rownames(x.named)
    }
  )
  expect_equal(
    dim(there)[3L],
    if (identical(action, na.omit)) n - 2L else n
  )
}
# newdata as long as the training set, a predictor and an offset missing
omitted.named <- predict(
  fit.aftN,
  x.named.na,
  type = "survival",
  times = times.aft,
  offset = o.named,
  na.action = na.omit
)
expect_equal(dim(omitted.named)[3L], n - 3L)
expect_identical(
  dimnames(omitted.named)[[3L]],
  rownames(x.named)[-c(3L, 5L, 150L)]
)
rm(fit.aftN, x.named, x.named.na, o.named, omitted.named)

# the test subjects and newdata are two sets of subjects
for (named in c("train", "test")) {
  # sample picks among the fit's own subjects, newdata gives other ones, and
  # naming either value beside newdata is refused, with or without a test set
  for (fit.named in list(fit.aftT, fit.2col)) {
    expect_error(
      predict(
        fit.named,
        x.test.aft,
        type = "survival",
        times = times.aft,
        sample = named
      ),
      "'sample' is not used by predict on a bart fit: the fit's stored train and test channels are extract's 'sample'",
      fixed = TRUE
    )
  }
}
# a fit with no test set, or whose test draws keepFits dropped, has none to read
expect_error(
  extract(fit.2col, type = "survival", times = times.aft, sample = "test"),
  "either no test data exists (use 'predict' instead)",
  fixed = TRUE
)
fit.aftT.dropped <- fit.aftT
fit.aftT.dropped$yhat.test <- NULL
expect_error(
  extract(
    fit.aftT.dropped,
    type = "survival",
    times = times.aft,
    sample = "test"
  ),
  "'keepFits' == FALSE",
  fixed = TRUE
)
expect_error(
  extract(
    fit.aftT,
    type = "survival",
    times = times.aft,
    sample = "validation"
  ),
  "sample must be in 'train', 'test'",
  fixed = TRUE
)
rm(
  fit.aftT,
  fit.aftT.bare,
  fit.aftT.dropped,
  sp.aftT,
  sp.aftT.train,
  x.test.aft,
  o.train.aft,
  o.test.aft,
  o.new.test,
  o.new.train,
  times.aft,
  n.test.aft,
  given
)

# ---- a missing time or status is a missing response, as in survreg: the
# na.action drops the row (the fit equals one on the complete rows) or fails
set.seed(43L)
time.na <- exp(log.t)
status.na <- rbinom(n, 1L, 0.7)
time.na[3L] <- NA
status.na[5L] <- NA
complete.na <- !is.na(time.na) & !is.na(status.na)
naArgs <- list(
  family = "aft",
  n.trees = 5L,
  n.burn = 5L,
  n.samples = 10L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 5L
)
fit.naOmit <- do.call(
  bart,
  c(list(x, cbind(time.na, status.na), na.action = na.omit), naArgs)
)
fit.complete <- do.call(
  bart,
  c(list(x[complete.na, ], cbind(time.na, status.na)[complete.na, ]), naArgs)
)
expect_identical(
  unname(fit.naOmit$yhat.train),
  unname(fit.complete$yhat.train)
)
expect_identical(as.vector(unclass(fit.naOmit$na.action)), c(3L, 5L))
expect_error(
  do.call(
    bart,
    c(list(x, cbind(time.na, status.na), na.action = na.fail), naArgs)
  ),
  "missing values in object",
  fixed = TRUE
)
d.na <- data.frame(x, time = time.na, status = status.na)
fit.naFormula <- do.call(
  bart,
  c(
    list(survival::Surv(time, status) ~ ., data = d.na, na.action = na.omit),
    naArgs
  )
)
expect_identical(
  unname(fit.naFormula$yhat.train),
  unname(fit.complete$yhat.train)
)
rm(
  time.na,
  status.na,
  complete.na,
  naArgs,
  fit.naOmit,
  fit.complete,
  d.na,
  fit.naFormula
)

# ---- the matrix interface reads 'subset' once ----

# The log times, the censoring status, the predictors and the offset are
# those of one reading of 'subset', whatever its expression gives the next
# time it is read. An `id` predictor names the row each kept row is.
set.seed(31L)
onceX <- cbind(x, id = as.double(seq_len(n)))
onceTime <- exp(log.t)
onceStatus <- as.double(rbinom(n, 1L, 0.6))
onceWeights <- runif(n, 0.5, 2)
onceOffset <- rnorm(n, sd = 0.1)
subsetDraws <- list()
drawSubset <- function() {
  rows <- sample(n, 60L)
  subsetDraws[[length(subsetDraws) + 1L]] <<- rows
  rows
}
onceDoors <- list(
  dbarts = function() {
    dbarts(
      onceX,
      cbind(onceTime, onceStatus),
      family = "aft",
      subset = drawSubset(),
      offset = onceOffset,
      control = control,
      n.trees = 50L
    )
  },
  bart = function() {
    bart(
      onceX,
      cbind(onceTime, onceStatus),
      family = "aft",
      subset = drawSubset(),
      offset = onceOffset,
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 5L,
      n.samples = 2L,
      n.burn = 0L,
      verbose = FALSE,
      samplerOnly = TRUE
    )
  },
  # a row dropped for a missing predictor leaves the status of the rows kept
  na.omit = function() {
    withMissing <- onceX
    withMissing[seq(3L, n, by = 7L), 1L] <- NA_real_
    dbarts(
      withMissing,
      cbind(onceTime, onceStatus),
      family = "aft",
      subset = drawSubset(),
      offset = onceOffset,
      na.action = na.omit,
      control = control,
      n.trees = 50L
    )
  }
)
for (door in names(onceDoors)) {
  subsetDraws <- list()
  sampler <- onceDoors[[door]]()
  expect_identical(length(subsetDraws), 1L, info = door)
  rows <- as.integer(dbarts:::dataPredictors(sampler$data)[, "id"])
  expect_identical(
    rows,
    if (door == "na.omit") {
      setdiff(subsetDraws[[1L]], seq(3L, n, by = 7L))
    } else {
      subsetDraws[[1L]]
    },
    info = door
  )
  expect_identical(
    dbarts:::dataStatus(sampler$data),
    onceStatus[rows],
    info = door
  )
  expect_identical(
    dbarts:::dataResponse(sampler$data),
    log(onceTime)[rows],
    info = door
  )
  expect_identical(
    dbarts:::dataOffset(sampler$data),
    onceOffset[rows],
    info = door
  )
}
# a gaussian fit and a hazard fit read it once as well
subsetDraws <- list()
plainOnce <- dbarts(
  onceX,
  log(onceTime),
  subset = drawSubset(),
  weights = onceWeights,
  offset = onceOffset,
  control = control,
  n.trees = 50L
)
expect_identical(length(subsetDraws), 1L)
rows <- as.integer(dbarts:::dataPredictors(plainOnce$data)[, "id"])
expect_identical(rows, subsetDraws[[1L]])
expect_identical(dbarts:::dataResponse(plainOnce$data), log(onceTime)[rows])
expect_identical(dbarts:::dataWeights(plainOnce$data), onceWeights[rows])
expect_identical(dbarts:::dataOffset(plainOnce$data), onceOffset[rows])
subsetDraws <- list()
hazardOnce <- dbarts(
  onceX,
  cbind(ceiling(onceTime), onceStatus),
  family = "hazard",
  subset = drawSubset(),
  control = control,
  n.trees = 50L
)
expect_identical(length(subsetDraws), 1L)
expect_true(all(
  dbarts:::dataPredictors(hazardOnce$data)[, "id"] %in% subsetDraws[[1L]]
))
rm(onceX, onceTime, onceStatus, onceWeights, onceOffset, subsetDraws)
rm(drawSubset, onceDoors, door, sampler, rows, plainOnce, hazardOnce)

# ---- a re-derived response range is that of the observed times ----

# setOffset with updateScale = TRUE read the range from the log times in
# force, which hold each chain's own draw at a censored row: two chains left
# the call under two leaf priors, neither the observed times', and the model
# recorded the first chain's. The range is the minimum and maximum of the
# observed log time less the offset, a censored row's censoring time among
# them, whatever the chains have drawn.
set.seed(19L)
rangeStatus <- rbinom(n, 1L, 0.5)
# The bridge copies an offset over the one in force before the engine is
# reached, so only a sampler made without one tells a range read before the
# new offset was installed from one read after.
rangeOffsets <- list(
  "the offset in force" = 0.6 * (x[, 2L] - 0.5),
  "a new offset" = rep(c(-0.4, 0.2), n / 2L),
  "an offset where there was none" = rep(c(-0.4, 0.2), n / 2L)
)
rangeSampler <- function(made = rangeOffsets[[1L]], status = rangeStatus) {
  sampler <- dbarts(
    x,
    cbind(exp(log.t), status),
    offset = made,
    family = "aft",
    control = dbartsControl(
      n.chains = 2L,
      n.threads = 1L,
      updateState = FALSE,
      seed = 19L
    ),
    n.trees = 10L
  )
  invisible(sampler$run(0L, 20L))
  sampler
}
# each chain's transform as the engine holds it, one row per chain
chainTransforms <- function(sampler) {
  .Call(
    dbarts:::C_dbarts_bartcore_getLeafPrior,
    sampler$getPointer(),
    0L
  )[, c("response.shift", "response.scale"), drop = FALSE]
}
expectObservedTransform <- function(sampler, offset, info) {
  bounds <- range(dbarts:::dataResponse(sampler$data) - offset)
  transforms <- chainTransforms(sampler)
  expect_identical(transforms[1L, ], transforms[2L, ], info = info)
  expect_equal(
    unname(transforms[1L, ]),
    c(bounds[1L] + diff(bounds) / 2, diff(bounds)),
    tolerance = 1e-14,
    info = info
  )
  bounds
}
for (case in names(rangeOffsets)) {
  offset <- rangeOffsets[[case]]
  sampler <- if (case == "an offset where there was none") {
    rangeSampler(NULL)
  } else {
    rangeSampler()
  }
  latents <- matrix(sampler$getLatents(), n)
  censored <- rangeStatus == 0L
  # each chain holds its own drawn times, above the observed ones
  expect_true(
    all(latents[censored, ] > dbarts:::dataResponse(sampler$data)[censored]),
    info = case
  )
  expect_false(
    identical(range(latents[, 1L] - offset), range(latents[, 2L] - offset)),
    info = case
  )

  sampler$setOffset(offset, updateScale = TRUE)
  bounds <- expectObservedTransform(sampler, offset, case)
  expect_identical(
    sampler$data@response.range,
    bounds,
    info = case
  )
  prior <- sampler$getLeafPrior()
  expect_equal(
    c(prior$response.shift, prior$response.scale),
    c(bounds[1L] + diff(bounds) / 2, diff(bounds)),
    tolerance = 1e-14,
    info = case
  )
  # the call draws nothing and moves no drawn time
  expect_identical(matrix(sampler$getLatents(), n), latents, info = case)
  duplicate <- sampler$copy()
  expect_identical(
    chainTransforms(duplicate),
    chainTransforms(sampler),
    info = case
  )
  expect_identical(
    duplicate$data@response.range,
    sampler$data@response.range,
    info = case
  )
  expect_true(all(is.finite(sampler$run(0L, 5L)$train)), info = case)
  expect_true(all(is.finite(duplicate$run(0L, 5L)$train)), info = case)
}

# one censored row, the one whose observed time less the offset is the
# largest: its drawn time would be the top of a range read from a draw
offset <- rangeOffsets[[2L]]
lone <- which.max(log(exp(log.t)) - offset)
sampler <- rangeSampler(NULL, replace(rep(1L, n), lone, 0L))
expect_true(all(
  matrix(sampler$getLatents(), n)[lone, ] >
    dbarts:::dataResponse(sampler$data)[lone]
))
sampler$setOffset(offset, updateScale = TRUE)
expectObservedTransform(sampler, offset, "one censored row")

# and through the flat entry, dbarts_sampler_setOffset
source(
  system.file("common", "capiConsumer.R", package = "dbarts"),
  local = TRUE
)
consumer <- compileCapiConsumer("aft", "the C API consumer")
if (is.null(consumer$skip)) {
  sampler <- rangeSampler(NULL)
  offset <- rangeOffsets[[2L]]
  expect_equal(
    consumer$CALL("capi_set_offset", sampler$getPointer(), offset, TRUE),
    0L
  )
  expectObservedTransform(sampler, offset, "the flat entry")
  expect_true(all(is.finite(sampler$run(0L, 5L)$train)))
}
rm(rangeStatus, rangeOffsets, rangeSampler, chainTransforms, consumer)
rm(expectObservedTransform, case, offset, sampler, latents, censored, bounds)
rm(prior, duplicate, lone)
