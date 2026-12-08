# smoke coverage for the plotting generics: plot.bart on a gaussian fit, on a
# binary bart fit. Rendered to a null device;
# each plot is silent (no output, message, or warning) at these small sizes.

set.seed(5)
n <- 120L
x <- matrix(runif(n * 3L), n, 3L)
y.cont <- 2 * x[, 1L] - x[, 2L] + rnorm(n, 0, 0.3)
z.bin <- rbinom(n, 1L, pnorm(1.5 * x[, 1L] - 0.5))
g <- sample(4L, n, replace = TRUE)

# gaussian bart
fit.bart <- bartBT(
  x,
  y.cont,
  ntree = 10L,
  nskip = 20L,
  ndpost = 20L,
  nchain = 1L,
  nthread = 1L,
  verbose = FALSE,
  keeptrees = TRUE
)
pdf(NULL)
expect_silent(plot(fit.bart))
dev.off()

# binary bart
fit.bartBin <- bart(
  x,
  z.bin,
  n.trees = 10L,
  n.burn = 20L,
  n.samples = 20L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
pdf(NULL)
expect_silent(plot(fit.bartBin))
dev.off()

# plot.bart sets par(mfrow) to draw the sigma-trace and interval
# panels side by side; the caller's par is restored afterward - assert
# restoration against a sentinel value distinct from both the plot's own
# layout and the device default
pdf(NULL)
par(mfrow = c(3L, 3L))
plot(fit.bart)
restoredMfrow.bart <- par("mfrow")
dev.off()
expect_equal(restoredMfrow.bart, c(3L, 3L))
rm(restoredMfrow.bart)

# plotTree now dispatches at the fit level (previously reachable only through
# $fit$plotTree). Kept bart and bart fits plot a single tree, the
# sampler dispatches directly, and a fit without kept trees errors.
pt.bartBin <- bart(
  x,
  z.bin,
  n.trees = 10L,
  n.burn = 20L,
  n.samples = 20L,
  n.chains = 2L,
  n.threads = 1L,
  verbose = FALSE,
  keepTrees = TRUE
)
pdf(NULL)
expect_silent(plotTree(fit.bart, treeNum = 1L))
expect_silent(plotTree(fit.bart$fit, treeNum = 2L))
expect_silent(plotTree(pt.bartBin, treeNum = 1L, chainNum = 2L, sampleNum = 5L))
dev.off()

expect_error(
  plotTree(fit.bartBin, treeNum = 1L),
  pattern = "saved trees"
)

# plotTree builds its call to the sampler's own plotTree via do.call(args =
# list(treeNum = , ...)), so a caller writing the extract/fitted vocabulary's
# 'sample'/'chain' - instead of this method's own 'sampleNum'/'chainNum' -
# used to partial-match the wrong formal and silently draw a different tree;
# both are now refused by name before dispatch
expect_error(
  plotTree(pt.bartBin, sample = 5L),
  "'sample' is not used by plotTree; the saved sample is 'sampleNum'",
  fixed = TRUE
)
expect_error(
  plotTree(pt.bartBin, chain = 2L),
  "'chain' is not used by plotTree; the saved chain is 'chainNum'",
  fixed = TRUE
)

# plotTree.dbartsSampler now raises the same two strings directly, rather
# than partial-matching 'sample'/'chain' onto its own 'sampleNum'/'chainNum'
expect_error(
  plotTree(pt.bartBin$fit, sample = 5L),
  "'sample' is not used by plotTree; the saved sample is 'sampleNum'",
  fixed = TRUE
)
expect_error(
  plotTree(pt.bartBin$fit, chain = 2L),
  "'chain' is not used by plotTree; the saved chain is 'chainNum'",
  fixed = TRUE
)
pdf(NULL)
expect_silent(plotTree(
  pt.bartBin$fit,
  treeNum = 1L,
  chainNum = 2L,
  sampleNum = 5L
))
dev.off()

# the reach-in path - calling $plotTree directly on the sampler, rather than
# through plotTree.dbartsSampler above - used to accept 'sample'/'chain' via
# R's own partial matching onto 'sampleNum'/'chainNum'; the same guard now
# runs first inside the method itself, so the S3 path above (which already
# stops before ever calling $plotTree) does not double-refuse
expect_error(
  pt.bartBin$fit$plotTree(1L, sample = 5L),
  "'sample' is not used by plotTree; the saved sample is 'sampleNum'",
  fixed = TRUE
)
expect_error(
  pt.bartBin$fit$plotTree(1L, chain = 2L),
  "'chain' is not used by plotTree; the saved chain is 'chainNum'",
  fixed = TRUE
)

# the print methods summarize a fit to the console, and keep doing so with
# keepCall = FALSE (previously just "NULL()")
# the synopsis is the last block of the printout, one labeled line per fact,
# and each label names the value under it: a fit whose control survived
# reports its own n.trees and n.burn, and a fit's family is its own
expect_equal(
  tail(capture.output(print(fit.bart)), 5L),
  c(
    "family: gaussian",
    "n.chains: 1",
    "n.trees: 10",
    "n.burn: 20",
    "kept draws (per chain): 20"
  )
)
# the kept draws are the fit's own, counted from what it stores: a control
# handed to the kept sampler afterward moves the settings print reads from
# the sampler, not the count
fit.reset <- bart(
  x,
  y.cont,
  n.trees = 10L,
  n.burn = 5L,
  n.samples = 8L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  keepTrees = TRUE
)
reset.control <- fit.reset$fit$control
reset.control@n.samples <- 3L
reset.control@n.burn <- 1L
fit.reset$fit$setControl(reset.control)
expect_identical(fit.reset$fit$control@n.samples, 3L)
expect_equal(
  tail(capture.output(print(fit.reset)), 2L),
  c("n.burn: 1", "kept draws (per chain): 8")
)
rm(fit.reset, reset.control)
# a fit with no kept trees keeps no control, so the two control-borne lines
# drop out - and the family line is still the fit's own, not gaussian
expect_equal(
  tail(capture.output(print(fit.bartBin)), 3L),
  c("family: probit", "n.chains: 1", "kept draws (per chain): 20")
)
fit.noCall <- bart(
  x,
  y.cont,
  n.trees = 10L,
  n.burn = 5L,
  n.samples = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  keepCall = FALSE
)
noCallOutput <- capture.output(print(fit.noCall))
expect_true(!any(grepl("NULL()", noCallOutput, fixed = TRUE)))
expect_true(any(grepl("^family:", noCallOutput)))
rm(fit.noCall, noCallOutput)

# keepTrainingFits = FALSE: plot/fitted/residuals must stop early and name
# the control flag, instead of dying inside apply() on a NULL yhat.train
# (plot) or silently returning NA (fitted/residuals)
fit.noTrainFits <- bart(
  x,
  y.cont,
  n.trees = 10L,
  n.burn = 5L,
  n.samples = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  keepTrainingFits = FALSE
)
expect_error(plot(fit.noTrainFits), pattern = "keepTrainingFits")
expect_error(fitted(fit.noTrainFits), pattern = "keepTrainingFits")
expect_error(residuals(fit.noTrainFits), pattern = "keepTrainingFits")

rm(fit.noTrainFits)

# residuals is always against the training response; a caller-supplied
# 'sample' collided with the fixed sample = "train" residuals.bart
# forward to fitted, raising a raw 'formal argument "sample" matched by
# multiple actual arguments' - refused by name instead
residualsSampleReason <- paste0(
  "'sample' is not used by residuals: residuals are always against the ",
  "training response"
)
expect_error(
  residuals(fit.bart, sample = "train"),
  residualsSampleReason,
  fixed = TRUE
)
rm(residualsSampleReason)

rm(fit.bart, fit.bartBin, pt.bartBin)


# multi-chain fits carry a matrix-shaped 'sigma', so the trace panel draws one
# bridged line per chain rather than a single scatter
fit.chains <- bartBT(
  x,
  y.cont,
  ntree = 10L,
  nskip = 10L,
  ndpost = 20L,
  nchain = 2L,
  nthread = 1L,
  verbose = FALSE
)
pdf(NULL)
expect_silent(plot(fit.chains))
dev.off()

rm(fit.chains)


# a namespace-qualified call stores the `dbarts::bart` call in call[[1L]],
# which as.character() splits into c("::", "dbarts", "bart"); the guards that
# name the missing argument used to compare against that and die with "the
# condition has length > 1" instead
fit.qualified <- dbarts::bartBT(
  x,
  y.cont,
  ntree = 10L,
  nskip = 5L,
  ndpost = 5L,
  nchain = 1L,
  nthread = 1L,
  verbose = FALSE,
  keeptrainfits = FALSE
)
expect_error(plot(fit.qualified), pattern = "keeptrainfits")

fit2.qualified <- dbarts::bart(
  x,
  y.cont,
  n.trees = 10L,
  n.burn = 5L,
  n.samples = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  keepTrainingFits = FALSE
)
expect_error(plot(fit2.qualified), pattern = "keepTrainingFits")

rm(fit.qualified, fit2.qualified)

# plot.bartMultinomial's argument order now matches the six plquants-second
# siblings: (x, plquants, cols, ...), so a positional second argument is a
# plquants pair rather than a color vector
y.multi <- factor(sample(letters[1:3], n, replace = TRUE))
fit.multinomial <- bart(
  x,
  y.multi,
  family = "multinomial",
  n.trees = 10L,
  n.burn = 10L,
  n.samples = 10L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
pdf(NULL)
# a color vector in the second slot is quantile()'s problem now, not a legal
# 'cols': numeric colors would pass under either order and pin nothing
expect_error(
  plot(fit.multinomial, c("blue", "black")),
  "'probs' outside [0,1]",
  fixed = TRUE
)
expect_silent(plot(fit.multinomial, c(0.1, 0.9)))
dev.off()
# a one-chain fit of a single kept draw plots its intervals as one of
# several draws does
fit.multiOne <- bart(
  x,
  y.multi,
  family = "multinomial",
  n.trees = 5L,
  n.burn = 2L,
  n.samples = 1L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
pdf(NULL)
expect_silent(plot(fit.multiOne))
dev.off()
rm(y.multi, fit.multinomial, fit.multiOne)

# an aft fit's panel is labeled as the log of the observed time, its
# censored rows drawn open and its events filled under a two-entry legend;
# read back from the recorded display list
fit.aft <- bart(
  survival::Surv(exp(y.cont), z.bin) ~ x1 + x2,
  data.frame(x1 = x[, 1L], x2 = x[, 2L], y.cont = y.cont, z.bin = z.bin),
  family = "aft",
  n.trees = 10L,
  n.burn = 10L,
  n.samples = 10L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
pdf(NULL)
dev.control("enable")
plot(fit.aft)
recorded <- recordPlot()
dev.off()
displayCalls <- function(recorded, routine) {
  Filter(
    function(entry) identical(entry[[2L]][[1L]]$name, routine),
    recorded[[1L]]
  )
}
titles <- lapply(displayCalls(recorded, "C_title"), function(entry) {
  as.list(entry[[2L]])[4:5]
})
expect_true(
  list(list("log observed time", "posterior interval for E(log T | x)")) %in%
    titles
)
pchs <- lapply(displayCalls(recorded, "C_plotXY"), function(entry) {
  as.list(entry[[2L]])[[4L]]
})
expect_true(list(ifelse(fit.aft$status == 1, 19, 1)) %in% pchs)
legendText <- lapply(displayCalls(recorded, "C_text"), function(entry) {
  as.list(entry[[2L]])[[3L]]
})
expect_true(list(c("event", "censored")) %in% legendText)

# a pch the caller gives wins and the legend of the default symbols goes; a
# fit with no censored row names events alone
recordAft <- function(fit, ...) {
  pdf(NULL)
  dev.control("enable")
  plot(fit, ...)
  out <- recordPlot()
  dev.off()
  out
}
givenPch <- recordAft(fit.aft, pch = 3)
expect_true(
  list(3) %in%
    lapply(displayCalls(givenPch, "C_plotXY"), function(entry) {
      as.list(entry[[2L]])[[4L]]
    })
)
expect_identical(length(displayCalls(givenPch, "C_text")), 0L)
fit.events <- bart(
  survival::Surv(exp(y.cont), rep(1L, length(y.cont))) ~ x1 + x2,
  data.frame(x1 = x[, 1L], x2 = x[, 2L], y.cont = y.cont),
  family = "aft",
  n.trees = 10L,
  n.burn = 10L,
  n.samples = 10L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
eventsOnly <- recordAft(fit.events)
expect_true(
  list("event") %in%
    lapply(displayCalls(eventsOnly, "C_text"), function(entry) {
      as.list(entry[[2L]])[[3L]]
    })
)
rm(fit.events, givenPch, eventsOnly, recordAft)
rm(fit.aft, recorded, displayCalls, titles, pchs, legendText)

rm(x, y.cont, z.bin, g, n)
