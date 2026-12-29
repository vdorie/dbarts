# Tests of the count list, sourced by test.R: its generators against the
# averages, zeros and shares its design prints, its scores on forecasts that are
# known, its intervals in closed form, its words on made-up numbers and its
# runner on a made-up store.

for (e in parse(file.path(harnessDir(), "run.R"), keep.source = FALSE)[-1L]) {
  eval(e, globalenv())
}
full <- countSizes[["full"]]
quick <- countSizes[["quick"]]

## ------------------------------------------------------------ generators

# the share of f that a linear model explains
linearShare <- function(x, f) summary(stats::lm(f ~ data.matrix(x)))$r.squared

# Friedman's f has sd .7, the grid's averages are .2, 8 and 100, and of its
# counts 87 to 0 percent are zeros
f <- withSeed(1L, countFriedman(uniformPredictors(400000L, 10L), 8))
near(sd(f), 0.7, 0.003)
for (average in c(0.2, 8, 100)) {
  mean <- exp(f - countIntercepts[["8"]] + countIntercepts[[paste(average)]])
  near(mean(mean) / average, 1, 0.01)
  if (average == 0.2) {
    near(mean(dnbinom(0, size = 0.3, mu = mean)), 0.87, 0.005)
  }
  if (average == 100) {
    near(mean(dnbinom(0, size = 20, mu = mean)), 0, 0.005)
  }
}
# a linear model explains .75 of Friedman's function, and a sum of curves all
# but what is of x1 and x2 together: .925, printed as .93, on a grid of midpoints
x <- withSeed(2L, uniformPredictors(400000L, 10L))
near(linearShare(x, surfacesFriedmanMean(x)), 0.75, 0.005)
u <- (seq_len(1000L) - 0.5) / 1000
both <- 10 * sin(pi * outer(u, u))
joint <- both - outer(rowMeans(both), colMeans(both), "+") + mean(both)
near(1 - mean(joint^2) / 4.881^2, 0.925, 5e-4)

# every setting's shape, rows and predictors
rowsOf <- function(name) {
  d <- countProblems[[name]]$make(3L, 1L, full)
  c(nrow(d$x), nrow(d$xNew), ncol(d$x), d$shape)
}
near(rowsOf("grid-100-0.3"), c(1000, 1000, 10, 0.3))
near(rowsOf("few-0.2-0.3"), c(200, 1000, 10, 0.3))
near(rowsOf("wide"), c(1000, 1000, 100, 2))
holds(rowsOf("poisson")[4L] == Inf && is.na(rowsOf("scatter")[4L]))
holds(is.na(rowsOf("zeros")[4L]))
holds(identical(rowsOf("scatter")[1:3], c(1000, 1000, 2)))
near(200 * 0.2, 40)

# Klein and others: the shape runs from .48 to 18.5; over all their pairs of
# values, 47 percent of the counts of `zeros` are zero
x <- expand.grid(seq(1, 6, by = 0.01), seq(-3, 3, by = 0.01))
shape <- exp(0.1 * exp(0.5 * x[[1L]]) - 0.5 * asinh(x[[2L]]))
near(range(shape), c(0.48, 18.5), 0.05)
mean <- exp(log(x[[1L]]) + 0.3 * x[[2L]] * cos(x[[2L]]))
zero <- plogis(sin(x[[1L]]) - 0.2 * x[[2L]]^2)
near(mean(zero + (1 - zero) * dnbinom(0, size = shape, mu = mean)), 0.47, 0.005)
d <- countProblems$zeros$make(4L, 1L, full)
at <- match(
  paste(round(d$xNew[, 1L], 2L), round(d$xNew[, 2L], 2L)),
  paste(round(x[[1L]], 2L), round(x[[2L]], 2L))
)
near(d$fNew, log((1 - zero) * mean)[at], 1e-8)
p <- (1 - zero[at]) * dnbinom(d$yNew, size = shape[at], mu = mean[at])
near(d$logTrue, log(p + zero[at] * (d$yNew == 0)), 1e-8)

# a set of counts: the exposure multiplies the mean, and with a chance of zero
# the counts still average what f says
d <- withSeed(5L, {
  countSet(cbind(a = 1:200000), rep(1, 200000L), 2, 100000L, rep(0.5, 200000L))
})
near(mean(d$y), exp(1.5), 0.05)
near(var(d$y), exp(1.5) + exp(3) / 2, 0.5)
near(d$logTrue, dnbinom(d$yNew, size = 2, mu = exp(1.5), log = TRUE))
d <- withSeed(6L, {
  countSet(cbind(a = 1:200000), rep(1, 200000L), 2, 10L, zero = rep(0.4, 2e5))
})
near(mean(d$yNew), exp(1), 0.05)

# Yadlowsky and others: the average rate ratio is .97 and the raw one .80, f has
# an sd of 1.2, and the last five predictors are correlated .5
d <- lapply(1:60, function(i) countProblems$rates$make(i, i, full))
f1 <- unlist(lapply(d, `[[`, "fTreated"))
f0 <- unlist(lapply(d, `[[`, "fUntreated"))
z <- unlist(lapply(d, function(s) s$x[, "z"]))
near(sum(exp(f1)) / sum(exp(f0)), 0.97, 0.01)
raw <- vapply(d, function(s) s$x[, "z"] == 1, logical(1000L))
rate <- function(s, w) sum(exp(ifelse(w, s$fTreated, s$fUntreated))[w])
raw1 <- sum(exp(f1)[z == 1]) / sum(z == 1)
raw0 <- sum(exp(f0)[z == 0]) / sum(z == 0)
near(raw1 / raw0, 0.80, 0.015)
near(sd(ifelse(z == 1, f1, f0)), 1.2, 0.05)
x <- do.call(rbind, lapply(d, `[[`, "x"))
near(cor(x[, 6L], x[, 10L]), 0.5, 0.04)
near(cor(x[, 1L], x[, 2L]), 0, 0.02)
near(max(abs(x[, 1:10])), 2)
exposure <- exp(unlist(lapply(d, `[[`, "offset")))
near(c(mean(exposure), max(exposure)), c(0.375, 0.75), 0.005)
holds(all(vapply(d, function(s) length(s$fTreated) == 1000L, NA)))
rm(raw, rate)

# the contest's data sets: each shape a setting of all 77 surfaces, draws 2 to 4
# in the first study and 5 to 7 in the next; the quick size every third surface,
# draw 1, the shapes in turn
sets <- function(which, reps, size) {
  vapply(reps, function(r) contestSet(which, r, size), numeric(3L))
}
first <- lapply(1:3, sets, 1:77, full)
near(vapply(first, function(s) c(range(s[2L, ])), c(0, 0)), c(2, 2, 3, 3, 4, 4))
near(vapply(first, function(s) length(unique(s[1L, ])), 0), rep(77, 3L))
near(sets(2L, c(78, 154), full), c(1, 6, 2, 77, 6, 2))
s <- sets(NULL, 1:25, quick)
near(s[1L, ], seq(1, 73, by = 3))
near(s[2L, ], rep(1, 25L))
near(as.vector(table(s[3L, ])), c(9, 8, 8))
near(sets(NULL, 26:27, quick), sets(NULL, 1:2, quick))

# What needs the files of sources.csv: the averages of the car policies, the
# visits and the contest. Files that are not here yet are not fetched for a test.
downloaded <- function(set, file) {
  file.exists(file.path(suiteDir(), "data", set, file))
}
if (downloaded("motor", "MTPL_data.csv")) {
  d <- motorPolicies()
  near(length(d$rate), 500000)
  near(ncol(d$x), 8)
  near(nlevels(d$x$ct), 26)
  near(sum(d$exposure * d$rate) / 500000, 0.05, 0.005)
  near(mean(exp(-d$exposure * d$rate)), 0.95, 0.005)
  s <- countProblems$motor$make(1L, 1L, full)
  near(c(nrow(s$x), nrow(s$xNew)), c(10000, 1000))
  if (requireNamespace("mgcv", quietly = TRUE)) {
    rows <- withSeed(1L, sample.int(500000L, 50000L))
    sample <- data.frame(f = log(d$rate[rows]), d$x[rows, ])
    fit <- mgcv::bam(
      f ~ s(age) + s(ac) + s(power) + s(dens) + gas + brand + area + ct,
      data = sample,
      discrete = TRUE
    )
    near(summary(fit)$r.sq, 0.64, 0.01)
  }
} else {
  cat("not tested, no file here: motor\n")
}
if (downloaded("englert2024", "sim-study-data.RData")) {
  places <- visitPlaces()
  near(range(places$population), c(661, 81595))
  near(length(places$population) * 300, 38400)
  s <- lapply(1:40, function(i) makeVisits(i, i, full))
  counts <- vapply(s, function(d) mean(c(d$y, d$yNew)), 0)
  # one draw of the predictors gives 45, as the design prints; over draws the
  # average of a set runs from 40 to 60
  near(mean(counts), 50, 2.5)
  near(s[[1L]]$shape, 1)
  near(ncol(s[[1L]]$x), 14)
  share <- vapply(s, function(d) linearShare(d$xNew, d$fNew), 0)
  near(median(share), 0.99, 0.005)
} else {
  cat("not tested, no file here: visits\n")
}
if (downloaded("acic2016-lib", "aciccomp2016")) {
  x <- acicPackage()("input_2016")
  near(dim(x), c(4802, 58))
  share <- vapply(
    seq_len(77L),
    function(i) {
      d <- countContest(i, 2L)
      f <- ifelse(d$z == 1, d$treated, d$untreated)
      near(mean(exp(f)), 8, 1e-8)
      # q is held to 3 either side of its mean
      holds(diff(range(d$treated, d$untreated)) <= 0.7 * 6 + 1e-8)
      linearShare(data.frame(x, d$z), f)
    },
    0
  )
  near(median(share), 0.54, 0.01)
  s <- countProblems$`contest-20`$make(1L, 1L, full)
  near(c(nrow(s$x), nrow(s$xNew), s$shape), c(1000, 1000, 20))
  # effects over the treated training rows
  near(length(s$fTreated), sum(s$x$z))
} else {
  cat("not tested, no file here: contest\n")
}

# the list: 22 settings and 2,231 data sets, so 4,462 fits of a candidate and
# the default, 32 hours at 10 seconds for 500 rows; 100 fits a version at the
# quick size
sets <- usualSets(full)[simulatedSettings()]
near(length(sets), 22)
near(sum(sets), 2231)
units <- sum(sets * vapply(simulatedSettings(), countRowsOf, 0) / 500)
near(2 * units * 10 / 3600, 32, 0.5)
near(sum(usualSets(quick)), 100)
holds(identical(
  names(which(usualSets(quick) > 0)),
  c("grid-8-2", "grid-100-20", "few-0.2-0.3", "contest-quick")
))
holds(
  "motor5k" %in% countSettings("motor") && !"motor" %in% countSettings("motor")
)
# each size and each question has its own seeds
seeds <- c(
  seedOf("few-0.2-0.3", quick, 1L, "data"),
  seedOf("few-0.2-0.3", full, 1L, "data"),
  seedOf("few-0.2-0.3", full, 101L, "data")
)
near(length(unique(seeds)), 3)

## ---------------------------------------------------------------- scores

# the log of a mean of probabilities too small to add
near(
  logMeanExp(cbind(log(c(1, 3)), c(-1000, -1000 + log(3)))),
  log(2) - c(0, 1000)
)
holds(logMeanExp(cbind(c(-Inf, -Inf))) == -Inf)

# Czado's coverage: over the counts of a forecast it averages .95 whatever the
# forecast's steps, where whole-number intervals cover more
for (mean in c(0.2, 3, 80)) {
  y <- 0:5000
  covered <- countedCoverage(
    pnbinom(y - 1, size = 0.5, mu = mean),
    pnbinom(y, size = 0.5, mu = mean)
  )
  near(sum(covered * dnbinom(y, size = 0.5, mu = mean)), 0.95, 1e-6)
}
# by hand: a forecast that is 0 or 1 alike; at 0 the transform is 1 from .5
near(countedCoverage(c(0, 0.5), c(0.5, 1)), c(1 - 0.05, 0.95))
# all of a count's probability above: neither end reaches it
near(countedCoverage(1, 1), 0)

# two draws of the mean, 1 and 3, Poisson and with a shape of 2: the log score
# is the log of the mean of the two probabilities
y <- c(0, 2)
for (shape in c(Inf, 2)) {
  s <- scoreForecast(matrix(log(c(1, 3)), 2L, 2L), shape, y, 1L)
  p <- (dnbinom(y, size = shape, mu = 1) + dnbinom(y, size = shape, mu = 3)) / 2
  near(s$logScore, log(p))
}
# blocks change nothing that is not drawn
eta <- withSeed(1L, matrix(rnorm(700), 100L))
a <- scoreForecast(eta, 2, 0:6, 1L)
b <- scoreForecast(eta, 2, 0:6, 1L, block = 3L)
near(as.matrix(a[1:2]), as.matrix(b[1:2]))
# CRPS of a Poisson forecast, from its sum over the counts
S <- 200000L
s <- scoreForecast(matrix(log(3), S, 1L), Inf, 5, 1L)
near(s$crps, sum((ppois(0:100, 3) - (0:100 >= 5))^2), 0.01)

# a count given a probability of 0 has the log of the smallest number held in
# full, or the lowest the forecast gave another count if that is less
least <- log(.Machine$double.xmin)
near(aboveZero(c(-2, -Inf)), c(-2, least))
near(aboveZero(c(-2, -9000, -Inf)), c(-2, -9000, -9000))
near(aboveZero(c(-Inf, -Inf)), c(least, least))
zeroFit <- function(d, args, seed, length) {
  n <- NROW(d$yNew)
  list(
    f = array(rep(c(0, -800), 4L * c(n - 1L, 1L)), c(1L, 4L, n)),
    shape = array(1, c(1L, 4L, 1L)),
    chains = FALSE
  )
}
s <- scoreCounts(
  list(yNew = c(1, 3), shape = NA),
  zeroFit(list(yNew = 1:2)),
  1L
)
near(s$metrics[["logScore"]], (log(1 / 4) + least) / 2)
near(s$metrics[["zeros"]], 1)
holds(length(notFinite(s$metrics)) == 0L)

# the true distribution as a fit: no error, full coverage, no divergence
d <- countProblems$`grid-8-2`$make(1L, 1L, full)
d$x <- as.data.frame(d$x)
d$xNew <- as.data.frame(d$xNew)
truth <- function(d, shift = 0) {
  list(
    f = array(rep(d$fNew + shift, each = 400L), c(1L, 400L, length(d$fNew))),
    shape = array(2, c(1L, 400L, 1L)),
    chains = FALSE
  )
}
m <- scoreCounts(d, truth(d), 1L)$metrics
near(m[c("rmse", "cover", "width", "bias", "count.rmse")], c(0, 1, 0, 0, 0))
near(m[["divergence"]], 0, 1e-10)
near(m[["invShape.bias"]], 0)
holds(!"invShape.cover" %in% names(m))
near(m[["count.cover"]], 0.95, 0.02)
# a shape that never moves has its chain read, and misses the advice, whatever
# the draws look like
m <- scoreCounts(d, replace(truth(d), "chains", TRUE), 1L)$metrics
near(m[["shape.missed"]], 1)
# Poisson counts: the bias of 1/shape alone, never below 0
p <- replace(d, "shape", Inf)
fit <- truth(p)
fit$shape[] <- withSeed(1L, runif(400L, 5, 10))
m <- scoreCounts(p, fit, 1L)$metrics
near(m[["invShape.bias"]], mean(1 / fit$shape))
holds(!"invShape.cover" %in% names(m))
m <- scoreCounts(d, fit, 1L)$metrics
holds("invShape.cover" %in% names(m))
# off by .2 on the log scale
m <- scoreCounts(d, truth(d, 0.2), 1L)$metrics
near(m[c("rmse", "bias", "cover")], c(0.2, 0.2, 0))
near(m[["count.rmse"]], sqrt(mean((exp(d$fNew) * (exp(0.2) - 1))^2)))
holds(m[["divergence"]] > 0)

# effects by hand: two rows and two draws, of rate 1 and 2 without the treatment
# and twice, or four times, that with it
untreated <- matrix(log(c(1, 1, 2, 2)), 2L)
treated <- untreated + log(c(2, 4))
e <- countEffects(treated, untreated)
near(e$draws$ratio, log(c(2, 4)))
near(e$draws$gap, c(3, 9) / 2)
e$metrics <- scoreCountEffects(e, log(c(3, 6)), log(c(1, 2)))
near(e$metrics[["ratio.error"]], mean(log(c(2, 4))) - log(3))
near(e$metrics[["gap.error"]], 3 - 3)
near(e$metrics[["ratio.cover"]], 1)
near(e$metrics[["ratio.width"]], 0.95 * log(2))
near(e$metrics[["rowRatio.bias"]], mean(log(c(2, 4))) - log(3))
# the ratio is of the sums, not the mean of the rows' ratios
e <- countEffects(matrix(log(c(1, 9)), 1L), matrix(0, 1L, 2L))
near(e$draws$ratio, log(5))
near(scoreCountEffects(e, log(c(1, 9)), c(0, 0))[["ratio.error"]], 0)

# the chains' metrics: independent draws meet the advice, chains apart do not,
# and one that never moves has no value and misses
draws <- withSeed(1L, array(rnorm(4 * 500 * 3), c(4L, 500L, 3L)))
draws[1L, , 2L] <- draws[1L, , 2L] + 5
draws[,, 3L] <- 1
m <- chainMetrics(readChains(draws))
near(m[["missed"]], 2 / 3)
holds(m[["worst.rhat"]] > 1.5 && m[["worst.bulk"]] < 20)
read <- readChains(draws)
near(m[["chain.rhat"]], median(read[1L, 1:2]))
holds(all(isChainMetric(paste0("ratio.", names(m)))))
holds(!any(isChainMetric(c("ratio.error", "rmse", "shape"))))
# a value that is missing there fails no fit
near(length(notFinite(c(rmse = 1, f.chain.rhat = NA, f.missed = 1))), 0)
near(length(notFinite(c(rmse = 1, logScore = -Inf))), 1)

## --------------------------------------------------------- constant rate

# the likelihood's maximum, as MASS finds it, with its standard error
d <- countProblems$visits
d <- withSeed(8L, {
  offset <- log(runif(500L, 0.5, 5))
  list(y = rnbinom(500L, size = 0.7, mu = 3 * exp(offset)), offset = offset)
})
rate <- constantRate(d$y, d$offset)
if (requireNamespace("MASS", quietly = TRUE)) {
  fit <- MASS::glm.nb(d$y ~ 1 + offset(d$offset))
  near(rate$f, coef(fit)[[1L]], 1e-4)
  near(rate$shape, fit$theta, 1e-3)
  near(rate$se, sqrt(vcov(fit)[1L]), 1e-4)
}
# without an exposure the rate is the average, at any shape
near(constantRate(c(0, 0, 1, 11))$f, log(3), 1e-8)
# counts scattered no more than Poisson ones have no finite shape
rate <- constantRate(c(2, 3, 4, 3))
near(c(rate$f, rate$se), c(log(3), 1 / sqrt(12)))
holds(is.infinite(rate$shape))
refused(constantRate(c(0, 0)), "one count above 0")
# as a fit: one f, the usual interval, and rate ratios of 1 without width
d <- countProblems$rates$make(1L, 1L, full)
d$kind <- "counts"
d$x <- as.data.frame(d$x)
d$xNew <- as.data.frame(d$xNew)
fit <- fitRate(d, list(), 1L, 1)
s <- scoreCounts(d, fit, 1L)
near(s$metrics[["ratio.width"]], 0)
near(
  s$metrics[["ratio.error"]],
  -log(sum(exp(d$fTreated)) / sum(exp(d$fUntreated)))
)
rate <- constantRate(d$y, d$offset)
near(s$metrics[["width"]], 2 * qnorm(0.975) * rate$se)
near(s$metrics[["bias"]], rate$f - mean(d$fNew))

# a familiar model's averages by the delta method, against draws of its
# coefficients: one predictor and a treatment, small errors
d <- list(
  xNew = data.frame(x = 0, z = 0),
  scored = rep(TRUE, 3L),
  offsetNew = NULL
)
one <- cbind(1, c(-1, 0, 2))
X <- rbind(c(1, 0, 0), cbind(one, 1), cbind(one, 0))
b <- c(0.5, 0.3, -0.2)
V <- 1e-4 * (diag(3L) + 0.5)
fit <- familiarResult(d, X, b, V, 2)
near(fit$se, sqrt(1.5e-4))
drawn <- withSeed(13L, matrix(rnorm(3e5), ncol = 3L)) %*% chol(V)
f <- (drawn + rep(b, each = 1e5)) %*% t(X)
e <- countEffects(f[, 2:4], f[, 5:7])
for (of in c("ratio", "gap", "rowRatio")) {
  near(fit$effects[[of]]$mean, e[[of]]$mean, 2e-3)
  widths <- lapply(list(fit$effects, e), function(v) v[[of]]$hi - v[[of]]$lo)
  near(widths[[1L]] / widths[[2L]], rep(1, length(widths[[1L]])), 0.02)
}
# a class without counts, a level that is new and a missing value fail neither
d <- withSeed(14L, {
  x <- data.frame(
    a = c(NA, runif(599L)),
    g = factor(rep(c("p", "q", "r"), c(10L, 290L, 300L)))
  )
  y <- rnbinom(600L, size = 1, mu = ifelse(x$g == "p", 0, exp(x$a + 1)))
  y[is.na(y)] <- 1
  new <- data.frame(a = runif(20L), g = factor(c("s", rep("q", 19L))))
  list(
    kind = "counts",
    x = x,
    y = y,
    xNew = new,
    yNew = rnbinom(20L, size = 1, mu = 4),
    fNew = new$a + 1,
    logTrue = rep(-2, 20L),
    shape = 1
  )
})
for (name in c("linear", "additive")) {
  if (requireNamespace(arms[[name]]$package, quietly = TRUE)) {
    fit <- suppressWarnings(get(arms[[name]]$fit)(d, list(), 1L, 1))
    m <- scoreFit(d, fit, 1L)$metrics
    near(length(notFinite(m)), 0)
    holds(m[["rmse"]] < 0.4)
  }
}

## ------------------------------------------------------------- intervals

# 75 comparisons a pair, and the half-widths the design expects: with sds of .15
# and .042, on 100 and on 77 sets, and on the grid's mean
pairs <- countPairs("a")
near(comparisonCount(simulatedSettings(), pairs), 75)
halfWidths <- function(pairs) {
  at <- togetherAt(75 * pairs)
  c(
    qt(at, 99) * c(15, 4.2) / 10,
    qt(at, 76) * c(15, 4.2) / sqrt(77),
    qt(at, 891) * 15 / 30
  )
}
near(halfWidths(1), c(5.3, 1.5, 6.1, 1.7, 1.7), 0.05)
near(halfWidths(5)[c(1L, 2L, 5L)], c(6.0, 1.7, 1.9), 0.05)
near(halfWidths(15)[c(1L, 2L, 5L)], c(6.4, 1.8, 2.1), 0.05)
near(nrow(countPairs(letters[1:5])), 5)
near(nrow(countPairs(letters[1:5], TRUE)), 15)

# a mean's t interval at that level
x <- withSeed(9L, rnorm(100L))
e <- meanOver(x, at = togetherAt(75))
half <- qt(1 - 0.025 / 75, 99) * sd(x) / 10
near(e, c(mean(x), sd(x) / 10, mean(x) - half, mean(x) + half))
near(meanOver(x), meanOver(x, at = 0.975))

# Wilson's interval at that level, in closed form
x <- rep(c(1, 0), c(88L, 12L))
z <- qnorm(togetherAt(75))
middle <- (0.88 + z^2 / 200) / (1 + z^2 / 100)
half <- z * sqrt(0.88 * 0.12 / 100 + z^2 / 40000) / (1 + z^2 / 100)
near(shareOver(x, togetherAt(75))[3:4], middle + c(-1, 1) * half, 1e-8)

# Fieller's: the ends r are where mean(x^2 - r y^2) is q errors from 0
x <- withSeed(10L, rnorm(200L))
y <- withSeed(11L, 0.7 * x + rnorm(200L, 0, 0.7))
e <- rootRatioOver(x, y, at = togetherAt(75))
for (end in e[3:4]) {
  gap <- x^2 - exp(2 * end) * y^2
  near(abs(mean(gap) / (sd(gap) / sqrt(200))), qt(togetherAt(75), 199), 1e-6)
}
# its error, to first order: that of another 4,000 studies' log ratios
made <- withSeed(
  12L,
  replicate(4000L, {
    y <- rnorm(200L)
    x <- 0.7 * y + rnorm(200L, 0, 0.7)
    rootRatioWithError(x, y, 0.975)[1:2]
  })
)
near(mean(made[2L, ]) / sd(made[1L, ]), 1, 0.05)
e <- rootRatioWithError(1:3, 1:3, 0.975)
holds(is.na(e[["error"]]) && is.na(e[["lo"]]))
# one large error rules the reference: the interval has no bound
e <- rootRatioOver(rep(1, 77L), rep(c(10, 0), c(1L, 76L)), at = togetherAt(75))
holds(all(is.infinite(e[3:4])))

## ----------------------------------------------------------------- words

row <- function(
  measure,
  estimate,
  lo,
  hi,
  own = NA,
  other = NA,
  setting = "poisson",
  far = c(NA, NA)
) {
  data.frame(
    arm = "A",
    against = "default",
    measure = measure,
    setting = setting,
    sets = 100,
    estimate = estimate,
    error = NA_real_,
    lo = lo,
    hi = hi,
    own = own,
    other = other,
    farLo = far[1L],
    farHi = far[2L]
  )
}
word <- function(...) wordOf(row(...))
holds(word("error", -0.1, -0.2, -0.01) == "better")
holds(word("error", 0.1, 0.01, 0.2) == "worse")
holds(word("score", 0.1, 0.01, 0.2) == "better")
holds(word("score", -0.1, -0.2, -0.01) == "worse")
holds(word("gridError", 0.1, -0.01, 0.2) == "none")
holds(word("ratioError", 0.1, -Inf, Inf) == "unresolved")
# two that agree in every set have no interval
holds(word("cover", 0, NA, NA, 0.95, 0.95) == "none")
# coverages: the farther from 95 did worse if the interval of the sum of their
# signed distances leaves out zero, as that of the difference does
cover <- function(own, other, half = 0.01) {
  gap <- own - other
  far <- own + other - 1.9
  ends <- c(-half, half)
  word(
    "cover",
    gap,
    gap - 0.01,
    gap + 0.01,
    own,
    other,
    far = far + ends
  )
}
# both below 95, both above, and on either side, whichever of the two it is
for (pair in list(c(0.85, 0.90), c(1, 0.97), c(0.90, 0.98), c(0.99, 0.93))) {
  holds(cover(pair[1L], pair[2L]) == "worse")
  holds(cover(pair[2L], pair[1L]) == "better")
}
# neither where the sum is not told, on either side of 95 or on one
holds(cover(0.93, 0.975) == "apart" && cover(0.975, 0.93) == "apart")
holds(cover(0.92, 0.95, 0.04) == "apart" && cover(0.95, 0.92, 0.04) == "apart")
holds(cover(0.90, 0.95, Inf) == "apart")
holds(word("cover", -0.02, -0.03, -0.01, 0.94, 0.96) == "apart")
# its words: both coverages, the interval, and never "no difference"
apart <- row(
  "cover",
  -0.03,
  -0.05,
  -0.01,
  0.92,
  0.95,
  "wide",
  far = c(-0.07, 0.01)
)
apart$word <- wordOf(apart)
text <- paste(pairText(apart), collapse = " ")
holds(grepl(
  paste(
    "For A's intervals coverage differs, but which is farther from 95 was not",
    "told: in wide"
  ),
  text
))
holds(grepl(
  "covering 92 percent against 95 (difference -3, -5 to -1)",
  text,
  fixed = TRUE
))
holds(!grepl("no difference", text, ignore.case = TRUE))
holds(grepl("not told which is farther from 95$", differenceCells(apart)[3L]))
text <- printed(measureTable(apart, "cover"))
holds(grepl("Coverage of f, points from 95", text))
holds(grepl(" -3.0 +[+]0.0 +-3.0 ", text))
# an interval of the difference that holds zero says nothing more
holds(
  word("cover", -0.01, -0.02, 0.01, 0.9, 0.91, far = c(-0.1, -0.08)) == "none"
)

# what an interval still allows
near(stillWorse(row("error", 0, log(0.9), log(1.07))), 7, 1e-8)
near(stillWorse(row("score", 0, -0.004, 0.01)), 0.004)
near(stillWorse(row("cover", 0, -0.02, 0.01, 0.95, 0.95)), 2)
near(stillWorse(row("cover", 0, -0.02, 0.01, 0.97, 0.97)), 1)

# The paragraph the design writes out, from the numbers in it.
settings <- simulatedSettings()
percentRow <- function(setting, estimate, lo, hi, measure = "error") {
  ends <- log1p(c(estimate, lo, hi) / 100)
  row(measure, ends[1L], ends[2L], ends[3L], setting = setting)
}
found <- list(
  percentRow("grid-100-0.3", -6, -9, -3),
  percentRow("grid-100-2", -8, -11, -5),
  percentRow("grid-100-20", -9, -12, -6),
  percentRow("grid-0.2-0.3", 8, 2, 14),
  percentRow("few-0.2-0.3", 11, 5, 17),
  percentRow("contest-0.3", 1, -5, 7)
)
said <- vapply(found, function(r) r$setting, "")
rest <- setdiff(settings, said)
coverRow <- function(s) {
  row("cover", -0.01, -0.02, 0.01, 0.94, 0.95, s)
}
made <- do.call(
  rbind,
  c(
    list(percentRow("the grid", -4, -6, -2, "gridError")),
    found,
    lapply(rest, percentRow, 1, -4, 6),
    list(row(
      "cover",
      -0.03,
      -0.045,
      -0.015,
      0.91,
      0.94,
      "grid-0.2-0.3",
      far = c(-0.07, -0.03)
    )),
    lapply(setdiff(settings, "grid-0.2-0.3"), coverRow),
    lapply(settings, function(s) {
      row(
        "score",
        0,
        if (s == "few-0.2-0.3") -0.004 else -0.002,
        0.003,
        setting = s
      )
    }),
    lapply(settings[hasEffects(settings)], function(s) {
      percentRow(s, 5, -20, if (s == "contest-0.3") 30 else 25, "ratioError")
    }),
    lapply(settings[hasEffects(settings)], function(s) {
      row("ratioCover", 0, -0.02, 0.01, 0.95, 0.95, s)
    })
  )
)
near(nrow(made), 75)
made$word <- vapply(seq_len(nrow(made)), function(i) wordOf(made[i, ]), "")
near(sum(made$word == "better"), 4)
near(sum(made$word == "worse"), 3)
text <- paste(pairText(made), collapse = " ")
# whatever the line breaks and the columns' widths
flat <- function(x) gsub("[[:space:]]+", " ", x)
says <- function(part) grepl(flat(part), flat(text), fixed = TRUE)
holds(says(paste(
  "Over the grid, A's error of the log expected count, f, was 4 percent lower",
  "than the default's on average (interval 2 to 6)."
)))
holds(says(
  "lower by 6 percent (3 to 9) in grid (100, 0.3); by 8 percent"
))
holds(says("(5 to 11) in grid (100, 2); and by 9 percent (6 to 12) in"))
holds(says("higher by 8 percent (2 to 14) in grid (0.2, 0.3)"))
holds(says("by 11 percent (5 to 17) in few (0.2, 0.3)."))
holds(says(paste(
  "In the other 17 settings no difference in error was detected; A may be up",
  "to 7 percent worse (contest, shape 0.3)."
)))
holds(says(paste(
  "A's intervals did worse in grid (0.2, 0.3), covering 91 percent against 94",
  "(difference -3, -4.5 to -1.5)."
)))
holds(says(paste(
  "No difference in log score was detected in any of the 22 settings; A may be",
  "up to 0.004 a count worse (few (0.2, 0.3))."
)))
holds(says(
  "rate ratio was detected in any of the 4 settings; A may have up to"
))
holds(says("30 percent more (contest, shape 0.3)."))
holds(!grepl("no difference between|no difference in f", text))

# the chains' shares and the time
results <- data.frame(
  problem = "poisson",
  rep = c(1:2, 1:2),
  arm = rep(c("A", "default"), each = 2L),
  status = "ok",
  f.missed = c(0.05, 0.03, 0.03, 0.03),
  cpu = c(14, 14, 10, 10)
)
text <- paste(chainsText(results, "A", "default"), collapse = " ")
holds(says("by 4 percent of the new rows under A and 3 under the default."))
holds(!grepl("longer", text))
results$f.missed <- 0
holds(length(chainsText(results, "A", "default")) == 1L)
# what a version holds fixed by its entry is said, printed as fixed and not
# counted; what it only happens not to move is counted
results$shape.missed <- c(1, 1, 0, 0)
for (part in c("rhat", "bulk", "tail")) {
  # none moved under A
  results[paste0("shape.", c("chain.", "worst."), part)] <- c(NA, NA, 1, 1)
  results[paste0("f.", c("chain.", "worst."), part)] <- 1
}
text <- paste(chainsText(results, "A", "default"), collapse = " ")
holds(says("by 100 percent of the shapes under A and 0 under the default"))
holds(!grepl("fixed", printed(chainsTable(results, "poisson"))))
arms$A <- arm(fixed = "shape", kinds = "counts")
text <- paste(chainsText(results, "A", "default"), collapse = " ")
holds(says("by 0 percent of the shapes under the default."))
holds(says("The shape is held fixed under A."))
text <- printed(chainsTable(results, "poisson"))
holds(says("poisson A shape fixed") && says("poisson default shape"))
arms$A <- NULL
text <- timeText(results, "A", "default")
holds(says("A took 1.4 times as long as the default."))

# the best of three compared with each other, as the design writes it: B is
# lowest, better than A by 3 percent and not told from C
grids <- function(arm, against, own, other, estimate, lo, hi) {
  r <- percentRow("the grid", estimate, lo, hi, "gridError")
  r$arm <- arm
  r$against <- against
  r$own <- own
  r$other <- other
  r$word <- wordOf(r)
  r
}
three <- rbind(
  grids("A", "default", -1.01, -1, -1, -3, 1),
  grids("B", "default", -1.04, -1, -4, -6, -2),
  grids("C", "default", -1.03, -1, -3, -5, -1),
  grids(
    "A",
    "B",
    -1.01,
    -1.04,
    100 * (1 / 0.97 - 1),
    100 * (1 / 0.99 - 1),
    100 / 0.95 - 100
  ),
  grids("A", "C", -1.01, -1.03, 2, 0, 4),
  grids(
    "B",
    "C",
    -1.04,
    -1.03,
    100 / 1.01 - 100,
    100 / 1.03 - 100,
    100 / 0.99 - 100
  )
)
text <- paste(bestText(three, c("A", "B", "C"), TRUE), collapse = " ")
holds(says("3 candidates were tried and compared with each other."))
holds(says("B had the lowest error over the grid."))
holds(says("It did better there than A (by 3 percent, 1 to 5)."))
holds(says(
  "and C no difference was detected (C from 1 percent better to 3 worse"
))
text <- bestText(three[1:3, ], c("A", "B", "C"), FALSE)
holds(says("none is called better than another"))
holds(is.null(bestText(three, "A", TRUE)))

## ------------------------------------------------- failures and a report

# A made-up study: the default, its copy on another seed and one plainly worse,
# whose fits fail on two data sets.
arms$worse <- arm(args = list(n.trees = 1L), kinds = "counts")
arms$again2 <- arms$again
madeStudy <- function(settings, sets, arms) {
  rows <- expand.grid(rep = seq_len(sets), arm = arms, problem = settings)
  rows$problem <- as.character(rows$problem)
  rows$arm <- as.character(rows$arm)
  noise <- function(sd) rnorm(nrow(rows), 0, sd)
  worse <- rows$arm == "worse"
  # what a data set adds to every version's scores
  shared <- rnorm(sets * length(settings))
  shared <- shared[match(
    paste(rows$problem, rows$rep),
    unique(paste(rows$problem, rows$rep))
  )]
  effects <- hasEffects(rows$problem)
  data.frame(
    rows,
    length = 1,
    status = "ok",
    data = paste(rows$problem, rows$rep),
    package = "dbarts",
    build = "x",
    caller = "y",
    rmse = exp(-1 + 0.2 * shared + 0.3 * worse + noise(0.1)),
    cover = pmin(0.95 - 0.1 * worse + noise(0.02), 1),
    width = 1,
    logScore = -2 + 0.1 * shared - 0.05 * worse + noise(0.01),
    divergence = 0.01,
    bias = 0,
    ratio.error = ifelse(effects, 0.1 * shared + noise(0.05), NA),
    ratio.cover = ifelse(effects, rbinom(nrow(rows), 1L, 0.95), NA),
    f.missed = 0.5,
    f.chain.rhat = 1.02,
    f.chain.bulk = 300,
    f.chain.tail = 400,
    f.worst.rhat = 1.2,
    f.worst.bulk = 20,
    f.worst.tail = 30,
    cpu = 10 + 4 * worse
  )
}
study <- withSeed(
  12L,
  madeStudy(c(settings, "contest-quick"), 25L, c("default", "again", "worse"))
)
quickOnes <- names(which(usualSets(quick) > 0))
q <- study[study$problem %in% quickOnes, ]
report <- function(...) printed(countsReport(...))
text <- report(q, NULL, "quick", "made-up")
# four settings with an effect in one, and no mean over the grid: 14 a pair
holds(says("Pairs: 2. Comparisons held together: 28."))
holds(says("may stop an idea, no more"))
holds(says("No fit failed."))
holds(says("worse's error of f was higher by"))
holds(says(
  "No difference in error was detected in any of the 4 settings; again"
))
holds(says("its limit of 3 standard deviations are ours"))
full22 <- study[study$problem %in% settings, ]
text <- report(full22, NULL, "quick", "made-up")
holds(says("Comparisons held together: 150."))
holds(says("Over the grid, worse's error of the log expected count, f, was"))
at <- vapply(
  c(
    "Earlier studies",
    "\nFailures",
    "\nWhat was found",
    "\nThe settings",
    "\nReal outcomes",
    "\nEffects",
    "\nTime",
    "\nChains"
  ),
  function(s) regexpr(s, text, fixed = TRUE)[1L],
  0L
)
holds(all(at > 0L) && !is.unsorted(at))

# a difference that is the same in every set is one, not none: an interval that
# never covers against one that always does
all <- q
of <- all$problem == "contest-quick" & all$arm != "again"
all$ratio.cover[of] <- as.numeric(all$arm[of] == "default")
text <- report(all, NULL, "quick", "made-up")
holds(says(paste(
  "worse's intervals of the average rate ratio did worse in contest,",
  "three shapes, covering 0 percent against 100 (difference -100 in every set)"
)))
holds(says("-95.0  +5.0  -100.0  the same in every set  worse"))
e <- function(d) sameInAll(meanOver(d), d, 0.975)[c("lo", "hi")]
near(e(rep(-0.02, 25L)), c(-0.02, -0.02))
holds(all(is.na(e(rep(0, 25L)))))
# five sets on one side are no less likely than 1 in 40 by chance, six are
holds(all(is.infinite(e(rep(1, 5L)))) && all(e(rep(1, 6L)) == 1))
near(e(c(1, 2, 3)), meanOver(c(1, 2, 3))[c("lo", "hi")])
# so is a coverage of f that is .9 in every set, and one that is .95 is right
all <- q
all$cover[all$arm != "again"] <- 0.95
all$cover[all$arm == "worse"] <- 0.9
d <- compareCounts(all, countPairs("worse"), quickOnes)
holds(all(d$word[d$measure == "cover"] == "worse"))
# the interval of the sum of the distances, set by set
all$cover <- ifelse(all$arm == "worse", 0.91, 0.96) + 0.001 * (all$rep %% 5)
d <- compareCounts(all, countPairs("worse"), quickOnes)
of <- d[d$measure == "cover", ][1L, ]
near(
  c(of$farLo, of$farHi),
  meanOver(2 * (0.001 * (1:25 %% 5)) - 0.03, at = togetherAt(14))[3:4]
)
holds(all(d$word[d$measure == "cover"] == "worse"))
# equally far in every set is neither
all$cover <- ifelse(all$arm == "worse", 0.94, 0.96)
d <- compareCounts(all, countPairs("worse"), quickOnes)
holds(all(d$word[d$measure == "cover"] == "apart"))
# nor is the farther told where both lie under 95, one of them just so: the sum
# varies too much from set to set, though the other's own interval leaves out 95
all$cover <- ifelse(all$arm == "worse", 0.93, 0.949) +
  0.046 * (all$rep %% 2 - 0.52)
d <- compareCounts(all, countPairs("worse"), quickOnes)
holds(all(d$word[d$measure == "cover"] == "apart"))
of <- d[d$measure == "cover", ]
holds(all(of$own < 0.95 & of$other < 0.95 & of$hi < 0))

# fits that warned are counted, by setting and version
holds(says("No fit warned."))
all <- q
all$warnings <- as.integer(all$arm == "worse" & all$problem == "contest-quick")
text <- report(all, NULL, "quick", "made-up")
holds(says("Fits that warned: look at one of each version"))
holds(grepl("contest, three shapes +worse +25 of 25\n", text))

# a failed fit has the constant rate's scores in what is compared, and is left
# out in what stands beside
failed <- q$arm == "again" & q$problem == "few-0.2-0.3" & q$rep <= 2L
f <- q
f$status[failed] <- "it broke"
f[failed, c("rmse", "cover", "logScore", "cpu")] <- NA
refused(report(f, NULL, "quick", "made-up"), "no constant rate for 2 failed")
rates <- q[failed, ]
rates$arm <- "rate"
rates[c("rmse", "cover", "logScore")] <- list(0.9, 0.05, -2.2)
filled <- standInRates(f, rates)
near(filled$rmse[failed], c(0.9, 0.9))
near(sum(is.na(filled$rmse)), 0)
text <- report(f, rates, "quick", "made-up")
holds(says("few (0.2, 0.3)  again  2 of 25  it broke"))
holds(says("Where both finished"))
holds(grepl("few \\(0[.]2, 0[.]3\\) +error +again less default +23", text))

# A failed fit may make a version worse, never better. Here the constant rate is
# far better than either version in the setting where it stands in: whichever
# version failed, no word favors it, and one against it stays.
few <- q$problem == "few-0.2-0.3"
madeWith <- function(arm, rmse, logScore) {
  f <- q
  failed <- few & f$arm == arm & f$rep <= 20L
  f$status[failed] <- "it broke"
  rates <- f[failed, ]
  rates$arm <- "rate"
  rates$status <- "ok"
  rates[c("rmse", "logScore")] <- list(rmse, logScore)
  list(f = f, rates = rates)
}
wordsOf <- function(made, arm) {
  d <- NULL
  text <<- printed(d <- countsReport(made$f, made$rates, "quick", "made-up"))
  d <- d[d$arm == arm & d$setting == "few-0.2-0.3", ]
  d[match(c("error", "score"), d$measure), c("word", "first", "finished")]
}
w <- wordsOf(madeWith("again", 0.01, 5), "again")
holds(all(w$first == "better" & w$finished == "none" & w$word == "withheld"))
holds(says(paste(
  "No word is given on the difference in error in few (0.2, 0.3), where failed",
  "fits would have helped a version."
)))
holds(says(paste(
  "With the constant rate for failed fits, and then where both finished, the",
  "words differ on the error of f in few (0.2, 0.3) (better; no difference",
  "detected); and the log score in few (0.2, 0.3) (better; no difference"
)))
w <- wordsOf(madeWith("default", 0.01, 5), "again")
holds(all(w$first == "worse" & w$word == "withheld"))
w <- wordsOf(madeWith("again", 9, -9), "again")
holds(all(w$word == "worse" & w$finished == "none"))
w <- wordsOf(madeWith("default", 9, -9), "again")
holds(all(w$word == "better" & w$finished == "none"))
holds(says("the words differ on the error of f in few (0.2, 0.3)"))
# nothing failed, nothing is checked
w <- wordsOf(list(f = q, rates = NULL), "again")
holds(all(is.na(w$finished)) && !says("words differ"))
# nor better than nothing: with one pair finished there is no word to agree with
made1 <- madeWith("again", 0.01, 5)
made1$f$status[few & made1$f$arm == "again" & made1$f$rep > 1L] <- "it broke"
made1$rates <- q[few & q$arm == "again", ]
made1$rates[c("arm", "rmse")] <- list("rate", 0.01)
holds(wordsOf(made1, "again")$finished[1L] == "unresolved")
holds(says("few (0.2, 0.3) error again less default 0 under two pairs"))
# the mean over the grid too, which is printed and said
f <- full22
failed <- f$arm == "again" & f$problem == "grid-8-2"
f$status[failed & f$rep <= 20L] <- "it broke"
rates <- f[failed, ]
rates[c("arm", "status", "rmse")] <- list("rate", "ok", 1e-9)
text <- printed(
  d <- countsReport(f, rates, "quick", "made-up", path = NULL)
)
holds(d$word[d$measure == "gridError" & d$arm == "again"] == "withheld")
holds(says("the grid  gridError  again less default  205"))
holds(says(
  "No word is given on the difference in error in the mean over the grid"
))
holds(says("the error over the grid (better; no difference detected)."))

# a count given a probability of 0 is a failure, listed, whose own scores stay
zero <- q
zero$zeros <- 0
one <- few & zero$arm == "worse" & zero$rep == 1L
zero$zeros[one] <- 1
zero$status[one] <- "counts given probability 0: 1"
zero$logScore[one] <- -9
rates <- zero[one, ]
rates[c("arm", "status", "logScore", "rmse")] <- list("rate", "ok", -2, 0.1)
filled <- standInRates(zero, rates)
near(filled$logScore[one], -9)
near(filled$rmse[one], zero$rmse[one])
# the paragraph says in how many data sets each version did so
text <- report(zero, rates, "quick", "made-up")
holds(says(
  "worse gave a count a probability of 0 in 1 of 100 data sets, the default in 0 of 100."
))
holds(!says("again gave a count"))
zero$rmse[one] <- Inf
near(standInRates(zero, rates)$rmse[one], 0.1)
# an average effect's coverage stands with Wilson's interval
shares <- transform(full22, ratio.cover = 1, gap.cover = as.numeric(rep > 1L))
text <- printed(ownTable(shares, "rates", c("ratio.cover", "gap.cover")))
ends <- c(shareOver(rep(1, 25L))[["lo"]], shareOver(rep(0:1, c(1L, 24L)))[3:4])
holds(says(sprintf(
  "1 (0) [%.3g, 1] 0.96 (0.039) [%.3g, %.3g]",
  ends[1L],
  ends[2L],
  ends[3L]
)))

# the versions tried, from the log, the quick runs' too
log <- data.frame(
  size = c(quick, quick, full, "quick", countSizes[["timing"]]),
  question = c("a", "b", "b", "c", "d"),
  arms = c("default again small", "default big", "default big rate", "old", "x")
)
tried <- triedCounts(log)
holds(identical(
  tried,
  list(small = "a (quick)", big = c("b (quick)", "b (full)"))
))
holds(length(triedCounts(log[0L, ])) == 0L)
text <- report(q, NULL, "quick", "made-up", tried = list(worse = "a (quick)"))
holds(says("Tried on this list so far, quick runs included: 1 (worse)."))
holds(says("Studied before this: worse in a (quick)"))

# the coverage of 1/shape is over the fits that have one, which is printed
shapes <- q
shapes$invShape.bias <- 0.1
shapes$invShape.cover <- 1
shapes$invShape.cover[1:3] <- c(NA, 0, 0)
text <- printed(ownTable(shapes, quickOnes, ownColumns$shape))
holds(says(", 24 fits") && says(", 25 fits"))
# the linear model's error of f in motor is said to rest on where fitting stopped
linear <- transform(full22[full22$arm == "again", ], arm = "linear")
text <- report(rbind(full22, linear), NULL, "quick", "made-up")
holds(says("depends on where the fitting stopped"))

# versions that saw other data are not compared
wrong <- q
wrong$data[1L] <- "other"
refused(report(wrong, NULL, "quick", "made-up"), "different data")
# a figure of the full list
path <- tempfile(fileext = ".pdf")
invisible(report(full22, NULL, "quick", "made-up", path = path))
holds(file.size(path) > 0)

## ------------------------------------------------- protocol and runner

would <- c(better = "a", worse = "b", mixed = "c", none = "d")
p <- countProtocol("worse", hours = 40, would = would, page = "docs/x.md")
holds(isCountProtocol(p) && !isCountProtocol(protocols[[1L]]))
holds(setequal(names(p$arms), c("default", "worse")))
near(length(p$arms$worse), 22 + length(realSettings()))
p <- countProtocol(
  "worse",
  hours = 40,
  would = would,
  page = "docs/x.md",
  yardsticks = TRUE,
  cut = c("real", "motor")
)
holds(setequal(
  names(p$arms),
  c("default", "worse", "rate", "linear", "additive")
))
holds("motor5k" %in% p$arms$default && identical(p$candidates, "worse"))
# its jobs are the 22 settings and the real outcomes of every arm, those of over
# 5,000 training rows cut, and nothing of the other sizes
protocols$`made-up` <- p
jobs <- protocolJobs(NULL, "made-up", 2L)
real <- jobs$problem %in% realNames()
near(sum(!real), 5 * 2231)
holds(setequal(jobs$problem[real], realSettings("real")))
holds(max(vapply(unique(jobs$problem[real]), countRowsOf, 0)) == 5000)
near(range(jobs$rep[jobs$problem == "contest-2"]), c(78, 154))
holds(!"motor" %in% jobs$problem && "motor5k" %in% jobs$problem)
# a full report of two candidates compared with each other, and a yardstick:
# the pairs are the protocol's, 75 comparisons each, and the yardstick is in
# none of them
p <- countProtocol(
  c("again2", "worse"),
  hours = 40,
  would = c(would, several = "e"),
  page = "docs/x.md",
  among = TRUE
)
full3 <- rbind(full22, transform(full22[full22$arm == "again", ], arm = "rate"))
full3$arm[full3$arm == "again"] <- "again2"
d <- NULL
text <- printed(
  d <- countsReport(full3, NULL, "full", "made-up", p, earlier = "older")
)
holds(says("Candidates tried: 2 (again2, worse). Pairs: 3."))
holds(says("Comparisons held together: 225."))
holds(says("Protocol: docs/x.md, 40 core-hours expected."))
holds(says("Earlier studies that used the real sets: older"))
holds(says("so their 1/shape is 0: its bias is never below 0 there"))
holds(!says("where the fitting stopped"))
holds(says("2 candidates were tried and compared with each other."))
holds(says(
  "again2 had the lowest error over the grid. It did better there than"
))
near(nrow(d), 225)
holds(!any(c(d$arm, d$against) == "rate") && says("grid (8, 2) rate"))
one <- function(...) countProtocol(..., hours = 1, page = "x")
refused(one("worse", would = would[1:3]), "what follows from each")
refused(one(c("worse", "again"), would = would), "several")
refused(one("rate", would = would), "no candidates for the count list: rate")
refused(one("no-such", would = would), "no candidates for the count list")
refused(one("worse", would = would, cut = "motor"), "cuts the real sets' rows")

# the runner: a question takes the next number, one it knows its own, and the
# list's fixed choices are not given
log <- readLog()[0L, ]
logPath <- function() file.path(made, "log.csv")
made <- tempfile("counts")
dir.create(made)
suite <- Sys.getenv("DBARTS_EVALUATION_DIR")
Sys.setenv(DBARTS_EVALUATION_DIR = made)
resultsPath <- function(size) file.path(made, paste0(size, ".csv.gz"))
log <- log[rep(NA_integer_, 3L), ]
log[] <- ""
log$size <- c(quick, quick, full)
log$question <- c("one", "two", "three")
near(blockOf(log, quick, "two"), 2)
near(blockOf(log, quick, "new"), 3)
near(blockOf(log, full, "new"), 2)
near(blockOf(log[0L, ], full, "new"), 1)
utils::write.csv(log, logPath(), row.names = FALSE)
option <- function(...) {
  given <- c(size = quick, ...)
  function(name, default = "") {
    if (name %in% names(given)) given[[name]] else default
  }
}
refused(runCounts(option(question = "one", block = "2"), quick), "fixes block")
refused(runCounts(option(question = "A b"), quick), "name the question")
text <- printed(runCounts(
  option(
    question = "new",
    arms = "worse",
    dry = "yes",
    problems = "few-0.2-0.3"
  ),
  quick
))
holds(says("51:75") || says("25"))
refused(
  runCounts(option(question = "three", dry = "yes"), full),
  "no protocol|protocol"
)
refused(reportCounts(option(question = "nobody"), quick), "no run of 'nobody'")

# end to end on cheap fits of a real problem: the runner stores them, the log
# has the question, a failed fit is given the constant rate, the report reads
# them, and a study that lacks one is refused
arms$small <- arm(
  args = list(n.trees = 3L, n.samples = 20L, n.burn = 20L, n.chains = 2L),
  kinds = "counts"
)
arms$broken <- arm(args = list(n.trees = -1L), kinds = "counts")
keep <- countProblems
countProblems <- lapply(countProblems, function(p) {
  p$reps[] <- 0L
  p
})
countProblems$`few-0.2-0.3`$reps[quick] <- 2L
countProblems$`few-8-2`$reps[quick] <- 2L
countsRun <- function(...) {
  printed(runCounts(option(question = "small", processes = "1", ...), quick))
}
refused(
  reportCounts(option(question = "one"), quick),
  "nothing is compared before every fit is in"
)
text <- countsRun(arms = "default,small,broken")
holds(says("8 fits, 0 already there") || says("12 fits, 0 already there"))
holds(says("4 failed"))
log <- readLog()
near(sum(log$question == "small"), 1)
near(as.numeric(log$block[log$question == "small"]), 3)
stored <- readResults(quick)
near(sort(unique(stored$rep)), 5:6)
holds(all(table(stored$arm)[c("broken", "rate", "small")] == 4L))
holds(all(stored$status[stored$arm == "rate"] == "ok"))
holds(all(stored$status[stored$arm == "broken"] != "ok"))
text <- countsRun(arms = "default,small,broken")
holds(says("already there"))
near(sum(readLog()$question == "small"), 1)
text <- printed(reportCounts(option(question = "small"), quick))
holds(says("few (0.2, 0.3)  broken  2 of 2"))
holds(says("broken's") && says("Pairs: 2."))
# a fit that gives a count a probability of 0 has failed and keeps its scores
arms$zero <- arms$small
arms$zero$fit <- "zeroFit"
zeroed <- runFit(quick, "few-8-2", "zero", 5L)
holds(grepl("^counts given probability 0: 1$|^ok$", zeroed$status))
near(zeroed$zeros, as.numeric(zeroed$status != "ok"))
countProblems <- keep

# a full study needs its protocol, committed
refused(checkCommitted(list(page = "no-such-page.md")), "commit the protocol")

# the timing size prints seconds and hours, and no score
timed <- data.frame(
  problem = c("motor", "few-8-2"),
  arm = "default",
  rep = 1L,
  status = "ok",
  cpu = c(200, 3.6),
  scoring = c(16, 3.6),
  rmse = 0.123
)
text <- printed(timingOfCounts(timed))
# 100 sets of 216 and of 7.2 seconds
holds(says("10000") && says("6.00") && says("6.2 core-hours"))
holds(!says("0.123"))

source(file.path(harnessDir(), "test-counts-real.R"))
Sys.setenv(DBARTS_EVALUATION_DIR = suite)
