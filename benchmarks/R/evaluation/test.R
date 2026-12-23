#!/usr/bin/env Rscript

# Tests of the evaluation suite: every metric, every Monte Carlo error and
# every rule on made-up draws whose answer is known by hand or in closed form.
#
#   Rscript test.R

harnessDir <- local({
  file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  dir <- dirname(normalizePath(file[1L]))
  function() dir
})
for (e in parse(file.path(harnessDir(), "run.R"), keep.source = FALSE)[-1L]) {
  eval(e, globalenv())
}

checks <- 0L
near <- function(actual, expected, tolerance = 1e-10) {
  actual <- unname(actual)
  ok <- length(actual) == length(expected) &&
    all(abs(actual - expected) <= tolerance)
  if (!isTRUE(ok)) {
    call <- deparse(sys.call())
    stop(paste(call, collapse = " "), "\n  gave ", toString(actual))
  }
  checks <<- checks + 1L
}
holds <- function(condition) {
  if (!isTRUE(condition)) {
    stop("not so: ", paste(deparse(substitute(condition)), collapse = " "))
  }
  checks <<- checks + 1L
}
refused <- function(expr, pattern) {
  message <- tryCatch(
    {
      expr
      ""
    },
    error = conditionMessage
  )
  if (!grepl(pattern, message)) {
    stop("wanted ", pattern, "\n  gave ", message)
  }
  checks <<- checks + 1L
}

## ----------------------------------------------------------- one data set

# 0, 0.001, ..., 1 has its quantiles at their own probabilities
grid <- seq(0, 1, by = 0.001)
s <- summarizeColumns(cbind(grid, 10 * grid - 5))
near(unlist(s[1L, ]), c(0.5, 0.025, 0.975, 0.05, 0.95))
near(unlist(s[2L, ]), c(0, -4.75, 4.75, -4.5, 4.5))

# errors 1, -1, 3; the second interval misses from above, the third from below
s <- data.frame(
  mean = c(1, 2, 6),
  lo = c(-1, 0, 4),
  hi = c(3, 2.5, 8),
  lo90 = c(0.5, 0, 4),
  hi90 = c(3, 2.5, 8)
)
near(scoreRows(s, c(0, 3, 3)), c(sqrt(11 / 3), 1 / 3, 0, 10.5 / 3, 1))
# an interval that ends on the truth covers it
near(covers(c(1, 1), c(1, 0), c(2, 1)), c(1, 1))

# CRPS: a point mass is the absolute error; draws 0 and 1 at y = 0 give
# 1/2 - 1/4; a standard normal has a closed form (Gneiting and Raftery 2007)
near(crpsRows(matrix(3, 4L, 1L), 1), 2)
near(crpsRows(matrix(c(1, 0), 2L, 1L), 0), 0.25)
normal <- matrix(qnorm(ppoints(20001L)), 20001L, 2L)
y <- c(0, 1.3)
closed <- y * (2 * pnorm(y) - 1) + 2 * dnorm(y) - 1 / sqrt(pi)
near(crpsRows(normal, y), closed, 2e-4)

# predictive draws: with no noise the draws of f themselves, in any blocks;
# with noise of sd 2 around a known mean, the normal's width, coverage, CRPS
f <- array(c(0, 1, 0, 1, 2, 4, 2, 4), c(2L, 2L, 2L))
r <- scoreReal(f, matrix(0, 2L, 2L), c(0, 4), 2, 1L, block = 1L)
near(r$metrics[c("rmse", "bias", "crps")], c(sqrt(0.625), -0.25, 0.1875))
y <- 2 * qnorm(ppoints(400L))
r <- scoreReal(array(0, c(2L, 5000L, 400L)), matrix(2, 2L, 5000L), y, 2, 1L)
near(r$metrics[["cover"]], 0.95, 0.005)
near(r$metrics[["width"]], 4 * qnorm(0.975), 0.03)
near(r$metrics[["crps"]], 1 / sqrt(pi), 0.005)
near(r$metrics[["rmse"]], sqrt(mean(y^2)))

# yes/no: by hand, with a tie counting one half in the AUC
r <- scoreYesNo(c(0.5, 0.25, 0.5), c(1, 0, 0))
near(r[["logLoss"]], -(log(0.5) + log(0.75) + log(0.5)) / 3)
near(r[["brier"]], (0.25 + 0.0625 + 0.25) / 3)
near(r[["auc"]], 0.75)
near(scoreYesNo(c(0, 1), c(1, 1))[["logLoss"]], 52 * log(2) / 2)

# an average effect: mean 1, sd 1, so 1 +- 1.96
draws <- as.vector(scale(grid)) + 1
near(scoreAverage(draws, 2.95), c(-1.95, 1, 0, 0, 2 * qnorm(0.975)))
near(scoreAverage(draws, -1), c(2, 0, 0, 0, 2 * qnorm(0.975)))

# effects: two units, tau 1 and 3, every draw one too high
icate <- array(rep(c(2, 4), each = 6L), c(2L, 3L, 2L))
icate <- icate + rep(c(-1, 0, 1, 1, 0, -1), 2L)
r <- scoreEffects(icate, c(1, 3))$metrics
near(r[c("ate.error", "ite.rmse", "ite.bias")], c(1, 1, 1))
near(r[["ate.length"]], 2 * qnorm(0.975) * sqrt(4 / 5))
# groups: {1, 2} averages 3 against 2 and {3} is 5 against 5, over an sd of 2
three <- array(rep(c(2, 4, 5), each = 4L), c(2L, 2L, 3L))
sds <- array(rep(c(1, 3), each = 4L), c(2L, 2L, 2L))
g <- factor(c("a", "a", "b"), levels = c("a", "b", "none"))
r <- scoreGroups(three, c(1, 3, 5), g, sds, c(1, 2), 2)
near(r[["group.rmse"]], sqrt(0.5^2 / 2))
near(r[["group.cover"]], 0.5)
near(r[c("groupSd.rmse", "groupSd.cover")], c(sqrt(0.5), 0.5))

## --------------------------------------------------------------- mixing

# independent draws settle; a chain that sits elsewhere, three chains, and a
# quantity that never moves do not
free <- withSeed(1L, array(rnorm(4000L), c(4L, 1000L, 1L)))
m <- mixingOf(free)
near(m[["rhat"]], dbarts::rhat(t(free[,, 1L])))
near(m[["settled"]], 1)
apart <- free
apart[1L, , ] <- apart[1L, , ] + 1
holds(mixingOf(apart)[["rhat"]] > 1.05)
near(mixingOf(apart)[["settled"]], 0)
near(mixingOf(free[1:3, , , drop = FALSE])[["settled"]], 0)
# an R-hat between 1.01 and 1.1 with draws enough does not settle
middling <- withSeed(1L, array(rnorm(64000L), c(16L, 4000L, 1L)))
middling[1:8, , ] <- middling[1:8, , ] + 0.35
r <- mixingOf(middling)
holds(r[["rhat"]] > 1.012 && r[["rhat"]] < 1.05 && r[["essBulk"]] > 400)
near(r[["settled"]], 0)
near(mixingOf(array(1, c(4L, 1000L, 1L)))[["settled"]], 0)
# the worst of several, and an autoregression's effective draws n (1 - r) / (1 + r)
both <- array(c(free, apart), c(4L, 1000L, 2L))
near(
  mixingOf(both)[1:3],
  c(
    mixingOf(apart)[1L],
    pmin(
      mixingOf(apart)[2:3],
      m[2:3]
    )
  )
)
effective <- withSeed(
  2L,
  replicate(20L, {
    x <- replicate(4L, stats::filter(rnorm(6000L), 0.8, "recursive"))
    mixingOf(array(t(x[-(1:1000), ]), c(4L, 5000L, 1L)))[["essBulk"]]
  })
)
near(mean(effective) / (20000 / 9), 1, 0.08)

## ------------------------------------------------------- over data sets

near(meanOver(c(1, 2, 3, 6))[1:2], c(3, sqrt(14 / 3) / 2))
near(meanOver(c(1, 2, 3, 6))[["hi"]], 3 + qt(0.975, 3) * sqrt(14 / 3) / 2)
holds(is.na(meanOver(c(1, 1, 1))[["error"]]))
near(shareOver(rep(0:1, c(20L, 180L)))[1:2], c(0.9, sqrt(0.09 / 200)))
# Wilson's interval solves |c - p| = z sqrt(p (1 - p) / n) for p; at 1 its
# lower end is n / (n + z^2)
near(shareOver(rep(1, 25L))[3:4], c(25 / (25 + qnorm(0.975)^2), 1))
ends <- shareOver(rep(0:1, c(20L, 180L)))[3:4]
near(abs(0.9 - ends), qnorm(0.975) * sqrt(ends * (1 - ends) / 200))
# the root mean square of n normal errors has error sd / sqrt(2 n)
e <- qnorm(ppoints(2000L))
near(rootMeanSquareOver(e)[["estimate"]], sqrt(mean(e^2)))
near(rootMeanSquareOver(e)[["error"]] * sqrt(4000), 1, 0.06)
# a doubled error is log 2 in every data set, whatever its sign
near(rootRatioOver(-2 * e, e)[-2L], rep(log(2), 3L), 1e-6)
# Fieller's ends are the ratios r at which mean(x - r y) is t errors from 0;
# unpaired normal errors give the log ratio an error of sqrt(1 / n)
other <- withSeed(3L, sample(e))
r <- rootRatioOver(other, e)
near((r[["hi"]] - r[["lo"]]) / 2 / 1.96 * sqrt(2000), 1, 0.06)
short <- withSeed(6L, matrix(rnorm(40L), 20L))
r <- rootRatioOver(short[, 1L], short[, 2L])
for (end in exp(2 * r[c("lo", "hi")])) {
  d <- short[, 1L]^2 - end * short[, 2L]^2
  near(abs(mean(d)) / (sd(d) / sqrt(20)), qt(0.975, 19), 1e-8)
}
holds(rootRatioOver(1:2, c(5, 0.1))[["hi"]] == Inf)
holds(is.na(rootRatioOver(1:3, -(1:3))[["hi"]]))
hits <- withSeed(
  7L,
  replicate(4000L, {
    b <- rnorm(10L)
    r <- rootRatioOver(0.7 * b + sqrt(0.51) * rnorm(10L), b)
    r[["lo"]] <= 0 && 0 <= r[["hi"]]
  })
)
holds(mean(hits) > 0.94)
near(pairedOver(c(2, 3, 5), c(1, 1, 2))[1:2], c(2, 1 / sqrt(3)))
holds(is.na(pairedOver(c(1, 1, 0), c(1, 1, 0))[["lo"]]))
near(splitsOver(c(1, 2, 3), 0.5)[1:2], c(2, sqrt(1 / 3 + 1 / 2)))
# over real sets the interval is t's on the set means, and the resampled one
# stands beside it, shorter at 12 sets
twelve <- e[seq(100, 1900, length.out = 12L)]
r <- setsOver(twelve)
half <- qt(0.975, 11) * sd(twelve) / sqrt(12)
near(r[c("lo", "hi")], mean(twelve) + c(-half, half))
near(
  diff(r[c("loResampled", "hiResampled")]) / (2 * half),
  1.96 / qt(0.975, 11),
  0.08
)
# over a fixed list of settings each weighs the same, whatever its share of the
# data sets, and what lies between them is no error: by hand, settings with
# means 2 and 10, three and one data sets
x <- c(1, 2, 3, 10)
near(meanOver(x, c(1, 1, 1, 2))[1:2], c(6, sqrt((1 / 3 + 1) / 4)))
near(meansOver(x, c(1, 1, 1, 2))$df, 2)
round <- rep(1:77, 3L)
x <- withSeed(8L, 5 * rnorm(77L)[round] + rnorm(231L))
within <- anova(lm(x ~ factor(round)))
r <- meanOver(x, round)
near(r[["error"]], sqrt(within["Residuals", "Mean Sq"] / 231))
near((r[["hi"]] - r[["lo"]]) / 2 / r[["error"]], qt(0.975, 154))
holds(is.na(meanOver(x, seq_along(x))[["error"]]))
# the ratio's interval takes the same variance, and one setting of its own is
# no setting
y <- withSeed(9L, 0.9 * x + rnorm(231L))
near(rootRatioOver(x, y, rep(1, 231L))[-2L], rootRatioOver(x, y)[-2L])
r <- rootRatioOver(x, y, round)
for (end in exp(2 * r[c("lo", "hi")])) {
  near(
    abs(meanOver(x^2 - end * y^2, round)[["estimate"]]) /
      meanOver(x^2 - end * y^2, round)[["error"]],
    qt(0.975, 154),
    1e-7
  )
}
# leaving out the one setting that differs moves the ratio, the others do not
near(leaveOutRange(c(2, 2, 6), c(1, 1, 1), 1:3), log(c(2, sqrt(20))), 1e-12)
near(setsOver(1:5)[["wilcoxon"]], 2 / 2^5)

# the interval of a mean of n normals covers at its level
hits <- withSeed(
  4L,
  replicate(4000L, {
    r <- meanOver(rnorm(5L))
    r[["lo"]] <= 0 && 0 <= r[["hi"]]
  })
)
near(mean(hits), 0.95, 4 * sqrt(0.95 * 0.05 / 4000))

## ---------------------------------------------------------------- rules

e <- c(estimate = 0, error = 0.01, lo = -0.02, hi = 0.02)
holds(resolvedLabel(e, 0.03) == "")
holds(resolvedLabel(e, 0.01) == "not resolved")
holds(grepl("^not resolved", resolvedLabel(pairedOver(1:3, 1:3), 0.01)))
# coverage loses on either side: from .90, an interval of [-.02, +.10] allows
# 1.00, five points above nominal, and .88, seven below; none passes 1
holds(largestLoss(c(lo = -0.02, hi = 0.10), "cover", 0.90) == "+2.0 points")
holds(largestLoss(c(lo = 0, hi = 0.05), "one", 0.97) == "+3.0 points")
holds(largestLoss(c(lo = -1, hi = log(1.1)), "error", NA) == "+10.0%")
holds(largestLoss(c(lo = -1, hi = Inf), "root", NA) == "no bound")
holds(resolvedLabel(c(lo = -1, hi = Inf), NA) == "not resolved: no bound")

log <- readLog()[0L, ]
entry <- data.frame(
  date = "2000-01-01",
  size = "full",
  question = "n-trees",
  arms = "default trees200 trees50 trees100 chains10",
  problems = "all",
  reps = "all",
  block = "1",
  ratio = "",
  coverage = "",
  extend = "",
  real = "yes",
  force = "",
  commit = "a"
)
# the real data come after every simulated fit of the protocol: not one may be
# missing, of a later arm or a long run either
stored <- protocolJobs(log, "n-trees", 1L, real = FALSE)
refused(checkLog(log, entry, NULL), "of which [0-9]+ are missing")
for (a in names(protocols[["n-trees"]]$arms)) {
  short <- stored[-which(stored$arm == a)[1L], ]
  refused(checkLog(log, entry, short), "of which 1 are missing")
}
holds(checkLog(log, entry, stored) == "new")
# by one command for all of its arms and sets
for (part in list(
  c("arms", "default trees200"),
  c("arms", "default trees200 trees50 trees100 chains10 trees500"),
  c("problems", "real.diabetes"),
  c("reps", "1:3")
)) {
  partial <- entry
  partial[[part[1L]]] <- part[2L]
  refused(checkLog(log, partial, stored), "run whole, by one command")
  partial$force <- "no reason lifts this"
  refused(checkLog(log, partial, stored), "run whole, by one command")
}
# and once
log <- rbind(log, entry)
again <- entry
again$commit <- "b"
holds(checkLog(log, again, stored) == "resume")
again$arms <- "trees200 default trees50 trees100 chains10"
refused(checkLog(log, again, stored), "second reading needs force")
again$force <- "the first read the wrong library"
holds(checkLog(log, again, stored) == "new")
refused(checkLog(log, again, stored[-1L, ]), "of which 1 are missing")
entry$question <- "another"
refused(checkLog(log, entry, stored), "protocols.R has none for 'another'")
entry[c("question", "real")] <- c("n-trees", "no")
holds(checkLog(log, entry, stored) == "new")

# a question keeps the precision of its first run through a later run that
# names none, which is the one the report reads
entry[c("question", "ratio", "coverage")] <- c("q2", "0.02", "0.04")
log <- rbind(log, withPrecision(log, entry))
later <- entry
later[c("arms", "ratio", "coverage")] <- c("trees50", "", "")
later <- withPrecision(log, later)
holds(later$ratio == "0.02" && later$coverage == "0.04")
log <- rbind(log, later)
later$ratio <- "0.05"
refused(withPrecision(log, later), "was run with ratio=0.02")
later$force <- "the plan had a slip"
later <- withPrecision(log, later)
holds(later$ratio == "0.05")
# a forced one then holds
log <- rbind(log, later)
later[c("ratio", "force")] <- ""
holds(withPrecision(log, later)$ratio == "0.05")
entry[c("question", "ratio")] <- c("n-trees", "0.02")
refused(withPrecision(log, entry), "was run with no ratio")

# an extension: allowed once, before the real data, by no force, and only to
# more simulated data sets than the problem has
log <- log[0L, ]
run <- entry
more <- run
more$extend <- "friedman:150,acic:300"
holds(checkLog(rbind(log, run), more, NULL) == "new")
log <- rbind(log, run, more)
holds(checkLog(log, more, NULL) == "resume")
again <- more
again$problems <- "friedman"
holds(checkLog(log, again, NULL) == "new")
again[c("extend", "force")] <- c("friedman:200", "still not enough")
refused(checkLog(log, again, NULL), "allowed once")
read <- run
read$real <- "yes"
refused(checkLog(rbind(run, read), more, NULL), "before the real data")
for (bad in c(
  c("friedman:100", "friedman:201", "friedman", "none:5"),
  c("real.diabetes:99", "index100k:20", "friedman100k:20")
)) {
  again <- run
  again$extend <- bad
  refused(checkLog(run, again, NULL), "takes simulated problems")
}
# its sets belong to the block they extend: they are run and waited for as
# such, and another question may not have them as its second block
sets <- setsOf(log, "n-trees")
near(sets[c("friedman", "acic", "friedmanLow")], c(150, 300, 100))
near(setsOf(log, "other")[["friedman"]], 100)
jobs <- protocolJobs(log, "n-trees", 1L, real = FALSE)
one <- function(problem, arm) {
  jobs$rep[jobs$problem == problem & jobs$arm == arm]
}
near(sort(one("friedman", "default")), 1:150)
near(sort(one("friedman", "trees200")), 1:150)
near(sort(one("friedman", "trees500")), 1:100)
near(sort(one("friedman", "default.long")), rep(1:10, each = 5L))
near(sort(one("friedmanLow", "default")), 1:100)
other <- run
other[c("question", "block")] <- c("other", "2")
refused(checkExtension(log, other), "'n-trees' has .* friedman.* later block")
other$block <- "3"
checkExtension(log, other)
other[c("question", "block")] <- c("other", "2")
refused(
  checkExtension(rbind(run, other), more),
  "'other' has .* acic, friedman"
)

# jobs: a new block is new repetitions, but not in the real sets; a long arm
# keeps to its problems and first 10 repetitions
planned <- protocols[["n-trees"]]
two <- pairsOf("quick", c("default", "again"), "friedman")
jobs <- jobsOf("quick", two, NULL, 2L, FALSE)
holds(setequal(jobs$rep, 26:50) && nrow(jobs) == 50L)
refused(
  jobsOf("quick", two, 20:26, 1L, FALSE),
  "has 25 data sets; .* extension"
)
pairs <- pairsOf("full", "default.long", protocol = planned)
long <- jobsOf("full", pairs, NULL, 1L, FALSE)
holds(setequal(long$problem, longProblems) && max(long$rep) == 10L)
# at every length, whatever settles
near(sort(long$length[long$problem == "hahn500" & long$rep == 7L]), 2^(0:4))
near(nrow(long), 200)
# the larger Friedman's and the local ones are for the main pair alone
for (name in c("friedman10k", "friedman100k", "local10k", "local100k")) {
  arms200 <- Filter(function(p) name %in% p, planned$arms)
  holds(setequal(names(arms200), c("default", "trees200")))
}
pairs <- pairsOf("quick", "default", "real.diabetes")
refused(jobsOf("quick", pairs, NULL, 1L, TRUE), "no problem")
pairs <- pairsOf("full", "default", protocol = planned)
reals <- jobsOf("full", pairs, NULL, 2L, TRUE)
holds(nrow(reals) == 561L && length(unique(reals$problem)) == 32L)
holds(!any(startsWith(jobsOf("full", pairs, NULL, 1L, FALSE)$problem, "real")))

# a pair that is no equal time is refused, whether it is named or planned, and
# so is one that the protocol leaves out
refused(pairsOf("quick", "chains10", "hahn500"), "not run chains10 on hahn500")
refused(
  pairsOf("quick", "chains25", "friedman"),
  "not run chains25 on friedman"
)
refused(pairsOf("full", "chains25", "ihdpGrouped"), "chains25 on ihdpGrouped")
swapped <- planned
swapped$arms$chains10 <- "hahn500"
refused(pairsOf("full", "chains10", protocol = swapped), "chains10 on hahn500")
refused(
  pairsOf("full", c("default", "trees500"), "index500", planned),
  "the protocol does not run trees500 on index500"
)
refused(pairsOf("full", "again", protocol = planned), "does not run again")
# the shipped chains, which the two arms have 2.5 times
near(arms$chains10$args$n.chains / eval(formals(dbarts::bart)$n.chains), 2.5)
chainsOf <- function(name, args = list()) {
  d <- problemData(name, "full", 1L)
  args <- c(args, list(n.trees = 5L, n.burn = 5L, n.samples = 5L))
  dim(fitEffects(d, args, 1L, 1)$icate)[1L]
}
for (name in protocols[["n-trees"]]$arms$chains25) {
  near(chainsOf(name, arms$chains25$args) / chainsOf(name), 2.5)
}
for (name in c("chains10", "chains25")) {
  holds(identical(arms[[name]]$against, c("trees200", "default")))
}
# the arms of a count hold it and nothing else
for (n in c(10L, 20L, 50L, 100L, 200L, 500L)) {
  holds(identical(arms[[paste0("trees", n)]]$args, list(n.trees = n)))
}

## ---------------------------------------------------- problems and seeds

one <- problemData("friedman", "full", 1L)
holds(identical(one, problemData("friedman", "full", 1L)))
holds(!identical(one$y, problemData("friedman", "quick", 1L)$y))
# the generator leaves the session's own stream where it was
set.seed(1L)
a <- runif(1L)
set.seed(1L)
invisible(problemData("hahn500", "quick", 1L))
near(runif(1L), a)

# truths carry no noise: they are the published functions of the predictors,
# and the outcomes stand as far from them as the design says
friedman <- function(x) {
  10 *
    sin(pi * x[, 1L] * x[, 2L]) +
    20 * (x[, 3L] - 0.5)^2 +
    10 * x[, 4L] +
    5 * x[, 5L]
}
near(one$fNew, friedman(one$xNew))
near(sd(one$y - friedman(one$x)), 1, 0.1)
d <- problemData("friedmanLow", "full", 1L)
near(sd(d$y - friedman(d$x)), 0.25, 0.025)
trig <- function(x) 5 * sin(3 * x[, 1L]) + 2 * x[, 2L]^2 + 3 * x[, 3L] * x[, 4L]
d <- problemData("trig10k", "full", 1L)
near(d$fNew, trig(d$xNew))
near(sd(d$y - trig(d$x)) / sd(trig(d$x)), 1, 0.03)

# the study's own problems, marked as its own wherever problems are listed: the
# same two functions at their rows, and 1,000 rows of the contest's same data
own <- Filter(function(p) p$study == "n-trees", problems)
listing <- utils::capture.output(listAction())
for (name in names(own)) {
  mark <- paste0(
    "^",
    name,
    " .*full +",
    own[[name]]$reps[["full"]],
    ", n-trees's own"
  )
  holds(any(grepl(mark, listing)))
}
near(sum(grepl("'s own", listing)), 9)
index <- function(x) {
  d <- surfacesHeHahnMean(x, "singleindex")
  as.vector(d)
}
for (rows in c(500L, 1000L)) {
  short <- if (rows == 500L) "500" else "1k"
  d <- problemData(paste0("trig", short), "full", 1L)
  near(d$fNew, trig(d$xNew))
  near(sd(d$y - trig(d$x)) / sd(trig(d$x)), 1, 0.1)
  near(c(dim(d$x), length(d$fNew)), c(rows, 30, 1000))
  d <- problemData(paste0("index", short), "full", 1L)
  near(d$fNew, index(as.matrix(d$xNew)))
  near(nrow(d$x), rows)
}
d <- problemData("friedman10k", "full", 1L)
near(d$fNew, friedman(d$xNew))
near(c(dim(d$x), length(d$fNew)), c(10000, 10, 1000))
near(sd(d$y - friedman(d$x)), 1, 0.03)
# the boxes that hold a row are counted one by one; the noise is half the
# variance
boxes <- localBoxes()
holds(all(boxes$lower >= 0 & boxes$upper <= 1))
side <- boxes$upper - boxes$lower
holds(all(side > 0.04 & side < 0.12) && length(boxes$level) == 200L)
near(sd(boxes$level), 4, 0.6)
d <- problemData("local10k", "full", 2L)
byHand <- apply(d$xNew[, 1:5], 1L, function(x) {
  inside <- vapply(
    1:200,
    function(b) all(x[1:3] >= boxes$lower[b, ] & x[1:3] < boxes$upper[b, ]),
    NA
  )
  2 * (x[[4L]] + x[[5L]]) + sum(boxes$level[inside])
})
near(d$fNew, byHand)
near(c(dim(d$x), length(d$fNew)), c(10000, 10, 1000))
noise <- d$y - localMean(as.matrix(d$x))
near(var(noise) / (localVariance / 2), 1, 0.05)
many <- withSeed(seedOf("local", "variance"), matrix(runif(5e6), ncol = 5L))
near(var(localMean(many)), localVariance, 1e-6)
# the contest's data sets at the full size are numbers 2 to 4 of each setting,
# since the published check has run number 1
for (at in list(c(1L, 1L, 2L), c(78L, 1L, 3L), c(231L, 77L, 4L))) {
  surfaces <- acicSurfaces(at[2L], at[3L])
  near(problemData("acic", "full", at[1L])$y, surfaces$y)
}
near(problemData("acic", "published", 1L)$y, acicSurfaces(1L, 1L)$y)
near(settingsOf("acic1k", c(1L, 77L, 78L, 231L)), c(1, 77, 1, 77))
whole <- problemData("acic", "full", 80L)
d <- problemData("acic1k", "full", 80L)
rows <- match(rownames(d$x), rownames(whole$x))
holds(length(unique(rows)) == 1000L && nrow(whole$x) == 4802L)
for (field in c("y", "z", "tau", "scored")) {
  holds(identical(d[[field]], whole[[field]][rows]))
}
holds(identical(d$estimand, "att") && identical(d$scored, d$z == 1L))

g <- c(2, -1, -4)
for (nonlinear in c(FALSE, TRUE)) {
  for (varying in c(FALSE, TRUE)) {
    d <- makeHahn(20000L, nonlinear, varying)(1L, 1L, "full")
    x <- d$x
    mu <- if (nonlinear) -6 + 6 * abs(x$x3 - 1) else 1 + x$x1 * x$x3
    tau <- if (varying) 1 + 2 * x$x2 * x$x4 else rep(3, 20000L)
    near(d$tau, tau)
    near(d$population, mean(tau), 0.05)
    expected <- mu + g[as.integer(x$x5)] + tau * d$z
    near(sd(d$y - expected) / (sd(expected) / 3), 1, 0.02)
  }
}

d <- problemData("ihdpGrouped", "full", 1L)
near(c(length(d$y), nlevels(d$g), mean(d$tau[d$z == 1])), c(747, 26, 4))

# the contest scores the treated; its outcomes are at hand where published
d <- problemData("acic", "published", 1L)
holds(
  identical(d$scored, d$z == 1L) &&
    is.null(problemData("acic", "full", 1L)$outcomes)
)
near(mean(d$outcomes - d$tau), 0, 0.1)
holds(sd(d$outcomes - d$tau) > 0.5)

# a new row's probability is that of the treatment it drew, and the full
# size's surfaces are not the quick size's
for (size in c("quick", "full")) {
  d <- problemData("acicYesNo30", size, 1L)
  surfaces <- acicSurfaces(31L, if (size == "quick") 101L else 10001L)
  p <- list(surfaces$mu.0, surfaces$mu.1)
  p <- mapSurfaces(p, surfaces$z == 0L, 1, 0.3, "logistic")
  rows <- match(rownames(d$xNew), rownames(acicPackage()("input_2016")))
  near(d$pNew, ifelse(d$zNew == 1L, p[[2L]][rows], p[[1L]][rows]))
}

path <- tempfile()
writeLines(
  c(
    "% a comment",
    "@RELATION r",
    "@ATTRIBUTE 'a b' INTEGER",
    "@ATTRIBUTE k {'it\\'s', '1\\%', plain}",
    "@attribute t string",
    "@DATA",
    "1,'it\\'s','x, y'",
    "?,'1\\%',?",
    "3,plain,z"
  ),
  path
)
d <- readArff(path)
holds(identical(names(d), c("a b", "k", "t")))
holds(identical(d$`a b`, c(1, NA, 3)))
holds(identical(as.character(d$k), c("it's", "1%", "plain")))
holds(identical(as.character(d$t), c("x, y", NA, "z")))

## ------------------------------------------------------------- the fits

# a held-out factor level that training lacks, missing predictors, and both
# outcomes, through each arm that takes real data
made <- withSeed(5L, {
  x <- data.frame(a = rnorm(120L), k = factor(rep(c("u", "v"), 60L)))
  levels(x$k) <- c("u", "v", "w")
  new <- data.frame(a = rnorm(30L), k = factor("w", levels = levels(x$k)))
  x$a[3L] <- NA
  list(x = x, xNew = new, e = rnorm(150L))
})
for (yesno in c(FALSE, TRUE)) {
  y <- c(made$x$a, made$xNew$a) + made$e
  y[3L] <- made$e[3L]
  y <- if (yesno) as.numeric(y > 0) else y
  d <- list(
    kind = "real",
    yesno = yesno,
    x = made$x,
    y = y[1:120],
    xNew = made$xNew,
    yNew = y[121:150]
  )
  for (n in c("default", "again", "trees200")) {
    fit <- get(arms[[n]]$fit)(d, arms[[n]]$args, 1L, 1)
    m <- scoreFit(d, fit, 1L)$metrics
    holds(all(is.finite(m)) && m[[if (yesno) "auc" else "cover"]] > 0.6)
  }
}

# no setting of an arm is dropped with a warning on its way to the fit, and the
# contest's factors reach it as indicators
d <- problemData("acic", "published", 1L)
short <- function(name) {
  args <- arms[[name]]$args
  args[c("n.trees", "n.burn", "n.samples")] <- list(5L, 5L, 10L)
  options(warn = 2L)
  on.exit(options(warn = 0L))
  fitEffects(d, args, 1L, 1)$icate
}
for (name in c("contest", "hahn", "hahnScore", "trees200")) {
  holds(all(is.finite(short(name))))
}
coded <- arms$contest$args
arms$contest$args$factors <- NULL
plain <- short("contest")
arms$contest$args <- coded
holds(!identical(short("contest"), plain))

# the average effect's interval is the one summary() prints
d <- problemData("hahn250", "full", 1L)
fit <- bartCause::bartc(
  d$y,
  d$z,
  d$x,
  verbose = FALSE,
  seed = 1L,
  n.threads = 1L,
  n.trees = 10L
)
printed <- summary(fit, target = "cate")$estimates
own <- fitEffects(d, list(n.trees = 10L), 1L, 1)
r <- scoreEffects(own$icate, d$tau)$metrics
near(r[["ate.error"]] + mean(d$tau), printed$estimate, 1e-8)
near(r[["ate.length"]], printed$ci.upper - printed$ci.lower, 1e-8)

## ---------------------------------------------------------- the runner

# individual effects are scored on the scored units, wherever they stand
scored <- c(FALSE, TRUE, FALSE, TRUE)
tau <- c(9, 1, 7, 3)
d <- list(kind = "effects", yesno = FALSE, y = 1:4, tau = tau, scored = scored)
d$outcomes <- tau + 1
icate <- array(rep(c(1, 3), each = 8L), c(2L, 4L, 2L))
icate <- icate + rep(c(-1, 1), 8L)
m <- scoreFit(d, list(icate = icate), 1L)$metrics
near(m[c("ate.error", "ite.rmse", "ite.rmseOutcomes")], c(0, 0, 1))

# made-up arms on a made-up problem, in a directory of their own
suite <- Sys.getenv("DBARTS_EVALUATION_DIR")
made <- tempfile("evaluation")
dir.create(made)
Sys.setenv(DBARTS_EVALUATION_DIR = made)
resultsPath <- function(size) file.path(made, paste0(size, ".csv.gz"))
problems$made <- problem("known", makeFriedman(40L, 5L, 1), 3L, 3L, 1)
tiny <- list(n.trees = 5L, n.chains = 2L, n.burn = 5L, n.samples = 20L)
arms$tiny <- arm(args = tiny)
arms$tinyToo <- arm(args = tiny)
arms$tinySame <- arm(args = tiny, against = "tiny")
arms$tinyAgain <- arm(args = tiny, stream = 2L)
arms$broken <- arm(args = list(n.trees = -1L))
arms$tinyLong <- arm(args = list(n.trees = 5L, n.chains = 2L), long = TRUE)
longProblems <- "made"
longLengths <- c(1, 2)
tinies <- c("tiny", "tinyToo", "tinySame", "tinyAgain", "broken", "tinyLong")
jobs <- jobsOf("quick", pairsOf("quick", tinies, "made"), NULL, 1L, FALSE)
runJobs("quick", jobs, 1L)
invisible(collectRows("quick", jobs))
r <- readResults("quick")
row <- function(arm, rep = 1L) r[r$arm == arm & r$rep == rep, ]
metrics <- c("rmse", "cover", "width", "bias", "rhat")
# an arm's name changes nothing, a second stream changes the fit alone, and
# every arm sees the problem's own data
for (other in c("tinyToo", "tinySame")) {
  near(unlist(row(other)[metrics]), unlist(row("tiny")[metrics]))
}
holds(row("tinyAgain")$rmse != row("tiny")$rmse)
for (i in 1:3) {
  sums <- r$data[r$rep == i]
  holds(all(sums == dataChecksum(problemData("made", "quick", i))))
}
# the row is the score of the fit that its seed gives
d <- problemData("made", "quick", 2L)
fit <- fitDbarts(d, tiny, seedOf("made", "quick", 2L, "fit", 1L), 1)
near(
  row("tiny", 2L)$rmse,
  sqrt(mean((colMeans(pooled(fit$f)) - d$fNew)^2)),
  1e-8
)
# a failed fit is a row with its error; a long arm doubles until it settles
holds(
  sum(r$arm == "broken") == 3L && all(grepl("n.trees", row("broken")$status))
)
holds(is.na(row("broken")$rmse))
long <- r[r$arm == "tinyLong", ]
near(long$length, rep(c(1, 2), 3L))
holds(!anyNA(long[c("rmse", "rhat", "essBulk", "essTail", "settled", "cpu")]))
near(
  long$rmse[1L],
  {
    fit <- fitDbarts(
      problemData("made", "quick", 1L),
      arms$tinyLong$args,
      seedOf("made", "quick", 1L, "fit", 1L),
      1
    )
    sqrt(mean(
      (colMeans(pooled(fit$f)) - problemData("made", "quick", 1L)$fNew)^2
    ))
  },
  1e-8
)
# every row says what ran, in which versions, and how long it took
said <- c("version", "build", "R", "commit", "platform", "cpu", "seconds")
holds(!anyNA(row("tiny")[setdiff(said, "commit")]))
holds(row("tiny")$version == packageVersion("dbarts"))
holds(callerOf("effects", "dbarts", versionOf) == packageVersion("bartCause"))
# a score that is not finite is a failure; chains without an R-hat are none
holds(notFinite(c(rmse = NaN, cover = 1, rhat = NaN)) == "rmse")
finite <- scoreFit
scoreFit <- function(...) {
  s <- finite(...)
  s$metrics[["rmse"]] <- Inf
  s
}
bad <- runFit("quick", "made", "tinyLong", 3L, 4)
holds(bad$status == "score not finite: rmse" && bad$seconds > 0)
scoreFit <- finite
# what is missing stays missing in the file, also beside a process that ended
# two, since mclapply() runs a single one in this process
jobs <- data.frame(problem = "made", arm = "gone", rep = 1:2, length = 1)
arms$gone <- arm("quits")
quits <- function(...) utils::getFromNamespace("mcexit", "parallel")()
suppressWarnings(runJobs("quick", jobs, 2L))
invisible(collectRows("quick", jobs))
near(
  c(nrow(readResults("quick")), sum(is.na(readResults("quick")$data))),
  c(23, 2)
)
r <- readResults("quick")
holds(startsWith(row("gone")$status, "process ended"))

## --------------------------------------------------------- the reports

printed <- function(expr) paste(utils::capture.output(expr), collapse = "\n")
madeRows <- function(arm, reps, error, failed = integer(), problem = "made") {
  out <- reps %in% failed
  data.frame(
    problem = problem,
    rep = reps,
    arm = arm,
    status = ifelse(out, "it broke", "ok"),
    length = 1,
    data = paste("data", reps),
    package = "dbarts",
    build = "one",
    warnings = 2,
    cpu = 3,
    sdY = 2,
    rhat = 1.234,
    essBulk = 321,
    essTail = 654,
    settled = 0,
    ate.error = ifelse(out, NA, error),
    ate.cover = ifelse(out, NA, 1),
    ite.rmse = ifelse(out, NA, abs(error)),
    logLoss = ifelse(out, NA, abs(error))
  )
}
e <- withSeed(5L, rnorm(25L))
both <- rbind(
  madeRows("default", 1:25, e),
  madeRows("tiny", 1:24, 1.1 * e[1:24], failed = 1:5)
)
none <- list(NA_real_, NA_real_)
text <- printed(problemReport(both, "effects", none))
# every fit counts, failed ones are named, and 19 pairs are left, of the same
# repetitions: the error a tenth larger is a log ratio of +0.0953
holds(grepl("tiny +24 +5 +24 +0 +3.0 +1.23 +321 +654", text))
paired <- " *\\n +tiny [^\n]+ 19 +[+]0.0953 \\[[+]0.0953, [+]0.0953\\] +[+]10.0%"
for (reading in c("ate.error", "ite.rmse")) {
  holds(grepl(paste0(reading, " [*] +default [^\n]+", paired), text))
}
# no order of the rows changes that
mixed <- both[withSeed(1L, sample(nrow(both))), ]
holds(identical(printed(problemReport(mixed, "effects", none)), text))
# a coverage of 1 has an interval, and an error in sds of the outcome
holds(grepl("default +1.000 \\[0.87, 1.00\\] [+]0.050", text))
holds(grepl(
  sprintf("ate.error \\* +default +%.4g ", sqrt(mean(e^2)) / 2),
  text
))
# the precision decides what is not resolved
wide <- both
wide$ate.error <- wide$ate.error + c(rep(0, 25L), withSeed(6L, rnorm(24L)))
holds(!grepl("not resolved\n", printed(problemReport(wide, "effects", none))))
text <- printed(problemReport(wide, "effects", list(0.02, 0.04)))
holds(grepl("not resolved\n", text))
# arms that saw other data are not compared; two builds are, under a warning,
# unless one is an arm of its own library
other <- both
other$data[other$arm == "tiny" & other$rep == 9L] <- "else"
refused(printed(problemReport(other, "effects", none)), "different data")
other <- both
other$build[other$arm == "tiny"] <- "two"
warned <- "WARNING: different builds of dbarts .*default one, tiny two"
holds(grepl(warned, printed(problemReport(other, "effects", none))))
holds(!grepl("WARNING", text))
callers <- both
callers$caller <- ifelse(callers$arm == "tiny", "four", "three")
text <- printed(problemReport(callers, "effects", none))
holds(grepl("called through are compared: default three, tiny four", text))
arms$tiny$library <- "elsewhere"
holds(!grepl("WARNING", printed(problemReport(other, "effects", none))))
arms$tiny$library <- NULL

# the real sets: the arm and set that failed, seconds and mixing, the builds
sets <- tabarena()
sets <- paste0("real.", sets$name[sets$outcome == "yesno"][1:3])
real <- do.call(
  rbind,
  lapply(sets, function(s) {
    rbind(
      madeRows("default", 1:9, e[1:9], problem = s),
      madeRows("tiny", 1:9, 1.1 * e[1:9], if (s == sets[2L]) 4L, s)
    )
  })
)
text <- printed(suiteReport(real, "full", 0.02, 0.04))
short <- sub("real.", "", sets, fixed = TRUE)
holds(grepl(paste(short[2L], "+tiny +9 +1 +9 +0 +3.0 +1.23 +321 +654"), text))
holds(grepl(paste(short[1L], "+tiny +9 +0 +9 +0 +3.0 +1.23 +321 +654"), text))
holds(grepl("over 3 sets [+]0.0953", text) && grepl("ratio 0.02", text))
realRows <- real
real$build[real$arm == "tiny"] <- "two"
holds(grepl(warned, printed(suiteReport(real, "full", 0.02, 0.04))))

# a question's report reads the precision its first run stated
log <- readLog()[0L, ]
entry[c("question", "size", "ratio", "coverage")] <- c("q", "quick", "9", "9")
logPath <- function() file.path(made, "log.csv")
utils::write.csv(rbind(log, entry), logPath(), row.names = FALSE)
option <- function(...) optionsOf(c("size=quick", "question=q", ...))
# a dry run says what would be run and leaves no trace
before <- readLog()
text <- printed(runAction(option("arms=trees50", "problems=made", "dry=yes")))
seeds <- vapply(c(1L, 3L), function(i) seedOf("made", "quick", i, "data"), 0L)
holds(grepl(
  paste("made +trees50 +1 to 3 +3 +", seeds[1L], "...", seeds[2L]),
  text
))
holds(grepl("3 fits, 0 already there; nothing was run", text))
holds(
  identical(readLog(), before) &&
    !dir.exists(fitPath("quick", "made", "trees50", ""))
)
invisible(printed(runAction(option("arms=tiny", "problems=made"))))
holds(identical(readLog()$ratio, c("9", "9")))
text <- printed(reportAction(option("arms=tiny,tinySame", "problems=made")))
holds(grepl("Precision stated: ratio 9, coverage 9", text))
holds(grepl("made (known)", text, fixed = TRUE))
refused(reportAction(option("ratio=1")), "the question was run with")

# a full question of its own, on made-up fits: the report waits for each fit of
# the protocol, the real data's too, and reads the extension's sets as the
# first block's
real <- sets[1:2]
problems <- problems[c("made", real)]
for (name in real) {
  problems[[name]]$reps[["full"]] <- 2L
}
problems$madeToo <- problem("known", makeFriedman(80L, 5L, 1), 0L, 4L, 1)
problems$madeToo$settings <- 2L
problems$madeLast <- problem("known", makeFriedman(80L, 5L, 1), 0L, 3L, 1)
simulated <- c("made", "madeToo", "madeLast")
protocols$q <- list(
  arms = list(
    tiny = c(simulated, "real"),
    tinySame = c(simulated, "real"),
    tinyToo = "made",
    tinyLong = "made"
  ),
  main = "tinySame",
  fixed = "madeLast",
  key = list(continuous = list(made = c("rmse", "cover"))),
  rows = list(size = c("made", "madeToo"))
)
runJobs <- function(size, jobs, processes) {
  for (i in seq_len(nrow(jobs))) {
    j <- jobs[i, ]
    same <- withSeed(seedOf(j$problem, j$rep), 1 + rexp(1L))
    own <- withSeed(seedOf(j$problem, j$rep, j$arm), exp(rnorm(1L) / 10))
    row <- madeRows(j$arm, j$rep, same * own, problem = j$problem)
    row[c("n", "length")] <- list(
      if (j$problem == "made") 40L else 80L,
      j$length
    )
    if (!startsWith(j$problem, "real.")) {
      row[c("rmse", "cover")] <- list(same * own, 1 - own / 9)
      row$logLoss <- NULL
    }
    saveAtomic(list(row = row), pathsOf(size, j))
  }
}
utils::write.csv(readLog()[0L, ], logPath(), row.names = FALSE)
ask <- function(...) optionsOf(c("size=full", "question=q", ...))
go <- function(...) invisible(printed(runAction(ask(...))))
pair <- "arms=tiny,tinySame"
waits <- function(count) {
  refused(reportAction(ask()), paste("done:", count, "of its"))
  refused(reportAction(ask(pair, "problems=made")), "done:")
}
# 2 arms of 3, 4 and 3 sets and of 2 sets of 2 splits, 3 fits of a third arm and
# 2 lengths of 3
waits(37)
none <- optionsOf(c("size=full", "question=x"))
refused(reportAction(none), "has none for 'x'")
refused(runAction(none), "has none for 'x'")
refused(go(pair, "real=yes"), "of which 29 are missing")
text <- go(pair, "ratio=0.03", "coverage=0.05")
holds(grepl("^20 fits, 0 already there", text))
waits(17)
spread <- function(...) printed(spreadAction(ask(...)))
text <- spread("hours=9")
holds(grepl("made +rmse +3 +0.03 +[0-9.]+\n", text))
holds(grepl("made +cover +3 +0.05 +[0-9.]+\n", text))
holds(grepl("rule: extend=made:6,madeToo:[5-8] *$", text))
holds(grepl("rule: none", spread("hours=0")))
go(pair, "extend=made:5")
near(sum(readResults("full")$problem == "made"), 10)
holds(grepl("made +rmse +5 ", spread()))
refused(go(pair, "extend=made:6"), "allowed once")
go("arms=tinyLong")
waits(11)
near(sort(readResults("full")$length), rep(c(1, 2), c(27, 3)))
go("arms=tinyToo")
waits(8)
go(pair, "real=yes")
text <- printed(reportAction(ask()))
holds(grepl("Extended once, to data sets: made:5", text, fixed = TRUE))
holds(grepl("rmse [*] [^/]*tinySame [^\n]+ 5 +[+-]", text))
holds(grepl("logLoss [*], tinySame against tiny\n", text))
holds(sum(readLog()$extend == "made:5") == 1L)
holds(file.size(file.path(made, "q-differences.pdf")) > 0)
for (part in c("Primary: ", "Key, continuous: ", "By size: ")) {
  holds(grepl(part, text, fixed = TRUE))
}
# the main comparison's readings are the report's own differences, over settings
# where the problem has them
all <- readResults("full")
d <- mainReadings(all, protocols$q)
r <- all[all$problem == "madeToo", ]
own <- log(r$rmse[r$arm == "tinySame"] / r$rmse[r$arm == "tiny"])
at <- d[d$problem == "madeToo" & d$reading == "rmse", ]
near(
  unlist(at[c("rows", "estimate", "lo", "hi")]),
  c(80, meanOver(own, c(1, 2, 1, 2))[c(1L, 3:4)])
)
panels <- unique(panelsOf(d, protocols$q)$panel)
holds(setequal(
  panels,
  c("size: rmse", "size: cover", "real, yesno: logLoss")
))
settings <- settingDifferences(all, protocols$q)
near(
  settings$estimate[settings$panel == "madeToo: rmse"],
  c(mean(own[c(1, 3)]), mean(own[c(2, 4)]))
)
# the table has a column for each reading of any problem, empty where a problem
# has none
empty <- all
empty$cover[empty$problem == "madeToo"] <- NA
holds(unique(settingDifferences(empty, protocols$q)$panel) == "madeToo: rmse")
holds(
  !any(
    mainReadings(empty, protocols$q)$problem == "madeToo" &
      mainReadings(empty, protocols$q)$reading == "cover"
  )
)

# by size: the larger problem's log ratios are the smaller one's and about a
# tenth. Over settings the two share their data sets, so the tenth is read in
# pairs; else by Welch's interval
shape <- function(problem, arm, error, rows = 100L) {
  r <- madeRows(arm, seq_along(error), error, problem = problem)
  r[c("n", "rmse", "cover")] <- list(rows, error, 0.9)
  r
}
z <- withSeed(11L, rnorm(20L)) / 9
more <- 0.1 + withSeed(12L, rnorm(20L)) / 99
sized <- rbind(
  shape("made", "tiny", rep(1, 20L)),
  shape("made", "tinySame", exp(z)),
  shape("madeToo", "tiny", rep(1, 20L), 800L),
  shape("madeToo", "tinySame", exp(z + more), 800L)
)
bySize <- function() {
  text <- printed(sizeReport(
    sized,
    mainReadings(sized, protocols$q),
    protocols$q
  ))
  sub("\n.*", "", sub(".*madeToo less made: ", "", text))
}
for (name in c("made", "madeToo")) {
  problems[[name]]$settings <- 1L
}
ends <- t.test(z + more, z)$conf.int
holds(
  bySize() == interval(estimate(mean(more), NA, lo = ends[1L], hi = ends[2L]))
)
for (name in c("made", "madeToo")) {
  problems[[name]]$settings <- 5L
}
holds(bySize() == interval(meanOver(more, rep(1:5, 4L))))
for (name in c("made", "madeToo")) {
  problems[[name]]$settings <- 1L
}
# over real sets, the slope on log2 of the rows and its t interval
d <- data.frame(outcome = "yesno", lead = TRUE, rows = 100 * 2^(1:6))
d$estimate <- 0.03 * (1:6) + c(1, -1, 2, -2, 1, -1) / 50
fit <- lm(estimate ~ I(1:6), d)
ends <- confint(fit)[2L, ]
slope <- estimate(coef(fit)[[2L]], NA, lo = ends[[1L]], hi = ends[[2L]])
text <- printed(sizeReport(sized, d, list(main = "tinySame")))
holds(grepl(paste("each doubling:", interval(slope)), text, fixed = TRUE))

# the tests: t's on the squared errors, the log errors and the coverages
m <- list(x = c(1, 3, 2, 5), reference = c(2, 2, 1, 7))
p <- function(x, y) t.test(x, y, paired = TRUE)$p.value
near(testOf(m, "root"), p(m$x^2, m$reference^2))
near(testOf(m, "error"), p(log(m$x), log(m$reference)))
near(testOf(m, "one"), p(m$x, m$reference))
near(testOf(list(x = c(1, 0), reference = c(1, 0)), "one"), 1)
# a coverage is better nearer to nominal, from either side
side <- function(x, y) sideOf(list(x = x, reference = y), "cover", x - y)
holds(side(0.93, 0.9) == "better" && side(0.96, 0.99) == "better")
holds(side(0.91, 0.92) == "worse" && side(1, 0.92) == "neither")
holds(sideOf(m, "error", -0.1) == "better" && sideOf(m, "root", 1) == "worse")
# Holm's method by hand over four, one of them not used for its failures
d <- data.frame(problem = rep(c("a", "b"), each = 2L), reading = c("u", "v"))
d$p <- c(0.02, 0.012, 0.6, 0.001)
d$side <- c("worse", "better", "better", "worse")
d$used <- c(TRUE, TRUE, TRUE, FALSE)
d[c("estimate", "lo", "hi")] <- list(2, c(1, 1, -1, 1), 3)
d[c("outcome", "lead")] <- list("", TRUE)
k <- keyReadings(d, list(a = c("u", "v"), b = c("u", "v")))
near(k$adjusted, c(0.06, 0.048, 1, 1))
holds(identical(
  k$verdict,
  c("not resolved", "better", "not resolved", "not usable: failures")
))
# one that every fit failed for is there too
k <- keyReadings(d, list(a = c("u", "w")))
holds(
  k$reading[2L] == "w" && k$p[2L] == 1 && grepl("not usable", k$verdict[2L])
)
# a loss that only the adjustment hides is named; one that failed is not
text <- printed(countedReport(
  d,
  list(key = list(kind = list(a = c("u", "v"), b = c("u", "v"))))
))
holds(grepl("Worse by the interval alone: a u *\n", text))
holds(grepl("exclude zero: 3 of 4,", text))
# the study's own are 8 and 10, and each is a reading of its problem
key <- protocols[["n-trees"]]$key
near(vapply(key, function(k) sum(lengths(k)), 0L), c(8, 10))
holds(all(unlist(key) %in% readings$effects$metric))
# the primary reading is without a set that failed too often, 1 of 9 splits
problems[sets[3L]] <- problems[sets[1L]]
r <- realRows
r$n <- 700L
r$logLoss <- r$logLoss *
  ifelse(r$arm == "tiny" & r$problem == sets[2L], 1.001, 1)
r$status <- "ok"
r$status[r$arm == "tiny" & r$problem == sets[1L] & r$rep == 3L] <- "it broke"
arms$tinySame$against <- "default"
r$arm[r$arm == "tiny"] <- "tinySame"
text <- printed(countedReport(
  mainReadings(r, list(main = "tinySame")),
  list(key = list())
))
holds(grepl("yesno, 2 sets: [+]0.0958 [^\n]+ worse", text))
holds(grepl("yesno, with [^\n]+, 3 sets: [+]0.0956", text))
holds(grepl("exclude zero: 1 of 1,", text))
arms$tinySame$against <- "tiny"

# the extension's rule by hand: ceil((1.96 sd / 0.03)^2) sets, at most twice the
# usual count, in order until the hours are out, and none for a half-width under
# the stated one
wave <- function(problem, count, sd) {
  z <- as.vector(scale(seq_len(count)))
  x <- madeRows("tinySame", seq_len(count), 7 * exp(sd * z), problem = problem)
  y <- madeRows("tiny", seq_len(count), rep(1, count), problem = problem)
  r <- rbind(x, y)
  r$ite.rmse <- NULL
  r$rmse <- r$ate.error
  r$cpu <- 1800
  r
}
for (name in simulated) {
  problems[[name]]$reps[["full"]] <- 100L
}
problems$madeToo$settings <- 1L
r <- rbind(wave("made", 100L, 0.16), wave("madeToo", 100L, 0.15))
r <- rbind(r, wave("madeLast", 100L, 0.9))
rule <- function(hours, rows = r, arms = c("tiny", "tinySame")) {
  extensionOf(rows, arms, simulated, 0.03, hours)
}
near(ceiling((1.96 * 0.16 / 0.03)^2), 110)
holds(rule(1000) == "made:110,madeLast:200")
holds(rule(109) == "made:110" && rule(9) == "")
# what lies between the settings asks for no more
problems$made$settings <- 25L
one <- r[r$problem == "made", ]
one$rmse <- ifelse(one$arm == "tiny", 1, exp((one$rep - 1L) %% 25L))
noise <- withSeed(4L, rnorm(100L))[one$rep]
within <- function(sd) {
  one$rmse <- one$rmse * exp(sd * noise * (one$arm == "tiny"))
  rule(1000, one)
}
left <- lm(noise[1:100] ~ factor(rep(1:25, 4L)))
sets <- (1.96 * 0.2 * sqrt(sum(resid(left)^2) / 75) / 0.03)^2
holds(within(0.1) == "" && sets > 101 && sets < 200)
holds(within(0.2) == paste0("made:", ceiling(sets)))
problems$made$settings <- 1L
# by the error of the function or probability where there is one, else of the
# individual effects
holds(sizeMetric("made") == "rmse")
problems$made[c("kind", "yesno")] <- list("effects", FALSE)
holds(sizeMetric("made") == "ite.rmse")
problems$made$yesno <- TRUE
holds(sizeMetric("made") == "rmse")
problems$made[c("kind", "yesno")] <- list("known", FALSE)
# the same whichever arm leads and by how much
half <- r
half$rmse <- half$rmse * ifelse(r$arm == "tiny", 1 / 3, 1)
holds(rule(1000, half) == rule(1000))
holds(rule(1000, arms = c("tinySame", "tiny")) == rule(1000))

# so are the half-widths, which name no arm
problems$made$kind <- "effects"
text <- function(r, pair = c("tiny", "default")) {
  printed(spreadReport(r, pair, list(0.03, 0.05)))
}
better <- wide
for (metric in c("ate.error", "ite.rmse")) {
  better[[metric]] <- better[[metric]] * ifelse(wide$arm == "tiny", 1 / 3, 1)
}
swapped <- wide
swapped$arm <- ifelse(wide$arm == "tiny", "default", "tiny")
holds(!grepl("tiny|default|[+-]", text(wide)))
holds(identical(text(wide), text(better)))
holds(identical(text(wide), text(swapped)))
holds(identical(text(wide), text(wide, c("default", "tiny"))))
# the stated half-width of every error is the ratio, of every coverage the other
few <- 1:8 / 10
known <- rbind(
  madeRows("default", 1:8, few),
  madeRows("tiny", 1:8, few * exp(0.1 * (-1)^(1:8)))
)
known$ate.cover <- rep(c(1, 0, 1, 1), 4L)
half <- qt(0.975, 7) * 0.1 / sqrt(7)
holds(grepl(sprintf("ite.rmse +8 +0.03 +%.4f", half), text(known)))
holds(grepl("ate.error +8 +0.03 ", text(known)))
holds(grepl("ate.cover +8 +0.05 ", text(known)))

# a comparison is flagged past 5 percent of failures in either arm, not at it
twenty <- function(failed) {
  r <- rbind(
    madeRows("default", 1:20, 1 + 1:20 / 9, failed),
    madeRows("tiny", 1:20, 1 + 1:20 / 8)
  )
  printed(problemReport(r, "effects", list(NA_real_, NA_real_)))
}
holds(grepl(
  "FLAG tiny against default: default failed on 2 of 20",
  twenty(1:2)
))
holds(!grepl("FLAG", twenty(1L)))
r <- realRows
r$status[r$arm == "tiny" & r$rep == 3L] <- "it broke"
flagged <- printed(suiteReport(r, "full", 0.02, 0.04))
holds(grepl(
  "FLAG [^\n]*, tiny against default: tiny failed on 1 of 9",
  flagged
))

# an arm of two references is read against each
arms$tinyTwo <- arm(args = tiny, against = c("tiny", "default"))
r <- rbind(
  madeRows("default", 1:10, e[1:10]),
  madeRows("tiny", 1:10, 1.1 * e[1:10]),
  madeRows("tinyTwo", 1:10, 1.21 * e[1:10])
)
text <- printed(problemReport(r, "effects", list(NA_real_, NA_real_)))
holds(grepl(
  "tinyTwo [^\n]+ tiny +10 +[+]0.0953 [^\n]+\n +default +10 +[+]0.1906",
  text
))
arms$tinyTwo <- NULL

# each length of a long arm is read against the same length of its reference
arms$tinyLongToo <- arm(args = tiny, long = TRUE, against = "tinyLong")
long <- do.call(
  rbind,
  lapply(c(1, 2, 16), function(l) {
    r <- rbind(
      madeRows("tinyLong", 1:10, e[1:10]),
      madeRows("tinyLongToo", 1:10, e[1:10] * (1 + l / 100))
    )
    r$length <- l
    r$settled <- as.numeric(l == 1)
    r
  })
)
text <- printed(problemReport(long, "effects", list(NA_real_, NA_real_)))
for (l in c(1, 2, 16)) {
  line <- "tinyLongToo x%d [^\n]+ 10 +[+]%.4f "
  holds(grepl(sprintf(line, l, log(1 + l / 100)), text))
}
holds(grepl("tinyLong x1 +10 +0 +10 +10 +3.0 +1.23 +321 +654", text))
holds(grepl("tinyLongToo x16 not settled: 10 of 10", text))
holds(!grepl("x2 not settled", text))

# the contest's average effect, with each setting left out in turn
problems$made$settings <- 5L
r <- rbind(madeRows("default", 1:25, e), madeRows("tiny", 1:25, 1.1 * e))
text <- printed(problemReport(r, "effects", list(NA_real_, NA_real_)))
moves <- "ate.error, tiny against default: [+]0.0953 to [+]0.0953 leaving out each setting"
holds(grepl(moves, text))
Sys.setenv(DBARTS_EVALUATION_DIR = suite)

## ------------------------------------------------------------ the timings

for (e in parse(file.path(harnessDir(), "timing.R"), keep.source = FALSE)) {
  eval(e, globalenv())
}
# every fit once a round, each round in an order of its own that a resumed run
# meets again
jobs <- timingJobs(timingSizes, timingArms, timingThreads, 5L)
near(nrow(jobs), 4 * 8 * 2 * 5)
name <- paste(jobs$rows, jobs$arm, jobs$threads)
byRound <- split(name, jobs$round)
holds(all(vapply(
  byRound,
  function(x) setequal(x, name) && !anyDuplicated(x),
  NA
)))
holds(
  length(unique(byRound)) == 5L &&
    !identical(byRound[[1L]], sort(byRound[[1L]]))
)
holds(identical(jobs, timingJobs(timingSizes, timingArms, timingThreads, 5L)))
holds(length(unique(timingPath(jobs))) == 320L)
holds(identical(timingPath(jobs[7L, ]), timingPath(jobs)[7L]))
# another run is seen however it was started, and this process, a report or
# another program is none
r <- "/usr/lib/R/bin/exec/R --no-echo --no-restore --file="
seen <- c(
  paste0("  812 ", r, "run.R --args run size=full question=q"),
  paste0("  813 ", r, "/a/b/timing.R --args one 500 default 1 1")
)
unseen <- c(
  paste0("  900 ", r, "timing.R --args run"),
  paste0("  814 ", r, "run.R --args report size=full"),
  paste0("  815 ", r, "prune.R --args run"),
  "  816 vi run.R"
)
near(length(liveRuns(c(seen, unseen), 900L)), 2)
near(length(liveRuns(c(seen, unseen), 901L)), 3)
refused(checkAlone(seen), "another run of the suite is live here")
checkAlone(unseen[-1L])
holds(any(grepl(Sys.getpid(), processLines())))
refused(checkPower("power-saver"), "powerprofilesctl launch -p performance")
checkPower("performance")
checkPower(NA_character_)
# 100,000 rows of 500 kept draws: 1.5 GB twice from 4 chains, 3.7 from 10
near(leastBytes(1e5, "default") / 2^30, 0.5 + 2 * 8 * 1e5 * 2000 / 2^30)
near(leastBytes(1e5, "chains10") / 2^30, 0.5 + 2 * 8 * 1e5 * 5000 / 2^30)
holds(!fits(1e5, "chains10", 7 * 2^30) && fits(1e5, "default", 7 * 2^30))
holds(fits(1e5, "chains10", NA))
# medians and ranges by hand, of the fits that finished
r <- data.frame(
  rows = 500L,
  arm = "default",
  threads = "1",
  round = 1:4,
  status = c("ok", "ok", "ok", "process ended: 137"),
  seconds = c(3, 1, 20, 99),
  cpu = c(5, 4, 6, 99),
  predictSeconds = 0.5,
  peakBytes = c(1, 2, 3, 99) * 2^30,
  machine = "m",
  build = "b"
)
line <- "default +3 of 4 +3 [(]1 to 20[)] +5 [(]4 to 6[)] +0.5 [(]0.5 to 0.5[)] +2 [(]1 to 3[)]"
holds(grepl(line, printed(timingReport(r))))
r$peakBytes <- NA
holds(grepl("not known", printed(timingReport(r))))
# one fit
j <- data.frame(rows = 60L, arm = "tiny", threads = "1", round = 1L)
row <- timeFit(j, 50L)
holds(row$status == "ok" && row$seconds >= 0 && row$predictSeconds >= 0)
holds(row$build == buildOf("dbarts") && row$rows == 60L)
holds(is.na(row$peakBytes) || row$peakBytes >= row$fitBytes)

# the published report puts lengths, never coverages, over the outcome's sd
made <- data.frame(
  problem = "acic",
  arm = "contest",
  status = "ok",
  sdY = 5,
  ate.cover = rep(c(1, 1, 1, 0), 5L),
  ate.coverTails = rep(c(1, 1, 1, 0), 5L),
  ate.length = rep(c(0.15, 0.25), 10L),
  ite.rmseOutcomes = 1
)
lines <- utils::capture.output(publishedReport(made))
holds(sum(grepl("0.75 (0.091)", lines, fixed = TRUE)) == 2L)
holds(sum(grepl(" 0.04 (0.0023)", lines, fixed = TRUE)) == 1L)
holds(any(grepl("^2 of 4 agree; 3 are within two errors$", lines)))

cat(checks, "checks passed\n")
