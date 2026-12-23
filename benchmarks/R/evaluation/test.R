#!/usr/bin/env Rscript

# Tests of the evaluation suite: every metric, every Monte Carlo error and
# every rule on made-up draws whose answer is known by hand or in closed form.
#
#   Rscript test.R

suiteTesting <- TRUE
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
  holds(grepl(pattern, message))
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
r <- setsOver(e[1000:1100])
near(r[["error"]] * sqrt(101) / sd(e[1000:1100]), 1, 0.06)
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
  question = "q",
  arms = "default trees200",
  problems = "all",
  reps = "all",
  block = "1",
  ratio = "",
  coverage = "",
  real = "yes",
  force = "",
  commit = "a"
)
both <- c("default", "trees200")
stored <- jobsOf("full", both, names(problems), NULL, 1L, FALSE)
refused(checkLog(log, entry, stored), "the real data come last")
simulated <- entry
simulated[c("arms", "real")] <- c("default again", "no")
log <- rbind(log, simulated)
# a run of the arm on part of the problems is not enough
simulated$arms <- "trees200"
for (part in list(
  c("problems", "friedman"),
  c("reps", "1:5"),
  c("size", "quick")
)) {
  partial <- simulated
  partial[[part[1L]]] <- part[2L]
  late <- rbind(log, partial)
  refused(checkLog(late, entry, stored), "the real data come last")
}
# nor is one that did not finish
log <- rbind(log, simulated)
refused(checkLog(log, entry, stored[-1L, ]), "the real data come last")
refused(checkLog(log, entry, NULL), "the real data come last")
holds(checkLog(log, entry, stored) == "new")
log <- rbind(log, entry)
again <- entry
again$commit <- "b"
holds(checkLog(log, again, stored) == "resume")
again$arms <- "default trees100"
refused(checkLog(log, again, stored), "second reading needs force")
again$force <- "the first read the wrong library"
holds(checkLog(log, again, stored) == "new")
entry$question <- "another"
refused(checkLog(log, entry, stored), "the real data come last")
entry$arms <- "default trees100 trees200"
refused(checkLog(log, entry, stored), "one named arm")
entry$real <- "no"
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
entry[c("question", "ratio")] <- c("q", "0.02")
refused(withPrecision(log, entry), "was run with no ratio")

# jobs: a new block is new repetitions, but not in the real sets; a long arm
# keeps to its problems and first 10 repetitions
jobs <- jobsOf("quick", c("default", "again"), "friedman", NULL, 2L, FALSE)
holds(setequal(jobs$rep, 26:50) && nrow(jobs) == 50L)
long <- jobsOf("full", "default.long", names(problems), NULL, 1L, FALSE)
holds(setequal(long$problem, longProblems) && max(long$rep) == 10L)
refused(
  jobsOf("quick", "default", "real.diabetes", NULL, 1L, TRUE),
  "no problem"
)
reals <- jobsOf("full", "default", names(problems), NULL, 2L, TRUE)
holds(nrow(reals) == 561L && length(unique(reals$problem)) == 32L)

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
jobs <- jobsOf("quick", tinies, "made", NULL, 1L, FALSE)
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
holds(is.na(row("broken")$rmse) && all(r$length[r$arm == "tinyLong"] == 2))
# what is missing stays missing in the file, also beside a process that ended
ended <- data.frame(problem = "made", rep = 1L, arm = "gone", status = "ended")
saveAtomic(list(row = ended), fitPath("quick", "made", "gone", 1L))
jobs <- data.frame(problem = "made", arm = "gone", rep = 1L)
invisible(collectRows("quick", jobs))
near(
  c(nrow(readResults("quick")), sum(is.na(readResults("quick")$data))),
  c(19, 1)
)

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
holds(grepl("tiny +24 +5 +24 +3.0 +1.23 +321 +654", text))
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
holds(grepl(paste(short[2L], "+tiny +9 +1 +9 +3.0 +1.23 +321 +654"), text))
holds(grepl(paste(short[1L], "+tiny +9 +0 +9 +3.0 +1.23 +321 +654"), text))
holds(grepl("over 3 sets [+]0.0953", text) && grepl("ratio 0.02", text))
real$build[real$arm == "tiny"] <- "two"
holds(grepl(warned, printed(suiteReport(real, "full", 0.02, 0.04))))

# a question's report reads the precision its first run stated
log <- readLog()[0L, ]
entry[c("question", "size", "ratio", "coverage")] <- c("q", "quick", "9", "9")
logPath <- function() file.path(made, "log.csv")
utils::write.csv(rbind(log, entry), logPath(), row.names = FALSE)
option <- function(...) optionsOf(c("size=quick", "question=q", ...))
invisible(printed(runAction(option("arms=tiny", "problems=made"))))
holds(identical(readLog()$ratio, c("9", "9")))
text <- printed(reportAction(option("arms=tiny,tinySame", "problems=made")))
holds(grepl("Precision stated: ratio 9, coverage 9", text))
holds(grepl("made (known)", text, fixed = TRUE))
refused(reportAction(option("ratio=1")), "the question was run with")
Sys.setenv(DBARTS_EVALUATION_DIR = suite)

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
