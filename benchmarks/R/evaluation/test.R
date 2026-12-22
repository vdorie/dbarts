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

# counts: the predictive probability is averaged over draws before its log
r <- scoreCounts(cbind(c(0.2, 0.4), c(0.1, 0.1)), matrix(2, 2L, 2L), c(2, 5))
near(r, c(-(log(0.3) + log(0.1)) / 2, 1.5, 0.5))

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
near(shareOver(rep(0:1, c(20L, 180L)))[1:2], c(0.9, sqrt(0.09 / 200)))
# the root mean square of n normal errors has error sd / sqrt(2 n)
e <- qnorm(ppoints(2000L))
near(rootMeanSquareOver(e)[["estimate"]], sqrt(mean(e^2)))
near(rootMeanSquareOver(e)[["error"]] * sqrt(4000), 1, 0.06)
# a doubled error is log 2 in every resample, whatever its sign
near(rootRatioOver(-2 * e, e), c(log(2), 0, log(2), log(2)))
# unpaired normal errors: the log ratio has error sqrt(1 / n)
other <- withSeed(3L, sample(e))
near(rootRatioOver(other, e)[["error"]] * sqrt(2000), 1, 0.06)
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
holds(checkLog(log, entry) == "new")
log <- rbind(log, entry)
again <- entry
again$commit <- "b"
holds(checkLog(log, again) == "resume")
again$arms <- "default trees100"
refused(checkLog(log, again), "second reading needs force")
again$force <- "the first read the wrong library"
holds(checkLog(log, again) == "new")
entry$question <- "another"
holds(checkLog(log, entry) == "new")
entry$arms <- "default trees100 trees200"
refused(checkLog(log, entry), "one named arm")
entry$real <- "no"
holds(checkLog(log, entry) == "new")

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

d <- problemData("hahn250", "full", 1L)
near(mean(d$tau[d$x$x4 == 0]), 1)
d <- problemData("ihdpGrouped", "full", 1L)
near(c(length(d$y), nlevels(d$g), mean(d$tau[d$z == 1])), c(747, 26, 4))
d <- problemData("acicYesNo05", "full", 1L)
near(mean(d$pNew < 0 | d$pNew > 1), 0)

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

# the published report puts lengths, never coverages, over the outcome's sd
made <- data.frame(
  problem = "acic",
  arm = "contest",
  status = "ok",
  sdY = 5,
  ate.cover = rep(c(1, 1, 1, 0), 5L),
  ate.coverTails = rep(c(1, 1, 1, 0), 5L),
  ate.length = 0.2,
  ite.rmse = 1
)
lines <- utils::capture.output(publishedReport(made))
holds(sum(grepl("0.75 (0.097)", lines, fixed = TRUE)) == 2L)
holds(sum(grepl(" 0.04 (0)", lines, fixed = TRUE)) == 1L)

cat(checks, "checks passed\n")
