# Tests of the noise list, sourced by test.R: its generators against the shares and
# losses its design prints, its scores on forecasts that are known, the size of
# its study, its words on made-up numbers, its protocols and its runner on a
# made-up store. The real files are read where they are there.

for (e in parse(file.path(harnessDir(), "run.R"), keep.source = FALSE)[-1L]) {
  eval(e, globalenv())
}
full <- noiseSizes[["full"]]
quick <- noiseSizes[["quick"]]

## ------------------------------------------------------------ generators

# of each setting the share of f in the variance of y, and what one sd for every
# row loses in log score; the design prints .15 for the share of `both`
printed14 <- list(
  `flat-strong` = c(0.96, 0),
  `flat-weak` = c(0.19, 0),
  nothing = c(0, 0),
  both = c(0.144, 0.23),
  mild = c(0.18, 0.06),
  tied = c(0.94, 0.23),
  linked = c(0.5, 0.025),
  falling = c(0.64, 0.29),
  steps = c(0.09, 0.11),
  one = c(0.73, 0.3)
)
for (name in names(printed14)) {
  design <- noiseDesigns[[name]]
  draw <- design$predictors
  x <- withSeed(
    1L,
    (if (is.null(draw)) uniformPredictors else draw)(
      400000L,
      design$p
    )
  )
  f <- design$f(x)
  s <- design$s(x)
  near(var(f) / (var(f) + mean(s^2)), printed14[[name]][1L], 0.0065)
  near(log(mean(s^2)) / 2 - mean(log(s)), printed14[[name]][2L], 0.006)
  # an interval of one sd round the true mean covers 93 to 95 percent overall
  # and 71 to 73 in the noisiest tenth where the noise differs most
  held <- 2 * pnorm(qnorm(0.975) * sqrt(mean(s^2)) / s) - 1
  holds(mean(held) > 0.93 && mean(held) < 0.951)
  if (name %in% c("both", "falling", "one")) {
    noisiest <- mean(held[tenthOf(s) == 10])
    holds(noisiest > 0.705 && noisiest < 0.735)
  }
}
# E abs(f) of `linked`, by integration over its two predictors
at <- seq(-8, 8, by = 0.02)
inner <- vapply(
  at,
  function(a) {
    f <- abs(linkedMean(cbind(a, at)))
    sum(f * dnorm(at, 0.6 * a, 0.8)) * 0.02
  },
  0
)
near(sum(inner * dnorm(at)) * 0.02, linkedSize, 0.002)
r <- cor(withSeed(1L, linkedPredictors(100000L, 4L)))
near(r[1L, ], 0.6^(0:3), 0.01)

# the rows and predictors of the 14, and the truth that comes with a set
near(length(simulatedNoise()), 14)
shape <- vapply(
  simulatedNoise(),
  function(name) {
    d <- problemData(name, full, 1L)
    holds(length(d$y) == nrow(d$x) && identical(d$kind, "noise"))
    holds(all(lengths(d[c("yNew", "fNew", "sNew")]) == 1000L))
    c(dim(d$x), sd((d$yNew - d$fNew) / d$sNew))
  },
  numeric(3L)
)
near(
  shape[1L, ],
  c(500, 500, 200, 500, 500, 200, 5000, 500, 500, 500, 1000, 1000, 250, 500)
)
near(shape[2L, ], c(10, rep(15, 6L), 60, 15, 15, 10, 10, 7, 1))
near(shape[3L, ], rep(1, 14L), 0.1)
# other data at the quick size, in other sets and for the next question
sums <- c(
  dataChecksum(problemData("both", full, 1L)),
  dataChecksum(problemData("both", full, 101L)),
  dataChecksum(problemData("both", quick, 1L)),
  dataChecksum(problemData("both", noiseSizes[["pilot"]], 1L))
)
near(anyDuplicated(sums), 0)

## -------------------------------------------------------------- the size

# In fits of 500 rows: 2,430 simulated, 100 of them the second hundred of the setting
# that the pilot named, and 1,090 real, and what the cuts save.
workOf <- function(names, size = full) {
  rows <- vapply(noiseProblems[names], function(p) as.double(p$rows), 0)
  sum(usualSets(size)[names] * rows) / 500
}
near(workOf(simulatedNoise()), 2430)
holds(identical(
  names(which(usualSets(full)[simulatedNoise()] == 200)),
  moreSets
))
near(workOf(realNoise()), 1090, 5)
near(workOf(realNoise()) - workOf(realNoise("real")), 400)
near(workOf(simulatedNoise()) - workOf(simulatedNoise("both-5000")), 500)
near(workOf(simulatedNoise(), quick), 125)
# a pilot has the default twice, 25 sets of each: half of a version's part
near(2 * workOf(simulatedNoise(), noiseSizes[["pilot"]]), 2330 / 2)
near(sum(usualSets(noiseSizes[["timing"]])), 27)
near(anyDuplicated(names(listedProblems())), 0)

## --------------------------------------------------------------- the scores

# one normal: every number is a normal's own
one <- function(v, rows = length(v)) matrix(v, 1L, rows)
near(
  mixtureQuantile(0.975, one(c(0, 3)), one(c(1, 2))),
  c(0, 3) + c(1, 2) * qnorm(0.975)
)
# draws at -1 and 1 with sd 1: G is 1/2 at 0, and is what is solved for
f <- matrix(c(-1, 1), 2L, 3L)
s <- matrix(1, 2L, 3L)
near(mixtureQuantile(0.5, f, s), rep(0, 3L), 1e-8)
z <- mixtureQuantile(0.025, f, s)
near((pnorm(z + 1) + pnorm(z - 1)) / 2, rep(0.025, 3L), 1e-9)
# two draws far apart, between which G is flat, and one of tiny sd
f <- matrix(c(0, 1000), 2L, 1L)
near(mixtureQuantile(0.75, f, matrix(1, 2L, 1L)), 1000, 1e-6)
f <- matrix(c(rep(0, 99L), 5), 100L, 1L)
s <- matrix(c(rep(1e-6, 99L), 10), 100L, 1L)
z <- mixtureQuantile(0.975, f, s)
near(mixtureBelow(z, f, s), 0.975, 1e-6)

# the log of the chance of an interval: in the middle, in either tail where the
# chance itself is 0 in double precision, open to one side, and very short
near(logNormalChance(-1, 1), log(2 * pnorm(1) - 1))
near(logNormalChance(40, 41), pnorm(40, lower.tail = FALSE, log.p = TRUE), 1e-8)
near(logNormalChance(-41, -40), logNormalChance(40, 41))
near(logNormalChance(1, Inf), pnorm(1, lower.tail = FALSE, log.p = TRUE))
near(logNormalChance(-Inf, 1), pnorm(1, log.p = TRUE))
near(logNormalChance(2, 2 + 1e-9), dnorm(2, log = TRUE) + log(1e-9), 1e-6)

# CRPS: the closed form of a normal, and of draws the double sum over pairs, of
# which that between normals with means m apart and sds s has a closed form
y <- c(0, 1.3)
closed <- y * (2 * pnorm(y) - 1) + 2 * dnorm(y) - 1 / sqrt(pi)
near(mixtureCrps(2 * y, one(c(0, 0)), one(c(2, 2))), 2 * closed, 1e-4)
f <- matrix(withSeed(1L, rnorm(60L)), 30L)
s <- matrix(withSeed(2L, exp(rnorm(60L, 0, 0.5))), 30L)
distance <- function(m, s) {
  z <- m / s
  s * (2 * dnorm(z) + z * (2 * pnorm(z) - 1))
}
byPairs <- function(y, f, s) {
  apart <- distance(outer(f, f, "-"), sqrt(outer(s^2, s^2, "+")))
  mean(distance(y - f, s)) - mean(apart) / 2
}
exact <- c(byPairs(y[1L], f[, 1L], s[, 1L]), byPairs(y[2L], f[, 2L], s[, 2L]))
near(mixtureCrps(y, f, s), exact, 2e-4)
# one draw of 2,000 with an sd of 30 among those of 1 leaves the score that of the
# others; so do draws of f far apart beside their sds
f <- withSeed(4L, rnorm(2000L, 0, 0.3))
s <- c(30, rep(1, 1999L))
near(mixtureCrps(0.7, cbind(f), cbind(s)) / byPairs(0.7, f, s), 1, 1e-4)
f <- f + c(-9, -1, 2, 20)
near(mixtureCrps(0.7, cbind(f), cbind(s)) / byPairs(0.7, f, s), 1, 1e-3)

# what a reader is told a difference in log score means
costs <- function(d, f, s) {
  s <- rep(s, length(d$yNew))
  fit <- noiseEstimates(
    rep(f, length(s)),
    s,
    list(
      f = normalSummary(rep(f, length(s)), 0),
      sd = normalSummary(log(s), 0)
    )
  )
  scoreNoise(d, fit)$metrics
}
y <- qnorm(ppoints(4000L))
d <- list(yNew = y, fNew = 0 * y, sNew = 0 * y + 1)
near(costs(d, 0, 1)[c("logScore", "rmse", "sd.rmse")], c(0, 0, 0))
near(costs(d, 0, 1)[["new.cover"]], 0.95)
near(costs(d, 0, 0.9)[["logScore"]], -0.01, 0.0025)
near(costs(d, 0, 0.9)[["new.cover"]], 0.92, 0.005)
near(costs(d, 0, 1.1)[["logScore"]], -0.01, 0.0025)
near(costs(d, 0, 1.1)[["new.cover"]], 0.97, 0.005)
near(costs(d, 0.14, 1)[["logScore"]], -0.01, 0.0005)
near(costs(d, 0, 0.8)[["logScore"]], -0.06, 0.003)
# no tenths where the noise is constant
holds(!any(grepl("[.]t[0-9]", names(costs(d, 0, 1)))))
# twice too large and half as large are the same error of log s
near(costs(d, 0, 2)[["sd.rmse"]], log(2))
near(costs(d, 0, 0.5)[["sd.rmse"]], log(2))
near(costs(d, 0, 0.5)[["sd.bias"]], -log(2))

# by tenths of the true noise: one sd of 1 covers what a normal of each sd has
# within 1.96
sds <- rep(c(0.5, 2), each = 2000L)
d <- list(yNew = sds * y, fNew = 0 * y, sNew = sds)
m <- costs(d, 0, 1)
near(m[["new.cover.t01"]], 2 * pnorm(2 * qnorm(0.975)) - 1)
near(m[["new.cover.t10"]], 2 * pnorm(qnorm(0.975) / 2) - 1)
near(m[["sd.bias.t01"]], log(2))
near(m[["sd.bias.t10"]], -log(2))

# draws: the summaries by hand, and the part of a fit's error that is the run's
# own, of 4 chains whose means differ with sd 1
f <- withSeed(3L, array(rnorm(4 * 50 * 400, 0, 1e-3), c(4L, 50L, 400L)))
f <- f +
  rep(withSeed(4L, rnorm(1600L)), each = 50L)[
    as.vector(aperm(array(seq_len(80000L), c(50L, 4L, 400L)), c(2L, 1L, 3L)))
  ]
near(runVariance(f), 0.25, 0.03)
near(mean(apply(f, 3L, mean)^2), 0.25, 0.05)
holds(is.na(runVariance(f[1L, , , drop = FALSE])))
d <- list(yNew = rep(0, 400L), fNew = rep(0, 400L), sNew = rep(1, 400L))
r <- scoreNoise(d, list(f = f, s = exp(f)))$metrics
near(r[["f.chain.var"]], runVariance(f))
near(r[["sd.chain.var"]], runVariance(f))
near(r[["rmse"]], sqrt(mean(apply(f, 3L, mean)^2)))
near(length(notFinite(r)), 0)
near(length(notFinite(c(r, f.chain.var = NA))), 0)

# R-hat and effective draws read at some of the rows: they are those of these rows,
# and all else is the same to the last bit. The rows are the data set's, whatever
# the version, and all of them where there are no more than 250.
rows <- chainRows(400L, 11L)
holds(length(rows) == 250L && !is.unsorted(rows, strictly = TRUE))
holds(rows[1L] >= 1L && rows[250L] <= 400L)
holds(identical(rows, chainRows(400L, 11L)))
holds(!identical(rows, chainRows(400L, 12L)))
holds(identical(chainRows(181L, 11L), 1:181))
whole <- scoreNoise(d, list(f = f, s = exp(f)))
some <- scoreNoise(d, list(f = f, s = exp(f)), rows)
holds(identical(some$rows$new, whole$rows$new))
# the variance that comes from the length of the run is of every row
ofChains <- function(names) isChainMetric(names) & !endsWith(names, "chain.var")
of <- ofChains(names(whole$metrics))
near(sum(of), 14)
holds(identical(some$metrics[!of], whole$metrics[!of]))
holds(identical(names(some$metrics), names(whole$metrics)))
for (kind in c("f", "sd")) {
  holds(identical(some$rows$chains[[kind]], whole$rows$chains[[kind]][rows, ]))
}
near(some$metrics[["f.worst.rhat"]], max(whole$rows$chains$f[rows, 1L]))
holds(identical(some$rows$chains$row, rows))
real <- list(yNew = d$yNew, low = d$yNew - 1, high = d$yNew + 1, sdTrain = 1)
whole <- scoreNoise(real, list(f = f, s = exp(f)))
some <- scoreNoise(real, list(f = f, s = exp(f)), rows)
of <- ofChains(names(whole$metrics))
holds(identical(some$metrics[!of], whole$metrics[!of]))
holds(identical(some$rows$new, whole$rows$new))

# a real set: what a value stands for has the chance of its interval, at a ceiling
# that of all above, and 2 rows of one value do not add up without end
d <- list(
  yNew = c(1, 5),
  low = c(0.5, 4.5),
  high = c(1.5, Inf),
  sdTrain = 2
)
r <- scoreNoise(
  d,
  list(f = array(0, c(2L, 1L, 2L)), s = array(2, c(2L, 1L, 2L)))
)$metrics
chances <- c(diff(pnorm(c(0.25, 0.75))), 1 - pnorm(2.25))
near(r[["logScore"]], mean(log(chances)))
near(r[["y.rmse"]], sqrt(13))
near(r[["new.cover"]], 0.5)
near(r[["new.width"]], 2 * qnorm(0.975))
near(r[["tested"]], 2)
tiny <- list(f = array(1, c(2L, 1L, 2L)), s = array(1e-12, c(2L, 1L, 2L)))
d$yNew <- c(1, 1)
d$low <- d$yNew - 0.5
d$high <- d$yNew + 0.5
near(scoreNoise(d, tiny)$metrics[["logScore"]], 0)

# one normal: t's interval of the mean, chi-squared's of the sd, 1.96 sds for y
d <- problemData("both", quick, 1L)
r <- fitOneNormal(d, list(), 1L, 1)
known <- t.test(d$y)$conf.int
near(unlist(r$ends$f[1L, c("lo", "hi")]), known, 1e-8)
v <- sd(d$y)
near(
  exp(unlist(r$ends$sd[1L, c("lo", "hi")])),
  v * sqrt(499 / qchisq(c(0.975, 0.025), 499))
)
s <- scoreNoise(d, r)
near(s$rows$new$forecast.lo[1L], mean(d$y) - qnorm(0.975) * v)
# the truth has no error, a log score of 0 and a coverage of .95 in every tenth
s <- scoreNoise(d, fitTruth(d, list(), 1L, 1))$metrics
near(s[c("rmse", "sd.rmse", "logScore")], c(0, 0, 0), 1e-9)
near(s[startsWith(names(s), "new.cover")], rep(0.95, 11L), 1e-9)

## -------------------------------------------------------------- the real sets

lines <- noiseLines()
near(c(nrow(lines), sum(lines$verdict == "in")), c(47, 13))
holds(!anyNA(lines[lines$verdict == "out", c("clause", "reason")]))
ran <- lines[lines$verdict == "in", ]
holds(setequal(ran$line, names(noiseRecipes)))
holds(!anyNA(ran[c("name", "unit", preparedColumns)]))
holds(all(paste0("openml-", ran$line) %in% sourceTable()$set))
near(usualSets(full)[realNoise()], ifelse(ran$rows < 2500, 30, 10))
near(max(realFacts(realNoise())$rows), 5000)
near(max(realFacts(realNoise("real"))$rows), 2500)

# what is recorded: half a unit to either side; dollars under a log, a ceiling and
# a floor; votes under a log
r <- halfUnit(0.01)(2, NULL)
near(c(r$low, r$high), c(1.995, 2.005))
r <- censusHomes(log(c(100000, 500000, 500001, 14999, 15000)))
near(exp(r$low), c(99950, 499950, 499950, 0, 14950), 1e-6)
near(exp(r$high)[-(2:3)], c(100050, 14950, 15050), 1e-6)
holds(all(r$high[2:3] == Inf))
r <- countyVotes(log(200 / 1000), data.frame(pop = log(1000)))
near(1000 * exp(c(r$low, r$high)), c(199.5, 200.5))

# each file that is there is as noise-real.csv has it, and no unit is on both
# sides of a split
for (i in seq_len(nrow(ran))) {
  line <- ran$line[i]
  file <- file.path(suiteDir(), "data", paste0("openml-", line), "data.arff")
  if (!file.exists(file)) {
    cat("not tested, no file here:", ran$name[i], "\n")
    next
  }
  set <- preparedReal(line, noiseBook)
  holds(identical(preparedAs(set), paste(ran[i, preparedColumns])))
  holds(all(set$low < set$high))
  rows <- withSeed(1L, splitReal(set, noiseTraining))
  holds(length(rows$train) <= 5000L && length(rows$test) <= 2500L)
  holds(!any(set$unit[rows$train] %in% set$unit[rows$test]))
}

## --------------------------------------------------------------- the words

# made-up scores of a full study: `worse` has a higher error of f, covers less and
# forecasts worse; it failed three times in `nothing` and on concrete, and one
# normal, which stands in there, is better than any fit
settings <- c(simulatedNoise(), realNoise())
made <- withSeed(12L, {
  d <- expand.grid(
    rep = 1:12,
    arm = c("default", "again2", "worse", "constantNoise"),
    problem = settings,
    stringsAsFactors = FALSE
  )
  n <- nrow(d)
  worse <- d$arm == "worse"
  isReal <- d$problem %in% realNoise()
  rows <- c(`both-200` = 0.3, `both-5000` = -0.8)[d$problem]
  rows[is.na(rows)] <- 0
  d$length <- 1
  d$status <- "ok"
  d$data <- paste(d$problem, d$rep)
  d$package <- "dbarts"
  d$build <- d$caller <- "x"
  d$n <- 800
  d$tested <- 200
  d$cpu <- 2 + worse
  d$warnings <- 0L
  d$logScore <- -0.1 - 0.05 * worse + rnorm(n, 0, 0.005)
  d$rmse <- exp(rows - 1 + 0.3 * worse + rnorm(n, 0, 0.05))
  d$cover <- 0.95 - 0.1 * worse + rnorm(n, 0, 0.005)
  d$sd.rmse <- exp(rows - 1.5 + rnorm(n, 0, 0.05))
  d$sd.cover <- 0.95 + rnorm(n, 0, 0.005)
  d$bias <- d$width <- d$sd.width <- d$new.width <- 1
  d$new.cover <- d$crps <- d$y.rmse <- 0.95
  d[isReal, c("rmse", "cover", "sd.rmse", "sd.cover")] <- NA
  d
})
bad <- made$arm == "worse" &
  made$problem %in% c("nothing", "real-46917") &
  made$rep < 4L
normal <- made[bad, ]
normal$arm <- "oneNormal"
isReal <- normal$problem == "real-46917"
normal$rmse <- normal$sd.rmse <- ifelse(isReal, NA, 1e-8)
normal$cover <- normal$sd.cover <- ifelse(isReal, NA, 0.95)
normal$logScore <- 10
made$status[bad] <- "it broke"
made[bad, c("rmse", "cover", "sd.rmse", "sd.cover", "logScore")] <- NA

pairs <- countPairs(c("again2", "worse"))
means <- noiseMeans(simulatedNoise())
near(comparisonCount(simulatedNoise(), pairs[1L, ], noiseMeasures, means), 76)
# a quick study has no mean, and one that is cut has its own
few <- c("flat-weak", "both", "tied", "falling")
near(comparisonCount(few, pairs[1L, ], noiseMeasures, noiseMeans(few)), 20)
cut <- simulatedNoise(c("real", "both-5000"))
near(comparisonCount(cut, pairs[1L, ], noiseMeasures, noiseMeans(cut)), 76)

arms$again2 <- arms$again
arms$worse <- arm(args = list(n.trees = 1L), kinds = "noise")
would <- c(better = "a", worse = "b", mixed = "c", none = "d")
p <- noiseProtocol(
  c("again2", "worse"),
  hours = 40,
  would = c(would, several = "e"),
  page = "docs/x.md",
  yardsticks = TRUE
)
path <- tempfile(fileext = ".pdf")
text <- printed(
  d <- noiseReport(made, normal, "full", "made-up", p, path, earlier = "older")
)
near(nrow(d), 152)
holds(file.exists(path) && file.exists(sub("[.]pdf$", "-real.pdf", path)))
holds(says("Pairs: 2. Comparisons held together: 152."))
holds(says("Failed fits: 6 of 1296, scored as one normal"))
wordAt <- function(measure, setting) {
  d$word[d$arm == "worse" & d$measure == measure & d$setting == setting]
}
holds(wordAt("error", "one") == "worse" && wordAt("cover", "one") == "worse")
holds(wordAt("score", "one") == "worse" && wordAt("sdError", "one") == "none")
holds(wordAt("error", familyNames[["both"]]) == "worse")
# where a version failed no word is in its favor, though one normal scores best
holds(!any(d$word[d$arm == "worse" & d$setting == "nothing"] == "better"))
holds(all(d$word[d$arm == "again2"] == "none"))
# a loss is in the paragraph of the mean
holds(says(
  "over the four settings called both worse differed from the default"
))
holds(says("Over the 13 real outcomes"))
holds(says("at 500, one 1, 5 or 10 percent lower is worth"))
holds(says(".01 is what a noise sd wrong by 10 percent everywhere costs"))
holds(says("not compared with each other"))
holds(!any(c(d$arm, d$against) == "constantNoise"))
holds(says("constantNoise"))
# the guard: a word in favor is given only where both that finished has it too
row <- d[1:3, ]
row$word <- c("better", "better", "worse")
checked <- confirmWords(
  row,
  c("better", "none", "none"),
  rep(TRUE, 3L),
  rep(FALSE, 3L)
)
holds(identical(checked$word, c("better", "withheld", "worse")))
# rows a gain is worth: errors that fall as 1 / sqrt(rows)
known <- data.frame(
  arm = "default",
  problem = c("both-200", "both", "both-5000"),
  rmse = 1 / sqrt(c(200, 500, 5000)),
  sd.rmse = 1
)
worth <- rowsWorth(known)
near(worth$f$worth, 500 / c(0.99, 0.95, 0.9)^2, 1e-6)
holds(all(is.na(worth[["log s"]]$worth)))
holds(is.null(rowsWorth(known[-3L, ])))

# a pilot's half-widths by hand, and no score: 25 sets with differences of sd 1
z <- as.vector(scale(withSeed(5L, rnorm(25L))))
pilot <- data.frame(
  problem = "one",
  rep = rep(1:25, 2L),
  arm = rep(c("default", "again"), each = 25L),
  status = "ok",
  rmse = 0.7123 * exp(c(rep(0, 25L), 0.1 * z)),
  cover = 0.95,
  sd.rmse = 0.8123,
  sd.cover = 0.95,
  logScore = c(rep(0, 25L), 0.02 * z)
)
text <- printed(lines <- pilotReport(pilot))
half <- qt(1 - 0.025 / 76, 99) / 10
near(as.numeric(lines[[1L]][3L]), 100 * (exp(0.1 * half) - 1), 0.05)
near(as.numeric(lines[[1L]][7L]), 0.02 * half, 1e-4)
holds(!says("0.71") && !says("0.81") && !says(" again "))
# half-widths of 3.5 percent and .007 are narrow enough, twice the second is not
holds(lines[[1L]][8L] == "")
pilot$logScore <- 2 * pilot$logScore
text <- printed(lines <- pilotReport(pilot))
holds(lines[[1L]][8L] == "200")

## -------------------------------------------------- a study and its versions

one <- function(...) noiseProtocol(..., hours = 1, page = "x")
holds(identical(p$list, noiseList) && !isCountProtocol(p))
near(length(p$arms$worse), 27)
holds(setequal(p$arms$truth, simulatedNoise()))
# the additive model is left out on the one real set where it takes hours
holds(identical(setdiff(p$arms$worse, p$arms$additiveNoise), "real-46961"))
refused(one("truth", would = would), "no candidates for the noise list: truth")
refused(one("rate", would = would), "no candidates for the noise list")
refused(one("worse", would = would, cut = "both-5000"), "cuts the real")
p <- one("worse", would = would, cut = c("real", "both-5000"))
holds(all(c("both-2500", "real2.5k-46942") %in% p$arms$worse))
short <- one("worse", would = would, cut = "real", yardsticks = TRUE)$arms
holds(identical(setdiff(short$worse, short$additiveNoise), "real2.5k-46961"))
protocols$made <- p
jobs <- protocolJobs(NULL, "made", 2L)
near(sum(jobs$problem == "both-2500"), 200)
near(range(jobs$rep[jobs$problem == "both-2500"]), c(101, 200))

# every way a version is named reaches the fit
versions <- list(
  forest = list(
    variance = quote(varianceForest(n.trees = 5L, base = 0.5, power = 1))
  ),
  oneSd = list(variance = FALSE),
  priors = list(
    k = quote(chi(3, 1)),
    family = quote(gaussian(sigma = chisq(10, 0.5)))
  ),
  mean = list(
    formula = quote(outcome. ~ forest(., n.trees = 9L, n.perturb.cuts = 5L))
  ),
  moves = list(
    control = quote(dbarts::dbartsControl(
      proposal.probs = c(birth_death = 1, change = 0, swap = 0)
    ))
  )
)
d <- problemData("flat-200", full, 1L)
short <- list(n.samples = 20L, n.burn = 20L, n.chains = 2L)
usual <- fitNoise(d, short, 1L, 1)
holds(identical(dim(usual$f), c(2L, 20L, 1000L)))
holds(identical(dim(usual$f), dim(usual$s)))
holds(identical(usual, fitNoise(d, short, 1L, 1)))
for (name in names(versions)) {
  r <- fitNoise(d, c(short, versions[[name]]), 1L, 1)
  holds(identical(dim(r$s), dim(usual$s)) && !identical(r, usual))
  constant <- all(r$s == as.vector(r$s[,, 1L]))
  holds(constant == (name == "oneSd"))
}
refused(fitNoise(d, list(no.such = 1), 1L, 1), "no.such")

# the versions of the study of the noise's prior: what a chisq() prior split over 40
# trees says of log s, by the trees' own df and the digamma and trigamma functions
near(length(noisePriorArms), 29)
priorOf <- function(a) {
  prior <- a$args$family$sigma
  df <- prior[[2L]]
  each <- 2 / (1 - (1 - 2 / df)^(1 / 40))
  scale <- log(qchisq(1 - prior[[3L]], df) / df)
  c(
    exp((scale + 40 * (log(each / 2) - digamma(each / 2))) / 2),
    sqrt(40 * trigamma(each / 2)) / 2
  )
}
centers <- c(lm26 = 0.26, lm58 = 0.58, lm100 = 1, sdy = 1)
for (name in grep("^spread", names(noisePriorArms), value = TRUE)) {
  parts <- strsplit(sub("spread", "", name), "-")[[1L]]
  stated <- c(centers[[parts[2L]]], as.numeric(parts[1L]) / 100)
  near(priorOf(noisePriorArms[[name]]), stated, 0.006)
  onSdY <- !is.null(noisePriorArms[[name]]$args$sigest)
  holds(onSdY == (parts[2L] == "sdy"))
}
near(noiseQuant(3, 0.579393), 0.9, 1e-5)
# the control has today's prior and starts at the sd of y
modelOf <- function(name) {
  data <- d$x
  data$outcome. <- d$y
  args <- arms[[name]]$args
  args <- c(args, list(variance = TRUE, samplerOnly = TRUE, verbose = FALSE))
  sampler <- eval(as.call(c(
    quote(dbarts::bart),
    quote(outcome. ~ .),
    quote(data),
    args
  )))
  prior <- sampler$model@resid.prior
  scale <- sampler$data@sigma^2 * qchisq(1 - prior@quantile, prior@df)
  c(sampler$data@sigma, prior@df, scale)
}
usual <- modelOf("default")
other <- modelOf("default-from-sdy")
near(other[1L], sd(d$y))
holds(abs(usual[1L] - other[1L]) > 0.001)
near(other[-1L], usual[-1L], 1e-8)

# the runner, on short fits: a question's log line, a failed fit given one normal,
# the report, and none while a fit is missing
suite <- Sys.getenv("DBARTS_EVALUATION_DIR")
made <- tempfile("noise")
dir.create(made)
Sys.setenv(DBARTS_EVALUATION_DIR = made)
logPath <- function() file.path(made, "log.csv")
resultsPath <- function(size) file.path(made, paste0(size, ".csv.gz"))
utils::write.csv(
  utils::read.csv(file.path(harnessDir(), "log.csv"))[0L, ],
  logPath(),
  row.names = FALSE
)
option <- function(...) {
  given <- c(...)
  function(name, default = "") {
    if (name %in% names(given)) given[[name]] else default
  }
}
arms$default <- arm(args = short)
arms$again <- arm(args = short, stream = 1L)
arms$small <- arm(args = c(short, versions$forest), kinds = "noise")
arms$broken <- arm(args = list(n.trees = -1L), kinds = "noise")
noiseProblems <- lapply(noiseProblems, function(p) {
  p$reps[] <- 0L
  p
})
noiseProblems$`flat-200`$reps[] <- 2L
noiseProblems$steps$reps[] <- 2L
study <- function(size, ...) {
  asked <- option(size = size, question = "small", processes = "1", ...)
  printed(runAction(asked))
}
refused(study(quick, block = "2"), "the noise list fixes block")
text <- study(quick, arms = "default,small,broken", reps = "1")
holds(says("6 fits, 0 already there") && says("2 failed"))
asked <- option(size = quick, question = "small")
refused(reportAction(asked), "nothing is compared before every fit is in")
text <- study(quick, arms = "default,small,broken")
stored <- readResults(quick)
holds(all(table(stored$arm)[c("broken", "oneNormal", "small")] == 4L))
holds(all(is.finite(stored$f.chain.var[stored$arm == "small"])))
# a cut file is not taken for one without a fit
holds(file.rename(resultsPath(quick), cutPath(quick)))
refused(reportAction(asked), "reads the whole file of results")
holds(file.rename(cutPath(quick), resultsPath(quick)))
# two versions of a data set have their chains read at the same rows, and another
# data set at others
readAt <- function(arm, rep) {
  readRDS(fitPath(quick, "steps", arm, rep))$rows$chains$row
}
holds(identical(readAt("small", 1L), readAt("default", 1L)))
holds(length(readAt("small", 1L)) == 250L)
holds(!identical(readAt("small", 1L), readAt("small", 2L)))
text <- printed(reportAction(asked))
holds(says("Pairs: 2. Comparisons held together: 20."))
holds(says("broken  2 of 2") && says("scored as one normal"))
holds(all(readLog()$block == "1") && nrow(readLog()) == 2L)
pilotSize <- noiseSizes[["pilot"]]
text <- study(pilotSize)
holds(says("8 fits, 0 already there"))
text <- printed(reportAction(option(size = pilotSize, question = "small")))
holds(says("the default against itself on another seed"))
holds(says("Half-widths that 100 sets would give, held together over"))
timingSize <- noiseSizes[["timing"]]
text <- study(timingSize)
text <- printed(reportAction(option(size = timingSize, question = "small")))
holds(says("core-hours for the full study's simulated fits, one version"))
Sys.setenv(DBARTS_EVALUATION_DIR = suite)
