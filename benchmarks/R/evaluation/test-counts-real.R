# Tests of the real sets of the count list, sourced by test-counts.R while its
# made-up store and log stand: the list, the preparation, the splits, what is
# said over sources and outcomes, and the runner, on made-up data. The files
# themselves are read where they are there. No outcome's size is printed.

## --------------------------------------------------------------- the list

lines <- realLines()
near(c(nrow(lines), sum(lines$verdict == "in")), c(128, 95))
holds(all(nzchar(lines$clause[lines$verdict == "out"])))
holds(!anyNA(lines$source[lines$verdict == "in"]))
near(length(unique(lines$source[lines$verdict == "in"])), 73)
ran <- lines[lines$verdict == "in", ]
holds(setequal(ran$line, names(realRecipes)))
holds(!anyNA(ran[c("rows", "predictors", "checksum", "also")]))
holds(all(ran$source %in% ran$line) && anyDuplicated(ran$name) == 0L)
# a mark still open counts as yes
raw <- utils::read.csv(file.path(harnessDir(), "counts-real.csv"))
holds(all(lines$marked[raw$marked == "open"]))
# in the list under their own names: 30 splits below 2,500 rows, else 10
facts <- realFacts(realSettings())
near(nrow(facts), nrow(ran))
splits <- usualSets(full)[paste0("real-", ran$line)]
near(splits, ifelse(ran$rows < 2500, 30, 10))
near(sum(usualSets(quick)[realNames()]), 0)
near(trainingRows(c(625, 624, 2499, 20000)), c(500, 499, 1999, 10000))
# the cut to 5,000 changes the names of the longer ones alone
cut <- realSettings("real")
changed <- cut != realSettings()
near(vapply(cut[changed], countRowsOf, 0), rep(5000, sum(changed)))
holds(all(facts$rows[match(realSettings()[changed], facts$setting)] > 5000))
# a plain fetch leaves the real sets out
sources <- sourceTable()
holds(all(realSources %in% sources$set))
holds(all(changingSources %in% realSources))
# a fetch goes on past a file that is another one now and one that is gone, and
# names both at the end
dir <- tempfile("fetched")
dir.create(dir)
writeLines("right", file.path(dir, "right.csv"))
writeLines("other", file.path(dir, "other.csv"))
keepSuite <- Sys.getenv("DBARTS_EVALUATION_DIR")
keepTable <- sourceTable
keepPackage <- acicPackage
Sys.setenv(DBARTS_EVALUATION_DIR = file.path(dir, "suite"))
files <- c("other.csv", "gone.csv", "right.csv")
sourceTable <- function() {
  data.frame(
    set = c("cms", "cms", "uci"),
    file = files,
    url = paste0("file://", file.path(dir, files)),
    sha256 = sha256Of(file.path(dir, "right.csv"))
  )
}
acicPackage <- function() NULL
text <- printed(refused(fetchSources(TRUE), "^2 files are not the suite's"))
holds(says("1 of 3 files are the suite's"))
holds(says("sha256 mismatch for data/cms/other.csv"))
holds(says("the suite needs the copy of 2026-12-28"))
holds(says("no cms/gone.csv"))
# a file that could not be had is no sign that it changed
changed <- function(set, file) {
  tryCatch(sourceFile(set, file), otherFile = function(e) e$changed)
}
holds(changed("cms", "other.csv") && !changed("cms", "gone.csv"))
# and the half that came is not left behind
part <- file.path(dir, "gone.csv.part")
writeLines("half", part)
url <- paste0("file://", file.path(dir, "gone.csv"))
refused(download("cms", "gone.csv", url, part), "^no cms/gone.csv")
holds(!file.exists(part))
# once the dated copies are published, the changing files come from there
datedCopies <- paste0("file://", file.path(dir, "copies"))
dir.create(file.path(dir, "copies", "cms"), recursive = TRUE)
holds(file.copy(
  file.path(dir, "right.csv"),
  file.path(dir, "copies", "cms", "gone.csv")
))
holds(basename(sourceFile("cms", "gone.csv")) == "gone.csv")
datedCopies <- ""
sourceTable <- keepTable
acicPackage <- keepPackage
Sys.setenv(DBARTS_EVALUATION_DIR = keepSuite)

## -------------------------------------------------------- the preparation

d <- realSet(
  data.frame(
    day = c("2020-01-02", "2020-01-05", "", "2020-02-01", "2020-01-02", "x"),
    us = c(paste0("1/", 1:4, "/2020"), "1/4/2020", "1/9/2020"),
    long = c(rep("March 1, 2020", 3L), rep("March 2, 2020", 3L)),
    text = letters[1:6],
    kind = c("b", "a", " b", "", "c", "z"),
    same = "u",
    yes = c(TRUE, FALSE, NA, TRUE, TRUE, TRUE),
    number = c(1, NA, 3, 4, 5, 6)
  )[1:6, ],
  c(0, 3, 1, NA, 2, 7),
  c(1, 2, 1, 1, 0.5, 0),
  c("p", "p", NA, "q", "", "p")
)
s <- prepareReal(d)
# rows 4, without an outcome, and 6, without exposure, go
near(s$y, c(0, 3, 1, 2))
near(exp(s$offset), c(1, 2, 1, 0.5))
# dates are days, of the rows left: "x" was in one that went
near(diff(s$x$us), c(1, 1, 1))
holds(is.numeric(s$x$day) && is.na(s$x$day[3L]))
near(s$x$day[2L] - s$x$day[1L], 3)
near(s$x$long[4L] - s$x$long[1L], 1)
# text that never recurs goes, and a column of one value
holds(identical(names(s$x), c("day", "us", "long", "kind", "yes", "number")))
holds(identical(levels(s$x$kind), c("a", "b", "c")))
holds(identical(s$x$yes, c(1L, 0L, NA, 1L)))
holds(is.na(s$x$number[2L]))
# a row without a unit's name is one of its own
near(s$unit, c(1, 1, 2, 3))
refused(prepareReal(realSet(data.frame(a = 1:2), c(1, 1.5))), "not a count")
refused(prepareReal(realSet(data.frame(a = 1:2), c(1, -1))), "not a count")
refused(prepareReal(realSet(data.frame(a = c(1, 1)), 1:2)), "no predictor")
# what a publisher writes in place of a number is missing
holds(identical(asNumber(c("1,234", "Not Available")), c(1234, NA)))

## -------------------------------------------------------------- the splits

made20 <- function(n, unit = NULL, y = rep(1:5, length.out = n)) {
  list(x = data.frame(a = seq_len(n), b = 1), y = y, unit = unit)
}
r <- withSeed(1L, splitReal(made20(101L)))
near(lengths(r), c(80, 21))
near(sort(unlist(r)), 1:101)
r <- withSeed(1L, splitReal(made20(40000L)))
near(lengths(r), c(10000, 2500))
near(length(intersect(r$train, r$test)), 0)
near(length(withSeed(1L, splitReal(made20(40000L), 5000L))$train), 5000)
# units stay whole, and are drawn until they hold a fifth
unit <- rep(1:30, times = rep(c(1L, 4L, 10L), 10L))
for (seed in 1:20) {
  r <- withSeed(seed, splitReal(made20(150L, unit)))
  near(length(intersect(unit[r$train], unit[r$test])), 0)
  holds(length(r$test) >= 30L && length(r$test) < 40L)
  near(length(r$train) + length(r$test), 150)
}
# a missing test value is filled where no training value is missing
train <- data.frame(
  a = c(1, 2, 9),
  b = c(NA, 2, 3),
  k = factor(c("u", "v", "v"), c("t", "u", "v"))
)
test <- data.frame(a = c(NA, 4), b = NA_real_, k = factor(NA, c("t", "u", "v")))
filled <- filledTest(train, test)
near(filled$a, c(2, 4))
holds(all(is.na(filled$b)))
holds(all(filled$k == "v") && nlevels(filled$k) == 3L)

# a made-up set in the place of line 97: a split is the same for every version,
# another for another repetition, and the runner's data are its rows
held <- withSeed(5L, {
  x <- data.frame(a = runif(200L), b = rnorm(200L))
  list(x = x, y = rnbinom(200L, size = 2, mu = 5 * exp(x$a)), offset = NULL)
})
realHeld[["97"]] <- held
one <- problemData("real-97", full, 1L)
holds(identical(one, problemData("real-97", full, 1L)))
holds(!identical(one$x, problemData("real-97", full, 2L)$x))
near(c(nrow(one$x), nrow(one$xNew)), c(160, 40))
holds(is.null(one$fNew) && one$kind == "counts")

# before anything is fitted a split without a training count above 0 stops the
# run, which leaves no trace
none <- held
none$y <- c(1, numeric(199L))
realHeld[["97"]] <- none
jobs <- data.frame(problem = "real-97", rep = 1:30)
refused(checkSplits(full, jobs), "nothing was fitted: every training count")
none$y <- c(rep(1, 100L), numeric(100L))
realHeld[["97"]] <- none
checkSplits(full, jobs)
checks <- checks + 1L

## -------------------------------------------------------------- the scores

# on real counts the forecast alone is scored
draws <- list(
  f = array(log(5), c(2L, 10L, 40L)),
  shape = array(2, c(2L, 10L, 1L)),
  chains = TRUE
)
s <- scoreCounts(one, draws, 1L)
expected <- mean(dnbinom(one$yNew, size = 2, mu = 5, log = TRUE))
near(s$metrics[["logScore"]], expected)
near(s$metrics[["tested"]], 40)
holds(!any(c("rmse", "divergence", "invShape.bias") %in% names(s$metrics)))
holds(length(notFinite(s$metrics)) == 0L)

## ------------------------------------------------------------- the sources

# Nadeau and Bengio: the variance over 4 splits times (1/4 + test / training)
e <- splitsOver(c(1, 2, 3, 6), 0.25, 0.995)
near(e[["error"]], sd(c(1, 2, 3, 6)) * sqrt(1 / 4 + 1 / 4))
near(e[["hi"]], 3 + qt(0.995, 3) * e[["error"]])

# signed ranks: the middle of the pairwise means; a few values give no interval
x <- c(1, 2, 4, 8, 16, 32, 64, 100)
pairwise <- outer(x, x, "+") / 2
near(
  signedRanks(x, 0.975)[["estimate"]],
  median(pairwise[lower.tri(pairwise, TRUE)])
)
near(
  signedRanks(x, 0.975)[c("lo", "hi")],
  wilcox.test(x, conf.int = TRUE)$conf.int
)
holds(is.infinite(signedRanks(c(1, 2, 4), 0.975)[["lo"]]))
holds(is.na(signedRanks(c(0, 0, 0), 0.975)[["lo"]]))
near(
  resampledMean(x, 0.975)[["lo"]],
  quantile(
    resampled(8L, function(i) mean(x[i]), 10000L),
    0.025,
    names = FALSE
  )
)

# outcomes that share rows are averaged first
six <- data.frame(
  setting = letters[1:6],
  source = c(1, 1, 2, 3, 4, 5),
  estimate = c(1, 3, 4, 6, 10, 20),
  larger = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE),
  marked = c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE)
)
s <- compareSources(six, 0.975)
of <- function(name) s[s$setting == name, ]
near(of("mean")$estimate, 4)
near(of("mean")$sets, 3)
near(of("mean")$hi, 4 + qt(0.975, 2) * sd(c(2, 4, 6)) / sqrt(3))
near(of("unmarked")$estimate, 2.5)
near(of("smaller")$estimate, 15)
near(of("ranks")$estimate, 4)

# one loss in every source is a loss
six$estimate <- -0.01
six$source <- 1:6
six$larger <- TRUE
s <- compareSources(six, 0.975)
holds(all(s$word[s$setting %in% c("mean", "ranks", "resampled")] == "worse"))
near(s$hi[s$setting == "mean"], -0.01)
six$estimate <- 0
holds(all(compareSources(six, 0.975)$word == "none"))

# the facts of made-up outcomes, on both sides of 500 rows in one source
old <- countProblems
countProblems$`real-97`$source <- countProblems$`real-13`$source
refused(realFacts(c("real-97", "real-13")), "both sides of 500 rows")
countProblems <- old

## -------------------------------------------------------------- the report

# A made-up study of eight outcomes from seven sources: one version like the
# default and one worse on every larger outcome, by a margin that differs.
outcomes <- paste0("real-", c(20, 13, 118, 119, 57, 4, 30, 44))
realStudy <- withSeed(21L, {
  rows <- expand.grid(
    rep = 1:10,
    arm = c("default", "again", "worse"),
    problem = outcomes
  )
  rows[] <- lapply(rows, function(v) if (is.factor(v)) as.character(v) else v)
  shared <- rnorm(80L)[match(
    paste(rows$problem, rows$rep),
    unique(paste(rows$problem, rows$rep))
  )]
  loss <- c(0.05, 0.06, 0.07, 0.05, 0.06, 0, 0.04, 0.05)
  loss <- loss[match(rows$problem, outcomes)] * (rows$arm == "worse")
  data.frame(
    rows,
    length = 1,
    status = "ok",
    data = paste(rows$problem, rows$rep),
    package = "dbarts",
    build = "x",
    caller = "y",
    n = 800,
    tested = 200,
    logScore = -2 + shared - loss + rnorm(240L, 0, 0.002),
    crps = 1,
    count.cover = 0.95,
    f.missed = 0.25,
    f.chain.rhat = 1.01,
    f.chain.bulk = 500,
    f.chain.tail = 600,
    f.worst.rhat = 1.1,
    f.worst.bulk = 90,
    f.worst.tail = 80,
    cpu = 10
  )
})
found <- realFacts(outcomes)
pairs <- countPairs(c("again", "worse"))
r <- compareReal(realStudy, pairs, found)
worse <- r[[2L]]
near(nrow(worse$outcomes), 8)
holds(!is.unsorted(worse$outcomes$rows))
ex <- worse$outcomes[worse$outcomes$setting == "real-13", ]
v <- realStudy[realStudy$problem == "real-13", ]
v <- v$logScore[v$arm == "worse"] - v$logScore[v$arm == "default"]
# two pairs of eight outcomes are held together
near(ex$hi, splitsOver(v, 0.25, 1 - 0.025 / 16)[["hi"]])
lead <- worse$sources[worse$sources$setting == "mean", ]
near(lead$sets, length(unique(found$source[found$larger])))
bySource <- tapply(worse$outcomes$estimate, worse$outcomes$source, mean)
larger <- unique(found$source[found$larger])
near(lead$estimate, mean(bySource[as.character(larger)]))
near(
  lead$hi,
  meanOver(bySource[as.character(larger)], at = 1 - 0.025 / 2)[["hi"]]
)
holds(lead$word == "worse")

text <- paste(realText(worse), collapse = " ")
holds(says(
  "real sources with 500 training rows or more, worse's log score was"
))
holds(says("worse than the default's on average"))
# six sources give no interval of ranks at 97.5 percent, and one no spread
holds(says("would have had another word"))
holds(says(paste("worse did worse on", sum(worse$outcomes$word == "worse"))))
holds(says(countProblems$`real-13`$label))
holds(says("On the other one no difference was detected"))
text <- paste(realText(r[[1L]]), collapse = " ")
holds(says("no difference between again's log score and the default's was"))
holds(!says("again did worse"))

# with results beside the mean that have its word
alike <- worse
alike$sources$word <- "worse"
text <- paste(realText(alike), collapse = " ")
holds(says("The four results beside it agree."))
alike$sources$word[alike$sources$setting == "smaller"] <- "none"
text <- paste(realText(alike), collapse = " ")
holds(says(paste(
  "Of the four results beside it, one would have had another word: the mean of",
  "the smaller sources: no difference detected"
)))

# the whole report: the simulated part is what it was, and the real one after it
whole <- bindRows(list(q, realStudy))
alone <- report(q, NULL, "quick", "made-up")
text <- report(whole, NULL, "quick", "made-up")
holds(says("Comparisons held together: 28."))
holds(says("of the 8 real outcomes were used in a study before this list"))
first <- function(t) sub("\n\nWhile.*$", "", sub("^.*What was found\n", "", t))
holds(startsWith(first(text), substr(first(alone), 1L, 400L)))
at <- vapply(
  c(
    "\nWhat was found",
    "Over the 6 real sources",
    "\nThe settings",
    "\nReal outcomes: log score",
    "\nworse less default, each outcome",
    "\nEffects",
    "On the real sets, secondary"
  ),
  function(s) regexpr(s, text, fixed = TRUE)[1L],
  0L
)
holds(all(at > 0L) && !is.unsorted(at))
path <- tempfile(fileext = ".pdf")
invisible(report(whole, NULL, "quick", "made-up", path = path))
holds(file.size(sub("[.]pdf$", "-real.pdf", path)) > 0)

# a failed fit has the constant rate's score, and beside it stands what both
# finished
f <- whole
failed <- f$arm == "worse" & f$problem == "real-13" & f$rep <= 3L
f$status[failed] <- "it broke"
f[failed, c("logScore", "crps", "count.cover", "n", "tested", "cpu")] <- NA
rates <- whole[failed, ]
rates$arm <- "rate"
rates$logScore <- -5
text <- report(f, rates, "quick", "made-up")
holds(says("Real outcomes where both finished"))
holds(says("it broke"))
filled <- standInRates(f, rates)
near(filled$logScore[failed], rep(-5, 3))
near(c(filled$n[failed], filled$tested[failed]), rep(c(800, 200), each = 3L))

# but a constant rate that would make the failing version better does not: the
# word of the mean, of the results beside it and of the outcome is withheld
f <- whole
failed <- f$arm == "again" & f$problem %in% outcomes & f$rep <= 9L
f$status[failed] <- "it broke"
rates <- whole[failed, ]
rates$arm <- "rate"
rates$logScore <- 5
text <- report(f, rates, "quick", "made-up")
holds(says(paste(
  "No word is given on the difference in log score in the mean over the larger",
  "real sources, where failed fits would have helped a version."
)))
holds(says("words differ on the mean (better; no difference detected)."))
holds(!says("again did better on"))
holds(says("apart from these: means over sources, 2; real outcomes, 16."))

# a split in which a version gave a count a probability of 0 is told of
f <- whole
f$zeros <- as.numeric(f$problem == "real-13" & f$arm == "default" & f$rep < 3L)
text <- report(f, NULL, "quick", "made-up")
holds(says(
  "again gave a count a probability of 0 in 0 of 80 splits, the default in 2 of 80."
))
holds(!says("of 100 data sets, the default"))

# what the list notes of an outcome stands under its table
noted <- worse
noted$outcomes$note[noted$outcomes$setting == "real-13"] <- "two chains"
text <- printed(realTables(list(noted)))
holds(says(paste0(countProblems$`real-13`$label, ": two chains.")))
holds(grepl("74 percent of the rows", countProblems$`real-42`$note))

## -------------------------------------------------------------- the runner

# two splits of the made-up set, by the runner, beside a simulated setting: the
# simulated fits start first, the log says that the real sets were read, and the
# report of the timing names no outcome
realHeld[["97"]] <- held
countProblems <- lapply(countProblems, function(p) {
  p$reps[] <- 0L
  p
})
countProblems$`few-0.2-0.3`$reps[quick] <- 2L
countProblems$`real-97`$reps[quick] <- 2L
ran <- NULL
keepJobs <- runJobs
runJobs <- function(size, jobs, processes) {
  ran <<- c(ran, jobs$problem)
  keepJobs(size, jobs, processes)
}
text <- printed(runCounts(
  option(question = "real", processes = "1", arms = "small,broken,default"),
  quick
))
holds(says("12 fits, 0 already there") && says("4 failed"))
holds(!is.unsorted(ran[1:12] == "real-97"))
log <- readLog()
holds(log$real[log$question == "real"] == "yes")
holds(identical(setdiff(earlierReal(log), "x"), "real"))
stored <- readResults(quick)
stored <- stored[stored$problem == "real-97", ]
near(stored$tested[stored$status == "ok"], rep(40, 6L))
holds(all(is.finite(stored$logScore[stored$arm == "rate"])))
text <- printed(reportCounts(option(question = "real"), quick))
holds(says("Earlier studies that used the real sets: none"))
holds(says("No real source has 500 training rows or more."))
holds(says("Over the grid") || says("few (0.2, 0.3)"))
# an outcome whose file has changed at its address is left out by the run, which
# says so, and the report is of the others under a heading that says so
countProblems$`real-3`$reps[quick] <- 2L
asked <- option(question = "lost", processes = "1", problems = "real")
changed <- file.path(suiteDir(), "data", "airbnb", "listings.csv.gz")
dir.create(dirname(changed), recursive = TRUE)
writeLines("another day's", changed)
text <- printed(runCounts(asked, quick))
holds(says("Left out, since a file is not the suite's copy:"))
holds(says(paste0(countProblems$`real-3`$label, ": sha256 mismatch for data/")))
holds(says("4 fits, 0 already there"))
refused(
  reportCounts(option(question = "lost"), quick),
  "8 of 12 are missing, of few-0[.]2-0[.]3 [(]4[)], real-3 [(]4[)]$"
)
runCounts(option(question = "lost", processes = "1"), quick)
text <- printed(reportCounts(option(question = "lost"), quick))
holds(says("WITHOUT 1 OF THE STUDY'S 2 REAL OUTCOMES"))
holds(says("sha256 mismatch for data/airbnb/listings.csv.gz"))
holds(says("1 of the study's 2 real outcomes are not in this"))
holds(!says("airbnb Chicago: reviews in a year  "))
# one whose address never changes stops both
countProblems$`real-2`$reps[quick] <- 2L
changed <- file.path(suiteDir(), "data/rdatasets/vcdExtra/AirCrash.csv")
dir.create(dirname(changed), recursive = TRUE)
writeLines("broken", changed)
refused(runCounts(asked, quick), "sha256 mismatch for data/rdatasets")
countProblems$`real-2`$reps[quick] <- 0L
countProblems$`real-3`$reps[quick] <- 0L

# a second run of a question whose split has no count stops before its log line
realHeld[["97"]] <- list(x = held$x, y = numeric(200L))
refused(
  runCounts(option(question = "zero", problems = "real-97"), quick),
  "nothing was fitted"
)
holds(!"zero" %in% readLog()$question)
runJobs <- keepJobs
countProblems <- keep

# a timing that stopped before its first table says so
asked <- log[1L, ]
asked$size <- countSizes[["timing"]]
utils::write.csv(rbind(readLog(), asked), logPath(), row.names = FALSE)
refused(
  reportCounts(option(question = asked$question), countSizes[["timing"]]),
  "no fit is in"
)

timed <- data.frame(
  problem = c("real-13", "real-107", "real-97", "motor"),
  arm = "default",
  status = c("ok", "ok", "failed", "ok"),
  cpu = c(200, 160, NA, 100),
  scoring = c(16, 20, NA, 8)
)
text <- printed(timingOfCounts(timed))
# 10 splits of 216 and of 180 seconds; at half the rows half of it
holds(says("1.1 core-hours for the full study's real sets, one version; about"))
holds(says("0.6 with at most 5,000 rows to train"))
holds(says("3.0 core-hours for the full study's simulated fits"))
holds(!says(countProblems$`real-13`$label))

## --------------------------------------------------------------- the files

# Every line whose files are there is what the list describes. None is fetched for
# a test.
Sys.setenv(DBARTS_EVALUATION_DIR = suite)
rm(list = ls(realHeld), envir = realHeld)
keepFile <- sourceFile
sourceFile <- function(set, file) {
  if (!file.exists(file.path(suiteDir(), "data", set, file))) {
    stop("not here")
  }
  keepFile(set, file)
}
lacking <- 0L
for (line in names(realRecipes)) {
  message <- tryCatch(
    {
      set <- preparedReal(line)
      ""
    },
    error = conditionMessage
  )
  if (message == "not here") {
    lacking <- lacking + 1L
    next
  }
  if (nzchar(message)) {
    stop("line ", line, ": ", message)
  }
  holds(is.null(set$offset) || all(is.finite(set$offset)))
  holds(all(vapply(set$x, function(v) is.numeric(v) || is.factor(v), NA)))
}
sourceFile <- keepFile
if (lacking > 0L) {
  cat("not tested, no files here:", lacking, "real outcomes\n")
}
