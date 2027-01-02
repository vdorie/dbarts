#!/usr/bin/env Rscript

# Tests of noise-prior-reading.R, on made-up results of the form of a full study: the
# columns and the spreads are those of the pilot, today's prior against itself, and
# versions are given gains and losses that are known. No fits.
#
#   Rscript test-noise-prior-reading.R [to=<directory for the made-up documents>]

harnessDir <- local({
  file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  dir <- dirname(normalizePath(file[1L]))
  function() dir
})
source(file.path(harnessDir(), "noise-prior-reading.R"))

checks <- 0L
near <- function(actual, expected, tolerance = 1e-10) {
  actual <- unname(actual)
  ok <- length(actual) == length(expected) &&
    all(abs(actual - expected) <= tolerance)
  if (!isTRUE(ok)) {
    stop(
      paste(deparse(sys.call()), collapse = " "),
      "\n  gave ",
      toString(actual)
    )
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

## ------------------------------------------------------- made-up results

pilot <- utils::read.csv(
  resultsPath(noiseSizes[["pilot"]]),
  na.strings = c("NA", "")
)
protocol <- protocolOf("noise-prior")
full <- noiseSizes[["full"]]

# A known effect: on `measure` of `arms` in `settings`, `by` in log ratio for an error,
# in points over 100 for a coverage, as it is for the log score.
effect <- function(arms, settings, measure, by) {
  expand.grid(
    arm = arms,
    setting = settings,
    measure = measure,
    by = by,
    stringsAsFactors = FALSE
  )
}

# One version's rows in one simulated setting. Data set j has a pilot set's scores,
# made larger or smaller by a factor all versions share; the version's own chance has
# the spread of the pilot's two fits. A squared error is one that is not the run's,
# with the known effect, and one that is, which `chains` multiplies.
madeSetting <- function(arm, setting, sets, effects, chains) {
  own <- pilot[pilot$problem == setting, ]
  one <- own[own$arm == "default", ]
  two <- own[own$arm == "again", ]
  two <- two[match(one$rep, two$rep), ]
  j <- rep_len(seq_len(nrow(one)), sets)
  r <- one[j, ]
  by <- function(measure) {
    at <- effects$arm == arm & effects$setting == setting
    sum(effects$by[at & effects$measure == measure])
  }
  shared <- withSeed(nchar(setting) + sets, rnorm(sets, 0, 0.1))
  for (measure in c("error", "sdError")) {
    column <- noiseMeasures[[measure]]
    variance <- chainVariances[[measure]]
    apart <- sd(log(two[[column]]) - log(one[[column]])) / sqrt(2)
    rest <- (r[[column]]^2 - r[[variance]]) *
      exp(2 * (shared + by(measure) + rnorm(sets, 0, apart)))
    run <- mean(own[[variance]]) * chains
    r[[variance]] <- run * exp(rnorm(sets, -0.005, 0.1))
    r[[column]] <- sqrt(rest + run * exp(rnorm(sets, -0.005, 0.1)))
  }
  for (measure in c("cover", "sdCover", "score")) {
    column <- noiseMeasures[[measure]]
    apart <- sd(two[[column]] - one[[column]]) / sqrt(2)
    r[[column]] <- r[[column]] + by(measure) + rnorm(sets, 0, apart)
  }
  for (measure in coverages[1:2]) {
    column <- noiseMeasures[[measure]]
    r[[column]] <- pmin(pmax(r[[column]], 0), 1)
  }
  r
}

# The same of a real outcome, of which the pilot has none: splits whose log scores
# differ by a sd of .05 and two fits' by .004.
madeOutcome <- function(arm, setting, sets, effects) {
  at <- effects$arm == arm & effects$setting == setting
  r <- pilot[rep_len(1L, sets), ]
  r[setdiff(names(r), names(pilot)[1:18])] <- NA
  rows <- noiseProblems[[setting]]$rows
  level <- -1 - match(setting, realNoise()) / 5
  shared <- withSeed(rows, rnorm(sets, level, 0.05))
  r$logScore <- shared + sum(effects$by[at]) + rnorm(sets, 0, 0.004)
  r[c("y.rmse", "crps", "new.cover", "new.width")] <- list(1, 0.5, 0.95, 2)
  r$n <- rows
  r$tested <- if (sets == 30L) round(rows / 9) else 2500
  r[c("f.missed", "sd.missed", "cpu", "warnings")] <- list(0.9, 0.5, 3, 0)
  r
}

# The results of a whole study. `chains` names versions whose simulation error is that
# many times the default's.
madeStudy <- function(
  effects = NULL,
  chains = numeric(),
  seed = 1L,
  of = protocol
) {
  none <- effect(character(), character(), character(), numeric())
  effects <- rbind(none, effects)
  sets <- usualSets(full)
  # what the yardsticks have is only shown
  effects <- rbind(
    effects,
    effect("oneNormal", simulatedNoise(), c("error", "sdError"), 1),
    effect("oneNormal", c(simulatedNoise(), realNoise()), "score", -0.3)
  )
  rows <- withSeed(
    seed,
    lapply(names(of$arms), function(arm) {
      times <- if (arm %in% names(chains)) chains[[arm]] else 1
      parts <- lapply(of$arms[[arm]], function(setting) {
        count <- sets[[setting]]
        r <- if (setting %in% realNoise()) {
          madeOutcome(arm, setting, count, effects)
        } else {
          madeSetting(arm, setting, count, effects, times)
        }
        r$problem <- setting
        r$rep <- seq_len(count)
        r$arm <- arm
        r$data <- paste0(setting, r$rep)
        r
      })
      r <- bindRows(parts)
      if (arm %in% accuracyLists$noise$yardsticks) {
        r[c(chainVariances, "f.missed", "sd.missed")] <- NA
      }
      if (arm == "truth") {
        r[c("rmse", "sd.rmse", "logScore")] <- 0
      }
      r
    })
  )
  r <- bindRows(rows)
  rownames(r) <- NULL
  r
}

# Fits of one version in one setting that failed: their scores are gone.
failedFits <- function(r, arm, setting, count) {
  at <- which(r$arm == arm & r$problem == setting)[seq_len(count)]
  r$status[at] <- "not a number"
  r[at, setdiff(names(r), names(pilot)[1:18])] <- NA
  r
}

flat <- noiseFamilies$flat
both <- noiseFamilies$both

## ------------------------------------------- one study with a bit of everything

# Of each version what is made of it, and the row of the page's table it is for.
everything <- rbind(
  # better on one mean and worse nowhere: two versions
  effect("spread26-lm58", flat, "sdError", -0.15),
  effect("spread37-sdy", both, "error", -0.1),
  # better on a mean, worse in two settings and on a real outcome
  effect("spread18-lm26", flat, "sdError", -0.3),
  effect("spread18-lm26", c("one", "falling"), "sdError", 0.15),
  effect("spread18-lm26", "real-46917", "score", -0.03),
  # worse alone: on both means, and in a coverage
  effect("spread105-lm26", c(flat, both), "sdError", 0.2),
  effect("spread74-sdy", c("both", "tied"), "sdCover", -0.05),
  # better in a single place; and that with a loss in another
  effect("spread74-lm100", "steps", "score", 0.02),
  effect("spread52-lm26", "tied", "sdError", -0.1),
  effect("spread52-lm26", "mild", "sdError", 0.1),
  # of the two noise priors the narrower is ahead but for k of 10
  effect("spread26-sdy", flat, "sdError", -0.05),
  effect("k3-spread26-sdy", flat, "sdError", -0.05),
  effect("k5-spread26-sdy", flat, "sdError", -0.05),
  effect("k10-spread26-sdy", flat, "sdError", 0.05),
  # one normal does well where there is nothing to find
  effect("oneNormal", "nothing", c("error", "sdError"), -4)
)

known <- madeStudy(everything, c(`spread105-sdy` = 6), seed = 2L)
known <- failedFits(known, "spread18-sdy", "nothing", 60L)
study <- readStudy(known)

# the size of the study, as on the page
near(nrow(known), 59630)
near(c(nrow(study$pairs), study$count, nrow(study$d)), c(29, 2204, 2204))
near(nrow(study$corrected), 29 * 2 * 16)
near(study$at, 1 - 0.025 / 2204)
near(sum(study$real$setting %in% study$outcomes), 377)
# nothing is read of a study that lacks a fit, and no fit that is not of it
refused(
  wholeStudy(known[-7L, ], protocol),
  "before every fit is in: 1 of 59630 are missing, of flat-strong"
)
near(
  nrow(wholeStudy(rbind(known, transform(known[1L, ], rep = 999)), protocol)),
  59630
)

# each known effect is found with its size: the intervals, of 1 in 2,204 a miss in 40,
# hold it
estimateAt <- function(d, arm, measure, setting) {
  unlist(rowAt(d, arm, measure, setting)[c("estimate", "lo", "hi")])
}
isWithin <- function(e, value) e[["lo"]] < value && value < e[["hi"]]
corrected <- study$corrected
holds(isWithin(
  estimateAt(corrected, "spread26-lm58", "sdError", familyNames[["flat"]]),
  -0.15
))
holds(isWithin(
  estimateAt(corrected, "spread37-sdy", "error", familyNames[["both"]]),
  -0.1
))
holds(isWithin(
  estimateAt(corrected, "spread105-lm26", "sdError", "both-5000"),
  0.2
))
holds(isWithin(estimateAt(study$d, "spread74-lm100", "score", "steps"), 0.02))
holds(isWithin(
  estimateAt(study$real, "spread18-lm26", "score", "real-46917"),
  -0.03
))
# with a tenth of the error the run's own, the plain ratio of both-5000 is nearer 1
near(
  estimateAt(study$d, "spread105-lm26", "sdError", "both-5000")[["estimate"]],
  0.18,
  0.01
)

# the rows of the page's table
found <- resultsOf(study)
rows <- found$row
holds(rows[["spread26-lm58"]] == "better" && rows[["spread37-sdy"]] == "better")
holds(found$several && !found$none)
holds(identical(found$mixed, "spread18-lm26"))
holds(all(c("spread105-lm26", "spread74-sdy") %in% found$worse))
holds("spread105-sdy" %in% found$worse)
holds("spread74-lm100" %in% found$single)
holds(identical(found$both, "spread52-lm26"))
holds(rows[["spread37-lm26"]] == "nothing")
# in the order of the grid
holds(!is.unsorted(match(found$better, study$pairs$arm)))
mixed <- found$places[found$places$arm == "spread18-lm26", ]
holds(setequal(
  mixed$setting[mixed$word == "worse"],
  c("one", "falling", "real-46917")
))
# failed fits scored as one normal would have made this one better: no word
holds(rowAt(study$d, "spread18-sdy", "error", "nothing")$word == "withheld")
holds(rows[["spread18-sdy"]] != "better" && "spread18-sdy" %in% found$held)

# ends of the grid: told only of versions that are better there
bestAt <- function(d, family, measure) {
  best <- bestOfGrid(d)
  best[best$setting == familyNames[[family]] & best$measure == measure, ]
}
best <- bestAt(study$d, "both", "error")
holds(best$arm == "spread37-sdy")
holds(best$spreadEnd == "" && best$centerEnd == "high")
# spread18-sdy has the lowest estimate, by its failed fits, and no word
best <- bestAt(study$d, "flat", "sdError")
holds(best$arm == "spread18-lm26")
holds(best$spreadEnd == "low" && best$centerEnd == "low")
near(best$estimate, -0.29, 0.01)
# where none is better there is no best, whatever the estimates
for (measure in c("error", "score")) {
  none <- bestAt(study$d, if (measure == "error") "flat" else "both", measure)
  holds(is.na(none$arm) && none$spreadEnd == "" && none$centerEnd == "")
}

# the order of the two noise priors, at the same k: better at 2, 3 and 5, worse at 10
found$k$at <- paste(found$k$setting, found$k$measure)
holds(identical(
  found$k$at[found$k$changes],
  paste(familyNames[["flat"]], "sdError")
))
near(nrow(study$sameK), 18)
k <- found$k[found$k$changes, paste0("k", ksShown)]
holds(identical(unlist(k, use.names = FALSE), c(rep("better", 3L), "worse")))
# one of them by hand, at the level of 18
own <- study$scored[study$scored$problem %in% flat, ]
own <- pairedRows(own, "k5-spread26-sdy", "k5")
e <- pairedOver(
  log(own$x$sd.rmse),
  log(own$y$sd.rmse),
  own$x$problem,
  1 - 0.025 / 18
)
near(
  estimateAt(study$sameK, "k5-spread26-sdy", "sdError", familyNames[["flat"]]),
  e[c("estimate", "lo", "hi")]
)
# estimates that turn are no change, nor is a word that goes to none
turned <- study
turned$sameK$word[turned$sameK$arm == "k10-spread26-sdy"] <- "none"
holds(!any(orderByK(turned)$changes))

# the cause of another word, which is not the sampler where failed fits withheld it
cause <- function(left, first, word) {
  causeOf(data.frame(left.word = left, first = first, word = word))
}
holds(cause("worse", "none", "none") == "maybe the sampler")
holds(cause("better", "better", "better") == "the way to average")
holds(cause("better", "better", "withheld") == "failed fits")
holds(cause("none", "better", "withheld") == "maybe the sampler")

# six times the simulation error and no worse otherwise: the plain words say worse and
# the corrected ones nothing, and no other version changes its word without cause
differ <- study$differ
own <- differ[differ$arm == "spread105-sdy", ]
holds(nrow(own) > 20L && all(own$plain.word == "worse" & own$word == "none"))
holds(mean(own$left.word == "worse") > 0.9)
holds(nrow(differ) - nrow(own) <= 2L)
holds(isWithin(estimateAt(corrected, "spread105-sdy", "error", "tied"), 0))
# the control moved no mean, and no version's log score fell below one normal's
near(c(nrow(study$moved), nrow(study$broken)), c(0, 0))

# what the document says of it
page <- documentOf(study, "made-up.csv.gz")
says <- function(page, text) any(grepl(text, page, fixed = TRUE))
holds(says(page, "versions were better on at least one mean and worse nowhere"))
holds(says(page, "29 versions were tried: the largest gain seen is likely"))
holds(says(page, "One version was better on a mean and worse somewhere."))
holds(says(
  page,
  "Better in single settings or outcomes alone, worse in others"
))
holds(says(
  page,
  "yes, so the answers hold for k of 2 only: flat: error of log s"
))
holds(!says(page, "was better than today's prior on either mean"))
holds(
  !any(grepl("NaN|>NA|\\bNA\\b|Inf\\b|NULL", gsub("<svg.*</svg>", "", page)))
)
ids <- unlist(regmatches(page, gregexpr("id=\"[^\"]*\"", page)))
near(anyDuplicated(ids), 0)
first <- firstPage(study)
for (arm in names(rows)) {
  holds(says(first, paste0("<th>", arm, "</th>")) == (rows[[arm]] != "nothing"))
}
holds(says(first, "flat: error of log s, spread18-lm26 (spread) (center)"))
holds(grepl("flat: error of log s -25.[0-9]% \\(log score [+-]0.00", first))
holds(says(page, "median half-width of the panel's intervals"))
to <- grep("^to=", commandArgs(TRUE), value = TRUE)
if (length(to) == 1L) {
  writeLines(page, file.path(sub("^to=", "", to), "made-up.html"))
}

## ------------------------------------ the other ends, in studies of few versions

fewVersions <- function(candidates) {
  p <- protocol
  p$candidates <- candidates
  shown <- c("default", candidates, controlArm, accuracyLists$noise$yardsticks)
  p$arms <- p$arms[shown]
  p
}
# Of studies with no known effect one in about 20 has a word by chance, as that of seed
# 3 has; the one of seed 4 has none.
fewStudied <- function(candidates, effects = NULL, seed = 4L) {
  of <- fewVersions(candidates)
  readStudy(madeStudy(effects, seed = seed, of = of), of)
}
# those of the order by k are always among them
few <- c("spread18-lm58", "spread37-lm58", "spread105-lm58")
few <- c(few, setdiff(unlist(kLines, use.names = FALSE), "default"))

# no known effect: none is better, and nothing is named
nothing <- fewStudied(few)
found <- resultsOf(nothing)
holds(found$none && !found$several && all(found$row == "nothing"))
page <- unlist(resultsSection(nothing))
holds(says(page, "None of the 10 versions was better than today"))
holds(says(page, "That is not proof that today's prior is best"))
holds(says(page, "No version did better in a single setting or real outcome."))
near(nrow(nothing$differ), 0)
holds(all(is.na(found$best$arm)) && !any(found$k$changes))
near(
  sum(gregexpr("no version is better", paste(page, collapse = ""))[[1L]] > 0),
  6
)
first <- firstPage(nothing)
holds(says(
  first,
  "No version was better or worse than today's prior anywhere."
))
holds(says(first, "no version is better on a mean"))

# better in single places alone: still none, and each place is named
single <- fewStudied(
  few,
  rbind(
    effect("spread37-lm58", "steps", "error", -0.1),
    effect("spread37-lm58", "real-44984", "score", 0.03),
    effect("spread105-lm58", "mild", "sdError", -0.1),
    effect("spread105-lm58", "real-44989", "score", -0.03)
  )
)
found <- resultsOf(single)
holds(found$none && identical(found$single, "spread37-lm58"))
holds(identical(found$both, "spread105-lm58"))
page <- unlist(resultsSection(single))
holds(says(page, "None of the 10 versions was better than today"))
holds(says(page, "error of f, steps: -"))
holds(says(page, "log score, wages 1988: +0.0"))
holds(says(page, "log score, King County homes: -0.0"))
holds(says(
  firstPage(single),
  "<th>spread37-lm58</th><td>better, single places</td>"
))

# one alone is better
one <- fewStudied(few, effect("spread37-lm58", both, "score", 0.01))
found <- resultsOf(one)
holds(identical(found$better, "spread37-lm58") && !found$several && !found$none)
page <- unlist(resultsSection(one))
holds(says(
  page,
  "One version was better on at least one mean and worse nowhere."
))
holds(says(page, "10 versions were tried"))

# a loss on real outcomes alone, on their mean and on one, makes it mixed
for (where in list(realNoise(), "real-44989")) {
  lost <- fewStudied(
    few,
    rbind(
      effect("spread37-lm58", both, "score", 0.01),
      effect("spread37-lm58", where, "score", -0.03)
    )
  )
  found <- resultsOf(lost)
  holds(identical(found$mixed, "spread37-lm58") && length(found$better) == 0L)
}

# k itself costs or gains, and the noise prior of spread .26 is ahead of today's at the
# same k by `gap`. Against today's prior at k of 2 the words would tell a change in the
# first, where there is none, and none in the second, where there is one.
withK <- function(byK, gap) {
  arms <- kLines[[2L]]
  effects <- Map(
    function(arm, by) effect(arm, flat, "error", by),
    c(kLines[[1L]][-1L], arms),
    c(byK[-1L], byK + gap)
  )
  fewStudied(few, do.call(rbind, effects), 11L)
}
onF <- function(study) {
  words <- vapply(
    kLines[[2L]],
    function(arm) rowAt(study$d, arm, "error", familyNames[["flat"]])$word,
    ""
  )
  k <- orderByK(study)
  k <- k[k$setting == familyNames[["flat"]] & k$measure == "error", ]
  list(words = words, k = k)
}
same <- withK(c(0, 0.05, 0.1, 0.2), rep(-0.05, 4L))
told <- onF(same)
holds(all(c("better", "worse") %in% told$words))
holds(!any(orderByK(same)$changes))
holds(all(told$k[paste0("k", ksShown)] == "better"))
holds(says(
  firstPage(same),
  "The order of the two noise priors changes with k</th><td>not detected<"
))
turns <- withK(c(0, -0.1, -0.2, -0.3), c(-0.05, 0, 0.05, 0.1))
told <- onF(turns)
holds(all(told$words == "better"))
holds(told$k$changes && identical(told$k$k2, "better"))
holds(identical(c(told$k$k5, told$k$k10), c("worse", "worse")))
holds(says(
  firstPage(turns),
  "yes, so the answers hold for k of 2 only: flat: error of f"
))

# seeds alone move a mean, and the log score breaks down in a setting of each mean, of
# today's prior in the one and of a version in the other; in `nothing` it is not asked
odd <- fewStudied(
  few,
  rbind(
    effect(controlArm, both, "sdError", 0.05),
    effect("spread37-lm58", both, "sdError", -0.1),
    effect(c("default", controlArm), c("flat-200", "nothing"), "score", -0.5),
    effect("spread105-lm58", "both-wide", "score", -0.5)
  )
)
holds(identical(odd$moved$setting, familyNames[["both"]]))
near(odd$moved$estimate, 0.05, 0.01)
holds(identical(
  unique(odd$broken$setting[odd$broken$arm == "default"]),
  "flat-200"
))
holds(identical(
  odd$broken$arm[odd$broken$setting == "both-wide"],
  "spread105-lm58"
))
holds(identical(
  touchedText(odd),
  "flat: all versions, by flat-200; both: spread105-lm58, by both-wide"
))
beside <- "seeds or start alone: +"
holds(grepl(
  "both: error of log s -[0-9.]+% \\(seeds or start alone: \\+",
  firstPage(odd)
))
holds(says(unlist(curvesSection(odd)), beside))
holds(says(unlist(resultsSection(odd)), beside))
holds(!says(unlist(curvesSection(nothing)), beside))

# worse in one setting of a mean by 8 percent, whose errors are the largest, and better
# in the other three by 5: with simulation error taken out it stays better on that mean
rest <- setdiff(flat, "flat-strong")
weighed <- fewStudied(
  few,
  rbind(
    effect("spread18-lm58", "flat-strong", "error", 0.08),
    effect("spread18-lm58", rest, "error", -0.05),
    effect("spread18-lm58", c("both-200", "both-wide"), "sdError", 0.05),
    effect("spread18-lm58", c("both-5000", "both"), "sdError", -0.1)
  ),
  21L
)
for (z in list(c("error", "flat"), c("sdError", "both"))) {
  place <- familyNames[[z[2L]]]
  plain <- rowAt(weighed$d, "spread18-lm58", z[1L], place)
  r <- rowAt(weighed$corrected, "spread18-lm58", z[1L], place)
  holds(plain$word == "better" && r$left.word == "better" && r$word == "better")
  near(r$estimate, if (z[2L] == "flat") -0.0175 else -0.025, 0.01)
}

## ------------------------------------------- the largest gain and loss allowed

ends <- data.frame(
  measure = c("error", "score", "cover", "cover", "sdCover", "error"),
  lo = c(log(0.9), -0.01, 0.01, -0.05, -0.02, NA),
  hi = c(log(1.2), 0.02, 0.03, 0.01, 0.04, NA),
  other = c(1, 0, 0.90, 0.99, 0.94, 1)
)
ends <- withAllowed(ends)
# of a coverage: .90 may come to .93, 2 points off for 5; .99 may come to .95, or to
# 1 at the most, 5 off for 4; .94 may come to .95, or to .92 or .98
near(ends$gain, c(10, 0.02, 3, 4, 1, 0))
near(ends$loss, c(20, 0.01, 0, 1, 2, 0))
# .99 may come to .96 at the nearest
near(withAllowed(transform(ends[4L, ], lo = -0.03))$gain, 3)

allowed <- allowedOf(study)
near(
  c(nrow(allowed$means), nrow(allowed$real), nrow(allowed$worst)),
  c(174, 29, 145)
)
w <- allowed$worst[allowed$worst$arm == "spread18-lm26", ]
holds(w$setting[w$measure == "sdError"] %in% c("one", "falling"))
d <- study$d[study$d$arm == "spread18-lm26" & study$d$measure == "sdError", ]
d <- d[!d$setting %in% familyNames, ]
near(w$loss[w$measure == "sdError"], percent(max(d$hi)))
r <- rowAt(study$d, "k3", "error", familyNames[["flat"]])
a <- rowAt(allowed$means, "k3", "error", familyNames[["flat"]])
near(c(a$gain, a$loss), c(-percent(r$lo), percent(r$hi)))

## -------------------------------------------------- simulation error taken out

# drawn chains: the squared error less runVariance() is on average the squared error
# that the chains' common mean has, here .3^2 at half the rows; the run adds .04
lessRun <- withSeed(
  4L,
  replicate(2000L, {
    bias <- rep(c(0, 0.3), 50L)
    means <- matrix(rnorm(400L, 0, 0.4), 4L) + rep(bias, each = 4L)
    draws <- array(rep(means, each = 2L), c(2L, 4L, 100L))
    draws <- aperm(draws, c(2L, 1L, 3L))
    mean(colMeans(means)^2) - runVariance(draws)
  })
)
near(mean(lessRun), 0.045, 4 * sd(lessRun) / sqrt(2000))

# without simulation error it is the list's interval of a ratio of errors
x <- withSeed(5L, exp(rnorm(60L, 0, 0.3)))
y <- withSeed(6L, x * exp(rnorm(60L, 0.1, 0.2)))
near(
  asLogError(meansRatio(x^2, y^2, 0.999))[-2L],
  rootRatioOver(x, y, at = 0.999)[-2L]
)
# over a family the settings weigh the same, whatever the size of their errors
at <- rep(c("a", "b", "c"), c(10L, 20L, 30L))
e <- meanLogError(x, y, at, 0.99)
by <- tapply(x, at, mean) / tapply(y, at, mean)
near(e[["estimate"]], mean(log(by)) / 2)
larger <- ifelse(at == "a", 100, 1)
near(meanLogError(x * larger, y * larger, at, 0.99), e)
# by hand, with Satterthwaite's degrees of freedom
own <- vapply(
  split(seq_along(x), at),
  function(i) var(x[i] / mean(x[i]) - y[i] / mean(y[i])) / 4 / length(i),
  0
)
df <- sum(own)^2 / sum(own^2 / (c(10, 20, 30) - 1))
half <- qt(0.99, df) * sqrt(sum(own)) / 3
near(e[c("lo", "hi")], mean(log(by)) / 2 + c(-half, half))
# and none has a bound if one of its settings has none, above or below
for (z in list(list(x, y - (at == "b") * 9), list(x - (at == "b") * 9, y))) {
  e <- meanLogError(z[[1L]], z[[2L]], at)
  holds(is.na(e[["estimate"]]) && errorWord(e) == "unresolved")
}
# by hand: each end is a ratio r at which the mean of x - r y is t errors from 0
e <- meansRatio(x, y, at = 0.99)
for (r in e[c("lo", "hi")]) {
  near(abs(mean(x - r * y) / (sd(x - r * y) / sqrt(60))), qt(0.99, 59), 1e-8)
}

# near zero and below: no bound where the second mean is not told from 0; with the
# first below 0 the ratio is so too, is shown as -100 percent and keeps its upper end
z <- withSeed(7L, rnorm(60L))
z <- z - mean(z)
e <- meansRatio(x, z + 0.1)
holds(is.na(e[["estimate"]]) && identical(e[["hi"]], Inf))
holds(errorWord(asLogError(e)) == "unresolved")
holds(errorWord(asLogError(meansRatio(x, z - 9))) == "unresolved")
e <- meansRatio(z - 0.01, y + 9)
holds(e[["estimate"]] < 0 && e[["lo"]] < 0 && e[["hi"]] > 0 && e[["hi"]] < 1)
holds(errorWord(asLogError(e)) == "better")
near(percent(asLogError(e)[c("estimate", "lo")]), c(-100, -100))
holds(errorWord(asLogError(meansRatio(x, x))) == "none")
holds(errorWord(asLogError(meansRatio(x + 9, y))) == "worse")

# how often the interval holds a known ratio, in sets with the spreads of the pilot:
# one setting, one where the version has 6 times the simulation error, and a family
# of 200, 100, 100 and 100 sets. `level` is the probability above and below.
heldBy <- function(settings, chains, level, repeats, seed) {
  given <- effect("k3", settings, "error", 0.1)
  sets <- usualSets(full)[settings]
  pairOf <- function(name) {
    each <- list(
      madeSetting("k3", name, sets[[name]], given, chains),
      madeSetting("default", name, sets[[name]], given, 1)
    )
    cbind(
      vapply(each, function(r) r$rmse^2 - r$f.chain.var, numeric(sets[[name]])),
      vapply(each, function(r) r$rmse, numeric(sets[[name]]))
    )
  }
  held <- withSeed(
    seed,
    replicate(repeats, {
      v <- do.call(rbind, lapply(settings, pairOf))
      of <- rep(settings, sets)
      e <- if (length(settings) > 1L) {
        meanLogError(v[, 1L], v[, 2L], of, level)
      } else {
        asLogError(meansRatio(v[, 1L], v[, 2L], level))
      }
      plain <- pairedOver(log(v[, 3L]), log(v[, 4L]), of, level)
      c(isWithin(e, 0.1), isWithin(plain, 0.1))
    })
  )
  rowMeans(held)
}
repeats <- 2000L
share <- rbind(
  tied = heldBy("tied", 1, 0.975, repeats, 8L),
  `tied, 6 times the simulation error` = heldBy("tied", 6, 0.975, repeats, 9L),
  `the flat family` = heldBy(flat, 1, 0.975, repeats, 10L),
  `the same, at the study's level` = heldBy(flat, 1, study$at, repeats, 11L)
)
colnames(share) <- c("corrected", "plain")
cat("Share of", repeats, "repeats whose interval holds the known ratio\n")
print(share)
near(share[1:3, 1L], rep(0.95, 3L), 0.015)
near(share[4L, 1L], 1, 0.001)

# a second mean about one, two and four of its errors from 0: the interval, where it
# has no bound among them, holds the ratio as often
weak <- vapply(
  c(1, 2, 4),
  function(size) {
    withSeed(
      12L,
      rowMeans(replicate(repeats, {
        y <- rnorm(100L, size / 10)
        e <- meansRatio(0.8 * size / 10 + (y - size / 10 + rnorm(100L)) / 2, y)
        c(e[["lo"]] <= 0.8 && 0.8 <= e[["hi"]], is.infinite(e[["hi"]]))
      }))
    )
  },
  numeric(2L)
)
dimnames(weak) <- list(
  c("held", "no bound"),
  paste(c(1, 2, 4), "errors from 0")
)
print(weak)
holds(all(weak[1L, ] > 0.935))
holds(weak[2L, 1L] > 0.7 && weak[2L, 3L] < 0.05)

## ------------------------------------------------------- the versions, the order

near(length(gridArms), 24)
holds(setequal(
  c(gridArms, unlist(kLines)),
  c("default", names(noisePriorArms))
))
holds(identical(names(spreadsShown), names(noiseSpreads)))
holds(identical(protocol$candidates, names(noisePriorArms)))
holds(setequal(names(trueSpreads), simulatedNoise()))
holds(!is.unsorted(trueSpreads))
# the sds of log s that the page prints
for (name in names(trueSpreads)) {
  design <- noiseDesigns[[name]]
  draw <- design$predictors
  if (is.null(draw)) {
    draw <- uniformPredictors
  }
  x <- withSeed(1L, draw(200000L, design$p))
  near(sd(log(design$s(x))), trueSpreads[[name]], 0.0075)
}

cat(checks, "checks passed\n")
