#!/usr/bin/env Rscript

# The document of `noise-prior`, the study of a variance forest's default prior
# (docs/plans/noise-prior-study.md): its figures and tables in the page's order of
# reading, from the results' file alone, in one HTML file that holds its figures.
#
#   Rscript noise-prior-reading.R [results=<csv>] [to=<html>]
#
# Without them it reads the cut file of the full study's results, which has all that
# is used here (docs/design/noise-prior-report/cut.R), and writes beside it. It was
# written before a score of the study was seen. Every comparison, interval and word
# is the noise list's own (noise-report.R); what is added here is the comparison with
# simulation error taken out, that of the two noise priors at the same k, the largest
# gain and loss that the intervals leave open, and which rows of the page's table of
# results hold. Nothing is recommended.

harnessDir <- local({
  file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  dir <- dirname(normalizePath(file[1L]))
  function() dir
})
if (!exists("startedAs")) {
  source(file.path(harnessDir(), "run.R"))
}

## ------------------------------------------------------------ the versions

# The page's spreads by their names in arms.R, and its centers.
spreadsShown <- c(
  `18` = 0.18,
  `26` = 0.26,
  `37` = 0.37,
  `52` = 0.52,
  `74` = 0.74,
  `105` = 1.05
)
centersShown <- c(
  lm26 = "at .26 linear sd",
  lm58 = "at .58 linear sd",
  lm100 = "at 1 linear sd",
  sdy = "at the sd of y"
)

# The versions by center and spread, today's at its place.
gridArms <- local({
  named <- outer(
    names(centersShown),
    names(spreadsShown),
    function(center, spread) paste0("spread", spread, "-", center)
  )
  dimnames(named) <- list(names(centersShown), names(spreadsShown))
  named["lm58", "52"] <- "default"
  named
})
gridLines <- local({
  lines <- lapply(names(centersShown), function(center) gridArms[center, ])
  names(lines) <- centersShown
  lines
})

# The two noise priors that were run with each k.
ksShown <- c(2, 3, 5, 10)
kLines <- list(
  `today's noise prior` = c("default", "k3", "k5", "k10"),
  `spread .26, at the sd of y` = c(
    "spread26-sdy",
    paste0(c("k3", "k5", "k10"), "-spread26-sdy")
  )
)

controlArm <- "default-from-sdy"

# The sd of log s over the rows of each simulated setting, as on the page; the
# settings are read in this order.
trueSpreads <- c(
  `flat-strong` = 0,
  `flat-weak` = 0,
  `flat-200` = 0,
  nothing = 0,
  linked = 0.15,
  mild = 0.24,
  steps = 0.35,
  both = 0.49,
  `both-200` = 0.49,
  `both-5000` = 0.49,
  `both-wide` = 0.49,
  tied = 0.49,
  one = 0.58,
  falling = 0.64
)

shortly <- function(x) sub("^0[.]", ".", format(x))

measureCalled <- c(
  error = "error of f",
  cover = "coverage of f",
  sdError = "error of log s",
  sdCover = "coverage of log s",
  score = "log score"
)
meanMeasures <- c("error", "sdError", "score")

placeOf <- function(setting) {
  known <- c(
    mean = "mean of the real outcomes",
    ranks = "signed ranks",
    `the four flat settings` = "the flat mean",
    `the four settings called both` = "the both mean"
  )
  if (setting %in% names(known)) {
    known[[setting]]
  } else {
    labelsOf(setting)[[1L]]
  }
}

armCalled <- function(arm) if (arm == "default") "today's" else arm

## --------------------------------------------- with simulation error taken out

# What is estimated, as the document prints it.
correctionLines <- c(
  paste(
    "In a data set, m(x) is the fit's estimate at a new row x, of f or of log s,",
    "the average of the means of its C = 4 chains, and t(x) is the truth. Given the",
    "data the chains are independent, so E (m - t)^2 = (E m - t)^2 + V / C, with V",
    "the variance of one chain's mean."
  ),
  paste(
    "The variance between the C chains' means, over C, estimates V / C without bias",
    "(f.chain.var, sd.chain.var: its average over the rows). So D, the squared error",
    "less that, has the mean of (E m - t)^2: what endlessly many chains of the",
    "shipped length would leave. An error that all chains share stays in."
  ),
  paste(
    "In a setting the square root of (mean of D over data sets, the version) / (the",
    "same, today's prior), less 1, is shown in percent. Over a family it is the mean",
    "of the settings' logs of that ratio, so each setting weighs as much as in the",
    "plain comparison."
  ),
  paste(
    "Fieller's interval holds every ratio r for which the mean over data sets of",
    "D(version) - r D(today's) is within t of its standard errors from 0, at the level",
    "of the plain comparison. Over a family the interval is the usual one of a mean,",
    "from each setting's first-order error of its log ratio."
  )
)
nearZeroLines <- c(
  "D can be below 0 in a data set, and is kept so: to raise it to 0 would bias its",
  "mean. If today's mean of D is not told from 0 at that level, no ratio is ruled",
  "out: \"no bound\", and no word. If the version's is 0 or below while today's is",
  "told from 0, the ratio is shown as -100 percent, and the upper end of its",
  "interval still holds. A mean over a family has no bound where the log ratio of one",
  "of its settings lacks one, above or below. A failed fit has one normal's error,",
  "which has no simulation error in it, so nothing is taken from it."
)

# The ratio of two paired means with Fieller's interval, for values of either sign.
# rootRatioOver() has the same for squares. No bound where the second mean is not
# told from 0.
meansRatio <- function(x, y, at = 0.975) {
  m <- meansOver(cbind(x, y))
  top <- m$mean[[1L]]
  bottom <- m$mean[[2L]]
  value <- top / bottom
  df <- length(x) - 1
  if (all(x == y)) {
    return(estimate(value, NA_real_))
  }
  shrink <- stats::qt(at, df)^2
  a <- bottom^2 - shrink * m$var[2L, 2L]
  if (a <= 0 || bottom <= 0) {
    return(estimate(NA_real_, NA_real_, lo = -Inf, hi = Inf))
  }
  b <- top * bottom - shrink * m$var[1L, 2L]
  c <- top^2 - shrink * m$var[1L, 1L]
  ends <- (b + c(-1, 1) * sqrt(max(b^2 - a * c, 0))) / a
  estimate(value, NA_real_, lo = ends[1L], hi = ends[2L])
}

# A ratio of mean squares as a log ratio of errors, -Inf from 0 down.
asLogError <- function(e) log(pmax(e, 0)) / 2

# The mean over `settings` of the log ratio of errors in each, so that the settings
# weigh the same whatever the size of their errors. Its error is that of the ratios to
# first order. No bound where a setting's own ratio, by Fieller, has none on the log
# scale, above or below.
meanLogError <- function(x, y, settings, at = 0.975) {
  line <- numeric(length(x))
  for (own in split(seq_along(x), settings)) {
    e <- asLogError(meansRatio(x[own], y[own], at))
    if (any(is.infinite(e[c("lo", "hi")]))) {
      return(estimate(NA_real_, NA_real_, lo = -Inf, hi = Inf))
    }
    each <- x[own] / mean(x[own]) - y[own] / mean(y[own])
    line[own] <- (log(mean(x[own]) / mean(y[own])) + each) / 2
  }
  meanOver(line, settings, at)
}

# The word of a log ratio of errors.
errorWord <- function(e) {
  if (is.na(e[["lo"]])) {
    "none"
  } else if (is.infinite(e[["hi"]])) {
    "unresolved"
  } else if (e[["lo"]] > 0) {
    "worse"
  } else if (e[["hi"]] < 0) {
    "better"
  } else {
    "none"
  }
}

chainVariances <- c(error = "f.chain.var", sdError = "sd.chain.var")

# Both errors of each pair in every setting and family, with simulation error taken
# out: columns as compareCounts() has them, and in those that begin with `left.` the
# same with it left in, which tells what taking it out did from what a ratio of means
# does in place of a mean of ratios.
correctedPairs <- function(results, pairs, settings, at) {
  over <- c(settings, noiseFamilies)
  names(over) <- c(settings, familyNames[names(noiseFamilies)])
  rows <- lapply(seq_len(nrow(pairs)), function(i) {
    lapply(names(over), function(place) {
      r <- results[results$problem %in% over[[place]], ]
      both <- pairedRows(r, pairs$arm[i], pairs$against[i])
      of <- both$x$problem
      sets <- table(factor(of, over[[place]]))
      if (any(sets < 2L)) {
        return(NULL)
      }
      lapply(names(chainVariances), function(measure) {
        square <- function(r) r[[noiseMeasures[[measure]]]]^2
        own <- function(r) {
          v <- r[[chainVariances[[measure]]]]
          square(r) - ifelse(r$status == "ok", v, 0)
        }
        x <- own(both$x)
        y <- own(both$y)
        logRatio <- function(x, y) {
          if (length(sets) > 1L) {
            meanLogError(x, y, of, at)
          } else {
            asLogError(meansRatio(x, y, at))
          }
        }
        e <- logRatio(x, y)
        left <- logRatio(square(both$x), square(both$y))
        root <- function(v) exp(mean(asLogError(tapply(v, of, mean))))
        row <- comparisonRow(measure, place, e, root(x), root(y), length(x))
        row <- data.frame(pairs[i, ], row, word = errorWord(e))
        row$left.estimate <- left[["estimate"]]
        row$left.lo <- left[["lo"]]
        row$left.hi <- left[["hi"]]
        row$left.word <- errorWord(left)
        row
      })
    })
  })
  rows <- unlist(unlist(rows, recursive = FALSE), recursive = FALSE)
  d <- do.call(rbind, rows)
  rownames(d) <- NULL
  d
}

# The comparisons to which the plain one and this one give different words, each
# with both.
otherWords <- function(plain, corrected) {
  key <- function(d) paste(d$arm, d$measure, d$setting)
  at <- match(key(corrected), key(plain))
  corrected$plain.estimate <- plain$estimate[at]
  corrected$plain.lo <- plain$lo[at]
  corrected$plain.hi <- plain$hi[at]
  corrected$plain.word <- plain$word[at]
  corrected[corrected$word != corrected$plain.word, ]
}

## -------------------------------------------------- what the study's file gives

# Every fit of the protocol must be there, and nothing else is read.
wholeStudy <- function(results, protocol, block = 1L) {
  size <- noiseSizes[["full"]]
  pairs <- pairsOf(size, names(protocol$arms), protocol = protocol)
  jobs <- jobsOf(size, pairs, NULL, block, FALSE)
  missing <- missingFrom(jobs, results)
  if (any(missing)) {
    count <- table(jobs$problem[missing])
    stop(
      "nothing is compared before every fit is in: ",
      sum(missing),
      " of ",
      nrow(jobs),
      " are missing, of ",
      toString(sprintf("%s (%d)", names(count), count))
    )
  }
  results <- results[!missingFrom(results, jobs), ]
  sameData(results)
  results
}

# The real outcomes' comparisons in one table: "mean", "ranks", and each outcome.
flatReal <- function(compared) {
  columns <- c("measure", "setting", "sets", "estimate", "error", "lo", "hi")
  columns <- c(columns, "word", "first", "finished", "own", "other")
  rows <- lapply(compared, function(pair) {
    over <- pair$sources
    over[c("own", "other")] <- NA_real_
    columns <- intersect(columns, names(over))
    d <- rbind(over[columns], pair$outcomes[columns])
    data.frame(arm = pair$arm, against = pair$against, d)
  })
  do.call(rbind, rows)
}

# The two noise priors against each other at the same k, on the same data sets, on the
# means. These are held together apart from all else; k of 2 is a pair of the study.
compareSameK <- function(scored, results, means) {
  pairs <- data.frame(arm = kLines[[2L]][-1L], against = kLines[[1L]][-1L])
  at <- togetherAt(nrow(pairs) * length(means))
  over <- unique(unlist(lapply(means, `[[`, "over")))
  compare <- function(r) {
    rows <- lapply(seq_len(nrow(pairs)), function(i) {
      arms <- pairs[i, ]
      comparePair(r, arms$arm, arms$against, over, at, noiseMeasures, means)
    })
    d <- do.call(rbind, rows)
    d <- d[d$setting %in% familyNames, ]
    d$word <- eachRow(d, wordOf)
    d
  }
  finished <- compare(results[results$status == "ok", ])
  confirmCounts(compare(scored), finished, results, means)
}

# The control less today's prior on the simulated settings, the mean over the real
# outcomes and each of these, whose intervals stay those of one pair by itself.
controlLess <- function(scored, outcomes, means, at = 0.975, atReal = 0.975) {
  isReal <- scored$problem %in% outcomes
  settings <- simulatedNoise()
  simulated <- comparePair(
    scored[!isReal, ],
    controlArm,
    "default",
    settings,
    at,
    noiseMeasures,
    means
  )
  each <- compareOutcomes(
    scored[isReal, ],
    controlArm,
    "default",
    realFacts(outcomes),
    0.975
  )
  columns <- c("measure", "setting", "estimate", "error", "lo", "hi")
  rbind(
    simulated[columns],
    compareSources(each, atReal, "mean")[columns],
    each[columns]
  )
}

# `d` with, in `moved`, what the control differed by on a mean where its interval
# leaves out 0, and NA elsewhere.
withMoved <- function(d, moved) {
  at <- match(paste(d$measure, d$setting), paste(moved$measure, moved$setting))
  d$moved <- moved$estimate[at]
  d
}

# Where the log score has broken down: today's prior or a version has a lower mean
# log score in a setting than one normal. Not asked in `nothing`, where one normal is
# the true model.
brokenScores <- function(scored, arms) {
  own <- scored[scored$problem %in% simulatedNoise(), ]
  score <- tapply(own$logScore, list(own$arm, own$problem), mean)
  arms <- c("default", arms)
  settings <- setdiff(names(trueSpreads), "nothing")
  normal <- score[accuracyLists$noise$standIn, settings]
  lower <- t(score[arms, settings, drop = FALSE]) < normal
  at <- which(lower, arr.ind = TRUE)
  data.frame(arm = arms[at[, 2L]], setting = settings[at[, 1L]])
}

# All that the document is made from.
readStudy <- function(results, protocol = protocolOf("noise-prior")) {
  results <- wholeStudy(results, protocol)
  settings <- simulatedNoise()
  real <- realFacts(realNoise())$setting
  pairs <- countPairs(protocol$candidates)
  rates <- results[results$arm == accuracyLists$noise$standIn, ]
  all <- compareNoise(results, rates, pairs, settings, real, length(real))
  count <- comparisonCount(settings, pairs, noiseMeasures, all$means)
  at <- togetherAt(count)
  corrected <- function(r) correctedPairs(r, pairs, settings, at)
  out <- confirmCounts(
    corrected(all$scored),
    corrected(results[results$status == "ok", ]),
    results,
    all$means
  )
  atReal <- togetherAt(nrow(pairs))
  moved <- controlLess(all$scored, real, all$means, at, atReal)
  isOff <- moved$setting %in% c(familyNames, "mean") & moved$lo * moved$hi > 0
  moved <- moved[isOff %in% TRUE, ]
  list(
    results = results,
    scored = all$scored,
    pairs = pairs,
    d = withMoved(all$d, moved),
    finished = all$finished,
    real = withMoved(flatReal(all$real), moved),
    sameK = withMoved(compareSameK(all$scored, results, all$means), moved),
    control = controlLess(all$scored, real, all$means),
    moved = moved,
    broken = brokenScores(all$scored, pairs$arm),
    corrected = out,
    differ = otherWords(all$d, out),
    outcomes = real,
    count = count,
    at = at
  )
}

## ------------------------------------------- the largest gain and loss allowed

# The most the interval lets the version be better by, as stillWorse() has the most
# it lets it be worse by. 0 where the interval leaves none.
stillBetter <- function(d) {
  if (is.na(d$lo)) {
    return(0)
  }
  gain <- switch(
    d$measure,
    score = d$hi,
    cover = ,
    sdCover = {
      ends <- pmin(pmax(d$other + c(d$lo, d$hi), 0), 1)
      nearest <- if (ends[1L] <= nominal && ends[2L] >= nominal) {
        0
      } else {
        min(abs(ends - nominal))
      }
      100 * (abs(d$other - nominal) - nearest)
    },
    -percent(d$lo)
  )
  max(gain, 0)
}

withAllowed <- function(d) {
  each <- seq_len(nrow(d))
  d$gain <- vapply(each, function(i) stillBetter(d[i, ]), 0)
  d$loss <- vapply(each, function(i) stillWorse(d[i, ]), 0)
  d
}

# For each pair: each mean, the real outcomes' mean, and by measure the setting where
# the loss could be largest, the first in the order of reading if several are.
allowedOf <- function(study) {
  columns <- c("arm", "measure", "setting", "gain", "loss")
  d <- withAllowed(study$d)
  real <- withAllowed(study$real[study$real$setting == "mean", ])
  settings <- d[d$setting %in% names(trueSpreads), ]
  settings <- settings[order(match(settings$setting, names(trueSpreads))), ]
  key <- paste(settings$arm, settings$measure)
  worst <- lapply(split(settings, factor(key, unique(key))), function(s) {
    s[which.max(s$loss), ]
  })
  list(
    means = d[d$setting %in% familyNames, columns],
    real = real[columns],
    worst = do.call(rbind, worst)[columns]
  )
}

## ------------------------------------------------- the page's table of results

# Where a version did better and worse by the words of its pair: the means, the
# settings, the mean over real outcomes and each of these. The signed ranks stand
# beside and have no part. In the order of reading, the means first.
placesOf <- function(study) {
  shared <- intersect(names(study$d), names(study$real))
  real <- study$real[study$real$setting != "ranks", ]
  places <- rbind(study$d[shared], real[shared])
  order <- c(familyNames, "mean", names(trueSpreads), study$outcomes)
  places[
    order(
      match(places$arm, study$pairs$arm),
      match(places$setting, order),
      match(places$measure, names(noiseMeasures))
    ),
  ]
}

# Which row of the table a pair falls under, with the page's later note: `single` did
# better in single places alone and worse nowhere, `both` better in single places alone
# and worse in others, and `nothing` neither anywhere.
rowOf <- function(places) {
  better <- places$word == "better"
  worse <- any(places$word == "worse")
  if (any(better & places$setting %in% familyNames)) {
    if (worse) "mixed" else "better"
  } else if (worse) {
    if (any(better)) "both" else "worse"
  } else if (any(better)) {
    "single"
  } else {
    "nothing"
  }
}

# By mean and measure the best of the grid, which is told only among versions whose word
# is "better" there: the one of these with the best estimate, NA where there is none.
# With it the ends of the grid it lies at: of the spreads, and of the centers from the
# lowest up.
bestOfGrid <- function(d) {
  at <- expand.grid(
    measure = meanMeasures,
    setting = unname(familyNames),
    stringsAsFactors = FALSE
  )
  endOf <- function(i, count) c("low", rep("", count - 2L), "high")[i]
  rows <- lapply(seq_len(nrow(at)), function(i) {
    s <- d[d$setting == at$setting[i] & d$measure == at$measure[i], ]
    s <- s[s$arm %in% gridArms & s$word == "better", ]
    best <- data.frame(
      at[i, ],
      arm = NA_character_,
      estimate = NA_real_,
      spreadEnd = "",
      centerEnd = ""
    )
    if (nrow(s) > 0L) {
      lead <- which.max(
        if (at$measure[i] == "score") s$estimate else -s$estimate
      )
      place <- which(gridArms == s$arm[lead], arr.ind = TRUE)
      best$arm <- s$arm[lead]
      best$estimate <- s$estimate[lead]
      best$spreadEnd <- endOf(place[[2L]], ncol(gridArms))
      best$centerEnd <- endOf(place[[1L]], nrow(gridArms))
    }
    best
  })
  do.call(rbind, rows)
}

# By mean and measure, the words of the prior of spread .26 at the sd of y against
# today's noise prior at the same k, and whether their order changes with k: it does
# where one k has "better" and another "worse". That at k of 2 is the study's own.
orderByK <- function(study) {
  at <- expand.grid(
    measure = meanMeasures,
    setting = unname(familyNames),
    stringsAsFactors = FALSE
  )
  words <- t(vapply(
    seq_len(nrow(at)),
    function(i) sameKRows(study, at$measure[i], at$setting[i])$word,
    character(length(ksShown))
  ))
  colnames(words) <- paste0("k", ksShown)
  changes <- apply(words, 1L, function(w) all(c("better", "worse") %in% w))
  data.frame(at, words, changes)
}

# The comparisons of the two noise priors at the same k, one at each of `ksShown`.
sameKRows <- function(study, measure, setting) {
  arms <- kLines[[2L]]
  d <- rbind(study$d[study$d$arm == arms[1L], ], study$sameK)
  d <- d[d$measure == measure & d$setting == setting, ]
  d[match(arms, d$arm), ]
}

# Which rows of the table hold: `none` if no version did better on a mean. `held` are
# those a mean has no word for.
resultsOf <- function(study) {
  places <- placesOf(study)
  arms <- study$pairs$arm
  row <- vapply(arms, function(arm) rowOf(places[places$arm == arm, ]), "")
  better <- names(row)[row == "better"]
  onMean <- places[places$setting %in% familyNames, ]
  held <- onMean$arm[onMean$word %in% c("withheld", "unresolved")]
  list(
    places = places,
    held = unique(held),
    row = row,
    none = !any(row %in% c("better", "mixed")),
    better = better,
    several = length(better) > 1L,
    mixed = names(row)[row == "mixed"],
    worse = names(row)[row == "worse"],
    single = names(row)[row == "single"],
    both = names(row)[row == "both"],
    nothing = names(row)[row == "nothing"],
    best = bestOfGrid(study$d),
    k = orderByK(study)
  )
}

## --------------------------------------------------------------- the writing

escaped <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

tagged <- function(tag, ..., class = NULL) {
  opened <- if (is.null(class)) tag else sprintf("%s class=\"%s\"", tag, class)
  paste0("<", opened, ">", paste0(c(...), collapse = ""), "</", tag, ">")
}
para <- function(...) tagged("p", escaped(paste(c(...), collapse = " ")))

# `rows` are vectors of cells already in HTML, the first of each the row's name.
tableOf <- function(header, rows, caption) {
  lines <- vapply(
    rows,
    function(r) {
      cells <- vapply(r[-1L], function(cell) tagged("td", cell), "")
      tagged("tr", tagged("th", r[1L]), cells)
    },
    ""
  )
  head <- vapply(header, function(h) tagged("th", escaped(h)), "")
  tagged(
    "div",
    tagged(
      "table",
      tagged("caption", escaped(caption)),
      tagged("thead", tagged("tr", head)),
      "\n",
      tagged("tbody", paste0(lines, "\n"))
    ),
    "\n",
    class = "wide"
  )
}

under <- function(text) tagged("small", escaped(text))

markOf <- function(word) if (word %in% names(marks)) marks[[word]] else ""

# A comparison in a cell: the difference and its mark, in bold where one was detected,
# with a coverage of its own before it, over the interval.
cellOf <- function(r) {
  if (nrow(r) == 0L) {
    return("")
  }
  if (is.infinite(r$lo) %in% TRUE && is.infinite(r$hi)) {
    return(paste0("no bound<br>", under("[any]")))
  }
  cells <- differenceCells(r)
  lead <- cells[1L]
  if (r$measure %in% coverages) {
    lead <- sprintf("%.1f (%s)", 100 * r$own, lead)
  }
  lead <- trimws(paste(lead, markOf(r$word)))
  if (r$word %in% c("better", "worse", "apart")) {
    lead <- tagged("b", lead)
  }
  paste0(lead, "<br>", under(cells[2L]), movedBeside(r))
}

# What stands beside a word on a mean that the control moved too.
movedText <- function(r) {
  if (is.na(r$moved) || !r$word %in% c("better", "worse")) {
    return("")
  }
  by <- if (r$measure == "score") {
    sprintf("%+.4f", r$moved)
  } else {
    sprintf("%+.1f%%", percent(r$moved))
  }
  paste("seeds or start alone:", by)
}
movedBeside <- function(r) {
  text <- movedText(r)
  if (nzchar(text)) paste0("<br>", under(text)) else ""
}

# As cellOf(), with the plain comparison's below it.
cellOfBoth <- function(r, plain) {
  if (nrow(r) == 0L) {
    return("")
  }
  beside <- paste(differenceCells(plain)[1L], markOf(plain$word))
  beside <- under(paste("plain", trimws(beside)))
  r$moved <- NA_real_
  paste0(cellOf(r), "<br>", beside, movedBeside(plain))
}

ownCell <- function(value, measure) {
  if (is.na(value)) {
    ""
  } else if (measure %in% coverages) {
    sprintf("%.1f", 100 * value)
  } else {
    sprintf("%.4g", value)
  }
}

rowAt <- function(d, arm, measure, setting) {
  d[d$arm == arm & d$measure == measure & d$setting == setting, ]
}

# One measure's differences from today's prior at `places`: a table for each of
# `lines`, a column for each of its versions. `plain` gives the plain comparison that
# stands beneath.
differenceTable <- function(
  d,
  lines,
  columns,
  measure,
  places,
  caption,
  plain = NULL,
  called = placeOf
) {
  lapply(names(lines), function(name) {
    rows <- lapply(places, function(place) {
      other <- d$other[d$measure == measure & d$setting == place][1L]
      cells <- vapply(
        lines[[name]],
        function(arm) {
          if (arm == "default") {
            return("today's")
          }
          r <- rowAt(d, arm, measure, place)
          if (is.null(plain)) {
            cellOf(r)
          } else {
            cellOfBoth(r, rowAt(plain, arm, measure, place))
          }
        },
        ""
      )
      c(escaped(called(place)), ownCell(other, measure), cells)
    })
    tableOf(c("", "today's own", columns), rows, paste0(caption, ": ", name))
  })
}

## --------------------------------------------------------------- the figures

lineColors <- c("#0072B2", "#000000", "#D55E00", "#009E73")
linePoints <- c(21, 22, 24, 23)
lineTypes <- c(1, 1, 2, 4)

# What a panel plots of a comparison: its difference, a coverage itself.
plotted <- function(measure, v, r) {
  if (measure %in% coverages) {
    100 * (r$other + v)
  } else if (measure == "score") {
    v
  } else {
    percent(v)
  }
}

# The least height of a panel, so that chance is not blown up to a curve.
leastHeight <- c(error = 4, sdError = 4, cover = 2, sdCover = 2, score = 0.01)

# One panel: a measure at a place against `x`, a line for each of `lines`. A point is
# filled where the pair has a word, a cross where none was given. `bars` adds the
# intervals; without them a band about today's has the median of their half-widths.
drawPanel <- function(d, measure, place, lines, x, ticks, title, bars) {
  level <- if (measure %in% coverages) {
    100 * d$other[d$measure == measure & d$setting == place][1L]
  } else {
    0
  }
  each <- lapply(lines, function(arms) {
    at <- lapply(arms, function(arm) {
      r <- rowAt(d, arm, measure, place)
      if (arm == "default" || nrow(r) == 0L) {
        y <- if (arm == "default") level else NA
        return(data.frame(y = y, lo = NA, hi = NA, word = "today"))
      }
      v <- plotted(measure, c(r$estimate, r$lo, r$hi), r)
      v[!is.finite(v)] <- NA
      data.frame(y = v[1L], lo = v[2L], hi = v[3L], word = r$word)
    })
    do.call(rbind, at)
  })
  aim <- if (measure %in% coverages) 100 * nominal else 0
  half <- unlist(lapply(each, function(p) (p$hi - p$lo) / 2))
  band <- if (!bars && !all(is.na(half))) {
    level + c(-1, 1) * stats::median(half, na.rm = TRUE)
  }
  all <- unlist(lapply(each, function(p) if (bars) p[1:3] else p["y"]))
  ends <- range(aim, all, band, na.rm = TRUE)
  short <- max(leastHeight[[measure]] - diff(ends), 0)
  graphics::plot(
    NA,
    xlim = range(x) * c(0.93, 1.07),
    ylim = ends + c(-1, 1) * short / 2,
    log = "x",
    xaxt = "n",
    xlab = "",
    ylab = "",
    las = 1L,
    main = title
  )
  if (!is.null(band)) {
    sides <- 10^graphics::par("usr")[1:2]
    graphics::rect(
      sides[1L],
      band[1L],
      sides[2L],
      band[2L],
      col = "gray88",
      border = NA
    )
    graphics::box()
  }
  graphics::axis(1L, x, ticks, gap.axis = 0.1)
  graphics::abline(h = aim, col = "gray60")
  aside <- 1 + 0.018 * (seq_along(each) - (length(each) + 1) / 2)
  for (i in seq_along(each)) {
    p <- each[[i]]
    at <- x * if (bars) aside[i] else 1
    graphics::lines(at, p$y, col = lineColors[i], lty = lineTypes[i])
    if (bars) {
      graphics::segments(at, p$lo, y1 = p$hi, col = lineColors[i])
    }
    told <- p$word %in% c("better", "worse", "apart")
    held <- p$word %in% c("withheld", "unresolved")
    graphics::points(
      at,
      p$y,
      pch = ifelse(held, 4L, linePoints[i]),
      col = lineColors[i],
      bg = ifelse(told, lineColors[i], "white")
    )
    now <- p$word == "today" & !is.na(p$y)
    graphics::points(at[now], p$y[now], pch = 8L, cex = 1.7, lwd = 1.5)
  }
}

# A figure as SVG to stand in the document. The names of what it defines are made its
# own, since those of all figures share one page.
figures <- new.env()
figureOf <- function(panels, draw, legend, caption, height) {
  figures$count <- figures$count + 1L
  path <- tempfile(fileext = ".svg")
  rows <- ceiling(length(panels) / 2)
  grDevices::svg(path, 4.8, 0.6 + height * rows, pointsize = 9)
  graphics::layout(
    rbind(1L, matrix(1L + seq_len(2L * rows), ncol = 2L, byrow = TRUE)),
    heights = c(0.6, rep(height, rows))
  )
  graphics::par(mar = c(0, 0, 0, 0), cex = 1)
  graphics::plot.new()
  shown <- seq_along(legend)
  graphics::legend(
    "center",
    c(legend, "today's prior"),
    col = c(lineColors[shown], "#000000"),
    lty = c(lineTypes[shown], NA),
    pch = c(linePoints[shown], 8L),
    pt.bg = "white",
    ncol = 2L,
    bty = "n"
  )
  graphics::par(
    mar = c(2, 3.6, 1.6, 0.4),
    mgp = c(2, 0.6, 0),
    tcl = -0.3,
    cex.main = 1,
    font.main = 1L
  )
  for (panel in panels) {
    draw(panel)
  }
  grDevices::dev.off()
  text <- readLines(path)
  text <- text[!startsWith(text, "<?xml")]
  own <- sprintf("f%d-", figures$count)
  text <- gsub("id=\"", paste0("id=\"", own), text, fixed = TRUE)
  text <- gsub("\"#", paste0("\"#", own), text, fixed = TRUE)
  text <- gsub("url(#", paste0("url(#", own), text, fixed = TRUE)
  caption <- sprintf("Figure %d. %s", figures$count, caption)
  tagged(
    "figure",
    paste(text, collapse = "\n"),
    tagged("figcaption", escaped(caption)),
    "\n"
  )
}

familyTitles <- c("flat", "both")
names(familyTitles) <- familyNames

unitsOf <- c(
  error = ", percent",
  sdError = ", percent",
  cover = ", percent",
  sdCover = ", percent",
  score = ""
)

# The figure of the two means: a row a measure, a column a family.
meansFigure <- function(d, measures, lines, x, ticks, caption, bars = TRUE) {
  panels <- lapply(measures, function(measure) {
    lapply(unname(familyNames), function(place) list(measure, place))
  })
  figureOf(
    do.call(c, panels),
    function(p) {
      title <- paste0(familyTitles[[p[[2L]]]], ": ", measureCalled[[p[[1L]]]])
      title <- paste0(title, unitsOf[[p[[1L]]]])
      drawPanel(d, p[[1L]], p[[2L]], lines, x, ticks, title, bars)
    },
    names(lines),
    caption,
    height = 2
  )
}

bandSaid <- c(
  "The gray band about today's is the median half-width of the panel's intervals.",
  "Every version is compared with the same fits of today's prior, so their chance",
  "moves all lines together."
)

# One measure at each of `places`.
placesFigure <- function(d, measure, places, titles, caption) {
  figureOf(
    seq_along(places),
    function(i) {
      drawPanel(
        d,
        measure,
        places[i],
        gridLines,
        spreadsShown,
        shortly(spreadsShown),
        titles[i],
        FALSE
      )
    },
    names(gridLines),
    paste(c(caption, bandSaid), collapse = " "),
    height = 1.5
  )
}

settingTitles <- function() {
  sprintf(
    "%s, %s",
    labelsOf(names(trueSpreads)),
    vapply(trueSpreads, shortly, "")
  )
}

## -------------------------------------------------------------- the sections

howToRead <- c(
  "Every number is a version less today's prior on the same data sets. Errors are in",
  "percent and below 0 is lower. Coverage is of 95 percent intervals, in percent, with",
  "the difference in points in parentheses. Of the log score above 0 is better. In",
  "brackets is the interval, held together with all others of the study at 95 percent",
  "(Bonferroni). In bold a difference was detected: + the version did better, - it did",
  "worse, ? coverage differs and which is farther from 95 was not told. x: no word is",
  "given, since fits failed or the interval has no bound."
)
pointsAsBefore <- "Points and scales are as in Figure 1."
howToSee <- c(
  "Filled points: a difference from today's prior was detected. Open: none was. A",
  "cross: no word is given. The gray line is today's prior; of a coverage it is 95.",
  "Each panel has a scale of its own."
)

namesSaid <- c(
  "Names: in spread26-lm58 the prior sd of log s at a row, the spread, is .26, and the",
  "prior is centered at .58 times a linear model's residual sd, the linear sd; sdy is",
  "the sd of y. Today's prior is the spread .52 at .58. k3 is today's prior with the",
  "mean's k at 3 in place of 2, and k3-spread26-sdy is the other prior with it."
)

headSection <- function(study, from) {
  r <- study$results
  given <- function(column) toString(unique(stats::na.omit(r[[column]])))
  own <- r$package == "dbarts"
  failed <- sum(r$status != "ok")
  c(
    para(
      "The study's page is docs/plans/noise-prior-study.md, and the rules are those",
      "of the noise list, benchmarks/R/evaluation/README.md. The order below is the",
      "page's. Nothing here is recommended: whether to change the default is the",
      "maintainer's to judge."
    ),
    para(sprintf(
      paste(
        "Made from %s: %s fits, %s of them failed. dbarts %s, build %s, R %s, %s;",
        "commit %s."
      ),
      basename(from),
      format(nrow(r), big.mark = ","),
      if (failed == 0L) "none" else failed,
      toString(unique(r$version[own])),
      toString(unique(stats::na.omit(r$build[own]))),
      given("R"),
      given("platform"),
      given("commit")
    )),
    para(sprintf(
      paste(
        "%d versions were each compared with today's prior. %s comparisons on the",
        "simulated settings are held together; apart from these the %d means over the",
        "%d real outcomes, and apart again the %d single outcomes. With each other are",
        "compared only the two noise priors at the same k: %d comparisons, held together",
        "apart from all else."
      ),
      nrow(study$pairs),
      format(study$count, big.mark = ","),
      nrow(study$pairs),
      length(study$outcomes),
      nrow(study$pairs) * length(study$outcomes),
      nrow(study$sameK)
    )),
    para(howToRead),
    para(scoreAid),
    para(rowsWorthText(study$scored)),
    para(namesSaid),
    para(movedSaid(study))
  )
}

# What the control shows of the means.
movedSaid <- function(study) {
  m <- study$moved
  if (nrow(m) == 0L) {
    return(c(
      "The control, today's prior on other seeds and from another start, differed from",
      "today's prior on none of the means, at the level of the pairs."
    ))
  }
  each <- eachRow(m, function(r) {
    paste0(measureCalled[[r$measure]], ", ", placeOf(r$setting))
  })
  c(
    "Seeds or the start of the chains alone moved these means, by the control's",
    paste0(
      "interval at the level of the pairs: ",
      paste(each, collapse = "; "),
      "."
    ),
    "By how much stands beside every word there."
  )
}

# Of each mean the versions whose log score is touched by a setting where it broke
# down, "all" where today's prior did, and those settings.
touchedMeans <- function(study) {
  lapply(noiseFamilies, function(over) {
    own <- study$broken[study$broken$setting %in% over, ]
    if (nrow(own) == 0L) {
      return(NULL)
    }
    list(
      arms = if ("default" %in% own$arm) "all" else unique(own$arm),
      settings = unique(own$setting)
    )
  })
}

touchedText <- function(study) {
  touched <- Filter(Negate(is.null), touchedMeans(study))
  each <- vapply(
    names(touched),
    function(family) {
      t <- touched[[family]]
      who <- if (identical(t$arms, "all")) "all versions" else toString(t$arms)
      sprintf("%s: %s, by %s", family, who, toString(t$settings))
    },
    ""
  )
  if (length(each) == 0L) "on neither mean" else paste(each, collapse = "; ")
}

# Where the log score broke down, and which means that touches.
brokenSection <- function(study) {
  broken <- study$broken
  settings <- intersect(names(trueSpreads), broken$setting)
  rows <- lapply(settings, function(name) {
    arms <- broken$arm[broken$setting == name]
    versions <- setdiff(arms, "default")
    own <- vapply(noiseFamilies, function(over) name %in% over, NA)
    c(
      escaped(placeOf(name)),
      if ("default" %in% arms) "yes" else "no",
      if (length(versions) == nrow(study$pairs)) {
        "all"
      } else if (length(versions) == 0L) {
        "none"
      } else {
        toString(versions)
      },
      if (any(own)) paste("the", names(own)[own], "mean") else "neither"
    )
  })
  c(
    tagged("h3", "Where the log score has broken down"),
    para(
      "It has in a setting where today's prior or the version has a lower mean log",
      "score than one normal. The words stand. On a mean that is touched the errors of",
      "f and of log s are to be read in place of the log score. The setting nothing is",
      "left out of this: one normal is the true model there."
    ),
    para(paste0("Touched: ", touchedText(study), ".")),
    if (length(rows) > 0L) {
      tableOf(
        c("where", "today's prior", "versions", "mean touched"),
        rows,
        "Settings with a lower mean log score than one normal"
      )
    }
  )
}

curvesSection <- function(study) {
  columns <- shortly(spreadsShown)
  c(
    tagged("h3", "On the two means"),
    para(
      "The flat mean is over the four settings with constant noise, the both mean over",
      "the four called both. The list has none of coverage, and none over all settings."
    ),
    meansFigure(
      study$d,
      meanMeasures,
      gridLines,
      spreadsShown,
      columns,
      paste(
        "Each measure on the two means, against the spread; bars are the",
        "intervals.",
        paste(howToSee, collapse = " ")
      )
    ),
    para(
      "One setting can blur a mean. On constant noise a large ratio can be two small",
      "errors: read the log score beside it."
    ),
    lapply(meanMeasures, function(measure) {
      differenceTable(
        study$d,
        gridLines,
        columns,
        measure,
        unname(familyNames),
        paste0("The two means, ", measureCalled[[measure]], ", by spread")
      )
    }),
    brokenSection(study),
    tagged("h3", "In each of the 14 settings"),
    para(
      "The settings stand in the order of how much their noise truly varies: the",
      "number after a name is the sd of log s over its rows."
    ),
    lapply(names(noiseMeasures), function(measure) {
      c(
        placesFigure(
          study$d,
          measure,
          names(trueSpreads),
          settingTitles(),
          paste0(
            "The ",
            measureCalled[[measure]],
            unitsOf[[measure]],
            ", in each setting, against the spread. ",
            pointsAsBefore
          )
        ),
        differenceTable(
          study$d,
          gridLines,
          columns,
          measure,
          names(trueSpreads),
          paste0("The 14 settings, ", measureCalled[[measure]], ", by spread")
        )
      )
    })
  )
}

wordShown <- function(word) {
  if (word == "none") "none detected" else wordText(word)
}

# Why a corrected word is not the plain one. What it was before failed fits withheld it
# is compared, so that these are not put down to the sampler.
causesCalled <- c("maybe the sampler", "the way to average", "failed fits")
causeOf <- function(r) {
  if (r$left.word != r$first) {
    causesCalled[1L]
  } else if (r$word == r$first) {
    causesCalled[2L]
  } else {
    causesCalled[3L]
  }
}

correctedSection <- function(study) {
  columns <- shortly(spreadsShown)
  d <- study$corrected
  places <- c(unname(familyNames), names(trueSpreads))
  shares <- lapply(names(trueSpreads), function(name) {
    r <- study$scored[
      study$scored$problem == name & study$scored$status == "ok",
    ]
    share <- function(measure) {
      v <- tapply(r[[chainVariances[[measure]]]], r$arm, mean) /
        tapply(r[[noiseMeasures[[measure]]]]^2, r$arm, mean)
      v <- 100 * v[c("default", study$pairs$arm)]
      ends <- c(which.min(v), which.max(v))
      c(
        sprintf("%.1f", v[["default"]]),
        sprintf("%.1f (%s)", v[ends], vapply(names(v)[ends], armCalled, ""))
      )
    }
    c(labelsOf(name)[[1L]], share("error"), share("sdError"))
  })
  spanned <- function(r, prefix) {
    own <- r
    for (part in c("estimate", "lo", "hi", "word")) {
      own[[part]] <- r[[paste0(prefix, part)]]
    }
    if (is.infinite(own$hi)) {
      return("no bound")
    }
    cells <- differenceCells(own)
    paste0(cells[1L], " ", cells[2L], "<br>", under(wordShown(own$word)))
  }
  differ <- study$differ
  differ <- differ[order(match(differ$setting, places)), ]
  rows <- lapply(seq_len(nrow(differ)), function(i) {
    r <- differ[i, ]
    c(
      escaped(r$arm),
      escaped(measureCalled[[r$measure]]),
      escaped(placeOf(r$setting)),
      spanned(r, "plain."),
      spanned(r, "left."),
      spanned(r, ""),
      causeOf(r)
    )
  })
  causes <- factor(eachRow(differ, causeOf), causesCalled)
  causes <- as.vector(table(causes))
  c(
    para("What is estimated:"),
    tagged(
      "ol",
      vapply(correctionLines, function(l) tagged("li", escaped(l)), "")
    ),
    para(nearZeroLines),
    para(
      "The words of the study come from the plain comparison, which stands beneath",
      "each corrected one in the tables. Coverage and the log score have no such",
      "correction."
    ),
    tableOf(
      c(
        "",
        c("f: today's", "f: least", "f: most"),
        c("log s: today's", "log s: least", "log s: most")
      ),
      shares,
      paste(
        "How much of the mean squared error comes from the length of the run, in",
        "percent: today's prior, and the versions with the least and the most"
      )
    ),
    meansFigure(
      d,
      names(chainVariances),
      gridLines,
      spreadsShown,
      columns,
      paste(
        "The two errors on the two means with simulation error taken out; bars are",
        "Fieller's intervals.",
        pointsAsBefore
      )
    ),
    lapply(names(chainVariances), function(measure) {
      c(
        placesFigure(
          d,
          measure,
          names(trueSpreads),
          settingTitles(),
          paste0(
            "The ",
            measureCalled[[measure]],
            ", percent, with simulation error taken out, in each setting. ",
            pointsAsBefore
          )
        ),
        differenceTable(
          d,
          gridLines,
          columns,
          measure,
          places,
          paste0(
            "Simulation error taken out, ",
            measureCalled[[measure]],
            ", by spread"
          ),
          plain = study$d
        )
      )
    }),
    lapply(names(chainVariances), function(measure) {
      differenceTable(
        d,
        kLines,
        paste("k", ksShown),
        measure,
        places,
        paste0(
          "Simulation error taken out, ",
          measureCalled[[measure]],
          ", by k"
        ),
        plain = study$d
      )
    }),
    tagged("h3", "Where the two differ in their word"),
    if (length(rows) == 0L) {
      para(sprintf(
        "Nowhere, in %d comparisons of the two errors.",
        nrow(d)
      ))
    } else {
      c(
        para(
          sprintf(
            "In %d of %d comparisons of the two errors. The plain comparison is a mean",
            length(rows),
            nrow(d)
          ),
          "of log ratios, the corrected one a ratio of means in each setting. The column",
          "\"left in\" is that ratio with simulation error left in.",
          sprintf(
            "In %d of them its word is not that with it taken out: there the sampler",
            causes[1L]
          ),
          sprintf(
            "may be the cause. In %d the cause is the other way to average.",
            causes[2L]
          ),
          if (causes[3L] > 0L) {
            sprintf(
              "In %d the word is withheld with it taken out, since fits failed.",
              causes[3L]
            )
          }
        ),
        tableOf(
          c("version", "", "where", "plain", "left in", "taken out", "cause"),
          rows,
          "The comparisons whose word changes"
        )
      )
    }
  )
}

realSection <- function(study) {
  columns <- shortly(spreadsShown)
  places <- c("mean", "ranks", study$outcomes)
  called <- function(place) {
    if (place %in% study$outcomes) {
      sprintf("%s, %s rows", placeOf(place), noiseProblems[[place]]$rows)
    } else {
      placeOf(place)
    }
  }
  lead <- study$real[study$real$setting == "mean", ]
  beside <- study$real[study$real$setting == "ranks", ]
  unlike <- lead$word != beside$word[match(lead$arm, beside$arm)]
  titles <- vapply(c("mean", study$outcomes), placeOf, "")
  c(
    para(
      "One measure, the log score. The mean over the outcomes leads, and the signed",
      "ranks stand beside it. A few extreme rows can lead the mean, so the two are",
      "read together with every outcome. The means, and the outcomes, are held",
      "together each apart from all else. Outcomes stand by their training rows."
    ),
    placesFigure(
      study$real,
      "score",
      c("mean", study$outcomes),
      titles,
      paste(
        "The log score over the real outcomes and on each, against the spread.",
        pointsAsBefore
      )
    ),
    differenceTable(
      study$real,
      gridLines,
      columns,
      "score",
      places,
      "The real outcomes, log score, by spread",
      called = called
    ),
    para(
      if (any(unlike)) {
        sprintf(
          "The signed ranks have another word than the mean for %s.",
          listed(lead$arm[unlike])
        )
      } else {
        "The signed ranks have the mean's word for every version."
      }
    )
  )
}

kSection <- function(study) {
  columns <- paste("k", ksShown)
  places <- function(measure) {
    if (measure %in% meanMeasures) {
      c(unname(familyNames), names(trueSpreads))
    } else {
      names(trueSpreads)
    }
  }
  c(
    para(
      "Three larger k under two noise priors. This asks only whether the choice of",
      "the noise prior depends on k. A gain from a larger k may be as large with",
      "constant noise. The lines are against today's prior at k of 2, so they mix what",
      "k does with what the noise prior does. Section 8 has the two noise priors at",
      "the same k."
    ),
    meansFigure(
      study$d,
      meanMeasures,
      kLines,
      ksShown,
      ksShown,
      paste(
        "Each measure on the two means, against k; bars are the intervals.",
        pointsAsBefore
      )
    ),
    lapply(names(noiseMeasures), function(measure) {
      differenceTable(
        study$d,
        kLines,
        columns,
        measure,
        places(measure),
        paste0("By k, ", measureCalled[[measure]])
      )
    }),
    differenceTable(
      study$real,
      kLines,
      columns,
      "score",
      c("mean", "ranks", study$outcomes),
      "By k, log score on the real outcomes"
    )
  )
}

runsSection <- function(study) {
  r <- study$results
  isReal <- r$problem %in% study$outcomes
  shown <- c("default", study$pairs$arm, controlArm)
  shareOf <- function(s, column) {
    sprintf("%.1f", 100 * mean(s[[column]], na.rm = TRUE))
  }
  rows <- lapply(shown, function(arm) {
    own <- r$arm == arm
    parts <- lapply(list(!isReal, isReal), function(part) {
      s <- r[own & part & r$status == "ok", ]
      ratio <- if (arm == "default") {
        1
      } else {
        timeRatio(r[part, ], arm, "default")
      }
      c(
        sprintf("%.2f", ratio),
        shareOf(s, "f.missed"),
        shareOf(s, "sd.missed")
      )
    })
    c(
      escaped(armCalled(arm)),
      unlist(parts),
      format(sum(r$status[own] != "ok")),
      format(sum(r$warnings[own] > 0, na.rm = TRUE))
    )
  })
  failed <- r[r$status != "ok", ]
  key <- unique(failed[c("arm", "problem")])
  failures <- lapply(seq_len(nrow(key)), function(i) {
    own <- r[r$arm == key$arm[i] & r$problem == key$problem[i], ]
    first <- own$status[own$status != "ok"][1L]
    c(
      escaped(armCalled(key$arm[i])),
      escaped(placeOf(key$problem[i])),
      sprintf("%d of %d", sum(own$status != "ok"), nrow(own)),
      escaped(substr(first, 1L, 60L))
    )
  })
  held <- placesOf(study)
  moved <- held[!is.na(held$finished) & held$finished != held$first, ]
  c(
    tableOf(
      c(
        "version",
        c("time", "f missed", "log s missed"),
        c("time, real", "f missed", "log s missed"),
        c("failed", "warned")
      ),
      rows,
      paste(
        "Processor time over today's, on the simulated settings and then on the real",
        "sets; the percent of new rows, of 250 at most, that miss an R-hat below 1.01",
        "with over 400 bulk and tail draws, of f and of log s; fits that failed and",
        "that warned"
      )
    ),
    if (length(failures) == 0L) {
      para("No fit failed.")
    } else {
      c(
        para(
          "A failed fit is scored as one normal, the training mean and sd. A word in",
          "favor of a version that failed stands only if the comparison where both",
          "finished has it too."
        ),
        tableOf(
          c("version", "where", "failed", "the first"),
          failures,
          "Failures"
        )
      )
    },
    if (nrow(moved) > 0L) {
      tableOf(
        c("version", "", "where", "scored as one normal", "both finished"),
        lapply(seq_len(nrow(moved)), function(i) {
          m <- moved[i, ]
          c(
            escaped(m$arm),
            escaped(measureCalled[[m$measure]]),
            escaped(placeOf(m$setting)),
            escaped(wordShown(m$first)),
            escaped(wordShown(m$finished))
          )
        }),
        "Where failed fits change the word"
      )
    }
  )
}

# The mean of a measure at a place by itself: over a family the settings count
# equally, and an error's is the mean of its logs.
ownAt <- function(scored, arm, measure, place) {
  family <- match(place, familyNames)
  over <- if (is.na(family)) place else noiseFamilies[[family]]
  r <- scored[scored$arm == arm & scored$problem %in% over, ]
  if (!all(over %in% r$problem)) {
    return(NA_real_)
  }
  to <- if (!is.na(family)) scaleOf(measure) else identity
  own <- mean(tapply(to(r[[noiseMeasures[[measure]]]]), r$problem, mean))
  if (!is.na(family) && measure %in% errorMeasures) exp(own) else own
}

apartSection <- function(study) {
  scored <- study$scored
  places <- c(unname(familyNames), names(trueSpreads))
  control <- study$control
  controlCell <- function(measure, place) {
    r <- control[control$measure == measure & control$setting == place, ]
    if (nrow(r) == 0L) {
      return("")
    }
    to <- if (measure == "score") {
      c("%+.4f", 1)
    } else {
      c("%+.1f", 100)
    }
    scale <- as.numeric(to[2L])
    value <- if (measure %in% errorMeasures) {
      percent(r$estimate)
    } else {
      scale * r$estimate
    }
    error <- if (is.na(r$error)) "" else sprintf(" (%.2g)", scale * r$error)
    paste0(sprintf(to[1L], value), error)
  }
  yardsticks <- accuracyLists$noise$yardsticks
  shown <- c("default", controlArm, yardsticks)
  c(
    para(
      "The control is today's prior on other seeds, its chains started from the sd",
      "of y. It is in no pair and gets no word: a difference here is chance and the",
      "start of the chains."
    ),
    para(movedSaid(study)),
    tableOf(
      c("", measureCalled),
      lapply(c(places, "mean", study$outcomes), function(place) {
        cells <- vapply(names(noiseMeasures), controlCell, "", place = place)
        c(escaped(placeOf(place)), cells)
      }),
      paste(
        "The control less today's prior, with its Monte Carlo error in parentheses:",
        "errors in percent, coverage in points"
      )
    ),
    para(
      "The yardsticks are shown and never compared: one normal, BART with one sd for",
      "all rows, an additive model of f and of log s, and the truth."
    ),
    lapply(names(noiseMeasures), function(measure) {
      real <- if (measure == "score") study$outcomes
      over <- if (measure %in% meanMeasures) places else names(trueSpreads)
      tableOf(
        c("", "today's", "control", yardsticks),
        lapply(c(over, real), function(place) {
          own <- vapply(
            shown,
            function(arm) {
              ownCell(ownAt(scored, arm, measure, place), measure)
            },
            ""
          )
          c(escaped(placeOf(place)), own)
        }),
        paste0("Each by itself: ", measureCalled[[measure]])
      )
    })
  )
}

amountOf <- function(value, measure) {
  if (is.infinite(value)) {
    "no bound"
  } else if (value == 0) {
    "none"
  } else if (measure == "score") {
    sprintf("%.4f", value)
  } else if (measure %in% coverages) {
    sprintf("%.1f points", value)
  } else {
    sprintf("%.1f%%", value)
  }
}

allowedSection <- function(study) {
  allowed <- allowedOf(study)
  cell <- function(r) {
    if (nrow(r) == 0L) {
      return("")
    }
    paste0(
      "gain ",
      amountOf(r$gain, r$measure),
      "<br>loss ",
      amountOf(r$loss, r$measure)
    )
  }
  arms <- study$pairs$arm
  inSettings <- lapply(arms, function(arm) {
    cells <- vapply(
      names(noiseMeasures),
      function(measure) {
        w <- allowed$worst
        r <- w[w$arm == arm & w$measure == measure, ]
        paste0(escaped(placeOf(r$setting)), "<br>", cell(r))
      },
      ""
    )
    c(escaped(arm), cells)
  })
  c(
    para(
      "The ends of the intervals above, for each of the versions: the most by which",
      "it may yet do better than today's prior and the most by which it may do worse.",
      "\"None\": the interval leaves none that way. Of a coverage it is how much nearer",
      "to 95, or farther from it."
    ),
    meansTable(
      rbind(allowed$means, allowed$real),
      arms,
      cell,
      "On the two means, and on the mean over the real outcomes"
    ),
    tableOf(
      c("version", measureCalled),
      inSettings,
      "In the setting where the loss could be largest, for each measure"
    )
  )
}

# "error of log s, falling: +8.1 percent [+2.0, +14.6]"
amountText <- function(r) {
  cells <- differenceCells(r)
  unit <- if (r$measure %in% errorMeasures) {
    " percent"
  } else if (r$measure %in% coverages) {
    " points"
  } else {
    ""
  }
  own <- if (r$measure %in% coverages) {
    sprintf(", %.1f against %.1f percent", 100 * r$own, 100 * r$other)
  } else {
    ""
  }
  interval <- if (is.na(r$lo) || r$lo == r$hi) "" else paste0(" ", cells[2L])
  moved <- movedText(r)
  sprintf(
    "%s, %s: %s%s%s%s%s",
    measureCalled[[r$measure]],
    placeOf(r$setting),
    cells[1L],
    unit,
    interval,
    own,
    if (nzchar(moved)) paste0(" (", moved, ")") else ""
  )
}

# The amounts of a version's places with a word, and those where none was given.
amountsAt <- function(places, arm, word) {
  p <- places[places$arm == arm & places$word %in% word, ]
  if (nrow(p) == 0L) {
    return("nowhere")
  }
  paste(eachRow(p, function(r) escaped(amountText(r))), collapse = "<br>")
}

sidesTable <- function(places, arms, caption) {
  rows <- lapply(arms, function(arm) {
    c(
      escaped(arm),
      amountsAt(places, arm, "better"),
      amountsAt(places, arm, "worse"),
      amountsAt(places, arm, c("apart", "withheld", "unresolved"))
    )
  })
  tableOf(c("version", "better", "worse", "not told"), rows, caption)
}

# Of each version a cell on each mean: the three measures on the two, and the mean
# over the real outcomes.
meansTable <- function(d, arms, cell, caption) {
  rows <- lapply(arms, function(arm) {
    cells <- lapply(unname(familyNames), function(place) {
      vapply(
        meanMeasures,
        function(measure) cell(rowAt(d, arm, measure, place)),
        ""
      )
    })
    c(escaped(arm), unlist(cells), cell(rowAt(d, arm, "score", "mean")))
  })
  tableOf(
    c(
      "version",
      paste("flat:", measureCalled[meanMeasures]),
      paste("both:", measureCalled[meanMeasures]),
      "real: log score"
    ),
    rows,
    caption
  )
}

# What the page's table has the report say, each row that holds.
resultsSection <- function(study) {
  found <- resultsOf(study)
  places <- found$places
  count <- nrow(study$pairs)
  tried <- sprintf(
    paste(
      "%d versions were tried: the largest gain seen is likely flattered by",
      "chance."
    ),
    count
  )
  singleTitle <- "Better in single settings or outcomes alone, worse nowhere"
  ends <- found$best
  endText <- function(end, low, high) {
    if (end == "low") {
      low
    } else if (end == "high") {
      high
    } else {
      "no"
    }
  }
  bestRows <- lapply(seq_len(nrow(ends)), function(i) {
    e <- ends[i, ]
    called <- paste0(
      familyTitles[[e$setting]],
      ": ",
      measureCalled[[e$measure]]
    )
    if (is.na(e$arm)) {
      return(c(escaped(called), "no version is better", "", "", ""))
    }
    c(
      escaped(called),
      escaped(e$arm),
      if (e$measure == "score") {
        sprintf("%+.4f", e$estimate)
      } else {
        sprintf("%+.1f%%", percent(e$estimate))
      },
      endText(e$spreadEnd, "yes, the narrowest", "yes, the widest"),
      endText(e$centerEnd, "yes, the lowest", "yes, the highest")
    )
  })
  narrow <- any(
    ends$setting == familyNames[["flat"]] & ends$spreadEnd == "low"
  )
  kRows <- lapply(seq_len(nrow(found$k)), function(i) {
    k <- found$k[i, ]
    d <- sameKRows(study, k$measure, k$setting)
    c(
      paste0(familyTitles[[k$setting]], ": ", measureCalled[[k$measure]]),
      eachRow(d, cellOf),
      if (k$changes) "yes" else "not detected"
    )
  })
  c(
    para(
      "\"Better\" and \"worse\" mean detected, by the list's rules for words and for",
      "failed fits, and nothing more: no size is a bar. A mean is one of the two over",
      "families of settings, in any of its three measures. \"Nowhere\" is over the two",
      "means, the 14 settings, the mean over the real outcomes and each of these."
    ),
    para(paste0(
      "The log score has broken down in a setting of a mean: ",
      touchedText(study),
      ". The words stand."
    )),
    tagged("h3", "Better on a mean"),
    if (found$none) {
      c(
        para(
          sprintf(
            "None of the %d versions was better than today's prior on either mean.",
            count
          ),
          "That is not proof that today's prior is best: section 7 has what the",
          "intervals still allow each way."
        ),
        if (length(found$held) > 0L) {
          para(sprintf(
            "On a mean no word is given for %s: fits failed, or there is no bound.",
            listed(found$held)
          ))
        },
        local({
          if (length(c(found$single, found$both)) == 0L) {
            para("No version did better in a single setting or real outcome.")
          } else if (length(found$single) > 0L) {
            sidesTable(places, found$single, singleTitle)
          }
        })
      )
    },
    if (length(found$better) > 0L) {
      c(
        para(
          if (found$several) {
            sprintf(
              paste(
                "%d versions were better on at least one mean and worse nowhere, in",
                "the order of the grid, which is no ranking."
              ),
              length(found$better)
            )
          } else {
            "One version was better on at least one mean and worse nowhere."
          },
          tried
        ),
        meansTable(places, found$better, cellOf, "Their numbers on the means"),
        sidesTable(places, found$better, "Where each did better")
      )
    },
    if (length(found$mixed) > 0L) {
      c(
        para(
          sprintf(
            "%s better on a mean and worse somewhere.",
            if (length(found$mixed) == 1L) {
              "One version was"
            } else {
              sprintf("%d versions were", length(found$mixed))
            }
          ),
          "Both amounts stand side by side, and where each arises.",
          tried
        ),
        sidesTable(places, found$mixed, "Better on a mean, worse somewhere")
      )
    },
    tagged("h3", "Worse and nowhere better"),
    if (length(found$worse) == 0L) {
      para("None.")
    } else {
      sidesTable(places, found$worse, "Worse somewhere, better nowhere")
    },
    if (!found$none && length(found$single) > 0L) {
      c(
        tagged("h3", singleTitle),
        para("These were better on neither mean."),
        sidesTable(places, found$single, singleTitle)
      )
    },
    if (length(found$both) > 0L) {
      c(
        tagged(
          "h3",
          "Better in single settings or outcomes alone, worse in others"
        ),
        para(
          "These were better on neither mean, which is what \"mixed\" is kept for. Both",
          "amounts stand side by side."
        ),
        sidesTable(
          places,
          found$both,
          "Better in single settings or outcomes alone, worse in others"
        )
      )
    },
    para(sprintf(
      "Neither better nor worse anywhere: %s.",
      if (length(found$nothing) == 0L) "none" else listed(found$nothing)
    )),
    tagged("h3", "Whether the best lies at an end of the grid"),
    para(
      "On each mean and measure the best is told only among versions of the grid that",
      "are better there than today's prior: it is the one of these with the best",
      "estimate. Where none is better, none is the best. Ends of the spreads and of",
      "the centers stand apart. Nothing is known beyond an end."
    ),
    tableOf(
      c(
        c("", "the best", "its difference"),
        c("at an end of the spreads", "at an end of the centers")
      ),
      bestRows,
      "The best on each mean and measure"
    ),
    if (narrow) {
      para(
        "On flat noise the narrowest should do best, which proves nothing."
      )
    },
    tagged("h3", "Whether the order of the two noise priors changes with k"),
    para(
      sprintf(
        "The two are compared at the same k: %d comparisons, held together apart from",
        nrow(study$sameK)
      ),
      "all others, and for k of 2 those of the study. The order changes where one k has",
      "\"better\" and another \"worse\". If it does, the answers hold for k of 2 only.",
      "Choosing k needs a study over all continuous fits."
    ),
    tableOf(
      c("", paste("k", ksShown), "changes"),
      kRows,
      "The prior of spread .26 at the sd of y less today's noise prior, at the same k"
    )
  )
}

# How many places of each kind a version has a word at, with the amounts on the means:
# "flat: error of log s -25.1% (log score +0.0010); 4 settings". On constant noise a
# large ratio can be two small errors, so the log score stands beside it.
brieflyAt <- function(places, arm, word) {
  p <- places[places$arm == arm & places$word == word, ]
  if (nrow(p) == 0L) {
    return("nowhere")
  }
  isMean <- p$setting %in% c(familyNames, "mean")
  means <- eachRow(p[isMean, ], function(r) {
    unit <- if (r$measure %in% errorMeasures) "%" else ""
    where <- if (r$setting == "mean") "real" else familyTitles[[r$setting]]
    beside <- if (r$measure == "sdError" && where == "flat") {
      score <- rowAt(places, arm, "score", r$setting)
      paste("log score", differenceCells(score)[1L])
    }
    moved <- movedText(r)
    beside <- c(beside, if (nzchar(moved)) moved)
    beside <- if (length(beside) > 0L) {
      paste0(" (", paste(beside, collapse = "; "), ")")
    }
    called <- paste0(where, ": ", measureCalled[[r$measure]], " ")
    paste0(called, differenceCells(r)[1L], unit, beside)
  })
  counted <- function(own, one, many) {
    n <- length(unique(p$setting[own]))
    if (n > 0L) paste(n, if (n == 1L) one else many)
  }
  single <- c(
    counted(p$setting %in% names(trueSpreads), "setting", "settings"),
    counted(startsWith(p$setting, "real-"), "real outcome", "real outcomes")
  )
  paste(c(means, single), collapse = "; ")
}

# The first page: the page's table of results with what holds of each row, and a line
# for each version that was better or worse anywhere.
firstPage <- function(study) {
  found <- resultsOf(study)
  named <- function(arms) if (length(arms) == 0L) "no" else toString(arms)
  tried <- sprintf(
    "%d were tried: the largest gain seen is likely flattered by chance",
    nrow(study$pairs)
  )
  isEnd <- nzchar(found$best$spreadEnd) | nzchar(found$best$centerEnd)
  meansAt <- function(rows) {
    paste0(familyTitles[rows$setting], ": ", measureCalled[rows$measure])
  }
  ends <- found$best[isEnd, ]
  ends <- if (all(is.na(found$best$arm))) {
    "no version is better on a mean"
  } else if (nrow(ends) == 0L) {
    "no"
  } else {
    sides <- paste0(
      ifelse(nzchar(ends$spreadEnd), " (spread)", ""),
      ifelse(nzchar(ends$centerEnd), " (center)", "")
    )
    paste0(meansAt(ends), ", ", ends$arm, sides, collapse = "; ")
  }
  turned <- found$k[found$k$changes, ]
  rows <- list(
    c("None is better on either mean", if (found$none) "yes" else "no"),
    c(
      "One is better on a mean, worse nowhere",
      if (found$several) {
        "several, below"
      } else {
        named(found$better)
      }
    ),
    c("Several are", if (found$several) named(found$better) else "no"),
    c("Better on a mean, worse somewhere (mixed)", named(found$mixed)),
    c("Worse, nowhere better", named(found$worse)),
    c("Better only in single places, worse in others", named(found$both)),
    c("The best lies at an end of the grid", ends),
    c(
      "The order of the two noise priors changes with k",
      if (nrow(turned) == 0L) {
        "not detected"
      } else {
        paste(
          "yes, so the answers hold for k of 2 only:",
          toString(meansAt(turned))
        )
      }
    ),
    c(
      "The log score has broken down in a setting of a mean",
      touchedText(study)
    )
  )
  # none is a version that was neither better nor worse
  shown <- names(found$row)[found$row != "nothing"]
  called <- c(
    better = "better",
    mixed = "mixed",
    worse = "worse",
    single = "better, single places",
    both = "better and worse, single places"
  )
  lines <- lapply(shown, function(arm) {
    c(
      arm,
      called[[found$row[[arm]]]],
      brieflyAt(found$places, arm, "better"),
      brieflyAt(found$places, arm, "worse")
    )
  })
  tagged(
    "div",
    tableOf(
      c("result", "holds"),
      lapply(rows, escaped),
      "What the results lead to"
    ),
    if (length(c(found$better, found$mixed)) > 0L) para(paste0(tried, ".")),
    if (length(lines) == 0L) {
      para("No version was better or worse than today's prior anywhere.")
    } else {
      tableOf(
        c("version", "", "better", "worse"),
        lapply(lines, escaped),
        "Each version that was better or worse anywhere, against today's prior"
      )
    },
    class = "first"
  )
}

documentStyle <- c(
  "body { font: 16px/1.45 Georgia, serif; max-width: 44em; margin: 1em auto;",
  "  padding: 0 .8em; color: #111; }",
  "h1 { font-size: 1.5em; } h2 { font-size: 1.25em; margin-top: 2em; }",
  "h3 { font-size: 1.05em; margin-top: 1.5em; }",
  "figure { margin: 1em 0; } figcaption, caption { font-size: .85em; }",
  "figure svg { display: block; width: 100%; height: auto; max-width: 34em; }",
  "caption { text-align: left; padding-bottom: .4em; }",
  ".wide { overflow-x: auto; margin: 1em 0; }",
  "table { border-collapse: collapse; font: 12px/1.3 Helvetica, sans-serif; }",
  "th, td { text-align: left; vertical-align: top; padding: .25em .5em;",
  "  border-bottom: 1px solid #ddd; } td { white-space: nowrap; }",
  "th { font-weight: normal; } thead th { border-bottom: 1px solid #111; }",
  "small { color: #444; }",
  ".first td, .first th { white-space: normal; min-width: 8.5em; }",
  "@media print { body { font-size: 10pt; max-width: none; margin: 0; }",
  "  .wide { overflow: visible; display: inline-block; vertical-align: top;",
  "    margin: .4em 1em .4em 0; } table { font-size: 6.5pt; }",
  "  th, td { padding: .15em .3em; }",
  "  .first { break-after: page; } .first .wide { display: block; }",
  "  figure, tr { break-inside: avoid; } h2, h3, caption { break-after: avoid; }",
  "  figure svg { max-width: 5.2in; max-height: 8.6in; } }"
)

# The whole document, from the study's rows; `from` is the file they came from.
documentOf <- function(study, from) {
  figures$count <- 0L
  sections <- list(
    `Each measure over the spread` = curvesSection,
    `The same with simulation error taken out` = correctedSection,
    `The real outcomes` = realSection,
    `k` = kSection,
    `Time, chains and failures` = runsSection,
    `The control and the yardsticks` = apartSection,
    `The largest gain and the largest loss still allowed` = allowedSection,
    `What the results lead to` = resultsSection
  )
  at <- seq_along(sections)
  links <- sprintf("<a href=\"#part%d\">%s</a>", at, escaped(names(sections)))
  body <- lapply(at, function(i) {
    c(
      sprintf(
        "<h2 id=\"part%d\">%d. %s</h2>",
        i,
        i,
        escaped(names(sections)[i])
      ),
      unlist(sections[[i]](study))
    )
  })
  title <- "The default prior of a variance forest: the results in order of reading"
  c(
    "<!DOCTYPE html>",
    "<html lang=\"en\"><head><meta charset=\"utf-8\">",
    "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">",
    tagged("title", escaped(title)),
    "<style>",
    documentStyle,
    "</style></head><body>",
    tagged("h1", escaped(title)),
    firstPage(study),
    unlist(headSection(study, from)),
    tagged("ol", vapply(links, function(l) tagged("li", l), "")),
    unlist(body),
    tagged("h2", "What the settings leave out"),
    para(noiseLimits),
    "</body></html>"
  )
}

readingAction <- function(args) {
  given <- regmatches(args, regexpr("=", args), invert = TRUE)
  values <- vapply(given, function(g) g[length(g)], "")
  names(values) <- vapply(given, `[`, "", 1L)
  if (
    any(lengths(given) != 2L) || !all(names(values) %in% c("results", "to"))
  ) {
    stop("arguments are results=<file> and to=<file>")
  }
  from <- cutPath(noiseSizes[["full"]])
  if ("results" %in% names(values)) {
    from <- values[["results"]]
  }
  to <- file.path(dirname(from), "noise-prior-reading.html")
  if ("to" %in% names(values)) {
    to <- values[["to"]]
  }
  if (!file.exists(from)) {
    stop("no such file: ", from)
  }
  study <- readStudy(utils::read.csv(from, na.strings = c("NA", "")))
  writeLines(documentOf(study, from), to)
  cat("Written:", to, "\n")
  invisible(study)
}

if (startedAs("noise-prior-reading.R")) {
  readingAction(commandArgs(TRUE))
}
