# The report of a study of noise that differs between rows, and what the noise
# list prints of a pilot and of a run for time. run.R sources this file after
# counts-report-real.R, whose rules for words and whose tables it uses.
#
# In a pair five measures are compared in every setting, and the two errors and
# the log score also in the mean over each family of like settings: 76 in a full
# study, held together at 95 percent (Bonferroni). The real outcomes are held
# together apart from these.

noiseMeasures <- c(
  error = "rmse",
  cover = "cover",
  sdError = "sd.rmse",
  sdCover = "sd.cover",
  score = "logScore"
)

familyNames <- c(
  flat = "the four flat settings",
  both = "the four settings called both"
)

# The means a study of these settings has, in one that cuts its cost with what
# stands in for the setting of 5,000 rows.
noiseMeans <- function(settings) {
  means <- lapply(names(noiseFamilies), function(family) {
    over <- noiseFamilies[[family]]
    if ("both-2500" %in% settings) {
      over[over == "both-5000"] <- "both-2500"
    }
    lapply(c("error", "sdError", "score"), function(measure) {
      list(
        setting = familyNames[[family]],
        measure = measure,
        column = noiseMeasures[[measure]],
        over = over
      )
    })
  })
  do.call(c, means)
}

# What a failed fit gets of one normal; what is read of its chains it has not.
noiseScores <- c(
  c("rmse", "cover", "cover90", "width", "bias"),
  paste0("sd.", c("rmse", "cover", "cover90", "width", "bias")),
  c("logScore", "y.rmse", "crps", "new.cover", "new.width", "n", "tested"),
  outer(
    sprintf(".t%02d", 1:10),
    c("new.cover", "new.width", "sd.bias"),
    function(
      tenth,
      of
    ) {
      paste0(of, tenth)
    }
  )
)

## ------------------------------------------------------------ the wording

scoreAid <- c(
  "Log score: .01 is what a noise sd wrong by 10 percent everywhere costs, or a",
  "mean wrong by .14 of the noise sd; a 95 percent interval then covers 92 or 97.",
  ".06 is an sd 20 percent too small, or all of the variation in mild; .23 is all",
  "of that in both."
)

# The means over the families: of each, what was detected in one sentence and what
# was not in another.
familyText <- function(d, arm, other) {
  what <- c(
    error = "error of f",
    sdError = "error of log s",
    score = "log score"
  )
  isScore <- function(r) r$measure == "score"
  unlist(lapply(unique(d$setting), function(family) {
    f <- d[d$setting == family, ]
    told <- f[f$word %in% c("better", "worse"), ]
    held <- f[f$word == "withheld", ]
    none <- f[f$word %in% c("none", "unresolved"), ]
    each <- eachRow(told, function(r) {
      lower <- if (r$word == "better") "lower" else "higher"
      how <- if (isScore(r)) r$word else lower
      by <- if (isScore(r)) byText(r, "") else byPercent(r)
      sprintf("its %s was %s %s", what[[r$measure]], how, by)
    })
    allowed <- eachRow(none, function(r) {
      span <- if (isScore(r)) betweenText(r, "") else allowedText(r, arm)
      sprintf("%s (%s)", what[[r$measure]], span)
    })
    c(
      if (nrow(told) > 0L) {
        sprintf(
          "On average over %s %s differed from %s: %s.",
          family,
          arm,
          other,
          paste(each, collapse = "; ")
        )
      },
      if (nrow(none) > 0L) {
        sprintf(
          "On average over %s no difference was detected in %s.",
          family,
          listed(allowed)
        )
      },
      if (nrow(held) > 0L) {
        withheldText(
          listed(unname(what[held$measure])),
          paste("the mean over", family)
        )
      }
    )
  }))
}

# The paragraph of one pair on the simulated settings: the means, then each
# measure over the settings, so that a loss stands beside a mean.
noisePairText <- function(d) {
  arm <- nameOf(d$arm[1L])
  isMean <- d$setting %in% familyNames
  own <- function(text) {
    text[] <- paste0(arm, text)
    text
  }
  say <- function(measure, ...) {
    measureText(d[d$measure == measure & !isMean, ], ...)
  }
  sayError <- function(measure, what) {
    say(
      measure,
      function(r) paste(byPercent(r), "in", labelsOf(r$setting)),
      own(c(
        better = paste0("'s ", what, " was lower"),
        worse = paste0("'s ", what, " was higher")
      )),
      what,
      own(" may be up to %s percent worse")
    )
  }
  sayCover <- function(measure, of) {
    say(
      measure,
      coverText,
      coverBegins(arm, paste("intervals of", of)),
      paste("the coverage of", of),
      own("'s may be up to %s points farther from 95")
    )
  }
  c(
    familyText(d[isMean, ], arm, nameOf(d$against[1L])),
    sayError("error", "error of f"),
    sayCover("cover", "f"),
    sayError("sdError", "error of log s"),
    sayCover("sdCover", "log s"),
    say(
      "score",
      function(r) paste(byText(r, ""), "in", labelsOf(r$setting)),
      own(c(
        better = "'s log score was better",
        worse = "'s log score was worse"
      )),
      "log score",
      own(" may be up to %s worse")
    ),
    finishedText(
      d,
      function(r) {
        what <- c(
          error = "the error of f",
          cover = "the coverage of f",
          sdError = "the error of log s",
          sdCover = "the coverage of log s",
          score = "the log score"
        )
        paste(what[[r$measure]], "in", labelsOf(r$setting))
      },
      "one normal"
    )
  )
}

# The paragraph on the real outcomes: their mean, the signed ranks where those
# would have had another word, and every outcome that did better or worse.
noiseRealText <- function(pair, lost = 0L) {
  arm <- nameOf(pair$arm)
  s <- pair$sources
  lead <- s[s$setting == "mean", ]
  over <- sprintf("Over the %d real outcomes", lead$sets)
  said <- if (lead$word == "withheld") {
    withheldText("log score", "the mean over the real outcomes")
  } else if (lead$word %in% c("better", "worse")) {
    sprintf(
      "%s %s's log score was %s than %s's on average, %s.",
      over,
      arm,
      lead$word,
      nameOf(pair$against),
      byText(lead, "")
    )
  } else {
    sprintf(
      "%s no difference in log score was detected on average (%s).",
      over,
      betweenText(lead, "")
    )
  }
  beside <- s[s$setting == "ranks", ]
  unlike <- beside[beside$word != lead$word, ]
  c(
    if (lost > 0L) {
      sprintf(
        "%d of the study's real outcomes are not in this: their files changed.",
        lost
      )
    },
    said,
    if (nrow(unlike) > 0L) {
      sprintf(
        "By the signed ranks the word would have been: %s (%s).",
        wordText(unlike$word),
        betweenText(unlike, "")
      )
    } else {
      "The signed ranks agree."
    },
    outcomesText(pair$outcomes, arm, ""),
    finishedText(lead, function(r) sourceResults[["mean"]], "one normal"),
    finishedText(
      pair$outcomes,
      function(r) labelsOf(r$setting),
      "one normal"
    )
  )
}

# The training rows with which the default would have an error lower by 1, 5 and 10
# percent than it has with 500, by its own errors at 200, 500 and 5,000 rows. NULL
# where the study lacks one of them.
rowsWorth <- function(results) {
  names <- c("both-200", "both", "both-5000")
  if (!names[3L] %in% results$problem) {
    names[3L] <- "both-2500"
  }
  own <- results[results$arm == "default" & results$problem %in% names, ]
  if (!all(names %in% own$problem)) {
    return(NULL)
  }
  rows <- vapply(names, function(name) noiseProblems[[name]]$rows, 0)
  lapply(c(f = "rmse", `log s` = "sd.rmse"), function(column) {
    error <- vapply(
      names,
      function(name) exp(mean(log(own[[column]][own$problem == name]))),
      0
    )
    worth <- rep(NA_real_, 3L)
    if (error[[3L]] < error[[2L]]) {
      slope <- log(rows[[3L]] / rows[[2L]]) / log(error[[2L]] / error[[3L]])
      worth <- rows[[2L]] * (1 - c(0.01, 0.05, 0.1))^-slope
    }
    list(rows = rows, error = error, worth = worth)
  })
}

rowsWorthText <- function(results) {
  worth <- rowsWorth(results)
  if (is.null(worth)) {
    return(
      "What a gain is worth in rows needs both at 200, 500 and 5,000 rows."
    )
  }
  said <- vapply(
    names(worth),
    function(of) {
      w <- worth[[of]]
      at <- sprintf(
        "The default's error of %s in both was %s with %s rows",
        of,
        paste(two(w$error), collapse = ", "),
        paste(format(w$rows, trim = TRUE), collapse = ", ")
      )
      if (anyNA(w$worth)) {
        return(paste0(at, ", and more rows did not lower it."))
      }
      sprintf(
        "%s: at 500, one 1, 5 or 10 percent lower is worth %s more rows.",
        at,
        listed(format(round(w$worth - 500), trim = TRUE))
      )
    },
    ""
  )
  paste(said, collapse = " ")
}

## ------------------------------------------------------------- the tables

noiseTitles <- c(
  measureTitles[c("error", "cover")],
  sdError = "RMSE of log s: difference in percent",
  sdCover = "Coverage of log s, points from 95: difference in points",
  score = "Log score of a new y, less that of the truth: difference"
)

# The table that is read first: each setting and mean of a pair in a line, each
# measure's difference with a mark where there is a word for it.
marks <- c(
  better = "+",
  worse = "-",
  apart = "?",
  withheld = "x",
  unresolved = "x"
)

firstTable <- function(d) {
  settings <- unique(d$setting)
  settings <- settings[order(!settings %in% familyNames)]
  lines <- lapply(settings, function(name) {
    cells <- vapply(
      names(noiseMeasures),
      function(measure) {
        r <- d[d$setting == name & d$measure == measure, ]
        if (nrow(r) == 0L) {
          return("")
        }
        mark <- if (r$word %in% names(marks)) marks[[r$word]] else " "
        cell <- if (measure %in% coverages) {
          sprintf("%.1f, %.1f", 100 * r$own, 100 * r$other)
        } else {
          differenceCells(r)[1L]
        }
        paste(cell, mark)
      },
      ""
    )
    c(labelsOf(name), cells)
  })
  printLines(
    lines,
    c("setting", "f, %", "covers f", "log s, %", "covers log s", "log score")
  )
}

firstLegend <- c(
  "The errors of f and of log s: the first version's less the second's, in",
  "percent; below 0 it is lower. Coverage: of each in turn, 95 being nominal. Log",
  "score: above 0 the first version's is better. After a number: + the first did",
  "better, - worse, ? their coverage differs and which is farther from 95 was not",
  "told, x no word is given: fits failed, or the interval has no bound. No mark: no",
  "difference was detected."
)

# The mean and the signed ranks, and then every outcome, from the fewest training
# rows to the most.
noiseRealTable <- function(pair) {
  s <- pair$sources
  over <- lapply(seq_len(NROW(s)), function(i) {
    c(sourceResults[[s$setting[i]]], "", "", "", "", differenceCells(s[i, ]))
  })
  d <- pair$outcomes
  each <- lapply(seq_len(NROW(d)), function(i) {
    r <- d[i, ]
    values <- sprintf("%.4g", c(r$own, r$other))
    c(labelsOf(r$setting), r$rows, r$sets, values, differenceCells(r))
  })
  printLines(
    c(over, each),
    c(
      c("outcome", "training rows", "splits", pair$arm, pair$against),
      c("difference", "together", "")
    )
  )
}

noiseColumns <- list(
  leading = c("rmse", "cover", "sd.rmse", "sd.cover", "logScore"),
  beside = c("bias", "width", "sd.width", "new.cover", "new.width"),
  real = c("logScore", "y.rmse", "crps", "new.cover", "new.width")
)

# By tenths of the rows, from those of least noise: the true noise in a simulated
# setting, that of the forecast in a real one.
tenthsTable <- function(results, settings, of, form) {
  columns <- sprintf("%s.t%02d", of, 1:10)
  if (!all(columns %in% names(results))) {
    return(invisible())
  }
  lines <- linesBy(results, settings, function(s, label, arm) {
    means <- colMeans(s[columns], na.rm = TRUE)
    if (!anyNA(means)) {
      list(c(label, arm, form(means)))
    }
  })
  printLines(lines, c("setting", "arm", 1:10))
}

noisePanels <- list(
  error = list("RMSE of f, percent", percent),
  cover = list("coverage of f, points", function(x) 100 * x),
  sdError = list("RMSE of log s, percent", percent),
  sdCover = list("coverage of log s, points", function(x) 100 * x),
  score = list("log score", identity)
)

## ------------------------------------------------------------- the report

noiseLimits <- c(
  "The simulated settings are a guess at what users have: nobody knows how often",
  "noise is flat, nor how strongly it differs where it is not. All their noise is",
  "normal. The real sets are what could be found, not a sample; they say whether",
  "forecasts of other rows of the same files got better or worse. More than half",
  "are of money, where a few extreme rows can outweigh the rest. Every result is",
  "for the shipped chains and draws."
)

# All comparisons of a study with the words that stand, the failed fits scored as
# one normal: `d` on the simulated `settings` and `real`, a list of pairs, on the
# real outcomes, of which the study has `planned`. Beside them the same where both
# versions finished, the scores and the means.
compareNoise <- function(results, rates, pairs, settings, real, planned) {
  means <- noiseMeans(settings)
  scored <- standInRates(results, rates, noiseScores, "one normal")
  ok <- results[results$status == "ok", ]
  compare <- function(results) {
    results <- results[results$problem %in% settings, ]
    d <- compareCounts(results, pairs, settings, noiseMeasures, means)
    # a mean of errors is one of their logs, and is shown as an error
    logs <- d$setting %in% familyNames & d$measure %in% errorMeasures
    d[logs, c("own", "other")] <- exp(d[logs, c("own", "other")])
    d
  }
  finished <- compare(ok)
  all <- list(
    d = confirmCounts(compare(scored), finished, results, means),
    finished = finished,
    scored = scored,
    means = means
  )
  if (length(real) > 0L) {
    onReal <- function(results) {
      results <- results[results$problem %in% real, ]
      shown <- c("mean", "ranks")
      compareReal(results, pairs, realFacts(real), planned, shown)
    }
    all$finishedReal <- onReal(ok)
    all$real <- confirmReal(onReal(scored), all$finishedReal, results)
  }
  all
}

# Takes what countsReport() does; `rates` are the rows of one normal.
noiseReport <- function(
  results,
  rates,
  which,
  question,
  protocol = NULL,
  path = NULL,
  earlier = character(),
  lost = character(),
  tried = NULL
) {
  settings <- intersect(names(noiseProblems), results$problem)
  real <- intersect(settings, realNoiseNames())
  settings <- setdiff(settings, real)
  yardsticks <- intersect(accuracyLists$noise$yardsticks, results$arm)
  candidates <- if (is.null(protocol)) {
    setdiff(unique(results$arm), c("default", yardsticks))
  } else {
    protocol$candidates
  }
  pairs <- countPairs(candidates, isTRUE(protocol$among))
  results <- results[order(match(results$arm, c("default", candidates))), ]
  sameData(results)
  planned <- length(real) + length(lost)
  eachPair <- function(d, f) {
    for (i in seq_len(nrow(pairs))) {
      cat("\n", pairs$arm[i], " less ", pairs$against[i], "\n", sep = "")
      f(d[d$arm == pairs$arm[i] & d$against == pairs$against[i], ])
    }
  }
  all <- compareNoise(results, rates, pairs, settings, real, planned)
  d <- all$d
  finished <- all$finished
  scored <- all$scored

  reportHead(
    noiseList,
    results,
    which,
    question,
    protocol,
    candidates,
    pairs,
    comparisonCount(settings, pairs, noiseMeasures, all$means),
    earlier,
    lost,
    length(real),
    tried
  )
  if (length(real) > 0L) {
    finishedReal <- all$finishedReal
    compared <- all$real
    cat(sprintf(
      "Held together apart from these: means over real outcomes, %d; outcomes, %d.\n",
      nrow(pairs),
      nrow(pairs) * planned
    ))
  }
  failed <- results[results$status != "ok", ]
  cat(sprintf(
    "Failed fits: %d of %d%s\n",
    nrow(failed),
    nrow(results),
    if (nrow(failed) > 0L) {
      ", scored as one normal, with the training mean and sd; listed below"
    } else {
      ""
    }
  ))

  cat("\nThe settings\n")
  eachPair(d, firstTable)
  cat("\n")
  paragraph(firstLegend)
  paragraph(scoreAid)
  paragraph(rowsWorthText(scored))
  if (length(real) > 0L) {
    cat("Real outcomes: log score, the mean over splits\n")
    for (pair in compared) {
      cat("\n", pair$arm, " less ", pair$against, "\n", sep = "")
      noiseRealTable(pair)
    }
    cat("\n")
    paragraph(scoreAid)
  } else {
    cat("Real outcomes: this size has none\n\n")
  }
  cat("What was found\n")
  for (i in seq_len(nrow(pairs))) {
    arm <- pairs$arm[i]
    against <- pairs$against[i]
    paragraph(
      noisePairText(d[d$arm == arm & d$against == against, ]),
      chainsText(results[results$problem %in% settings, ], arm, against),
      timeText(results[results$problem %in% settings, ], arm, against)
    )
    if (length(real) > 0L) {
      paragraph(
        noiseRealText(compared[[i]], length(lost)),
        timeText(results[results$problem %in% real, ], arm, against)
      )
    }
  }
  if (length(candidates) > 1L) {
    paragraph(sprintf(
      "%d candidates were tried, and they were %s with each other.",
      length(candidates),
      if (isTRUE(protocol$among)) "also compared" else "not compared"
    ))
  }

  if (!is.null(path)) {
    plotCounts(d, path, noisePanels)
    cat("Figure:", path, "\n")
    if (length(real) > 0L) {
      path <- sub("[.]pdf$", "-real.pdf", path)
      plotReal(compared, path, "log score")
      cat("Figure:", path, "\n")
    }
  }

  cat("\nBEHIND THESE\n\nEach measure with its intervals\n")
  eachPair(d, function(p) {
    for (measure in names(noiseMeasures)) {
      measureTable(p, measure, noiseTitles)
    }
  })
  cat("\nEach by itself: means over data sets (Monte Carlo error)\n")
  ownTable(scored, settings, noiseColumns$leading)
  cat("\nBeside: the widths and coverage of a new y, and bias\n")
  ownTable(scored, settings, noiseColumns$beside)
  cat(
    "\nWhat the 95 percent interval of a new y covers, in percent, by tenths of",
    "the true noise\n"
  )
  tenthsTable(scored, settings, "new.cover", function(v) {
    sprintf("%.0f", 100 * v)
  })
  cat("\nThe bias of log s by the same tenths\n")
  tenthsTable(scored, settings, "sd.bias", function(v) sprintf("%+.2f", v))
  if (length(real) > 0L) {
    cat(
      "\nThe real outcomes: means over splits, crps and width over the sd of y\n"
    )
    ownTable(scored, real, noiseColumns$real, FALSE)
    cat(
      "\nWhat their interval covers, in percent, by tenths of the forecast sd\n"
    )
    tenthsTable(scored, real, "new.cover", function(v) sprintf("%.0f", 100 * v))
    cat("\nIts width over the sd of y, by the same tenths\n")
    tenthsTable(scored, real, "new.width", function(v) sprintf("%.2f", v))
  }

  cat("\nFailures\n")
  failuresTable(results, c(settings, real))
  warnedTable(results, c(settings, real))
  finishedTable(d, finished)
  if (length(real) > 0L && any(failed$problem %in% real)) {
    cat("\nReal outcomes where both finished\n")
    for (pair in finishedReal) {
      of <- failed$problem[failed$arm %in% c(pair$arm, pair$against)]
      if (!any(of %in% real)) {
        next
      }
      pair$outcomes <- pair$outcomes[pair$outcomes$setting %in% of, ]
      cat("\n", pair$arm, " less ", pair$against, "\n", sep = "")
      noiseRealTable(pair)
    }
  }

  cat("\nTime: mean processor seconds of a fit\n")
  timeTable(results, c(settings, real))
  cat(
    "\nChains, at no more than 250 of the new rows, the same for every version:",
    "median over fits, worst; the share of rows not below an R-hat of 1.01 with",
    "over 400 draws\n"
  )
  chainsTable(results, c(settings, real))
  cat("\n")
  paragraph(noiseLimits)
  invisible(d)
}

## ------------------------------------------------------ a pilot, and a timing

# How wide a full study's intervals would be if two versions differed by no more
# than one from itself on another seed: a floor. It gives no score and no
# difference. `sets` is a full study's number of data sets, and a setting where that
# would leave a half-width over .01 in the log score or 5 percent in an error is to
# have 200.
pilotReport <- function(results, sets = 100L) {
  settings <- intersect(names(noiseProblems), results$problem)
  pairs <- countPairs("again")
  means <- noiseMeans(simulatedNoise())
  count <- comparisonCount(simulatedNoise(), pairs, noiseMeasures, means)
  at <- togetherAt(count)
  lines <- lapply(settings, function(name) {
    ok <- results[results$problem == name & results$status == "ok", ]
    both <- pairedRows(ok, "again", "default")
    half <- vapply(
      names(noiseMeasures),
      function(measure) {
        to <- scaleOf(measure)
        column <- noiseMeasures[[measure]]
        spread <- sd(to(both$x[[column]]) - to(both$y[[column]]))
        stats::qt(at, sets - 1L) * spread / sqrt(sets)
      },
      0
    )
    isError <- names(half) %in% errorMeasures
    wide <- any(percent(half[isError]) > 5) || half[["score"]] > 0.01
    c(
      labelsOf(name),
      nrow(both$x),
      sprintf("%.1f", percent(half[["error"]])),
      sprintf("%.1f", 100 * half[["cover"]]),
      sprintf("%.1f", percent(half[["sdError"]])),
      sprintf("%.1f", 100 * half[["sdCover"]]),
      sprintf("%.4f", half[["score"]]),
      if (is.na(wide)) {
        "too few fits"
      } else if (wide) {
        "200"
      } else {
        ""
      }
    )
  })
  cat(sprintf(
    paste0(
      "%s, pilot: the default against itself on another seed.\n",
      "Half-widths that %d sets would give, held together over %d\n\n"
    ),
    noiseList,
    sets,
    count
  ))
  printLines(
    lines,
    c(
      c("setting", "sets", "f, %", "covers f, points", "log s, %"),
      c("covers log s, points", "log score", "needs")
    )
  )
  cat(sprintf(
    "\n%d of %d fits failed; their sets are left out.\n",
    sum(results$status != "ok"),
    nrow(results)
  ))
  invisible(lines)
}

timingOfNoise <- function(results) {
  results <- results[order(match(results$problem, names(noiseProblems))), ]
  of <- noiseProblems[results$problem]
  results$rows <- vapply(of, function(p) as.double(p$rows), 0)
  results$sets <- usualSets(noiseSizes[["full"]])[results$problem]
  results$hours <- results$sets * (results$cpu + results$scoring) / 3600
  real <- results$problem %in% realNoiseNames()
  timingTable(results[!real, ], "simulated fits")
  cat("\n")
  timingTable(results[real, ], "real sets")
}
