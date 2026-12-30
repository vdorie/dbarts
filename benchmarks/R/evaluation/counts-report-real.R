# The part of a report of counts that is on the real sets. run.R sources this
# file after counts-report.R.
#
# One measure is compared, the log score. An outcome's difference is the mean
# over its splits; a source's, the mean over its outcomes, since they share rows.
# "Better" and "worse" come from the mean over the larger sources, its interval
# held together over the pairs of versions, and from single outcomes, theirs held
# together over outcomes and pairs. The real sets are never pooled with the
# simulated settings.

# The training rows from which a source counts among the larger.
largerRows <- 500

realFacts <- function(names) {
  all <- listedProblems()
  facts <- lapply(names, function(name) {
    p <- all[[name]]
    data.frame(
      setting = name,
      rows = p$rows,
      source = p$source,
      marked = p$marked,
      earlier = p$earlier,
      note = p$note
    )
  })
  facts <- do.call(rbind, facts)
  facts$larger <- facts$rows >= largerRows
  if (any(tapply(facts$larger, facts$source, function(v) any(v) != all(v)))) {
    stop("a source has outcomes on both sides of ", largerRows, " rows")
  }
  facts[order(facts$rows, facts$setting, method = "radix"), ]
}

## --------------------------------------------------------- the comparisons

# A difference in log score with its interval. Under two values say nothing of a
# spread, so that the interval has no bound; where all are 0 there is none.
scoreRow <- function(setting, e, count) {
  if (count < 2L) {
    e[c("error", "lo", "hi")] <- c(NA_real_, -Inf, Inf)
  }
  d <- data.frame(
    measure = "score",
    setting = setting,
    sets = count,
    estimate = e[["estimate"]],
    error = e[["error"]],
    lo = e[["lo"]],
    hi = e[["hi"]]
  )
  d$word <- wordOf(d)
  d
}

# Every outcome of one pair, with the interval of Nadeau and Bengio: `at` is the
# probability below its upper end.
compareOutcomes <- function(results, arm, against, facts, at) {
  rows <- lapply(facts$setting, function(name) {
    both <- pairedRows(results[results$problem == name, ], arm, against)
    x <- both$x
    y <- both$y
    if (nrow(x) == 0L) {
      return(NULL)
    }
    testToTrain <- mean(x$tested) / mean(x$n)
    difference <- x$logScore - y$logScore
    e <- splitsOver(difference, testToTrain, at)
    e <- sameInAll(e, difference, at)
    data.frame(
      scoreRow(name, e, nrow(x)),
      own = mean(x$logScore),
      other = mean(y$logScore)
    )
  })
  d <- do.call(rbind, rows)
  if (!is.null(d)) {
    merge(d, facts, by = "setting", sort = FALSE)
  }
}

# The mean over the larger sources and the four results beside it.
sourceResults <- c(
  mean = "the mean",
  ranks = "the signed ranks",
  resampled = "the interval from resampling the sources",
  unmarked = "the mean without the files whose rows depend on the count",
  smaller = "the mean of the smaller sources"
)

# Which outcomes each is over.
outcomesOf <- function(name, d) {
  switch(name, unmarked = d$larger & !d$marked, smaller = !d$larger, d$larger)
}

compareSources <- function(d, at, shown = names(sourceResults)) {
  over <- lapply(shown, function(name) {
    s <- d[outcomesOf(name, d), ]
    as.vector(tapply(s$estimate, s$source, mean))
  })
  names(over) <- shown
  by <- list(ranks = signedRanks, resampled = resampledMean)
  rows <- lapply(names(over), function(name) {
    x <- over[[name]]
    if (length(x) == 0L) {
      return(NULL)
    }
    f <- by[[name]]
    if (is.null(f)) {
      f <- function(x, at) meanOver(x, at = at)
    }
    if (length(x) < 2L) {
      f <- function(x, at) c(estimate = x, error = NA, lo = NA, hi = NA)
    }
    scoreRow(name, sameInAll(f(x, at), x, at), length(x))
  })
  do.call(rbind, rows)
}

# Wilcoxon's signed-rank estimate and interval. A few values cannot give an
# interval of a high level, and then it has no bound.
signedRanks <- function(x, at) {
  if (all(x == x[1L])) {
    return(c(estimate = x[1L], error = NA, lo = NA, hi = NA))
  }
  level <- 2 * at - 1
  test <- tryCatch(
    suppressWarnings(stats::wilcox.test(
      x,
      conf.int = TRUE,
      conf.level = level
    )),
    error = function(e) NULL
  )
  ends <- c(-Inf, Inf)
  if (is.null(test)) {
    return(c(estimate = stats::median(x), error = NA, lo = -Inf, hi = Inf))
  }
  # the level reached is as near as the ranks allow, and may be the higher one
  if (attr(test$conf.int, "conf.level") > level - 1e-8) {
    ends <- as.vector(test$conf.int)
  }
  c(estimate = test$estimate[[1L]], error = NA, lo = ends[1L], hi = ends[2L])
}

resampledMean <- function(x, at) {
  if (all(x == x[1L])) {
    return(c(estimate = x[1L], error = NA, lo = NA, hi = NA))
  }
  s <- resampled(length(x), function(i) mean(x[i]), 10000L)
  ends <- stats::quantile(s, c(1 - at, at), names = FALSE)
  c(estimate = mean(x), error = stats::sd(s), lo = ends[1L], hi = ends[2L])
}

# For each pair its outcomes and what is said over the sources. `outcomes` is
# how many outcomes the study has, by which the intervals are widened.
# `shown` are those of `sourceResults` that are read.
compareReal <- function(
  results,
  pairs,
  facts,
  outcomes = nrow(facts),
  shown = names(sourceResults)
) {
  lapply(seq_len(nrow(pairs)), function(i) {
    arm <- pairs$arm[i]
    against <- pairs$against[i]
    at <- togetherAt(outcomes * nrow(pairs))
    d <- compareOutcomes(results, arm, against, facts, at)
    list(
      arm = arm,
      against = against,
      outcomes = d,
      sources = if (!is.null(d)) {
        compareSources(d, togetherAt(nrow(pairs)), shown)
      }
    )
  })
}

# The words of `compared` checked against those where both finished, as those of
# the simulated settings are; `results` says which fits failed.
confirmReal <- function(compared, finished, results) {
  Map(
    function(pair, both) {
      failed <- function(arm, problems) {
        r <- results[results$arm == arm & results$problem %in% problems, ]
        any(r$status != "ok")
      }
      confirm <- function(d, other, problemsOf) {
        of <- lapply(d$setting, problemsOf)
        confirmWords(
          d,
          other$word[match(d$setting, other$setting)],
          vapply(of, function(p) failed(pair$arm, p), NA),
          vapply(of, function(p) failed(pair$against, p), NA)
        )
      }
      d <- pair$outcomes
      pair$sources <- confirm(pair$sources, both$sources, function(name) {
        d$setting[outcomesOf(name, d)]
      })
      pair$outcomes <- confirm(d, both$outcomes, identity)
      pair
    },
    compared,
    finished
  )
}

## ------------------------------------------------------------ the wording

# Outcomes left out for their files, one line each.
lostLines <- function(lost) paste0("  ", labelsOf(names(lost)), ": ", lost)

# "difference .002 a count, -.001 to .005"
betweenText <- function(d, unit = " a count") {
  if (is.na(d$lo)) {
    "the two were alike"
  } else if (is.infinite(d$lo)) {
    "the interval has no bound"
  } else {
    differenceText(d, unit)
  }
}

# The real part of a pair's paragraph: the mean over the larger sources, which
# of the four results beside it would have had another word, and every outcome
# that did better or worse. `lost` is how many outcomes are left out.
realText <- function(pair, lost = 0L) {
  arm <- nameOf(pair$arm)
  other <- nameOf(pair$against)
  s <- pair$sources
  lead <- s[s$setting == "mean", ]
  beside <- s[s$setting != "mean", ]
  over <- function(count) {
    sprintf(
      "Over the %d real %s with %d training rows or more,",
      count,
      if (count == 1L) "source" else "sources",
      largerRows
    )
  }
  said <- if (nrow(lead) == 0L) {
    sprintf("No real source has %d training rows or more.", largerRows)
  } else if (lead$word == "withheld") {
    withheldText("log score", "the mean over the larger real sources")
  } else if (lead$word %in% c("better", "worse")) {
    sprintf(
      "%s %s's log score was %s than %s's on average, %s.",
      over(lead$sets),
      arm,
      lead$word,
      other,
      byText(lead)
    )
  } else {
    sprintf(
      "%s no difference between %s's log score and %s's was detected on average (%s).",
      over(lead$sets),
      arm,
      other,
      betweenText(lead)
    )
  }
  if (nrow(lead) == 1L) {
    unlike <- beside[beside$word != lead$word, ]
    said <- c(said, besideText(unlike, nrow(beside)))
  }
  if (lost > 0L) {
    text <- "%d of the study's %d real outcomes are not in this: their files changed."
    said <- c(sprintf(text, lost, lost + nrow(pair$outcomes)), said)
  }
  c(
    said,
    outcomesText(pair$outcomes, arm),
    finishedText(lead, function(r) sourceResults[["mean"]]),
    finishedText(pair$outcomes, function(r) labelsOf(r$setting))
  )
}

besideText <- function(unlike, count, unit = " a count") {
  if (nrow(unlike) == 0L) {
    return(sprintf(
      "The %s beside it %s.",
      if (count == 1L) "result" else paste(countWord(count), "results"),
      if (count == 1L) "agrees" else "agree"
    ))
  }
  each <- eachRow(unlike, function(r) {
    said <- paste0(sourceResults[[r$setting]], ": ", wordText(r$word))
    sprintf("%s (%s)", said, betweenText(r, unit))
  })
  sprintf(
    "Of the %s results beside it, %s would have had another word: %s.",
    countWord(count),
    countWord(nrow(unlike)),
    paste(each, collapse = "; ")
  )
}

countWord <- function(n) {
  words <- c("one", "two", "three", "four")
  if (n %in% seq_along(words)) words[n] else format(n)
}

outcomesText <- function(d, arm, unit = " a count") {
  said <- character()
  for (word in intersect(c("worse", "better"), d$word)) {
    those <- d[d$word == word, ]
    each <- eachRow(those, function(r) {
      paste(labelsOf(r$setting), byText(r, unit))
    })
    said <- c(
      said,
      sprintf(
        "%s did %s on %d of %d outcomes: %s.",
        arm,
        word,
        nrow(those),
        nrow(d),
        paste(each, collapse = "; ")
      )
    )
  }
  held <- d$setting[d$word == "withheld"]
  if (length(held) > 0L) {
    said <- c(said, withheldText("log score", listed(labelsOf(held))))
  }
  open <- sum(d$word == "unresolved")
  if (open > 0L) {
    said <- c(
      said,
      sprintf("On %d the difference is not resolved: under two splits.", open)
    )
  }
  none <- d[d$word == "none", ]
  if (nrow(none) > 0L) {
    worst <- vapply(seq_len(nrow(none)), function(i) stillWorse(none[i, ]), 0)
    said <- c(
      said,
      sprintf(
        "On %s no difference was detected; %s may be up to %s%s worse (%s).",
        if (nrow(none) == nrow(d)) {
          sprintf("each of the %d outcomes", nrow(d))
        } else {
          paste("the other", countWord(nrow(none)))
        },
        arm,
        two(max(worst)),
        unit,
        labelsOf(none$setting[which.max(worst)])
      )
    )
  }
  said
}

## ------------------------------------------------------------- the tables

sourcesTable <- function(s) {
  lines <- lapply(seq_len(nrow(s)), function(i) {
    r <- s[i, ]
    c(sourceResults[[r$setting]], format(r$sets), differenceCells(r))
  })
  printLines(lines, c("", "sources", "difference", "together", ""))
}

# Every outcome, from the fewest training rows to the most.
outcomesTable <- function(d, arm, against) {
  lines <- lapply(seq_len(nrow(d)), function(i) {
    r <- d[i, ]
    c(
      labelsOf(r$setting),
      format(r$rows),
      format(r$source),
      if (r$marked) "yes" else "",
      if (r$earlier) "yes" else "",
      format(r$sets),
      sprintf("%.4g", r$own),
      sprintf("%.4g", r$other),
      differenceCells(r)
    )
  })
  printLines(
    lines,
    c(
      c("outcome", "training rows", "source", "marked", "used before"),
      c("splits", arm, against, "difference", "together", "")
    )
  )
  for (i in which(!is.na(d$note))) {
    paragraph(paste0(labelsOf(d$setting[i]), ": ", d$note[i], "."))
  }
}

realTables <- function(compared) {
  for (pair in compared) {
    cat("\n", pair$arm, " less ", pair$against, ", over sources\n", sep = "")
    sourcesTable(pair$sources)
    cat("\n", pair$arm, " less ", pair$against, ", each outcome\n", sep = "")
    outcomesTable(pair$outcomes, pair$arm, pair$against)
  }
  cat(
    "\nOutcomes with one source number share rows and count as one source.",
    "Marked: the rows in the file depend on the count. Used before: in a study",
    "before this list.\n",
    sep = "\n"
  )
}

# Where a fit of either version failed, what the splits that both finished give.
finishedReal <- function(finished, results) {
  failed <- results[results$status != "ok", ]
  if (nrow(failed) == 0L) {
    return(invisible())
  }
  cat(
    "\nReal outcomes where both finished: nothing stands in for a failed fit\n"
  )
  for (pair in finished) {
    those <- failed$problem[failed$arm %in% c(pair$arm, pair$against)]
    if (length(those) == 0L) {
      next
    }
    cat("\n", pair$arm, " less ", pair$against, "\n", sep = "")
    if (!is.null(pair$outcomes)) {
      sourcesTable(pair$sources)
      d <- pair$outcomes[pair$outcomes$setting %in% those, ]
      if (nrow(d) > 0L) {
        outcomesTable(d, pair$arm, pair$against)
      }
    }
    none <- setdiff(those, pair$outcomes$setting)
    if (length(none) > 0L) {
      cat("No split was finished by both:", listed(labelsOf(none)), "\n")
    }
  }
}

# One page a pair: every outcome's difference with the interval that holds
# together with the others', from the fewest training rows to the most.
plotReal <- function(
  compared,
  path,
  xlab = "log score a count; open where the rows depend on the count"
) {
  ensureDir(dirname(path))
  count <- max(vapply(compared, function(p) nrow(p$outcomes), 0L))
  grDevices::pdf(path, 8, 2 + 0.14 * count)
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(4, 17, 2, 1))
  for (pair in compared) {
    d <- pair$outcomes
    plotIntervals(
      as.matrix(d[c("estimate", "lo", "hi")]),
      labelsOf(d$setting),
      xlab,
      0.6,
      pch = ifelse(d$marked, 1L, 19L),
      main = paste(pair$arm, "less", pair$against)
    )
  }
}

realLimits <- c(
  "The real sets are what could be found, not a sample of what users have. They",
  "say whether forecasts of other rows of the same files got better or worse, and",
  "nothing on the coverage of f."
)
