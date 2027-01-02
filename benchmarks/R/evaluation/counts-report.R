# The report of a study of counts: which version did better or worse, on which
# measure, in which setting, by how much. run.R sources this file after
# report.R.
#
# In a pair three measures are compared in every setting, the error of f, its
# coverage and the log score; the error and the coverage of the average rate
# ratio where there is a treatment; and the mean log ratio of errors over the
# nine settings of the grid. The intervals of all pairs of a study hold together
# at 95 percent (Bonferroni). The real sets, in counts-report-real.R, are held
# together apart from these.

## --------------------------------------------------------- the comparisons

gridSettings <- paste0("grid-", countGrid$setting)

hasEffects <- function(settings) {
  startsWith(settings, "contest-") | settings == "rates"
}

# What is compared in every setting, each measure with the column it is read from,
# and the means over settings: how each is called, the measure and its settings.
# The report of the noise list has its own of both.
countMeasures <- c(error = "rmse", cover = "cover", score = "logScore")
countMeans <- list(
  list(
    setting = "the grid",
    measure = "gridError",
    column = "rmse",
    over = gridSettings
  )
)

# The measures that are errors, compared by log ratio, and that are coverages.
errorMeasures <- c("error", "sdError", "gridError")
coverages <- c("cover", "sdCover", "ratioCover")
scaleOf <- function(measure) {
  if (measure %in% errorMeasures) function(v) log(v) else identity
}

# How many comparisons a study makes, and the probability below the upper end of
# each one's interval.
comparisonCount <- function(
  settings,
  pairs,
  measures = countMeasures,
  means = countMeans
) {
  whole <- vapply(means, function(m) all(m$over %in% settings), NA)
  one <- length(measures) *
    length(settings) +
    2L * sum(hasEffects(settings)) +
    sum(whole)
  one * nrow(pairs)
}
togetherAt <- function(count) 1 - 0.025 / count

# One comparison: the arm less its reference in `estimate`, its Monte Carlo
# error and interval; each one's own value; and for a coverage in `far` the sum of
# both distances from nominal, signed, whose interval says with that of the
# difference which one is farther.
comparisonRow <- function(measure, setting, e, own, other, sets, far = NULL) {
  data.frame(
    measure = measure,
    setting = setting,
    sets = sets,
    estimate = e[["estimate"]],
    error = e[["error"]],
    lo = e[["lo"]],
    hi = e[["hi"]],
    own = own,
    other = other,
    farLo = if (is.null(far)) NA_real_ else far[["lo"]],
    farHi = if (is.null(far)) NA_real_ else far[["hi"]]
  )
}

# The interval `e` of the mean of `x`. Where all of `x` are one value there is no
# spread to make one of. A value other than 0 is then its own interval if n sets
# would lie on one side of 0 with a chance, 2^-n, under 1 - at; else the interval
# has no bound.
sameInAll <- function(e, x, at) {
  if (is.na(e[["lo"]]) && any(x != 0)) {
    told <- (all(x > 0) || all(x < 0)) && 0.5^length(x) < 1 - at
    e[c("lo", "hi")] <- if (told) e[["estimate"]] else c(-Inf, Inf)
  }
  e
}

# The log ratio of root mean square errors with its Monte Carlo error, that of a
# ratio of means to first order. The interval is Fieller's, not made from it.
rootRatioWithError <- function(error, reference, at) {
  e <- rootRatioOver(error, reference, at = at)
  relative <- error^2 / mean(error^2) - reference^2 / mean(reference^2)
  if (!is.na(e[["lo"]]) && all(is.finite(relative))) {
    e[["error"]] <- meanOver(relative)[["error"]] / 2
  }
  e
}

# The rows of two arms on the data sets that both have in the table, in one
# order.
pairedRows <- function(results, arm, against) {
  x <- results[results$arm == arm, ]
  y <- results[results$arm == against, ]
  keys <- lapply(list(x, y), function(r) paste(r$problem, r$rep))
  shared <- intersect(keys[[1L]], keys[[2L]])
  list(x = x[match(shared, keys[[1L]]), ], y = y[match(shared, keys[[2L]]), ])
}

# The comparisons of one pair over `settings`.
comparePair <- function(
  results,
  arm,
  against,
  settings,
  at,
  measures = countMeasures,
  means = countMeans
) {
  rows <- lapply(settings, function(name) {
    both <- pairedRows(results[results$problem == name, ], arm, against)
    x <- both$x
    y <- both$y
    sets <- nrow(x)
    if (sets < 2L) {
      return(NULL)
    }
    one <- function(measure, e, metric, far = NULL, over = averageOf) {
      own <- over(x[[metric]])
      other <- over(y[[metric]])
      comparisonRow(measure, name, e, own, other, sets, far)
    }
    averageOf <- function(v) mean(v)
    interval <- function(d) sameInAll(meanOver(d, at = at), d, at)
    paired <- function(metric, to = identity) {
      interval(to(x[[metric]]) - to(y[[metric]]))
    }
    # rounded, since 0 in every set may be off by rounding
    farther <- function(metric) {
      interval(round(x[[metric]] + y[[metric]] - 2 * nominal, 8L))
    }
    each <- lapply(names(measures), function(m) {
      metric <- measures[[m]]
      to <- scaleOf(m)
      far <- if (m %in% coverages) farther(metric)
      one(m, paired(metric, to), metric, far)
    })
    rbind(
      do.call(rbind, each),
      if (hasEffects(name)) {
        rbind(
          one(
            "ratioError",
            rootRatioWithError(x$ratio.error, y$ratio.error, at),
            "ratio.error",
            over = function(v) sqrt(mean(v^2))
          ),
          one(
            "ratioCover",
            paired("ratio.cover"),
            "ratio.cover",
            farther("ratio.cover")
          )
        )
      }
    )
  })
  for (m in means) {
    on <- results$problem %in% m$over
    both <- pairedRows(results[on, ], arm, against)
    # no mean over fewer than all: failed fits may leave one without a spread
    sets <- table(factor(both$x$problem, m$over))
    if (all(m$over %in% settings) && all(sets > 1L)) {
      to <- scaleOf(m$measure)
      x <- to(both$x[[m$column]])
      y <- to(both$y[[m$column]])
      of <- both$x$problem
      e <- sameInAll(pairedOver(x, y, of, at), x - y, at)
      own <- meanOver(x, of)[["estimate"]]
      other <- meanOver(y, of)[["estimate"]]
      row <- comparisonRow(m$measure, m$setting, e, own, other, length(x))
      rows <- c(rows, list(row))
    }
  }
  rows <- do.call(rbind, rows)
  if (!is.null(rows)) {
    data.frame(arm = arm, against = against, rows)
  }
}

compareCounts <- function(
  results,
  pairs,
  settings,
  measures = countMeasures,
  means = countMeans
) {
  at <- togetherAt(comparisonCount(settings, pairs, measures, means))
  d <- lapply(seq_len(nrow(pairs)), function(i) {
    arm <- pairs$arm[i]
    against <- pairs$against[i]
    comparePair(results, arm, against, settings, at, measures, means)
  })
  d <- do.call(rbind, d)
  if (!is.null(d)) {
    d$word <- vapply(seq_len(nrow(d)), function(i) wordOf(d[i, ]), "")
  }
  d
}

# The words of `d`, in which a failed fit has the constant rate's scores, checked
# against those of the same comparisons where both finished, `finished`; the arm
# and its reference failed there or did not. A failed fit may make a version
# worse, never better, so a word in favor of a version that failed is withheld
# unless both comparisons have it. `first` keeps the word before that, and
# `finished` is NA where nothing failed.
confirmWords <- function(d, finished, armFailed, againstFailed) {
  if (is.null(finished)) {
    finished <- rep(NA, nrow(d))
  }
  finished[is.na(finished)] <- "unresolved"
  d$first <- d$word
  d$finished <- ifelse(armFailed | againstFailed, finished, NA)
  favored <- (d$word == "better" & armFailed) |
    (d$word == "worse" & againstFailed)
  d$word[favored & finished != d$word] <- "withheld"
  d
}

confirmCounts <- function(d, finished, results, means = countMeans) {
  names(means) <- vapply(means, `[[`, "", "setting")
  failed <- function(names) {
    vapply(
      seq_len(nrow(d)),
      function(i) {
        of <- d$setting[i]
        of <- if (of %in% names(means)) means[[of]]$over else of
        r <- results[results$arm == names[i] & results$problem %in% of, ]
        any(r$status != "ok")
      },
      NA
    )
  }
  key <- function(d) paste(d$arm, d$against, d$measure, d$setting)
  word <- finished$word[match(key(d), key(finished))]
  confirmWords(d, word, failed(d$arm), failed(d$against))
}

# What may be written of one comparison: "better" or "worse", of the arm, where
# the interval of the difference leaves out zero; else "none", for no difference
# detected, or "unresolved", where the interval has no bound. Of two coverages that
# differ, the farther from nominal did worse if the interval of the sum of their
# signed distances leaves out zero too: with the difference it gives the sign of
# the difference of the squared distances, on whichever sides they lie. Else they
# are "apart": which is farther was not told.
wordOf <- function(d) {
  if (is.na(d$lo)) {
    return("none")
  }
  if (is.infinite(d$lo) || is.infinite(d$hi)) {
    return("unresolved")
  }
  if (d$lo <= 0 && d$hi >= 0) {
    return("none")
  }
  higher <- d$lo > 0
  if (d$measure %in% coverages) {
    if (is.na(d$farLo) || (d$farLo <= 0 && d$farHi >= 0)) {
      return("apart")
    }
    return(if (higher == (d$farLo > 0)) "worse" else "better")
  }
  if (higher == (d$measure == "score")) "better" else "worse"
}

# The most the interval lets the arm be worse by: in percent of an error, in
# points a coverage is farther from nominal, in the log score of a count.
stillWorse <- function(d) {
  if (is.na(d$lo)) {
    return(0)
  }
  loss <- switch(
    d$measure,
    score = -d$lo,
    cover = ,
    sdCover = ,
    ratioCover = {
      ends <- pmin(pmax(d$other + c(d$lo, d$hi), 0), 1)
      100 * (max(abs(ends - nominal)) - abs(d$other - nominal))
    },
    percent(d$hi)
  )
  max(loss, 0)
}

percent <- function(logRatio) 100 * (exp(logRatio) - 1)

## ----------------------------------------------------------- failed fits

# A fit that failed has the scores of the constant rate on its data set, so that
# leaving it out does not favor the version that failed. One that gave a count a
# probability of 0 keeps its own, which the constant rate's would improve.
countScores <- c(
  c("rmse", "cover", "cover90", "width", "bias", "count.rmse", "logScore"),
  c("divergence", "crps", "count.cover", "invShape.bias"),
  c("ratio.error", "ratio.cover", "ratio.cover90", "ratio.width"),
  c("gap.error", "gap.cover", "gap.cover90", "gap.width"),
  # a dead process leaves no numbers of rows
  c("n", "tested"),
  paste0("rowRatio.", c("rmse", "cover", "cover90", "width", "bias"))
)

standInRates <- function(
  results,
  rates,
  scores = countScores,
  called = "constant rate"
) {
  failed <- which(results$status != "ok")
  rates <- rates[rates$status == "ok", ]
  at <- match(
    paste(results$problem, results$rep)[failed],
    paste(rates$problem, rates$rep)
  )
  if (anyNA(at)) {
    stop(
      "no ",
      called,
      " for ",
      sum(is.na(at)),
      " failed fits: give the same `run` once more"
    )
  }
  zeros <- if (is.null(results$zeros)) 0 else results$zeros[failed]
  own <- (zeros > 0) %in% TRUE
  for (column in intersect(scores, names(results))) {
    v <- results[[column]][failed]
    results[[column]][failed] <- ifelse(
      own & is.finite(v),
      v,
      rates[[column]][at]
    )
  }
  results
}

## ------------------------------------------------------------ the wording

two <- function(x) {
  vapply(
    signif(abs(x), 2L),
    format,
    "",
    scientific = FALSE,
    trim = TRUE
  )
}

listed <- function(x) {
  if (length(x) < 2L) {
    return(x)
  }
  mark <- if (any(grepl(",", x, fixed = TRUE))) "; " else ", "
  last <- length(x)
  paste0(
    paste(x[-last], collapse = mark),
    sub(" $", "", mark),
    " and ",
    x[last]
  )
}

nameOf <- function(arm) if (arm == "default") "the default" else arm

# What a setting is called; a mean over settings has its own name already.
labelsOf <- function(settings) {
  all <- listedProblems()
  vapply(settings, function(s) if (s %in% names(all)) all[[s]]$label else s, "")
}

# The ends of an interval in the direction its estimate has, the smaller first.
spanOf <- function(d, to = identity) {
  if (d$lo == d$hi) {
    return("the same in every set")
  }
  ends <- sort(abs(to(c(d$lo, d$hi))))
  paste(two(ends[1L]), "to", two(ends[2L]))
}

# "difference .002 a count, -.001 to .005"
differenceText <- function(d, unit = "", scale = 1) {
  v <- scale * c(d$estimate, d$lo, d$hi)
  v <- paste0(ifelse(v < 0, "-", ""), two(v))
  if (d$lo == d$hi) {
    return(sprintf("difference %s%s in every set", v[1L], unit))
  }
  sprintf("difference %s%s, %s to %s", v[1L], unit, v[2L], v[3L])
}

# "by .012 a count (.004 to .02)", and in percent
byText <- function(d, unit = " a count") {
  sprintf("by %s%s (%s)", two(d$estimate), unit, spanOf(d))
}

byPercent <- function(d) {
  sprintf(
    "by %s percent (%s)",
    two(percent(d$estimate)),
    spanOf(d, percent)
  )
}

# What `f` writes of each row of `d`.
eachRow <- function(d, f) {
  vapply(seq_len(nrow(d)), function(i) f(d[i, ]), "")
}

# What was detected in one measure, setting by setting, and what the intervals
# of the rest allow. `each` writes one setting's; `begins` has the beginning of
# the sentence of each word, `allows` how much worse the arm may be.
measureText <- function(d, each, begins, what, allows) {
  if (nrow(d) == 0L) {
    return(NULL)
  }
  said <- character()
  for (word in intersect(names(begins), d$word)) {
    parts <- listed(eachRow(d[d$word == word, ], each))
    said <- c(said, paste0(begins[[word]], " ", parts, "."))
  }
  held <- d[d$word == "withheld", ]
  if (nrow(held) > 0L) {
    said <- c(said, withheldText(what, listed(labelsOf(held$setting))))
  }
  open <- d[d$word == "unresolved", ]
  if (nrow(open) > 0L) {
    said <- c(
      said,
      sprintf(
        "The difference in %s is not resolved in %s: the interval has no bound.",
        what,
        listed(labelsOf(open$setting))
      )
    )
  }
  none <- d[d$word == "none", ]
  if (nrow(none) > 0L) {
    worst <- vapply(seq_len(nrow(none)), function(i) stillWorse(none[i, ]), 0)
    label <- labelsOf(none$setting[which.max(worst)])
    where <- if (nrow(none) == 1L) {
      sprintf("No difference in %s was detected in %s", what, label)
    } else if (nrow(none) == nrow(d)) {
      sprintf(
        "No difference in %s was detected in any of the %d settings",
        what,
        nrow(d)
      )
    } else {
      sprintf(
        "In the other %d settings no difference in %s was detected",
        nrow(none),
        what
      )
    }
    allowed <- sprintf(allows, two(max(worst)))
    at <- if (nrow(none) > 1L) sprintf(" (%s)", label)
    said <- c(said, paste0(where, "; ", allowed, at, "."))
  }
  said
}

withheldText <- function(what, where) {
  sprintf(
    paste(
      "No word is given on the difference in %s in %s, where failed fits would",
      "have helped a version."
    ),
    what,
    where
  )
}

# Each comparison that has another word where both finished; `of` writes what it
# is on. NULL where there is none.
finishedText <- function(d, of, standIn = "the constant rate") {
  d <- d[!is.na(d$finished) & d$finished != d$first, ]
  if (NROW(d) == 0L) {
    return(NULL)
  }
  each <- eachRow(d, function(r) {
    words <- c(wordText(r$first), wordText(r$finished))
    sprintf("%s (%s; %s)", of(r), words[1L], words[2L])
  })
  paste0(
    "With ",
    standIn,
    " for failed fits, and then where both finished, the",
    " words differ on ",
    listed(each),
    "."
  )
}

# The paragraph of one pair: the mean over the grid, then every setting that did
# better or worse, by the measures in their order.
pairText <- function(d) {
  arm <- nameOf(d$arm[1L])
  own <- function(text) {
    text[] <- paste0(arm, text)
    text
  }
  say <- function(measure, ...) measureText(d[d$measure == measure, ], ...)
  inPercent <- function(r) paste(byPercent(r), "in", labelsOf(r$setting))
  farther <- own("'s may be up to %s points farther from 95")
  c(
    gridText(d[d$measure == "gridError", ], arm, nameOf(d$against[1L])),
    say(
      "error",
      inPercent,
      own(c(
        better = "'s error of f was lower",
        worse = "'s error of f was higher"
      )),
      "error",
      own(" may be up to %s percent worse")
    ),
    say("cover", coverText, coverBegins(arm, "intervals"), "coverage", farther),
    say(
      "score",
      function(r) paste(byText(r), "in", labelsOf(r$setting)),
      own(c(
        better = "'s log score of new counts was better",
        worse = "'s log score of new counts was worse"
      )),
      "log score",
      own(" may be up to %s a count worse")
    ),
    say(
      "ratioError",
      inPercent,
      own(c(
        better = "'s error of the average rate ratio was lower",
        worse = "'s error of the average rate ratio was higher"
      )),
      "the error of the average rate ratio",
      own(" may have up to %s percent more")
    ),
    say(
      "ratioCover",
      coverText,
      coverBegins(arm, "intervals of the average rate ratio"),
      "the coverage of the average rate ratio",
      farther
    ),
    finishedText(d, function(r) {
      if (r$measure == "gridError") {
        return("the error over the grid")
      }
      paste(measureNames[[r$measure]], "in", labelsOf(r$setting))
    })
  )
}

measureNames <- c(
  error = "the error of f",
  cover = "the coverage of f",
  score = "the log score",
  ratioError = "the error of the average rate ratio",
  ratioCover = "the coverage of the average rate ratio"
)

coverBegins <- function(arm, intervals) {
  c(
    better = sprintf("%s's %s did better", arm, intervals),
    worse = sprintf("%s's %s did worse", arm, intervals),
    apart = sprintf(
      "For %s's %s coverage differs, but which is farther from 95 was not told:",
      arm,
      intervals
    )
  )
}

coverText <- function(d) {
  sprintf(
    "in %s, covering %s percent against %s (%s)",
    labelsOf(d$setting),
    two(100 * d$own),
    two(100 * d$other),
    differenceText(d, scale = 100)
  )
}

gridText <- function(d, arm, other) {
  if (nrow(d) == 0L) {
    return(NULL)
  }
  if (d$word == "withheld") {
    return(withheldText("error", "the mean over the grid"))
  }
  if (d$word %in% c("better", "worse")) {
    return(sprintf(
      paste(
        "Over the grid, %s's error of the log expected count, f, was %s",
        "percent %s than %s's on average (interval %s)."
      ),
      arm,
      two(percent(d$estimate)),
      if (d$word == "better") "lower" else "higher",
      other,
      spanOf(d, percent)
    ))
  }
  sprintf(
    paste(
      "Over the grid, no difference between %s's error of the log expected",
      "count, f, and %s's was detected on average (%s)."
    ),
    arm,
    other,
    allowedText(d, arm)
  )
}

# "B from 1 percent better to 3 worse"
allowedText <- function(d, arm) {
  if (is.na(d$lo)) {
    return("the two were alike in every data set")
  }
  if (is.infinite(d$lo)) {
    return("the interval has no bound")
  }
  sprintf(
    "%s from %s percent better to %s worse",
    arm,
    two(percent(d$lo)),
    two(percent(d$hi))
  )
}

holdsFixed <- function(arm, of) of %in% arms[[arm]]$fixed

# The state of the chains and the time, which end a pair's paragraph: of f the
# share of new rows, of the others the share of fits. What a version holds fixed
# is said and has no share.
chainsText <- function(results, arm, against) {
  shareOf <- function(name, of) {
    s <- results[results$arm == name & results$status == "ok", ]
    v <- s[[paste0(of, ".missed")]]
    if (length(v) == 0L || holdsFixed(name, of)) {
      NA_real_
    } else {
      100 * mean(v, na.rm = TRUE)
    }
  }
  kinds <- c(
    f = "the new rows",
    sd = "the new rows' noise",
    shape = "the shapes",
    ratio = "the average rate ratios"
  )
  shares <- vapply(
    names(kinds),
    function(of) c(shareOf(arm, of), shareOf(against, of)),
    numeric(2L)
  )
  shares <- shares[, !apply(is.na(shares), 2L, all), drop = FALSE]
  said <- vapply(
    colnames(shares),
    function(of) {
      v <- shares[, of]
      under <- paste(two(v), "under", c(nameOf(arm), nameOf(against)))
      under[1L] <- sub(" ", paste(" percent of", kinds[[of]], ""), under[1L])
      if (is.na(v[1L])) {
        under[2L] <- sub(" ", paste(" percent of", kinds[[of]], ""), under[2L])
      }
      paste("by", paste(under[!is.na(v)], collapse = " and "))
    },
    ""
  )
  fixed <- Filter(
    function(name) holdsFixed(name, "shape"),
    c(arm, against)
  )
  c(
    if (length(said) > 0L) {
      sprintf("Vehtari's advice was missed %s.", listed(said))
    },
    if (length(fixed) > 0L) {
      sprintf(
        "The shape is held fixed under %s.",
        paste(vapply(fixed, nameOf, ""), collapse = " and ")
      )
    }
  )
}

# In how many data sets each version gave a count a probability of 0, where
# either did. A `set` of a real outcome is a split.
zerosText <- function(results, arm, against, set = "data sets") {
  countOf <- function(name) {
    zeros <- results$zeros[results$arm == name]
    c(sum(zeros > 0, na.rm = TRUE), sum(results$arm == name))
  }
  own <- countOf(arm)
  other <- countOf(against)
  if (own[1L] + other[1L] == 0L) {
    return(NULL)
  }
  sprintf(
    "%s gave a count a probability of 0 in %d of %d %s, %s in %d of %d.",
    nameOf(arm),
    own[1L],
    own[2L],
    set,
    nameOf(against),
    other[1L],
    other[2L]
  )
}

timeText <- function(results, arm, against) {
  ratio <- two(timeRatio(results, arm, against))
  if (ratio %in% c("NA", "NaN")) {
    return(NULL)
  }
  took <- if (ratio == "1") "as long" else paste(ratio, "times as long")
  sprintf("%s took %s as %s.", nameOf(arm), took, nameOf(against))
}

timeRatio <- function(results, arm, against) {
  both <- pairedRows(results[results$status == "ok", ], arm, against)
  sum(both$x$cpu) / sum(both$y$cpu)
}

# With several candidates that were compared with each other, the one of lowest
# error over the grid, those it did better than and those not told from it.
bestText <- function(d, candidates, among) {
  count <- length(candidates)
  if (count < 2L) {
    return(NULL)
  }
  if (!among) {
    return(sprintf(
      paste(
        "%d candidates were tried. They were not compared with each other, so",
        "none is called better than another."
      ),
      count
    ))
  }
  g <- d[d$measure == "gridError", ]
  own <- vapply(
    candidates,
    function(a) c(g$own[g$arm == a], g$other[g$against == a])[1L],
    0
  )
  best <- candidates[which.min(own)]
  g <- g[g$against != "default" & (g$arm == best | g$against == best), ]
  # each as the other candidate less the best
  flipped <- g$arm == best
  others <- ifelse(flipped, g$against, g$arm)
  turned <- g
  turned[flipped, c("estimate", "lo", "hi")] <- -g[
    flipped,
    c("estimate", "hi", "lo")
  ]
  told <- g$word %in% c("better", "worse")
  beaten <- vapply(
    which(told),
    function(i) {
      less <- turned[i, ]
      # by how much the best one's error is lower than the other's
      less[c("estimate", "lo", "hi")] <- -less[c("estimate", "hi", "lo")]
      sprintf(
        "%s (by %s percent, %s)",
        others[i],
        two(percent(less$estimate)),
        spanOf(less, percent)
      )
    },
    ""
  )
  held <- g$word == "withheld"
  alike <- which(!told & !held)
  allowed <- vapply(
    alike,
    function(i) allowedText(turned[i, ], others[i]),
    ""
  )
  c(
    sprintf(
      "%d candidates were tried and compared with each other. %s had the lowest error over the grid.",
      count,
      best
    ),
    if (length(beaten) > 0L) {
      sprintf("It did better there than %s.", listed(beaten))
    },
    if (length(alike) > 0L) {
      sprintf(
        "Between it and %s no difference was detected (%s).",
        listed(others[alike]),
        paste(allowed, collapse = "; ")
      )
    },
    if (any(held)) {
      sprintf(
        "No word is given between it and %s: failed fits would have helped one.",
        listed(others[held])
      )
    }
  )
}

paragraph <- function(...) {
  text <- c(...)
  if (length(text) > 0L) {
    cat(strwrap(paste(text, collapse = " "), 79L), sep = "\n")
    cat("\n")
  }
}

## ------------------------------------------------------------- the tables

withError <- function(e, digits = 3L) {
  sprintf("%.*g (%.2g)", digits, e[["estimate"]], e[["error"]])
}

# The lines of a table by setting and arm: `f` gives a list of those of one arm
# in one setting from its rows, the setting's label and the arm.
linesBy <- function(results, settings, f) {
  lines <- list()
  for (name in settings) {
    r <- results[results$problem == name, ]
    for (arm in unique(r$arm)) {
      lines <- c(lines, f(r[r$arm == arm, ], labelsOf(name), arm))
    }
  }
  lines
}

# A difference as its table prints it: an error's in percent, a coverage's in
# points, a log score's as it is.
differenceCells <- function(d) {
  if (is.na(d$lo)) {
    return(c("0", "", "alike in every set"))
  }
  scale <- switch(
    d$measure,
    score = function(x) x,
    cover = ,
    sdCover = ,
    ratioCover = function(x) 100 * x,
    percent
  )
  digits <- if (d$measure == "score") "%+.4f" else "%+.1f"
  c(
    sprintf(digits, scale(d$estimate)),
    if (d$lo == d$hi) {
      "the same in every set"
    } else {
      sprintf(paste0("[", digits, ", ", digits, "]"), scale(d$lo), scale(d$hi))
    },
    wordText(d$word)
  )
}

wordText <- function(word) {
  switch(
    word,
    none = "no difference detected",
    unresolved = "not resolved",
    withheld = "no word: failed fits",
    apart = "coverage differs, not told which is farther from 95",
    word
  )
}

measureTitles <- c(
  error = "RMSE of f: difference in percent",
  cover = "Coverage of f, points from 95: difference in points",
  score = "Log score of new counts: difference a count",
  ratioError = "RMSE of the average log rate ratio: difference in percent",
  ratioCover = paste(
    "Coverage of the average log rate ratio, points from 95: difference in",
    "points"
  )
)

measureTable <- function(d, measure, titles = measureTitles) {
  d <- d[d$measure == measure, ]
  if (nrow(d) == 0L) {
    return(invisible())
  }
  cat("\n", titles[[measure]], "\n", sep = "")
  each <- if (measure %in% coverages) {
    function(v) sprintf("%+.1f", 100 * (v - nominal))
  } else {
    function(v) sprintf("%.4g", v)
  }
  lines <- lapply(seq_len(nrow(d)), function(i) {
    r <- d[i, ]
    c(
      labelsOf(r$setting),
      format(r$sets),
      each(r$own),
      each(r$other),
      differenceCells(r),
      if (is.na(r$error)) {
        ""
      } else {
        sprintf("%.2g", if (r$measure == "score") r$error else 100 * r$error)
      }
    )
  })
  printLines(
    lines,
    c(
      c("setting", "sets", d$arm[1L], d$against[1L], "difference"),
      c("together", "", "its error")
    )
  )
}

# Every arm by itself in each setting, the yardsticks too: the means over data
# sets with their Monte Carlo errors, those of an effect's error as the root
# mean square and those of its coverage with Wilson's interval beside, since the
# error is 0 at a coverage of 1. Splits of one real set overlap, so their means
# are without.
ownColumns <- list(
  leading = c(
    c("rmse", "cover", "width", "logScore", "divergence")
  ),
  beside = c("bias", "count.rmse", "crps", "count.cover"),
  real = c("logScore", "crps", "count.cover"),
  shape = c("invShape.bias", "invShape.cover"),
  effects = c("ratio.error", "ratio.cover", "ratio.width"),
  effectsBeside = c(
    c("gap.error", "gap.cover", "gap.width", "rowRatio.rmse"),
    "rowRatio.cover"
  )
)

ownTable <- function(results, settings, columns, errors = TRUE) {
  columns <- intersect(columns, names(results))
  lines <- linesBy(results, settings, function(s, label, arm) {
    cells <- vapply(
      columns,
      function(column) {
        v <- s[[column]][!is.na(s[[column]])]
        if (length(v) < 2L) {
          ""
        } else if (!errors) {
          sprintf("%.4g", mean(v))
        } else if (column %in% c("ratio.error", "gap.error")) {
          withError(rootMeanSquareOver(v))
        } else if (column %in% c("ratio.cover", "gap.cover")) {
          s <- shareOver(v)
          sprintf("%s [%.3g, %.3g]", withError(s), s[["lo"]], s[["hi"]])
        } else if (column == "invShape.cover") {
          paste0(withError(meanOver(v)), ", ", length(v), " fits")
        } else {
          withError(meanOver(v), if (column == "logScore") 5L else 3L)
        }
      },
      ""
    )
    if (any(nzchar(cells))) list(c(label, arm, cells))
  })
  printLines(lines, c("setting", "arm", columns))
}

failuresTable <- function(results, settings) {
  lines <- linesBy(results, settings, function(s, label, arm) {
    failed <- s$status != "ok"
    if (any(failed)) {
      count <- sprintf("%d of %d", sum(failed), nrow(s))
      list(c(label, arm, count, substr(s$status[failed][1L], 1L, 60L)))
    }
  })
  if (length(lines) == 0L) {
    cat("No fit failed.\n")
  } else {
    printLines(lines, c("setting", "arm", "failed", "the first"))
  }
  invisible(length(lines))
}

# The comparisons of which a fit failed, as they are where both finished.
finishedTable <- function(d, finished) {
  d <- d[!is.na(d$finished), ]
  lines <- lapply(seq_len(nrow(d)), function(i) {
    r <- d[i, ]
    both <- finished[
      finished$arm == r$arm &
        finished$against == r$against &
        finished$measure == r$measure &
        finished$setting == r$setting,
    ]
    cells <- if (NROW(both) == 0L) {
      c("0", "under two pairs", "", "")
    } else {
      c(format(both$sets), differenceCells(both))
    }
    c(
      if (r$measure == "gridError") r$setting else labelsOf(r$setting),
      r$measure,
      paste(r$arm, "less", r$against),
      cells
    )
  })
  if (length(lines) > 0L) {
    cat("\nWhere both finished, and nothing stands in for a failed fit\n")
    printLines(
      lines,
      c(c("setting", "measure", "pair", "sets", "difference"), "together", "")
    )
  }
}

timeTable <- function(results, settings) {
  names <- unique(results$arm)
  lines <- lapply(settings, function(name) {
    s <- results[results$problem == name & results$status == "ok", ]
    means <- vapply(names, function(a) mean(s$cpu[s$arm == a]), 0)
    c(labelsOf(name), sprintf("%.1f", means))
  })
  printLines(lines, c("setting", names))
}

# A setting of an arm that does not reach its fit is dropped with a warning.
warnedTable <- function(results, settings) {
  lines <- linesBy(results, settings, function(s, label, arm) {
    warned <- sum(s$warnings > 0, na.rm = TRUE)
    if (warned > 0L) {
      list(c(label, arm, sprintf("%d of %d", warned, nrow(s))))
    }
  })
  if (length(lines) == 0L) {
    cat("No fit warned.\n")
  } else {
    cat("\nFits that warned: look at one of each version\n")
    printLines(lines, c("setting", "arm", "warned"))
  }
}

# For each kind of quantity: the median and the worst over fits, and the share
# that misses the advice, of rows for f and of fits for the others.
chainsTable <- function(results, settings) {
  middle <- function(v) stats::median(v, na.rm = TRUE)
  # with none that moved there is no value
  endOf <- function(v, f) if (all(is.na(v))) NA_real_ else f(v, na.rm = TRUE)
  ok <- results[results$status == "ok", ]
  lines <- linesBy(ok, settings, function(s, label, arm) {
    lapply(c("shape", "f", "sd", "ratio", "gap"), function(of) {
      column <- function(part) s[[paste0(of, ".", part)]]
      missed <- column("missed")
      if (length(missed) == 0L || all(is.na(missed))) {
        return(NULL)
      }
      if (holdsFixed(arm, of)) {
        return(c(label, arm, of, "fixed", rep("", 3L)))
      }
      draws <- vapply(
        c("bulk", "tail"),
        function(kind) {
          least <- endOf(column(paste0("worst.", kind)), min)
          sprintf("%.0f, %.0f", middle(column(paste0("chain.", kind))), least)
        },
        ""
      )
      worst <- endOf(column("worst.rhat"), max)
      c(
        c(label, arm, of),
        sprintf("%.3f, %.2f", middle(column("chain.rhat")), worst),
        draws,
        sprintf("%.1f%%", 100 * mean(missed, na.rm = TRUE))
      )
    })
  })
  printLines(
    Filter(Negate(is.null), lines),
    c("setting", "arm", "quantity", "R-hat", "bulk", "tail", "missed")
  )
}

# Estimates with their intervals, one line each, the first on top.
plotIntervals <- function(values, labels, xlab, cex, pch = 19, main = NULL) {
  height <- rev(seq_along(labels))
  graphics::plot(
    values[, 1L],
    height,
    pch = pch,
    xlim = range(0, values[is.finite(values)]),
    yaxt = "n",
    ylab = "",
    xlab = xlab,
    main = main
  )
  graphics::axis(2L, height, labels, las = 1L, cex.axis = cex)
  graphics::abline(v = 0, col = "gray")
  graphics::segments(values[, 2L], height, values[, 3L])
}

# One page a pair: the three leading measures over the settings, each with the
# interval that holds together with the others.
countPanels <- list(
  error = list("RMSE of f, percent", percent),
  cover = list("coverage of f, points", function(x) 100 * x),
  score = list("log score a count", identity)
)

plotCounts <- function(d, path, shown = countPanels) {
  ensureDir(dirname(path))
  settings <- unique(d$setting[d$measure == "error"])
  count <- length(shown)
  grDevices::pdf(path, 1 + 3 * count, 2 + 0.22 * length(settings))
  on.exit(grDevices::dev.off())
  for (pair in unique(paste(d$arm, "less", d$against))) {
    p <- d[paste(d$arm, "less", d$against) == pair, ]
    graphics::par(
      mfrow = c(1L, count),
      mar = c(4, 9, 2, 1),
      oma = c(0, 0, 2, 0)
    )
    for (measure in names(shown)) {
      s <- p[p$measure == measure, ]
      s <- s[match(settings, s$setting), ]
      values <- shown[[measure]][[2L]](as.matrix(s[c("estimate", "lo", "hi")]))
      plotIntervals(values, labelsOf(settings), shown[[measure]][[1L]], 0.8)
    }
    graphics::mtext(pair, outer = TRUE)
  }
}

## ------------------------------------------------------------- the reports

# Said in every report.
countLimits <- c(
  "The simulated settings leave out: models for series, for repeated units and for files",
  "whose rows depend on the count; thousands of small related fits; averages",
  "in the thousands; counts less scattered than Poisson; counts written as",
  "classes. In `contest` the step from the 2016 contest's responses to log",
  "counts and its limit of 3 standard deviations are ours. Every result is for",
  "the shipped chains and draws."
)

mayDecideCounts <- c(
  quick = "Quick: may stop an idea, no more.",
  full = paste(
    "Full: says which version did better or worse, on which measure, in which",
    "setting. No word is given to the study or to a version as a whole."
  )
)

reportCounts <- function(option, size) {
  of <- listOf(size)
  log <- readLog()
  question <- option("question")
  which <- names(of$sizes)[of$sizes == size]
  if (!question %in% log$question[log$size == size]) {
    stop("no run of '", question, "' at size ", size, " is in the log")
  }
  for (name in c("arms", "problems", "block")) {
    if (nzchar(option(name))) {
      stop(
        "a report of ",
        of$called,
        " is of the whole question: no ",
        name,
        "="
      )
    }
  }
  block <- blockOf(log, size, question)
  stored <- readResults(size)
  if (is.null(stored) && file.exists(cutPath(size))) {
    stop(
      "this report reads the whole file of results, ",
      basename(resultsPath(size)),
      ", and here is its cut alone, ",
      basename(cutPath(size))
    )
  }
  usual <- usualSets(size)[stored$problem]
  stored <- stored[(stored$rep - 1L) %/% usual + 1L == block, ]
  own <- log[log$size == size & log$question == question, ]
  if (which == "timing") {
    if (NROW(stored) == 0L) {
      stop("no fit is in: give the same `run` once more")
    }
    lacking <- names(which(usualSets(size) > 0L))
    lacking <- setdiff(lacking, stored$problem)
    if (length(lacking) > 0L) {
      paragraph(paste0("No fit is in of ", listed(labelsOf(lacking)), "."))
    }
    return(of$timing(stored))
  }
  protocol <- if (which == "full") protocolOf(question)
  jobs <- if (which == "full") {
    protocolJobs(log, question, block)
  } else {
    asked <- unique(c("default", unlist(strsplit(own$arms, " "))))
    jobsOf(size, pairsOf(size, asked), NULL, block, FALSE)
  }
  missing <- jobs$problem[missingFrom(jobs, stored)]
  # with the rest in, a real outcome whose file has changed cannot hold it up
  lost <- if (all(missing %in% realNames(of$problems()))) {
    holdReal(unique(missing))
  }
  missing <- table(missing[!missing %in% names(lost)])
  if (length(missing) > 0L) {
    stop(
      "nothing is compared before every fit is in: ",
      sum(missing),
      " of ",
      nrow(jobs),
      " are missing, of ",
      toString(sprintf("%s (%d)", names(missing), missing))
    )
  }
  jobs <- jobs[!jobs$problem %in% names(lost), ]
  results <- stored[!missingFrom(stored, jobs), ]
  if (which == "pilot") {
    return(pilotReport(results))
  }
  rates <- stored[stored$arm == of$standIn, ]
  for (reason in own$force[nzchar(own$force)]) {
    cat("Forced:", reason, "\n")
  }
  path <- paste0(question, "-", which, ".pdf")
  path <- file.path(dirname(resultsPath(size)), path)
  of$report(
    results,
    rates,
    which,
    question,
    protocol,
    path,
    setdiff(earlierReal(log, of), question),
    lost,
    triedCounts(log, of)
  )
}

# Every version in the log that a study on the list set against the default, with
# the studies that did, in their order.
triedCounts <- function(log, of = accuracyLists$counts) {
  log <- log[log$size %in% of$sizes[c("quick", "full")], ]
  if (nrow(log) == 0L) {
    return(list())
  }
  size <- names(of$sizes)[match(log$size, of$sizes)]
  names <- strsplit(log$arms, " ")
  studies <- rep(paste0(log$question, " (", size, ")"), lengths(names))
  names <- unlist(names)
  usual <- c("default", "again", of$yardsticks)
  new <- !names %in% usual
  lapply(split(studies[new], factor(names[new], unique(names[new]))), unique)
}

# The studies in the log that compared versions on the real sets.
earlierReal <- function(log, of = accuracyLists$counts) {
  compared <- of$sizes[c("quick", "full")]
  unique(log$question[log$real == "yes" & log$size %in% compared])
}

# What a report says before its results. `count` is how many comparisons are held
# together and `real` how many real outcomes are in it.
reportHead <- function(
  name,
  results,
  which,
  question,
  protocol,
  candidates,
  pairs,
  count,
  earlier,
  lost,
  real,
  tried
) {
  cat(name, ", ", which, ": ", question, "\n", sep = "")
  if (length(lost) > 0L) {
    cat(sprintf(
      "\nWITHOUT %d OF THE STUDY'S %d REAL OUTCOMES: a file is not the suite's copy\n",
      length(lost),
      length(lost) + real
    ))
    cat(lostLines(lost), sep = "\n")
    cat("All below is of the others, their intervals as wide as with all.\n\n")
  }
  cat(mayDecideCounts[[which]], "\n")
  cat(sprintf(
    "Candidates tried: %d (%s). Pairs: %d. Comparisons held together: %d.\n",
    length(candidates),
    toString(candidates),
    nrow(pairs),
    count
  ))
  if (length(tried) > 0L) {
    cat(sprintf(
      "Tried on this list so far, quick runs included: %d (%s).\n",
      length(tried),
      toString(names(tried))
    ))
    for (name in intersect(candidates, names(tried))) {
      before <- setdiff(tried[[name]], paste0(question, " (", which, ")"))
      if (length(before) > 0L) {
        cat("Studied before this:", name, "in", toString(before), "\n")
      }
    }
  }
  if (!is.null(protocol)) {
    cat(sprintf(
      "Protocol: %s, %g core-hours expected.\n",
      protocol$page,
      protocol$hours
    ))
  }
  if (length(protocol$cut) > 0L) {
    cat("Cut for the cost:", toString(protocol$cut), "\n")
  }
  buildsReport(results)
  cat("\nEarlier studies that used the real sets:", lostOrNone(earlier), "\n")
}

# `results` holds the fits of a whole question and `rates` the constant rates of
# the data sets it was needed on; `lost` says, by problem, why real outcomes are
# not among them, and `tried` is what triedCounts() gives.
countsReport <- function(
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
  settings <- intersect(names(countProblems), results$problem)
  real <- intersect(settings, realNames())
  settings <- setdiff(settings, real)
  yardsticks <- intersect(c("rate", "linear", "additive"), results$arm)
  candidates <- if (is.null(protocol)) {
    setdiff(unique(results$arm), c("default", yardsticks))
  } else {
    protocol$candidates
  }
  among <- isTRUE(protocol$among)
  pairs <- countPairs(candidates, among)
  results <- results[order(match(results$arm, c("default", candidates))), ]
  sameData(results)
  reportHead(
    countList,
    results,
    which,
    question,
    protocol,
    candidates,
    pairs,
    comparisonCount(settings, pairs),
    earlier,
    lost,
    length(real),
    tried
  )
  if (length(real) > 0L) {
    facts <- realFacts(real)
    cat(
      sum(facts$earlier),
      "of the",
      nrow(facts),
      "real outcomes were used in a study before this list.\n"
    )
    cat(sprintf(
      "Held together apart from these: means over sources, %d; real outcomes, %d.\n",
      nrow(pairs),
      nrow(pairs) * (length(real) + length(lost))
    ))
  }

  cat("\nFailures\n")
  failuresTable(results, c(settings, real))
  warnedTable(results, c(settings, real))
  scored <- standInRates(results, rates)
  both <- results
  results <- both[both$problem %in% settings, ]
  onReal <- both[both$problem %in% real, ]
  finished <- compareCounts(results[results$status == "ok", ], pairs, settings)
  d <- compareCounts(scored, pairs, settings)
  d <- confirmCounts(d, finished, results)
  finishedTable(d, finished)
  if (length(real) > 0L) {
    planned <- length(real) + length(lost)
    comparedOf <- function(results) {
      compareReal(results, pairs, facts, planned)
    }
    finished <- comparedOf(onReal[onReal$status == "ok", ])
    onSources <- comparedOf(scored[scored$problem %in% real, ])
    onSources <- confirmReal(onSources, finished, onReal)
    finishedReal(finished, onReal)
  }

  cat("\nWhat was found\n")
  for (i in seq_len(nrow(pairs))) {
    arm <- pairs$arm[i]
    against <- pairs$against[i]
    paragraph(
      pairText(d[d$arm == arm & d$against == against, ]),
      zerosText(results, arm, against),
      chainsText(results, arm, against),
      timeText(results, arm, against)
    )
    if (length(real) > 0L) {
      paragraph(
        realText(onSources[[i]], length(lost)),
        zerosText(onReal, arm, against, "splits"),
        chainsText(onReal, arm, against),
        timeText(onReal, arm, against)
      )
    }
  }
  if (which == "full") {
    paragraph(bestText(d, candidates, among))
  }

  cat("The settings\n")
  for (i in seq_len(nrow(pairs))) {
    p <- d[d$arm == pairs$arm[i] & d$against == pairs$against[i], ]
    cat("\n", pairs$arm[i], " less ", pairs$against[i], "\n", sep = "")
    for (measure in c("error", "cover", "score")) {
      measureTable(p, measure)
    }
  }
  if (!is.null(path)) {
    plotCounts(d, path)
    cat("\nFigure:", path, "\n")
  }
  cat(
    "\nEach by itself: means over data sets (Monte Carlo error); the coverage of",
    "an average effect with [Wilson's interval]\n"
  )
  ownTable(scored, settings, ownColumns$leading)
  if ("linear" %in% yardsticks && any(startsWith(settings, "motor"))) {
    paragraph(
      "In motor a class without claims has no finite estimate in the linear",
      "model, whose error of f there depends on where the fitting stopped."
    )
  }

  if (length(real) > 0L) {
    cat("\nReal outcomes: log score a count, the mean over splits\n")
    realTables(onSources)
    if (!is.null(path)) {
      path <- sub("[.]pdf$", "-real.pdf", path)
      plotReal(onSources, path)
      cat("\nFigure:", path, "\n")
    }
  } else {
    cat("\nReal outcomes: this size has none\n")
  }

  cat("\nEffects\n")
  for (i in seq_len(nrow(pairs))) {
    p <- d[d$arm == pairs$arm[i] & d$against == pairs$against[i], ]
    for (measure in c("ratioError", "ratioCover")) {
      measureTable(p, measure)
    }
  }
  cat("\n")
  effects <- settings[hasEffects(settings)]
  ownTable(scored, effects, ownColumns$effects)

  cat("\nTime: mean processor seconds of a fit\n")
  timeTable(both, c(settings, real))

  cat(
    "\nChains: median over fits, worst; the share, of rows for f and of fits",
    "for the others, not below an R-hat of 1.01 with over 400 draws\n"
  )
  chainsTable(both, c(settings, real))

  cat("\nBeside: secondary\n")
  ownTable(scored, settings, ownColumns$beside)
  cat("\n")
  ownTable(scored, settings, ownColumns$shape)
  if (any(c("poisson", "motor", "motor5k", "rates") %in% settings)) {
    paragraph(
      "The counts of poisson, motor and rates are Poisson, so their 1/shape is",
      "0: its bias is never below 0 there and it has no coverage."
    )
  }
  cat("\n")
  ownTable(scored, effects, ownColumns$effectsBeside)
  cat("\n")
  if (length(real) > 0L) {
    cat("On the real sets, secondary: means over splits\n")
    ownTable(scored, real, ownColumns$real, FALSE)
    cat("\n")
    paragraph(realLimits)
  }
  paragraph(countLimits)
  invisible(d)
}

sameData <- function(results) {
  key <- paste(results$problem, results$rep)
  sums <- tapply(results$data, key, function(v) length(unique(v[!is.na(v)])))
  if (any(sums > 1L)) {
    stop("arms saw different data in ", names(sums)[sums > 1L][1L])
  }
}

# The seconds of one fit of each setting, and what a study would take: the
# number a protocol's `hours` rests on. No score is printed. The real outcomes
# are put together by their training rows, since time also tells the size of the
# counts, which whoever writes a protocol should not learn outcome by outcome.
timingOfCounts <- function(results) {
  results <- results[order(match(results$problem, names(countProblems))), ]
  results$rows <- vapply(results$problem, countRowsOf, 0)
  results$sets <- usualSets(countSizes[["full"]])[results$problem]
  results$hours <- results$sets * (results$cpu + results$scoring) / 3600
  real <- results$problem %in% realNames()
  simulated <- results[!real, ]
  timingTable(simulated, "simulated fits")
  if (any(real)) {
    timingOfReal(results[real, ])
  }
}

# One line a setting, and the hours of all of a study's sets of them, `what`.
timingTable <- function(results, what) {
  lines <- lapply(seq_len(nrow(results)), function(i) {
    r <- results[i, ]
    c(
      labelsOf(r$problem),
      r$arm,
      if (r$status == "ok") "" else "failed",
      format(r$rows),
      sprintf("%.1f", r$cpu),
      sprintf("%.1f", r$cpu / r$rows * 500),
      sprintf("%.1f", r$scoring),
      sprintf("%.2f", r$hours)
    )
  })
  if (length(lines) > 0L) {
    printLines(
      lines,
      c(
        c("setting", "arm", "", "rows", "seconds", "for 500 rows"),
        c("scoring it", "hours, all its sets")
      )
    )
    for (arm in unique(results$arm)) {
      cat(sprintf(
        "%s: %.1f core-hours for the full study's %s, one version\n",
        arm,
        sum(results$hours[results$arm == arm], na.rm = TRUE),
        what
      ))
    }
  }
}

timingOfReal <- function(results) {
  bands <- c(0, 500, 1000, 2500, 5000, realTraining, Inf)
  below <- format(bands[-1L], big.mark = ",", trim = TRUE)
  names <- c(paste("under", below[-length(below)]), below[5L])
  band <- cut(results$rows, bands, names, right = FALSE)
  for (arm in unique(results$arm)) {
    lines <- list()
    for (b in levels(droplevels(band))) {
      r <- results[band == b & results$arm == arm, ]
      lines[[length(lines) + 1L]] <- c(
        b,
        format(nrow(r)),
        format(sum(r$status != "ok")),
        sprintf("%.0f", mean(r$rows)),
        sprintf("%.1f", mean(r$cpu, na.rm = TRUE)),
        sprintf("%.1f", 500 * sum(r$cpu, na.rm = TRUE) / sum(r$rows)),
        sprintf("%.1f", mean(r$scoring, na.rm = TRUE)),
        sprintf("%.2f", sum(r$hours, na.rm = TRUE))
      )
    }
    cat("\nReal outcomes under ", arm, ", by training rows\n", sep = "")
    printLines(
      lines,
      c(
        c("rows", "outcomes", "failed", "mean rows", "seconds"),
        c("for 500 rows", "scoring it", "hours, all splits")
      )
    )
    r <- results[results$arm == arm, ]
    short <- r$hours * pmin(1, cutTraining / r$rows)
    cat(sprintf(
      paste(
        "%s: %.1f core-hours for the full study's real sets, one version; about",
        "%.1f with at most %s rows to train, if time grows as rows do\n"
      ),
      arm,
      sum(r$hours, na.rm = TRUE),
      sum(short, na.rm = TRUE),
      format(cutTraining, big.mark = ",")
    ))
  }
}
