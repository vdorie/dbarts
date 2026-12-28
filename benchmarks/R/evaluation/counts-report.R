# The report of a study of counts: which version did better or worse, on which
# measure, in which setting, by how much. run.R sources this file after
# report.R.
#
# In a pair three measures are compared in every setting, the error of f, its
# coverage and the log score; the error and the coverage of the average rate
# ratio where there is a treatment; and the mean log ratio of errors over the
# nine settings of the grid. The intervals of all pairs of a study hold together
# at 95 percent (Bonferroni). The real sets are in counts-report-real.R.

## --------------------------------------------------------- the comparisons

gridSettings <- paste0("grid-", countGrid$setting)

hasEffects <- function(settings) {
  startsWith(settings, "contest-") | settings == "rates"
}

# How many comparisons a study makes, and the probability below the upper end of
# each one's interval.
comparisonCount <- function(settings, pairs) {
  one <- 3L *
    length(settings) +
    2L * sum(hasEffects(settings)) +
    all(gridSettings %in% settings)
  one * nrow(pairs)
}
togetherAt <- function(count) 1 - 0.025 / count

# One comparison: the arm less its reference in `estimate`, its Monte Carlo
# error and interval; each one's own value with, for a coverage, its own
# interval at the same level.
comparisonRow <- function(measure, setting, e, x, y, sets) {
  data.frame(
    measure = measure,
    setting = setting,
    sets = sets,
    estimate = e[["estimate"]],
    error = e[["error"]],
    lo = e[["lo"]],
    hi = e[["hi"]],
    own = x[["estimate"]],
    ownLo = x[["lo"]],
    ownHi = x[["hi"]],
    other = y[["estimate"]],
    otherLo = y[["lo"]],
    otherHi = y[["hi"]]
  )
}

# The comparisons of one pair over `settings`, on the data sets both have in the
# table.
comparePair <- function(results, arm, against, settings, at) {
  rows <- lapply(settings, function(name) {
    r <- results[results$problem == name, ]
    x <- r[r$arm == arm, ]
    y <- r[r$arm == against, ]
    shared <- intersect(x$rep, y$rep)
    x <- x[match(shared, x$rep), ]
    y <- y[match(shared, y$rep), ]
    sets <- length(shared)
    if (sets < 2L) {
      return(NULL)
    }
    one <- function(measure, e, over, metric) {
      own <- lapply(list(x, y), function(s) over(s[[metric]]))
      comparisonRow(measure, name, e, own[[1L]], own[[2L]], sets)
    }
    over <- function(v) meanOver(v, at = at)
    paired <- function(metric) {
      pairedOver(x[[metric]], y[[metric]], at = at)
    }
    rbind(
      one("error", pairedOver(log(x$rmse), log(y$rmse), at = at), over, "rmse"),
      one("cover", paired("cover"), over, "cover"),
      one("score", paired("logScore"), over, "logScore"),
      if (hasEffects(name)) {
        rbind(
          one(
            "ratioError",
            rootRatioOver(x$ratio.error, y$ratio.error, at = at),
            rootMeanSquareOver,
            "ratio.error"
          ),
          one(
            "ratioCover",
            paired("ratio.cover"),
            function(v) shareOver(v, at),
            "ratio.cover"
          )
        )
      }
    )
  })
  if (all(gridSettings %in% settings)) {
    r <- results[results$problem %in% gridSettings, ]
    key <- paste(r$problem, r$rep)
    x <- r[r$arm == arm, ]
    y <- r[r$arm == against, ]
    shared <- intersect(key[r$arm == arm], key[r$arm == against])
    x <- x[match(shared, paste(x$problem, x$rep)), ]
    y <- y[match(shared, paste(y$problem, y$rep)), ]
    e <- pairedOver(log(x$rmse), log(y$rmse), x$problem, at)
    own <- meanOver(log(x$rmse), x$problem)
    other <- meanOver(log(y$rmse), y$problem)
    rows <- c(
      rows,
      list(comparisonRow("gridError", "the grid", e, own, other, nrow(x)))
    )
  }
  rows <- do.call(rbind, rows)
  if (!is.null(rows)) {
    data.frame(arm = arm, against = against, rows)
  }
}

compareCounts <- function(results, pairs, settings) {
  at <- togetherAt(comparisonCount(settings, pairs))
  d <- lapply(seq_len(nrow(pairs)), function(i) {
    comparePair(results, pairs$arm[i], pairs$against[i], settings, at)
  })
  d <- do.call(rbind, d)
  d$word <- vapply(seq_len(nrow(d)), function(i) wordOf(d[i, ]), "")
  d
}

# What may be written of one comparison: "better" or "worse", of the arm, where
# the interval of the difference leaves out zero; else "none", for no difference
# detected, or "unresolved", where the interval has no bound. Of two coverages
# the one farther from nominal did worse if its own interval leaves nominal out
# as well; if it holds nominal, the coverages are "apart" and neither did worse.
# Where one so covers too little and the other too much it is "opposite", and
# neither is better.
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
  if (d$measure %in% c("cover", "ratioCover")) {
    side <- function(lo, hi) {
      if (is.na(lo)) 0 else (lo > nominal) - (hi < nominal)
    }
    own <- side(d$ownLo, d$ownHi)
    other <- side(d$otherLo, d$otherHi)
    if (own * other < 0) {
      return("opposite")
    }
    if (abs(d$own - nominal) > abs(d$other - nominal)) {
      return(if (own != 0) "worse" else "apart")
    }
    return(if (other != 0) "better" else "apart")
  }
  higher <- d$lo > 0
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
# leaving it out does not favor the version that failed.
countScores <- c(
  c("rmse", "cover", "cover90", "width", "bias", "count.rmse", "logScore"),
  c("divergence", "crps", "count.cover", "invShape.bias"),
  c("ratio.error", "ratio.cover", "ratio.cover90", "ratio.width"),
  c("gap.error", "gap.cover", "gap.cover90", "gap.width"),
  # a dead process leaves no numbers of rows
  c("n", "tested"),
  paste0("rowRatio.", c("rmse", "cover", "cover90", "width", "bias"))
)

standInRates <- function(results, rates) {
  failed <- which(results$status != "ok")
  rates <- rates[rates$status == "ok", ]
  at <- match(
    paste(results$problem, results$rep)[failed],
    paste(rates$problem, rates$rep)
  )
  if (anyNA(at)) {
    stop(
      "no constant rate for ",
      sum(is.na(at)),
      " failed fits: give the same `run` once more"
    )
  }
  columns <- intersect(countScores, names(results))
  results[failed, columns] <- rates[at, columns]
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

labelsOf <- function(settings) {
  vapply(settings, function(s) countProblems[[s]]$label, "")
}

# The ends of an interval in the direction its estimate has, the smaller first.
spanOf <- function(d, to = identity) {
  ends <- sort(abs(to(c(d$lo, d$hi))))
  paste(two(ends[1L]), "to", two(ends[2L]))
}

signedSpan <- function(d) {
  ends <- 100 * c(d$estimate, d$lo, d$hi)
  ends <- paste0(ifelse(ends < 0, "-", ""), two(ends))
  sprintf("difference %s, %s to %s", ends[1L], ends[2L], ends[3L])
}

# What was detected in one measure, setting by setting, and what the intervals
# of the rest allow. `each` writes one setting's; `does` and `did` begin the
# sentences of one word.
measureText <- function(d, each, begins, what, allows) {
  said <- character()
  for (word in names(begins)) {
    those <- d[d$word == word, ]
    if (nrow(those) > 0L) {
      parts <- vapply(
        seq_len(nrow(those)),
        function(i) {
          each(those[i, ], labelsOf(those$setting[i]))
        },
        ""
      )
      said <- c(said, paste0(begins[[word]], " ", listed(parts), "."))
    }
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
    at <- which.max(worst)
    where <- if (nrow(none) == 1L) {
      sprintf(
        "No difference in %s was detected in %s",
        what,
        labelsOf(none$setting)
      )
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
    at <- if (nrow(none) > 1L) {
      sprintf(" (%s)", labelsOf(none$setting[at]))
    } else {
      ""
    }
    said <- c(said, paste0(where, "; ", allows(two(max(worst))), at, "."))
  }
  said
}

# The paragraph of one pair: the mean over the grid, then every setting that did
# better or worse, by the measures in their order.
pairText <- function(d) {
  arm <- nameOf(d$arm[1L])
  other <- nameOf(d$against[1L])
  of <- function(measure) d[d$measure == measure, ]
  c(
    gridText(of("gridError"), arm, other),
    measureText(
      of("error"),
      function(d, label) {
        sprintf(
          "by %s percent (%s) in %s",
          two(percent(d$estimate)),
          spanOf(d, percent),
          label
        )
      },
      c(
        better = sprintf("%s's error of f was lower", arm),
        worse = sprintf("%s's error of f was higher", arm)
      ),
      "error",
      function(x) sprintf("%s may be up to %s percent worse", arm, x)
    ),
    measureText(
      of("cover"),
      coverText,
      coverBegins(arm, "intervals"),
      "coverage",
      function(x) {
        sprintf("%s's may be up to %s points farther from 95", arm, x)
      }
    ),
    measureText(
      of("score"),
      function(d, label) {
        sprintf("by %s a count (%s) in %s", two(d$estimate), spanOf(d), label)
      },
      c(
        better = sprintf("%s's log score of new counts was better", arm),
        worse = sprintf("%s's log score of new counts was worse", arm)
      ),
      "log score",
      function(x) sprintf("%s may be up to %s a count worse", arm, x)
    ),
    if (nrow(of("ratioError")) > 0L) {
      c(
        measureText(
          of("ratioError"),
          function(d, label) {
            sprintf(
              "by %s percent (%s) in %s",
              two(percent(d$estimate)),
              spanOf(d, percent),
              label
            )
          },
          c(
            better = sprintf(
              "%s's error of the average rate ratio was lower",
              arm
            ),
            worse = sprintf(
              "%s's error of the average rate ratio was higher",
              arm
            )
          ),
          "the error of the average rate ratio",
          function(x) sprintf("%s may have up to %s percent more", arm, x)
        ),
        measureText(
          of("ratioCover"),
          coverText,
          coverBegins(arm, "intervals of the average rate ratio"),
          "the coverage of the average rate ratio",
          function(x) {
            sprintf("%s's may be up to %s points farther from 95", arm, x)
          }
        )
      )
    }
  )
}

coverBegins <- function(arm, intervals) {
  c(
    better = sprintf("%s's %s did better", arm, intervals),
    worse = sprintf("%s's %s did worse", arm, intervals),
    apart = sprintf(
      "For %s's %s coverage differs, neither did worse:",
      arm,
      intervals
    ),
    opposite = sprintf(
      paste(
        "Neither's %s did better where one covered too little and the other",
        "too much:"
      ),
      intervals
    )
  )
}

coverText <- function(d, label) {
  sprintf(
    "in %s, covering %s percent against %s (%s)",
    label,
    two(100 * d$own),
    two(100 * d$other),
    signedSpan(d)
  )
}

gridText <- function(d, arm, other) {
  if (nrow(d) == 0L) {
    return(NULL)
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
    },
    if (any(shares > 0, na.rm = TRUE)) {
      "So the chains, not only the model, may have shaped this."
    }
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
  ok <- results[results$status == "ok", ]
  key <- paste(ok$problem, ok$rep)
  shared <- intersect(key[ok$arm == arm], key[ok$arm == against])
  ok <- ok[key %in% shared, ]
  sum(ok$cpu[ok$arm == arm]) / sum(ok$cpu[ok$arm == against])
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
  alike <- which(!told)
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
    ratioCover = function(x) 100 * x,
    percent
  )
  digits <- if (d$measure == "score") "%+.4f" else "%+.1f"
  c(
    sprintf(digits, scale(d$estimate)),
    sprintf(paste0("[", digits, ", ", digits, "]"), scale(d$lo), scale(d$hi)),
    wordText(d$word)
  )
}

wordText <- function(word) {
  switch(
    word,
    none = "no difference detected",
    unresolved = "not resolved",
    opposite = "one too little, one too much",
    apart = "coverage differs, neither did worse",
    word
  )
}

measureTitles <- c(
  error = "RMSE of f: difference in percent",
  cover = "Coverage of f: difference in points",
  score = "Log score of new counts: difference a count",
  ratioError = "RMSE of the average log rate ratio: difference in percent",
  ratioCover = "Coverage of the average log rate ratio: difference in points"
)

measureTable <- function(d, measure) {
  d <- d[d$measure == measure, ]
  if (nrow(d) == 0L) {
    return(invisible())
  }
  cat("\n", measureTitles[[measure]], "\n", sep = "")
  lines <- lapply(seq_len(nrow(d)), function(i) {
    r <- d[i, ]
    c(
      labelsOf(r$setting),
      format(r$sets),
      sprintf("%.4g", r$own),
      sprintf("%.4g", r$other),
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
# mean square. Splits of one real set overlap, so their means are without.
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
  lines <- list()
  for (name in settings) {
    r <- results[results$problem == name, ]
    for (arm in unique(r$arm)) {
      s <- r[r$arm == arm, ]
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
            withError(shareOver(v))
          } else if (column == "invShape.cover") {
            paste0(withError(meanOver(v)), ", ", length(v), " fits")
          } else {
            withError(meanOver(v), if (column == "logScore") 5L else 3L)
          }
        },
        ""
      )
      if (any(nzchar(cells))) {
        lines[[length(lines) + 1L]] <- c(labelsOf(name), arm, cells)
      }
    }
  }
  printLines(lines, c("setting", "arm", columns))
}

failuresTable <- function(results, settings) {
  lines <- list()
  for (name in settings) {
    for (arm in unique(results$arm)) {
      s <- results[results$problem == name & results$arm == arm, ]
      failed <- s$status != "ok"
      if (any(failed)) {
        lines[[length(lines) + 1L]] <- c(
          labelsOf(name),
          arm,
          sprintf("%d of %d", sum(failed), nrow(s)),
          substr(s$status[failed][1L], 1L, 60L)
        )
      }
    }
  }
  if (length(lines) == 0L) {
    cat("No fit failed.\n")
  } else {
    printLines(lines, c("setting", "arm", "failed", "the first"))
  }
  invisible(length(lines))
}

# Where a fit of either arm failed, the same comparisons on the data sets that
# both finished.
finishedTable <- function(results, d) {
  failed <- results[results$status != "ok", ]
  finished <- results[results$status == "ok", ]
  lines <- list()
  count <- comparisonCount(
    unique(d$setting[d$measure == "error"]),
    unique(d[c("arm", "against")])
  )
  for (i in which(d$measure != "gridError")) {
    r <- d[i, ]
    if (
      !any(failed$problem == r$setting & failed$arm %in% c(r$arm, r$against))
    ) {
      next
    }
    both <- comparePair(
      finished,
      r$arm,
      r$against,
      r$setting,
      togetherAt(count)
    )
    both <- both[both$measure == r$measure, ]
    cells <- if (NROW(both) == 0L) {
      c("0", "under two pairs", "", "")
    } else {
      both$word <- wordOf(both)
      c(format(both$sets), differenceCells(both))
    }
    lines[[length(lines) + 1L]] <- c(
      labelsOf(r$setting),
      r$measure,
      paste(r$arm, "less", r$against),
      cells
    )
  }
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

# For each kind of quantity: the median and the worst over fits, and the share
# that misses the advice, of rows for f and of fits for the others.
chainsTable <- function(results, settings) {
  lines <- list()
  for (name in settings) {
    for (arm in unique(results$arm)) {
      s <- results[results$problem == name & results$arm == arm, ]
      s <- s[s$status == "ok", ]
      for (of in c("shape", "f", "ratio", "gap")) {
        column <- function(part) s[[paste0(of, ".", part)]]
        if (length(column("missed")) == 0L || all(is.na(column("missed")))) {
          next
        }
        if (holdsFixed(arm, of)) {
          lines[[length(lines) + 1L]] <- c(
            c(labelsOf(name), arm, of, "fixed"),
            rep("", 3L)
          )
          next
        }
        # with none that moved there is no value
        endOf <- function(v, f) {
          if (all(is.na(v))) NA_real_ else f(v, na.rm = TRUE)
        }
        middle <- function(part) stats::median(column(part), na.rm = TRUE)
        lines[[length(lines) + 1L]] <- c(
          labelsOf(name),
          arm,
          of,
          sprintf(
            "%.3f, %.2f",
            middle("chain.rhat"),
            endOf(column("worst.rhat"), max)
          ),
          vapply(
            c("bulk", "tail"),
            function(kind) {
              sprintf(
                "%.0f, %.0f",
                middle(paste0("chain.", kind)),
                endOf(column(paste0("worst.", kind)), min)
              )
            },
            ""
          ),
          sprintf("%.1f%%", 100 * mean(column("missed"), na.rm = TRUE))
        )
      }
    }
  }
  printLines(
    lines,
    c("setting", "arm", "quantity", "R-hat", "bulk", "tail", "missed")
  )
}

# One page a pair: the three leading measures over the settings, each with the
# interval that holds together with the others.
plotCounts <- function(d, path) {
  ensureDir(dirname(path))
  settings <- unique(d$setting[d$measure == "error"])
  grDevices::pdf(path, 10, 2 + 0.22 * length(settings))
  on.exit(grDevices::dev.off())
  for (pair in unique(paste(d$arm, "less", d$against))) {
    p <- d[paste(d$arm, "less", d$against) == pair, ]
    graphics::par(mfrow = c(1L, 3L), mar = c(4, 9, 2, 1), oma = c(0, 0, 2, 0))
    for (measure in c("error", "cover", "score")) {
      s <- p[p$measure == measure, ]
      s <- s[match(settings, s$setting), ]
      values <- as.matrix(s[c("estimate", "lo", "hi")])
      values <- switch(
        measure,
        error = percent(values),
        cover = 100 * values,
        values
      )
      height <- rev(seq_along(settings))
      graphics::plot(
        values[, 1L],
        height,
        pch = 19,
        xlim = range(0, values, na.rm = TRUE),
        yaxt = "n",
        ylab = "",
        xlab = c(
          error = "RMSE of f, percent",
          cover = "coverage of f, points",
          score = "log score a count"
        )[[measure]]
      )
      graphics::axis(2L, height, labelsOf(settings), las = 1L, cex.axis = 0.8)
      graphics::abline(v = 0, col = "gray")
      graphics::segments(values[, 2L], height, values[, 3L])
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
  log <- readLog()
  question <- option("question")
  which <- names(countSizes)[countSizes == size]
  if (!question %in% log$question[log$size == size]) {
    stop("no run of '", question, "' at size ", size, " is in the log")
  }
  for (name in c("arms", "problems", "block")) {
    if (nzchar(option(name))) {
      stop(
        "a report of the count list is of the whole question: no ",
        name,
        "="
      )
    }
  }
  block <- blockOf(log, size, question)
  stored <- readResults(size)
  if (is.null(stored)) {
    stop("no fit of size ", size, " is in: give the same `run` once more")
  }
  usual <- usualSets(size)[stored$problem]
  stored <- stored[(stored$rep - 1L) %/% usual + 1L == block, ]
  own <- log[log$size == size & log$question == question, ]
  if (which == "timing") {
    return(timingOfCounts(stored))
  }
  protocol <- if (which == "full") protocolOf(question)
  jobs <- if (which == "full") {
    protocolJobs(log, question, block)
  } else {
    asked <- unique(c("default", unlist(strsplit(own$arms, " "))))
    jobsOf(size, pairsOf(size, asked), NULL, block, FALSE)
  }
  missing <- sum(missingFrom(jobs, stored))
  if (missing > 0L) {
    stop(
      "nothing is compared before every fit is in: ",
      missing,
      " of ",
      nrow(jobs),
      " are missing"
    )
  }
  results <- stored[!missingFrom(stored, jobs), ]
  rates <- stored[stored$arm == "rate", ]
  for (reason in own$force[nzchar(own$force)]) {
    cat("Forced:", reason, "\n")
  }
  path <- paste0(question, "-", which, ".pdf")
  path <- file.path(dirname(resultsPath(size)), path)
  countsReport(
    results,
    rates,
    which,
    question,
    protocol,
    path,
    setdiff(earlierReal(log), question)
  )
}

# The studies in the log that compared versions on the real sets.
earlierReal <- function(log) {
  compared <- countSizes[c("quick", "full")]
  unique(log$question[log$real == "yes" & log$size %in% compared])
}

# `results` holds the fits of a whole question and `rates` the constant rates of
# the data sets it was needed on.
countsReport <- function(
  results,
  rates,
  which,
  question,
  protocol = NULL,
  path = NULL,
  earlier = character()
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
  count <- comparisonCount(settings, pairs)
  cat(countList, ", ", which, ": ", question, "\n", sep = "")
  cat(mayDecideCounts[[which]], "\n")
  cat(sprintf(
    "Candidates tried: %d (%s). Pairs: %d. Comparisons held together: %d.\n",
    length(candidates),
    toString(candidates),
    nrow(pairs),
    count
  ))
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
  if (length(real) > 0L) {
    facts <- realFacts(real)
    cat(
      sum(facts$earlier),
      "of the",
      nrow(facts),
      "real outcomes were used in a study before this list.\n"
    )
  }

  cat("\nFailures\n")
  failuresTable(results, c(settings, real))
  scored <- standInRates(results, rates)
  both <- results
  results <- both[both$problem %in% settings, ]
  onReal <- both[both$problem %in% real, ]
  d <- compareCounts(scored, pairs, settings)
  finishedTable(results, d)
  if (length(real) > 0L) {
    onSources <- compareReal(scored[scored$problem %in% real, ], pairs, facts)
    finishedReal(onReal, pairs, facts)
  }

  cat("\nWhat was found\n")
  for (i in seq_len(nrow(pairs))) {
    arm <- pairs$arm[i]
    against <- pairs$against[i]
    paragraph(
      pairText(d[d$arm == arm & d$against == against, ]),
      chainsText(results, arm, against),
      timeText(results, arm, against)
    )
    if (length(real) > 0L) {
      paragraph(
        realText(onSources[[i]]),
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
  cat("\nEach by itself: means over data sets (Monte Carlo error)\n")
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
  lines <- lapply(seq_len(nrow(simulated)), function(i) {
    r <- simulated[i, ]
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
    for (arm in unique(simulated$arm)) {
      at <- simulated$arm == arm
      cat(sprintf(
        "%s: %.1f core-hours for the full study's simulated fits, one version\n",
        arm,
        sum(simulated$hours[at], na.rm = TRUE)
      ))
    }
  }
  if (any(real)) {
    timingOfReal(results[real, ])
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
