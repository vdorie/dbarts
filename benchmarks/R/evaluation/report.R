# The evaluation suite's reports: per problem, by kind, never one total. Every
# number stands beside its Monte Carlo error. Nothing here passes or fails an
# arm: a difference is given as its estimate, its 95 percent interval and the
# largest loss that interval still allows.

# What each kind is read on, the leading readings first. `how` is
#   error   a positive error of each data set: mean log ratio between arms
#   root    a signed error of one effect a data set: ratio of the root means
#   cover   a share of rows a data set; `one`, of one effect a data set
#   plain   a mean, given beside the others with no reading of loss
readingsOf <- function(...) {
  parts <- strsplit(c(...), " ")
  data.frame(
    metric = vapply(parts, `[`, "", 1L),
    how = vapply(parts, `[`, "", 2L),
    lead = vapply(parts, length, 0L) == 3L
  )
}

effectReadings <- c(
  "ate.error root lead",
  "ate.cover one lead",
  "ite.rmse error lead",
  "ite.cover cover lead"
)
besideEffects <- c(
  "ate.error plain",
  "ate.length plain",
  "ate.coverTails one",
  "ite.width plain",
  "ite.bias plain",
  "pate.error root",
  "pate.cover one",
  "pate.length plain"
)
knownReadings <- c("rmse error lead", "cover cover lead")
readings <- list(
  known = readingsOf(knownReadings, "width plain", "bias plain"),
  effects = readingsOf(
    effectReadings,
    knownReadings,
    besideEffects,
    "width plain",
    "bias plain"
  ),
  groups = readingsOf(
    "ate.error root lead",
    "ate.cover one lead",
    "group.rmse error lead",
    "group.cover cover lead",
    "ite.rmse error",
    "ite.cover cover",
    besideEffects,
    "group.width plain",
    "groupSd.rmse error",
    "groupSd.cover cover"
  ),
  continuous = readingsOf(
    "rmse error lead",
    "crps error",
    "cover cover",
    "width plain"
  ),
  yesno = readingsOf("logLoss error lead", "brier error", "auc plain")
)

# The average effect's error and length are read in sds of the outcome.
standardized <- function(r) {
  for (metric in c("ate.error", "ate.length", "pate.error", "pate.length")) {
    if (metric %in% names(r)) {
      r[[metric]] <- r[[metric]] / r$sdY
    }
  }
  r
}

# One arm's own reading, and the paired one against its reference.
readArm <- function(x, how, settings = NULL) {
  switch(
    how,
    root = rootMeanSquareOver(x),
    one = shareOver(x),
    meanOver(x, settings)
  )
}

# `m` is what matched() gives.
readPair <- function(m, how) {
  switch(
    how,
    root = rootRatioOver(m$x, m$reference, m$settings),
    error = pairedOver(log(m$x), log(m$reference), m$settings),
    pairedOver(m$x, m$reference, m$settings)
  )
}

# An arm's fits and its reference's on the data sets both finished.
matched <- function(x, y, metric) {
  x <- x[x$status == "ok" & !is.na(x[[metric]]), ]
  y <- y[y$status == "ok" & !is.na(y[[metric]]), ]
  shared <- intersect(x$rep, y$rep)
  list(
    x = x[[metric]][match(shared, x$rep)],
    reference = y[[metric]][match(shared, y$rep)],
    settings = settingsOf(x$problem[1L], shared)
  )
}

# The same in one real set, whose three folds make the test part half of the
# training part.
readSplits <- function(m, how) {
  d <- if (how == "error") log(m$x) - log(m$reference) else m$x - m$reference
  splitsOver(d, 0.5)
}

# The largest loss an interval still allows: in percent for an error; for a
# coverage, in points further from nominal than the reference, on either side.
largestLoss <- function(e, how, reference) {
  if (is.na(e[["hi"]])) {
    return("")
  }
  if (is.infinite(e[["hi"]])) {
    return("no bound")
  }
  if (how %in% c("root", "error")) {
    return(sprintf("%+.1f%%", 100 * (exp(e[["hi"]]) - 1)))
  }
  if (how == "plain") {
    return("")
  }
  ends <- pmin(pmax(reference + e[c("lo", "hi")], 0), 1)
  loss <- max(abs(ends - nominal)) - abs(reference - nominal)
  sprintf("%+.1f points", 100 * loss)
}

# A share of data sets stands with its interval, since its error at 1 is 0.
ownValue <- function(own, how) {
  value <- own[["estimate"]]
  error <- if (is.na(own[["error"]])) {
    "all alike"
  } else {
    sprintf("%.2g", own[["error"]])
  }
  switch(
    how,
    one = sprintf(
      "%6.3f [%.2f, %.2f] %+.3f",
      value,
      own[["lo"]],
      own[["hi"]],
      value - nominal
    ),
    cover = sprintf("%6.3f (%s) %+.3f", value, error, value - nominal),
    sprintf("%8.4g (%s)", value, error)
  )
}

readingLine <- function(own, pair, pairs, how, reference, precision) {
  text <- ownValue(own, how)
  if (is.null(pair)) {
    return(text)
  }
  versus <- sprintf(
    "%+.4f [%+.4f, %+.4f]",
    pair[["estimate"]],
    pair[["lo"]],
    pair[["hi"]]
  )
  label <- if (how == "plain") {
    ""
  } else {
    resolvedLabel(
      pair,
      precision[[if (how %in% c("root", "error")) 1L else 2L]]
    )
  }
  loss <- largestLoss(pair, how, reference)
  c(text, format(pairs), versus, loss, label)
}

# Always beside the readings: each arm's fits, failures, fits that warned and
# fits that settled, and the medians of its seconds and of its worst R-hat and
# effective draws.
fitsReport <- function(r, columns = "arm") {
  groups <- unique(r[columns])
  lines <- lapply(seq_len(nrow(groups)), function(i) {
    at <- Reduce(`&`, lapply(columns, function(k) r[[k]] == groups[[k]][i]))
    s <- r[at, ]
    ok <- s[s$status == "ok", ]
    middle <- function(column, digits) {
      formatC(stats::median(ok[[column]]), format = "f", digits = digits)
    }
    c(
      sub("^real[.]", "", unlist(groups[i, ])),
      format(nrow(s)),
      format(nrow(s) - nrow(ok)),
      format(sum(s$warnings > 0, na.rm = TRUE)),
      format(sum(ok$settled == 1, na.rm = TRUE)),
      middle("cpu", 1L),
      middle("rhat", 2L),
      middle("essBulk", 0L),
      middle("essTail", 0L)
    )
  })
  header <- c("fits", "failed", "warned", "settled", "seconds")
  printLines(lines, c(columns, header, c("R-hat", "bulk", "tail")))
}

# A comparison is flagged where either arm failed on more than 5 percent of the
# problem's data sets.
flagFailures <- function(x, y, arm, against, where = "") {
  for (s in list(x, y)) {
    failed <- sum(s$status != "ok")
    if (failed > 0.05 * nrow(s)) {
      cat(sprintf(
        "  FLAG %s%s against %s: %s failed on %d of %d data sets\n",
        where,
        arm,
        against,
        s$arm[1L],
        failed,
        nrow(s)
      ))
    }
  }
}

# A long arm at each length is read as an arm of its own, against its reference
# at the same length.
atLength <- function(arm, length) {
  long <- vapply(arm, function(a) arms[[a]]$long, NA)
  ifelse(long, paste0(arm, " x", length), arm)
}

# Arms of one library ran one build of each package, or a difference between
# them is not the settings' alone; an arm of its own library is held to itself.
buildsReport <- function(r) {
  shared <- vapply(r$arm, function(a) is.null(arms[[a]]$library), NA)
  for (field in intersect(c("build", "caller"), names(r))) {
    known <- !is.na(r[[field]])
    s <- unique(data.frame(
      group = ifelse(shared, r$package, r$arm),
      arm = r$arm,
      build = r[[field]]
    )[known, ])
    for (group in unique(s$group)) {
      those <- s[s$group == group, ]
      if (length(unique(those$build)) > 1L) {
        cat(
          "  WARNING: different builds of",
          if (field == "build") {
            group
          } else {
            "the package dbarts is called through"
          },
          "are compared:",
          toString(paste(those$arm, those$build)),
          "\n"
        )
      }
    }
  }
}

# The arms of one problem: failures, time and mixing, then each reading. Rows
# are paired by repetition; a repetition that failed for either arm is out of
# their comparison, and `pairs` says how many are left.
problemReport <- function(r, kind, precision) {
  checksums <- tapply(r$data, r$rep, function(v) length(unique(v[!is.na(v)])))
  if (any(checksums > 1L)) {
    stop("arms saw different data in ", r$problem[1L])
  }
  buildsReport(r)
  r <- standardized(r)
  first <- match(r$arm, unique(c("default", "default.long", r$arm)))
  r <- r[order(first, r$length, r$rep), ]
  own <- r$arm
  against <- vapply(own, function(a) arms[[a]]$against, "")
  against <- atLength(against, r$length)
  r$arm <- atLength(own, r$length)
  names <- unique(r$arm)
  against <- against[match(names, r$arm)]
  names(against) <- names
  byArm <- split(r, factor(r$arm, names))
  fitsReport(r)
  for (a in names) {
    s <- byArm[[a]]
    if (against[[a]] %in% names && against[[a]] != a) {
      flagFailures(s, byArm[[against[[a]]]], a, against[[a]])
    }
    late <- arms[[own[match(a, r$arm)]]]$long && s$length[1L] == max(r$length)
    apart <- sum(s$settled == 0 & s$status == "ok", na.rm = TRUE)
    if (late && apart > 0L) {
      cat(sprintf(
        "  %s not settled: %d of %d; %s\n",
        a,
        apart,
        nrow(s),
        "a difference is not credited to the model"
      ))
    }
  }
  k <- readings[[kind]]
  k <- k[k$metric %in% names(r), ]
  lines <- list()
  moves <- character()
  for (i in seq_len(nrow(k))) {
    metric <- k$metric[i]
    how <- k$how[i]
    for (a in names) {
      s <- byArm[[a]]
      s <- s[s$status == "ok" & !is.na(s[[metric]]), ]
      if (nrow(s) < 2L) {
        next
      }
      pair <- NULL
      pairs <- 0L
      level <- NA_real_
      if (against[[a]] %in% names && against[[a]] != a) {
        m <- matched(s, byArm[[against[[a]]]], metric)
        pairs <- length(m$x)
        if (pairs > 1L) {
          pair <- readPair(m, how)
          level <- mean(m$reference)
          if (how == "root" && !is.null(m$settings)) {
            ends <- leaveOutRange(m$x, m$reference, m$settings)
            moves <- c(
              moves,
              sprintf(
                "  %s, %s: %+.4f to %+.4f leaving out each setting in turn\n",
                metric,
                a,
                ends[1L],
                ends[2L]
              )
            )
          }
        }
      }
      line <- readingLine(
        readArm(s[[metric]], how, settingsOf(s$problem[1L], s$rep)),
        pair,
        pairs,
        how,
        level,
        precision
      )
      length(line) <- 5L
      line[is.na(line)] <- ""
      lines[[length(lines) + 1L]] <- c(
        if (a == names[1L]) labelOf(k[i, ]) else "",
        a,
        line
      )
    }
  }
  printLines(
    lines,
    c("", "arm", "value (error)", "pairs", "against its reference", "loss", "")
  )
  cat(moves, sep = "")
}

labelOf <- function(k) {
  name <- if (k$how == "plain" && endsWith(k$metric, ".error")) {
    sub("error$", "bias", k$metric)
  } else {
    k$metric
  }
  paste0(name, if (k$lead) " *")
}

printLines <- function(lines, header) {
  if (length(lines) == 0L) {
    return(invisible())
  }
  m <- rbind(header, do.call(rbind, lines))
  for (j in seq_len(ncol(m))) {
    m[, j] <- formatC(m[, j], width = -max(nchar(m[, j])))
  }
  cat(
    paste0("  ", trimws(apply(m, 1L, paste, collapse = "  "), "right")),
    sep = "\n"
  )
}

# The real sets of one kind of outcome: each set, then the sets as the sample.
realReport <- function(r, kind, precision) {
  sets <- tabarena()
  sets <- sets[paste0("real.", sets$name) %in% r$problem, ]
  k <- readings[[kind]]
  k <- k[k$metric %in% names(r), ]
  for (a in setdiff(unique(r$arm), "default")) {
    against <- arms[[a]]$against
    for (name in paste0("real.", sets$name)) {
      s <- r[r$problem == name, ]
      where <- paste0(sub("real.", "", name, fixed = TRUE), ", ")
      flagFailures(s[s$arm == a, ], s[s$arm == against, ], a, against, where)
    }
    for (i in which(k$how != "plain")) {
      how <- k$how[i]
      metric <- k$metric[i]
      values <- numeric()
      lines <- list()
      for (name in paste0("real.", sets$name)) {
        s <- r[r$problem == name, ]
        m <- matched(s[s$arm == a, ], s[s$arm == against, ], metric)
        if (length(m$x) == 0L) {
          lines[[length(lines) + 1L]] <- c(name, "no fits", "", "")
          next
        }
        e <- readSplits(m, how)
        values[[name]] <- e[["estimate"]]
        lines[[length(lines) + 1L]] <- c(
          name,
          sprintf("%.4g, %.4g", mean(m$reference), mean(m$x)),
          sprintf("%+.4f [%+.4f, %+.4f]", e[[1L]], e[[3L]], e[[4L]]),
          sprintf("%d splits", length(m$x))
        )
      }
      cat("\n", labelOf(k[i, ]), ", ", a, " against ", against, "\n", sep = "")
      printLines(lines, c("set", paste0(against, ", arm"), "difference", ""))
      if (length(values) > 1L) {
        e <- setsOver(values)
        cat(sprintf(
          paste(
            "  over %d sets %+.4f [%+.4f, %+.4f];",
            "resampled [%+.4f, %+.4f], Wilcoxon p %.2g %s\n"
          ),
          length(values),
          e[["estimate"]],
          e[["lo"]],
          e[["hi"]],
          e[["loResampled"]],
          e[["hiResampled"]],
          e[["wilcoxon"]],
          resolvedLabel(e, precision[[if (how == "error") 1L else 2L]])
        ))
      }
    }
  }
}

mayDecide <- c(
  quick = paste(
    "Quick: may stop an idea or call for the full size.",
    "It may not change a default or show that two settings are equal."
  ),
  full = paste(
    "Full: may recommend; the maintainer decides. It does not speak for sizes",
    "or outcomes it did not run."
  )
)

suiteReport <- function(results, size, ratio, coverage) {
  cat(mayDecide[[size]], "\n")
  cat("* leads. Errors: mean log ratio. Coverage: distance from", nominal, "\n")
  cat("Seconds, R-hat, effective draws: medians, of the worst quantity.\n")
  cat(
    "Precision stated: ratio ",
    if (is.na(ratio)) "none" else ratio,
    ", coverage ",
    if (is.na(coverage)) "none" else coverage,
    "\n",
    sep = ""
  )
  precision <- list(ratio, coverage)
  isReal <- startsWith(results$problem, "real.")
  for (name in intersect(names(problems), results$problem[!isReal])) {
    p <- problems[[name]]
    r <- results[results$problem == name, ]
    about <- paste0(p$kind, if (p$yesno) ", yes/no", ownMark(p))
    cat("\n", name, " (", about, ")\n", sep = "")
    problemReport(r, p$kind, precision)
  }
  for (kind in c("continuous", "yesno")) {
    sets <- tabarena()
    sets <- paste0("real.", sets$name[sets$outcome == kind])
    r <- results[results$problem %in% sets, ]
    if (nrow(r) > 0L) {
      cat("\nReal data, ", kind, "\n", sep = "")
      buildsReport(r)
      fitsReport(r, c("problem", "arm"))
      realReport(r, kind, precision)
    }
  }
}

## ------------------------------------------------- the spread, and the rows

# Per problem and leading reading, the half-width stated and the one reached of
# the difference between two arms. Exchanging the arms, or making all of one's
# errors smaller by any factor, changes nothing here.
spreadReport <- function(results, pair, precision) {
  lines <- list()
  for (name in intersect(names(problems), results$problem)) {
    r <- results[results$problem == name, ]
    k <- readings[[problems[[name]]$kind]]
    k <- k[k$lead & k$metric %in% names(r), ]
    for (i in seq_len(nrow(k))) {
      how <- k$how[i]
      arm <- function(a) r[r$arm == a, ]
      m <- matched(arm(pair[1L]), arm(pair[2L]), k$metric[i])
      sets <- length(m$x)
      if (sets < 2L) {
        next
      }
      e <- readPair(m, how)
      half <- unname(e["hi"] - e["lo"]) / 2
      stated <- precision[[if (how %in% c("root", "error")) 1L else 2L]]
      known <- isTRUE(is.finite(half))
      lines[[length(lines) + 1L]] <- c(
        name,
        k$metric[i],
        format(sets),
        if (is.na(stated)) "none" else format(stated),
        if (known) sprintf("%.4f", half) else "not known"
      )
    }
  }
  printLines(lines, c("problem", "reading", "data sets", "stated", "reached"))
}

# The extension the rule gives, from the sd of the paired log ratios and never
# their mean: a problem whose half-width on the error of the function or of the
# individual effects is above the stated one gets the data sets that would reach
# it, at most twice the usual count, in whole rounds of its settings; in the
# order of `may`, until the next would pass `hours`.
extensionOf <- function(results, pair, may, stated, hours) {
  chosen <- character()
  for (name in may) {
    r <- results[results$problem == name, ]
    arm <- lapply(pair, function(a) r[r$arm == a, ])
    needed <- 0
    for (metric in intersect(c("rmse", "ite.rmse"), names(r))) {
      m <- matched(arm[[1L]], arm[[2L]], metric)
      n <- length(m$x)
      e <- if (n > 1L) meansOver(log(m$x) - log(m$reference), m$settings)
      half <- if (n > 1L) 1.96 * sqrt(e$var[1L]) else 0
      if (isTRUE(half > stated)) {
        needed <- max(needed, ceiling(n * (half / stated)^2))
      }
    }
    round <- problems[[name]]$settings
    usual <- problems[[name]]$reps[["full"]]
    sets <- min(ceiling(needed / round) * round, 2 * usual)
    if (sets <= usual) {
      next
    }
    each <- vapply(arm, function(s) mean(s$cpu, na.rm = TRUE), 0)
    hours <- hours - (sets - usual) * sum(each) / 3600
    if (hours < 0) {
      break
    }
    chosen <- c(chosen, paste0(name, ":", sets))
  }
  paste(chosen, collapse = ",")
}

# The main comparison of a protocol against the training rows: for each plot
# and leading reading, one row a problem or real set.
rowDifferences <- function(results, protocol) {
  a <- protocol$main
  against <- arms[[a]]$against
  one <- function(plot, name, kind, read) {
    r <- results[results$problem == name, ]
    k <- readings[[kind]]
    k <- k[k$lead & k$metric %in% names(r), ]
    lines <- lapply(seq_len(nrow(k)), function(i) {
      m <- matched(r[r$arm == a, ], r[r$arm == against, ], k$metric[i])
      if (length(m$x) < 2L) {
        return(NULL)
      }
      e <- read(m, k$how[i])
      data.frame(
        plot = plot,
        problem = name,
        reading = k$metric[i],
        how = k$how[i],
        rows = stats::median(r$n, na.rm = TRUE),
        estimate = e[["estimate"]],
        lo = e[["lo"]],
        hi = e[["hi"]]
      )
    })
    do.call(rbind, lines)
  }
  simulated <- lapply(names(protocol$rows), function(plot) {
    lapply(protocol$rows[[plot]], function(name) {
      one(plot, name, problems[[name]]$kind, readPair)
    })
  })
  sets <- tabarena()
  real <- lapply(which(sets$listed), function(i) {
    kind <- sets$outcome[i]
    one(paste("real,", kind), paste0("real.", sets$name[i]), kind, readSplits)
  })
  do.call(rbind, c(unlist(simulated, recursive = FALSE), real))
}

# The same comparison in each setting of the problems that have a list of them:
# the means of the log ratio and of the difference in coverage.
settingDifferences <- function(results, protocol) {
  pair <- mainPair(protocol)
  listed <- vapply(problems, function(p) p$settings > 1L, NA)
  parts <- lapply(
    intersect(names(problems)[listed], results$problem),
    function(name) {
      r <- results[results$problem == name, ]
      k <- readings[[problems[[name]]$kind]]
      k <- k[k$lead & k$how != "root" & k$metric %in% names(r), ]
      lapply(seq_len(nrow(k)), function(i) {
        m <- matched(
          r[r$arm == pair[2L], ],
          r[r$arm == pair[1L], ],
          k$metric[i]
        )
        d <- if (k$how[i] == "error") {
          log(m$x / m$reference)
        } else {
          m$x - m$reference
        }
        means <- tapply(d, m$settings, mean)
        data.frame(
          problem = name,
          reading = k$metric[i],
          how = k$how[i],
          setting = as.integer(names(means)),
          estimate = as.vector(means)
        )
      })
    }
  )
  do.call(rbind, unlist(parts, recursive = FALSE))
}

unitOf <- function(how) {
  if (how %in% c("root", "error")) {
    "log ratio of errors"
  } else {
    "difference in coverage"
  }
}

# One panel a plot and reading against the training rows, then one a problem and
# reading over its settings, from the lowest to the highest.
plotDifferences <- function(rows, settings, path) {
  ensureDir(dirname(path))
  byRows <- split(rows, paste0(rows$plot, ": ", rows$reading))
  bySetting <- list()
  if (!is.null(settings)) {
    bySetting <- split(
      settings,
      paste0(settings$problem, ": ", settings$reading)
    )
  }
  grid <- grDevices::n2mfrow(length(byRows) + length(bySetting))
  grDevices::pdf(path, 3 * grid[2L], 3 * grid[1L])
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = grid, mar = c(4, 4, 2, 1))
  for (panel in names(byRows)) {
    p <- byRows[[panel]]
    ends <- c(p$lo, p$hi)
    graphics::plot(
      p$rows,
      p$estimate,
      log = "x",
      ylim = range(0, p$estimate, ends[is.finite(ends)]),
      pch = 19,
      main = panel,
      xlab = "training rows",
      ylab = unitOf(p$how[1L])
    )
    graphics::abline(h = 0, col = "gray")
    # an interval without an end runs off the plot
    edge <- graphics::par("usr")[3:4]
    graphics::segments(p$rows, pmax(p$lo, edge[1L]), y1 = pmin(p$hi, edge[2L]))
  }
  for (panel in names(bySetting)) {
    p <- bySetting[[panel]]
    graphics::plot(
      sort(p$estimate),
      pch = 19,
      ylim = range(0, p$estimate),
      main = panel,
      xlab = "settings, in order",
      ylab = unitOf(p$how[1L])
    )
    graphics::abline(h = 0, col = "gray")
  }
}

# Ours beside the published numbers (published.csv), both with their errors; two
# errors apart is agreement. A paper that prints no error is given ours at its
# own repetitions, or the binomial one for a coverage of one effect; ours for
# that is from Wilson's interval. `verdict` is what a difference was found to
# come from, and may say that a reading within two errors is no agreement. The papers' effects are in units
# of the outcome, so nothing is standardized but where the table says "sd".
publishedReport <- function(results) {
  published <- utils::read.csv(file.path(harnessDir(), "published.csv"))
  lines <- list()
  within <- logical()
  agrees <- logical()
  for (i in seq_len(nrow(published))) {
    p <- published[i, ]
    s <- results[results$problem == p$problem & results$arm == p$arm, ]
    s <- s[s$status == "ok", ]
    if (nrow(s) < 2L) {
      next
    }
    x <- s[[p$metric]]
    if (p$unit == "sd" && !grepl("cover", p$metric, fixed = TRUE)) {
      x <- x / s$sdY
    }
    own <- switch(
      p$how,
      root = rootMeanSquareOver(x),
      one = {
        e <- shareOver(x)
        e[["error"]] <- (e[["hi"]] - e[["lo"]]) / 2 / stats::qnorm(0.975)
        e
      },
      mean = meanOver(x),
      {
        at <- as.numeric(sub("q", "", p$how)) / 100
        q <- function(i) stats::quantile(x[i], at, names = FALSE)
        estimate(q(seq_along(x)), sd(resampled(length(x), q)))
      }
    )
    theirs <- if (p$how == "one") {
      sqrt(p$value * (1 - p$value) / p$reps)
    } else {
      own[["error"]] * sqrt(length(x) / p$reps)
    }
    z <- (own[["estimate"]] - p$value) / sqrt(own[["error"]]^2 + theirs^2)
    within <- c(within, abs(z) <= 2)
    agrees <- c(agrees, abs(z) <= 2 && startsWith(p$verdict, "agrees"))
    lines[[length(lines) + 1L]] <- c(
      p$problem,
      p$arm,
      paste(p$metric, p$how),
      sprintf("%.3g (%.2g)", p$value, theirs),
      sprintf("%.3g (%.2g)", own[["estimate"]], own[["error"]]),
      sprintf("%+.1f", z),
      sprintf("%d, %d", p$reps, length(x)),
      p$source,
      p$verdict
    )
  }
  printLines(
    lines,
    c(
      c("problem", "arm", "reading", "theirs", "ours", "z", "sets"),
      c("source", "verdict")
    )
  )
  cat(
    sum(agrees, na.rm = TRUE),
    "of",
    length(agrees),
    "agree;",
    sum(within, na.rm = TRUE),
    "are within two errors\n"
  )
}
