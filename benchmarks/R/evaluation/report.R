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
readArm <- function(x, how) {
  switch(
    how,
    root = rootMeanSquareOver(x),
    one = shareOver(x),
    meanOver(x)
  )
}

readPair <- function(x, reference, how) {
  switch(
    how,
    root = rootRatioOver(x, reference),
    error = pairedOver(log(x), log(reference)),
    pairedOver(x, reference)
  )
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

# Always beside the readings: each arm's fits, failures and fits that warned,
# and the medians of its seconds and of its worst R-hat and effective draws.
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
      middle("cpu", 1L),
      middle("rhat", 2L),
      middle("essBulk", 0L),
      middle("essTail", 0L)
    )
  })
  header <- c("fits", "failed", "warned", "seconds", "R-hat", "bulk", "tail")
  printLines(lines, c(columns, header))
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
  names <- unique(c("default", "default.long", r$arm))
  names <- names[names %in% r$arm]
  byArm <- lapply(names, function(a) {
    s <- standardized(r[r$arm == a, ])
    s[order(s$rep), ]
  })
  names(byArm) <- names
  checksums <- tapply(r$data, r$rep, function(v) length(unique(v[!is.na(v)])))
  if (any(checksums > 1L)) {
    stop("arms saw different data in ", r$problem[1L])
  }
  buildsReport(r)
  fitsReport(do.call(rbind, byArm))
  for (a in names) {
    s <- byArm[[a]]
    ok <- s[s$status == "ok", ]
    if (arms[[a]]$long && any(ok$settled == 0)) {
      cat(sprintf(
        "  %s not settled: %d of %d at length %g; %s\n",
        a,
        sum(ok$settled == 0),
        nrow(ok),
        max(ok$length),
        "a difference is not credited to the model"
      ))
    }
  }
  k <- readings[[kind]]
  k <- k[k$metric %in% names(r), ]
  lines <- list()
  for (i in seq_len(nrow(k))) {
    metric <- k$metric[i]
    how <- k$how[i]
    for (a in names) {
      s <- byArm[[a]]
      s <- s[s$status == "ok" & !is.na(s[[metric]]), ]
      if (nrow(s) < 2L) {
        next
      }
      against <- byArm[[arms[[a]]$against]]
      pair <- NULL
      shared <- integer()
      level <- NA_real_
      if (!is.null(against) && a != arms[[a]]$against) {
        against <- against[against$status == "ok", ]
        shared <- intersect(s$rep, against$rep)
        reference <- against[[metric]][match(shared, against$rep)]
        level <- mean(reference)
        if (length(shared) > 1L) {
          x <- s[[metric]][match(shared, s$rep)]
          pair <- readPair(x, reference, how)
        }
      }
      line <- readingLine(
        readArm(s[[metric]], how),
        pair,
        length(shared),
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
    for (i in which(k$how != "plain")) {
      how <- k$how[i]
      metric <- k$metric[i]
      values <- numeric()
      lines <- list()
      for (name in paste0("real.", sets$name)) {
        s <- r[r$problem == name & r$status == "ok", ]
        x <- s[s$arm == a, ]
        y <- s[s$arm == "default", ]
        shared <- intersect(x$rep, y$rep)
        if (length(shared) == 0L) {
          lines[[length(lines) + 1L]] <- c(name, "no fits", "", "")
          next
        }
        x <- x[[metric]][match(shared, x$rep)]
        y <- y[[metric]][match(shared, y$rep)]
        d <- if (how == "error") log(x) - log(y) else x - y
        # three folds: the test part is half of the training part
        e <- splitsOver(d, 0.5)
        values[[name]] <- e[["estimate"]]
        lines[[length(lines) + 1L]] <- c(
          name,
          sprintf("%.4g, %.4g", mean(y), mean(x)),
          sprintf("%+.4f [%+.4f, %+.4f]", e[[1L]], e[[3L]], e[[4L]]),
          sprintf("%d splits", length(shared))
        )
      }
      cat("\n", labelOf(k[i, ]), ", ", a, " against default\n", sep = "")
      printLines(lines, c("set", "default, arm", "difference", ""))
      if (length(values) > 1L) {
        e <- setsOver(values)
        cat(sprintf(
          "  over %d sets %+.4f [%+.4f, %+.4f], Wilcoxon p %.2g %s\n",
          length(values),
          e[["estimate"]],
          e[["lo"]],
          e[["hi"]],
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
    cat(sprintf("\n%s (%s%s)\n", name, p$kind, if (p$yesno) ", yes/no" else ""))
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
