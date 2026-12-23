# What a protocol's question is read on beyond the report of each problem: the
# spread alone and the extension it calls for, before anything is compared; and
# then, for the main comparison, the readings that count, the differences by
# size, and the plots. All of it is fixed in protocols.R before the first run.

## ---------------------------------------- the spread, and the extension by it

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
      m <- matched(armOf(r, pair[1L]), armOf(r, pair[2L]), k$metric[i])
      if (length(m$x) < 2L) {
        next
      }
      e <- readPair(m, k$how[i])
      half <- unname(e["hi"] - e["lo"]) / 2
      stated <- precision[[if (k$how[i] %in% c("root", "error")) 1L else 2L]]
      lines[[length(lines) + 1L]] <- c(
        name,
        k$metric[i],
        format(length(m$x)),
        if (is.na(stated)) "none" else format(stated),
        if (isTRUE(is.finite(half))) sprintf("%.4f", half) else "not known"
      )
    }
  }
  printLines(lines, c("problem", "reading", "data sets", "stated", "reached"))
}

armOf <- function(r, a) r[r$arm == a, ]

# The error whose sd decides an extension, and which the sizes are compared on:
# of the function, or probability, where a problem has one, else of the
# individual effects.
sizeMetric <- function(name) {
  if (problems[[name]]$kind == "known" || problems[[name]]$yesno) {
    "rmse"
  } else {
    "ite.rmse"
  }
}

# The extension the rule gives, from the sd s of the paired log ratios and never
# their mean: where 1.96 s / sqrt(sets) is above the stated half-width, a
# problem gets the data sets that would reach it, at most twice the usual count;
# in the order of `may`, until the next would pass `hours`.
extensionOf <- function(results, pair, may, stated, hours) {
  chosen <- character()
  for (name in may) {
    r <- results[results$problem == name, ]
    m <- matched(armOf(r, pair[1L]), armOf(r, pair[2L]), sizeMetric(name))
    n <- length(m$x)
    if (n < 2L) {
      next
    }
    var <- meansOver(log(m$x) - log(m$reference), m$settings)$var[1L]
    half <- 1.96 * sqrt(var)
    usual <- problems[[name]]$reps[["full"]]
    sets <- min(ceiling(n * (half / stated)^2), 2 * usual)
    if (!isTRUE(half > stated) || sets <= usual) {
      next
    }
    each <- vapply(pair, function(a) mean(armOf(r, a)$cpu, na.rm = TRUE), 0)
    hours <- hours - (sets - usual) * sum(each) / 3600
    if (hours < 0) {
      break
    }
    chosen <- c(chosen, paste0(name, ":", sets))
  }
  paste(chosen, collapse = ",")
}

## ------------------------------------------------------ the main comparison

# The p value of a paired t test: of the log errors, of the squared errors of
# an average effect, of the coverages. Where no pair disagrees nothing is
# tested, and it is 1.
testOf <- function(m, how) {
  d <- switch(
    how,
    root = m$x^2 - m$reference^2,
    error = log(m$x) - log(m$reference),
    m$x - m$reference
  )
  e <- meanOver(d, m$settings)
  if (is.na(e[["error"]])) {
    return(1)
  }
  2 *
    stats::pt(-abs(e[["estimate"]] / e[["error"]]), meansOver(d, m$settings)$df)
}

# Whether a difference is for the main arm or against it: a lower error, or a
# mean coverage nearer to nominal than the reference's. Two coverages on
# opposite sides of nominal are neither.
sideOf <- function(m, how, estimate) {
  if (how %in% c("root", "error")) {
    return(if (estimate < 0) "better" else "worse")
  }
  gaps <- meansOver(cbind(m$x, m$reference), m$settings)$mean - nominal
  if (prod(gaps) < 0) {
    "neither"
  } else if (abs(gaps[1L]) < abs(gaps[2L])) {
    "better"
  } else {
    "worse"
  }
}

# One row a problem, or real set, and reading of the main comparison, none where
# under two pairs of fits are left. Of a real set the interval is the one over
# its splits.
mainReadings <- function(results, protocol) {
  pair <- mainPair(protocol)
  sets <- tabarena()
  sets <- stats::setNames(sets$outcome, paste0("real.", sets$name))
  rows <- lapply(intersect(names(problems), results$problem), function(name) {
    r <- standardized(results[results$problem == name, ])
    real <- problems[[name]]$real
    x <- armOf(r, pair[2L])
    y <- armOf(r, pair[1L])
    k <- readings[[if (real) sets[[name]] else problems[[name]]$kind]]
    k <- k[k$how != "plain" & k$metric %in% names(r), ]
    lines <- lapply(seq_len(nrow(k)), function(i) {
      how <- k$how[i]
      m <- matched(x, y, k$metric[i])
      if (length(m$x) < 2L) {
        return(NULL)
      }
      e <- if (real) readSplits(m, how) else readPair(m, how)
      data.frame(
        problem = name,
        outcome = if (real) sets[[name]] else "",
        reading = k$metric[i],
        how = how,
        lead = k$lead[i],
        rows = stats::median(r$n, na.rm = TRUE),
        estimate = e[["estimate"]],
        lo = e[["lo"]],
        hi = e[["hi"]],
        p = testOf(m, how),
        side = sideOf(m, how, e[["estimate"]]),
        used = !tooManyFailed(x) && !tooManyFailed(y)
      )
    })
    do.call(rbind, lines)
  })
  none <- data.frame(problem = "", outcome = "", reading = "", how = "")
  none[c("lead", "used")] <- FALSE
  none[c("rows", "estimate", "lo", "hi", "p")] <- NA_real_
  none$side <- ""
  do.call(rbind, c(list(none[0L, ]), rows))
}

excludesZero <- function(d) !is.na(d$lo) & !is.na(d$hi) & (d$lo > 0 | d$hi < 0)

# The readings a protocol's recommendation rests on. Primary: the error on the
# real sets, by kind of outcome, over the sets that can be used. Key: the ones it
# names, their p values adjusted by Holm's method within each kind of outcome,
# and beside them each loss that the interval shows before the adjustment. The
# value is the intervals of both, for countReport().
countedReport <- function(d, protocol) {
  cat("\nPrimary: the error on the real sets\n")
  over <- list()
  for (kind in c("continuous", "yesno")) {
    all <- d[d$outcome == kind & d$lead, ]
    over[[kind]] <- overReport(all[all$used, ], kind)
    if (!all(all$used)) {
      overReport(all, paste0(kind, ", with those that failed too often"))
    }
  }
  keys <- list()
  for (kind in names(protocol$key)) {
    key <- keyReadings(d, protocol$key[[kind]])
    keys[[kind]] <- key
    cat(
      "\nKey, ",
      kind,
      ": p by Holm's method over ",
      nrow(key),
      "\n",
      sep = ""
    )
    lines <- lapply(seq_len(nrow(key)), function(i) {
      c(
        key$problem[i],
        key$reading[i],
        interval(key[i, ]),
        sprintf("%.3f", key$p[i]),
        sprintf("%.3f", key$adjusted[i]),
        key$verdict[i]
      )
    })
    printLines(
      lines,
      c("problem", "reading", "difference", "p", "adjusted", "")
    )
    lost <- key[key$used & excludesZero(key) & key$side == "worse", ]
    lost <- paste(lost$problem, lost$reading)
    cat("Worse by the interval alone:", lostOrNone(lost), "\n")
  }
  list(primary = do.call(rbind, over), key = do.call(rbind, keys))
}

# How many comparisons the whole report made, every arm's with its reference's,
# and how many of their intervals exclude zero; beside it the ones that count.
# A reading with no interval is one that does not exclude zero.
countReport <- function(counted) {
  all <- do.call(rbind, compared$ends)
  key <- counted$key
  cat(sprintf(
    paste(
      "\nIntervals that exclude zero: %d of the %d comparisons printed above;",
      "%d of the %d primary, %d of the %d key\n"
    ),
    sum(excludesZero(all)),
    NROW(all),
    sum(excludesZero(counted$primary)),
    nrow(counted$primary),
    sum(excludesZero(key) & key$used),
    NROW(key)
  ))
}

lostOrNone <- function(lost) {
  if (length(lost) == 0L) "none" else paste(lost, collapse = ", ")
}

overReport <- function(d, about) {
  if (nrow(d) < 2L) {
    cat("  ", about, ", ", nrow(d), " usable: not resolved\n", sep = "")
    return(data.frame(lo = NA_real_, hi = NA_real_))
  }
  e <- setsOver(d$estimate)
  ends <- data.frame(lo = e[["lo"]], hi = e[["hi"]])
  verdict <- "not resolved"
  if (excludesZero(ends)) {
    verdict <- if (e[["estimate"]] < 0) "better" else "worse"
  }
  cat(sprintf("  %s, %d sets: %s %s\n", about, nrow(d), interval(e), verdict))
  ends
}

# A reading that cannot be used, or that no pair of fits is left for, keeps its
# place in the adjustment, with a p value of 1.
keyReadings <- function(d, key) {
  problem <- rep(names(key), lengths(key))
  reading <- unlist(key, use.names = FALSE)
  key <- d[match(paste(problem, reading), paste(d$problem, d$reading)), ]
  key[c("problem", "reading")] <- list(problem, reading)
  left <- !is.na(key$used)
  key$used <- key$used %in% TRUE
  key$p[!key$used] <- 1
  key$adjusted <- stats::p.adjust(key$p, "holm")
  key$verdict <- ifelse(key$adjusted < 0.05, key$side, "not resolved")
  key$verdict[!key$used] <- "not usable: failures"
  key$verdict[!left] <- "not usable: no pairs of fits"
  key
}

# The mean log ratio of errors at the most rows less that at the fewest, for
# each list of sizes: paired where the two problems share their data sets, which
# those with a list of settings do, else by Welch's interval. Over the real sets,
# the slope of a set's on log2 of its training rows.
sizeReport <- function(results, d, protocol) {
  pair <- mainPair(protocol)
  ratios <- function(name) {
    r <- results[results$problem == name, ]
    m <- matched(armOf(r, pair[2L]), armOf(r, pair[1L]), sizeMetric(name))
    stats::setNames(log(m$x) - log(m$reference), m$rep)
  }
  cat(
    "\nBy size: the log ratio of errors at the most rows less at the fewest\n"
  )
  for (plot in names(protocol$rows)) {
    ends <- protocol$rows[[plot]]
    ends <- ends[c(length(ends), 1L)]
    x <- ratios(ends[1L])
    y <- ratios(ends[2L])
    paired <- problems[[ends[1L]]]$settings > 1L
    if (paired) {
      shared <- intersect(names(x), names(y))
      x <- x[shared]
      y <- y[shared]
    }
    said <- if (min(length(x), length(y)) < 2L) {
      "not resolved: under two pairs of fits"
    } else if (paired) {
      comparison(pairedOver(x, y, settingsOf(ends[1L], as.integer(shared))))
    } else {
      w <- stats::t.test(x, y)
      comparison(estimate(mean(x) - mean(y), w$stderr, w$parameter))
    }
    cat(sprintf(
      "  %s, %s less %s: %s\n",
      plot,
      ends[1L],
      ends[2L],
      said
    ))
  }
  for (kind in c("continuous", "yesno")) {
    s <- d[d$outcome == kind & d$lead, ]
    if (nrow(s) > 2L && length(unique(s$rows)) > 1L) {
      fit <- summary(stats::lm(estimate ~ log2(rows), s))$coefficients[2L, ]
      e <- estimate(fit[[1L]], fit[[2L]], nrow(s) - 2L)
      cat(sprintf("  real, %s, each doubling: %s\n", kind, comparison(e)))
    }
  }
}

## -------------------------------------------------------------- the plots

# The same comparison in each setting of the problems that have a list of them:
# the means of the log ratio and of the difference in coverage.
settingDifferences <- function(results, protocol) {
  pair <- mainPair(protocol)
  listed <- vapply(problems, function(p) p$settings > 1L, NA)
  listed <- intersect(names(problems)[listed], results$problem)
  parts <- lapply(listed, function(name) {
    r <- results[results$problem == name, ]
    k <- readings[[problems[[name]]$kind]]
    k <- k[k$lead & k$how != "root" & k$metric %in% names(r), ]
    lapply(seq_len(nrow(k)), function(i) {
      m <- matched(armOf(r, pair[2L]), armOf(r, pair[1L]), k$metric[i])
      # a reading another problem's rows have and this one's do not
      if (length(m$x) == 0L) {
        return(NULL)
      }
      d <- m$x - m$reference
      if (k$how[i] == "error") {
        d <- log(m$x) - log(m$reference)
      }
      means <- tapply(d, m$settings, mean)
      data.frame(
        panel = paste0(name, ": ", k$metric[i]),
        how = k$how[i],
        setting = as.integer(names(means)),
        estimate = as.vector(means)
      )
    })
  })
  do.call(rbind, as.list(unlist(parts, recursive = FALSE)))
}

unitOf <- function(how) {
  if (how %in% c("root", "error")) {
    "log ratio of errors"
  } else {
    "difference in coverage"
  }
}

# The leading readings of the plots of a protocol: its lists of sizes, and the
# real sets of each kind of outcome.
panelsOf <- function(d, protocol) {
  d <- d[d$lead, ]
  plots <- lapply(names(protocol$rows), function(plot) {
    s <- d[d$problem %in% protocol$rows[[plot]], ]
    s$panel <- paste0(plot, ": ", s$reading, recycle0 = TRUE)
    s
  })
  real <- d[nzchar(d$outcome), ]
  panel <- paste0("real, ", real$outcome, ": ", real$reading, recycle0 = TRUE)
  real$panel <- panel
  do.call(rbind, c(plots, list(real)))
}

# One panel a plot and reading against the training rows, then one a problem and
# reading over its settings, from the lowest to the highest.
plotDifferences <- function(rows, settings, path) {
  ensureDir(dirname(path))
  byRows <- split(rows, factor(rows$panel, unique(rows$panel)))
  bySetting <- if (!is.null(settings)) split(settings, settings$panel)
  if (length(byRows) + length(bySetting) == 0L) {
    return(cat("\nNo pairs of fits to plot\n"))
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
