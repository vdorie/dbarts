# Reads the study's table and works out every comparison the report uses, with
# the evaluation suite's own functions for each estimate and interval.
#
#   Rscript compare.R        writes comparisons.csv and values.csv
#
# numbers.R and figures.R read those two files and the timings.

here <- local({
  file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  dirname(normalizePath(file[1L]))
})
suite <- file.path(here, "../../../benchmarks/R/evaluation")
harnessDir <- function() suite
source(file.path(suite, "../binary-study-common.R"))
source(file.path(suite, "../surfaces/surfaces-common.R"))
for (file in c(
  "scoring.R",
  "arms.R",
  "problems.R",
  "protocols.R",
  "report.R",
  "analyses.R"
)) {
  source(file.path(suite, file))
}

results <- read.csv(file.path(here, "results/full.csv.gz"))
stopifnot(nrow(results) == 13962L)
raw <- results
results <- standardized(raw)
sets <- tabarena()
outcomeOf <- setNames(sets$outcome, paste0("real.", sets$name))

pairs <- rbind(
  c("trees10", "default"),
  c("trees20", "default"),
  c("trees50", "default"),
  c("trees100", "default"),
  c("trees200", "default"),
  c("trees500", "default"),
  c("chains10", "default"),
  c("chains25", "default"),
  c("chains10", "trees200"),
  c("chains25", "trees200"),
  c("trees200.long", "default.long")
)
metrics <- function(name) {
  if (startsWith(name, "real.")) {
    return(readings[[outcomeOf[[name]]]])
  }
  readings[[problems[[name]]$kind]]
}

rows <- list()
add <- function(...) {
  rows[[length(rows) + 1L]] <<- data.frame(...)
}
for (name in unique(results$problem)) {
  r <- results[results$problem == name, ]
  real <- startsWith(name, "real.")
  k <- metrics(name)
  k <- k[k$metric %in% names(r), ]
  for (i in seq_len(nrow(pairs))) {
    arm <- pairs[i, 1L]
    against <- pairs[i, 2L]
    for (len in sort(unique(r$length[r$arm == arm]))) {
      x <- r[r$arm == arm & r$length == len, ]
      y <- r[r$arm == against & r$length == len, ]
      if (nrow(x) == 0L || nrow(y) == 0L) {
        next
      }
      for (j in seq_len(nrow(k))) {
        m <- matched(x, y, k$metric[j])
        if (length(m$x) < 2L) {
          next
        }
        e <- if (real) readSplits(m, k$how[j]) else readPair(m, k$how[j])
        add(
          problem = name,
          outcome = if (real) outcomeOf[[name]] else "",
          reading = k$metric[j],
          how = k$how[j],
          arm = arm,
          against = against,
          length = len,
          pairs = length(m$x),
          rows = median(r$n, na.rm = TRUE),
          estimate = e[["estimate"]],
          lo = e[["lo"]],
          hi = e[["hi"]],
          usable = !tooManyFailed(x) && !tooManyFailed(y)
        )
      }
    }
  }
}
d <- do.call(rbind, rows)

# Over the real sets: each usable set once.
over <- list()
for (kind in c("continuous", "yesno")) {
  s <- d[d$outcome == kind, ]
  groups <- unique(s[c("reading", "how", "arm", "against")])
  for (i in seq_len(nrow(groups))) {
    g <- groups[i, ]
    at <- s$reading == g$reading & s$arm == g$arm & s$against == g$against
    for (all in c(FALSE, TRUE)) {
      one <- s[at & (all | s$usable), ]
      e <- setsOver(one$estimate)
      over[[length(over) + 1L]] <- data.frame(
        problem = paste0("over.", kind, if (all) ".all"),
        outcome = "",
        g,
        length = 1L,
        pairs = nrow(one),
        rows = NA_real_,
        estimate = e[["estimate"]],
        lo = e[["lo"]],
        hi = e[["hi"]],
        usable = TRUE
      )
    }
  }
}
d <- rbind(d, do.call(rbind, over))
write.csv(d, file.path(here, "comparisons.csv"), row.names = FALSE)

# Each setting's own values.
rows <- list()
for (name in unique(results$problem)) {
  r <- results[results$problem == name, ]
  k <- metrics(name)
  k <- k[k$metric %in% names(r), ]
  for (arm in unique(r$arm)) {
    for (len in sort(unique(r$length[r$arm == arm]))) {
      s <- r[r$arm == arm & r$length == len & r$status == "ok", ]
      for (j in seq_len(nrow(k))) {
        x <- s[[k$metric[j]]]
        x <- x[!is.na(x)]
        if (length(x) < 2L) {
          next
        }
        e <- readArm(x, k$how[j], settingsOf(name, s$rep))
        add(
          problem = name,
          reading = k$metric[j],
          how = k$how[j],
          arm = arm,
          length = len,
          fits = length(x),
          value = e[["estimate"]],
          error = e[["error"]],
          lo = e[["lo"]],
          hi = e[["hi"]]
        )
      }
      add(
        problem = name,
        reading = "chains",
        how = "median",
        arm = arm,
        length = len,
        fits = nrow(s),
        value = median(s$rhat),
        error = NA_real_,
        lo = median(s$essBulk),
        hi = sum(s$settled == 1)
      )
    }
  }
}
write.csv(do.call(rbind, rows), file.path(here, "values.csv"), row.names = FALSE)
cat(nrow(d), "comparisons,", length(rows), "values\n")

# The key measures with their adjusted p values, by the suite's own function.
protocol <- protocolOf("n-trees")
# it standardizes by itself, so it is given the table as read
main <- mainReadings(raw, protocol)
keys <- lapply(names(protocol$key), function(kind) {
  cbind(outcomes = kind, keyReadings(main, protocol$key[[kind]]))
})
write.csv(do.call(rbind, keys), file.path(here, "keys.csv"), row.names = FALSE)

# The difference at the most rows less that at the fewest, and the slope over
# the real sets, as sizeReport() has them.
ratiosOf <- function(name) {
  r <- results[results$problem == name, ]
  m <- matched(armOf(r, "trees200"), armOf(r, "default"), sizeMetric(name))
  setNames(log(m$x) - log(m$reference), m$rep)
}
sizes <- lapply(names(protocol$rows), function(plot) {
  ends <- protocol$rows[[plot]]
  x <- ratiosOf(ends[length(ends)])
  y <- ratiosOf(ends[1L])
  if (plot == "contest") {
    shared <- intersect(names(x), names(y))
    e <- pairedOver(
      x[shared],
      y[shared],
      settingsOf(ends[length(ends)], as.integer(shared))
    )
  } else {
    w <- t.test(x, y)
    e <- estimate(mean(x) - mean(y), w$stderr, w$parameter)
  }
  data.frame(
    family = plot,
    estimate = e[["estimate"]],
    lo = e[["lo"]],
    hi = e[["hi"]]
  )
})
slopes <- lapply(c("continuous", "yesno"), function(kind) {
  s <- main[main$outcome == kind & main$lead, ]
  fit <- summary(lm(estimate ~ log2(rows), s))$coefficients[2L, ]
  e <- estimate(fit[[1L]], fit[[2L]], nrow(s) - 2L)
  data.frame(
    family = paste0("real.", kind),
    estimate = e[["estimate"]],
    lo = e[["lo"]],
    hi = e[["hi"]]
  )
})
write.csv(
  do.call(rbind, c(sizes, slopes)),
  file.path(here, "sizes.csv"),
  row.names = FALSE
)
write.csv(
  settingDifferences(results, protocol),
  file.path(here, "settings.csv"),
  row.names = FALSE
)
