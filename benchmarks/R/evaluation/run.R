#!/usr/bin/env Rscript

# The evaluation suite's runner. README.md has the sizes and what each may
# decide; docs/plans/README.md, Studies, the metrics and rules.
#
#   Rscript run.R fetch [real=yes]
#   Rscript run.R list
#   Rscript run.R run size=<quick|full|published> question=<slug>
#       [arms=default,again] [problems=...] [reps=1:25] [block=1]
#       [processes=2] [ratio=<half-width>] [coverage=<half-width>]
#       [extend=<problem>:<sets>,... hours=<core-hours>]
#       [real=yes] [force=<reason>] [dry=yes]
#   Rscript run.R spread question=<slug> [hours=<core-hours>] [block=1]
#   Rscript run.R report size=<size> [question=<slug>] [arms=...]
#       [problems=...] [block=1]
#
# The lists of count problems and of noise problems have sizes of their own,
# counts-accuracy-1/ and noise-accuracy-1/ with quick, full or timing, and the
# second with pilot, for `run` and `report`. Each question on one is a new block,
# numbered from the log.
#
# At the full size a question runs its protocol (protocols.R) and nothing else.
# `dry` prints what a run would do and leaves no trace. As many fits run at once
# as `processes` says, and all of them must fit in memory: a fit that does not
# can take its neighbors, or the run, with it.
#
# One fit is one problem, repetition and arm. It is a file under
# DBARTS_EVALUATION_DIR (fits/<size>/<problem>/<arm>/<repetition>.rds: its row
# and each scored row's mean and interval ends), written once and skipped when
# there; `run` ends by merging the rows into results/<size>.csv.gz here. A fit
# that fails, by an error, a process that ended, for want of memory too, a score
# that is not finite, or a count given a probability of 0, is a row whose status
# says so. It is not run again.

harnessDir <- local({
  file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  dir <- dirname(normalizePath(file[1L]))
  function() dir
})

source(file.path(harnessDir(), "../binary-study-common.R"))
source(file.path(harnessDir(), "../surfaces/surfaces-common.R"))
for (file in c(
  "scoring.R",
  "counts-scoring.R",
  "noise-scoring.R",
  "arms.R",
  "problems.R",
  "counts-real.R",
  "counts-problems.R",
  "noise-real.R",
  "noise-problems.R",
  "protocols.R",
  "report.R",
  "counts-report.R",
  "counts-report-real.R",
  "noise-report.R",
  "analyses.R"
)) {
  source(file.path(harnessDir(), file))
}

## ------------------------------------------------------------- one fit

# What the arm's fit is scored on, and the draws whose mixing is read: sigma,
# the mean at the first 25 new rows, and every effect scored, of the individual
# ones 25. `read` is the new rows whose chains are read in a fit of the noise list.
scoreFit <- function(d, fit, seed, read = seq_len(NROW(d$xNew))) {
  if (d$kind %in% c("counts", "noise")) {
    # beside a short fit the scoring is no small part of what a study costs
    time <- system.time(
      s <- if (d$kind == "counts") {
        scoreCounts(d, fit, seed)
      } else {
        scoreNoise(d, fit, read)
      }
    )
    s$metrics[["scoring"]] <- sum(time[c("user.self", "sys.self")])
    return(s)
  }
  metrics <- c(sdY = sd(d$y))
  rows <- list()
  first <- function(draws) {
    draws[,, seq_len(min(25L, dim(draws)[3L])), drop = FALSE]
  }
  average <- function(draws) asDraws(rowMeans(draws, dims = 2L))
  read <- list(fit$sigma)
  if (!is.null(fit$f)) {
    read <- c(read, list(first(fit$f)))
    if (d$kind == "real" && !d$yesno) {
      scored <- scoreReal(fit$f, fit$sigma, d$yNew, sd(d$y), seed)
      rows$new <- scored$rows
      metrics <- c(metrics, scored$metrics)
    } else {
      rows$new <- summarizeColumns(pooled(fit$f))
      truth <- if (d$yesno) d$pNew else d$fNew
      metrics <- c(
        metrics,
        if (d$kind == "real") scoreYesNo(rows$new$mean, d$yNew),
        if (!is.null(truth)) scoreRows(rows$new, truth)
      )
    }
  }
  if (!is.null(fit$icate)) {
    tau <- d$tau[d$scored]
    scored <- scoreEffects(fit$icate, tau)
    rows$effects <- scored$rows
    metrics <- c(metrics, scored$metrics)
    read <- c(read, list(average(fit$icate), first(fit$icate)))
    if (!is.null(d$outcomes)) {
      against <- d$outcomes[d$scored]
      metrics[["ite.rmseOutcomes"]] <- sqrt(mean(
        (rows$effects$mean - against)^2
      ))
    }
    if (!is.null(fit$population)) {
      p <- fit$population
      metrics <- c(
        metrics,
        pate.error = p[[1L]] - d$population,
        pate.cover = covers(d$population, p[[2L]], p[[3L]]),
        pate.length = p[[3L]] - p[[2L]]
      )
    }
    if (!is.null(d$g)) {
      g <- droplevels(d$g[d$scored])
      metrics <- c(
        metrics,
        scoreGroups(fit$icate, tau, g, fit$sdGroup, d$sdGroup, sd(d$y))
      )
      byGroup <- lapply(levels(g), function(l) {
        average(fit$icate[,, g == l, drop = FALSE])
      })
      read <- c(read, byGroup)
    }
  }
  mixing <- vapply(Filter(Negate(is.null), read), mixingOf, numeric(4L))
  list(
    metrics = c(
      metrics,
      rhat = max(mixing[1L, ]),
      essBulk = min(mixing[2L, ]),
      essTail = min(mixing[3L, ]),
      settled = min(mixing[4L, ])
    ),
    rows = rows
  )
}

fitPath <- function(size, problem, arm, rep, length = 1) {
  file <- paste0(rep, ifelse(length == 1, "", paste0("x", length)), ".rds")
  file.path(suiteDir(), "fits", size, problem, arm, file)
}

# The shared object and R code an arm ran, so that two builds never pass for
# one arm.
buildOf <- function(package) {
  dir <- find.package(package)
  files <- c(
    list.files(file.path(dir, "libs"), "[.](so|dll)$", full.names = TRUE),
    file.path(dir, "R", paste0(package, ".rdb"))
  )
  paste(substr(tools::md5sum(files), 1L, 8L), collapse = "-")
}

versionOf <- function(package) as.character(utils::packageVersion(package))

# `of` the package a fit of effects or groups goes through.
callerOf <- function(kind, package, of) {
  through <- c(effects = "bartCause", groups = "stan4bart")
  if (package != "dbarts" || !kind %in% names(through)) {
    return(NA_character_)
  }
  of(through[[kind]])
}

# What is read of the chains may have no value; a score must.
notFinite <- function(metrics) {
  mixing <- c("rhat", "essBulk", "essTail", "settled")
  scores <- metrics[setdiff(names(metrics), mixing)]
  scores <- scores[!isChainMetric(names(scores))]
  names(scores)[!is.finite(scores)]
}

runFit <- function(size, name, armName, rep, length = 1) {
  a <- arms[[armName]]
  d <- problemData(name, size, rep)
  seed <- seedOf(name, size, rep, "fit", a$stream)
  warned <- 0L
  scored <- list(metrics = NULL, rows = NULL)
  status <- "ok"
  gc(FALSE)
  time <- system.time(
    fit <- withCallingHandlers(
      tryCatch(get(a$fit)(d, a$args, seed, length), error = identity),
      warning = function(w) {
        warned <<- warned + 1L
        tryInvokeRestart("muffleWarning")
      }
    )
  )
  if (!inherits(fit, "error")) {
    noise <- seedOf(name, size, rep, "noise", a$stream)
    # by the data set alone, and never the arm or its stream
    read <- chainRows(NROW(d$xNew), seedOf(name, size, rep, "read"))
    fit <- tryCatch(scoreFit(d, fit, noise, read), error = identity)
  }
  if (inherits(fit, "error")) {
    status <- gsub("[[:space:]]+", " ", conditionMessage(fit))
  } else {
    scored <- fit
    bad <- notFinite(scored$metrics)
    if (length(bad) > 0L) {
      status <- paste("score not finite:", toString(bad))
    } else if (isTRUE(scored$metrics["zeros"] > 0)) {
      status <- paste("counts given probability 0:", scored$metrics[["zeros"]])
    }
  }
  row <- data.frame(
    problem = name,
    rep = rep,
    arm = armName,
    status = status,
    length = length,
    n = nrow(d$x),
    data = dataChecksum(d),
    package = a$package,
    version = versionOf(a$package),
    build = buildOf(a$package),
    caller = callerOf(d$kind, a$package, buildOf),
    callerVersion = callerOf(d$kind, a$package, versionOf),
    R = as.character(getRversion()),
    commit = Sys.getenv("DBARTS_EVALUATION_COMMIT"),
    platform = R.version$platform,
    warnings = warned,
    seconds = time[["elapsed"]],
    cpu = sum(time[c("user.self", "sys.self")])
  )
  for (metric in names(scored$metrics)) {
    row[[metric]] <- signif(scored$metrics[[metric]], 10L)
  }
  saveAtomic(
    list(row = row, rows = scored$rows),
    fitPath(size, name, armName, rep, length)
  )
  invisible(row)
}

## --------------------------------------------------------------- tables

resultsPath <- function(size) {
  file.path(harnessDir(), "results", paste0(size, ".csv.gz"))
}

# Where a file of results that is too large for the repository has its cut, which
# lacks columns and is read by the scripts that it was cut for alone.
cutPath <- function(size) sub("[.]gz$", ".bz2", resultsPath(size))

readResults <- function(size) {
  path <- resultsPath(size)
  if (file.exists(path)) {
    utils::read.csv(path, na.strings = c("NA", ""))
  }
}

bindRows <- function(rows) {
  columns <- unique(unlist(lapply(rows, names)))
  do.call(
    rbind,
    lapply(rows, function(r) {
      r[setdiff(columns, names(r))] <- NA
      r[columns]
    })
  )
}

keyOf <- function(r) paste(r$problem, r$arm, r$rep, r$length)

pathsOf <- function(size, jobs) {
  fitPath(size, jobs$problem, jobs$arm, jobs$rep, jobs$length)
}

collectRows <- function(size, jobs) {
  paths <- pathsOf(size, jobs)
  rows <- lapply(paths[file.exists(paths)], function(p) readRDS(p)$row)
  stored <- readResults(size)
  if (length(rows) == 0L) {
    return(invisible(stored))
  }
  new <- bindRows(rows)
  if (!is.null(stored)) {
    new <- bindRows(list(stored[!keyOf(stored) %in% keyOf(new), ], new))
  }
  by <- order(new$problem, new$rep, new$arm, new$length, method = "radix")
  new <- new[by, ]
  ensureDir(dirname(resultsPath(size)))
  con <- gzfile(resultsPath(size), "w")
  on.exit(close(con))
  utils::write.csv(new, con, row.names = FALSE, na = "")
  invisible(new)
}

## ------------------------------------------------------------ the runs

# The problems each arm runs on, one row a pair: the protocol's at the full
# size, else all that the arm is for. A pair that is named and not among them is
# refused: 10 chains against bartc()'s 200 trees would be no equal time.
pairsOf <- function(size, armNames, named = character(), protocol = NULL) {
  all <- allProblems(size)
  pairs <- lapply(armNames, function(armName) {
    a <- arms[[armName]]
    takes <- vapply(all, function(p) p$kind %in% a$kinds, NA)
    takes <- names(all)[takes & (!a$long | names(all) %in% longProblems)]
    planned <- takes
    if (!is.null(protocol)) {
      planned <- protocol$arms[[armName]]
      if ("real" %in% planned) {
        listed <- vapply(all, function(p) p$real && p$reps[["full"]] > 0L, NA)
        planned <- c(setdiff(planned, "real"), names(all)[listed])
      }
    }
    wrong <- c(setdiff(named, planned), setdiff(planned, takes))
    if (length(wrong) > 0L || length(planned) == 0L) {
      stop(
        if (is.null(protocol)) "the suite" else "the protocol",
        " does not run ",
        armName,
        if (length(wrong) > 0L) paste(" on", toString(wrong))
      )
    }
    chosen <- if (length(named) > 0L) named else planned
    data.frame(problem = chosen, arm = armName)
  })
  do.call(rbind, pairs)
}

usualSets <- function(size) {
  vapply(allProblems(size), function(p) p$reps[[size]], 0L)
}

# The jobs of a run. `sets` is how many data sets the question's main pair of
# arms, `extended`, has of each problem; other arms have the usual count, and
# long ones each length of the first 10. Repetitions of block b follow the usual
# count of those of block b - 1, so a new block is new seeds, and new data
# everywhere but in the real sets.
jobsOf <- function(
  size,
  pairs,
  reps,
  block,
  real,
  sets = NULL,
  extended = character()
) {
  all <- allProblems(size)
  jobs <- lapply(seq_len(nrow(pairs)), function(i) {
    name <- pairs$problem[i]
    p <- all[[name]]
    a <- arms[[pairs$arm[i]]]
    usual <- if (size == "published") length(reps) else p$reps[[size]]
    count <- if (pairs$arm[i] %in% extended) sets[[name]] else usual
    if (p$real != real || count == 0L) {
      return(NULL)
    }
    those <- if (is.null(reps)) seq_len(count) else reps
    if (size != "published" && max(those) > count) {
      stop(name, " has ", count, " data sets; more are an extension: extend=")
    }
    if (a$long) {
      those <- those[those <= longRepetitions]
    }
    if (length(those) == 0L) {
      return(NULL)
    }
    lengths <- if (a$long) longLengths else 1
    data.frame(
      problem = name,
      arm = pairs$arm[i],
      rep = as.integer(
        rep(those, each = length(lengths)) +
          if (real) 0L else (block - 1L) * usual
      ),
      length = lengths,
      cost = p$cost * lengths
    )
  })
  jobs <- do.call(rbind, jobs)
  if (is.null(jobs)) {
    stop("no problem of size ", size, " fits these arms")
  }
  jobs[order(-jobs$cost, jobs$problem, jobs$rep), ]
}

# What `f` gives for each of n jobs, each in a process of its own. mclapply()
# runs a single job, or jobs one at a time, in this process, which a crash would
# then end.
eachForked <- function(n, processes, f) {
  if (min(n, processes) > 1L) {
    return(parallel::mclapply(
      seq_len(n),
      f,
      mc.cores = processes,
      mc.preschedule = FALSE
    ))
  }
  lapply(seq_len(n), function(i) {
    parallel::mccollect(parallel::mcparallel(f(i)))[[1L]]
  })
}

# Stops where a package that a job's fit goes through is not installed, which
# would be a failed fit of every job.
checkPackages <- function(size, jobs) {
  all <- allProblems(size)
  for (i in which(!duplicated(jobs[c("problem", "arm")]))) {
    a <- arms[[jobs$arm[i]]]
    through <- callerOf(all[[jobs$problem[i]]]$kind, a$package, identity)
    for (package in stats::na.omit(c(a$package, through))) {
      libraries <- c(a$library, .libPaths())
      if (length(find.package(package, libraries, quiet = TRUE)) == 0L) {
        stop(package, " is not installed, and arm ", jobs$arm[i], " needs it")
      }
    }
  }
}

# One process a fit, so that a crash costs one row, in one R session for each
# library, since a session loads one build of a package.
runJobs <- function(size, jobs, processes) {
  libraries <- vapply(
    jobs$arm,
    function(n) if (is.null(arms[[n]]$library)) "" else arms[[n]]$library,
    ""
  )
  if (length(unique(libraries)) > 1L || any(nzchar(libraries) & !here())) {
    for (library in unique(libraries)) {
      part <- tempfile(fileext = ".rds")
      saveRDS(jobs[libraries == library, ], part)
      path <- paste(c(library, .libPaths()), collapse = ":")
      system2(
        file.path(R.home("bin"), "Rscript"),
        c(file.path(harnessDir(), "run.R"), "work", size, part, processes),
        env = c(
          paste0("R_LIBS=", sub("^:", "", path)),
          paste0("DBARTS_EVALUATION_LIBRARY=", library, "/")
        )
      )
    }
    return(invisible())
  }
  # read once here, not in every fit's process
  if (any(startsWith(jobs$problem, "motor"))) {
    motorPolicies()
  }
  holdReal(unique(jobs$problem))
  done <- eachForked(nrow(jobs), processes, function(i) {
    j <- jobs[i, ]
    runFit(size, j$problem, j$arm, j$rep, j$length)
    TRUE
  })
  for (i in which(!vapply(done, isTRUE, NA))) {
    failed <- data.frame(
      problem = jobs$problem[i],
      rep = jobs$rep[i],
      arm = jobs$arm[i],
      status = paste("process ended:", paste(done[[i]], collapse = " ")),
      length = jobs$length[i]
    )
    saveAtomic(list(row = failed), pathsOf(size, failed))
  }
}

here <- function() nzchar(Sys.getenv("DBARTS_EVALUATION_LIBRARY"))

## -------------------------------------------------------------- the log

logPath <- function() file.path(harnessDir(), "log.csv")

# `extend` and `hours` are the last columns, so that a row written before there
# were any reads as "", no extension.
readLog <- function() utils::read.csv(logPath(), colClasses = "character")

# How many data sets a full question has of each problem: the usual count, or
# the larger one its extension gave.
setsOf <- function(log, question) {
  sets <- usualSets("full")
  text <- log$extend[log$question == question & log$size == "full"]
  for (e in unique(text[nzchar(text)])) {
    more <- extendedSets(e)
    sets[names(more)] <- more
  }
  sets
}

# The sets an extension gives, by problem.
extendedSets <- function(text) {
  parts <- strsplit(strsplit(text, ",")[[1L]], ":")
  sets <- as.integer(vapply(parts, `[`, "", 2L))
  names(sets) <- vapply(parts, `[`, "", 1L)
  sets
}

# Every fit of a question's protocol, and which of some the table lacks.
protocolJobs <- function(log, question, block, real = c(FALSE, TRUE)) {
  protocol <- protocolOf(question)
  own <- listOfProtocol(protocol)
  if (!is.null(own)) {
    size <- own$sizes[["full"]]
    pairs <- pairsOf(size, names(protocol$arms), protocol = protocol)
    return(jobsOf(size, pairs, NULL, block, FALSE))
  }
  pairs <- pairsOf("full", names(protocol$arms), protocol = protocol)
  sets <- setsOf(log, question)
  pair <- mainPair(protocol)
  jobs <- lapply(real, function(r) {
    jobsOf("full", pairs, NULL, block, r, sets, pair)
  })
  do.call(rbind, jobs)
}

missingFrom <- function(jobs, stored) !keyOf(jobs) %in% keyOf(stored)

# The extension the rule gives a question's main comparison, "" for none. Its
# spread is read once, when both arms have finished every simulated problem.
extensionFor <- function(log, question, block, stored, stated, hours) {
  protocol <- protocolOf(question)
  pair <- mainPair(protocol)
  jobs <- pairJobs(log, question, block, stored)
  may <- setdiff(protocol$arms[[protocol$main]], c("real", protocol$fixed))
  rows <- stored[!missingFrom(stored, jobs), ]
  extensionOf(rows, pair, may, stated, hours)
}

# The simulated fits of both arms, refused while one is missing.
pairJobs <- function(log, question, block, stored) {
  jobs <- protocolJobs(log, question, block, real = FALSE)
  jobs <- jobs[jobs$arm %in% mainPair(protocolOf(question)), ]
  missing <- sum(missingFrom(jobs, stored))
  if (missing > 0L) {
    stop(
      "the spread is read when both arms of the main comparison are done: ",
      missing,
      " of their ",
      nrow(jobs),
      " simulated fits are missing"
    )
  }
  jobs
}

# Whether a run may start. The real data are run by one command for all the
# protocol's arms, after its simulated fits, once: a second entry is refused
# unless it repeats the first exactly, which resumes it, or a reason is given,
# which the log keeps.
checkLog <- function(log, entry, stored) {
  same <- function(rows, fields) {
    Reduce(`&`, lapply(fields, function(f) rows[[f]] == entry[[f]]))
  }
  resumed <- log[same(log, setdiff(names(log), c("date", "commit", "force"))), ]
  if (nrow(resumed) > 0L) {
    return("resume")
  }
  if (entry$size == "full") {
    checkExtension(log, entry, stored)
  }
  if (entry$real == "yes" && is.null(listOf(entry$size))) {
    earlier <- log[log$real == "yes" & log$question == entry$question, ]
    if (nrow(earlier) > 0L && !nzchar(entry$force)) {
      stop(
        "question '",
        entry$question,
        "' read the real data on ",
        earlier$date[1L],
        "; a second reading needs force=<reason>"
      )
    }
    planned <- protocolOf(entry$question)$arms
    planned <- names(Filter(function(p) "real" %in% p, planned))
    named <- strsplit(entry$arms, " ")[[1L]]
    if (
      !setequal(named, planned) ||
        entry$problems != "all" ||
        entry$reps != "all"
    ) {
      stop(
        "the real data are run whole, by one command: arms=",
        paste(planned, collapse = ",")
      )
    }
    block <- as.integer(entry$block)
    jobs <- protocolJobs(log, entry$question, block, real = FALSE)
    missing <- sum(missingFrom(jobs, stored))
    if (missing > 0L) {
      stop(
        "the real data come after the simulated fits, of which ",
        missing,
        " are missing"
      )
    }
  }
  "new"
}

# A question is extended once, before it has read the real data, by the rule and
# by no force. The hours are set before the spread is read, and the extension is
# all of what the rule gives for them: a part of it, or other hours afterwards,
# would be a choice made on the spread. The log keeps both.
checkExtension <- function(log, entry, stored) {
  if (nzchar(entry$extend) != nzchar(entry$hours)) {
    stop("extend= and hours= go together: the hours are those given to spread")
  }
  if (!nzchar(entry$extend)) {
    return(invisible())
  }
  own <- log[log$question == entry$question & log$size == "full", ]
  if (entry$real == "yes" || any(own$real == "yes")) {
    stop("an extension comes before the real data")
  }
  own <- own[nzchar(own$extend), ]
  if (nrow(own) > 0L) {
    if (all(own$extend == entry$extend & own$hours == entry$hours)) {
      return(invisible())
    }
    stop("question '", entry$question, "' was extended; it is allowed once")
  }
  block <- as.integer(entry$block)
  stated <- as.numeric(entry$ratio)
  hours <- hoursOf(entry$hours)
  rule <- extensionFor(log, entry$question, block, stored, stated, hours)
  if (entry$extend != rule) {
    stop(
      "for hours=",
      entry$hours,
      " the rule gives ",
      if (nzchar(rule)) paste0("extend=", rule) else "no extension"
    )
  }
}

hoursOf <- function(text) {
  hours <- suppressWarnings(as.numeric(text))
  if (!isTRUE(is.finite(hours))) {
    stop("hours= is a number of core-hours, not '", text, "'")
  }
  hours
}

# A question's precision is the one of its first run, or the one last forced. A
# run that names none takes it over, so that an arm added later keeps it; one
# that names another is refused, unless a reason is given, which the log keeps.
withPrecision <- function(log, entry) {
  earlier <- log[log$question == entry$question & log$size == entry$size, ]
  if (nrow(earlier) == 0L) {
    return(entry)
  }
  for (field in c("ratio", "coverage")) {
    stated <- earlier[[field]][nrow(earlier)]
    if (!nzchar(entry[[field]])) {
      entry[[field]] <- stated
    } else if (entry[[field]] != stated && !nzchar(entry$force)) {
      stop(
        "question '",
        entry$question,
        "' was run with ",
        if (nzchar(stated)) paste0(field, "=", stated) else paste("no", field),
        "; another precision needs force=<reason>"
      )
    }
  }
  entry
}

git <- function(...) {
  out <- suppressWarnings(system2(
    "git",
    c("-C", shQuote(harnessDir()), ...),
    stdout = TRUE,
    stderr = FALSE
  ))
  if (length(out) == 0L) "" else out[1L]
}

# The commit a run is made at, a plus where the suite's files differ from it.
# Each fit's row names it.
commitOf <- function() {
  commit <- git("rev-parse", "--short=12", "HEAD")
  if (nzchar(git("status", "--porcelain", "--", "."))) {
    commit <- paste0(commit, "+")
  }
  Sys.setenv(DBARTS_EVALUATION_COMMIT = commit)
  commit
}

## ------------------------------------------------------------- actions

optionsOf <- function(args) {
  parts <- regmatches(args, regexpr("=", args), invert = TRUE)
  if (any(lengths(parts) != 2L)) {
    stop("arguments are name=value: ", toString(args[lengths(parts) != 2L]))
  }
  values <- vapply(parts, `[`, "", 2L)
  names(values) <- vapply(parts, `[`, "", 1L)
  known <- "size arms problems reps block processes question ratio coverage extend real force dry hours"
  unknown <- setdiff(names(values), strsplit(known, " ")[[1L]])
  if (length(unknown) > 0L) {
    stop("no option ", toString(unknown))
  }
  function(name, default = "") {
    if (name %in% names(values)) values[[name]] else default
  }
}

namesOf <- function(value, all, default = names(all)) {
  if (!nzchar(value)) {
    return(default)
  }
  chosen <- strsplit(value, ",")[[1L]]
  unknown <- setdiff(chosen, names(all))
  if (length(unknown) > 0L) {
    stop("unknown: ", toString(unknown))
  }
  chosen
}

# The name of the question that a run or a report is of.
questionOf <- function(option) {
  question <- option("question")
  if (!grepl("^[a-z0-9-]+$", question)) {
    stop("name the question: question=<lower-case-words>")
  }
  question
}

# `reps=4` or `reps=1:10`, NULL for all.
repsOf <- function(option) {
  if (nzchar(option("reps"))) {
    range <- as.integer(strsplit(option("reps"), ":")[[1L]])
    seq.int(range[1L], range[length(range)])
  }
}

# Runs those jobs that are not done, puts their rows in the table and gives the
# rows that failed. `contest` says whether any of the jobs' data are the 2016
# contest's.
finishJobs <- function(size, jobs, done, option, contest) {
  cat(nrow(jobs), "fits,", sum(done), "already there\n")
  if (any(!done)) {
    if (contest) {
      acicPackage()
    }
    runJobs(size, jobs[!done, ], as.integer(option("processes", "2")))
  }
  table <- collectRows(size, jobs)
  failed <- table$status != "ok" & keyOf(table) %in% keyOf(jobs)
  cat(sum(failed), "failed\n")
  list(table = table, failed = table[failed, ])
}

listSizes <- function() {
  unlist(lapply(accuracyLists, `[[`, "sizes"), use.names = FALSE)
}

runAction <- function(option) {
  size <- match.arg(
    option("size"),
    c("quick", "full", "published", listSizes())
  )
  if (!is.null(listOf(size))) {
    return(runCounts(option, size))
  }
  question <- questionOf(option)
  protocol <- if (size == "full") protocolOf(question)
  defaultArms <- if (size == "quick") c("default", "again") else "default"
  armNames <- namesOf(option("arms"), arms, defaultArms)
  names <- namesOf(option("problems"), allProblems(size), character())
  reps <- repsOf(option)
  block <- as.integer(option("block", "1"))
  real <- option("real", "no") == "yes"
  if (
    size != "full" &&
      (real || nzchar(option("extend")) || nzchar(option("hours")))
  ) {
    stop("the real data and an extension belong to the full size")
  }
  commit <- commitOf()
  entry <- data.frame(
    date = format(Sys.Date()),
    size = size,
    question = question,
    arms = paste(armNames, collapse = " "),
    problems = if (nzchar(option("problems"))) option("problems") else "all",
    reps = if (nzchar(option("reps"))) option("reps") else "all",
    block = as.character(block),
    ratio = option("ratio"),
    coverage = option("coverage"),
    extend = option("extend"),
    real = if (real) "yes" else "no",
    force = option("force"),
    commit = commit,
    hours = option("hours")
  )
  log <- readLog()
  entry <- withPrecision(log, entry)
  stored <- readResults(size)
  isNew <- checkLog(log, entry, stored) == "new"
  sets <- if (size == "full") setsOf(rbind(log, entry), entry$question)
  pairs <- pairsOf(size, armNames, names, protocol)
  extended <- if (size == "full") mainPair(protocol)
  jobs <- jobsOf(size, pairs, reps, block, real, sets, extended)
  done <- !missingFrom(jobs, stored) |
    file.exists(pathsOf(size, jobs))
  if (option("dry", "no") == "yes") {
    return(planReport(size, jobs, done))
  }
  checkPackages(size, jobs)
  if (isNew) {
    utils::write.csv(rbind(log, entry), logPath(), row.names = FALSE)
  }
  finishJobs(size, jobs, done, option, contest = !real)
  invisible()
}

# A run of the count list or of the noise list. A question's data sets are its own: its block is its
# number among those of the size in the log, and is not chosen. A full one runs
# its protocol, which must be committed: the simulated fits start first and then
# the real sets. A real outcome whose file has changed at its address is left out
# and named. Every data set that a fit failed on then gets the constant rate, or
# one normal, which stands in for it in the report. `problems` may say `real` or `simulated`
# for all of a part.
runCounts <- function(option, size) {
  own <- listOf(size)
  fixed <- c("block", "ratio", "coverage", "extend", "hours", "real")
  given <- fixed[nzchar(vapply(fixed, option, ""))]
  if (length(given) > 0L) {
    stop(own$called, " fixes ", toString(given), ": leave it out")
  }
  question <- questionOf(option)
  dry <- option("dry", "no") == "yes"
  protocol <- NULL
  usual <- if (size == own$sizes[["timing"]]) {
    "default"
  } else {
    c("default", "again")
  }
  if (size == own$sizes[["full"]]) {
    protocol <- protocolOf(question)
    if (!identical(protocol$list, own$name)) {
      stop("the protocol of '", question, "' is not one of ", own$called)
    }
    if (!dry) {
      checkCommitted(protocol)
    }
    usual <- names(protocol$arms)
  }
  armNames <- namesOf(option("arms"), arms, usual)
  names <- strsplit(option("problems"), ",")[[1L]]
  parts <- list(real = own$real(), simulated = own$simulated())
  names <- unlist(lapply(names, function(n) {
    if (n %in% names(parts)) parts[[n]] else n
  }))
  names <- namesOf(paste(names, collapse = ","), allProblems(size), character())
  reps <- repsOf(option)
  log <- readLog()
  block <- blockOf(log, size, question)
  jobs <- jobsOf(
    size,
    pairsOf(size, armNames, names, protocol),
    reps,
    block,
    FALSE
  )
  real <- jobs$problem %in% realNames(own$problems())
  jobs <- jobs[order(real), ]
  done <- !missingFrom(jobs, readResults(size)) |
    file.exists(pathsOf(size, jobs))
  if (dry) {
    return(planReport(size, jobs, done))
  }
  lost <- holdReal(unique(jobs$problem[!done]))
  if (length(lost) > 0L) {
    kept <- done | !jobs$problem %in% names(lost)
    jobs <- jobs[kept, ]
    done <- done[kept]
    cat("Left out, since a file is not the suite's copy:\n")
    cat(lostLines(lost), sep = "\n")
    if (nrow(jobs) == 0L) {
      stop("no fit is left to run")
    }
  }
  checkPackages(size, jobs)
  checkSplits(size, jobs[!done, ])
  entry <- log[NA_integer_, ][1L, ]
  entry[] <- ""
  entry[c("date", "size", "question")] <- c(format(Sys.Date()), size, question)
  entry[c("arms", "block")] <- c(paste(armNames, collapse = " "), block)
  entry[c("problems", "reps", "real")] <- c(
    option("problems", "all"),
    option("reps", "all"),
    if (any(real)) "yes" else "no"
  )
  entry$force <- option("force")
  entry$commit <- commitOf()
  if (checkLog(log, entry, NULL) == "new") {
    utils::write.csv(rbind(log, entry), logPath(), row.names = FALSE)
  }
  contest <- any(startsWith(jobs$problem[!done], "contest"))
  run <- finishJobs(size, jobs, done, option, contest)
  rates <- unique(run$failed[c("problem", "rep")])
  if (nrow(rates) > 0L && size %in% own$sizes[c("quick", "full")]) {
    rates <- data.frame(rates, arm = own$standIn, length = 1)
    rates <- rates[missingFrom(rates, run$table), ]
    if (nrow(rates) > 0L) {
      runJobs(size, rates, as.integer(option("processes", "2")))
      collectRows(size, rates)
    }
  }
  invisible(run$table)
}

# The number of a question among those of its size: the ones in the log by their
# first run, else the next.
blockOf <- function(log, size, question) {
  earlier <- unique(log$question[log$size == size])
  match(question, earlier, nomatch = length(earlier) + 1L)
}

# The protocol of a full question on a list is committed before its
# first fit: its entry, its arms and its page.
checkCommitted <- function(protocol) {
  root <- git("rev-parse", "--show-toplevel")
  if (!nzchar(root)) {
    stop("a full question runs from a git checkout, which holds its protocol")
  }
  files <- file.path(harnessDir(), c("protocols.R", "arms.R"))
  files <- c(files, file.path(root, protocol$page))
  for (file in files) {
    tracked <- nzchar(git("ls-files", "--", shQuote(file)))
    if (!tracked || nzchar(git("status", "--porcelain", "--", shQuote(file)))) {
      stop("commit the protocol before its first fit: ", file)
    }
  }
}

# What a run would do, one line a problem and arm.
planReport <- function(size, jobs, done) {
  key <- paste(jobs$problem, jobs$arm)
  lines <- lapply(unique(key), function(k) {
    j <- jobs[key == k, ]
    name <- j$problem[1L]
    seed <- function(rep) seedOf(name, size, rep, "data")
    seeds <- vapply(range(j$rep), seed, 0L)
    c(
      paste0(name, ownMark(allProblems(size)[[name]])),
      j$arm[1L],
      paste(range(j$rep), collapse = " to "),
      sum(!done[key == k]),
      paste(seeds, collapse = " ... ")
    )
  })
  printLines(lines, c("problem", "arm", "data sets", "to run", "data seeds"))
  cat(nrow(jobs), "fits,", sum(done), "already there; nothing was run\n")
}

# The rows of a question. At the full size they are its protocol's, those of
# its extension included; other questions' stay out.
rowsOf <- function(option, size, log, real = c(FALSE, TRUE)) {
  results <- readResults(size)
  block <- as.integer(option("block", "1"))
  if (size == "full") {
    jobs <- protocolJobs(log, option("question"), block, real)
    results <- results[!missingFrom(results, jobs), ]
  } else if (size == "quick") {
    usual <- usualSets(size)[results$problem]
    results <- results[(results$rep - 1L) %/% usual + 1L == block, ]
  }
  armNames <- namesOf(option("arms"), arms, unique(results$arm))
  names <- namesOf(option("problems"), allProblems(size))
  results[results$arm %in% armNames & results$problem %in% names, ]
}

questionLog <- function(option, size) {
  log <- readLog()
  log[log$size == size & log$question == option("question"), ]
}

# The precision a question was run with, which only `run` may state.
precisionOf <- function(option, log) {
  if (nzchar(option("ratio")) || nzchar(option("coverage"))) {
    stop("the precision is the one the question was run with")
  }
  lapply(c("ratio", "coverage"), function(field) {
    if (nrow(log) > 0L) as.numeric(log[[field]][nrow(log)]) else NA_real_
  })
}

# At the full size nothing is compared until every fit of the protocol, the
# real data's among them, is there.
reportAction <- function(option) {
  size <- match.arg(
    option("size"),
    c("quick", "full", "published", listSizes())
  )
  if (!is.null(listOf(size))) {
    return(reportCounts(option, size))
  }
  log <- questionLog(option, size)
  precision <- precisionOf(option, log)
  if (size == "full") {
    block <- as.integer(option("block", "1"))
    jobs <- protocolJobs(log, option("question"), block)
    missing <- sum(missingFrom(jobs, readResults(size)))
    if (missing > 0L) {
      stop(
        "nothing is compared before the protocol is done: ",
        missing,
        " of its ",
        nrow(jobs),
        " fits are missing"
      )
    }
  }
  results <- rowsOf(option, size, log)
  if (size == "published") {
    return(publishedReport(results))
  }
  for (reason in log$force[nzchar(log$force)]) {
    cat("Forced:", reason, "\n")
  }
  more <- log[nzchar(log$extend), ]
  for (i in which(!duplicated(more$extend))) {
    cat(
      "Extended once, to data sets: ",
      more$extend[i],
      ", for hours=",
      more$hours[i],
      "\n",
      sep = ""
    )
  }
  compared$ends <- list()
  suiteReport(results, size, precision[[1L]], precision[[2L]])
  if (size == "full") {
    path <- paste0(option("question"), "-differences.pdf")
    path <- file.path(dirname(resultsPath(size)), path)
    protocol <- protocolOf(option("question"))
    d <- mainReadings(results, protocol)
    cat("\nThe main comparison:", rev(mainPair(protocol)), "(arm, reference)\n")
    counted <- countedReport(d, protocol)
    sizeReport(results, d, protocol)
    countReport(counted)
    settings <- settingDifferences(results, protocol)
    plotDifferences(panelsOf(d, protocol), settings, path)
    cat("\nDifferences against training rows and by setting:", path, "\n")
  }
}

# The half-widths of the protocol's main comparison alone, and the extension
# they call for within so many core-hours. It names no arm and gives no
# estimate, so that whoever reads it does not learn which one leads.
spreadAction <- function(option) {
  protocol <- protocolOf(option("question"))
  log <- questionLog(option, "full")
  block <- as.integer(option("block", "1"))
  stored <- readResults("full")
  pair <- mainPair(protocol)
  pairJobs(log, option("question"), block, stored)
  results <- rowsOf(option, "full", log, real = FALSE)
  spreadReport(results, pair, precisionOf(option, log))
  hours <- sum(results$cpu, na.rm = TRUE) / 3600
  cat(sprintf("\nCore-hours of all simulated fits so far: %.1f\n", hours))
  if (any(nzchar(log$extend))) {
    cat("Extended once, so no more\n")
  } else if (nzchar(option("hours"))) {
    stated <- precisionOf(option, log)[[1L]]
    hours <- hoursOf(option("hours"))
    e <- extensionFor(log, option("question"), block, stored, stated, hours)
    cat(
      "The extension by the rule:",
      if (nzchar(e)) {
        paste0("extend=", e, " hours=", option("hours"))
      } else {
        "none"
      },
      "\n"
    )
  }
}

listAction <- function() {
  for (name in names(problems)) {
    p <- problems[[name]]
    cat(sprintf(
      "%-48s %-8s quick %3d  full %3d%s\n",
      name,
      p$kind,
      p$reps[["quick"]],
      p$reps[["full"]],
      ownMark(p)
    ))
  }
  cat(
    "\n",
    countList,
    ": data sets of a quick study, of a full one\n",
    sep = ""
  )
  for (name in simulatedSettings()) {
    reps <- countProblems[[name]]$reps
    cat(sprintf(
      "%-16s %-24s quick %3d  full %3d\n",
      name,
      countProblems[[name]]$label,
      reps[[countSizes[["quick"]]]],
      reps[[countSizes[["full"]]]]
    ))
  }
  facts <- realFacts(realSettings())
  splits <- vapply(
    countProblems[facts$setting],
    function(p) p$reps[[countSizes[["full"]]]],
    0L
  )
  cat(
    "real:",
    nrow(facts),
    "outcomes from",
    length(unique(facts$source)),
    "sources,",
    length(unique(facts$source[facts$larger])),
    "of them larger; full",
    sum(splits),
    "splits\n"
  )
  cat(
    "\n",
    noiseList,
    ": data sets of a quick study, of a full one\n",
    sep = ""
  )
  for (name in c(simulatedNoise(), realNoise())) {
    p <- noiseProblems[[name]]
    cat(sprintf(
      "%-16s %-24s quick %3d  full %3d\n",
      name,
      p$label,
      p$reps[[noiseSizes[["quick"]]]],
      p$reps[[noiseSizes[["full"]]]]
    ))
  }
  cat("arms:", names(arms), "\n")
}

main <- function(args) {
  action <- if (length(args) > 0L) args[1L] else "list"
  switch(
    action,
    fetch = fetchSources(optionsOf(args[-1L])("real") == "yes"),
    list = listAction(),
    run = runAction(optionsOf(args[-1L])),
    report = reportAction(optionsOf(args[-1L])),
    spread = spreadAction(optionsOf(args[-1L])),
    work = runJobs(args[2L], readRDS(args[3L]), as.integer(args[4L])),
    stop("no action ", action)
  )
  invisible()
}

# Whether R was started with this script: the others here read it for its
# functions.
startedAs <- function(name) {
  file <- grep("^--file=", commandArgs(), value = TRUE)
  any(basename(sub("^--file=", "", file)) == name)
}

if (startedAs("run.R")) {
  main(commandArgs(TRUE))
}
