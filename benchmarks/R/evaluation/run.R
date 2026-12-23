#!/usr/bin/env Rscript

# The evaluation suite's runner. README.md has the sizes and what each may
# decide; docs/plans/README.md, Studies, the metrics and rules.
#
#   Rscript run.R fetch [real=yes]
#   Rscript run.R list
#   Rscript run.R run size=<quick|full|published> question=<slug>
#       [arms=default,again] [problems=...] [reps=1:25] [block=1]
#       [processes=2] [ratio=<half-width>] [coverage=<half-width>]
#       [real=yes] [force=<reason>]
#   Rscript run.R report size=<size> [question=<slug>] [arms=...]
#       [problems=...] [block=1]
#
# One fit is one problem, repetition and arm. It is a file under
# DBARTS_EVALUATION_DIR (fits/<size>/<problem>/<arm>/<repetition>.rds: its row
# and each scored row's mean and interval ends), written once and skipped when
# there; `run` ends by merging the rows into results/<size>.csv.gz here. A fit
# that fails is a row whose status is the error.

harnessDir <- local({
  file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  dir <- dirname(normalizePath(file[1L]))
  function() dir
})

source(file.path(harnessDir(), "../binary-study-common.R"))
source(file.path(harnessDir(), "../surfaces/surfaces-common.R"))
for (file in c("scoring.R", "arms.R", "problems.R", "report.R")) {
  source(file.path(harnessDir(), file))
}

## ------------------------------------------------------------- one fit

# What the arm's fit is scored on, and the draws whose mixing is read: sigma,
# the mean at the first 25 new rows, and every effect scored, of the individual
# ones 25.
scoreFit <- function(d, fit, seed) {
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

fitPath <- function(size, problem, arm, rep) {
  file <- paste0(rep, ".rds")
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

# The same of the package a fit of effects or groups goes through.
callerOf <- function(kind, package) {
  through <- c(effects = "bartCause", groups = "stan4bart")
  if (package != "dbarts" || !kind %in% names(through)) {
    return(NA_character_)
  }
  buildOf(through[[kind]])
}

runFit <- function(size, name, armName, rep) {
  a <- arms[[armName]]
  d <- problemData(name, size, rep)
  seed <- seedOf(name, size, rep, "fit", a$stream)
  lengths <- if (a$long) longLengths else a$length
  warned <- 0L
  scored <- list(metrics = NULL, rows = NULL)
  status <- "ok"
  for (length in lengths) {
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
      fit <- tryCatch(scoreFit(d, fit, noise), error = identity)
    }
    if (inherits(fit, "error")) {
      status <- gsub("[[:space:]]+", " ", conditionMessage(fit))
      break
    }
    scored <- fit
    if (scored$metrics[["settled"]] == 1) break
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
    version = as.character(utils::packageVersion(a$package)),
    build = buildOf(a$package),
    caller = callerOf(d$kind, a$package),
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
    fitPath(size, name, armName, rep)
  )
  invisible(row)
}

## --------------------------------------------------------------- tables

resultsPath <- function(size) {
  file.path(harnessDir(), "results", paste0(size, ".csv.gz"))
}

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

keyOf <- function(r) paste(r$problem, r$arm, r$rep)

collectRows <- function(size, jobs) {
  paths <- mapply(fitPath, size, jobs$problem, jobs$arm, jobs$rep)
  rows <- lapply(paths[file.exists(paths)], function(p) readRDS(p)$row)
  stored <- readResults(size)
  if (length(rows) == 0L) {
    return(invisible(stored))
  }
  new <- bindRows(rows)
  if (!is.null(stored)) {
    new <- bindRows(list(stored[!keyOf(stored) %in% keyOf(new), ], new))
  }
  new <- new[order(new$problem, new$rep, new$arm, method = "radix"), ]
  ensureDir(dirname(resultsPath(size)))
  con <- gzfile(resultsPath(size), "w")
  on.exit(close(con))
  utils::write.csv(new, con, row.names = FALSE, na = "")
  invisible(new)
}

## ------------------------------------------------------------ the runs

# The jobs of a run: every problem the size holds that an arm can fit.
# Repetitions of block b follow those of block b - 1, so a new block is new
# seeds, and new data everywhere but in the real sets.
jobsOf <- function(size, armNames, names, reps, block, real) {
  all <- allProblems(size)
  jobs <- list()
  for (name in names) {
    p <- all[[name]]
    count <- if (size == "published") length(reps) else p$reps[[size]]
    if (p$real != real || count == 0L) {
      next
    }
    those <- if (is.null(reps)) seq_len(count) else reps
    those <- if (real) intersect(those, seq_len(count)) else those
    for (armName in armNames) {
      a <- arms[[armName]]
      runs <- if (a$long) those[those <= longRepetitions] else those
      fits <- p$kind %in% a$kinds && (!a$long || name %in% longProblems)
      if (fits && length(runs) > 0L) {
        jobs[[length(jobs) + 1L]] <- data.frame(
          problem = name,
          arm = armName,
          rep = as.integer(runs + if (real) 0L else (block - 1L) * count),
          cost = p$cost
        )
      }
    }
  }
  jobs <- do.call(rbind, jobs)
  if (is.null(jobs)) {
    stop("no problem of size ", size, " fits these arms")
  }
  jobs[order(-jobs$cost, jobs$problem, jobs$rep), ]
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
  done <- parallel::mclapply(
    seq_len(nrow(jobs)),
    function(i) {
      runFit(size, jobs$problem[i], jobs$arm[i], jobs$rep[i])
      TRUE
    },
    mc.cores = processes,
    mc.preschedule = FALSE
  )
  for (i in which(!vapply(done, isTRUE, NA))) {
    failed <- data.frame(
      problem = jobs$problem[i],
      rep = jobs$rep[i],
      arm = jobs$arm[i],
      status = paste("process ended:", paste(done[[i]], collapse = " "))
    )
    path <- fitPath(size, failed$problem, failed$arm, failed$rep)
    saveAtomic(list(row = failed), path)
  }
}

here <- function() nzchar(Sys.getenv("DBARTS_EVALUATION_LIBRARY"))

## -------------------------------------------------------------- the log

logPath <- function() file.path(harnessDir(), "log.csv")

readLog <- function() utils::read.csv(logPath(), colClasses = "character")

# Whether a run may start. A question reads the real data once: a second entry
# with real data is refused unless it repeats the first exactly, which resumes
# it, or a reason is given, which the log keeps. The one reading compares the
# default with one named arm, and comes after the question's simulated problems,
# whose rows are all in the `stored` table by then.
checkLog <- function(log, entry, stored) {
  same <- function(rows, fields) {
    Reduce(`&`, lapply(fields, function(f) rows[[f]] == entry[[f]]))
  }
  resumed <- log[same(log, setdiff(names(log), c("date", "commit", "force"))), ]
  if (nrow(resumed) > 0L) {
    return("resume")
  }
  if (entry$real == "yes" && !nzchar(entry$force)) {
    earlier <- log[log$real == "yes" & log$question == entry$question, ]
    if (nrow(earlier) > 0L) {
      stop(
        "question '",
        entry$question,
        "' read the real data on ",
        earlier$date[1L],
        "; a second reading needs force=<reason>"
      )
    }
    named <- strsplit(entry$arms, " ")[[1L]]
    if (length(named) != 2L || !"default" %in% named) {
      stop("the real data are read for the default and one named arm")
    }
    whole <- data.frame(question = entry$question, size = "full", real = "no")
    whole <- merge(log, cbind(whole, problems = "all", reps = "all"))
    finished <- function(block) {
      ran <- unlist(strsplit(whole$arms[whole$block == block], " "))
      if (!all(named %in% ran)) {
        return(FALSE)
      }
      block <- as.integer(block)
      jobs <- jobsOf("full", named, names(problems), NULL, block, FALSE)
      all(keyOf(jobs) %in% keyOf(stored))
    }
    if (!any(vapply(unique(whole$block), finished, NA))) {
      stop(
        "the real data come last: finish both arms on the simulated problems"
      )
    }
  }
  "new"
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

## ------------------------------------------------------------- actions

optionsOf <- function(args) {
  parts <- regmatches(args, regexpr("=", args), invert = TRUE)
  if (any(lengths(parts) != 2L)) {
    stop("arguments are name=value: ", toString(args[lengths(parts) != 2L]))
  }
  values <- vapply(parts, `[`, "", 2L)
  names(values) <- vapply(parts, `[`, "", 1L)
  known <- "size arms problems reps block processes question ratio coverage real force"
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

runAction <- function(option) {
  size <- match.arg(option("size"), c("quick", "full", "published"))
  if (!grepl("^[a-z0-9-]+$", option("question"))) {
    stop("name the question: question=<lower-case-words>")
  }
  defaultArms <- if (size == "quick") c("default", "again") else "default"
  armNames <- namesOf(option("arms"), arms, defaultArms)
  names <- namesOf(option("problems"), allProblems(size))
  reps <- if (nzchar(option("reps"))) {
    range <- as.integer(strsplit(option("reps"), ":")[[1L]])
    seq.int(range[1L], range[length(range)])
  }
  block <- as.integer(option("block", "1"))
  real <- option("real", "no") == "yes"
  if (real && size != "full") {
    stop("the real data belong to the full size")
  }
  jobs <- jobsOf(size, armNames, names, reps, block, real)
  commit <- git("rev-parse", "--short=12", "HEAD")
  if (nzchar(git("status", "--porcelain", "--", "."))) {
    commit <- paste0(commit, "+")
  }
  Sys.setenv(DBARTS_EVALUATION_COMMIT = commit)
  entry <- data.frame(
    date = format(Sys.Date()),
    size = size,
    question = option("question"),
    arms = paste(armNames, collapse = " "),
    problems = if (nzchar(option("problems"))) option("problems") else "all",
    reps = if (nzchar(option("reps"))) option("reps") else "all",
    block = as.character(block),
    ratio = option("ratio"),
    coverage = option("coverage"),
    real = if (real) "yes" else "no",
    force = option("force"),
    commit = commit
  )
  log <- readLog()
  entry <- withPrecision(log, entry)
  stored <- readResults(size)
  if (checkLog(log, entry, stored) == "new") {
    utils::write.csv(rbind(log, entry), logPath(), row.names = FALSE)
  }
  done <- keyOf(jobs) %in%
    keyOf(stored) |
    file.exists(mapply(fitPath, size, jobs$problem, jobs$arm, jobs$rep))
  cat(nrow(jobs), "fits,", sum(done), "already there\n")
  if (any(!done)) {
    if (!real) {
      acicPackage()
    }
    runJobs(size, jobs[!done, ], as.integer(option("processes", "2")))
  }
  table <- collectRows(size, jobs)
  failed <- table$status != "ok" & keyOf(table) %in% keyOf(jobs)
  cat(sum(failed), "failed\n")
}

reportAction <- function(option) {
  size <- match.arg(option("size"), c("quick", "full", "published"))
  results <- readResults(size)
  log <- readLog()
  log <- log[log$size == size & log$question == option("question"), ]
  if (nzchar(option("ratio")) || nzchar(option("coverage"))) {
    stop("the precision is the one the question was run with")
  }
  last <- function(field) {
    if (nrow(log) > 0L) as.numeric(log[[field]][nrow(log)]) else NA_real_
  }
  results <- results[
    results$arm %in%
      namesOf(option("arms"), arms, unique(results$arm)) &
      results$problem %in%
        namesOf(option("problems"), allProblems(size)),
  ]
  if (size == "published") {
    return(publishedReport(results))
  }
  block <- as.integer(option("block", "1"))
  counts <- vapply(problems, function(p) p$reps[[size]], 0L)[results$problem]
  isReal <- startsWith(results$problem, "real.")
  results <- results[isReal | (results$rep - 1L) %/% counts + 1L == block, ]
  for (reason in log$force[nzchar(log$force)]) {
    cat("Forced:", reason, "\n")
  }
  suiteReport(results, size, last("ratio"), last("coverage"))
}

listAction <- function() {
  for (name in names(problems)) {
    p <- problems[[name]]
    cat(sprintf(
      "%-48s %-8s quick %3d  full %3d\n",
      name,
      p$kind,
      p$reps[["quick"]],
      p$reps[["full"]]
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
    work = runJobs(args[2L], readRDS(args[3L]), as.integer(args[4L])),
    stop("no action ", action)
  )
  invisible()
}

if (!interactive() && !exists("suiteTesting")) {
  main(commandArgs(TRUE))
}
