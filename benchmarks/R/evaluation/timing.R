#!/usr/bin/env Rscript

# What a number of trees costs a user: the seconds of a fit and of predicting
# 10,000 new rows, and the peak memory, of bart() as shipped with its trees
# kept. Run it with nothing else on the machine.
#
#   Rscript timing.R run [sizes=500,1000] [arms=default,trees200] [rounds=5]
#       [threads=1,default] [dry=yes]
#   Rscript timing.R report
#
# Every round is all fits once, in an order of its own, on data of its own; each
# fit is an R process of its own, so that its peak is its own. A fit is a file
# under DBARTS_EVALUATION_DIR (timing/), written once, so a stopped run is
# resumed by the same command; results/timing.csv.gz has one row a fit. It
# measures peak memory on Linux alone.

harnessDir <- local({
  file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  dir <- dirname(normalizePath(file[1L]))
  function() dir
})
if (!exists("startedAs")) {
  source(file.path(harnessDir(), "run.R"))
}

timingArms <- c(
  "trees10",
  "trees20",
  "trees50",
  "default",
  "trees100",
  "trees200",
  "trees500",
  "chains10"
)
timingSizes <- c(500L, 1000L, 10000L, 100000L)
timingThreads <- c("1", "default")

## ------------------------------------------------------------- the order

# All fits, one row each, a round after the other. The order within a round is
# seeded by the round, so a resumed run goes on in the same one.
timingJobs <- function(sizes, armNames, threads, rounds) {
  each <- expand.grid(
    rows = sizes,
    arm = armNames,
    threads = threads,
    stringsAsFactors = FALSE
  )
  jobs <- lapply(seq_len(rounds), function(round) {
    order <- withSeed(seedOf("timing", "order", round), sample.int(nrow(each)))
    cbind(each[order, ], round = round)
  })
  do.call(rbind, jobs)
}

timingPath <- function(j) {
  file <- paste0(j$arm, "-", j$threads, "-", j$round, ".rds")
  file.path(suiteDir(), "timing", sprintf("%d", j$rows), file)
}

## ------------------------------------------------------ a machine at rest

# The commands of `lines`, each a process number and its command, that are a run
# of this suite: run.R, or a timing, and not this process or its parents.
liveRuns <- function(lines, own) {
  lines <- trimws(lines)
  pid <- as.integer(sub(" .*", "", lines))
  suite <- "--file=([^ ]*/)?(run|timing)[.]R --args (run|work|one)( |$)"
  sub("^[0-9]+ +", "", lines[grepl(suite, lines) & !pid %in% own])
}

processLines <- function() {
  out <- suppressWarnings(system2(
    "ps",
    c("-axww", "-o", "pid=", "-o", "args="),
    stdout = TRUE,
    stderr = FALSE
  ))
  if (!any(grepl(paste0("^ *", Sys.getpid(), " "), out))) {
    stop("ps does not list the processes, so another run would not be seen")
  }
  out
}

checkAlone <- function(lines = processLines()) {
  live <- liveRuns(lines, Sys.getpid())
  if (length(live) > 0L) {
    stop("another run of the suite is live here: ", live[1L])
  }
}

# A laptop's or small server's saving of power slows every fit. Without the
# command the profile is not known, and the row and the run say so; a command
# that fails is no answer.
powerProfile <- function(command = "powerprofilesctl") {
  if (!nzchar(Sys.which(command))) {
    return(paste("not known: no", command))
  }
  out <- suppressWarnings(system2(
    command,
    "get",
    stdout = TRUE,
    stderr = FALSE
  ))
  if (!is.null(attr(out, "status")) || length(out) != 1L) {
    stop(command, " get failed, so the machine's power profile is not known")
  }
  out
}

checkPower <- function(profile = powerProfile()) {
  if (startsWith(profile, "not known")) {
    cat("Power profile", profile, "\n")
  } else if (profile != "performance") {
    stop(
      "the machine's power profile is '",
      profile,
      "'; start with: powerprofilesctl launch -p performance Rscript timing.R run"
    )
  }
  profile
}

## ---------------------------------------------------------------- one fit

# A figure of /proc in bytes, NA on another system.
procBytes <- function(file, field) {
  if (!file.exists(file)) {
    return(NA_real_)
  }
  line <- grep(paste0("^", field, ":"), readLines(file), value = TRUE)
  1024 * as.numeric(gsub("[^0-9]", "", line))
}

peakBytes <- function() procBytes("/proc/self/status", "VmHWM")

machine <- function() {
  cpu <- Sys.info()[["machine"]]
  if (file.exists("/proc/cpuinfo")) {
    line <- grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)
    cpu <- c(sub("^[^:]*: *", "", line), cpu)[1L]
  }
  paste0(cpu, ", ", parallel::detectCores(), " cores")
}

# The call of bart() that is timed. The default threads are no argument.
timedArguments <- function(j, d) {
  args <- c(
    list(d$x, d$y, keepTrees = TRUE, verbose = FALSE),
    arms[[j$arm]]$args,
    list(seed = seedOf("timing", j$rows, j$round, "fit"))
  )
  if (j$threads != "default") {
    args$n.threads <- as.integer(j$threads)
  }
  args
}

timeFit <- function(j, newRows = 10000L) {
  seed <- seedOf("timing", j$rows, j$round, "data")
  d <- withSeed(seed, surfacesFriedman(j$rows, newRows, 10L, 1))
  args <- timedArguments(j, d)
  # a process's first fit loads and compiles code: a small one goes untimed
  few <- seq_len(50L)
  first <- list(d$x[few, ], d$y[few], keepTrees = TRUE, verbose = FALSE)
  first <- c(first, n.trees = 5L, n.burn = 5L, n.samples = 5L)
  suppressMessages(first <- do.call(dbarts::bart, first))
  predict(first, d$xTest[few, ])
  gc(FALSE)
  fitTime <- system.time(fit <- do.call(dbarts::bart, args))
  fitPeak <- peakBytes()
  predictTime <- system.time(p <- predict(fit, d$xTest))
  cpu <- function(time) sum(time[c("user.self", "sys.self")])
  data.frame(
    j[c("rows", "arm", "threads", "round")],
    status = if (all(is.finite(range(p)))) "ok" else "prediction not finite",
    seconds = fitTime[["elapsed"]],
    cpu = cpu(fitTime),
    predictSeconds = predictTime[["elapsed"]],
    predictCpu = cpu(predictTime),
    fitBytes = fitPeak,
    peakBytes = peakBytes(),
    load = loadNow(),
    machine = machine(),
    profile = Sys.getenv("DBARTS_EVALUATION_PROFILE"),
    build = buildOf("dbarts"),
    version = versionOf("dbarts"),
    R = as.character(getRversion()),
    commit = Sys.getenv("DBARTS_EVALUATION_COMMIT"),
    row.names = NULL
  )
}

# The work under way on the machine, this fit's own included.
loadNow <- function() {
  if (!file.exists("/proc/loadavg")) {
    return(NA_real_)
  }
  as.numeric(strsplit(readLines("/proc/loadavg"), " ")[[1L]][1L])
}

## -------------------------------------------------------------- the actions

timingResults <- function() resultsPath("timing")

# The files of this machine, and the rows of another already in the table.
collectTimings <- function() {
  paths <- list.files(
    file.path(suiteDir(), "timing"),
    "[.]rds$",
    recursive = TRUE,
    full.names = TRUE
  )
  new <- bindRows(lapply(paths, readRDS))
  key <- function(r) paste(r$machine, r$rows, r$arm, r$threads, r$round)
  if (file.exists(timingResults())) {
    stored <- utils::read.csv(timingResults(), na.strings = c("NA", ""))
    new <- bindRows(list(stored[!key(stored) %in% key(new), ], new))
  }
  new <- new[order(new$machine, new$rows, new$arm, new$threads, new$round), ]
  ensureDir(dirname(timingResults()))
  con <- gzfile(timingResults(), "w")
  on.exit(close(con))
  utils::write.csv(new, con, row.names = FALSE, na = "")
  invisible(new)
}

startFit <- function(j) {
  system2(
    file.path(R.home("bin"), "Rscript"),
    c(shQuote(file.path(harnessDir(), "timing.R")), "one", unlist(j))
  )
}

timingRun <- function(args) {
  given <- regmatches(args, regexpr("=", args), invert = TRUE)
  option <- function(name, default) {
    at <- vapply(given, `[`, "", 1L) == name
    if (any(at)) strsplit(given[at][[1L]][2L], ",")[[1L]] else default
  }
  known <- c("sizes", "arms", "threads", "rounds", "dry")
  if (!all(vapply(given, `[`, "", 1L) %in% known)) {
    stop("the options are ", toString(known))
  }
  jobs <- timingJobs(
    as.integer(option("sizes", timingSizes)),
    namesOf(
      paste(option("arms", timingArms), collapse = ","),
      arms[timingArms]
    ),
    option("threads", timingThreads),
    as.integer(option("rounds", "5"))
  )
  todo <- jobs[!file.exists(timingPath(jobs)), ]
  cat(nrow(jobs), "fits,", nrow(jobs) - nrow(todo), "already there\n")
  if (option("dry", "no") == "yes") {
    return(invisible(jobs))
  }
  Sys.setenv(DBARTS_EVALUATION_PROFILE = checkPower())
  Sys.setenv(DBARTS_EVALUATION_COMMIT = git("rev-parse", "--short=12", "HEAD"))
  for (i in seq_len(nrow(todo))) {
    checkAlone()
    j <- todo[i, ]
    ended <- startFit(j)
    if (!file.exists(timingPath(j))) {
      failed <- cbind(j, status = paste("process ended:", ended))
      failed$machine <- machine()
      saveAtomic(failed, timingPath(j))
    }
  }
  if (nrow(jobs) > 0L && any(file.exists(timingPath(jobs)))) {
    collectTimings()
  }
}

# The median and range over rounds, one line an arm.
timingReport <- function(r = utils::read.csv(timingResults())) {
  cell <- function(x, unit = 1) {
    x <- x[!is.na(x)] / unit
    if (length(x) == 0L) {
      return("not known")
    }
    three <- vapply(c(stats::median(x), range(x)), format, "", digits = 3L)
    sprintf("%s (%s to %s)", three[1L], three[2L], three[3L])
  }
  groups <- interaction(
    r$machine,
    r$threads,
    r$rows,
    drop = TRUE,
    lex.order = TRUE
  )
  for (g in split(r, groups)) {
    cat(sprintf(
      "\n%s; %d rows; threads: %s\n",
      g$machine[1L],
      g$rows[1L],
      g$threads[1L]
    ))
    lines <- lapply(intersect(timingArms, g$arm), function(a) {
      all <- g[g$arm == a, ]
      s <- all[all$status == "ok", ]
      c(
        a,
        paste(nrow(s), "of", nrow(all)),
        cell(s$seconds),
        cell(s$cpu),
        cell(s$predictSeconds),
        cell(s$peakBytes, 2^30)
      )
    })
    printLines(
      lines,
      c("arm", "fits", "fit, s", "processor, s", "10,000 rows, s", "peak, GB")
    )
  }
  if (length(unique(r$build[!is.na(r$build)])) > 1L) {
    cat("\nWARNING: different builds of dbarts are in this table\n")
  }
}

timingMain <- function(args) {
  switch(
    if (length(args) > 0L) args[1L] else "",
    run = timingRun(args[-1L]),
    one = {
      j <- data.frame(
        rows = as.integer(args[2L]),
        arm = args[3L],
        threads = args[4L],
        round = as.integer(args[5L])
      )
      saveAtomic(timeFit(j), timingPath(j))
    },
    report = timingReport(),
    stop("Rscript timing.R run | report")
  )
  invisible()
}

if (startedAs("timing.R")) {
  timingMain(commandArgs(TRUE))
}
