#!/usr/bin/env Rscript

# The partition oracle for a change to how a leaf covariate's center and
# scale are computed: the equivalence harness's leaf-covariate scenarios, run
# on one build with the constants another build derives supplied through the
# data object, must reproduce that other build's recording bit for bit, so
# the constants are the only thing that moved.
#
#   R_LIBS=<new lib>  Rscript benchmarks/R/leaf-moments-pair.R \
#     constants constants.rds
#   R_LIBS=<base lib> Rscript benchmarks/R/leaf-moments-pair.R \
#     replay constants.rds new-recording.rds
#
# 'constants' writes each leaf-covariate scenario's standardization record as
# the build derives it. 'replay' runs the scenarios that file names, on the
# installed build, with those records supplied, and compares each with the
# recording's draws by identical(); exit status 1 where one differs. Replay
# on the build that wrote the constants first: it shows the data-object
# route draws what the harness's matrix route draws. A trailing 'quick' and
# EQUIVALENCE_CORES are read as the harness reads them; the recording must
# have been made with the same settings.

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
args <- setdiff(args, "quick")
mode <- if (length(args) >= 1L) args[[1L]] else ""
if (!mode %in% c("constants", "replay")) {
  stop(
    "usage: leaf-moments-pair.R constants out.rds | ",
    "replay constants.rds recording.rds"
  )
}

# the harness's definitions, its scenarios among them, without its run
harness <- local({
  path <- file.path(
    dirname(sub(
      "^--file=",
      "",
      grep(
        "^--file=",
        commandArgs(FALSE),
        value = TRUE
      )
    )),
    "equivalence.R"
  )
  env <- new.env()
  commandArgs <- function(trailingOnly = FALSE) {
    if (quick) "quick" else character(0L)
  }
  assign("commandArgs", commandArgs, envir = env)
  for (expr in parse(path)) {
    if (identical(deparse(expr)[1L], "scenarios <- makeScenarios()")) {
      break
    }
    eval(expr, env)
  }
  env
})
cat(
  "library:",
  find.package("dbarts"),
  " mode:",
  dbarts:::buildInfo()$mode,
  "\n"
)
scenarios <- harness$makeScenarios()
leafScenarios <- names(scenarios)[vapply(
  scenarios,
  function(scenario) {
    prior <- scenario$samplerArgs$leaf.prior
    is(prior, "dbartsLinearPrior") || is(prior, "dbartsGPPrior")
  },
  TRUE
)]

if (mode == "constants") {
  records <- lapply(
    setNames(leafScenarios, leafScenarios),
    function(name) {
      scenario <- scenarios[[name]]
      captured <- NULL
      harness$dbarts <- function(...) {
        sampler <- dbarts::dbarts(...)
        captured <<- sampler$data@standardization
        sampler
      }
      on.exit(rm("dbarts", envir = harness))
      harness$fitSummaries(scenario, 1L)
      captured
    }
  )
  saveRDS(records, args[[2L]])
  for (name in names(records)) {
    record <- records[[name]][[1L]]
    cat(sprintf(
      "%-16s center %s  scale %s\n",
      name,
      paste(sprintf("%.17g", record$center), collapse = " "),
      paste(sprintf("%.17g", record$scale), collapse = " ")
    ))
  }
  quit(status = 0L)
}

records <- readRDS(args[[2L]])
recording <- readRDS(args[[3L]])
settings <- c("quick", "n.seeds", "ndpost", "nskip", "ntree")
if (!identical(recording$meta[settings], mget(settings, envir = harness))) {
  stop("the recording was made with other settings")
}
anyDiffer <- FALSE
for (name in names(records)) {
  if (is.null(recording$results[[name]])) {
    cat(sprintf("%-16s not in the recording\n", name))
    next
  }
  # the harness's dbarts() call, its matrix or frame taken as a data object
  # carrying the record
  harness$dbarts <- function(
    x,
    y,
    test = NULL,
    weights = NULL,
    offset = NULL,
    ...
  ) {
    data <- dbarts::dbartsData(
      x,
      y,
      test = test,
      weights = weights,
      offset = offset
    )
    data@standardization <- records[[name]]
    dbarts::dbarts(data, ...)
  }
  draws <- harness$runAll(scenarios[name])[[name]]
  rm("dbarts", envir = harness)
  same <- identical(unname(draws), unname(recording$results[[name]]))
  anyDiffer <- anyDiffer || !same
  cat(sprintf(
    "%-16s %s\n",
    name,
    if (same) "identical draws" else "draws differ <- FAIL"
  ))
}
quit(status = if (anyDiffer) 1L else 0L)
