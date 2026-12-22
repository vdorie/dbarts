# The verdict of compare-draws.sh on one harness.
#
#   compare-draws.R <prefix> <old baseline> <new baseline> [<base again>]
#
# <prefix>-base.rds and <prefix>-head.rds are recordings of the two builds made
# on one machine; the baselines are the files each commit calls current. A
# scenario may differ between the recordings only when its recorded values differ
# between the baselines. <base again>, a second recording of the base, is given
# only after a difference: a scenario on which the base differs from itself says
# nothing about the change, and fails with its own message.
#
# Every recording must be whole: each scenario its commit's baseline names, and
# a row for each seed it says it ran. A worker process that dies leaves its row
# out and says nothing, on one side or on both.
#
# Exit status: 0 as it should be, 1 not, 3 not but the base has yet to be run a
# second time.

args <- commandArgs(trailingOnly = TRUE)
baseRun <- readRDS(paste0(args[1L], "-base.rds"))
headRun <- readRDS(paste0(args[1L], "-head.rds"))
againRun <- if (length(args) > 3L) readRDS(args[4L])
base <- baseRun$results
head <- headRun$results
again <- againRun$results
old <- readRDS(args[2L])$results
new <- readRDS(args[3L])$results
harness <- basename(args[1L])

# A matrix has a row a seed, and a recording may hold fewer seeds than another.
# Row and column names are not draws.
same <- function(a, b) {
  if (is.matrix(a) && is.matrix(b)) {
    rows <- seq_len(min(nrow(a), nrow(b)))
    a <- unname(a[rows, , drop = FALSE])
    b <- unname(b[rows, , drop = FALSE])
  }
  identical(a, b)
}
differing <- function(a, b) {
  names <- intersect(names(a), names(b))
  names[!vapply(names, function(n) same(a[[n]], b[[n]]), NA)]
}
# The scenarios a recording lacks, holds nothing for, or holds too few seeds of.
# bcf and multinomial scenarios are lists of one run's channels, not matrices.
short <- function(run, recorded) {
  whole <- vapply(
    run$results,
    function(r) {
      if (is.matrix(r)) {
        ncol(r) > 0L && isTRUE(nrow(r) == run$meta$n.seeds)
      } else {
        length(r) > 0L && all(lengths(r) > 0L)
      }
    },
    NA
  )
  union(setdiff(names(recorded), names(run$results)), names(whole)[!whole])
}
say <- function(names, ..., level = "error") {
  if (length(names) > 0L) {
    cat("::", level, "::", harness, ": ", ..., sep = "")
    cat(" ", paste(names, collapse = ", "), "\n", sep = "")
  }
}

stopifnot(length(old) > 0L, length(new) > 0L)
incomplete <- "a scenario did not run, or lacks a seed, "
baseShort <- short(baseRun, old)
headShort <- short(headRun, new)
againShort <- if (!is.null(again)) short(againRun, old)
say(baseShort, incomplete, "in the base commit's run:")
say(headShort, incomplete, "in this commit's run:")
say(againShort, incomplete, "in the base commit's second run:")
if (length(c(baseShort, headShort, againShort)) > 0L) {
  quit(status = 1L)
}

moved <- differing(base, head)
gone <- setdiff(names(base), names(head))
added <- setdiff(names(head), names(base))
# a scenario that came or went with its baseline is not among these
recorded <- differing(old, new)
wrong <- setdiff(moved, recorded)
if (length(wrong) > 0L && is.null(again)) {
  cat(harness, ": differs in ", paste(wrong, collapse = ", "), "\n", sep = "")
  quit(status = 3L)
}
unsteady <- if (is.null(again)) character() else differing(base, again)
unsteady <- intersect(wrong, unsteady)
wrong <- setdiff(wrong, unsteady)

cat(
  harness,
  ": ",
  length(setdiff(names(head), c(moved, added))),
  " of ",
  length(head),
  " scenarios draw what the base commit draws\n",
  sep = ""
)
say(wrong, "the draws changed, and no baseline was recorded again, in")
say(
  unsteady,
  "no verdict: the base commit does not repeat its own draws here, in"
)
say(
  intersect(moved, recorded),
  "the draws changed where a baseline was recorded again, as they may, in",
  level = "notice"
)
say(
  setdiff(recorded, moved),
  "a baseline was recorded again, but the draws did not change here, in",
  level = "notice"
)
say(gone, "gone with their baselines:", level = "notice")
say(added, "new here, so with nothing to compare:", level = "notice")
unrecorded <- setdiff(names(head), names(new))
say(unrecorded, "no baseline is recorded for")
if (length(c(wrong, unsteady, unrecorded)) > 0L) {
  quit(status = 1L)
}
