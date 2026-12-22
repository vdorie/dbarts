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
# Exit status: 0 as it should be, 1 not, 3 not but the base has yet to be run a
# second time.

args <- commandArgs(trailingOnly = TRUE)
results <- function(file) readRDS(file)$results
base <- results(paste0(args[1L], "-base.rds"))
head <- results(paste0(args[1L], "-head.rds"))
again <- if (length(args) > 3L) results(args[4L])
old <- results(args[2L])
new <- results(args[3L])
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
  names <- union(names(a), names(b))
  names[!vapply(names, function(n) same(a[[n]], b[[n]]), NA)]
}
say <- function(names, ..., level = "error") {
  if (length(names) > 0L) {
    cat("::", level, "::", harness, ": ", ..., sep = "")
    cat(" ", paste(names, collapse = ", "), "\n", sep = "")
  }
}

stopifnot(length(base) > 0L, length(head) > 0L)
moved <- differing(base, head)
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
  length(setdiff(names(head), moved)),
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
unrecorded <- setdiff(names(head), names(new))
say(unrecorded, "no baseline is recorded for")
absent <- setdiff(names(new), names(head))
say(absent, "a baseline is recorded, but the harness did not run, for")
if (length(c(wrong, unsteady, unrecorded, absent)) > 0L) {
  quit(status = 1L)
}
