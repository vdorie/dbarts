# Holds compare.R's comparisons against the ones the registered report printed:
# every interval printed there must be found, to its four places, here.
here <- dirname(normalizePath(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
)[1L]))
d <- read.csv(file.path(here, "comparisons.csv"))
keys <- read.csv(file.path(here, "keys.csv"))
sizes <- read.csv(file.path(here, "sizes.csv"))
said <- function(x) sprintf("%+.4f [%+.4f, %+.4f]", x$estimate, x$lo, x$hi)
ours <- c(said(d), said(keys), said(sizes))
lines <- readLines(file.path(here, "registered-report.txt"))
pattern <- "[+-][0-9.]+ \\[[+-][0-9.]+, [+-][0-9.]+\\]"
printed <- unlist(regmatches(lines, gregexpr(pattern, lines)))
missing <- !printed %in% ours
cat(length(printed), "intervals printed;", sum(missing), "not found here\n")
print(unique(printed[missing]))
