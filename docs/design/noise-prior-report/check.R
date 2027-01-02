# Holds the averages of lib.R, which the tables and figures show, against those that
# the reading printed (benchmarks/R/evaluation/noise-prior-reading.R), which has the
# evaluation suite's own code. Makes the reading's document first.
source(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))),
  "lib.R"
))
document <- file.path(here, "reading.html")
script <- "../../../benchmarks/R/evaluation/noise-prior-reading.R"
stopifnot(
  system2(
    "Rscript",
    c(shQuote(file.path(here, script)), shQuote(paste0("to=", document)))
  ) ==
    0L
)
text <- paste(readLines(document), collapse = "\n")
tables <- regmatches(
  text,
  gregexpr("(?s)<table.*?</table>", text, perl = TRUE)
)[[1L]]
numbersIn <- function(x) {
  x <- gsub("<[^>]+>", " ", x)
  as.numeric(regmatches(x, gregexpr("[-+]?[0-9]+[.][0-9]+", x))[[1L]])
}
called <- c(
  rmse = "error of f",
  sd.rmse = "error of log s",
  logScore = "log score"
)
centered <- c(
  "at .26 linear sd",
  "at .58 linear sd",
  "at 1 linear sd",
  "at the sd of y"
)
off <- numeric()
for (m in names(called)) {
  for (i in seq_along(centers)) {
    caption <- sprintf(
      "The two means, %s, by spread: %s",
      called[[m]],
      centered[i]
    )
    table <- grep(caption, tables, fixed = TRUE, value = TRUE)
    stopifnot(length(table) == 1L)
    rows <- regmatches(
      table,
      gregexpr("(?s)<tr>.*?</tr>", table, perl = TRUE)
    )[[1L]]
    versions <- setdiff(grid[i, ], "default")
    for (family in list(flat, both)) {
      name <- if (identical(family, flat)) "the flat mean" else "the both mean"
      # today's own comes first, then an estimate and two ends each
      printed <- numbersIn(grep(name, rows, value = TRUE))[-1L]
      ours <- vapply(
        versions,
        function(v) over(paired(v, "default", m), family),
        numeric(3L)
      )
      last <- 1e-4
      if (m != "logScore") {
        ours <- percent(ours)
        last <- 0.1
      }
      stopifnot(length(printed) == length(ours))
      off <- c(off, abs(printed - ours) / last)
    }
  }
}
cat(
  length(off),
  "numbers; the largest difference is",
  format(max(off), digits = 3),
  "of the last printed digit\n"
)
