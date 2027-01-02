# The numbers in the report's text and notes that its tables do not show, each with
# what it says. Printed, one a line.
source(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))),
  "lib.R"
))
say <- function(text, ...) {
  cat(text, ": ", paste(c(...), collapse = ", "), "\n", sep = "")
}
to1 <- function(x) sprintf("%.1f", x)
narrow <- "spread37-lm100"
narrower <- "spread26-lm100"
today <- "default"
change <- function(v, column, setting) {
  percent(one(paired(v, today, column)[[setting]]))
}
average <- function(v, column, settings) {
  percent(over(paired(v, today, column), settings))
}
isTold <- function(e) unname(e["lo"] > 0 || e["hi"] < 0)
measures <- c("rmse", "sd.rmse", "logScore")
better <- function(e, column) {
  if (column == "logScore") e[["est"]] > 0 else e[["est"]] < 0
}

cat("The answer\n")
for (m in measures) {
  won <- vapply(
    setdiff(as.vector(grid), grid[, "52"]),
    function(v) {
      all(vapply(
        list(flat, both),
        function(family) {
          e <- over(paired(v, today, m), family)
          isTold(e) && better(e, m)
        },
        NA
      ))
    },
    NA
  )
  say(
    paste0("other widths better on both averages, ", m),
    sprintf("%d of %d", sum(won), length(won))
  )
}
say(
  "noise sd off by, constant, today and 2.1 (1)",
  to1(typicallyOff(today, flat)),
  to1(typicallyOff(narrow, flat))
)
say(
  "the same, strongly varying",
  to1(typicallyOff(today, both)),
  to1(typicallyOff(narrow, both))
)
ownCover <- function(v, column, setting) {
  to1(100 * mean(sim[[column]][sim$arm == v & sim$problem == setting]))
}
say(
  "its intervals hold, 200 rows",
  ownCover(today, "sd.cover", "both-200"),
  ownCover(narrow, "sd.cover", "both-200")
)
# the share of data sets with constant noise at which gain and loss are even
even <- function(v, column) {
  a <- abs(over(paired(v, today, column), flat)[["est"]])
  b <- abs(over(paired(v, today, column), both)[["est"]])
  round(100 * b / (a + b))
}
for (v in c(narrow, narrower)) {
  say(
    paste("even at, percent, by the noise sd and the density,", v),
    even(v, "sd.rmse"),
    even(v, "logScore")
  )
}

cat("\nNarrower\n")
say(
  "width of its intervals, constant noise, change",
  to1(percent(over(paired(narrow, today, "sd.width", TRUE), flat)[["est"]]))
)
say(
  "strong signal: error, then cover",
  to1(change(narrow, "sd.rmse", "tied")[["est"]]),
  ownCover(today, "sd.cover", "tied"),
  ownCover(narrow, "sd.cover", "tied")
)
say(
  "noisiest tenth, 500 rows, forecasts hold",
  ownCover(today, "new.cover.t10", "both"),
  ownCover(narrow, "new.cover.t10", "both")
)
for (s in c("linked", "mild", "steps")) {
  score <- change(narrow, "logScore", s)
  say(
    paste("noise varies less,", s),
    to1(change(narrow, "sd.rmse", s)[["est"]]),
    if (isTold(score)) "density told" else "density not told"
  )
}

cat("\nWider, or centered higher\n")
wide <- "spread74-lm58"
for (s in both) {
  e <- change(wide, "logScore", s)
  say(
    paste("4.3, density,", s),
    sprintf("%.2f", e[["est"]]),
    if (isTold(e)) "told" else "not told"
  )
}
e <- average(wide, "logScore", setdiff(both, "both-200"))
say(
  "4.3, density without 200 rows",
  sprintf("%.2f", e[["est"]]),
  if (isTold(e)) "told" else "not told"
)
e <- lapply(settings, function(s) change("spread52-lm100", "sd.rmse", s))
e <- e[vapply(e, isTold, NA)]
say(
  "center 1, error of the noise sd where told",
  to1(sort(vapply(e, `[[`, 0, "est")))
)

cat("\nThe real outcomes\n")
x <- vapply(
  settings,
  function(s) change("constantNoise", "logScore", s)[["est"]],
  0
)
say("one noise sd, density, constant", to1(range(x[flat])))
say("noise varies less", to1(range(x[c("linked", "mild", "steps")])))
say("strongly", to1(range(x[c(both, "tied")])))
x <- percent(onReal("constantNoise"))
say("real, then the median", to1(range(x)), to1(median(x)))
for (v in c(narrow, narrower)) {
  x <- onReal(v)
  say(paste(v, "worse on, of 13"), sum(x < 0))
  x <- x[names(x) != "real-44990"]
  say("mean density without the rents", to1(percent(mean(x))))
}

cat("\nLimits and notes\n")
near <- setdiff(as.vector(grid[, c("37", "52", "74")]), today)
x <- vapply(near, function(v) change(v, "sd.rmse", "both-5000")[["est"]], 0)
say("5,000 rows, widths 2.1 to 4.3, error of the noise sd", to1(range(x)))
own <- real[real$arm == today, ]
normal <- real[real$arm == "oneNormal", ]
normal <- normal[match(key(own), key(normal)), ]
share <- tapply(1 - (own$y.rmse / normal$y.rmse)^2, own$problem, mean)
say(
  "share of y's variance that the forest explains, median",
  to1(100 * median(share))
)
d <- sim[sim$arm == today, ]
shift <- vapply(
  flat,
  function(s) {
    d <- d[d$problem == s, ]
    c(mean(d$sd.bias^2) / mean(d$sd.rmse^2), percent(mean(d$sd.bias)))
  },
  numeric(2L)
)
say(
  "one shift's part of the squared log error, constant noise",
  sprintf("%.2f", shift[1L, ])
)
say("the shift, percent", to1(shift[2L, ]))
# how many others a prior of the grid has that are better on an average and worse nowhere
further <- function(own, e) {
  abs(pmin(pmax(own + e, 0), 1) - 0.95) - abs(own - 0.95)
}
wordOf <- function(e, column, own) {
  if (!isTold(e)) {
    return(0)
  }
  if (column %in% c("cover", "sd.cover")) {
    f <- further(own, e[c("lo", "hi")])
    return(
      if (all(f < 0)) {
        1
      } else if (all(f > 0)) {
        -1
      } else {
        0
      }
    )
  }
  if (better(e, column)) 1 else -1
}
clearlyBetter <- function(v, than) {
  single <- lapply(c(measures, "cover", "sd.cover"), function(column) {
    p <- paired(v, than, column)
    own <- sim[sim$arm == than, ]
    own <- tapply(own[[column]], own$problem, mean)
    vapply(settings, function(s) wordOf(one(p[[s]]), column, own[[s]]), 0)
  })
  averages <- vapply(
    measures,
    function(column) {
      p <- paired(v, than, column)
      c(wordOf(over(p, flat), column), wordOf(over(p, both), column))
    },
    numeric(2L)
  )
  any(averages > 0) && !any(c(unlist(single), averages) < 0)
}
beaten <- vapply(
  as.vector(grid),
  function(than) {
    any(vapply(setdiff(as.vector(grid), than), clearlyBetter, NA, than = than))
  },
  NA
)
say(
  "priors of the grid with no better one",
  sprintf("%d of %d", sum(!beaten), length(beaten))
)
say(
  "core-hours by the clock: fits, scores, both",
  to1(
    c(sum(all$seconds), sum(all$scoring), sum(all$seconds + all$scoring)) / 3600
  )
)
say(
  "fits by processor time, with the scores",
  to1(sum(all$cpu + all$scoring) / 3600)
)
cat(
  "The bias of f, in the last of the notes, reads the whole file, which is not here.\n"
)
