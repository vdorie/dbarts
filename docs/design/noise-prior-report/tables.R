# The report's tables, as the rows of each: tab-*.tex.
source(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))),
  "lib.R"
))
put <- function(name, lines) {
  writeLines(lines, file.path(here, paste0("tab-", name, ".tex")))
}
number <- function(x, digits = 1, plus = FALSE) {
  text <- formatC(x, digits = digits, format = "f")
  text <- sub("^-(0[.]?0*)$", "\\1", text)
  if (plus && x > 0 && as.numeric(text) != 0) {
    text <- paste0("+", text)
  }
  sub("^-", "$-$", text)
}
row <- function(..., after = "") {
  paste0(paste(c(...), collapse = " & "), "\\\\", after)
}
# bold where a difference was detected
told <- function(e, text) {
  if (e[2L] > 0 || e[3L] < 0) sprintf("\\textbf{%s}", text) else text
}
cell <- function(e, digits = 1) {
  sprintf(
    "%s {\\scriptsize[%s, %s]}",
    told(e, number(e[1L], digits)),
    number(e[2L], digits),
    number(e[3L], digits)
  )
}
digitsOf <- function(measure) if (measure == "logScore") 2 else 1
measures <- c("rmse", "sd.rmse", "logScore")
families <- list(flat, both)
gap <- "\\addlinespace[2pt]"

centerText <- c("0.26 linear sd", "0.58 linear sd", "1 linear sd", "sd of $y$")
label <- character()
for (t in seq_along(tags)) {
  width <- c(factorText[t], "", "", "")
  label[grid[, t]] <- paste(width, "&", centerText)
}
label[other] <- paste(
  c("Today's prior", "", "", "1.7, sd of $y$", "", ""),
  c("& $k = 3$", "& $k = 5$", "& $k = 10$")
)
versions <- c(as.vector(grid), other)
after <- function(v) if (v %in% c(grid["sdy", ], "k10")) gap else ""

## ------------------------------------------------------ 1: each change, by size

covers <- function(v) {
  d <- sim[sim$arm == v, ]
  each <- tapply(d$sd.cover, d$problem, mean)[both]
  paste(round(range(100 * each)), collapse = "--")
}
changes <- c(
  `spread37-lm58` = "Width 2.1",
  `spread37-lm100` = "Width 2.1, center 1",
  `spread26-lm100` = "Width 1.7, center 1",
  `spread74-lm58` = "Width 4.3",
  `spread52-lm100` = "Center 1",
  constantNoise = "One noise sd for all rows"
)
changeRow <- function(v) {
  # the last was not tested
  mark <- if (v == "constantNoise") function(e, text) text else told
  sims <- lapply(families, function(family) {
    off <- over(paired(v, "default", "sd.rmse"), family)
    density <- percent(over(paired(v, "default", "logScore"), family))
    c(
      mark(off, number(typicallyOff(v, family), 0)),
      mark(density, number(density[1L], 1, TRUE))
    )
  })
  x <- onReal(v)
  row(
    changes[[v]],
    sims[[1L]],
    sims[[2L]][1L],
    covers(v),
    sims[[2L]][2L],
    number(percent(median(x)), 1, TRUE),
    sum(x < 0),
    after = if (match(v, names(changes)) >= 3L) gap else ""
  )
}
put(
  "main",
  c(
    row(
      "Today's: width 2.8, center 0.58",
      number(typicallyOff("default", flat), 0),
      "",
      number(typicallyOff("default", both), 0),
      covers("default"),
      " & & ",
      after = gap
    ),
    vapply(names(changes), changeRow, "")
  )
)

## -------------------------------------------------------- the averages, every version

meanOnReal <- function(x) {
  half <- qt(1 - 0.025 / 29, 12) * sd(x) / sqrt(13)
  c(mean(x), mean(x) - half, mean(x) + half)
}
# the protocol's signed ranks
ranksTell <- function(x) {
  w <- suppressWarnings(wilcox.test(
    x,
    conf.int = TRUE,
    conf.level = 1 - 0.05 / 29
  ))
  w$conf.int[2L] < 0 || w$conf.int[1L] > 0
}
meansRow <- function(v) {
  if (v == "default") {
    return(paste0(label[[v]], " (today's) & \\multicolumn{8}{c}{--}\\\\"))
  }
  cells <- lapply(families, function(family) {
    vapply(
      measures,
      function(m) {
        cell(percent(over(paired(v, "default", m), family)), digitsOf(m))
      },
      ""
    )
  })
  x <- onReal(v)
  worse <- paste0(if (ranksTell(x)) "*" else "", sum(x < 0))
  row(
    label[[v]],
    unlist(cells),
    cell(meanOnReal(x), 2),
    worse,
    after = after(v)
  )
}
put("means", vapply(versions, meansRow, ""))

## ------------------------------------------------------ where a loss could be largest

short <- c(
  c("const., strong signal", "const., weak signal", "const., 200 rows"),
  c("const., no signal", "follows $|f|$", "mild", "sd 1 or 2", "strong, 500"),
  c("strong, 200", "strong, 5,000", "60 predictors", "strong signal"),
  c("one predictor", "falling")
)
names(short) <- settings
worst <- function(v, measure) {
  e <- vapply(paired(v, "default", measure)[settings], one, numeric(3L))
  if (measure %in% c("cover", "sd.cover")) {
    d <- sim[sim$arm == "default", ]
    own <- tapply(d[[measure]], d$problem, mean)[settings]
    further <- function(x) {
      abs(pmin(pmax(own + x, 0), 1) - 0.95) - abs(own - 0.95)
    }
    shown <- 100 * e
    at <- which.max(pmax(further(e["lo", ]), further(e["hi", ])))
  } else {
    shown <- percent(e)
    at <- if (measure == "logScore") {
      which.min(shown["lo", ])
    } else {
      which.max(shown["hi", ])
    }
  }
  sprintf(
    "%s & {\\scriptsize[%s, %s]}",
    short[[at]],
    number(shown["lo", at], digitsOf(measure)),
    number(shown["hi", at], digitsOf(measure))
  )
}
put(
  "worst",
  vapply(
    setdiff(versions, "default"),
    function(v) {
      five <- c("rmse", "cover", "sd.rmse", "sd.cover", "logScore")
      row(label[[v]], vapply(five, worst, "", v = v), after = after(v))
    },
    ""
  )
)

## ------------------------------------------- coverage, widths, and the tenths of rows

three <- c("default", "spread37-lm100", "spread26-lm100")
long <- c(
  c("Constant, strong signal", "Constant, weak signal"),
  c("Constant, weak signal, 200 rows", "Constant, no signal"),
  c("Variance follows $|f|$", "Mild", "Noise sd 1 or 2", "Strong, 500 rows"),
  c("Strong, 200 rows", "Strong, 5,000 rows", "Strong, 60 predictors"),
  c("Strong, strong signal", "One predictor", "Falls in one predictor")
)
names(long) <- settings
trio <- function(setting, column, digits = 1, to = function(x) 100 * x) {
  vapply(
    three,
    function(v) {
      number(
        to(mean(sim[[column]][sim$arm == v & sim$problem == setting])),
        digits
      )
    },
    ""
  )
}
put(
  "cover",
  vapply(
    settings,
    function(s) {
      each <- lapply(c("", "sd.", "new."), function(of) {
        c(
          trio(s, paste0(of, "cover")),
          trio(s, paste0(of, "width"), 2, identity)
        )
      })
      row(long[[s]], unlist(each))
    },
    ""
  )
)
put(
  "tenths",
  vapply(
    setdiff(settings, flat),
    function(s) {
      row(
        long[[s]],
        trio(s, "sd.bias.t01", 0, percent),
        trio(s, "sd.bias.t10", 0, percent),
        trio(s, "new.cover.t01"),
        trio(s, "new.cover.t10")
      )
    },
    ""
  )
)

## ----------------------------------------------------- the real outcomes one by one

shown <- c("spread37-lm100", "spread26-lm100", "spread74-lm58", "k3", "k5")
coverOn <- function(v, o) {
  number(100 * mean(real$new.cover[real$arm == v & real$problem == o]))
}
changeOn <- function(v, o, column) number(percent(onReal(v, column)[[o]]))
put(
  "real",
  vapply(
    byRows,
    function(o) {
      each <- function(column) {
        vapply(shown, changeOn, "", o = o, column = column)
      }
      row(
        outcomes[[o]],
        format(round(outcomeRows[[o]]), big.mark = ","),
        length(unique(real$rep[real$problem == o])),
        vapply(c("default", shown), coverOn, "", o = o),
        changeOn("constantNoise", o, "logScore"),
        each("logScore"),
        each("y.rmse"),
        each("crps")
      )
    },
    ""
  )
)
scores <- function(v) {
  each <- lapply(c("logScore", "y.rmse", "crps"), function(column) {
    x <- onReal(v, column)
    if (column == "logScore") {
      c(number(percent(median(x))), sum(x < 0))
    } else {
      c(number(percent(mean(x))), sum(x > 0))
    }
  })
  unlist(each)
}
put(
  "scores",
  c(
    vapply(
      setdiff(versions, "default"),
      function(v) row(label[[v]], scores(v), after = after(v)),
      ""
    ),
    row(
      "\\multicolumn{2}{l}{Control: today's, other seeds}",
      scores("default-from-sdy")
    )
  )
)

## ------------------------------------- the same k, the yardsticks, time and chains

measureText <- c(
  "error of $f$",
  "error of the noise sd",
  "density of a new $y$"
)
names(measureText) <- measures
sameK <- function(i) {
  vapply(
    measures,
    function(m) {
      own <- over(paired("spread26-sdy", "default", m), families[[i]])
      at <- lapply(c("k3", "k5", "k10"), function(k) {
        over(paired(paste0(k, "-spread26-sdy"), k, m), families[[i]], 18)
      })
      cells <- vapply(
        c(list(own), at),
        function(e) cell(percent(e), digitsOf(m)),
        ""
      )
      row(c("Constant", "Varying")[i], measureText[[m]], cells)
    },
    ""
  )
}
put("k", c(sameK(1L), sameK(2L)))

yardsticks <- c(
  default = "Today's prior",
  `default-from-sdy` = "The same, other seeds and start",
  constantNoise = "BART, one noise sd",
  additiveNoise = "Additive model of $f$ and $\\log s$",
  oneNormal = "One normal"
)
byItself <- function(v, measure, family) {
  d <- sim[sim$arm == v, ]
  isScore <- measure == "logScore"
  x <- if (isScore) d[[measure]] else log(d[[measure]])
  m <- mean(tapply(x, d$problem, mean)[family])
  number(if (isScore) m else exp(m), 3)
}
put(
  "yard",
  vapply(
    names(yardsticks),
    function(v) {
      each <- lapply(families, function(family) {
        vapply(measures, byItself, "", v = v, family = family)
      })
      row(yardsticks[[v]], unlist(each))
    },
    ""
  )
)

timed <- c("default", grid["lm100", ], other)
timedText <- c(
  "Today's",
  sprintf("%s, 1 linear sd", factorText),
  paste0("Today's, $k = ", c(3, 5, 10), "$"),
  paste0("1.7, sd of $y$, $k = ", c(3, 5, 10), "$")
)
hours <- function(v, d) sum(d$cpu[d$arm == v]) / 3600
missed <- function(v, column) {
  number(100 * mean(sim[[column]][sim$arm == v]), 0)
}
put(
  "time",
  vapply(
    seq_along(timed),
    function(i) {
      v <- timed[i]
      row(
        timedText[i],
        number(hours(v, sim), 2),
        number(hours(v, real), 2),
        number(hours(v, all) / hours("default", all), 2),
        missed(v, "f.missed"),
        missed(v, "sd.missed")
      )
    },
    ""
  )
)
