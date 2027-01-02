# What tables.R, figures.R, numbers.R and check.R share: the fits, the names, and
# every comparison, by code of their own and not the evaluation suite's.
here <- dirname(normalizePath(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
)[1L]))
results <- "../../../benchmarks/R/evaluation/results/noise-accuracy-1/full.csv.bz2"
all <- read.csv(file.path(here, results))
isReal <- startsWith(all$problem, "real-")
sim <- all[!isReal, ]
real <- all[isReal, ]
key <- function(d) paste(d$problem, d$rep)

## ------------------------------------------------ the versions and settings

spreads <- c(0.18, 0.26, 0.37, 0.52, 0.74, 1.05)
tags <- c("18", "26", "37", "52", "74", "105")
# the factor either way of a row's noise sd, which the report calls the width
factorText <- sprintf("%.1f", exp(1.96 * spreads))
centers <- c("lm26", "lm58", "lm100", "sdy")
grid <- outer(centers, tags, function(c, s) paste0("spread", s, "-", c))
dimnames(grid) <- list(centers, tags)
grid["lm58", "52"] <- "default"
other <- c("k3", "k5", "k10")
other <- c(other, paste0(other, "-spread26-sdy"))
tried <- c(setdiff(as.vector(grid), "default"), other)

flat <- c("flat-strong", "flat-weak", "flat-200", "nothing")
both <- c("both", "both-200", "both-5000", "both-wide")
# the sd of the log noise sd over the rows, in the order shown
sdLog <- c(
  0,
  0,
  0,
  0,
  0.15,
  0.24,
  0.35,
  0.49,
  0.49,
  0.49,
  0.49,
  0.49,
  0.58,
  0.64
)
names(sdLog) <- c(
  flat,
  "linked",
  "mild",
  "steps",
  both,
  "tied",
  "one",
  "falling"
)
settings <- names(sdLog)

outcomes <- c(
  `real-46954` = "Fish toxicity",
  `real-46917` = "Concrete",
  `real-46904` = "Airfoil",
  `real-46907` = "Fiat 500",
  `real-45402` = "County votes",
  `real-44974` = "Video transcoding",
  `real-44984` = "Wages 1988",
  `real-44989` = "King County homes",
  `real-44990` = "Brazilian rents",
  `real-46923` = "Diamonds",
  `real-46934` = "California homes",
  `real-46942` = "Miami homes",
  `real-46961` = "Superconductors"
)
outcomeRows <- tapply(real$n, real$problem, mean)
byRows <- order(outcomeRows[unique(real$problem)], unique(real$problem))
byRows <- unique(real$problem)[byRows]

## ------------------------------------------------------------ comparisons

percent <- function(x) 100 * (exp(x) - 1)
# half the width of an interval that holds together over `family` of them, in errors
halfWidth <- function(df, family = 2204) qt(1 - 0.025 / family, df)

# Arm a less arm b by data set, one vector a setting; of the logs where asked.
paired <- function(
  a,
  b,
  column,
  log = column %in% c("rmse", "sd.rmse"),
  d = sim
) {
  x <- d[d$arm == a, ]
  y <- d[d$arm == b, ]
  y <- y[match(key(x), key(y)), ]
  f <- if (log) base::log else identity
  split(f(x[[column]]) - f(y[[column]]), x$problem)
}

# The mean over some settings, each weighing the same, with Welch and
# Satterthwaite's degrees of freedom.
over <- function(p, settings, family = 2204) {
  p <- p[settings]
  v <- vapply(p, function(x) var(x) / length(x), 0)
  df <- sum(v)^2 / sum(v^2 / (lengths(p) - 1))
  m <- mean(vapply(p, mean, 0))
  half <- halfWidth(df, family) * sqrt(sum(v)) / length(p)
  c(est = m, lo = m - half, hi = m + half)
}

one <- function(x) {
  half <- halfWidth(length(x) - 1) * sd(x) / sqrt(length(x))
  c(est = mean(x), lo = mean(x) - half, hi = mean(x) + half)
}

# The mean difference in each real outcome.
onReal <- function(v, column = "logScore", log = column != "logScore") {
  vapply(paired(v, "default", column, log, real), mean, 0)
}

# The log ratio of errors with the part that is the run's length taken from their
# squares: half the log ratio of the means over data sets, and each set's share.
corrected <- function(v, error, part, setting) {
  own <- function(arm) {
    d <- sim[sim$arm == arm & sim$problem == setting, ]
    d <- d[order(d$rep), ]
    d[[error]]^2 - d[[part]]
  }
  a <- own(v)
  b <- own("default")
  list(
    est = log(mean(a) / mean(b)) / 2,
    share = (a / mean(a) - b / mean(b)) / 2
  )
}

correctedOver <- function(v, error, part, settings) {
  r <- lapply(settings, function(s) corrected(v, error, part, s))
  m <- mean(vapply(r, `[[`, 0, "est"))
  shares <- lapply(r, `[[`, "share")
  w <- vapply(shares, function(x) var(x) / length(x), 0)
  df <- sum(w)^2 / sum(w^2 / (lengths(shares) - 1))
  half <- halfWidth(df) * sqrt(sum(w)) / length(r)
  c(est = m, lo = m - half, hi = m + half)
}

# By how many percent the noise sd is typically off, over some settings.
typicallyOff <- function(v, over) {
  d <- sim[sim$arm == v, ]
  logs <- tapply(log(d$sd.rmse), d$problem, mean)[over]
  percent(exp(mean(logs)))
}
