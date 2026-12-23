# The report's figures, from comparisons.csv, values.csv and settings.csv
# (compare.R) and the timings.
here <- dirname(normalizePath(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
)[1L]))
d <- read.csv(file.path(here, "comparisons.csv"))
d <- d[!(d$reading %in% c("ate.error", "pate.error") & d$how != "root"), ]
v <- read.csv(file.path(here, "values.csv"))
settings <- read.csv(file.path(here, "settings.csv"))
timing <- read.csv(file.path(here, "results/timing.csv.gz"))
stopifnot(all(timing$status == "ok"))

blue <- "#0072B2"
orange <- "#D55E00"
green <- "#009E73"
gray <- "gray45"
percent <- function(x) 100 * (exp(x) - 1)

pick <- function(problem, reading, arm, against = "default", length = 1L) {
  at <- match(
    paste(problem, reading, arm, against, length),
    paste(d$problem, d$reading, d$arm, d$against, d$length)
  )
  stopifnot(!anyNA(at))
  d[at, ]
}
value <- function(problem, reading, arm, length = 1L) {
  at <- match(
    paste(problem, reading, arm, length),
    paste(v$problem, v$reading, v$arm, v$length)
  )
  stopifnot(!anyNA(at))
  v[at, ]
}
open <- function(name, width, height) {
  pdf(file.path(here, name), width, height, pointsize = 9, useDingbats = FALSE)
  par(mgp = c(2.6, 0.6, 0), tcl = -0.3, las = 1, cex.main = 1, font.main = 1)
}
hbar <- function(lo, hi, y, ...) segments(lo, y, hi, y, ...)

## ------------------------------------------------------------- the real sets

short <- function(x) {
  x <- sub("^real\\.", "", x)
  x <- gsub("[_-]", " ", x)
  known <- c(
    "Another Dataset on used Fiat 500" = "used Fiat 500",
    "Is this a good customer" = "good customer",
    "hazelnut spread contaminant detection" = "hazelnut contaminants",
    "polish companies bankruptcy" = "Polish bankruptcy *",
    "taiwanese bankruptcy prediction" = "Taiwanese bankruptcy",
    "in vehicle coupon recommendation" = "in-vehicle coupon",
    "coil2000 insurance policies" = "insurance policies",
    "online shoppers intention" = "online shoppers",
    "blood transfusion service center" = "blood transfusion",
    "healthcare insurance expenses" = "healthcare expenses",
    "physiochemical protein" = "protein structure",
    "concrete compressive strength" = "concrete strength",
    "E CommereShippingData" = "e-commerce shipping"
  )
  ifelse(x %in% names(known), known[x], x)
}
open("fig-real.pdf", 7.2, 4.1)
par(mfrow = c(1, 2), mar = c(3.9, 9.6, 1.8, 0.6))
for (kind in c("continuous", "yesno")) {
  reading <- if (kind == "continuous") "rmse" else "logLoss"
  s <- d[
    d$outcome == kind &
      d$reading == reading &
      d$arm == "trees200" &
      d$against == "default",
  ]
  s <- s[order(s$rows, decreasing = TRUE), ]
  n <- nrow(s)
  y <- seq_len(n) + 3.2
  limit <- if (kind == "continuous") c(-7, 7) else c(-13, 9)
  plot(
    NA,
    xlim = limit,
    ylim = c(0.4, n + 3.7),
    yaxt = "n",
    ylab = "",
    xlab = if (kind == "continuous") {
      "Change in RMSE, percent"
    } else {
      "Change in log loss, percent"
    },
    main = if (kind == "continuous") "Continuous outcomes" else "Yes/no outcomes"
  )
  abline(v = 0, col = "gray70")
  tint <- ifelse(s$usable, blue, "gray65")
  hbar(
    pmax(percent(s$lo), limit[1L] - 1),
    pmin(percent(s$hi), limit[2L] + 1),
    y,
    col = tint
  )
  points(percent(s$estimate), y, pch = 19, col = tint, cex = 0.8)
  axis(
    2,
    y,
    sprintf("%s (%s)", short(s$problem), format(s$rows, big.mark = ",", trim = TRUE)),
    cex.axis = 0.74,
    tick = FALSE,
    line = -0.6
  )
  abline(h = 3.4, col = "gray85")
  over <- paste0("over.", kind)
  a <- pick(over, reading, "trees200")
  b <- pick(over, reading, "chains10")
  hbar(percent(a$lo), percent(a$hi), 2.4, col = blue, lwd = 2)
  points(percent(a$estimate), 2.4, pch = 18, col = blue, cex = 1.6)
  hbar(percent(b$lo), percent(b$hi), 1.2, col = orange, lwd = 2)
  points(percent(b$estimate), 1.2, pch = 18, col = orange, cex = 1.6)
  axis(2, 2.4, "Mean, 200 trees", cex.axis = 0.8, tick = FALSE, line = -0.6, col.axis = blue)
  axis(2, 1.2, "Mean, more chains", cex.axis = 0.8, tick = FALSE, line = -0.6, col.axis = orange)
}
dev.off()

## --------------------------------------------------------- effects, both ways

effects <- c(
  acic1k = "Contest, 1,000 rows",
  acic = "Contest, 4,802 rows",
  acicYesNo30 = "Contest, yes/no, 30% yes",
  acicYesNo05 = "Contest, yes/no, 5% yes",
  hahn250 = "Hahn, 250 rows",
  hahn500 = "Hahn, 500 rows",
  ihdpGrouped = "Infant study, groups"
)
open("fig-effects.pdf", 7.2, 3.5)
layout(matrix(1:4, 1L), widths = c(1.72, 1, 1, 1))
for (panel in 1:4) {
  par(mar = c(3.9, if (panel == 1L) 9.4 else 0.8, 2.6, 0.5))
  y <- rev(seq_along(effects))
  reading <- c("ite.rmse", "ate.error", "ite.cover", "ate.cover")[panel]
  if (panel < 3L) {
    s <- pick(names(effects), reading, "trees200")
    plot(
      NA,
      xlim = c(-12, 14),
      ylim = c(0.5, 7.5),
      yaxt = "n",
      ylab = "",
      xlab = "Change in error, percent",
      main = c("Error:\nindividual effects", "Error:\naverage effect")[panel]
    )
    abline(v = 0, col = "gray70")
    hbar(percent(s$lo), percent(s$hi), y, col = blue)
    points(percent(s$estimate), y, pch = 19, col = blue)
  } else {
    a <- value(names(effects), reading, "default")
    b <- value(names(effects), reading, "trees200")
    plot(
      NA,
      xlim = c(50, 100),
      ylim = c(0.5, 7.5),
      yaxt = "n",
      ylab = "",
      xlab = "Coverage, percent",
      main = c("Coverage:\nindividual effects", "Coverage:\naverage effect")[
        panel - 2L
      ]
    )
    abline(v = 95, col = "gray70", lty = 2)
    points(100 * a$value, y + 0.13, pch = 21, col = gray, bg = "white", cex = 1.2)
    points(100 * b$value, y - 0.13, pch = 19, col = blue)
    if (panel == 3L) {
      legend(
        "bottomleft",
        c("75 trees", "200 trees"),
        pch = c(21, 19),
        col = c(gray, blue),
        bty = "n",
        cex = 0.9
      )
    }
  }
  abline(h = c(3.5, 5.5), col = "gray88")
  if (panel == 1L) {
    axis(2, y, effects, tick = FALSE, line = -0.6, cex.axis = 0.92)
  }
}
dev.off()

## ---------------------------------------------------------------- by the size

families <- list(
  "Single index" = c("index500", "index1k", "index10k", "index100k"),
  "Trigonometric" = c("trig500", "trig1k", "trig10k", "trig100k"),
  "Friedman's function" = c("friedman", "friedman10k", "friedman100k"),
  "Small local features" = c("local10k", "local100k"),
  "Contest, individual effects" = c("acic1k", "acic")
)
open("fig-size.pdf", 7.2, 4.0)
par(mfrow = c(2, 3), mar = c(3.8, 4, 1.8, 0.5))
rowsAxis <- function() {
  axis(1, 10^(2:5), c("100", "1,000", "10,000", "100,000"))
}
for (name in names(families)) {
  reading <- if (startsWith(name, "Contest")) "ite.rmse" else "rmse"
  s <- pick(families[[name]], reading, "trees200")
  plot(
    s$rows,
    percent(s$estimate),
    log = "x",
    xlim = c(400, 130000),
    ylim = if (name == "Trigonometric") c(-28, 12) else c(-10, 12),
    pch = 19,
    col = blue,
    xaxt = "n",
    xlab = "Training rows",
    ylab = "Change in error, percent",
    main = name
  )
  rowsAxis()
  abline(h = 0, col = "gray70")
  lines(s$rows, percent(s$estimate), col = blue, lty = 3)
  segments(s$rows, percent(s$lo), y1 = percent(s$hi), col = blue)
}
plot(
  NA,
  log = "x",
  xlim = c(400, 130000),
  ylim = c(-10, 12),
  xaxt = "n",
  xlab = "Training rows",
  ylab = "Change in error, percent",
  main = "Public sets"
)
rowsAxis()
abline(h = 0, col = "gray70")
for (kind in c("continuous", "yesno")) {
  s <- d[
    d$outcome == kind &
      d$reading == (if (kind == "continuous") "rmse" else "logLoss") &
      d$arm == "trees200" &
      d$against == "default" &
      d$usable,
  ]
  points(
    s$rows,
    percent(s$estimate),
    pch = if (kind == "continuous") 19 else 1,
    col = if (kind == "continuous") blue else gray
  )
}
legend(
  "topright",
  c("continuous", "yes/no"),
  pch = c(19, 1),
  col = c(blue, gray),
  bty = "n",
  cex = 0.95
)
dev.off()

## --------------------------------------------------------------- other counts

open("fig-counts.pdf", 7.2, 4.1)
par(mfrow = c(2, 3), mar = c(3.8, 4, 1.8, 0.5))
curveOf <- function(problem, reading, counts, col, pch, lty = 1) {
  other <- setdiff(counts, 75)
  s <- pick(problem, reading, paste0("trees", other))
  x <- c(other, 75)
  y <- c(percent(s$estimate), 0)
  o <- order(x)
  lines(x[o], y[o], col = col, lty = lty)
  segments(other, percent(s$lo), y1 = percent(s$hi), col = col)
  points(other, percent(s$estimate), pch = pch, col = col, cex = 0.9)
}
frame <- function(main, ylim, xlim = c(45, 220), at = c(50, 75, 100, 200)) {
  plot(
    NA,
    log = "x",
    xlim = xlim,
    ylim = ylim,
    xaxt = "n",
    xlab = "Trees",
    ylab = "Error against 75 trees, percent",
    main = main
  )
  axis(1, at, at)
  abline(h = 0, col = "gray70")
  points(75, 0, pch = 15, cex = 0.9)
}
four <- c(50, 75, 100, 200)
frame("Public sets, mean", c(-3, 3))
curveOf("over.continuous", "rmse", four, blue, 19)
curveOf("over.yesno", "logLoss", four, orange, 17)
legend("topright", c("continuous", "yes/no"), col = c(blue, orange), pch = c(19, 17), bty = "n", cex = 0.95)
frame("Individual effects", c(-6, 14))
curveOf("acic1k", "ite.rmse", four, blue, 19)
curveOf("acicYesNo30", "ite.rmse", four, orange, 17)
curveOf("hahn500", "ite.rmse", four, green, 15)
legend(
  "topleft",
  c("contest, 1,000 rows", "contest, yes/no", "Hahn, 500 rows"),
  col = c(blue, orange, green),
  pch = c(19, 17, 15),
  bty = "n",
  cex = 0.95
)
frame("Friedman's function, 500 rows", c(-10, 100), c(9, 550), c(10, 20, 50, 100, 200, 500))
all <- c(10, 20, 50, 75, 100, 200, 500)
curveOf("friedman", "rmse", all, blue, 19)
curveOf("friedmanLow", "rmse", all, orange, 17)
curveOf("friedman100", "rmse", all, green, 15)
legend(
  "topright",
  c("as published", "low noise", "100 predictors"),
  col = c(blue, orange, green),
  pch = c(19, 17, 15),
  bty = "n",
  cex = 0.95
)
shades <- c("#9ecae1", "#6baed6", "#3182bd", "#08306b")
frame("Single index", c(-5, 7))
for (i in 1:4) curveOf(families[[1L]][i], "rmse", four, shades[i], 19)
legend("topright", c("500 rows", "1,000", "10,000", "100,000"), col = shades, pch = 19, bty = "n", cex = 0.95, ncol = 2)
frame("Trigonometric", c(-28, 56))
for (i in 1:4) curveOf(families[[2L]][i], "rmse", four, shades[i], 19)
legend("topright", c("500 rows", "1,000", "10,000", "100,000"), col = shades, pch = 19, bty = "n", cex = 0.95, ncol = 2)
one <- timing[timing$threads == "1", ]
counts <- c(trees10 = 10, trees20 = 20, trees50 = 50, default = 75, trees100 = 100, trees200 = 200, trees500 = 500)
middle <- function(column, rows, arm) {
  median(one[[column]][one$rows == rows & one$arm == arm])
}
plot(
  NA,
  log = "xy",
  xlim = c(9, 550),
  ylim = c(0.12, 8),
  xaxt = "n",
  xlab = "Trees",
  ylab = "Against 75 trees (ratio)",
  main = "Seconds and memory"
)
axis(1, c(10, 20, 50, 100, 200, 500), c(10, 20, 50, 100, 200, 500))
abline(h = 1, col = "gray70")
for (rows in c(500, 100000)) {
  time <- vapply(names(counts), function(a) middle("cpu", rows, a), 0)
  peak <- vapply(names(counts), function(a) middle("peakBytes", rows, a), 0)
  lines(counts, time / time[["default"]], type = "o", pch = 19, cex = 0.8, col = blue, lty = if (rows == 500) 1 else 2)
  lines(counts, peak / peak[["default"]], type = "o", pch = 17, cex = 0.8, col = orange, lty = if (rows == 500) 1 else 2)
}
legend(
  "topleft",
  c("processor seconds", "peak memory", "500 rows", "100,000 rows"),
  col = c(blue, orange, 1, 1),
  pch = c(19, 17, NA, NA),
  lty = c(NA, NA, 1, 2),
  bty = "n",
  cex = 0.9
)
dev.off()

## ----------------------------------------------------- the same time in chains

time <- rbind(
  c("over.continuous", "rmse", "Public sets, continuous"),
  c("over.yesno", "logLoss", "Public sets, yes/no"),
  c("acic1k", "ite.rmse", "Contest, 1,000 rows"),
  c("acicYesNo30", "ite.rmse", "Contest, yes/no, 30% yes"),
  c("hahn500", "ite.rmse", "Hahn, 500 rows"),
  c("friedman", "rmse", "Friedman, 500 rows"),
  c("friedmanLow", "rmse", "Friedman, low noise"),
  c("friedman100", "rmse", "Friedman, 100 predictors"),
  c("index500", "rmse", "Single index, 500 rows"),
  c("index1k", "rmse", "Single index, 1,000"),
  c("index10k", "rmse", "Single index, 10,000"),
  c("index100k", "rmse", "Single index, 100,000"),
  c("trig500", "rmse", "Trigonometric, 500 rows"),
  c("trig1k", "rmse", "Trigonometric, 1,000"),
  c("trig10k", "rmse", "Trigonometric, 10,000"),
  c("trig100k", "rmse", "Trigonometric, 100,000")
)
more <- ifelse(time[, 1L] %in% c("acic1k", "acicYesNo30", "hahn500"), "chains25", "chains10")
open("fig-time.pdf", 7.2, 4.3)
layout(matrix(1:2, 1L), widths = c(1.5, 1))
n <- nrow(time)
y <- rev(seq_len(n))
par(mar = c(3.9, 11, 1.8, 0.5))
plot(
  NA,
  xlim = c(-27, 21),
  ylim = c(-1.1, n + 0.4),
  yaxt = "n",
  ylab = "",
  xlab = "Change in error against 75 trees, percent",
  main = "Error"
)
abline(v = 0, col = "gray70")
abline(h = c(4.5, 8.5, 11.5, 14.5), col = "gray88")
a <- pick(time[, 1L], time[, 2L], "trees200")
b <- pick(time[, 1L], time[, 2L], more)
hbar(percent(a$lo), percent(a$hi), y + 0.17, col = blue)
points(percent(a$estimate), y + 0.17, pch = 19, col = blue, cex = 0.9)
hbar(percent(b$lo), percent(b$hi), y - 0.17, col = orange)
points(percent(b$estimate), y - 0.17, pch = 17, col = orange, cex = 0.9)
axis(2, y, time[, 3L], tick = FALSE, line = -0.6, cex.axis = 0.88)
legend(
  "bottomleft",
  c("200 trees", "75 trees, 2.5 times the chains"),
  col = c(blue, orange),
  pch = c(19, 17),
  bg = "white",
  box.col = "gray85",
  cex = 0.8
)
par(mar = c(3.9, 0.8, 1.8, 0.8))
plot(
  NA,
  xlim = c(52, 100),
  ylim = c(-1.1, n + 0.4),
  yaxt = "n",
  ylab = "",
  xlab = "Coverage of 95% intervals, percent",
  main = "Coverage"
)
abline(v = 95, col = "gray70", lty = 2)
abline(h = c(4.5, 8.5, 11.5, 14.5), col = "gray88")
real <- startsWith(time[, 1L], "over")
coverage <- ifelse(time[, 2L] == "ite.rmse", "ite.cover", "cover")
for (i in which(!real)) {
  points(100 * value(time[i, 1L], coverage[i], "default")$value, y[i], pch = 21, bg = "white", col = gray, cex = 1.3)
  points(100 * value(time[i, 1L], coverage[i], "trees200")$value, y[i], pch = 19, col = blue, cex = 0.9)
  points(100 * value(time[i, 1L], coverage[i], more[i])$value, y[i], pch = 17, col = orange, cex = 0.9)
}
covered <- unique(d$problem[d$outcome == "continuous"])
points(100 * mean(value(covered, "cover", "default")$value), y[1L], pch = 21, bg = "white", col = gray, cex = 1.3)
points(100 * mean(value(covered, "cover", "trees200")$value), y[1L], pch = 19, col = blue, cex = 0.9)
points(100 * mean(value(covered, "cover", "chains10")$value), y[1L], pch = 17, col = orange, cex = 0.9)
text(74, y[2L], "no interval to score", cex = 0.75, col = gray)
legend("bottomleft", "75 trees", pch = 21, col = gray, bg = "white", box.col = "gray85", cex = 0.8)
dev.off()

## ----------------------------------------------------------------- long chains

long <- c(
  friedman = "Friedman, 500 rows",
  friedmanLow = "Friedman, low noise",
  hahn500 = "Hahn, 500 rows",
  acicYesNo30 = "Contest, yes/no, 30% yes"
)
open("fig-long.pdf", 7.2, 3.9)
par(mfcol = c(2, 4), mar = c(3.7, 4, 1.8, 0.4))
lengths <- c(1, 2, 4, 8, 16)
for (name in names(long)) {
  reading <- if (startsWith(name, "friedman")) "rmse" else "ite.rmse"
  s <- pick(name, reading, "trees200.long", "default.long", lengths)
  plot(
    lengths,
    percent(s$estimate),
    log = "x",
    ylim = c(-16, 20),
    xaxt = "n",
    pch = 19,
    col = blue,
    xlab = "Length of the run, times the default",
    ylab = "Change in error, percent",
    main = long[[name]]
  )
  axis(1, lengths, lengths)
  abline(h = 0, col = "gray70")
  segments(lengths, percent(s$lo), y1 = percent(s$hi), col = blue)
  a <- value(name, "chains", "default.long", lengths)$value
  b <- value(name, "chains", "trees200.long", lengths)$value
  plot(
    lengths,
    a,
    log = "xy",
    ylim = c(1, 2.6),
    type = "o",
    xaxt = "n",
    pch = 21,
    bg = "white",
    col = gray,
    xlab = "Length of the run, times the default",
    ylab = "Median of the worst R-hat"
  )
  axis(1, lengths, lengths)
  abline(h = 1.01, col = "gray70", lty = 2)
  lines(lengths, b, type = "o", pch = 19, col = blue)
  if (name == "acicYesNo30") {
    legend("topright", c("75 trees", "200 trees"), pch = c(21, 19), col = c(gray, blue), bty = "n")
  }
}
dev.off()

## ------------------------------------------------- the contest, by its settings

open("fig-settings.pdf", 7.2, 2.7)
par(mfrow = c(1, 4), mar = c(3.8, 4, 2.6, 0.9))
for (panel in c("acic1k: ite.rmse", "acic: ite.rmse", "acic1k: ite.cover", "acic: ite.cover")) {
  s <- settings[settings$panel == panel, ]
  error <- s$how[1L] == "error"
  y <- sort(if (error) percent(s$estimate) else 100 * s$estimate)
  plot(
    y,
    pch = 19,
    cex = 0.6,
    col = blue,
    ylim = if (error) c(-45, 30) else c(-22, 22),
    xlab = "Setting, in order",
    ylab = if (error) "Change in error, percent" else "Change in coverage, points",
    main = paste0(
      if (startsWith(panel, "acic1k")) "1,000 rows\n" else "4,802 rows\n",
      if (error) "error" else "coverage"
    )
  )
  abline(h = 0, col = "gray70")
}
dev.off()
cat("figures written\n")
