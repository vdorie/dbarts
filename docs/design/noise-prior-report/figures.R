# The report's figures: fig-*.pdf.
source(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))),
  "lib.R"
))
at <- log(spreads)
dodge <- c(-0.045, -0.015, 0.015, 0.045)
colors <- c("#9ecae1", "#2171b5", "#08306b", "#d95f02")
points <- c(24, 21, 22, 23)
widthAxis <- paste(
  "Prior width: a row's noise sd lies within this many times the center"
)
todayAt <- log(0.52)

open <- function(name, width, height) {
  file <- file.path(here, paste0("fig-", name, ".pdf"))
  cairo_pdf(file, width, height, pointsize = 9, family = "Helvetica")
}

# One panel: `get` gives a version's estimate and interval on the scale shown.
panel <- function(get, title, ylim = NULL, cex = 0.8) {
  e <- lapply(centers, function(c) {
    vapply(
      grid[c, ],
      function(v) if (v == "default") c(0, 0, 0) else unname(get(v)),
      numeric(3L)
    )
  })
  if (is.null(ylim)) {
    ylim <- range(unlist(e))
  }
  plot(
    NA,
    xlim = range(at) + c(-0.09, 0.09),
    ylim = ylim,
    xaxt = "n",
    xlab = "",
    ylab = "",
    las = 1,
    bty = "l"
  )
  title(title, line = 0.5, cex.main = 1, font.main = 2)
  abline(h = 0, col = "gray60")
  abline(v = todayAt, col = "gray85", lty = 2)
  axis(1, at, factorText, gap.axis = 0)
  for (i in seq_along(centers)) {
    m <- e[[i]]
    x <- at + dodge[i]
    lines(x, m[1L, ], col = colors[i], lwd = 1.3)
    segments(x, m[2L, ], x, m[3L, ], col = colors[i])
    told <- m[2L, ] > 0 | m[3L, ] < 0
    fill <- ifelse(told, colors[i], "white")
    graphics::points(
      x,
      m[1L, ],
      pch = points[i],
      col = colors[i],
      bg = fill,
      cex = cex
    )
  }
  graphics::points(todayAt + dodge[2L], 0, pch = 19, cex = 1.25 * cex + 0.1)
}

priorKey <- function(columns = 5, cex = 0.9) {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  centered <- c(
    "0.26 x the linear model's sd",
    "0.58 x (today's)",
    "1 x",
    "the sd of y"
  )
  legend(
    "center",
    c(paste("centered at", centered), "today's prior"),
    col = c(colors, "black"),
    pt.bg = c(colors, "black"),
    pch = c(points, 19),
    lty = c(1, 1, 1, 1, NA),
    ncol = columns,
    bty = "n",
    cex = cex,
    x.intersp = 0.6,
    text.width = NA
  )
}

## ------------------------------------------------------------- the averages

measures <- c(
  rmse = "Error of f, % change",
  sd.rmse = "Error of the noise sd, % change",
  logScore = "Density of a new y, % change"
)
limits <- list(rmse = c(-5, 17), sd.rmse = c(-62, 58), logScore = c(-8, 1.5))
families <- list(`Constant noise` = flat, `Strongly varying noise` = both)
open("main", 7.1, 4.25)
layout(rbind(matrix(1:6, 2, byrow = TRUE), 7), heights = c(1, 1.08, 0.16))
par(mgp = c(2.2, 0.6, 0), tcl = -0.25, oma = c(0, 1.6, 0, 0))
for (family in names(families)) {
  isLast <- family == names(families)[2L]
  for (m in names(measures)) {
    par(mar = c(if (isLast) 3.4 else 2.2, 3, 1.8, 0.6))
    change <- function(v) {
      percent(over(paired(v, "default", m), families[[family]]))
    }
    panel(change, measures[[m]], limits[[m]])
    if (isLast && m == "sd.rmse") {
      title(xlab = widthAxis, line = 2.3, xpd = NA)
    }
    if (m == "rmse") {
      mtext(family, 2, 3.1, font = 2, cex = 0.8)
    }
  }
}
priorKey()
invisible(dev.off())

open("corrected", 7.1, 2.3)
layout(rbind(1:4, 5), heights = c(1, 0.16))
par(mgp = c(2.2, 0.5, 0), tcl = -0.25, mar = c(2, 2.8, 1.8, 0.4))
for (family in families) {
  kind <- if (identical(family, flat)) "Constant:" else "Varying:"
  panel(
    function(v) percent(correctedOver(v, "rmse", "f.chain.var", family)),
    paste(kind, "error of f")
  )
  panel(
    function(v) percent(correctedOver(v, "sd.rmse", "sd.chain.var", family)),
    paste(kind, "error of noise sd")
  )
}
priorKey()
invisible(dev.off())

## ------------------------------------------------- each setting, each outcome

titles <- c(
  c("Constant: Strong signal, 500 rows", "Constant: Weak signal, 500 rows"),
  c("Constant: Weak signal, 200 rows", "Constant: No signal, 500 rows"),
  c("Variance follows |f|, 1,000 rows", "Mild, 500 rows"),
  c("Noise sd 1 or 2, 250 rows", "Strong: 500 rows", "Strong: 200 rows"),
  c("Strong: 5,000 rows", "Strong: 60 predictors", "Strong: strong signal"),
  c("One predictor", "Falls in one predictor")
)
varies <- !settings %in% flat
titles[varies] <- sprintf("%s (%.2f)", titles[varies], sdLog[varies])

# Small panels in rows, the key in the last places; `draw` makes the i-th.
many <- function(name, height, places, draw, n, keySize) {
  open(name, 7.1, height)
  layout(places)
  par(mgp = c(2, 0.5, 0), tcl = -0.2, oma = c(1.2, 0, 0, 0))
  for (i in seq_len(n)) {
    draw(i)
  }
  priorKey(1, keySize)
  mtext(widthAxis, 1, 0.1, outer = TRUE, cex = 0.62)
  invisible(dev.off())
}
bySetting <- function(name, column) {
  to <- if (column %in% c("cover", "sd.cover")) function(e) 100 * e else percent
  many(
    name,
    4.35,
    matrix(c(1:14, 15, 15), 4, byrow = TRUE),
    function(i) {
      par(mar = c(1.7, 2.6, 1.5, 0.4), cex = 0.62)
      change <- function(v) to(one(paired(v, "default", column)[[settings[i]]]))
      panel(change, titles[i], cex = 0.7)
    },
    14L,
    1.15
  )
}
bySetting("s-f", "rmse")
bySetting("s-sd", "sd.rmse")
bySetting("s-score", "logScore")
bySetting("s-cover", "cover")
bySetting("s-sdcover", "sd.cover")

# The estimates alone. The rents' two odd rows make percents meaningless.
many(
  "real",
  4.1,
  matrix(c(1:13, 14, 14), 3, byrow = TRUE),
  function(i) {
    o <- byRows[i]
    isRents <- outcomes[[o]] == "Brazilian rents"
    par(mar = c(1.7, 2.9, 1.5, 0.4), cex = 0.62)
    change <- function(v) {
      d <- onReal(v)[[o]]
      rep(if (isRents) d else percent(d), 3L)
    }
    rows <- format(round(outcomeRows[[o]]), big.mark = ",")
    of <- if (isRents) ", log score" else ""
    panel(change, sprintf("%s (%s)%s", outcomes[[o]], rows, of), cex = 0.7)
  },
  13L,
  1.1
)
