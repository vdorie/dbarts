# Writes src/bartcore/log_gamma_mixture.hpp, the mixtures of normals that stand
# in for the log of a gamma variable while trees are drawn:
#
#     Rscript benchmarks/R/log-gamma-mixture.R [file] [parts from shape 12 up] [parts below]
#
# and prints how far each is off. About a minute, base R only. Rounding in the
# linear algebra decides where a fit stops, so another machine's table differs in
# its later digits, or settles elsewhere; any table is exact (the header says why).
#
# With theta = 1 / sqrt(a) and x = (e - log a) / theta, the density of the log e
# of a Gamma(a, 1) variable is, but for a constant,
#
#     f(x) = exp(-(exp(theta x) - 1 - theta x) / theta^2),
#
# exp(-x^2 / 2) at theta = 0. Its mixture is
#
#     g(x) = sum_k exp(w_k - (tau_k x - nu_k)^2 / 2),
#
# with every nu, tau and w a cubic in theta over each of three pieces of its
# range. A piece is fitted whole, by least squares on log f - log g, so nothing is
# interpolated. What refuses a sweep is how log(f / g) varies over the places
# rows visit, tails included: the squares are summed over the quantiles of f at
# normal scores of -7.5 to 6.5, weighted by the scores' density to the 1/3.

args <- commandArgs(trailingOnly = TRUE)
file <- if (length(args) >= 1L) {
  args[1L]
} else {
  "src/bartcore/log_gamma_mixture.hpp"
}
parts <- as.integer(if (length(args) == 3L) args[2:3] else c(10, 16))

degree <- 3L
# the shapes at the pieces' ends, largest first; at 12 the smaller number of parts
# errs by about 2e-4 a row, and below it soon by more
shapeEnds <- c(Inf, 12, 1, 0.05)
pieceParts <- parts[c(1L, 2L, 2L)]
thetaEnds <- 1 / sqrt(shapeEnds)

logDensity <- function(x, theta) {
  if (theta == 0) {
    return(-x^2 / 2)
  }
  d <- theta * x
  -ifelse(abs(d) < 1e-3, d^2 / 2 * (1 + d / 3 * (1 + d / 4)), expm1(d) - d) /
    theta^2
}

# the x whose chance under f is that of the normal score z
quantiles <- function(z, theta) {
  if (theta < 1e-5) {
    return(z)
  }
  a <- 1 / theta^2
  below <- z <= 0
  logP <- pnorm(-abs(z), log.p = TRUE)
  q <- numeric(length(z))
  q[below] <- qgamma(logP[below], a, log.p = TRUE)
  q[!below] <- qgamma(logP[!below], a, lower.tail = FALSE, log.p = TRUE)
  # far down, where the gamma quantile underflows, its distribution function is
  # q^a / Gamma(a + 1)
  e <- ifelse(below & q < 1e-280, (lgamma(a + 1) + logP) / a, log(q))
  (e - log(a)) / theta
}

# log g at x, and its derivatives in nu, tau and w, held in that order in par
mixture <- function(par, x) {
  par <- matrix(par, ncol = 3L)
  n <- length(x)
  v <- outer(x, par[, 2L]) - rep(par[, 1L], each = n)
  l <- rep(par[, 3L], each = n) - v^2 / 2
  top <- do.call(pmax, as.data.frame(l))
  share <- exp(l - top)
  total <- rowSums(share)
  share <- share / total
  list(
    log = top + log(total),
    slopes = cbind(share * v, -share * v * x, share)
  )
}

# Least squares by Levenberg and Marquardt's method, over the thetas together:
# the parameters at thetas[i] are coefficients %*% powers[i, ], and the errors
# there count over scale[i]. A step may not double or halve a tau, nor move a w
# by 1, which would send a part away for good.
fit <- function(thetas, powers, scale, coefficients, iterations) {
  scores <- seq(-7.5, 6.5, length.out = 281L)
  weights <- dnorm(scores)^(1 / 6)
  weights <- weights / sqrt(sum(weights^2))
  x <- lapply(thetas, quantiles, z = scores)
  target <- Map(logDensity, x, thetas)
  numParts <- nrow(coefficients) / 3L
  isTau <- numParts + seq_len(numParts)
  isWeight <- isTau + numParts

  errors <- function(coefficients) {
    lapply(seq_along(thetas), function(i) {
      g <- mixture(coefficients %*% powers[i, ], x[[i]])
      w <- weights / scale[i]
      list(residual = w * (target[[i]] - g$log), slopes = w * g$slopes)
    })
  }
  cost <- function(e) mean(vapply(e, function(o) sum(o$residual^2), 0))
  isTame <- function(step) {
    old <- coefficients[isTau, , drop = FALSE] %*% t(powers)
    change <- step[isTau, , drop = FALSE] %*% t(powers) / old
    shift <- step[isWeight, , drop = FALSE] %*% t(powers)
    all(is.finite(change)) &&
      all(change > -0.5 & change < 1) &&
      max(abs(shift)) < 1
  }

  now <- errors(coefficients)
  damping <- 1e-3
  numStill <- 0L
  for (iteration in seq_len(iterations)) {
    curvature <- 0
    slope <- 0
    for (i in seq_along(thetas)) {
      p <- powers[i, ]
      o <- now[[i]]
      curvature <- curvature + kronecker(tcrossprod(p), crossprod(o$slopes))
      slope <- slope + kronecker(p, crossprod(o$slopes, o$residual))
    }
    size <- sqrt(diag(curvature)) + 1e-30
    curvature <- curvature / outer(size, size)
    took <- FALSE
    for (try in 1:16) {
      step <- tryCatch(
        solve(
          curvature + diag(damping + 1e-13, length(size)),
          slope / size
        ) /
          size,
        error = function(e) NULL
      )
      if (!is.null(step)) {
        step <- matrix(step, nrow(coefficients))
        if (isTame(step)) {
          new <- errors(coefficients + step)
          took <- is.finite(cost(new)) && cost(new) < cost(now)
        }
      }
      if (took) {
        break
      }
      damping <- damping * 4
    }
    if (!took) {
      break
    }
    numStill <- if (cost(now) - cost(new) < 2e-4 * cost(now)) {
      numStill + 1L
    } else {
      0L
    }
    coefficients <- coefficients + step
    now <- new
    damping <- damping / 5
    if (numStill == 5L) {
      break
    }
  }
  list(coefficients = coefficients, cost = sqrt(cost(now)))
}

# The best mixtures at thetas from 0 up, one after another, each started at the
# last: their parameters, a row each, and their costs.
follow <- function(thetas, numParts) {
  tau <- rep(1 / 0.65, numParts)
  nu <- 1.6 * qnorm((seq_len(numParts) - 0.5) / numParts) * tau
  one <- matrix(1)
  last <- fit(0, one, 1, matrix(c(nu, tau, log(tau / numParts))), 500L)
  parameters <- matrix(0, length(thetas), 3L * numParts)
  costs <- numeric(length(thetas))
  for (i in seq_along(thetas)) {
    last <- fit(thetas[i], one, 1, last$coefficients, 100L)
    parameters[i, ] <- last$coefficients
    costs[i] <- last$cost
  }
  list(thetas = thetas, parameters = parameters, costs = costs)
}

# One piece: the cubics in s = scale theta + shift, which runs from -1 to 1 over
# it, started at the least-squares cubics through path's parameters. The error at
# each theta counts against that of its own best mixture.
fitPiece <- function(low, high, path) {
  scale <- 2 / (high - low)
  shift <- -(high + low) / (high - low)
  powersAt <- function(thetas) outer(scale * thetas + shift, 0:degree, `^`)
  on <- path$thetas >= low - 1e-9 & path$thetas <= high + 1e-9
  start <- qr.solve(powersAt(path$thetas[on]), path$parameters[on, ])
  n <- 16L
  s <- c(-1, -cos(pi * (seq_len(n) - 0.5) / n), 1)
  thetas <- (s - shift) / scale
  smooth <- lm(
    log(pmax(costs, 1e-6)) ~ poly(thetas, 2),
    list(costs = path$costs[on], thetas = path$thetas[on])
  )
  best <- exp(predict(smooth, list(thetas = thetas)))
  z <- fit(thetas, powersAt(thetas), best, t(start), 2000L)$coefficients
  # the parts in the order of their centers at the piece's middle
  numParts <- nrow(z) / 3L
  o <- order(z[seq_len(numParts), 1L] / z[numParts + seq_len(numParts), 1L])
  z <- z[c(o, numParts + o, 2L * numParts + o), ]
  list(
    scale = scale,
    shift = shift,
    # as the header holds them
    values = matrix(sprintf("%.9g", z), nrow(z)),
    at = function(theta) {
      matrix(as.numeric(sprintf("%.9g", z)), nrow(z)) %*% t(powersAt(theta))
    }
  )
}

# The sd of log(f / g) under f, its greatest size over normal scores of -5 to 4.5,
# and the precision a row at e = log a is held with, over a.
quality <- function(piece, theta) {
  z <- seq(-6, 5, length.out = 1101L)
  p <- dnorm(z) / sum(dnorm(z))
  x <- quantiles(z, theta)
  par <- piece$at(theta)
  d <- logDensity(x, theta) - mixture(par, x)$log
  m <- matrix(par, ncol = 3L)
  share <- exp(m[, 3L] - m[, 1L]^2 / 2)
  c(
    a = 1 / theta^2,
    sd = sqrt(sum(p * (d - sum(p * d))^2)),
    greatest = max(abs(d[z >= -5 & z <= 4.5])),
    precision = sum(share * m[, 2L]^2) / sum(share)
  )
}

floats <- function(v) {
  v <- ifelse(grepl("[.e]", v), v, paste0(v, ".0"))
  rows <- split(paste0(v, "f"), (seq_along(v) - 1L) %/% 4L)
  paste0("      ", vapply(rows, paste, "", collapse = ", "), collapse = ",\n")
}

pieceText <- function(piece, name) {
  numParts <- nrow(piece$values) / 3L
  c(
    sprintf("inline constexpr LogGammaPiece<%d> %s{", numParts, name),
    sprintf("  %.17g,", piece$scale),
    sprintf("  %.17g,", piece$shift),
    paste0(
      "  {\n",
      paste0(
        "    {\n",
        apply(piece$values, 2L, floats),
        "\n    }",
        collapse = ",\n"
      ),
      "\n  }\n};"
    ),
    ""
  )
}

paths <- lapply(setNames(nm = unique(pieceParts)), function(numParts) {
  follow(
    seq(0, max(thetaEnds[-1L][pieceParts == numParts]), by = 0.02),
    numParts
  )
})
pieces <- lapply(1:3, function(i) {
  fitPiece(
    thetaEnds[i],
    thetaEnds[i + 1L],
    paths[[as.character(pieceParts[i])]]
  )
})

shapes <- c(
  1e15,
  1e5,
  1e4,
  1100,
  250,
  55,
  12,
  5.8,
  2.7,
  1.3,
  0.61,
  0.29,
  0.14,
  0.065,
  0.05
)
errors <- vapply(
  shapes,
  function(a) quality(pieces[[1L + (a < 12) + (a < 1)]], 1 / sqrt(a)),
  numeric(4L)
)
print(signif(t(errors), 2L))

writeLines(
  c(
    "#ifndef BARTCORE_LOG_GAMMA_MIXTURE_HPP",
    "#define BARTCORE_LOG_GAMMA_MIXTURE_HPP",
    "",
    "/// \\file",
    "/// Mixtures of normals close to the density of the log of a gamma variable.",
    "///",
    "/// With e the log of a Gamma(a, 1) variable, theta = 1 / sqrt(a) and",
    "/// x = (e - log a) / theta, that density is, but for a constant,",
    "///   f(x) = exp(-(exp(theta x) - 1 - theta x) / theta^2),",
    "/// and close to it is",
    "///   g(x) = sum_k exp(w_k - (tau_k x - nu_k)^2 / 2),",
    "/// where every nu, tau and w is a cubic in theta over each of three pieces of",
    sprintf(
      "/// its range, a of %g and more, %g to %g and %g to %g. An a of any size has a",
      shapeEnds[2L],
      shapeEnds[3L],
      shapeEnds[2L],
      shapeEnds[4L],
      shapeEnds[3L]
    ),
    "/// theta, so the table has no upper end; f and g meet in the normal at 0.",
    "///",
    "/// A sampler that draws a normal by g and keeps its move by f / g is exact",
    "/// whatever the numbers here: they decide how often it refuses and how tightly",
    "/// it holds a row, never what it settles at.",
    "///",
    "/// Generated by benchmarks/R/log-gamma-mixture.R, which fits them and prints",
    "/// how far they are off; do not edit.",
    "",
    "#include <cstddef>",
    "",
    "namespace bartcore {",
    "",
    "/// The parts of g over one piece of theta: coefficients[d] holds the factors of",
    "/// s^d, s = scale theta + shift, in the parts' nu, then their tau, then their",
    "/// w. The parts stand in the order of their centers nu / tau.",
    "template <std::size_t numParts>",
    "struct LogGammaPiece {",
    "  double scale;",
    "  double shift;",
    sprintf("  float coefficients[%d][3 * numParts];", degree + 1L),
    "};",
    "",
    "/// The least a with a mixture.",
    sprintf("inline constexpr double kLeastGammaShape = %.15g;", shapeEnds[4L]),
    "/// The thetas where each piece gives way to the next.",
    sprintf(
      "inline constexpr double kMiddleGammaTheta = %.17g;",
      thetaEnds[2L]
    ),
    sprintf("inline constexpr double kSmallGammaTheta = %.17g;", thetaEnds[3L]),
    "",
    pieceText(pieces[[1L]], "kLargeGammaShapes"),
    pieceText(pieces[[2L]], "kMiddleGammaShapes"),
    pieceText(pieces[[3L]], "kSmallGammaShapes"),
    "} // namespace bartcore",
    "",
    "#endif // BARTCORE_LOG_GAMMA_MIXTURE_HPP"
  ),
  file
)
