# The list of problems with noise that differs between rows, noise-accuracy-1: for
# choosing among versions of the model y = f(x) + s(x) e, e standard normal, by how
# well they estimate f and s and forecast at the shipped run length. The
# generators, the list, and which of its settings each size runs. run.R sources
# this file after counts-problems.R.
#
# A list is fixed while a study runs. One that is changed takes the next number,
# and a problem that is changed another name.
#
# make(seed, rep, size) returns, for the kind `noise`,
#   x, y            the training rows
#   xNew, yNew      new rows, drawn as the training rows are
#   fNew, sNew      simulated: the true mean and noise sd at the new rows
#   low, high       real: the ends of what each recorded outcome stands for, -Inf
#                   and Inf beyond a floor and a ceiling
#   sdTrain         real: the sd of the training outcomes

noiseList <- "noise-accuracy-1"

# The sizes of the list, each with its own seeds, results and fits: `timing` is
# one fit of each setting, read for its seconds alone; `pilot` the default
# against itself, read for its spreads alone.
noiseSizes <- paste0(noiseList, c("/quick", "/full", "/timing", "/pilot"))
names(noiseSizes) <- c("quick", "full", "timing", "pilot")

## --------------------------------------------------------- the generators

# Friedman's function of the first five columns, from 0 to 30, put on -1.5 to 1.5
# (Hothorn and Zeileis 2021, 7, who scale by each sample's own range).
friedmanStar <- function(x) surfacesFriedmanMean(x) / 10 - 1.5

fromTen <- function(x) friedmanStar(x[, 6:10, drop = FALSE])

# Lei and Candes (2021), 3.6.
leiCandesCurve <- function(x) 2 / (1 + exp(-12 * (x - 0.5)))

# Zhang and others (2020), 5: normal predictors with correlation .6^abs(j - k), a
# mean with an interaction, and a noise variance of 1/2 + abs(f) / (2 E abs(f)),
# whose mean is 1. `linkedSize` is E abs(f), by integration (test-noise.R).
linkedPredictors <- function(n, p) {
  x <- matrix(rnorm(n * p), n) %*% chol(0.6^abs(outer(1:p, 1:p, "-")))
  colnames(x) <- paste0("x", seq_len(p))
  x
}
linkedMean <- function(x) {
  2 * exp(-abs(x[, 1L]) - abs(x[, 2L])) + x[, 1L] * x[, 2L]
}
linkedSize <- 1.23

# Of each setting the training rows and predictors, f and s. `tied` and `mild` are
# ours, made of the same function.
noiseDesigns <- local({
  constant <- function(x) rep(1, nrow(x))
  weak <- function(n, p = 15L, s = function(x) exp(fromTen(x))) {
    list(n = n, p = p, f = friedmanStar, s = s)
  }
  list(
    `flat-strong` = list(
      n = 500L,
      p = 10L,
      f = surfacesFriedmanMean,
      s = constant
    ),
    `flat-weak` = weak(500L, s = constant),
    `flat-200` = weak(200L, s = constant),
    nothing = list(
      n = 500L,
      p = 15L,
      f = function(x) numeric(nrow(x)),
      s = constant
    ),
    both = weak(500L),
    `both-200` = weak(200L),
    `both-5000` = weak(5000L),
    `both-wide` = weak(500L, 60L),
    mild = weak(500L, s = function(x) exp(fromTen(x) / 2)),
    tied = list(
      n = 500L,
      p = 15L,
      f = surfacesFriedmanMean,
      s = function(x) exp(friedmanStar(x))
    ),
    linked = list(
      n = 1000L,
      p = 10L,
      f = linkedMean,
      s = function(x) sqrt(0.5 + abs(linkedMean(x)) / (2 * linkedSize)),
      predictors = linkedPredictors
    ),
    falling = list(
      n = 1000L,
      p = 10L,
      f = function(x) leiCandesCurve(x[, 1L]) * leiCandesCurve(x[, 2L]),
      s = function(x) sqrt(-log(x[, 1L]))
    ),
    steps = list(
      n = 250L,
      p = 7L,
      f = function(x) as.numeric(x[, 1L] > 0.5),
      s = function(x) 1 + (x[, 2L] > 0.5)
    ),
    # Pratola and others (2020), 4.1
    one = list(
      n = 500L,
      p = 1L,
      f = function(x) 4 * x[, 1L]^2,
      s = function(x) 0.2 * exp(2 * x[, 1L])
    ),
    # what replaces `both-5000` in a study that cuts its cost
    `both-2500` = weak(2500L)
  )
})

makeNoise <- function(design) {
  force(design)
  draw <- design$predictors
  if (is.null(draw)) {
    draw <- uniformPredictors
  }
  function(seed, rep, size) {
    withSeed(seed, {
      x <- draw(design$n + 1000L, design$p)
      f <- design$f(x)
      s <- design$s(x)
      y <- f + s * rnorm(length(f))
      fit <- seq_len(design$n)
      list(
        x = x[fit, , drop = FALSE],
        y = y[fit],
        xNew = x[-fit, , drop = FALSE],
        yNew = y[-fit],
        fNew = f[-fit],
        sNew = s[-fit]
      )
    })
  }
}

## ---------------------------------------------------------------- the list

# The two families of like settings, over each of which the errors and the log
# score are averaged.
noiseFamilies <- list(
  flat = c("flat-strong", "flat-weak", "flat-200", "nothing"),
  both = c("both", "both-200", "both-5000", "both-wide")
)

# The cost is in core-seconds of a default fit, and only orders the jobs.
noiseProblem <- function(
  label,
  make,
  rows,
  quick = 0L,
  full = 100L,
  timing = 1L,
  pilot = 25L
) {
  p <- problem("noise", make, quick, full, rows / 250)
  p$reps <- c(quick, full, timing, pilot)
  names(p$reps) <- noiseSizes
  p$label <- label
  p$rows <- rows
  p
}

# The settings that the pilot gave 200 data sets in a full study.
moreSets <- "flat-strong"

noiseProblems <- c(
  local({
    made <- lapply(names(noiseDesigns), function(name) {
      # the one that stands in for a longer one is not among the list's 14
      cut <- name == "both-2500"
      noiseProblem(
        name,
        makeNoise(noiseDesigns[[name]]),
        noiseDesigns[[name]]$n,
        if (name %in% c("flat-weak", "both", "tied", "falling")) 25L else 0L,
        full = if (name %in% moreSets) 200L else 100L,
        timing = if (cut) 0L else 1L,
        pilot = if (cut) 0L else 25L
      )
    })
    names(made) <- names(noiseDesigns)
    made
  }),
  realNoiseProblems()
)

realNoiseNames <- function() realNames(noiseProblems)

simulatedNoise <- function(cut = character()) {
  names <- setdiff(names(noiseProblems), c("both-2500", realNoiseNames()))
  if ("both-5000" %in% cut) {
    names[names == "both-5000"] <- "both-2500"
  }
  names
}

realNoise <- function(cut = character()) realSettings(cut, noiseProblems)
