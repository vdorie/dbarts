# The real sets of the noise list: the outcomes that noise-real.csv lets in and how
# each is read. The preparation, the splits and the copies kept are those of the
# count list's. run.R sources this file after counts-real.R.
#
# noise-real.csv has all 47 outcomes of the two collections:
#   collection, line, set, outcome  where it stands: `line` is its OpenML number
#   verdict, clause, reason  in or out, by which clause of the rule and why
#   unit, ends, kept, dropped  in words: the unit of the recorded outcome, its
#               ceiling or floor, what stays on one side of a split, and the
#               columns left out
#   name        how the report calls it
#   note        what the report says beside its results
#   rows, predictors, checksum  what the preparation leaves

noiseLines <- function() {
  utils::read.csv(
    file.path(harnessDir(), "noise-real.csv"),
    colClasses = c(note = "character", ends = "character"),
    na.strings = ""
  )
}

# An outcome as it was recorded and what each value stands for: half a unit to
# either side. Each gives the ends of a set's outcomes.
halfUnit <- function(unit) {
  force(unit)
  function(y, x) list(low = y - unit / 2, high = y + unit / 2)
}

# The log of a median value in whole hundreds of dollars. The file has every value
# of 500,000 or more as that or one more, and every one of under 15,000 as 14,999.
censusHomes <- function(y, x) {
  value <- exp(y)
  top <- value > 499999.5
  bottom <- value < 14999.5
  list(
    low = ifelse(bottom, -Inf, log(ifelse(top, 499950, value - 50))),
    high = ifelse(top, Inf, log(ifelse(bottom, 14950, value + 50)))
  )
}

# The log of votes over population, whose log is the predictor `pop`.
countyVotes <- function(y, x) {
  votes <- exp(y + x$pop)
  list(low = log(votes - 0.5) - x$pop, high = log(votes + 0.5) - x$pop)
}

# A set of the suite's `openml-<line>`: its outcome's column, the ends of what is
# recorded, the columns whose rows alike stay on one side of a split, "predictors"
# for all of them and "file" for all of the file's, and those left out.
openSet <- function(outcome, ends, kept = NULL, dropped = character()) {
  if (is.numeric(ends)) {
    ends <- halfUnit(ends)
  }
  list(outcome = outcome, ends = ends, kept = kept, dropped = dropped)
}

noiseRecipes <- list(
  `46954` = openSet("LC50", 0.001, "predictors"),
  `46917` = openSet(
    "ConcreteCompressiveStrength",
    0.01,
    words(paste(
      "Cement BlastFurnaceSlag FlyAsh Water Superplasticizer CoarseAggregate",
      "FineAggregate"
    ))
  ),
  `46904` = openSet(
    "scaled-sound-pressure",
    0.001,
    words(paste(
      "attack-angle chord-length free-stream-velocity",
      "suction-side-displacement-thickness"
    ))
  ),
  `46907` = openSet("price", 1, "predictors"),
  `46942` = openSet("SALE_PRC", 100),
  `46934` = openSet("LnMedianHouseValue", censusHomes),
  `46961` = openSet("critical_temp", 0.001, "predictors"),
  `46923` = openSet("price", 1, words("carat cut color clarity price")),
  `44974` = openSet("utime", 0.001, "id", c("id", "umem")),
  `44984` = openSet("wage", 0.01),
  `44989` = openSet(
    "price",
    1,
    words("lat long sqft_living sqft_lot yr_built")
  ),
  `44990` = openSet(
    "total",
    1,
    "file",
    words("hoa rent_amount property_tax fire_insurance")
  ),
  `45402` = openSet("ln_votes_pop", countyVotes)
)

# What prepareReal() takes, with the ends of the recorded outcomes.
readNoise <- function(line) {
  recipe <- noiseRecipes[[line]]
  d <- readArff(sourceFile(paste0("openml-", line), "data.arff"))
  y <- d[[recipe$outcome]]
  x <- d[setdiff(names(d), c(recipe$outcome, recipe$dropped))]
  alike <- if (identical(recipe$kept, "predictors")) {
    x
  } else if (identical(recipe$kept, "file")) {
    d
  } else {
    d[recipe$kept]
  }
  unit <- if (length(recipe$kept) > 0L) {
    do.call(paste, c(unname(as.list(alike)), sep = "|"))
  }
  c(realSet(x, y, unit = unit), recipe$ends(y, x))
}

prepareNoise <- function(d) {
  c(prepareReal(d, counts = FALSE), d[c("low", "high")])
}

noiseBook <- list(
  read = function(line) readNoise(line),
  prepare = prepareNoise,
  lines = noiseLines,
  name = "noise-real",
  files = c("noise-real.R", "counts-real.R", "problems.R", "sources.csv")
)

# At most so many rows train, and in a study that cuts its cost.
noiseTraining <- 5000L
cutNoiseTraining <- 2500L

makeRealNoise <- function(line, most) {
  force(c(line, most))
  function(seed, rep, size) {
    set <- preparedReal(line, noiseBook)
    rows <- withSeed(seed, splitReal(set, most))
    x <- set$x[rows$train, , drop = FALSE]
    list(
      x = x,
      y = set$y[rows$train],
      xNew = filledTest(x, set$x[rows$test, , drop = FALSE]),
      yNew = set$y[rows$test],
      low = set$low[rows$test],
      high = set$high[rows$test],
      sdTrain = sd(set$y[rows$train])
    )
  }
}

realNoiseProblem <- function(line, most = noiseTraining) {
  rows <- trainingRows(line$rows, most)
  p <- noiseProblem(
    line$name,
    makeRealNoise(line$line, most),
    rows,
    full = if (line$rows < 2500) 30L else 10L,
    timing = as.integer(most == noiseTraining),
    pilot = 0L
  )
  # each is a source of its own, and none is marked as the counts' are
  facts <- list(
    line = line$line,
    source = line$line,
    marked = FALSE,
    earlier = FALSE,
    note = line$note
  )
  c(
    p,
    facts,
    list(prepared = function() preparedReal(line$line, noiseBook))
  )
}

realNoiseProblems <- function() {
  lines <- noiseLines()
  lines <- lines[lines$verdict == "in", ]
  made <- lapply(seq_len(nrow(lines)), function(i) realNoiseProblem(lines[i, ]))
  names(made) <- paste0("real-", lines$line)
  large <- which(trainingRows(lines$rows) > cutNoiseTraining)
  cut <- lapply(large, function(i) {
    realNoiseProblem(lines[i, ], cutNoiseTraining)
  })
  names(cut) <- paste0("real2.5k-", lines$line[large])
  c(made, cut)
}
