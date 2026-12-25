# updatePredictorPerObservationJointly given a factor column: labels are matched to the column's
# levels by name, as setPredictor by column matches them; numbers are refused, in
# setPredictor's words.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

lv <- c(f = list(letters[1:4]), o = list(c("lo", "mid", "hi")))

makeData <- function(n, seed) {
  set.seed(seed)
  d <- data.frame(
    x1 = runif(n),
    f = factor(sample(lv$f, n, TRUE), levels = lv$f),
    o = factor(sample(lv$o, n, TRUE), levels = lv$o, ordered = TRUE)
  )
  d$y <- d$x1 + 2 * as.integer(d$f) + 3 * as.integer(d$o) + rnorm(n, sd = 0.3)
  d
}

# a sampler on formula, swept so its trees split on the factor columns (plain() has no split); `form` fixes the column order, so two samplers can hold f and o at
# different positions
makeSampler <- function(
  d,
  seed,
  trees = 20L,
  form = y ~ x1 + f + o,
  burn = 40L
) {
  ctl <- dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    verbose = FALSE
  )
  s <- dbarts::dbarts(form, d, control = ctl, seed = seed, n.trees = trees)
  if (burn > 0L) {
    invisible(s$run(burn, 1L))
  }
  s
}

plain <- function(d, seed, form = y ~ x1 + f + o) {
  makeSampler(d, seed, trees = 5L, form = form, burn = 0L)
}

# the position in the design of a column, and whether some tree splits on it
splitsOn <- function(s, name) {
  any(
    s$getTrees()$var == match(name, colnames(dbarts:::dataPredictors(s$data)))
  )
}

# what a sampler holds, byte for byte
snapshot <- function(s) {
  s$storeState()
  serialize(list(unclass(s$state), dbarts:::dataPredictors(s$data)), NULL)
}

# the next level of a column, as labels
nextLabels <- function(x, levels) {
  levels[(match(as.character(x), levels) %% length(levels)) + 1L]
}

# every sampler's column, level by level: rows installed hold the label given, the others what
# they held before
expectInstalled <- function(
  samplers,
  name,
  before,
  labels,
  levels,
  mask,
  info
) {
  for (i in seq_along(samplers)) {
    held <- levels[dbarts:::dataPredictors(samplers[[i]]$data)[, name] + 1L]
    want <- ifelse(mask, as.character(labels), before[[i]])
    expect_identical(held, want, info = paste(info, "sampler", i))
  }
}

heldLabels <- function(s, name, levels) {
  levels[dbarts:::dataPredictors(s$data)[, name] + 1L]
}

d <- makeData(200L, 1L)
n <- nrow(d)
set.seed(11)
newF <- sample(lv$f, n, TRUE)
newO <- sample(lv$o, n, TRUE)

kinds <- function(labels, levels, name) {
  ordered <- name == "o"
  list(
    "every level present" = factor(labels, levels = levels, ordered = ordered),
    "no row at the last level" = factor(
      ifelse(labels == levels[length(levels)], levels[1L], labels),
      levels = levels,
      ordered = ordered
    ),
    "levels declared in reverse" = factor(
      labels,
      levels = rev(levels),
      ordered = ordered
    ),
    "unused levels dropped" = droplevels(factor(
      ifelse(labels == levels[1L], levels[2L], labels),
      levels = levels,
      ordered = ordered
    )),
    "character" = labels,
    "sparseFactor" = dbarts::sparseFactor(factor(labels, levels = levels))
  )
}

# no warning from any accepted call
countWarn <- function(expr) {
  k <- 0L
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      k <<- k + 1L
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = k)
}

# ---- labels install at their own level, one sampler and several, f and o -----------------------
# Each case is read on the engine: a twin given the same labels through setPredictor "partial"
# (one sampler) or the same labels as a character vector (several, which a shared scan cannot
# take separately) must return the same mask and hold the same stored state and design, and its next draws must be
# the same, which they cannot be if the engine was handed other codes than the design holds.
forms <- list(y ~ x1 + f + o, y ~ o + f + x1, y ~ f + x1 + o)
makeSet <- function(k) {
  lapply(seq_len(k), function(i) makeSampler(d, 1L + i, form = forms[[i]]))
}
anyDeclined <- FALSE
for (name in c("f", "o")) {
  levels <- lv[[name]]
  labels <- if (name == "f") newF else newO
  for (kind in names(kinds(labels, levels, name))) {
    for (k in 1:3) {
      given <- kinds(labels, levels, name)[[kind]]
      wantLabels <- as.character(given)
      live <- makeSet(k)
      twin <- makeSet(k)
      info <- paste(name, kind, k, "samplers")
      expect_true(splitsOn(live[[1L]], name), info = info)

      before <- lapply(live, heldLabels, name, levels)
      r <- countWarn(updatePredictorPerObservationJointly(live, given, name))
      expect_equal(r$warnings, 0L, info = info)
      mask <- r$value
      expect_equal(length(mask), n, info = info)
      anyDeclined <- anyDeclined || !all(mask)
      expectInstalled(live, name, before, wantLabels, levels, mask, info)

      maskTwin <- if (k == 1L) {
        twin[[1L]]$setPredictor(given, name, forceUpdate = "partial")
      } else {
        updatePredictorPerObservationJointly(twin, wantLabels, name)
      }
      expect_identical(mask, maskTwin, info = info)
      for (i in seq_len(k)) {
        expect_identical(snapshot(live[[i]]), snapshot(twin[[i]]), info = info)
        expect_identical(
          live[[i]]$run(0L, 2L)$train,
          twin[[i]]$run(0L, 2L)$train,
          info = paste(info, "next draws, sampler", i)
        )
      }
    }
  }
}
expect_true(anyDeclined)

# ---- a copy and a reload of an updated sampler continue as the twin's does -------------------
for (name in c("f", "o")) {
  levels <- lv[[name]]
  given <- factor(
    if (name == "f") newF else newO,
    levels = rev(levels)
  )
  live <- makeSampler(d, 2L)
  twin <- makeSampler(d, 2L)
  updatePredictorPerObservationJointly(list(live), given, name)
  twin$setPredictor(given, name, forceUpdate = "partial")
  copyLive <- live$copy()
  copyTwin <- twin$copy()
  expect_identical(
    dbarts:::dataPredictors(copyLive$data)[, name],
    dbarts:::dataPredictors(twin$data)[, name],
    info = name
  )
  expect_identical(
    copyLive$run(0L, 2L)$train,
    copyTwin$run(0L, 2L)$train,
    info = paste(name, "copy")
  )
  live$storeState()
  twin$storeState()
  reloadLive <- reloadOf(live)
  reloadTwin <- reloadOf(twin)
  expect_identical(
    dbarts:::dataPredictors(reloadLive$data)[, name],
    dbarts:::dataPredictors(twin$data)[, name],
    info = name
  )
  expect_identical(
    reloadLive$run(0L, 2L)$train,
    reloadTwin$run(0L, 2L)$train,
    info = paste(name, "reload")
  )
}

# ---- identity with the column form, on a fixture where rows are declined --------------------
# the first row alone holds its level, and of 200 trees some part that level
# from the rest: the row may not leave their leaves empty
dSmall <- makeData(40L, 5L)
dSmall$f[dSmall$f == lv$f[4L]] <- lv$f[3L]
dSmall$f[1L] <- lv$f[4L]
declined <- 0L
for (seed in 1:6) {
  a <- makeSampler(dSmall, seed, trees = 200L, burn = 50L)
  b <- makeSampler(dSmall, seed, trees = 200L, burn = 50L)
  given <- factor(
    sample(lv$f, 40L, TRUE),
    levels = rev(lv$f)
  )
  given[1L] <- lv$f[1L]
  ma <- updatePredictorPerObservationJointly(list(a), given, "f")
  mb <- b$setPredictor(given, "f", forceUpdate = "partial")
  declined <- declined + sum(!ma)
  expect_identical(ma, mb)
  expect_identical(snapshot(a), snapshot(b))
  expect_identical(a$run(0L, 3L)$train, b$run(0L, 3L)$train)
}
expect_true(declined > 0L)

# ---- refusals leave every sampler as it was -------------------------------------------------
twinsOf <- function(seed) {
  list(
    makeSampler(d, seed),
    makeSampler(d, seed + 100L, form = y ~ o + f + x1)
  )
}
expectRefused <- function(given, name, message, info, make = twinsOf) {
  live <- make(7L)
  untouched <- make(7L)
  before <- lapply(live, snapshot)
  expect_error(
    updatePredictorPerObservationJointly(live, given, name),
    message,
    fixed = TRUE,
    info = info
  )
  for (i in seq_along(live)) {
    expect_identical(snapshot(live[[i]]), before[[i]], info = info)
    expect_identical(snapshot(untouched[[i]]), before[[i]], info = info)
    expect_identical(
      live[[i]]$run(0L, 3L)$train,
      untouched[[i]]$run(0L, 3L)$train,
      info = info
    )
  }
}

missingLabel <- newF
missingLabel[1L] <- NA
expectRefused(
  c(newF[-1L], "z"),
  "f",
  "column 'f' has label 'z' not among its training levels",
  "unknown label, character"
)
expectRefused(
  factor(c(newF[-1L], "z")),
  "f",
  "column 'f' has label 'z' not among its training levels",
  "unknown label, factor"
)
expectRefused(
  rep(c(TRUE, FALSE), n / 2L),
  "f",
  "column 'f' is categorical; give its values as a factor or character vector of its labels",
  "logical"
)
expectRefused(
  rep(c(TRUE, FALSE), n / 2L),
  "o",
  "column 'o' is categorical; give its values",
  "logical, ordered"
)

# ---- a missing label is a missing value, in a column that holds none too --------------------
# as a factor and as text, each row installed in every sampler or in none, the first row missing
# where it is
seenF <- function(s) {
  isTRUE(dbarts:::dataMissingSeen(s$data)[match(
    "f",
    colnames(dbarts:::dataPredictors(s$data))
  )])
}
for (given in list(factor(missingLabel, levels = lv$f), missingLabel)) {
  live <- twinsOf(7L)
  mask <- updatePredictorPerObservationJointly(live, given, "f")
  expect_true(sum(mask) > n / 2L)
  for (s in live) {
    expect_identical(heldLabels(s, "f", lv$f)[mask], as.character(given)[mask])
    expect_identical(seenF(s), mask[1L])
  }
}

# ---- only a sampler whose column has held no missing value draws its rules' sides -----------
# samplers 1 and 2 hold a missing value in f, sampler 3 holds none: where the missing row is
# installed the third alone draws, each rule on f taking a side from its own generator. The
# second's generator and sides are as they were, and the first's generator is where the scan
# order alone leaves it, as on a twin swept with labels that hold no missing value
dHole <- d
dHole$f[3L] <- NA
threeWithHole <- function(seed) {
  list(
    makeSampler(dHole, seed),
    makeSampler(dHole, seed + 1L, form = y ~ o + f + x1),
    makeSampler(d, seed + 2L, form = y ~ f + x1 + o)
  )
}
generatorOf <- function(s) {
  s$storeState()
  s$state[[1L]]$rng.state
}
sidesOnF <- function(s) {
  trees <- s$getTrees()
  trees$missing[
    trees$var == match("f", colnames(dbarts:::dataPredictors(s$data)))
  ]
}
found <- FALSE
for (seed in 7:40) {
  live <- threeWithHole(seed)
  before <- list(lapply(live, generatorOf), lapply(live, sidesOnF))
  mask <- updatePredictorPerObservationJointly(
    live,
    factor(missingLabel, levels = lv$f),
    "f"
  )
  if (mask[1L] && length(sidesOnF(live[[3L]])) > 0L) {
    found <- TRUE
    break
  }
}
expect_true(found)
expect_null(before[[2L]][[3L]])
expect_true(seenF(live[[3L]]))
expect_false(identical(generatorOf(live[[3L]]), before[[1L]][[3L]]))
expect_identical(generatorOf(live[[2L]]), before[[1L]][[2L]])
expect_identical(lapply(live[1:2], sidesOnF), before[[2L]][1:2])
scanned <- makeSampler(dHole, seed)
updatePredictorPerObservationJointly(
  list(scanned),
  factor(newF, levels = lv$f),
  "f"
)
expect_identical(generatorOf(live[[1L]]), generatorOf(scanned))
# the same labels with a missing value are taken when every sampler holds one
allHole <- list(
  plain(dHole, 8L),
  plain(dHole, 9L, form = y ~ o + f + x1),
  plain(dHole, 10L, form = y ~ f + x1 + o)
)
r <- updatePredictorPerObservationJointly(
  allHole,
  factor(missingLabel, levels = lv$f),
  "f"
)
expect_true(all(r))
for (s in allHole) {
  expect_true(is.na(dbarts:::dataPredictors(s$data)[1L, "f"]))
  expect_identical(heldLabels(s, "f", lv$f)[-1L], newF[-1L])
}

# ---- a column that holds a missing value takes labels with another --------------------------
sNA <- plain(dHole, 8L)
withMissing <- factor(newF, levels = lv$f)
withMissing[5L] <- NA
r <- updatePredictorPerObservationJointly(list(sNA), withMissing, "f")
expect_true(all(r))
expect_true(is.na(dbarts:::dataPredictors(sNA$data)[5L, "f"]))
expect_identical(heldLabels(sNA, "f", lv$f)[-5L], newF[-5L])

# ---- numbers are refused for a factor column, in setPredictor's words ------------------------
codes <- as.integer(factor(newF, levels = lv$f)) - 1L
withNA <- as.double(codes)
withNA[2L] <- NA
numberRefusal <- paste(
  "column 'f' is categorical; give its values as a factor or character vector",
  "of its labels, not numbers"
)
for (given in list(codes, as.double(codes), withNA, rep(4, n), rep(0.5, n))) {
  expectRefused(given, "f", numberRefusal, paste("numbers,", class(given)[1L]))
  expectRefused(
    given,
    "f",
    numberRefusal,
    "numbers, one sampler",
    make = function(seed) list(makeSampler(d, seed))
  )
}
expectRefused(
  rep(3, n),
  "o",
  "column 'o' is categorical; give its values as a factor or character vector of its labels, not numbers",
  "numbers, ordered"
)
# the column form says the same of a number
s <- plain(d, 9L)
expect_error(
  s$setPredictor(codes, "f"),
  numberRefusal,
  fixed = TRUE
)

# ---- numerals as labels ---------------------------------------------------------------------
dNum <- d
dNum$f <- factor(as.character(as.integer(d$f)), levels = as.character(1:4))
labelsNum <- as.character(sample(1:4, n, TRUE))
s <- plain(dNum, 10L)
r <- updatePredictorPerObservationJointly(list(s), labelsNum, "f")
expect_identical(heldLabels(s, "f", as.character(1:4)), labelsNum)
expectRefused(
  rep(1L, n),
  "f",
  "column 'f' is categorical; give its values as a factor or character vector of its labels, not numbers",
  "numerals as numbers",
  make = function(seed) list(plain(dNum, seed))
)

# ---- samplers that hold the column with different levels -----------------------------------
# one vector would be a different level in each, so neither labels nor numbers are taken
# (numbers are refused for a factor column on their own, but the tables are named first)
dRev <- d
dRev$f <- factor(as.character(d$f), levels = rev(lv$f))
dSub <- d
dSub$f <- droplevels(factor(ifelse(d$f == "d", "a", as.character(d$f))))
differing <- function(second, third = d) {
  list(
    plain(d, 12L),
    plain(second, 13L, form = y ~ o + f + x1),
    plain(third, 14L, form = y ~ f + x1 + o)
  )
}
refusedNothingTouched <- function(samplers, given, name, message, info) {
  snaps <- lapply(samplers, snapshot)
  expect_error(
    updatePredictorPerObservationJointly(samplers, given, name),
    message,
    fixed = TRUE,
    info = info
  )
  for (i in seq_along(samplers)) {
    expect_identical(snapshot(samplers[[i]]), snaps[[i]], info = info)
  }
}
tail2 <- paste0(
  "), so one value would be a different level in each; create them with the ",
  "same levels in the same order, or update them in separate calls, which ",
  "gives up the joint acceptance of each row"
)
codes <- as.integer(factor(newF, levels = lv$f)) - 1L
for (given in list(newF, factor(newF), codes, as.double(codes), rep(TRUE, n))) {
  refusedNothingTouched(
    differing(dRev),
    given,
    "f",
    paste0(
      "the samplers hold column 'f' with different levels (sampler 2 differs from sampler 1",
      tail2
    ),
    paste("reversed second,", class(given)[1L])
  )
  refusedNothingTouched(
    differing(d, dRev),
    given,
    "f",
    paste0(
      "the samplers hold column 'f' with different levels (sampler 3 differs from sampler 1",
      tail2
    ),
    paste("reversed third,", class(given)[1L])
  )
}
refusedNothingTouched(
  differing(dSub),
  newF,
  "f",
  "(sampler 2 differs from sampler 1",
  "a subset of the levels"
)
# the same table in every sampler takes labels
same <- differing(d, d)
r <- updatePredictorPerObservationJointly(same, newF, "f")
expect_true(all(r))
expect_identical(
  dbarts:::dataPredictors(same[[1L]]$data)[, "f"],
  dbarts:::dataPredictors(same[[3L]]$data)[, "f"]
)

# ---- a column held as a factor in one sampler and as a number in another --------------------
dNumF <- d
dNumF$f <- as.numeric(d$f)
a <- plain(d, 14L)
b <- plain(dNumF, 15L)
snapA <- snapshot(a)
snapB <- snapshot(b)
expect_error(
  updatePredictorPerObservationJointly(list(a, b), newF, "f"),
  "column 'f' is categorical in sampler 1 and not in sampler 2, so its labels cannot be installed in both; update them in separate calls",
  fixed = TRUE
)
expect_error(
  updatePredictorPerObservationJointly(list(b, a), newF, "f"),
  "column 'f' is categorical in sampler 2 and not in sampler 1",
  fixed = TRUE
)
expect_identical(snapshot(a), snapA)
expect_identical(snapshot(b), snapB)
expect_error(
  updatePredictorPerObservationJointly(list(a, b), codes, "f"),
  "column 'f' is categorical in sampler 1 and not in sampler 2, so numbers cannot be installed in both; update them in separate calls",
  fixed = TRUE
)
expect_identical(snapshot(a), snapA)
expect_identical(snapshot(b), snapB)

# ---- a one-column character matrix is refused as a matrix -----------------------------------
expectRefused(
  matrix(newF, ncol = 1L),
  "f",
  "column 'f' is categorical; give its values as a factor or character vector of its labels",
  "character matrix"
)

# ---- a numeric column takes numbers, and refuses labels -------------------------------------
s <- plain(d, 16L)
newX <- runif(n)
r <- updatePredictorPerObservationJointly(list(s), newX, "x1")
expect_identical(dbarts:::dataPredictors(s$data)[r, "x1"], newX[r])
r <- updatePredictorPerObservationJointly(list(s), as.character(newX), "x1")
expect_equal(dbarts:::dataPredictors(s$data)[r, "x1"], newX[r])
for (given in list(
  factor(newF),
  newF,
  dbarts::sparseFactor(factor(newF))
)) {
  s <- plain(d, 16L)
  snap <- snapshot(s)
  expect_error(
    updatePredictorPerObservationJointly(list(s), given, "x1"),
    "column 'x1' is numeric and cannot take labels; give its values as numbers, not labels",
    fixed = TRUE,
    info = class(given)[1L]
  )
  expect_identical(snapshot(s), snap)
}

# setPredictor by column, and "partial", refuse them the same way and are
# never read through the labels' codes; text of numerals is read as numbers
for (given in list(
  factor(newF),
  newF,
  dbarts::sparseFactor(factor(newF))
)) {
  for (force in list(FALSE, "partial")) {
    s <- plain(d, 16L)
    before <- dbarts:::dataPredictors(s$data)
    expect_error(
      s$setPredictor(given, "x1", forceUpdate = force),
      "column 'x1' is numeric and cannot take labels; give its values as numbers, not labels",
      fixed = TRUE,
      info = paste(class(given)[1L], force)
    )
    expect_identical(dbarts:::dataPredictors(s$data), before)
  }
}
s <- plain(d, 16L)
s$setPredictor(as.character(newX), "x1")
expect_equal(unname(dbarts:::dataPredictors(s$data)[, "x1"]), newX)
