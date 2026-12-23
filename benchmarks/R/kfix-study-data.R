# The fixed-truth study of logistic BART's collapsed k-rescaling step: its
# data-generating mechanisms. Four covariate sets (IHDP at Hill's 747, IHDP's
# randomized 985 subsampled to 747, ACIC 2016 settings 31 and 25 at 1,000 of
# 4,802 rows) and three regimes of the controls' rate and signal. Each
# replication draws the latent surfaces mu0, mu1 once per set; every regime
# shares them, the subsample and the outcome uniforms (common random numbers),
# and maps them with mapSurfaces: standardized on the controls, then
# p = plogis(a eta + c), c setting the controls' mean p0 to the rate.
#
# IHDP takes Hill's (2011) response surface B (npci setting "A"), its treated
# surface shifted so the treated's mean latent effect is one control sd.
# ACIC 2016 takes the competition's mu0, mu1 for the setting, passed as a
# parameter list so that seeds past 100 are accepted.
#
# The sourcing script sources binary-study-common.R first (seedOf, withSeed,
# subsampleRows, mapSurfaces, ihdpData, acic2016Input) with DBARTS_BIS_DATA
# naming the data root (ihdp/ihdp.RData). For the subgroups it then takes
# mostDistinct, quartiles and subgroupsOf from binary-k-mixing-need.R with
# importFunctions.

kfixSets <- c(
  "ihdpIncomplete",
  "ihdpComplete",
  "acicComplete",
  "acicIncomplete"
)
kfixRegimes <- list(
  CS = c(a = 2.5, rate = 0.30), # common outcome, strong signal
  RM = c(a = 1.0, rate = 0.05), # rare outcome, moderate signal
  CM = c(a = 1.0, rate = 0.30) # common outcome, moderate signal
)
kfixCells <- as.vector(t(outer(kfixSets, names(kfixRegimes), paste, sep = ":")))
kfixAcicSetting <- c(acicComplete = 31L, acicIncomplete = 25L)

# Top-level functions taken from another harness by name, so that a source
# file's other top-level code does not run here.
importFunctions <- function(file, names) {
  for (e in parse(file, keep.source = FALSE)) {
    if (
      is.call(e) &&
        identical(e[[1L]], as.name("<-")) &&
        is.name(e[[2L]]) &&
        as.character(e[[2L]]) %in% names
    ) {
      eval(e, globalenv())
    }
  }
  missing <- names[!vapply(names, exists, logical(1L), envir = globalenv())]
  if (length(missing)) {
    stop("not found in ", file, ": ", toString(missing))
  }
  invisible(names)
}

# IHDP's randomized trial: the 985 children, Hill's 25 covariates, the
# continuous ones standardized over the 985.
ihdpRandomized <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) {
      return(cache)
    }
    e <- new.env()
    load(file.path(dataRoot(), "ihdp", "ihdp.RData"), envir = e)
    x <- e$ihdp[, names(ihdpData()$x)]
    for (name in names(x)) {
      if (is.numeric(x[[name]]) && length(unique(x[[name]])) > 2L) {
        x[[name]] <- (x[[name]] - mean(x[[name]])) / sd(x[[name]])
      }
    }
    rownames(x) <- NULL
    cache <<- list(x = x, z = as.integer(e$ihdp$treat))
    cache
  }
})

# npci's IHDP surfaces (settings A and B, offset 0.5, the treated surface
# shifted so the effect on the treated is 4 on the latent scale).
npciSurfaces <- function(x, z, setting, seed) {
  withSeed(seed, {
    x <- as.matrix(x)
    p <- ncol(x)
    if (setting == "B") {
      binary <- apply(x, 2L, function(col) length(unique(col)) == 2L)
      quad <- list()
      for (i in seq_len(p)) {
        if (!binary[i]) {
          quad[[length(quad) + 1L]] <- x[, i]^2
        }
        if (i < p) {
          for (j in seq.int(i + 1L, p)) {
            quad[[length(quad) + 1L]] <- x[, i] * x[, j]
          }
        }
      }
      xq <- cbind(x, do.call(cbind, quad))
      # aliased columns dropped, as npci's glm leaves them NA
      keep <- !is.na(lm.fit(cbind(1, xq), rep(0, nrow(xq)))$coefficients[-1L])
      xq <- xq[, keep, drop = FALSE]
      nq <- ncol(xq) - p
      probM <- max(1 - 2 / sqrt(p), 0.2)
      probM <- c(probM, 0.75 * (1 - probM), 0.25 * (1 - probM))
      probQ <- max(1 - 5^(1 - 1 / 8) / (p^(15 / 16)), 0.4)
      probQ <- c(probQ, 0.75 * (1 - probQ), 0.25 * (1 - probQ))
      bm0 <- sample(c(0, 1, 2), p + 1L, replace = TRUE, prob = probM)
      bm1 <- sample(c(0, 1, 2), p + 1L, replace = TRUE, prob = probM)
      bq0 <- sample(c(0, 0.5, 1), nq, replace = TRUE, prob = probQ)
      bq1 <- sample(c(0, 0.5, 1), nq, replace = TRUE, prob = probQ)
      xm <- cbind(1, xq)
      mu0 <- drop(xm %*% c(bm0, bq0))
      mu1 <- drop(xm %*% c(bm1, bq1))
    } else {
      probs <- max(1 - 2 / sqrt(p), 0.2)
      probs <- c(probs, rep(0.25 * (1 - probs), 4L))
      beta <- c(
        sample(seq(-1, 1, 0.25), 1L),
        sample(seq(0, 0.4, 0.1), p, replace = TRUE, prob = probs)
      )
      xm <- cbind(1, x)
      offset <- matrix(c(0, rep(0.5, p)), nrow(xm), p + 1L, byrow = TRUE)
      mu0 <- drop(exp((xm + offset) %*% beta))
      mu1 <- drop(xm %*% beta)
    }
    omega <- mean(mu1[z == 1L] - mu0[z == 1L]) - 4
    list(mu0 = mu0, mu1 = mu1 - omega)
  })
}

# One replication's covariates, assignment and latent surfaces for a set.
kfixBase <- function(set, r) {
  if (startsWith(set, "acic")) {
    setting <- kfixAcicSetting[[set]]
    d <- withSeed(
      1L,
      aciccomp2016::dgp_2016(
        acic2016Input(),
        as.list(aciccomp2016::parameters_2016[setting, ]),
        r
      )
    )
    rows <- subsampleRows(4802L, 1000L, seedOf("kfix-acic-sub", r))
    x <- acic2016Input()[rows, , drop = FALSE]
    rownames(x) <- NULL
    return(list(
      dataset = "acic",
      x = x,
      z = as.integer(d$z[rows]),
      mu0 = as.numeric(d$mu.0[rows]),
      mu1 = as.numeric(d$mu.1[rows]),
      lowE = mean(d$e[rows] < 1e-3),
      noComparison = NULL
    ))
  }
  if (set == "ihdpIncomplete") {
    h <- ihdpData()
    b <- list(x = h$x, z = h$z, noComparison = h$noComparison)
  } else {
    full <- ihdpRandomized()
    rows <- subsampleRows(985L, 747L, seedOf("kfix-rand-sub", r))
    x <- full$x[rows, ]
    rownames(x) <- NULL
    b <- list(x = x, z = full$z[rows], noComparison = NULL)
  }
  sf <- npciSurfaces(b$x, b$z, "A", seedOf("kfix-surface", set, r))
  treated <- b$z == 1L
  # Hill's shift replaced: the treated's mean latent effect, one control sd
  s0 <- sd(sf$mu0[!treated])
  mu1 <- sf$mu1 + mean(sf$mu0[treated] - sf$mu1[treated]) + s0
  c(
    list(dataset = "ihdp", mu0 = sf$mu0, mu1 = mu1, lowE = NA_real_),
    b
  )
}

# ACIC's spread factor: of the input's factors, the one whose largest level
# is the smallest share of the 4,802 rows (x_21, 53 percent), with its six
# largest levels there. The first factor, x_2, which subgroupsOf reads, is
# 98.5 percent one level. Fixed on the whole input, so every replication
# names the same groups.
acicSpreadFactor <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) {
      return(cache)
    }
    x <- acic2016Input()
    fac <- names(x)[vapply(
      x,
      function(c) is.factor(c) || is.character(c),
      logical(1L)
    )]
    top <- vapply(fac, function(f) max(table(x[[f]])) / nrow(x), 0)
    name <- fac[which.min(top)]
    lv <- sort(table(x[[name]]), decreasing = TRUE)
    cache <<- list(
      name = name,
      levels = names(lv)[seq_len(min(6L, length(lv)))]
    )
    cache
  }
})

# The k study's subgroupsOf, and on ACIC the spread factor's six levels, each
# kept where it has at least 5 units as subgroupsOf keeps its own.
kfixSubgroups <- function(base) {
  g <- subgroupsOf(base)
  if (identical(base$dataset, "acic")) {
    f <- acicSpreadFactor()
    extra <- lapply(f$levels, function(l) {
      s <- base$x[[f$name]] == l
      s & !is.na(s)
    })
    names(extra) <- paste0(f$name, "=", f$levels)
    g <- c(g, Filter(function(s) sum(s) >= 5L, extra))
  }
  g
}

# One cell's data set: covariates, assignment, outcome, the true
# probabilities and the cell's subgroups.
kfixCellData <- function(set, regime, r, base = kfixBase(set, r)) {
  par <- kfixRegimes[[regime]]
  p <- mapSurfaces(
    list(base$mu0, base$mu1),
    base$z == 0L,
    par[["a"]],
    par[["rate"]],
    "logistic"
  )
  n <- length(base$z)
  y <- withSeed(
    seedOf("kfix-y", set, r),
    as.integer(runif(n) < ifelse(base$z == 1L, p[[2L]], p[[1L]]))
  )
  inside <- function(v) v >= interiorRange[1L] & v <= interiorRange[2L]
  list(
    set = set,
    regime = regime,
    rep = as.integer(r),
    x = base$x,
    z = base$z,
    y = y,
    p0 = p[[1L]],
    p1 = p[[2L]],
    noComparison = base$noComparison,
    subgroups = kfixSubgroups(base),
    lowE = base$lowE,
    inBoth = mean(inside(p[[1L]]) & inside(p[[2L]]))
  )
}

# The truths alone over replications: interior shares, events and effects
# per cell, no fits.
kfixTruths <- function(reps) {
  rows <- list()
  for (r in reps) {
    for (set in kfixSets) {
      base <- kfixBase(set, r)
      for (regime in names(kfixRegimes)) {
        d <- kfixCellData(set, regime, r, base)
        rows[[length(rows) + 1L]] <- data.frame(
          cell = paste(set, regime, sep = ":"),
          rep = as.integer(r),
          n = length(d$y),
          treated = sum(d$z),
          events = sum(d$y),
          inBoth = d$inBoth,
          in0 = mean(d$p0 >= 0.01 & d$p0 <= 0.99),
          in1 = mean(d$p1 >= 0.01 & d$p1 <= 0.99),
          cate = mean(d$p1 - d$p0),
          lowE = d$lowE
        )
      }
    }
  }
  do.call(rbind, rows)
}
