# survival curves of a hazard fit with several forests: the forests
# replay separately and recombine with the fit's glue, as predict does on the
# person-period rows, and a basis is one value per subject, repeated over its
# periods as the offset is.

suppressMessages(library(survival))

source(
  system.file("common", "captureWarnings.R", package = "dbarts"),
  local = TRUE
)

set.seed(20261110L)
n <- 40L
d <- data.frame(x = rnorm(n), z = rnorm(n), w = runif(n))
d$time <- sample(1:4, n, TRUE)
d$status <- rbinom(n, 1L, 0.7)
fitArgs <- list(
  family = "hazard",
  n.samples = 12L,
  n.burn = 6L,
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 8L,
  verbose = FALSE,
  keepTrees = TRUE
)
fit <- do.call(
  bart,
  c(list(Surv(time, status) ~ x + forest(basis = z), d), fitArgs)
)
K <- length(fit$periods)

# the curves of the expanded person-period rows, from predict's hazards
byPredict <- function(object, newdata, subjectBases = NULL, ...) {
  m <- nrow(newdata)
  rows <- newdata[rep(seq_len(m), times = K), , drop = FALSE]
  rows$period <- rep(seq_len(K), each = m)
  haz <- predict(
    object,
    rows,
    type = "ev",
    combineChains = FALSE,
    bases = if (!is.null(subjectBases)) rep(subjectBases, times = K),
    ...
  )
  haz <- array(haz, c(dim(haz)[1:2], m, K))
  out <- array(0, c(dim(haz)[1:2], K, m))
  for (k in seq_len(K)) {
    out[,, k, ] <- apply(1 - haz[,,, seq_len(k), drop = FALSE], 1:3, prod)
  }
  out
}

nd <- d[1:5, ]
# new subjects, the basis read from newdata
curves <- predict(fit, nd, type = "survival", combineChains = FALSE)
expect_equal(dim(curves), c(1L, 12L, K, 5L))
expect_equal(curves, byPredict(fit, nd), check.attributes = FALSE)
expect_equal(
  predict(fit, nd, type = "survival", times = 2, combineChains = FALSE),
  curves[,, 2L, , drop = FALSE]
)

# a value basis, one per subject
shifted <- nd$z + 1
expect_equal(
  predict(fit, nd, type = "survival", bases = shifted, combineChains = FALSE),
  byPredict(fit, nd, shifted),
  check.attributes = FALSE
)
expect_equal(
  predict(fit, nd, type = "survival", bases = list(NULL, shifted)),
  predict(fit, nd, type = "survival", bases = shifted)
)
expect_true(
  max(abs(
    predict(fit, nd, type = "survival", bases = shifted) -
      predict(fit, nd, type = "survival")
  )) >
    0
)

# a named basis is read from newdata
expect_equal(
  predict(fit, nd, type = "survival", bases = "w"),
  predict(fit, nd, type = "survival", bases = nd$w)
)

# the training subjects: their own bases, or others given
own <- extract(fit, type = "survival")
expect_equal(dim(own), c(12L, K, n))
expect_equal(
  predict(fit, type = "survival", bases = d$z),
  own,
  check.attributes = FALSE
)
expect_equal(
  predict(fit, type = "survival", bases = d$z + 1),
  predict(fit, d, type = "survival", bases = d$z + 1),
  check.attributes = FALSE
)

# a fit of two forests and no basis
plain <- do.call(
  bart,
  c(list(Surv(time, status) ~ forest(x) + forest(z), d), fitArgs)
)
expect_equal(dim(extract(plain, type = "survival")), c(12L, K, n))
expect_equal(
  predict(plain, nd, type = "survival", combineChains = FALSE),
  byPredict(plain, nd),
  check.attributes = FALSE
)

# a one-forest fit has no basis to take
one <- do.call(bart, c(list(Surv(time, status) ~ x, d), fitArgs))
expect_error(
  predict(one, nd, type = "survival", bases = nd$z),
  "only meaningful on an amplitude-coupled multi-forest fit"
)

# a factor or logical basis is resolved once: at newdata, given at newdata, and
# given at the training subjects, each equal to predict on the expanded rows
d$g <- factor(rep(c("a", "b"), length.out = n))
d$lg <- rep(c(TRUE, FALSE, FALSE), length.out = n)
nd <- d[1:6, ]
for (term in c("g", "lg")) {
  formula <- as.formula(
    paste0("Surv(time, status) ~ x + forest(basis = ", term, ")")
  )
  kind <- do.call(bart, c(list(formula, d), fitArgs))
  given <- rev(nd[[term]])
  expect_equal(
    predict(kind, nd, type = "survival", combineChains = FALSE),
    byPredict(kind, nd),
    check.attributes = FALSE,
    info = term
  )
  expect_equal(
    predict(kind, nd, type = "survival", bases = given, combineChains = FALSE),
    byPredict(kind, nd, given),
    check.attributes = FALSE,
    info = term
  )
  expect_equal(
    predict(kind, type = "survival", bases = rev(d[[term]])),
    predict(kind, d, type = "survival", bases = rev(d[[term]])),
    check.attributes = FALSE,
    info = term
  )
}

# two chains
twoChain <- do.call(
  bart,
  c(
    list(Surv(time, status) ~ x + forest(basis = z), d),
    modifyList(fitArgs, list(n.chains = 2L))
  )
)
curves <- predict(twoChain, nd, type = "survival", combineChains = FALSE)
expect_equal(dim(curves), c(2L, 12L, K, 6L))
expect_equal(curves, byPredict(twoChain, nd), check.attributes = FALSE)
expect_equal(
  predict(
    twoChain,
    nd,
    type = "survival",
    bases = nd$z + 1,
    combineChains = FALSE
  ),
  byPredict(twoChain, nd, nd$z + 1),
  check.attributes = FALSE
)

# pdbart and pd2bart average predict's curves with the variable set in every
# subject, which a basis may read, as it may a column named for the time axis
d$period <- runif(n, 1, 3)
grid <- expand.grid(x = c(-1, 1), z = c(-0.5, 0, 0.5))
# one chain's draws after another's, as predict gives them
drawsFirst <- function(fd) {
  if (length(dim(fd)) == 4L) {
    fd <- aperm(fd, c(2L, 1L, 3L, 4L))
    dim(fd) <- c(prod(dim(fd)[1:2]), dim(fd)[3:4])
  }
  fd
}
for (basis in c("w", "period", "x")) {
  for (n.chains in 1:2) {
    curves <- do.call(
      bart,
      c(
        list(
          reformulate(
            c("x", sprintf("forest(z, basis = %s)", basis)),
            quote(Surv(time, status))
          ),
          d
        ),
        modifyList(fitArgs, list(n.chains = n.chains, seed = 5L))
      )
    )
    for (rows in list(NULL, d[5:20, ])) {
      subjects <- if (is.null(rows)) d else rows
      averageAt <- function(set) {
        subjects[names(set)] <- set
        drawn <- predict(curves, subjects, type = "survival", times = c(0.5, 3))
        rowMeans(drawn, dims = 2L)
      }
      args <- list(curves, newdata = rows, times = c(0.5, 3), pl = FALSE)
      oneWay <- do.call(
        pdbart,
        c(args, list(xind = "x", levs = list(c(-1, 1))))
      )
      expect_equal(
        drawsFirst(oneWay$fd[[1L]]),
        simplify2array(lapply(c(-1, 1), function(x) averageAt(list(x = x)))),
        check.attributes = FALSE,
        info = basis
      )
      levs <- list(c(-1, 1), c(-0.5, 0, 0.5))
      twoWay <- do.call(
        pd2bart,
        c(args, list(xind = c("x", "z"), levs = levs))
      )
      expect_equal(
        drawsFirst(twoWay$fd),
        simplify2array(lapply(1:6, function(i) averageAt(grid[i, ]))),
        check.attributes = FALSE,
        info = basis
      )
    }
  }
}
d$period <- NULL

# survival at many times is that of each time by itself. A column 'period' that
# no basis reads is not used, as in predict, and one warning says so: it is gone
# before the rows are taken in pieces.
rowsSeen <- integer()
seen <- function(x) {
  rowsSeen <<- c(rowsSeen, length(x))
  x
}
dense <- c(0.5, seq(1, K, length.out = 30L), K + 1)
withPeriod <- transform(d, period = 1)
for (formula in c(
  Surv(time, status) ~ x + seen(z),
  Surv(time, status) ~ x + seen(z) + forest(z, basis = w)
)) {
  curves <- do.call(bart, c(list(formula, d), fitArgs))
  byHand <- simplify2array(lapply(c(-1, 1), function(value) {
    rows <- transform(d, x = value)
    drawn <- predict(curves, rows, type = "survival", times = dense)
    rowMeans(drawn, dims = 2L)
  }))
  args <- list(curves, xind = "x", levs = list(c(-1, 1)), times = dense)
  warned <- captureWarnings(
    observed <- do.call(pdbart, c(args, list(newdata = withPeriod, pl = FALSE)))
  )
  expect_equal(observed$fd[[1L]], byHand, check.attributes = FALSE)
  expect_identical(
    vapply(warned, conditionMessage, ""),
    paste0(
      "the column 'period' of 'newdata' is not used: type = \"survival\" ",
      "gives a curve for each row"
    )
  )
  frame <- suppressWarnings(dbarts:::pdbart.hazardFrame(
    curves,
    curves$fit,
    TRUE,
    withPeriod,
    NULL,
    NULL,
    "pdbart"
  ))
  expect_false("period" %in% names(frame$rows))

  # and no piece has more than 'bound' draws, of 12 at each time worked out
  setup <- list(
    fit = curves,
    sampler = curves$fit,
    isSampler = FALSE,
    hazard = TRUE,
    survival = TRUE,
    type = "survival",
    times = dense,
    frame = frame
  )
  grids <- list(list(keys = "x", values = list(c(-1, 1))))
  rowsSeen <- integer()
  drawsAt <- dbarts:::pdbart.fitDrawsAt(setup, grids, 4000)
  expect_equal(drawsAt, byHand, check.attributes = FALSE)
  # the term is worked out at each of the K periods
  expect_true(max(rowsSeen) / K * 12L * length(dense) <= 4000)
}

# a fit made with keepFits = FALSE replays its trees at the training subjects
# and at new ones as the fit that kept its fits does, its bases read from the
# sampler (dec-B743)
byKeepFits <- function(keep) {
  do.call(
    bart,
    c(
      list(Surv(time, status) ~ x + forest(basis = z), d),
      modifyList(fitArgs, list(keepFits = keep, seed = 4L))
    )
  )
}
keptFits <- byKeepFits(TRUE)
droppedFits <- byKeepFits(FALSE)
expect_identical(
  extract(droppedFits, type = "survival"),
  extract(keptFits, type = "survival")
)
expect_identical(
  predict(droppedFits, nd, type = "survival"),
  predict(keptFits, nd, type = "survival")
)
