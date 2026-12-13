# printTrees counts as getTrees does: the split variable from 1, as getTrees'
# var, and the live printer's cut number from 1, its place in the variable's
# cut points. The saved printer shows the cut's value.

set.seed(31L, sample.kind = "Rejection")
n <- 60L
x <- cbind(a = runif(n), b = runif(n), c = runif(n))
y <- 2 * x[, 2L] + rnorm(n, 0, 0.1)
sampler <- dbarts::dbarts(
  x,
  y,
  control = dbarts::dbartsControl(
    keepTrees = TRUE,
    n.samples = 3L,
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    verbose = FALSE
  ),
  n.trees = 1L
)
invisible(sampler$run(10L, 3L))

# the split variables of a printout, in its pre-order
printedVars <- function(lines) {
  as.integer(sub(".* var: ([0-9]+) .*", "\\1", lines[grepl(" var: ", lines)]))
}

saved <- sampler$getTrees(treeNums = 1L, sampleNums = 1L)
expect_true(any(saved$var > 0L))
printed <- capture.output(sampler$printTrees(treeNums = 1L, sampleNums = 1L))
expect_identical(printedVars(printed), saved$var[saved$var > 0L])
printed.values <- as.numeric(sub(
  ".*ORDRule: ([-0-9.e]+).*",
  "\\1",
  printed[grepl("ORDRule", printed)]
))
expect_equal(printed.values, saved$value[saved$var > 0L], tolerance = 1e-5)

# a sampler that keeps no trees prints its live ones
sampler <- dbarts::dbarts(
  x,
  y,
  control = dbarts::dbartsControl(
    n.samples = 3L,
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    verbose = FALSE
  ),
  n.trees = 1L
)
invisible(sampler$run(10L, 3L))
live <- sampler$getTrees(treeNums = 1L, current = TRUE)
expect_true(any(live$var > 0L))
printed.live <- capture.output(sampler$printTrees(treeNums = 1L))
expect_identical(printedVars(printed.live), live$var[live$var > 0L])
cut.number <- as.integer(sub(
  ".*ORDRule: \\(([0-9]+)\\)=.*",
  "\\1",
  printed.live[grepl("ORDRule", printed.live)]
))
cut.value <- as.numeric(sub(
  ".*ORDRule: \\([0-9]+\\)=([-0-9.e]+).*",
  "\\1",
  printed.live[grepl("ORDRule", printed.live)]
))
cut.points <- sampler$data@cutPoints[printedVars(printed.live)]
expect_identical(
  cut.number,
  mapply(
    function(cuts, value) which.min(abs(cuts - value)),
    cut.points,
    cut.value
  )
)

# an ordered factor's split prints its value counted from 1, as getTrees
# reports it, and its cut number from 1 as for any column
size <- factor(
  sample(c("small", "medium", "large", "huge"), n, replace = TRUE),
  levels = c("small", "medium", "large", "huge"),
  ordered = TRUE
)
yOrdered <- 2 * as.integer(size) + rnorm(n, 0, 0.2)
orderedData <- data.frame(y = yOrdered, size = size)
orderedSampler <- function(keepTrees) {
  sampler <- dbarts::dbarts(
    y ~ size,
    orderedData,
    control = dbarts::dbartsControl(
      keepTrees = keepTrees,
      n.samples = 3L,
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      verbose = FALSE
    ),
    n.trees = 1L
  )
  invisible(sampler$run(20L, 3L))
  sampler
}
printedOrdered <- function(lines) {
  as.numeric(sub(
    ".*ORDRule: (\\([0-9]+\\)=)?([-0-9.e]+).*",
    "\\2",
    lines[grepl("ORDRule", lines)]
  ))
}
sampler <- orderedSampler(TRUE)
saved <- sampler$getTrees(treeNums = 1L, sampleNums = 1L)
expect_true(any(saved$var > 0L))
expect_equal(
  printedOrdered(capture.output(sampler$printTrees(
    treeNums = 1L,
    sampleNums = 1L
  ))),
  saved$value[saved$var > 0L],
  tolerance = 1e-5
)
sampler <- orderedSampler(FALSE)
live <- sampler$getTrees(treeNums = 1L, current = TRUE)
expect_true(any(live$var > 0L))
printed.live <- capture.output(sampler$printTrees(treeNums = 1L))
expect_equal(
  printedOrdered(printed.live),
  live$value[live$var > 0L],
  tolerance = 1e-5
)
# the cut number from 1: the value less 1.5 is the cut's place less 1
expect_equal(
  as.integer(sub(
    ".*ORDRule: \\(([0-9]+)\\)=.*",
    "\\1",
    printed.live[grepl("ORDRule", printed.live)]
  )),
  as.integer(live$value[live$var > 0L] - 0.5)
)
