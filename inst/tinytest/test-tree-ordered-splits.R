# A split on an ordered factor is read as one on an unordered factor is, by
# level name: getTrees() gives directions, one letter per level in level order,
# and a value counted from 1, so as.integer(x) <= value replays the split.
# plotTree labels it with the level. What the sampler stores stays counted from
# 0.

set.seed(5L, sample.kind = "Rejection")
n <- 200L
size <- factor(
  sample(c("small", "medium", "large", "huge"), n, replace = TRUE),
  levels = c("small", "medium", "large", "huge"),
  ordered = TRUE
)
color <- factor(sample(c("blue", "green", "red"), n, replace = TRUE))
z <- runif(n)
y <- 2 * as.integer(size) + 3 * (color == "red") + z + rnorm(n, 0, 0.3)
df <- data.frame(y = y, size = size, color = color, z = z)

fit <- dbarts::bart(
  y ~ size + color + z,
  df,
  n.trees = 25L,
  n.samples = 20L,
  n.burn = 30L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  seed = 12L,
  verbose = FALSE
)
trees <- dbarts::extract(fit, "trees")
sampler <- fit$fit
variableNames <- colnames(dbarts:::dataPredictors(sampler$data))
expect_true("directions" %in% names(trees))

# a tree's root holds every row, and the next row is its left child, so the
# rows the rule sends left are counted by the child
roots <- which(trees$var > 0L & trees$n == n)
rootOf <- function(name) roots[variableNames[trees$var[roots]] == name]
orderedRoots <- rootOf("size")
unorderedRoots <- rootOf("color")
expect_true(length(orderedRoots) > 0L)
expect_true(length(unorderedRoots) > 0L)

# the two kinds read alike: the levels the directions send left, by name
leftLevels <- function(row, levels) {
  levels[strsplit(trees$directions[row], "")[[1L]] == "L"]
}
for (row in orderedRoots) {
  expect_identical(nchar(trees$directions[row]), nlevels(size))
  expect_identical(
    leftLevels(row, levels(size)),
    levels(size)[seq_len(floor(trees$value[row]))]
  )
  # value counted from 1: as.integer(x) <= value replays the rule
  expect_identical(sum(as.integer(size) <= trees$value[row]), trees$n[row + 1L])
  expect_true(trees$value[row] %% 1 == 0.5)
}
for (row in unorderedRoots) {
  expect_identical(nchar(trees$directions[row]), nlevels(color))
  expect_true(is.na(trees$value[row]))
  sentLeft <- strsplit(trees$directions[row], "")[[1L]][as.integer(color)] ==
    "L"
  expect_identical(sum(sentLeft), trees$n[row + 1L])
}
# ordinal rules and leaves carry no directions
expect_true(all(is.na(trees$directions[trees$var < 0L])))
zRows <- which(trees$var > 0L & variableNames[pmax(trees$var, 1L)] == "z")
expect_true(all(is.na(trees$directions[zRows])))

# what the sampler stores counts from 0: the data's codes and the cut points,
# whose cut one below a rule's value is the rule's own
expect_identical(
  as.integer(dbarts:::dataPredictors(sampler$data)[, "size"]),
  as.integer(size) - 1L
)
cutPoints <- sampler$data@cutPoints[[match("size", variableNames)]]
expect_true(all((trees$value[orderedRoots] - 1) %in% cutPoints))

# the sampler's current trees, and one for new data, read the same way
current <- sampler$getTrees(current = TRUE)
currentRoots <- which(current$var > 0L & current$n == n)
currentOrdered <- currentRoots[
  variableNames[current$var[currentRoots]] == "size"
]
for (row in currentOrdered) {
  expect_identical(
    sum(as.integer(size) <= current$value[row]),
    current$n[row + 1L]
  )
}

# plotTree labels an ordered rule with the level it ends at, where an
# unordered one lists its levels. text() is the generic: its second and third
# arguments, here y and the label, arrive in '...'.
grDevices::pdf(NULL)
seen <- new.env()
seen$labels <- character(0L)
suppressMessages(trace(
  "text",
  where = asNamespace("graphics"),
  tracer = bquote({
    store <- .(seen)
    store$labels <- c(store$labels, as.character(list(...)[[2L]]))
  }),
  print = FALSE
))
plotted <- function(row) {
  seen$labels <- character(0L)
  sampler$plotTree(treeNum = trees$tree[row], sampleNum = trees$sample[row])
  seen$labels
}
row <- orderedRoots[1L]
expect_true(
  paste("size <=", levels(size)[floor(trees$value[row])]) %in% plotted(row)
)
row <- unorderedRoots[1L]
expect_true(
  paste0(
    "color in {",
    paste(leftLevels(row, levels(color)), collapse = ","),
    "}"
  ) %in%
    plotted(row)
)
invisible(dev.off())
suppressMessages(untrace("text", where = asNamespace("graphics")))

# where the ordered factor has missing values, the missing column keeps its
# meaning: the rows the rule sends left count the missing ones where it says
# "L" and leave them out where it says "R"
sizeNA <- size
sizeNA[sample(n, 20L)] <- NA
fitNA <- dbarts::bart(
  y ~ size,
  data.frame(y = ifelse(is.na(sizeNA), 0, y), size = sizeNA),
  n.trees = 5L,
  n.samples = 3L,
  n.burn = 20L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  seed = 1L,
  verbose = FALSE
)
treesNA <- dbarts::extract(fitNA, "trees")
rootsNA <- which(treesNA$var > 0L & treesNA$n == n)
expect_true(length(rootsNA) > 0L)
for (row in rootsNA) {
  observedLeft <- sum(as.integer(sizeNA) <= treesNA$value[row], na.rm = TRUE)
  expected <- observedLeft +
    if (treesNA$missing[row] == "L") sum(is.na(sizeNA)) else 0L
  expect_identical(expected, treesNA$n[row + 1L])
}
