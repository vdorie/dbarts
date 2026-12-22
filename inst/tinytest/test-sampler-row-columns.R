# A sampler's own per-row columns - the mask of the rows it keeps, each
# forest's basis and each forest's weight - are columns of its data's model
# frame. The mask goes where the data go: $setData(s$data) keeps it, and a
# creation door handed the data takes it as the creation mask.

set.seed(82)
n <- 60L
d <- data.frame(
  y = rnorm(n),
  w = rnorm(n),
  z = rnorm(n),
  t = rnorm(n),
  zt = rbinom(n, 1L, 0.5),
  cnt = rpois(n, 3),
  stringsAsFactors = FALSE
)
d$fz <- factor(ifelse(d$zt == 1, "t", "c"))
d$yo <- factor(
  sample(c("L", "M", "H"), n, TRUE),
  levels = c("L", "M", "H"),
  ordered = TRUE
)
mask <- rep(1, n)
mask[c(2L, 5L, 9L, 14L, 20L, 33L)] <- 0
ctl <- function(seed = 5L) {
  dbarts::dbartsControl(
    n.threads = 1L,
    n.chains = 1L,
    n.samples = 10L,
    n.burn = 5L,
    seed = seed,
    verbose = FALSE
  )
}
make <- function(f, ..., seed = 5L) {
  suppressWarnings(suppressMessages(dbarts::dbarts(
    f,
    d,
    control = ctl(seed),
    n.trees = 5L,
    ...
  )))
}
draws <- function(sampler) sampler$run(2L, 3L)$train
active <- function(sampler) dbarts:::dataActive(sampler$data)

# the mask is a column when one is in force and none otherwise
s <- make(y ~ w + z)
expect_false("(active)" %in% names(model.frame(s$data)))
s$setActiveRows(mask)
expect_identical(model.frame(s$data)[["(active)"]], mask)
expect_identical(active(s), mask)
s$setActiveRows(rep(1, n))
expect_null(active(s))
expect_false("(active)" %in% names(model.frame(s$data)))
s$setActiveRows(mask)
s$setActiveRows(NULL)
expect_null(active(s))

# a copy and a reload carry the mask, and the re-creation puts it into the
# engine: the same reload with the column taken out draws otherwise
s <- make(y ~ w + z)
s$setActiveRows(mask)
copied <- s$copy()
expect_identical(active(copied), mask)
file <- tempfile(fileext = ".rds")
s$storeState()
saveRDS(s, file)
reloaded <- readRDS(file)
unmasked <- readRDS(file)
unlink(file)
expect_identical(active(reloaded), mask)
dbarts:::dataActive(unmasked$dataHeld) <- NULL
expect_false(identical(
  reloaded$run(0L, 3L)$train,
  unmasked$run(0L, 3L)$train
))

# D1: $setData(s$data) keeps the mask, and draws as the data first and the
# mask after do; the scale is read over the rows the mask keeps where the
# call re-derives it
for (family in c("gaussian", "nbinom")) {
  for (rescale in c(FALSE, TRUE)) {
    info <- paste(family, rescale)
    fresh <- function() {
      if (family == "gaussian") {
        make(y ~ w + z)
      } else {
        make(cnt ~ w + z, family = "nbinom")
      }
    }
    kept <- fresh()
    kept$setActiveRows(mask)
    kept$setData(kept$data, updateScale = rescale)
    expect_identical(active(kept), mask, info = info)
    expect_identical(model.frame(kept$data)[["(active)"]], mask, info = info)
    after <- fresh()
    after$setData(after$data, updateScale = rescale)
    after$setActiveRows(mask, updateScale = rescale)
    expect_identical(draws(kept), draws(after), info = info)
  }
}
# data without a mask clear the one in force
s <- make(y ~ w + z)
s$setActiveRows(mask)
s$setData(dbarts::dbartsData(y ~ w + z, d))
expect_null(active(s))

# D2: the doors handed a masked sampler's data take its mask as the creation
# mask, and a sampler made from them starts with it
for (family in c("gaussian", "nbinom", "probit")) {
  build <- function() {
    switch(
      family,
      gaussian = make(y ~ w + z),
      nbinom = make(cnt ~ w + z, family = "nbinom"),
      probit = make(zt ~ w + z, family = "probit")
    )
  }
  s <- build()
  s$setActiveRows(mask)
  spec <- suppressWarnings(dbarts::dbartsSpec(
    s$data,
    control = ctl(),
    n.trees = 5L,
    family = family
  ))
  expect_identical(model.frame(spec$data)[["(active)"]], mask, info = family)
  made <- suppressWarnings(
    dbarts::dbarts(s$data, control = ctl(), n.trees = 5L, family = family)
  )
  expect_identical(active(made), mask, info = family)
  # as the mask given to dbartsSpec() is
  given <- suppressWarnings(dbarts::dbartsSpec(
    dbarts:::withoutMask(s$data),
    control = ctl(),
    n.trees = 5L,
    family = family,
    active = mask
  ))
  handed <- suppressWarnings(new(
    "dbartsSampler",
    given$control,
    given$model,
    given$data
  ))
  expect_identical(draws(made), draws(handed), info = family)
  # and another sampler handed the data, by $setData
  other <- build()
  other$setData(s$data)
  expect_identical(active(other), mask, info = family)
}
# the fitting doors record the rows they left out
s <- make(y ~ w + z)
s$setActiveRows(mask)
fit <- suppressWarnings(dbarts::bart(
  s$data,
  n.trees = 5L,
  n.samples = 10L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
))
expect_identical(fit$active, mask)
# and a sampler of data that carry none starts with none
expect_null(active(suppressWarnings(
  dbarts::dbarts(make(y ~ w + z)$data, control = ctl(), n.trees = 5L)
)))
# a copy is not a creation: it keeps the mask without reading the scale again
s <- make(cnt ~ w + z, family = "nbinom")
s$setActiveRows(mask)
expect_identical(active(s$copy()), mask)

# an ordinal sampler's data hold the categories as 1 to K, and every door
# reads them as they are
so <- make(yo ~ w + z, family = "ordinal")
fromData <- suppressMessages(
  dbarts::dbarts(
    so$data,
    control = ctl(),
    n.trees = 5L,
    family = "ordinal"
  )
)
expect_identical(
  model.response(model.frame(fromData$data)),
  model.response(model.frame(so$data))
)
expect_identical(draws(fromData), draws(make(yo ~ w + z, family = "ordinal")))
so$setData(so$data)
expect_identical(unname(model.response(model.frame(so$data))), d$yo)

# a forest's basis and weight are columns: a number or a factor, and the
# weights as given, each under the forest's label
numeric <- make(
  y ~ w + z,
  forests = list(forest(), forest(basis = t))
)
leveled <- make(
  y ~ w + z,
  forests = list(forest(), forest(basis = fz))
)
labels <- dbarts:::forestColumnLabels(numeric$model)
levelLabels <- dbarts:::forestColumnLabels(leveled$model)
frame <- model.frame(numeric$data)
expect_identical(frame[[paste0("(basis.", labels[[2L]], ")")]], d$t)
expect_false(paste0("(basis.", labels[[1L]], ")") %in% names(frame))
expect_identical(
  model.frame(leveled$data)[[paste0("(basis.", levelLabels[[2L]], ")")]],
  d$fz
)
# the engine's block is made from the column as it was made
for (sampler in list(numeric, leveled)) {
  block <- dbarts:::dataBases(sampler$data)
  expect_null(block[[1L]])
  expect_identical(block, dbarts:::dataBases(sampler$copy()$data))
}
expect_identical(
  unname(dbarts:::dataBases(leveled$data)[[2L]]),
  unname(cbind(1 - (d$fz == "t"), d$fz == "t") + 0)
)
# the setters write them
weights <- runif(n) + 0.5
numeric$setForestWeights(2L, weights)
expect_identical(
  model.frame(numeric$data)[[paste0("(forest.weights.", labels[[2L]], ")")]],
  weights
)
expect_null(dbarts:::dataForestWeights(numeric$data, labels[[1L]]))
swap <- rev(d$t)
numeric$setForestBasis(2L, swap)
expect_identical(
  model.frame(numeric$data)[[paste0("(basis.", labels[[2L]], ")")]],
  swap
)
expect_identical(
  as.vector(dbarts:::dataBases(numeric$data)[[2L]]),
  swap
)
other <- rev(as.character(d$fz))
leveled$setForestBasis(2L, factor(other, levels = c("c", "t")))
expect_identical(
  as.character(
    model.frame(leveled$data)[[paste0("(basis.", levelLabels[[2L]], ")")]]
  ),
  other
)
# a copy and a reload of a sampler with a weight and a swapped basis draw as
# the sampler itself does, which reads the columns at the re-creation
copied <- numeric$copy()
expect_identical(
  dbarts:::dataForestWeights(copied$data, labels[[2L]]),
  weights
)
expect_identical(
  dbarts:::dataBases(copied$data),
  dbarts:::dataBases(numeric$data)
)
# the weight is in the engine again: the copy and the reload of a sampler
# whose column was taken out first draw otherwise
bare <- numeric$copy()
dbarts:::dataForestWeights(bare$dataHeld, labels[[2L]]) <- NULL
expect_false(identical(
  numeric$copy()$run(0L, 3L)$train,
  bare$copy()$run(0L, 3L)$train
))
numeric$storeState()
bare$storeState()
file <- tempfile(fileext = ".rds")
saveRDS(numeric, file)
reloaded <- readRDS(file)
saveRDS(bare, file)
reloadedBare <- readRDS(file)
unlink(file)
expect_identical(
  dbarts:::dataForestWeights(reloaded$data, labels[[2L]]),
  weights
)
expect_false(identical(
  reloaded$run(0L, 3L)$train,
  reloadedBare$run(0L, 3L)$train
))
expect_error(numeric$setForestWeights(3L, weights), "out of range")
expect_identical(
  dbarts:::dataForestWeights(numeric$data, labels[[2L]]),
  weights
)
# the three kinds of column are shown by model.frame() with the rest
numeric$setActiveRows(mask)
expect_true(all(
  c(
    "(active)",
    paste0("(basis.", labels[[2L]], ")"),
    paste0("(forest.weights.", labels[[2L]], ")")
  ) %in%
    names(model.frame(numeric$data))
))

# a sampler made from a sampler's own data is not a creation: a prior draw
# and a copy leave the count center as the sampler records it, where the
# mask is read for a new sampler's
nb <- d
nb$cnt[mask == 0] <- nb$cnt[mask == 0] + 20L
maskedCount <- suppressWarnings(dbarts::dbarts(
  cnt ~ w + z,
  nb,
  control = ctl(),
  n.trees = 5L,
  family = "nbinom"
))
twin <- suppressWarnings(dbarts::dbarts(
  cnt ~ w + z,
  nb,
  control = ctl(),
  n.trees = 5L,
  family = "nbinom"
))
maskedCount$setActiveRows(mask)
set.seed(9)
fromMasked <- dbarts::samplePriorPredictive(
  maskedCount,
  n.samples = 5L,
  type = "ev",
  n.threads = 1L
)
set.seed(9)
fromTwin <- dbarts::samplePriorPredictive(
  twin,
  n.samples = 5L,
  type = "ev",
  n.threads = 1L
)
expect_identical(fromMasked, fromTwin)
expect_identical(
  maskedCount$copy()$data@response.range,
  maskedCount$data@response.range
)

# a creation reads the scale over the rows the mask keeps: a sampler made from
# the masked data records what one made on the kept rows does
made <- suppressWarnings(dbarts::dbarts(
  maskedCount$data,
  control = ctl(),
  n.trees = 5L,
  family = "nbinom"
))
onKept <- suppressWarnings(dbarts::dbarts(
  cnt ~ w + z,
  nb[mask == 1, ],
  control = ctl(),
  n.trees = 5L,
  family = "nbinom"
))
expect_identical(made$data@response.range, onKept$data@response.range)
expect_false(identical(made$data@response.range, twin$data@response.range))

# $setData(s$data) hands the mask to the engine for a linear leaf's
# standardization too
linear <- function() {
  suppressWarnings(dbarts::dbarts(
    y ~ w + z,
    d,
    control = ctl(),
    n.trees = 5L,
    leaf.prior = dbarts::dbartsPriors$linear("w")
  ))
}
kept <- linear()
kept$setActiveRows(mask)
kept$setData(kept$data, updateStandardization = TRUE)
after <- linear()
after$setData(after$data, updateStandardization = TRUE)
after$setActiveRows(mask, updateStandardization = TRUE)
expect_identical(draws(kept), draws(after))

# a fit of data with weights takes them again from its own data
weighted <- rep_len(c(2, 0, 1, 3), n)
first <- suppressWarnings(dbarts::bart(
  cnt ~ w + z,
  d,
  family = "nbinom",
  weights = weighted,
  n.trees = 5L,
  n.samples = 10L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 3L,
  keepTrees = TRUE,
  verbose = FALSE
))
second <- suppressWarnings(dbarts::bart(
  first$fit$data,
  family = "nbinom",
  n.trees = 5L,
  n.samples = 10L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 3L,
  keepTrees = TRUE,
  verbose = FALSE
))
expect_identical(first$yhat.train, second$yhat.train)

# the hurdle fit's positive part is cut to its rows' mask
hd <- d
hd$y <- ifelse(rbinom(n, 1L, 0.3) == 1L, 0, exp(rnorm(n)))
sh <- suppressWarnings(dbarts::dbarts(
  y ~ w + z,
  hd,
  control = ctl(),
  n.trees = 5L
))
sh$setActiveRows(mask)
hurdle <- suppressWarnings(suppressMessages(dbarts::bart(
  sh$data,
  family = "hurdle.lognormal",
  n.trees = 5L,
  n.samples = 10L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 3L,
  verbose = FALSE
)))
expect_identical(hurdle$positive$active, mask[hd$y > 0])

# xbart takes the mask as weights of 0, as data given those weights do
xb <- function(...) {
  suppressWarnings(suppressMessages(dbarts::xbart(
    ...,
    n.trees = 5L,
    n.reps = 2L,
    n.burn = c(5L, 5L),
    n.samples = 10L,
    n.threads = 1L,
    seed = 3L,
    k = 2
  )))
}
sx <- make(y ~ w + z)
sx$setActiveRows(mask)
byMask <- xb(sx$data)
byWeights <- xb(dbarts::dbartsData(y ~ w + z, d, weights = mask))
expect_identical(byMask, byWeights)
expect_false(identical(byMask, xb(make(y ~ w + z)$data)))
