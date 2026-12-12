# The per-draw mean the component vignette's compiled callback computes
# (vignette("dbarts-as-a-component"), recipe 7), from dbarts' own test
# callback of the same body: each draw's mean of the training fits, read from
# fit$callback, must be that draw's row mean of the same fit's yhat.train, in
# yhat.train's layout, at one chain and two, one thread and two, and with the
# chains combined or not. keepFits = TRUE is written so yhat.train comes back
# for the comparison (a callback fit defaults it FALSE). The pointer is built
# both ways a user builds one: with dbarts_makeFitCallbackPointer(), carrying a
# context, and shaped as RcppXPtrUtils::cppXPtr() builds it, with none.

testCallback <- function(kind) .Call(dbarts:::C_dbarts_testFitCallback, kind)

n <- 40L
set.seed(303, sample.kind = "Rejection")
x <- matrix(runif(n * 2L), n, 2L)
y <- x[, 1L] + rnorm(n, 0, 0.2)

# what the mean callback writes beside the mean: the value its context points
# to (42) or NaN without one, and whether the result's structSize was the
# header's
pointers <- list(
  mean = list(pointer = testCallback("mean"), context = 42),
  recorded = list(pointer = testCallback("recorded"), context = NaN),
  recorded.after = list(
    pointer = testCallback("recorded-after"),
    context = NaN
  ),
  recorded.unnamed = list(
    pointer = testCallback("recorded-unnamed"),
    context = NaN
  )
)
settings <- expand.grid(
  chains = 1:2,
  threads = 1:2,
  combineChains = c(TRUE, FALSE)
)
settings <- settings[settings$threads <= settings$chains, ]

for (pointerName in names(pointers)) {
  for (i in seq_len(nrow(settings))) {
    setting <- settings[i, ]
    info <- paste(
      pointerName,
      "chains",
      setting$chains,
      "threads",
      setting$threads,
      "combined",
      setting$combineChains
    )
    fit <- bart(
      x,
      y,
      n.chains = setting$chains,
      n.threads = setting$threads,
      combineChains = setting$combineChains,
      n.trees = 20L,
      n.burn = 20L,
      n.samples = 40L,
      keepFits = TRUE,
      callback = pointers[[pointerName]]$pointer,
      n.callback.values = 3L,
      seed = 17L,
      verbose = FALSE
    )
    drawAxes <- seq_len(length(dim(fit$yhat.train)) - 1L)
    values <- fit$callback
    expect_identical(
      dim(values),
      c(dim(fit$yhat.train)[drawAxes], 3L),
      info = info
    )
    # The tolerance covers summation order and nothing else: the callback
    # sums in a double, rowMeans in a long double. It still fails a slot
    # offset, a doubled chain or an off-by-one draw.
    means <- apply(fit$yhat.train, drawAxes, mean)
    if (length(drawAxes) == 1L) {
      expect_equal(values[, 1L], means, tolerance = 1e-12, info = info)
      expect_identical(
        values[, 2L],
        rep(pointers[[pointerName]]$context, nrow(values)),
        info = info
      )
      expect_identical(values[, 3L], rep(1, nrow(values)), info = info)
    } else {
      expect_equal(values[,, 1L], means, tolerance = 1e-12, info = info)
      expect_identical(
        values[,, 2L],
        array(pointers[[pointerName]]$context, dim(means)),
        info = info
      )
      expect_identical(values[,, 3L], array(1, dim(means)), info = info)
    }
  }
}
