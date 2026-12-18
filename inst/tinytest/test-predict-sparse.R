# predict() frame/sparse parity: a data.frame/sparse test set is coded against
# the training levels (validateXTest) and then RIDES TO THE ENGINE AS IT IS -
# predict and getTrees route its rows off the container's own storage, with no
# n x p materialization anywhere. Every assertion here is bitwise against the
# dense twin, which is the whole claim.

if (!requireNamespace("Matrix", quietly = TRUE)) {
  exit_file("Matrix not available")
}

set.seed(70L)
n <- 200L
x1.tr <- rnorm(n)
levels.g <- paste0("L", 1:4)
codes.tr <- sample.int(4L, n, replace = TRUE)
codes.tr[1L] <- 1L
g.tr <- factor(levels.g[codes.tr], levels = levels.g)
y.tr <- 0.3 * codes.tr + rnorm(n)
train <- data.frame(x1 = x1.tr, g = g.tr)

sampler <- dbarts(
  train,
  y.tr,
  sigest = 1.0,
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  ),
  n.trees = 20L
)
sampler$run(10L, 20L)

n.test <- 30L
x1.te <- rnorm(n.test)
codes.te <- sample.int(4L, n.test, replace = TRUE)
codes.te[1L] <- 1L # the first level appears explicitly in the sparse column
g.te <- factor(levels.g[codes.te], levels = levels.g)

# training columns are ordered x1, g; the sparse test frame lists them in the
# opposite order, so validateXTest's column-reorder path runs before the
# resulting container reaches the engine
test.dense <- data.frame(x1 = x1.te, g = g.te)
test.sparse <- data.frame(g = g.te)
test.sparse$g <- sparseFactor(g.te, reference = "L2")
test.sparse$x1 <- x1.te

pred.dense <- sampler$predict(test.dense)
pred.sparse <- sampler$predict(test.sparse)
expect_identical(pred.dense, pred.sparse)

# offsets carry through the resident path identically as well
offset.te <- rnorm(n.test)
pred.dense.off <- sampler$predict(test.dense, offset.te)
pred.sparse.off <- sampler$predict(test.sparse, offset.te)
expect_identical(pred.dense.off, pred.sparse.off)

# a sparse test column whose level TABLE differs from training's takes the
# recode arm instead of the identical-levels shortcut, and still predicts
# bitwise identically to the dense twin - stored codes and the implicit
# reference level both re-coded into training order
levels.rev <- rev(levels.g)
test.dense.rev <- data.frame(
  x1 = x1.te,
  g = factor(as.character(g.te), levels = levels.rev)
)
test.sparse.rev <- data.frame(x1 = x1.te)
test.sparse.rev$g <- sparseFactor(
  as.character(g.te),
  levels = levels.rev,
  reference = "L2"
)
expect_identical(sampler$predict(test.dense.rev), pred.dense)
expect_identical(sampler$predict(test.sparse.rev), pred.dense)
rm(levels.rev, test.dense.rev, test.sparse.rev)

# a plain dense matrix test set takes the frozen dense entry, untouched
x.mat <- dbarts:::dataPredictorMatrix(sampler$data)
# (the entry the package's own callers use for codes it made; a user's matrix
# of codes is refused by name on a design with a factor column, dec-B360)
expect_error(
  sampler$predict(x.mat[1:10L, , drop = FALSE]),
  "the predictor 'g' is a factor"
)
pred.mat <- dbarts:::withCodedPredictors(
  sampler$predict(x.mat[1:10L, , drop = FALSE])
)
expect_true(is.numeric(pred.mat))
expect_false(anyNA(pred.mat))

# predict.bart routes newdata through the same path; a mixed frame (dense +
# sparseFactor) predicts identically whichever way the factor column arrives
fit <- bart(
  train,
  y.tr,
  n.samples = 20L,
  n.burn = 10L,
  n.trees = 20L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
ev.dense <- predict(fit, test.dense)
ev.sparse <- predict(fit, test.sparse)
expect_identical(ev.dense, ev.sparse)

# getTrees' newdata takes the same coding boundary predict does, and routes
# off the same storage, so tree replay counts sparse and dense identically
trees.dense <- fit$fit$getTrees(1L, 1L, 1L, newdata = test.dense)
trees.sparse <- fit$fit$getTrees(1L, 1L, 1L, newdata = test.sparse)
expect_identical(trees.dense, trees.sparse)

# a test level absent from training errors identically for a sparse test
# column as it does for a dense one
unseenLabels <- c("L5", as.character(g.te[-1L]))
expect_error(
  sampler$predict(data.frame(x1 = x1.te, g = factor(unseenLabels))),
  pattern = "has a level not present in the training data: 'L5'"
)
test.unseen <- data.frame(x1 = x1.te)
test.unseen$g <- sparseFactor(
  unseenLabels,
  levels = c(levels.g, "L5"),
  reference = "L2"
)
expect_error(
  sampler$predict(test.unseen),
  pattern = "has a level not present in the training data: 'L5'"
)

# ---- a bare dgCMatrix test set against a numeric design ----
# validateXTest wraps it as an all-sparse container, so a numeric-only design
# (no factor levels to code against) predicts resident as well
set.seed(71L)
n.num <- 150L
x.num <- matrix(
  rnorm(n.num * 3L),
  n.num,
  3L,
  dimnames = list(NULL, c("a", "b", "c"))
)
y.num <- x.num[, 1L] - 0.5 * x.num[, 3L] + rnorm(n.num)
sampler.num <- dbarts(
  x.num,
  y.num,
  sigest = 1.0,
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  ),
  n.trees = 15L
)
sampler.num$run(10L, 15L)

n.sparse.test <- 40L
dense.entries <- matrix(0, n.sparse.test, 3L)
nonzero <- sample.int(n.sparse.test * 3L, 25L)
dense.entries[nonzero] <- rnorm(25L)
colnames(dense.entries) <- c("a", "b", "c")
sparse.test <- as(as(dense.entries, "CsparseMatrix"), "generalMatrix")
expect_identical(
  sampler.num$predict(sparse.test),
  sampler.num$predict(dense.entries)
)

# the bridge takes a bare dgCMatrix as the all-CSC container it is; the R
# surface wraps one before it gets there, so reach the entry point directly
expect_identical(
  .Call(
    dbarts:::C_dbarts_bartcore_predict,
    sampler.num$getPointer(),
    sparse.test,
    NULL,
    1L
  ),
  sampler.num$predict(dense.entries)
)

# an offset rides the resident path identically, and a zero-row test set
# reaches the same refusal a dense one does
offset.sparse <- rnorm(n.sparse.test)
expect_identical(
  sampler.num$predict(sparse.test, offset.sparse),
  sampler.num$predict(dense.entries, offset.sparse)
)
expect_error(
  sampler.num$predict(sparse.test[integer(0L), , drop = FALSE]),
  pattern = "requires rows"
)
expect_error(
  sampler.num$predict(dense.entries[integer(0L), , drop = FALSE]),
  pattern = "requires rows"
)

# ---- a leaf covariate cannot arrive sparse ----
# the linear leaf reads contiguous raw values for its designated column, which
# CSC storage does not serve; predict refuses it exactly as setTestPredictor
sampler.leaf <- dbarts(
  x.num,
  y.num,
  sigest = 1.0,
  leaf.prior = linear("a"),
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  ),
  n.trees = 15L
)
sampler.leaf$run(10L, 5L)
expect_error(
  sampler.leaf$predict(sparse.test),
  pattern = "leaf covariate column cannot be a sparse test column"
)

# ---- a pooled categorical column (K > 63) ----
# past 63 levels a rule's mask leaves the rule word for the per-tree pool, and
# the flat replay reads it through the side channel; a sparse test column of
# such a factor routes exactly as its dense twin
set.seed(72L)
n.pool <- 400L
levels.pool <- paste0("P", 1:70)
codes.pool <- c(1:70, sample.int(70L, n.pool - 70L, replace = TRUE))
g.pool <- factor(levels.pool[codes.pool], levels = levels.pool)
train.pool <- data.frame(x1 = rnorm(n.pool), g = g.pool)
y.pool <- 0.05 * codes.pool + rnorm(n.pool)
sampler.pool <- dbarts(
  train.pool,
  y.pool,
  sigest = 1.0,
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  ),
  n.trees = 20L
)
sampler.pool$run(20L, 20L)

n.pool.test <- 50L
codes.pool.te <- sample.int(70L, n.pool.test, replace = TRUE)
g.pool.te <- factor(levels.pool[codes.pool.te], levels = levels.pool)
test.pool.dense <- data.frame(x1 = rnorm(n.pool.test), g = g.pool.te)
test.pool.sparse <- data.frame(x1 = test.pool.dense$x1)
test.pool.sparse$g <- sparseFactor(g.pool.te, reference = "P7")
expect_identical(
  sampler.pool$predict(test.pool.sparse),
  sampler.pool$predict(test.pool.dense)
)
expect_identical(
  sampler.pool$getTrees(1L, 1L, newdata = test.pool.sparse),
  sampler.pool$getTrees(1L, 1L, newdata = test.pool.dense)
)

# ---- the heteroscedastic list(mean, variance) route ----
# s^2(x) replays the variance forest over the same rows; both channels of the
# returned pair must agree with the dense twin, attributes included
set.seed(73L)
fit.var <- bart(
  train,
  y.tr,
  n.samples = 15L,
  n.burn = 10L,
  n.trees = 20L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE,
  variance = varianceForest(n.trees = 10L)
)
pred.var.dense <- predict(fit.var, test.dense)
pred.var.sparse <- predict(fit.var, test.sparse)
expect_identical(pred.var.dense, pred.var.sparse)
expect_false(is.null(attr(pred.var.sparse, "s")))

# and through the sampler's own entry, where the pair is still a list
raw.var.dense <- fit.var$fit$predict(test.dense)
raw.var.sparse <- fit.var$fit$predict(test.sparse)
expect_identical(names(raw.var.sparse), c("mean", "variance"))
expect_identical(raw.var.dense, raw.var.sparse)

rm(
  sampler,
  sampler.num,
  sampler.leaf,
  sampler.pool,
  fit,
  fit.var,
  train,
  train.pool,
  test.pool.dense,
  test.pool.sparse,
  x.num,
  y.num,
  y.pool,
  n.num,
  n.pool,
  n.pool.test,
  n.sparse.test,
  codes.pool,
  codes.pool.te,
  levels.pool,
  g.pool,
  g.pool.te,
  dense.entries,
  nonzero,
  sparse.test,
  offset.sparse,
  pred.var.dense,
  pred.var.sparse,
  raw.var.dense,
  raw.var.sparse,
  test.dense,
  test.sparse,
  test.unseen,
  pred.dense,
  pred.sparse,
  pred.dense.off,
  pred.sparse.off,
  ev.dense,
  ev.sparse,
  x.mat,
  pred.mat,
  trees.dense,
  trees.sparse,
  x1.tr,
  x1.te,
  levels.g,
  codes.tr,
  codes.te,
  g.tr,
  g.te,
  y.tr,
  n,
  n.test,
  offset.te,
  unseenLabels
)

# ---- a sparse test column against a fit whose own column is dense ----
# a formula fit replays its terms over the test rows, so a sparse column the
# training design held dense is read as the dense frame it stands for, at
# every door: predict, bart(test = ), setTestPredictor and the sampler's
# predict
set.seed(74L)
n.mix <- 80L
dense.mix <- data.frame(
  x1 = rnorm(n.mix),
  x3 = ifelse(runif(n.mix) < 0.6, 0, rnorm(n.mix)),
  g = factor(sample(c("a", "b", "c"), n.mix, replace = TRUE))
)
y.mix <- dense.mix$x1 + as.integer(dense.mix$g) + rnorm(n.mix)
dense.mix$y <- y.mix
sparse.mix <- dense.mix[1:12, ]
sparse.mix$x3 <- as(sparse.mix$x3, "sparseVector")
sparse.mix$g <- sparseFactor(sparse.mix$g)
fitMix <- function(formula, test = NULL) {
  bart(
    formula,
    dense.mix,
    test = test,
    n.samples = 10L,
    n.burn = 10L,
    n.trees = 15L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    keepTrees = TRUE,
    verbose = FALSE
  )
}
fit.mix <- fitMix(y ~ x1 + x3 + g)
expect_identical(
  predict(fit.mix, sparse.mix),
  predict(fit.mix, dense.mix[1:12, ])
)
ng <- dense.mix[1:12, ]
ng$g <- sparseFactor(ng$g)
expect_identical(predict(fit.mix, ng), predict(fit.mix, dense.mix[1:12, ]))
expect_identical(
  fitMix(y ~ x1 + x3 + g, test = sparse.mix)$yhat.test,
  fitMix(y ~ x1 + x3 + g, test = dense.mix[1:12, ])$yhat.test
)
expect_identical(
  fit.mix$fit$predict(sparse.mix),
  fit.mix$fit$predict(dense.mix[1:12, ])
)
sampler.mix <- fit.mix$fit$copy(TRUE)
sampler.mix$setTestPredictor(sparse.mix)
viaSparse <- sampler.mix$data@x.test
sampler.mix$setTestPredictor(dense.mix[1:12, ])
expect_identical(viaSparse, sampler.mix$data@x.test)

# a data-dependent term rebuilds over the densified column with the training
# predvars
fit.poly <- fitMix(y ~ x1 + poly(x3, 2) + g)
expect_identical(
  predict(fit.poly, sparse.mix),
  predict(fit.poly, dense.mix[1:12, ])
)

# a fit from a numeric matrix reads a sparse column of a data-frame test the
# same way
x.mix <- as.matrix(dense.mix[c("x1", "x3")])
fit.xy <- bart(
  x.mix,
  y.mix,
  n.samples = 10L,
  n.burn = 10L,
  n.trees = 15L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 3L,
  keepTrees = TRUE,
  verbose = FALSE
)
frame.xy <- data.frame(x1 = dense.mix$x1[1:12])
frame.xy$x3 <- as(dense.mix$x3[1:12], "sparseVector")
expect_identical(
  predict(fit.xy, frame.xy),
  predict(fit.xy, as.data.frame(x.mix[1:12, ]))
)

# a fit made from a dgCMatrix holds its columns sparse, so a sparse frame is
# refused by what it accepts
fit.csc <- bart(
  as(as(x.mix, "CsparseMatrix"), "generalMatrix"),
  y.mix,
  n.samples = 10L,
  n.burn = 10L,
  n.trees = 15L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 3L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_error(
  predict(fit.csc, frame.xy),
  pattern = "a data-frame 'test' with sparse columns is read against a fit made from a data frame or a formula; give 'test' as a dgCMatrix, or its columns dense",
  fixed = TRUE
)

# a sparse-trained formula fit keeps its sparse test columns resident, and
# takes their dense twins
fit.sparseTrained <- bart(
  y ~ x1 + x3 + g,
  within(dense.mix, {
    x3 <- as(x3, "sparseVector")
    g <- sparseFactor(g)
  }),
  n.samples = 10L,
  n.burn = 10L,
  n.trees = 15L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 3L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_identical(
  predict(fit.sparseTrained, sparse.mix),
  predict(fit.sparseTrained, dense.mix[1:12, ])
)

rm(
  n.mix,
  dense.mix,
  y.mix,
  sparse.mix,
  fitMix,
  fit.mix,
  ng,
  sampler.mix,
  viaSparse,
  fit.poly,
  x.mix,
  fit.xy,
  frame.xy,
  fit.csc,
  fit.sparseTrained
)
