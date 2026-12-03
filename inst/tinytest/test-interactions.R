# Interaction constraints: the
# interactions() surface and its fit-time validation, a constrained fit obeying
# max.order / forbid / groups, the per-forest BCF split, and the warm start's
# cut-back.
# The exactness and containment gates live in tests/cpp/test_interaction.cpp and
# test_state.cpp.

set.seed(11L)

# ---- the whole-tree walk over the flat getTrees representation ----------------

# maximum distinct predictors on any root-to-leaf path of one flat (pre-order,
# var = -1 marks a leaf) tree
pathMaxOrder <- function(vars) {
  i <- 0L
  rec <- function(ancestors) {
    i <<- i + 1L
    v <- vars[i]
    if (is.na(v) || v < 0) {
      return(length(ancestors))
    }
    a <- unique(c(ancestors, v))
    l <- rec(a)
    r <- rec(a)
    max(l, r)
  }
  rec(integer(0))
}
# does any path carry all of the given 1-based variable indices together?
pathHasAll <- function(vars, want) {
  i <- 0L
  bad <- FALSE
  rec <- function(ancestors) {
    i <<- i + 1L
    v <- vars[i]
    if (is.na(v) || v < 0) {
      if (all(want %in% ancestors)) {
        bad <<- TRUE
      }
      return(invisible())
    }
    a <- c(ancestors, v)
    rec(a)
    rec(a)
  }
  rec(integer(0))
  bad
}
# group a getTrees data.frame into one tree per (chain, sample, tree), using
# whichever of those columns the format carries (bart extract has all three,
# the BCF current-tree query only 'tree')
source(
  system.file("common", "splitTrees.R", package = "dbarts"),
  local = TRUE
)
worstOrder <- function(trees) {
  max(vapply(splitTrees(trees), function(k) pathMaxOrder(k$var), integer(1)))
}
anyCoOccur <- function(trees, want) {
  any(vapply(
    splitTrees(trees),
    function(k) pathHasAll(k$var, want),
    logical(1)
  ))
}

# an interactive signal so an unconstrained fit reaches for several variables
n <- 200L
x1 <- runif(n)
x2 <- runif(n)
x3 <- runif(n)
y <- ifelse(x1 > 0.5 & x2 > 0.5, 2, -1) + 0.7 * x3 + rnorm(n, 0, 0.3)
df <- data.frame(y, x1, x2, x3)

fitArgs <- list(
  n.trees = 25L,
  n.samples = 15L,
  n.burn = 40L,
  n.chains = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
doFitInteractions <- function(interactions = NULL) {
  do.call(
    bart,
    c(list(y ~ x1 + x2 + x3, df, interactions = interactions), fitArgs)
  )
}

# ---- unconstrained baseline actually uses multiple variables ------------------

expect_true(worstOrder(extract(doFitInteractions(), type = "trees")) >= 2L)

# ---- max.order caps the distinct predictors on every path ---------------------

fit1 <- doFitInteractions(dbarts::dbartsForests$interactions(max.order = 1))
expect_equal(worstOrder(extract(fit1, type = "trees")), 1L)

fit2 <- doFitInteractions(dbarts::dbartsForests$interactions(max.order = 2))
expect_true(worstOrder(extract(fit2, type = "trees")) <= 2L)

# ---- forbid bars a named pair from ever co-occurring --------------------------

fitF <- doFitInteractions(dbarts::dbartsForests$interactions(
  forbid = list(c("x1", "x2"))
))
expect_false(anyCoOccur(extract(fitF, type = "trees"), c(1L, 2L)))

# ---- groups: named columns co-occur only with their group-mates ---------------

fitG <- doFitInteractions(dbarts::dbartsForests$interactions(
  groups = list(c("x1", "x3"), "x2")
))
treesG <- extract(fitG, type = "trees")
expect_false(anyCoOccur(treesG, c(1L, 2L))) # different groups
expect_false(anyCoOccur(treesG, c(2L, 3L))) # different groups

# ---- fit-time validation (safe over fast) -------------------------------------

expect_error(dbarts::dbartsForests$interactions(), "at least one of")
expect_error(
  doFitInteractions(dbarts::dbartsForests$interactions(max.order = 0)),
  "max.order"
)
expect_error(
  doFitInteractions(dbarts::dbartsForests$interactions(max.order = -1L)),
  "max.order"
)
# a fractional max.order is refused, naming the argument, rather than
# silently truncated (coerceOrError's integer branch)
expect_error(
  doFitInteractions(dbarts::dbartsForests$interactions(max.order = 1.5)),
  "'max.order' must be a whole number; got '1.5'",
  fixed = TRUE
)
expect_error(
  doFitInteractions(dbarts::dbartsForests$interactions(
    forbid = list(c("x1", "nope"))
  )),
  "unrecognized variable name 'nope'"
)
expect_error(
  doFitInteractions(dbarts::dbartsForests$interactions(
    groups = list(character(0))
  )),
  "at least one column"
)
expect_error(
  doFitInteractions(dbarts::dbartsForests$interactions(forbid = list("x1"))),
  "two or more columns"
)
# a fractional forbid/groups entry is refused, naming the argument, rather
# than silently truncated (coerceOrError's integer branch); a whole-number
# double entry is accepted the same as an integer or name
expect_error(
  doFitInteractions(dbarts::dbartsForests$interactions(
    forbid = list(c(1.9, 2))
  )),
  "'forbid' must be a whole number; got 'c(1.9, 2)'",
  fixed = TRUE
)
expect_error(
  doFitInteractions(dbarts::dbartsForests$interactions(
    groups = list(c(1.9, 3), 2)
  )),
  "'groups' must be a whole number; got 'c(1.9, 3)'",
  fixed = TRUE
)
expect_silent(doFitInteractions(dbarts::dbartsForests$interactions(
  forbid = list(c(1, 2))
)))
expect_silent(doFitInteractions(dbarts::dbartsForests$interactions(
  groups = list(c(1, 3), 2)
)))

# ---- warm start: an unconstrained donor's order-2 trees seed a max.order = 1
#      fit cut back, and the sampler declines them as they stand --------------

donorArgs <- modifyList(fitArgs, list(keepSampler = TRUE, n.burn = 80L))
donor <- do.call(
  bart,
  c(list(y ~ x1 + x2 + x3, df, interactions = NULL), donorArgs)
)
expect_true(worstOrder(extract(donor, type = "trees")) > 1L)
warmed <- do.call(
  bart,
  c(
    list(
      y ~ x1 + x2 + x3,
      df,
      interactions = dbarts::dbartsForests$interactions(max.order = 1),
      warm.start = donor
    ),
    fitArgs
  )
)
expect_equal(worstOrder(extract(warmed, type = "trees")), 1L)
additive <- dbarts(
  y ~ x1 + x2 + x3,
  df,
  interactions = dbarts::dbartsForests$interactions(max.order = 1),
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  ),
  n.trees = fitArgs$n.trees
)
expect_identical(additive$installTrees(donor), FALSE)
expect_null(additive$installTrees(donor, forceUpdate = TRUE))
expect_equal(worstOrder(additive$getTrees()), 1L)
expect_true(any(additive$getTrees()$var > 0L))
rm(warmed, additive)

# ---- per-forest BCF: tau capped additive, mu free -----------------------------

p <- 4L
xb <- matrix(runif(n * p), n, p, dimnames = list(NULL, paste0("x", 1:p)))
z <- rbinom(n, 1L, 0.5)
tau <- ifelse(xb[, 1] > 0.5 & xb[, 2] > 0.5, 3, -1) # wants an x1*x2 interaction
yb <- 2 * sin(pi * xb[, 1]) + xb[, 3] + z * tau + rnorm(n, sd = 0.2)
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)
bc <- dbarts(
  xb,
  yb,
  forests = list(
    forest(interactions = dbarts::dbartsForests$interactions(max.order = 3)),
    forest(
      basis = ~ factor(z),
      n.trees = 30L,
      interactions = dbarts::dbartsForests$interactions(max.order = 1)
    )
  ),
  control = control,
  n.trees = 30L
)
invisible(bc$run(150L, 0L))
tauTrees <- bc$getTrees(
  forest = 2L,
  chainNums = 1L,
  treeNums = 1:30,
  current = TRUE
)
muTrees <- bc$getTrees(
  forest = 1L,
  chainNums = 1L,
  treeNums = 1:30,
  current = TRUE
)
expect_equal(worstOrder(tauTrees), 1L) # tau forest honors max.order = 1
expect_true(worstOrder(muTrees) >= 2L) # mu forest is unrestricted and uses more

# ---- warm-start refusal: a two-forest destination takes no warm start ------
# The transplant this arm was written for - an unrestricted donor tau splitting
# on x2 into a target whose moderators forbid that column - is unreachable: the
# forest count refuses the install ahead of any column check, on this route as
# on every other (test-multiforest-warmstart-refusal.R). The column-restriction
# rule the arm pinned is engine-side and stays covered at one forest
# (test-blocks.R) and in tests/cpp's own install-mask cases; what is pinned
# here is that the count fires first, so the fixture the two rules share is
# kept rather than dropped.
donorBC <- dbarts(
  xb,
  yb,
  forests = list(forest(), forest(basis = ~ factor(z), n.trees = 30L)),
  control = control,
  n.trees = 30L
)
invisible(donorBC$run(150L, 0L))
donorBC$storeState()
donorState <- donorBC$state

targetBC <- dbarts(
  xb,
  yb,
  forests = list(
    forest(),
    forest(basis = ~ factor(z), n.trees = 30L, vars = 1L)
  ),
  control = control,
  n.trees = 30L
)
# a raw .Call, not $installTrees(): the R5 method's own pre-check
# (refuseMultiForestWarmStart) raises a differently-worded refusal before
# ever reaching this bridge-level backstop, which is what is pinned here
expect_error(
  .Call(
    dbarts:::C_dbarts_bartcore_installForests,
    targetBC$getPointer(),
    donorState,
    NULL,
    NULL,
    TRUE,
    NULL
  ),
  "a multi-forest sampler \\(2 forests\\) has no tested warm start from a donor"
)

# ---- multinomial: the constraint holds on every category forest -----------
# The K category forests share the one constraint. The response wants an x1*x2
# interaction, so a forest that dropped it would grow order-2 trees.
yc <- factor(ifelse(x1 > 0.5 & x2 > 0.5, "a", ifelse(x3 > 0.5, "b", "c")))
mnControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 1L,
  updateState = FALSE
)
mnFree <- dbarts(
  cbind(x1, x2, x3),
  yc,
  family = "multinomial",
  control = mnControl,
  n.trees = 10L
)
invisible(mnFree$run(100L, 0L))
expect_true(worstOrder(mnFree$getTrees(current = TRUE)) >= 2L)

mnCapped <- dbarts(
  cbind(x1, x2, x3),
  yc,
  family = "multinomial",
  interactions = interactions(max.order = 1L),
  control = mnControl,
  n.trees = 10L
)
invisible(mnCapped$run(100L, 0L))
mnTrees <- mnCapped$getTrees(current = TRUE)
expect_identical(sort(unique(mnTrees$forest)), 1:3)
expect_equal(worstOrder(mnTrees), 1L)
invisible(mnCapped$growFromRoot())
expect_equal(worstOrder(mnCapped$getTrees(current = TRUE)), 1L)

# a state grown without the cap is declined, and leaves the sampler as it
# was; forced, it goes in with every tree collapsed into the cap
mnFree$storeState()
mnCapped$storeState()
mnBefore <- mnCapped$state
expect_identical(mnCapped$setState(mnFree$state), FALSE)
mnCapped$storeState()
expect_identical(mnCapped$state, mnBefore)
expect_null(mnCapped$setState(mnFree$state, forceUpdate = TRUE))
mnTrees <- mnCapped$getTrees(current = TRUE)
expect_equal(worstOrder(mnTrees), 1L)
expect_true(any(mnTrees$var > 0L))

# bart() takes the same constraint to the same engine
mnFit <- bart(
  cbind(x1, x2, x3),
  yc,
  family = "multinomial",
  interactions = interactions(forbid = list(c(1L, 2L))),
  n.trees = 10L,
  n.samples = 10L,
  n.burn = 50L,
  n.chains = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_false(anyCoOccur(extract(mnFit, type = "trees"), c(1L, 2L)))

# ---- setState holds a single forest to its constraint too -----------------
ssControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 1L,
  updateState = FALSE
)
ssFree <- dbarts(y ~ x1 + x2 + x3, df, control = ssControl, n.trees = 10L)
invisible(ssFree$run(100L, 0L))
expect_true(worstOrder(ssFree$getTrees(current = TRUE)) >= 2L)
ssFree$storeState()
ssCapped <- dbarts(
  y ~ x1 + x2 + x3,
  df,
  interactions = interactions(max.order = 1L),
  control = ssControl,
  n.trees = 10L
)
expect_identical(ssCapped$setState(ssFree$state), FALSE)
expect_null(ssCapped$setState(ssFree$state, forceUpdate = TRUE))
ssTrees <- ssCapped$getTrees(current = TRUE)
expect_equal(worstOrder(ssTrees), 1L)
expect_true(any(ssTrees$var > 0L))
