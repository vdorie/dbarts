# A setting a caller wrote on a control, in the dbartsControl() call or by
# assigning the slot afterwards, is honored by bart(), an edit to the value a
# fresh control holds included. dbartsControl() marks each setting bart() also
# takes flat that its caller left out; an assignment replaces the mark, and a
# sampler's own control carries none.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(31)
n <- 40L
x <- cbind(a = runif(n), b = runif(n))
y <- x[, "a"] + rnorm(n, 0, 0.2)
times <- rexp(n, exp(x[, "a"] - 0.5))
status <- rbinom(n, 1L, 0.8)

# the slots of a control that carry the unwritten mark
marked <- function(control) {
  names <- methods::slotNames(control)
  names[vapply(
    names,
    function(name) {
      !is.null(attr(methods::slot(control, name), "dbarts.unwritten"))
    },
    NA
  )]
}
fit <- function(control, ...) {
  dbarts::bart(
    x,
    y,
    n.trees = 5L,
    n.samples = 6L,
    seed = 5L,
    keepSampler = TRUE,
    control = control,
    ...
  )
}
# the lines a call prints, its value not among them
lines <- function(expr) length(utils::capture.output(invisible(expr)))
oneChain <- function() dbarts::dbartsControl(n.chains = 1L, n.threads = 1L)

# ---- the marks on a fresh control ----

fresh <- oneChain()
# the settings whose bart() default is not the control's, less those written
expect_identical(
  sort(marked(dbarts::dbartsControl())),
  sort(c("verbose", "keepFits", "keepTrees", "n.burn", "n.threads"))
)
expect_identical(
  sort(marked(fresh)),
  sort(c("verbose", "keepFits", "keepTrees", "n.burn"))
)
# every other setting bart() also takes flat has one default in both, so the
# control's unmarked slot gives bart() what its own default would; n.samples,
# NA on a control, states nothing
flatSettings <- setdiff(
  intersect(
    names(formals(dbarts::bart)),
    names(formals(dbarts::dbartsControl))
  ),
  c("...", "n.trees", "n.cuts", "useQuantiles")
)
unmarkedSettings <- setdiff(
  flatSettings,
  c(marked(dbarts::dbartsControl()), "n.samples")
)
expect_true(length(unmarkedSettings) > 0L)
expect_identical(
  formals(dbarts::bart)[unmarkedSettings],
  formals(dbarts::dbartsControl)[unmarkedSettings]
)
expect_true(is.na(dbarts::dbartsControl()@n.samples))
expect_false("n.burn" %in% marked(dbarts::dbartsControl(n.burn = 200L)))
# a marked slot reads as its value
expect_identical(if (fresh@keepTrees) "kept" else "none", "none")
expect_identical(fresh@n.burn + 1L, structure(201L, dbarts.unwritten = 200L))
expect_true(fresh@n.burn == 200L)
expect_identical(as.vector(fresh@n.burn), 200L)

# ---- an edit to the fresh value is honored ----

untouched <- oneChain()
edited <- untouched
edited@n.burn <- 200L
expect_false("n.burn" %in% marked(edited))
expect_identical(fit(untouched, verbose = FALSE)$fit$control@n.burn, 500L)
expect_identical(fit(edited, verbose = FALSE)$fit$control@n.burn, 200L)
# the edited control draws as the same count written flat
expect_identical(
  fit(edited, verbose = FALSE)$yhat.train,
  fit(untouched, verbose = FALSE, n.burn = 200L)$yhat.train
)
expect_false(identical(
  fit(edited, verbose = FALSE)$yhat.train,
  fit(untouched, verbose = FALSE)$yhat.train
))
# an edit computed from the slot keeps the mark but not its value
doubled <- untouched
doubled@n.burn <- doubled@n.burn * 2L
expect_identical(fit(doubled, verbose = FALSE)$fit$control@n.burn, 400L)

quiet <- untouched
quiet@verbose <- FALSE
expect_identical(lines(fit(quiet)), 0L)
expect_true(lines(suppressMessages(fit(untouched))) > 0L)

# keepTrees on a hazard fit: left out, the family keeps them; edited to FALSE,
# none are kept
hazardFit <- function(control) {
  dbarts::bart(
    x,
    cbind(times, status),
    family = "hazard",
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 4L,
    verbose = FALSE,
    keepSampler = TRUE,
    control = control
  )
}
noTrees <- untouched
noTrees@keepTrees <- FALSE
expect_true(hazardFit(untouched)$fit$control@keepTrees)
expect_false(hazardFit(noTrees)$fit$control@keepTrees)

# keepFits beside a callback: left out, bart() keeps none; edited to TRUE, kept.
# The callback is never fired: the sampler is returned unrun.
callback <- .Call(dbarts:::C_dbarts_testFitCallback, "mean")
withFits <- untouched
withFits@keepFits <- TRUE
callbackSampler <- function(control) {
  dbarts::bart(
    x,
    y,
    n.trees = 5L,
    verbose = FALSE,
    callback = callback,
    n.callback.values = 3L,
    samplerOnly = TRUE,
    control = control
  )
}
expect_false(callbackSampler(untouched)$control@keepFits)
expect_true(callbackSampler(withFits)$control@keepFits)

# ---- a saved control keeps its marks and its edits ----

reloaded <- reloadOf(quiet)
expect_identical(marked(reloaded), marked(quiet))
expect_identical(lines(fit(reloaded)), 0L)
expect_identical(fit(reloaded)$fit$control@n.burn, 500L)

# ---- a sampler's own control carries no marks ----

sampler <- dbarts::dbarts(x, y, n.trees = 5L, control = oneChain())
expect_identical(marked(sampler$control), character())
sampler$setControl(oneChain())
expect_identical(marked(sampler$control), character())
expect_identical(
  marked(fit(untouched, verbose = FALSE)$fit$control),
  character()
)
