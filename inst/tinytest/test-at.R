# at(): test rows stated as other rows with some variables changed. Each result
# is held to the one for the rows built by hand, value for value, or to rounding
# where at() has several settings (atRounding).

source(system.file("common", "atRows.R", package = "dbarts"), local = TRUE)
source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

fitArgs <- list(
  n.samples = 5L,
  n.burn = 2L,
  n.trees = 5L,
  n.chains = 2L,
  n.threads = 1L,
  verbose = FALSE,
  keepTrees = TRUE,
  seed = 11L
)
fitBart <- function(...) {
  suppressMessages(do.call(bart, c(list(...), fitArgs)))
}

set.seed(4401L)
n <- 40L
d <- data.frame(
  x = runif(n),
  z = rbinom(n, 1L, 0.5),
  g = factor(sample(c("a", "b", "c"), n, TRUE)),
  h = factor(
    sample(c("lo", "mid", "hi"), n, TRUE),
    levels = c("lo", "mid", "hi"),
    ordered = TRUE
  ),
  # eighths, whose sums are exact
  o = round(8 * rnorm(n)) / 8,
  w = runif(n, 0.5, 2),
  l = rnorm(n) > 0,
  s = sample(c("u", "v"), n, TRUE),
  two = factor(sample(c("a", "b"), n, TRUE)),
  id = sample(c("p", "q", "r"), n, TRUE),
  unread = rnorm(n)
)
d$y <- d$x + d$z * (d$g == "a") + rnorm(n, 0, 0.3)
d$b <- as.integer(d$y > median(d$y))
d$count <- rpois(n, exp(d$x))
d$cat <- factor(sample(c("r", "s", "t"), n, TRUE))
d$ord <- factor(d$cat, ordered = TRUE)
d$semi <- ifelse(d$b == 1L, exp(d$y), 0)
d$time <- rexp(n) + 0.1
d$status <- rbinom(n, 1L, 0.8)
d$trials <- 5L
d$k <- rbinom(n, 5L, 0.4)

z0 <- function(r) transform(r, z = 0)
z1 <- function(r) transform(r, z = 1)
both <- stackSettings(d, z0, z1)

# --- the object ---------------------------------------------------------------
expect_inherits(at(z = 1), "dbartsAt")
expect_stdout(
  print(at(z = list(0, 1), x = x + 1)),
  "at(z = list(0, 1), x = x + 1)",
  fixed = TRUE
)
expect_stdout(
  print(at(z = 1, data = d[1:3, ])),
  "at(z = 1, data = <3 rows>)",
  fixed = TRUE
)
expect_error(at(), "at() sets no variable", fixed = TRUE)
expect_error(at(1 - z), "needs the name of the variable it sets")
expect_error(at(z = 1, z = 2), "at() sets 'z' twice", fixed = TRUE)
expect_error(at(z = ), "at() has no value for 'z'", fixed = TRUE)
expect_error(at(z = 1, data = at(z = 1)), "not another at()", fixed = TRUE)
# 'data' is matched by its whole name alone
expect_identical(names(at(d = 1)$exprs), "d")
# a program's own expression
expect_identical(
  do.call(at, list(z = quote(1 - z)))$exprs,
  at(z = 1 - z)$exprs
)

# --- shapes and labels --------------------------------------------------------
fit <- fitBart(y ~ x + z + g + h, data = d)
p <- predict(fit, at(z = list(0, 1)))
expect_identical(dim(p), c(10L, n, 2L))
expect_identical(dimnames(p), list(NULL, as.character(seq_len(n)), c("0", "1")))
expect_true(sameAsStacked(p, predict(fit, both), tolerance = atRounding))
one <- predict(fit, at(z = 1 - z))
expect_identical(dim(one), c(10L, n, 1L))
expect_identical(dimnames(one)[[3L]], "z = 1 - z")
expect_true(sameAsStacked(one, predict(fit, transform(d, z = 1 - z))))
split <- predict(fit, at(z = list(0, 1)), combineChains = FALSE)
expect_true(sameAsStacked(
  split,
  predict(fit, both, combineChains = FALSE),
  tolerance = atRounding
))
band <- predict(fit, at(z = list(0, 1)), ci.level = 0.9)
expect_identical(dim(band), c(n, 3L, 2L))
expect_true(sameAsStacked(
  band,
  predict(fit, both, ci.level = 0.9),
  1L,
  tolerance = atRounding
))
expect_identical(
  dimnames(predict(fit, at(z = list(off = 0, on = 1, 0.5))))[[3L]],
  c("off", "on", "0.5")
)
# the first list runs fastest
crossed <- predict(fit, at(x = list(0.2, 0.8), z = list(0, 1, 2)))
expect_identical(
  dimnames(crossed)[[3L]],
  paste0("x = ", rep(c("0.2", "0.8"), 3L), ", z = ", rep(0:2, each = 2L))
)
settings <- expand.grid(x = c(0.2, 0.8), z = 0:2)
byHand <- do.call(
  rbind,
  lapply(seq_len(6L), function(i) {
    transform(d, x = settings$x[i], z = settings$z[i])
  })
)
expect_true(sameAsStacked(
  crossed,
  predict(fit, byHand),
  tolerance = atRounding
))
# the rows keep their own names
named <- d
rownames(named) <- paste0("row", seq_len(n))
namedFit <- fitBart(y ~ x + z, data = named, subset = quote(x > 0.3))
expect_identical(
  dimnames(predict(namedFit, at(z = 1)))[[2L]],
  rownames(named)[named$x > 0.3]
)
expect_true(sameAsStacked(
  predict(namedFit, at(z = 1)),
  predict(namedFit, z1(named[named$x > 0.3, ]))
))

# --- kinds of predictor -------------------------------------------------------
allKinds <- fitBart(y ~ x + z + g + h + l + s, data = d)
indicators <- fitBart(
  y ~ x + z + g + h + l + s,
  data = d,
  factors = "indicators"
)
for (f in list(allKinds, indicators)) {
  expect_true(sameAsStacked(
    predict(f, at(g = list("c", "a"))),
    predict(
      f,
      stackSettings(
        d,
        function(r) transform(r, g = factor("c", levels(g))),
        function(r) transform(r, g = factor("a", levels(g)))
      )
    ),
    tolerance = atRounding
  ))
  expect_true(sameAsStacked(
    predict(f, at(h = "hi", l = !l, s = ifelse(s == "u", "v", "u"))),
    predict(
      f,
      transform(
        d,
        h = factor("hi", levels(h), ordered = TRUE),
        l = !l,
        s = ifelse(s == "u", "v", "u")
      )
    )
  ))
}
# a factor is seen by its labels
expect_true(sameAsStacked(
  predict(allKinds, at(z = as.integer(g == "a" & h > "lo"))),
  predict(allKinds, transform(d, z = as.integer(g == "a" & h > "lo")))
))
# computed columns: one set is made again with no other data, one that reads no
# variable set stays as it is
computed <- fitBart(y ~ log(x) + splines::ns(o, 3) + I(z * 2) + g, data = d)
rowsGone <- computed
rowsGone$call <- NULL
for (f in list(computed, rowsGone)) {
  expect_true(sameAsStacked(
    predict(f, at(x = list(0.1, 0.9))),
    predict(
      f,
      stackSettings(
        d,
        function(r) transform(r, x = 0.1),
        function(r) transform(r, x = 0.9)
      )
    ),
    tolerance = atRounding
  ))
  expect_true(sameAsStacked(
    predict(f, at(o = 0, z = 1)),
    predict(f, transform(d, o = 0, z = 1))
  ))
}
# a factor that is held only by what is computed of it is still one
codes <- fitBart(y ~ I(as.integer(h) * x) + z, data = d)
expect_true(sameAsStacked(
  predict(codes, at(h = "hi")),
  predict(codes, transform(d, h = factor("hi", levels(h), ordered = TRUE)))
))
# the fit keeps the values of what it computes something of
for (f in list(computed, rowsGone)) {
  expect_true(sameAsStacked(
    predict(f, at(x = x / 2, z = as.integer(o > 0))),
    predict(f, transform(d, x = x / 2, z = as.integer(o > 0)))
  ))
}
# predictors given apart from a formula, and sparse ones
X <- as.matrix(d[c("x", "z", "o")])
fromMatrix <- fitBart(X, d$y)
X1 <- X
X1[, "z"] <- 1 - X1[, "z"]
expect_true(sameAsStacked(
  predict(fromMatrix, at(z = 1 - z)),
  predict(fromMatrix, X1)
))
fromFrame <- fitBart(d[c("x", "z", "g")], d$y)
expect_true(sameAsStacked(
  predict(fromFrame, at(z = list(0, 1))),
  predict(fromFrame, both),
  tolerance = atRounding
))
expect_error(
  predict(fitBart(unname(X), d$y), at(z = 1)),
  "its predictors have no names"
)
if (requireNamespace("Matrix", quietly = TRUE)) {
  sparse <- Matrix::Matrix(X * (X > 0.5), sparse = TRUE)
  fromSparse <- fitBart(sparse, d$y)
  S1 <- as.matrix(sparse)
  S1[, "z"] <- 1 - S1[, "z"]
  expect_true(sameAsStacked(
    predict(fromSparse, at(z = 1 - z)),
    predict(fromSparse, S1)
  ))
  mixed <- d["x"]
  mixed$z <- Matrix::Matrix(as.matrix(d["z"]), sparse = TRUE)
  mixed$c <- sparseFactor(d$g)
  fromMixed <- fitBart(mixed, d$y)
  expect_true(sameAsStacked(
    predict(fromMixed, at(z = 1 - z)),
    predict(fromMixed, data.frame(x = d$x, z = 1 - d$z, c = d$g))
  ))
  expect_true(sameAsStacked(
    predict(fromMixed, at(x = ifelse(c == "a", 0, x))),
    predict(
      fromMixed,
      data.frame(x = ifelse(d$g == "a", 0, d$x), z = d$z, c = d$g)
    )
  ))
}

# --- missing values -----------------------------------------------------------
holes <- d
holes$x[1:3] <- NA
withHoles <- fitBart(y ~ x + z + o, data = holes)
expect_true(sameAsStacked(
  predict(withHoles, at(z = list(0, 1))),
  predict(withHoles, stackSettings(holes, z0, z1)),
  tolerance = atRounding
))
# the rows are those that na.action left
dropped <- fitBart(y ~ x + z + o, data = holes, na.action = na.omit)
expect_true(sameAsStacked(
  predict(dropped, at(z = mean(z))),
  predict(dropped, transform(holes[-(1:3), ], z = mean(z)))
))
# a missing cell is one of its setting's, and no row is left out of some
gapped <- at(x = list(gap = replace(x, 2L, NA), x))
part <- predict(fit, gapped, na.action = na.pass)
expect_identical(dim(part), c(10L, n, 2L))
expect_identical(part[, -2L, 1L], part[, -2L, 2L])
expect_error(
  predict(fit, gapped, na.action = na.omit),
  "kept for every setting; use na.action = na.pass",
  fixed = TRUE
)
all <- predict(fit, at(x = replace(x, 2L, NA)), na.action = na.exclude)
expect_true(all(is.na(all[, 2L, ])))
# rows that are left out leave no settings of the same rows, and the rest have
# their own values
expect_true(sameAsStacked(
  predict(fit, gapped, na.action = na.exclude),
  predict(
    fit,
    stackSettings(
      d,
      function(r) transform(r, x = replace(x, 2L, NA)),
      function(r) r
    ),
    na.action = na.exclude
  )
))
prepare <- function(rows, n.settings) {
  dbarts:::preparePredictRows(
    rows,
    dbarts:::dataPredictors(fit$fit$data),
    na.exclude,
    own = list(n.settings = n.settings)
  )$n.settings
}
expect_identical(prepare(both, 2L), 2L)
expect_null(prepare(transform(both, x = replace(x, 2L, NA)), 2L))
expect_error(
  predict(fit, at(x = replace(x, 2L, NA)), na.action = na.fail),
  "missing values"
)

# --- linear leaves ------------------------------------------------------------
# settings of a variable that the leaves fit a line in: one value each, by row,
# missing, beside a factor, and beside another such variable
holes$u <- rev(d$x) + d$z
holes$u[7L] <- NA
setX <- function(value) function(r) transform(r, x = value)
setXG <- function(value, label) {
  function(r) transform(r, x = value, g = factor(label, levels(g)))
}
for (leafPrior in list(
  quote(linear("x")),
  quote(linear(c("x", "u"))),
  quote(linear(c("u", "x", "o")))
)) {
  for (formula in c(y ~ x + u + o + g, b ~ x + u + o + g)) {
    lines <- fitBart(formula, data = holes, leaf.prior = leafPrior)
    same <- function(changes, ..., rows = holes) {
      expect_true(
        sameAsStacked(
          predict(lines, changes),
          predict(lines, stackSettings(rows, ...)),
          tolerance = atRounding
        ),
        info = paste(deparse(leafPrior), deparse(formula))
      )
    }
    same(at(x = list(0.1, 0.5, 0.9)), setX(0.1), setX(0.5), setX(0.9))
    same(at(x = 0.3), setX(0.3))
    same(
      at(x = list(x, NA, x / 2)),
      identity,
      setX(NA_real_),
      function(r) transform(r, x = x / 2)
    )
    same(
      at(x = list(0.2, 0.8), g = list("a", "c")),
      setXG(0.2, "a"),
      setXG(0.8, "a"),
      setXG(0.2, "c"),
      setXG(0.8, "c")
    )
    same(
      at(x = list(0.2, 0.8), u = 1 - x),
      function(r) transform(r, x = 0.2, u = 1 - 0.2),
      function(r) transform(r, x = 0.8, u = 1 - 0.8)
    )
    row <- holes[2L, ]
    same(at(x = list(0.2, 0.8), data = row), setX(0.2), setX(0.8), rows = row)
  }
}
expect_equal(
  suppressWarnings(
    pdbart(lines, xind = "x", levs = list(c(0.2, 0.8)), pl = FALSE)
  )$fd[[1L]],
  apply(predict(lines, at(x = list(0.2, 0.8)), type = "bart"), c(1L, 3L), mean),
  check.attributes = FALSE
)

# --- evaluation ---------------------------------------------------------------
# a later change reads the ones before it, at each of their settings
expect_true(sameAsStacked(
  predict(fit, at(z = list(0, 1), x = z * x)),
  predict(
    fit,
    stackSettings(
      d,
      function(r) transform(r, z = 0, x = 0),
      function(r) transform(r, z = 1)
    )
  ),
  tolerance = atRounding
))
pair <- predict(fit, at(x = list(0.2, 0.4), z = 1 - x))
expect_identical(dimnames(pair)[[3L]], c("0.2", "0.4"))
expect_true(sameAsStacked(
  pair,
  predict(
    fit,
    stackSettings(
      d,
      function(r) transform(r, x = 0.2, z = 0.8),
      function(r) transform(r, x = 0.4, z = 0.6)
    )
  )
))
# a grid is held as its values, not as its settings
base <- dbarts:::atBaseOfData(fit$fit$data)
grid <- dbarts:::evaluateAt(at(x = as.list(1:20 / 21), z = as.list(1:20)), base)
expect_identical(lengths(grid$slots), c(x = 20L, z = 20L))
expect_identical(dim(grid$table), c(400L, 2L))
expect_error(
  predict(fit, at(z = list(0, 1), x = as.list(seq_len(3 + z[1L])))),
  "'x' in at() must give as many settings at each value of 'z'",
  fixed = TRUE
)
expect_error(
  predict(fit, at(z = list(0, 1), x = if (z[1L] == 0) list(0, 1) else 0)),
  "'x' in at() must give as many settings at each value of 'z'",
  fixed = TRUE
)

# --- names outside the rows ---------------------------------------------------
by <- 0.1
kept <- at(x = x + by)
by <- 0.2
shifted <- function(by) predict(fit, transform(d, x = x + by))
expect_true(sameAsStacked(predict(fit, kept), shifted(0.1)))
written <- list()
for (by in 1:3 / 10) {
  written <- c(written, list(at(x = x + by)))
}
for (i in 1:3) {
  expect_true(sameAsStacked(predict(fit, written[[i]]), shifted(i / 10)))
}
# the values go with the object, to another session too
again <- reloadOf(kept)
rm(by)
expect_true(sameAsStacked(predict(fit, again), shifted(0.1)))
wrapper <- function(fit, amount) predict(fit, at(x = x + amount))
expect_true(sameAsStacked(wrapper(fit, 0.3), shifted(0.3)))
forward <- function(fit, ...) predict(fit, at(...))
expect_true(sameAsStacked(forward(fit, x = x + 0.3), shifted(0.3)))
# a column comes before a variable of its name, one of the data that the fit does
# not use among them
z <- 0.7
unread <- 0.7
expect_true(sameAsStacked(
  predict(fit, at(x = z)),
  predict(fit, transform(d, x = z))
))
expect_error(
  predict(fit, at(x = unread)),
  "'unread', which this fit does not hold; give the rows as at(..., data = )",
  fixed = TRUE
)
rm(z, unread)
expect_error(
  predict(fit, at(x = x + notHere)),
  "'notHere' did not exist when at() was written",
  fixed = TRUE
)
later <- at(x = x + definedLater)
definedLater <- 1
expect_error(predict(fit, later), "'definedLater' did not exist when")
halve <- function(v) v / 2
expect_true(sameAsStacked(
  predict(fit, at(x = halve(x))),
  predict(fit, transform(d, x = x / 2))
))

# --- what cannot be set -------------------------------------------------------
expect_error(
  predict(fit, at(unread = list(0, 1))),
  "at() sets 'unread', which this fit does not use",
  fixed = TRUE
)
expect_error(predict(fit, at(y = 1)), "cannot set 'y', the response")
expect_error(
  predict(fit, at(z = list(0, 0))),
  "the settings of 'z' repeat the label \"0\"; give them different names",
  fixed = TRUE
)
expect_error(predict(fit, at(z = list(0.3, 0.1 + 0.2))), "repeat the label")
twice <- predict(fit, at(z = list(a = 0, b = 0)))
expect_identical(twice[,, "a"], twice[,, "b"])
# pdbart labels its own values, and takes one twice
curves <- suppressMessages(
  pdbart(fit, xind = "z", levs = list(c(0, 0, 1)), pl = FALSE)
)
expect_identical(ncol(curves$fd[[1L]]), 3L)
quantiles <- predict(fit, at(z = as.list(quantile(z, 1:19 / 20))))
expect_identical(dimnames(quantiles)[[3L]], paste0(1:19 * 5, "%"))
expect_error(predict(fit, at(g = "k")), "at() sets 'g' to 'k'", fixed = TRUE)
expect_error(predict(fit, at(g = 2)), "'g' is categorical")
text <- fitBart(y ~ x + s, data = d)
expect_error(predict(text, at(s = "w")), "at() sets 's' to 'w'", fixed = TRUE)
expect_error(predict(text, at(s = 1)), "'s' is categorical")
expect_identical(dim(predict(text, at(s = list("u", "v")))), c(10L, n, 2L))
expect_error(predict(fit, at(z = "one")), "'z' is numeric")
expect_error(
  predict(fit, at(z = c(0, 1))),
  "'z' in at() has 2 values; give one, or one for each of the 40 rows, or a list",
  fixed = TRUE
)
expect_error(
  predict(fit, at(z = mean)),
  "'z' in at() is a function",
  fixed = TRUE
)
expect_error(predict(fit, at(z = NULL)), "'z' in at() is NULL", fixed = TRUE)
expect_error(
  predict(fit, at(z = at(z = 1))),
  "cannot hold another at()",
  fixed = TRUE
)

# --- other rows ---------------------------------------------------------------
new <- d[1:6, c("x", "z", "g", "h")]
rownames(new) <- letters[1:6]
elsewhere <- predict(fit, at(z = list(0, 1), data = new))
expect_true(sameAsStacked(
  elsewhere,
  predict(fit, stackSettings(new, z0, z1)),
  tolerance = atRounding
))
expect_identical(dimnames(elsewhere)[[2L]], letters[1:6])
# a column that the rows lack may be set
expect_identical(
  predict(fit, at(z = 1, data = new[-2L])),
  predict(fit, at(z = 1, data = new))
)
expect_error(
  predict(fit, at(z = 1, data = new[-1L])),
  "'data' in at() has no column 'x', which this fit needs",
  fixed = TRUE
)
expect_error(
  predict(fit, at(z = 1, data = 5)),
  "'data' in at() is a matrix or a vector, and this fit has 'g'",
  fixed = TRUE
)

# --- offsets, weights and trials ----------------------------------------------
termOffset <- fitBart(y ~ x + offset(o + 5 * z), data = d)
expect_true(sameAsStacked(
  predict(termOffset, at(z = list(0, 1))),
  predict(termOffset, both)
))
expect_true(sameAsStacked(
  predict(termOffset, at(x = 0.5)),
  predict(termOffset, transform(d, x = 0.5))
))
written <- fitBart(y ~ x + z, data = d, offset = quote(o * z))
expect_true(sameAsStacked(
  predict(written, at(z = list(0, 1))),
  predict(written, both),
  tolerance = atRounding
))
v <- rnorm(n)
vector <- fitBart(y ~ x + z + offset(5 * z), data = d, offset = v)
noOffset <- fitBart(y ~ x + z + offset(5 * z), data = d)
# the rows' own offset stays with them; predict takes it as 'offset'
expect_true(sameAsStacked(
  predict(vector, at(z = list(0, 1))),
  predict(vector, both, offset = c(v, v)),
  tolerance = 1e-12
))
expect_true(sameAsStacked(
  predict(vector, at(x = 1)),
  predict(vector, transform(d, x = 1), offset = v)
))
expect_error(predict(vector, at(z = 1, data = d)), "'offset'")
# one number, one for each base row, one for each stacked row
expect_true(sameAsStacked(
  predict(termOffset, at(z = list(0, 1)), offset = 2),
  predict(termOffset, both, offset = 2)
))
expect_true(sameAsStacked(
  predict(termOffset, at(z = list(0, 1)), offset = v),
  predict(termOffset, both, offset = c(v, v))
))
expect_true(sameAsStacked(
  predict(termOffset, at(z = list(0, 1)), offset = seq_len(2L * n)),
  predict(termOffset, both, offset = seq_len(2L * n))
))
expect_true(sameAsStacked(
  predict(termOffset, at(z = list(0, 1)), offset = cbind(v, 2 * v)),
  predict(termOffset, both, offset = c(v, 2 * v))
))
expect_error(predict(termOffset, at(z = list(0, 1)), offset = 1:3), "'offset'")
set.seed(1L)
drawn <- predict(
  termOffset,
  at(z = list(0, 1)),
  type = "ppd",
  weights = cbind(d$w, 1)
)
set.seed(1L)
expect_true(sameAsStacked(
  drawn,
  predict(termOffset, both, type = "ppd", weights = c(d$w, rep(1, n)))
))

ppd <- function(fit, rows, ...) {
  set.seed(77L)
  predict(fit, rows, type = "ppd", ...)
}
weighted <- fitBart(y ~ x + z, data = d, weights = quote(w))
expect_true(sameAsStacked(
  ppd(weighted, at(z = list(0, 1))),
  ppd(weighted, both),
  tolerance = atRounding
))
expect_true(sameAsStacked(
  ppd(weighted, at(w = list(1, 9))),
  ppd(
    weighted,
    stackSettings(
      d,
      function(r) transform(r, w = 1),
      function(r) transform(r, w = 9)
    )
  )
))
heldWeights <- fitBart(y ~ x + z, data = d, weights = d$w)
expect_true(sameAsStacked(
  ppd(heldWeights, at(z = list(0, 1))),
  ppd(heldWeights, both, weights = both$w),
  tolerance = atRounding
))
expect_true(sameAsStacked(
  ppd(fit, at(z = list(0, 1)), weights = d$w),
  ppd(fit, both, weights = both$w),
  tolerance = atRounding
))
binomial <- fitBart(
  cbind(k, trials - k) ~ x + z,
  data = d,
  family = "binomial"
)
expect_true(sameAsStacked(
  ppd(binomial, at(z = list(0, 1))),
  ppd(binomial, both)
))
expect_error(predict(binomial, at(k = 1)), "a variable of the response")

# --- the families -------------------------------------------------------------
sameEverywhere <- function(
  fit,
  types,
  rows = both,
  x = at(z = list(0, 1)),
  ...,
  tolerance = atRounding
) {
  for (type in names(types)) {
    set.seed(12L)
    p <- predict(fit, x, type = type, ...)
    set.seed(12L)
    q <- predict(fit, rows, type = type, ...)
    expect_true(
      sameAsStacked(p, q, length(dim(q)) - types[[type]], tolerance),
      info = paste(class(fit)[1L], type)
    )
  }
}
latent <- c(ev = 0L, bart = 0L, ppd = 0L)
sameEverywhere(fitBart(b ~ x + z + offset(z / 2), data = d), latent)
sameEverywhere(fitBart(b ~ x + z, data = d, family = "logistic"), latent)
sameEverywhere(fitBart(y ~ x + z, data = d, family = quote(student())), latent)
sameEverywhere(
  fitBart(count ~ x + z + offset(log(w) + z), data = d, family = "nbinom"),
  latent
)
sameEverywhere(
  fitBart(
    semi ~ x + z + offset(z * 0.1),
    data = d,
    family = "hurdle.lognormal"
  ),
  c(latent, prob = 0L)
)
hurdle <- fitBart(
  semi ~ x + z,
  data = d,
  family = "hurdle.lognormal",
  offset = v
)
expect_true(sameAsStacked(
  predict(hurdle, at(z = list(0, 1))),
  predict(
    hurdle,
    both,
    offset = list(
      zero = rep(hurdle$zero$fit$data@offset, 2L),
      positive = rep(hurdle$positive$offset.test[seq_len(n)], 2L)
    )
  ),
  tolerance = atRounding
))
multinomial <- fitBart(cat ~ x + z, data = d, family = "multinomial")
sameEverywhere(multinomial, c(ev = 1L, ppd = 0L))
sameEverywhere(
  fitBart(
    cat ~ x + z,
    data = d,
    family = "multinomial",
    weights = quote(trials)
  ),
  c(ev = 1L, ppd = 0L)
)
ordinal <- fitBart(ord ~ x + z + offset(z), data = d)
sameEverywhere(ordinal, c(ev = 1L, bart = 0L, ppd = 0L))
for (f in list(multinomial, ordinal)) {
  p <- predict(f, at(z = list(0, 1)))
  expect_identical(dim(p), c(10L, n, 3L, 2L))
  expect_identical(dimnames(p)[3:4], list(c("r", "s", "t"), c("0", "1")))
  band <- predict(f, at(z = list(0, 1)), ci.level = 0.9)
  expect_true(sameAsStacked(
    band,
    predict(f, both, ci.level = 0.9),
    1L,
    tolerance = atRounding
  ))
  modal <- predict(f, at(z = list(0, 1)), type = "class")
  expect_true(is.factor(modal))
  expect_identical(dim(modal), c(n, 2L))
  expect_identical(
    as.character(modal),
    as.character(predict(f, both, type = "class"))
  )
}
shift <- cbind(0, d$x, 1)
categoryOffset <- fitBart(
  cat ~ z,
  data = d,
  family = "multinomial",
  offset = shift
)
expect_true(sameAsStacked(
  predict(categoryOffset, at(z = list(0, 1))),
  predict(categoryOffset, both, offset = rbind(shift, shift)),
  2L,
  tolerance = atRounding
))
expect_true(sameAsStacked(
  predict(categoryOffset, at(z = list(0, 1)), offset = 2 * shift),
  predict(categoryOffset, both, offset = 2 * rbind(shift, shift)),
  2L,
  tolerance = atRounding
))
variance <- fitBart(
  y ~ x + z,
  data = d,
  variance = quote(varianceForest(n.trees = 4L))
)
sameEverywhere(variance, c(latent, sigma = 0L))
p <- predict(variance, at(z = list(0, 1)))
expect_true(sameAsStacked(
  attr(p, "s"),
  attr(predict(variance, both), "s"),
  tolerance = atRounding
))

# forests with bases
coupled <- fitBart(y ~ forest(x) + forest(x + o, basis = z), data = d)
sameEverywhere(coupled, latent)
p <- predict(coupled, at(z = list(0, 1)), type = "forest")
expect_identical(dim(p), c(10L, n, 2L, 2L))
expect_true(sameAsStacked(p, predict(coupled, both, type = "forest"), 2L))
expect_true(sameAsStacked(
  predict(coupled, at(x = 0.5)),
  predict(coupled, transform(d, x = 0.5))
))
byLevels <- fitBart(y ~ forest(x) + forest(x + z, basis = two), data = d)
sameEverywhere(
  byLevels,
  latent,
  stackSettings(
    d,
    function(r) transform(r, two = factor("b", levels(two))),
    function(r) r
  ),
  at(two = list("b", own = two))
)

# survival: one row for each subject
if (requireNamespace("survival", quietly = TRUE)) {
  aft <- fitBart(survival::Surv(time, status) ~ x + z, data = d, family = "aft")
  sameEverywhere(aft, latent)
  sameEverywhere(aft, c(survival = 0L), times = c(0.5, 1, 2))
  expect_error(predict(aft, at(time = 1)), "a variable of the response")
  hazard <- fitBart(
    survival::Surv(time, status) ~ log(x) + z + offset(z / 2),
    data = d,
    family = quote(hazard(breaks = 4L))
  )
  sameEverywhere(hazard, c(survival = 0L))
  sameEverywhere(hazard, c(survival = 0L), x = at(z = list(0, 1), data = d))
  # its rows are the same subjects at each setting of each period
  periods <- length(hazard$periods)
  prepare <- function(subjects, own) {
    dbarts:::hazardPredictRows(
      hazard,
      dbarts:::rowsAtPeriods(subjects, periods),
      nrow(subjects),
      periods,
      NULL,
      na.exclude,
      own = own
    )$n.settings
  }
  expect_equal(prepare(d, NULL), periods)
  expect_equal(prepare(both, list(n.settings = 2L)), 2L * periods)
  both$x[3L] <- NA
  expect_null(prepare(both, list(n.settings = 2L)))
  both$x[3L] <- d$x[3L]
  # and the engine is told so where the rows are the fit's own, at a sampler's
  # $predict and in pdbart
  told <- NULL
  note <- function(n.settings) told <<- c(told, n.settings)
  suppressMessages(trace(
    "predictCodedTest",
    tracer = bquote(.(note)(n.settings)),
    where = asNamespace("dbarts"),
    print = FALSE
  ))
  predict(hazard, type = "survival")
  hazard$fit$predict(at(z = list(0, 1)))
  pdbart(
    hazard,
    xind = "z",
    levs = list(c(0, 1)),
    times = max(hazard$periods),
    pl = FALSE
  )
  suppressMessages(untrace("predictCodedTest", where = asNamespace("dbarts")))
  expect_equal(told, c(1, 2, 2) * periods)
  expect_error(
    predict(hazard, at(period = 1), type = "survival"),
    "cannot set 'period'"
  )
}

# --- random intercepts --------------------------------------------------------
grouped <- suppressWarnings(do.call(
  rbart_vi,
  c(list(y ~ x + z, data = d, group.by = quote(id)), fitArgs)
))
p <- predict(grouped, at(z = list(0, 1)))
expect_true(sameAsStacked(
  p,
  predict(grouped, both, group.by = both$id),
  tolerance = atRounding
))
expect_true(sameAsStacked(
  predict(grouped, at(id = list("q", "r"))),
  predict(
    grouped,
    rbind(d, d),
    group.by = factor(rep(c("q", "r"), each = n))
  )
))
expect_error(
  predict(grouped, at(z = 1), type = "ranef"),
  "takes no at()",
  fixed = TRUE
)

# --- fits without trees -------------------------------------------------------
fitArgs$keepTrees <- FALSE
expect_error(
  predict(fitBart(y ~ x + z, data = d), at(z = 1)),
  "keepTrees = TRUE"
)
# one chain's current trees are one evaluation of each row
fitArgs$n.chains <- 1L
current <- fitBart(y ~ x + z, data = d, keepSampler = TRUE)
expect_true(sameAsStacked(
  predict(current, at(z = list(0, 1))),
  predict(current, both),
  tolerance = atRounding
))
expect_error(
  extract(fit, type = "trees", newdata = at(z = 1)),
  "takes the rows themselves here"
)
