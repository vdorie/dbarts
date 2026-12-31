# a continuous rbart_vi fit's predictive draws read its weights as bart's do:
# the fit's at training rows, the test frame's at test rows, and newdata's
# column or predict's 'weights' at new rows
onceState <- dbarts:::onceWarnState
onceState[["tombstone.rbart_vi"]] <- TRUE
rm(onceState)

set.seed(11)
n <- 120L
d <- data.frame(x = rnorm(n), g = rep_len(1:6, n))
d$w <- rep_len(c(1, 100), n)
d$w[1L] <- 0
d$y <- sin(d$x) + rnorm(n, 0, 1 / sqrt(pmax(d$w, 1)))
tst <- d[1:60, c("x", "g", "w")]
tst$w <- rep_len(c(1, 100), 60L)

fit <- suppressWarnings(dbarts::rbart_vi(
  y ~ x,
  d,
  test = tst,
  group.by = g,
  group.by.test = g,
  weights = w,
  n.samples = 200L,
  n.burn = 100L,
  n.chains = 1L,
  n.trees = 25L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
))

# the noise sd at a row of weight w is sigma / sqrt(w): about 1 at weight 1 and
# 0.1 at weight 100, whatever the route
noiseSd <- function(ppd, ev, w) {
  vapply(c(1, 100), function(v) sd((ppd - ev)[, w == v]), 0)
}
expectNoise <- function(sds, info) {
  expect_true(sds[1L] > 0.8 && sds[1L] < 1.2, info = info)
  expect_true(sds[2L] > 0.08 && sds[2L] < 0.12, info = info)
}

# training rows, weight 0 giving NA, silently
expect_silent(ppd <- extract(fit, "ppd"))
expect_true(all(is.na(ppd[, 1L])))
expect_false(anyNA(ppd[, -1L]))
expectNoise(
  noiseSd(ppd[, -1L], extract(fit, "ev")[, -1L], d$w[-1L]),
  "training"
)
expect_silent(fitted(fit, "ppd"))

# the test frame's weights column
expect_silent(ppd <- extract(fit, "ppd", "test"))
expectNoise(noiseSd(ppd, extract(fit, "ev", "test"), tst$w), "test")

# predict: newdata's column, and 'weights' alike
nd <- tst
nd$w[3L] <- 0
ev <- predict(fit, nd, nd$g, type = "ev")
expect_silent(ppd <- predict(fit, nd, nd$g, type = "ppd"))
expect_true(all(is.na(ppd[, 3L])))
expectNoise(noiseSd(ppd[, -3L], ev[, -3L], nd$w[-3L]), "newdata column")
expect_silent(
  viaArg <- predict(fit, nd[, c("x", "g")], nd$g, type = "ppd", weights = nd$w)
)
expect_true(all(is.na(viaArg[, 3L])))
expectNoise(noiseSd(viaArg[, -3L], ev[, -3L], nd$w[-3L]), "weights =")
# one value is every row's
expect_silent(
  ppd <- predict(fit, nd[, c("x", "g")], nd$g, type = "ppd", weights = 100)
)
expect_true(sd((ppd - ev)) < 0.12)
expect_error(
  predict(fit, nd[, c("x", "g")], nd$g, type = "ppd", weights = 1:3),
  "one number or one per row"
)

# rows with no weights draw at weight 1, and are told, naming the column
expect_warning(
  predict(fit, nd[, c("x", "g")], nd$g, type = "ppd"),
  "assume weight 1; add the column 'w' to 'newdata'",
  fixed = TRUE
)

# NA weights are refused, as bart's predict does
wNA <- rep(1, 60L)
wNA[2L] <- NA
expect_error(
  predict(fit, nd[, c("x", "g")], nd$g, type = "ppd", weights = wNA),
  "'weights' has missing values",
  fixed = TRUE
)

# a binary fit's weights mark rows in (1) or out (0): a 0 gives NA at the
# training rows, the test frame, newdata's column and 'weights', and any other
# weight given to predict is said to be unused
d$m <- rep_len(c(1, 1, 0), n)
tst$m <- rep_len(c(1, 1, 0), 60L)
bin <- suppressWarnings(dbarts::rbart_vi(
  as.integer(y > 0) ~ x,
  d,
  test = tst,
  group.by = g,
  group.by.test = g,
  weights = m,
  n.samples = 20L,
  n.burn = 10L,
  n.chains = 1L,
  n.trees = 10L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
))
out <- d$m == 0
expect_silent(ppd <- extract(bin, "ppd"))
expect_true(all(is.na(ppd[, out])) && !anyNA(ppd[, !out]))
expect_silent(ppd <- extract(bin, "ppd", "test"))
expect_true(all(is.na(ppd[, tst$m == 0])) && !anyNA(ppd[, tst$m == 1]))
expect_silent(ppd <- predict(bin, tst, tst$g, type = "ppd"))
expect_true(all(is.na(ppd[, tst$m == 0])) && !anyNA(ppd[, tst$m == 1]))
expect_warning(
  ppd <- predict(bin, tst[, c("x", "g")], tst$g, type = "ppd", weights = tst$m),
  "not used by a binary rbart_vi fit",
  fixed = TRUE
)
expect_true(all(is.na(ppd[, tst$m == 0])) && !anyNA(ppd[, tst$m == 1]))

# a predictive draw of a fit, made under the fit's own seed, leaves a session
# that has no seed yet with none, under the kind of generator it had
sessionSeed <- get(".Random.seed", envir = globalenv())
invisible(RNGkind("Wichmann-Hill"))
rm(".Random.seed", envir = globalenv())
invisible(extract(fit, "ppd"))
expect_false(exists(".Random.seed", envir = globalenv()))
expect_equal(RNGkind()[1L], "Wichmann-Hill")
assign(".Random.seed", sessionSeed, envir = globalenv())
