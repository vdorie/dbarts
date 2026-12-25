# a named vector as the one predictor has its rows cut, by 'subset' or for a
# missing response, as the same vector without names does, its names with them

n <- 40L
set.seed(1L)
x <- rnorm(n)
y <- x + rnorm(n, 0, 0.3)
named <- setNames(x, paste0("r", seq_len(n)))
rows <- c(2L, 5L, 7:34)

data <- dbarts::dbartsData(named, y, subset = rows)
expect_equal(data@x, dbarts::dbartsData(named[rows], y[rows])@x)
expect_equal(rownames(data@x), names(named)[rows])

y.missing <- y
y.missing[4L] <- NA
expect_equal(
  rownames(dbarts::dbartsData(named, y.missing)@x),
  names(named)[-4L]
)

fitted.draws <- function(x) {
  set.seed(2L)
  dbarts::bart(
    x,
    y,
    subset = rows,
    n.samples = 5L,
    n.burn = 2L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )$yhat.train
}
expect_equal(unname(fitted.draws(named)), unname(fitted.draws(x)))
